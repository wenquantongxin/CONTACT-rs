// 冷启动单斑、给定压入量的双精度 NormCG，对应 src/normal/solve.rs。
// 逐单元数据按 x 最快排列。各批独立冷启动，只复用内存、计划和核的频谱，不复用接触解。
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cuda_runtime.h>
#include <cufft.h>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
namespace normcg {
struct Input {
    int mx, my;
    double pen, eps, g;
    const double *h;
    const unsigned char *mask; // 空指针时自动用 eldiv0 的压入控制公式
    const double *a, *prec;    // 两个 (3,3) 平面，未除以 G，原点在 (mx,my)。prec 为空则设备构造。
    double *pn;
    double dx, dy, nu;     // 连同 mx、my、g 区分核的频谱
    int limit;             // 迭代上限
    unsigned char *active; // 退出时的接触集
};
// status：1 收敛，2 数值异常，3 到迭代上限。
struct Result {
    int status, steps, active;
    double err, rms, first;
};
inline void check(bool ok, const char *why) {
    if (!ok)
        throw std::runtime_error(why);
}
inline void gpu(cudaError_t rc) {
    if (rc != cudaSuccess)
        throw std::runtime_error(cudaGetErrorString(rc));
}
inline void fft(cufftResult rc) {
    if (rc != CUFFT_SUCCESS)
        throw std::runtime_error("normcg cuFFT " + std::to_string(int(rc)));
}
template <class T> struct Array {
    T *p = nullptr;
    explicit Array(size_t n) { gpu(cudaMalloc(&p, sizeof(T) * n)); }
    Array(const Array &) = delete;
    Array &operator=(const Array &) = delete;
    ~Array() { cudaFree(p); }
};
struct Plan {
    cufftHandle plan;
    Plan(int x, int y, int b, cufftType type) {
        int n[] = {y, x};
        fft(cufftPlanMany(&plan, 2, n, nullptr, 1, 0, nullptr, 1, 0, type, b));
    }
    Plan(const Plan &) = delete;
    Plan &operator=(const Plan &) = delete;
    ~Plan() { cufftDestroy(plan); }
};
using Complex = cufftDoubleComplex;
struct Meta {
    int mx, my;
    double pen, eps, min_h, threshold;
    const Complex *a, *prec;
    int limit;
};
struct State {
    int status, steps, active;
    double rz, beta, alpha, err, rms, first;
    bool removed;
};
struct Vectors {
    int stride, nx, nf, mf, blocks;
    double *h, *press, *res, *previous, *dir, *fft_in, *fft_out;
    unsigned char *active;
    Meta *meta;
    State *state;
    double4 *parts;
    __device__ int address(int i, int k, Meta m) const {
        return k * nf + (i / m.mx) * nx + i % m.mx;
    }
};
constexpr int block_size = 256;
__device__ inline double4 plus4(double4 a, double4 b) {
    return {a.x + b.x, a.y + b.y, a.z + b.z, a.w + b.w};
}
__device__ inline double4 sum4(double4 x) {
    __shared__ double4 warp[8];
    const int t = threadIdx.x;
#pragma unroll
    for (int d = 16; d; d >>= 1)
        x = plus4(x, {__shfl_down_sync(~0u, x.x, d), __shfl_down_sync(~0u, x.y, d),
                      __shfl_down_sync(~0u, x.z, d), __shfl_down_sync(~0u, x.w, d)});
    if (!(t % 32))
        warp[t / 32] = x;
    __syncthreads();
    if (t < 32) {
        x = t < 8 ? warp[t] : double4{};
#pragma unroll
        for (int d = 4; d; d >>= 1)
            x = plus4(x, {__shfl_down_sync(~0u, x.x, d), __shfl_down_sync(~0u, x.y, d),
                          __shfl_down_sync(~0u, x.z, d), __shfl_down_sync(~0u, x.w, d)});
    }
    return x;
}
__global__ void init(Vectors q) {
    const int i = blockIdx.x * block_size + threadIdx.x, k = blockIdx.y;
    const auto m = q.meta[k];
    if (i >= m.mx * m.my)
        return;
    int j = k * q.stride + i;
    const double rhs = m.pen - q.h[j];
    const bool inside = q.active[j];
    q.res[j] = inside ? rhs : 0.;
    q.press[j] = 0.;
    q.dir[j] = 0.;
    q.previous[j] = 0.;
    q.fft_in[q.address(i, k, m)] = q.res[j];
}
template <bool invert> __global__ void multiply(Vectors q, Complex *spectrum) {
    const int k = blockIdx.y, i = blockDim.x * blockIdx.x + threadIdx.x;
    if (i >= q.mf || q.state[k].status)
        return;
    const auto m = q.meta[k];
    const Complex a = (invert ? m.prec : m.a)[i];
    Complex &z = spectrum[k * q.mf + i];
    z = {a.x * z.x - a.y * z.y, a.x * z.y + a.y * z.x};
}
// 0: z、rz、上一步残差与 z 的内积。1: alpha 分子分母和方向范数。
// 2: 更新压力并剔除负值。3: 全平面间隙检查，恢复接触集和残差。
template <int stage> __global__ void update(Vectors q) {
    const int k = blockIdx.y, i = blockIdx.x * block_size + threadIdx.x, j = k * q.stride + i;
    const auto s = q.state[k];
    if (s.status)
        return;
    const auto m = q.meta[k];
    double4 a{};
    if (i < m.mx * m.my) {
        int pos = q.address(i, k, m);
        bool inside = q.active[j];
        if constexpr (stage == 0) {
            if (inside) {
                const double z = q.fft_out[pos] / q.nf;
                a.x = z * q.res[j];
                a.y = z * q.previous[j];
            }
        } else if constexpr (stage == 1) {
            if (inside) {
                const double d = q.dir[j];
                a.x = q.res[j] * d;
                a.y = (q.fft_out[pos] / q.nf) * d;
                a.z = d * d;
            }
        } else if constexpr (stage == 2) {
            double p = 0;
            if (inside) {
                p = q.press[j] + s.alpha * q.dir[j];
                a.x = p * p;
                if (p < 0) {
                    p = 0;
                    q.active[j] = 0;
                } else
                    a.y = 1;
            }
            q.press[j] = p;
            q.fft_in[pos] = p;
        } else {
            double dd = q.fft_out[pos] / q.nf - (m.pen - q.h[j]);
            if (!s.active && q.h[j] <= m.min_h + 1.e-5)
                inside = true;
            q.previous[j] = q.res[j];
            if (inside || dd < 0) {
                q.active[j] = 1;
                q.res[j] = -dd;
                a.x = 1;
            } else {
                q.dir[j] = 0;
                q.res[j] = 0;
            }
            q.fft_in[pos] = q.res[j];
            if (!isfinite(dd))
                a.z = 1.;
        }
    }
    a = sum4(a);
    if (!threadIdx.x)
        q.parts[k * q.blocks + blockIdx.x] = a;
}
template <int stage> __global__ void combine(Vectors q) {
    const int k = blockIdx.x, t = threadIdx.x;
    State &s = q.state[k];
    if (s.status)
        return;
    double4 a{};
    for (int j = t; j < q.blocks; j += block_size)
        a = plus4(a, q.parts[k * q.blocks + j]);
    a = sum4(a);
    if (t)
        return;
    if (!isfinite(a.x) || !isfinite(a.y) || !isfinite(a.z)) {
        s.status = 2;
        return;
    }
    if constexpr (stage == 0) {
        s.beta = s.rz < 1.e-20 ? 0. : fmax(0., (a.x - a.y) / s.rz);
        s.rz = a.x;
    } else if constexpr (stage == 1) {
        ++s.steps;
        s.alpha = a.x / ((s.active == 1 && fabs(a.y) > 1.e-32) ? a.y : fmax(1.e-20, a.y));
        s.err = fabs(s.alpha) * sqrt(a.z / s.active);
        if (s.steps == 1)
            s.first = s.err;
    } else if constexpr (stage == 2) {
        if (s.steps <= 3 || s.steps % 10 == 0)
            s.rms = sqrt(a.x / s.active);
        s.removed = s.active != int(a.y);
        s.active = int(a.y);
    } else {
        const bool changed = s.removed || s.active != int(a.x);
        s.active = int(a.x);
        if (a.z || !s.active || !isfinite(s.err))
            s.status = 2;
        else if (!changed && s.err <= q.meta[k].eps * s.rms)
            s.status = 1;
        else if (s.steps >= q.meta[k].limit)
            s.status = 3;
    }
}
__global__ void direction(Vectors q) {
    const int k = blockIdx.y, i = blockDim.x * blockIdx.x + threadIdx.x, j = k * q.stride + i;
    const auto m = q.meta[k];
    if (q.state[k].status || i >= m.mx * m.my)
        return;
    int pos = q.address(i, k, m);
    double d = q.active[j] ? q.state[k].beta * q.dir[j] + q.fft_out[pos] / q.nf : 0.;
    q.fft_in[pos] = d;
    q.dir[j] = d;
}

// 原始核的零偏移在 (mx,my)，周期逆核的零偏移同样在 (mx,my)。
// 2mx×2my 的逆变换先消除 cuFFT 归一化差，再乘以 G，即 G² 倍逆核除以 G。
__global__ void reciprocal(Complex *data, int count, double factor) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count)
        return;
    Complex z = data[i];
    double scale = fmax(fabs(z.x), fabs(z.y));
    double a = z.x / scale, b = z.y / scale;
    double d = a * a + b * b;
    data[i] = {((a / d) / scale) * factor, ((-b / d) / scale) * factor};
}
__global__ void scatter(const double *src, double *dst, int mx, int my, int nx, int ny) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= 4 * mx * my)
        return;
    int x = i % (2 * mx) - mx, y = i / (2 * mx) - my;
    if (x == -mx || y == -my)
        return;
    dst[(y < 0 ? y + ny : y) * nx + (x < 0 ? x + nx : x)] = src[i];
}
inline int padded(int n) {
    while (true) {
        int a = n;
        for (int f : {2, 3, 5})
            while (!(a % f))
                a /= f;
        if (a == 1)
            return 2 * n;
        ++n;
    }
}
struct Solver {
    static int valid(int n, int limit) {
        check(n >= 1 && n <= limit, "unsupported NormCG batch or grid extent");
        return n;
    }
    const int capacity, width, height, stride, nx, ny, nf, mf, blocks;
    Plan forward, reverse, prep;
    Array<double> h, press, res, prev, dir, in, out;
    Array<unsigned char> active;
    Array<Meta> meta;
    Array<State> state;
    Array<double4> parts;
    Array<Complex> freq;
    Vectors q;
    std::vector<double> distances, pressures, spatial;
    std::vector<unsigned char> mask;
    std::vector<State> st;
    std::vector<Meta> desc;
    // 核是零平移、无材料耦合的分片常数弹性核，由网格、间距和材料决定。
    std::map<std::array<double, 6>, std::unique_ptr<Array<Complex>>> cache;
    Solver(int b, int max_mx, int max_my)
        : capacity(valid(b, 64)), width(valid(max_mx, 1024)), height(valid(max_my, 1024)),
          stride(width * height), nx(padded(width)), ny(padded(height)), nf(nx * ny),
          mf((nx / 2 + 1) * ny), blocks((stride + 255) / 256), forward(nx, ny, b, CUFFT_D2Z),
          reverse(nx, ny, b, CUFFT_Z2D), prep(nx, ny, 1, CUFFT_D2Z), h(stride * b),
          press(stride * b), res(stride * b), prev(stride * b), dir(stride * b), in(nf * b),
          out(nf * b), active(stride * b), meta(b), state(b), parts(blocks * b), freq(mf * b),
          q{stride, nx,    nf,   mf,    blocks,   h.p,    press.p, res.p,
            prev.p, dir.p, in.p, out.p, active.p, meta.p, state.p, parts.p},
          distances(stride * b), pressures(stride * b), spatial(nf), mask(stride * b), st(b),
          desc(b) {}
    // 原点移至 (0,0)，从周期逆核只提取线性卷积实际使用的偏移。
    const Complex *prepare(const Input &p) {
        std::array<double, 6> key{double(p.mx), double(p.my), p.dx, p.dy, p.g, p.nu};
        if (cache.count(key))
            return cache.at(key)->p;
        check(p.a, "missing normal kernel");
        auto pair = std::make_unique<Array<Complex>>(2 * mf);
        for (int t = 0; t < 2; ++t) {
            if (t && !p.prec) {
                // 每个新尺寸仅构造一次。逆核由真实网格尺寸决定，不允许改用填充后的核。
                int count = 4 * p.mx * p.my, nsp = (p.mx + 1) * 2 * p.my;
                Plan direct(2 * p.mx, 2 * p.my, 1, CUFFT_D2Z),
                    back(2 * p.mx, 2 * p.my, 1, CUFFT_Z2D);
                gpu(cudaMemcpy(in.p, p.a, count * sizeof(double), cudaMemcpyHostToDevice));
                fft(cufftExecD2Z(direct.plan, in.p, freq.p));
                reciprocal<<<(nsp + 255) / 256, 256>>>(freq.p, nsp, p.g / count);
                fft(cufftExecZ2D(back.plan, freq.p, out.p));
                gpu(cudaMemsetAsync(in.p, 0, nf * sizeof(double)));
                scatter<<<(count + 255) / 256, 256>>>(out.p, in.p, p.mx, p.my, nx, ny);
                fft(cufftExecD2Z(prep.plan, in.p, pair->p + mf));
                continue;
            }
            const double *a = t ? p.prec : p.a;
            std::fill(spatial.begin(), spatial.end(), 0.);
            for (int y = 1 - p.my; y < p.my; ++y) {
                const double *v = a + (y + p.my) * 2 * p.mx + p.mx;
                double *row = spatial.data() + (y < 0 ? y + ny : y) * nx;
                for (int x = 1 - p.mx; x < p.mx; ++x)
                    row[x < 0 ? x + nx : x] = v[x] / p.g;
            }
            gpu(cudaMemcpy(in.p, spatial.data(), nf * sizeof(double), cudaMemcpyHostToDevice));
            fft(cufftExecD2Z(prep.plan, in.p, pair->p + t * mf));
        }
        return (cache[key] = std::move(pair))->p;
    }
    template <bool inv> void product() {
        fft(cufftExecD2Z(forward.plan, in.p, freq.p));
        multiply<inv><<<dim3((mf + 255) / 256, capacity), block_size>>>(q, freq.p);
        fft(cufftExecZ2D(reverse.plan, freq.p, out.p));
    }
    template <int stage> void part() {
        update<stage><<<dim3(blocks, capacity), block_size>>>(q);
        combine<stage><<<capacity, block_size>>>(q);
    }
    std::vector<Result> solve(const std::vector<Input> &inputs) {
        check(!inputs.empty() && inputs.size() <= size_t(capacity), "invalid batch length");
        if (cache.size() + inputs.size() > 128)
            cache.clear();
        for (int k = 0; k < capacity; ++k) {
            auto &m = desc[k];
            auto &s = st[k];
            s = {};
            m = {};
            if (k >= int(inputs.size())) {
                s.status = 1;
                continue;
            }
            const Input &p = inputs[k];
            check(p.mx > 0 && p.my > 0 && p.mx <= width && p.my <= height && p.mx * p.my > 400 &&
                      p.h && p.pn && p.eps > 0 && p.eps < 1 && std::isfinite(p.pen) &&
                      std::isfinite(p.g) && p.g > 0,
                  "invalid NormCG input");
            const int n = p.mx * p.my;
            const Complex *a = prepare(p);
            auto d = distances.data() + k * stride;
            std::copy_n(p.h, n, d);
            auto lim = std::minmax_element(d, d + n);
            m = {p.mx, p.my,  p.pen, p.eps, *lim.first, double(.6f) * (p.pen - *lim.first),
                 a,    a + mf, p.limit};
            if (*lim.first >= p.pen)
                s.status = 1;
            unsigned char *c = mask.data() + k * stride;
            for (int i = 0; i < n; i++) {
                check(std::isfinite(d[i]), "invalid gap");
                c[i] = !s.status && (p.mask ? p.mask[i] != 0 : d[i] - m.min_h < m.threshold);
                s.active += int(c[i]);
            }
            if (!s.status && !s.active) {
                double v = m.min_h + .1 * std::max(*lim.second - m.min_h, 1.e-10);
                for (int i = 0; i < n; i++) {
                    c[i] = d[i] < v;
                    s.active += int(c[i]);
                }
                check(s.active > 0, "empty initial set");
            }
        }
        const int n = inputs.size() * stride;
        gpu(cudaMemcpyAsync(h.p, distances.data(), n * sizeof(double), cudaMemcpyHostToDevice));
        gpu(cudaMemcpyAsync(active.p, mask.data(), n * sizeof(unsigned char),
                            cudaMemcpyHostToDevice));
        gpu(cudaMemcpyAsync(meta.p, desc.data(), capacity * sizeof(Meta), cudaMemcpyHostToDevice));
        gpu(cudaMemcpyAsync(state.p, st.data(), capacity * sizeof(State), cudaMemcpyHostToDevice));
        gpu(cudaMemsetAsync(in.p, 0, nf * capacity * sizeof(double)));
        init<<<dim3(blocks, capacity), block_size>>>(q);
        for (;;) {
            product<true>();
            part<0>();
            direction<<<dim3(blocks, capacity), block_size>>>(q);
            product<false>();
            part<1>();
            part<2>();
            product<false>();
            part<3>();
            gpu(cudaMemcpy(st.data(), state.p, capacity * sizeof(State), cudaMemcpyDeviceToHost));
            if (std::all_of(st.begin(), st.end(), [](auto &x) { return x.status != 0; }))
                break;
        }
        gpu(cudaMemcpy(pressures.data(), press.p, n * sizeof(double), cudaMemcpyDeviceToHost));
        gpu(cudaMemcpy(mask.data(), active.p, n * sizeof(unsigned char), cudaMemcpyDeviceToHost));
        std::vector<Result> result;
        for (size_t k = 0; k < inputs.size(); ++k) {
            auto &p = inputs[k];
            const auto &s = st[k];
            std::copy_n(pressures.data() + k * stride, p.mx * p.my, p.pn);
            std::copy_n(mask.data() + k * stride, p.mx * p.my, p.active);
            result.push_back({s.status, s.steps, s.active, s.err, s.rms, s.first});
        }
        return result;
    }
};
} // namespace normcg
