// 双精度切向弹性算子。核平面顺序 xx,xy,yx,yy。
// 借用本次调用的单斑压力和影响系数。
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cuda_runtime.h>
#include <cufft.h>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
using std::vector;
using Vec = double2;
using Z = cufftDoubleComplex;
inline void require(bool ok, const std::string &why) {
    if (!ok)
        throw std::runtime_error(why);
}
#define CUDA(op)                                                                                   \
    do {                                                                                           \
        cudaError_t e_ = (op);                                                                     \
        if (e_ != cudaSuccess)                                                                     \
            throw std::runtime_error(std::string(#op) + " " + cudaGetErrorString(e_));             \
    } while (0)
#define FFT(op)                                                                                    \
    do {                                                                                           \
        cufftResult e_ = (op);                                                                     \
        if (e_ != CUFFT_SUCCESS)                                                                   \
            throw std::runtime_error(std::string(#op) + " cuFFT " + std::to_string(e_));           \
    } while (0)
template <class T> struct Device {
    T *p = nullptr;
    size_t size;
    explicit Device(size_t n) : size(n) { CUDA(cudaMalloc(&p, sizeof(T) * n)); }
    Device(const Device &) = delete;
    Device &operator=(const Device &) = delete;
    ~Device() { cudaFree(p); }
    void put(const T *host) {
        CUDA(cudaMemcpyAsync(p, host, sizeof(T) * size, cudaMemcpyHostToDevice));
    }
    void get(T *host) { CUDA(cudaMemcpy(host, p, sizeof(T) * size, cudaMemcpyDeviceToHost)); }
    void clear() { CUDA(cudaMemsetAsync(p, 0, size * sizeof(T))); }
};
struct Case {
    double h[14];
    int mx, my, pot, xmin, ymin, w, rows, nc = 0;
    int maxgs = 0, maxin = 0; // 内层迭代数和外层轮数的上限，由调用方填
    const double *pn, *cs;
    double f(int, int i) const { return pn[i]; }
    double a(int k, int dx, int dy) const {
        constexpr int plane[] = {0, 3, 1, 4}; // Rust InfluenceMatrix::as_fortran_slice
        return cs[(plane[k] * 2 * my + dy + my) * (2 * mx) + dx + mx];
    }
    int loc(int x, int y) const { return xmin + x + (y + ymin) * mx; }
    Case(const double *head, const double *pn, const double *cs) : pn(pn), cs(cs) {
        std::copy_n(head, 14, h);
        require(pn && cs, "missing fields");
        for (double d : h)
            require(std::isfinite(d), "non-finite header");
        require(h[0] >= 3 && h[0] <= 512 && h[1] >= 1 && h[1] <= 512 && h[0] == std::floor(h[0]) &&
                    h[1] == std::floor(h[1]),
                "invalid shape");
        mx = int(h[0]);
        my = int(h[1]);
        pot = mx * my;
        require(h[2] > 0 && h[3] > 0 && h[6] > 0 && h[8] > 0 && h[12] == 0 && h[13] > 0 &&
                    h[13] < 1,
                "requires forward elastic rolling");
        int xmax = -1, ymax = -1;
        xmin = mx;
        ymin = my;
        for (int i = 0; i < pot; ++i) {
            require(std::isfinite(pn[i]) && pn[i] >= 0, "bad normal pressure");
            if (f(0, i) > 0) {
                ++nc;
                xmin = std::min(xmin, i % mx);
                xmax = std::max(xmax, i % mx);
                ymin = std::min(ymin, i / mx);
                ymax = std::max(ymax, i / mx);
            }
        }
        require(nc > 0 && xmin > 0 && xmax < mx - 1, "empty contact or missing rolling guard");
        // 与 Window::enclosing 相同，包含外部单元上的非零面力差。
        --xmin;
        ++xmax;
        w = xmax - xmin + 1;
        rows = ymax - ymin + 1;
        if (1.1 * w * rows > pot) {
            xmin = 0;
            ymin = 0;
            w = mx;
            rows = my;
        }
    }
    Vec rigid(int i) const {
        double dq = h[2], x = h[4] + (i % mx) * dq, y = h[5] + (i / mx) * h[3];
        return {dq * (-y * h[11] + h[9]), dq * ((x + (1. / 6.) * dq) * h[11] + h[10])};
    }
};
inline int padded(int n) {
    for (;; ++n) {
        int t = n;
        for (int p : {2, 3, 5})
            while (t % p == 0)
                t /= p;
        if (t == 1)
            return 2 * n;
    }
}
// 压缩只影响 FFT 的临时数组。面力场、斑参数与频谱始终由原斑号索引。
struct Slots {
    int lane[64]{};
    int patch[64]{};
};
struct Shape {
    const Slots *slots = nullptr;
    int nx, ny, b, n, m;
    Shape(const vector<Case> &v, int x = 0, int y = 0) : b(v.size()) {
        int w = 0, h = 0;
        for (auto &c : v) {
            w = std::max(w, c.w);
            h = std::max(h, c.rows);
        }
        nx = x ? x : padded(w);
        ny = y ? y : padded(h);
        require(b > 0 && b <= 64 && nx >= 2 * w && ny >= 2 * h && nx <= 1024 && ny <= 1024 &&
                    nx % 2 == 0,
                "bad batch or padding");
        n = nx * ny;
        m = (nx / 2 + 1) * ny;
    }
    // 两个面力分量按 [斑号][分量][y][x] 布局。每个斑独立保留材料、频谱。
    __host__ __device__ int index(int k, int x, int y) const {
        return 2 * (slots ? slots->lane[k] : k) * n + y * nx + x;
    }
};
inline int blocks(int n) { return (n + 255) / 256; }
__device__ inline Z mix(Z p, Z q, Z a, Z b) {
    return {p.x * a.x - p.y * a.y + q.x * b.x - q.y * b.y,
            p.x * a.y + p.y * a.x + q.x * b.y + q.y * b.x};
}
__global__ void multiply(Shape g, Z *freq, const Z *kernel) {
    int j = blockIdx.x * blockDim.x + threadIdx.x, k = blockIdx.y;
    if (j >= g.m)
        return;
    int i = k * 2 * g.m + j, l = (g.slots ? g.slots->patch[k] : k) * 4 * g.m + j;
    Z x = freq[i], y = freq[i + g.m];
    freq[i] = mix(x, y, kernel[l], kernel[l + g.m]);
    freq[i + g.m] = mix(x, y, kernel[l + 2 * g.m], kernel[l + 3 * g.m]);
}
struct Plan {
    cufftHandle id;
    Plan(Shape g, int count, bool forward) {
        int shape[] = {g.ny, g.nx}, half[] = {g.ny, g.nx / 2 + 1};
        FFT(cufftPlanMany(&id, 2, shape, forward ? shape : half, 1, forward ? g.n : g.m,
                          forward ? half : shape, 1, forward ? g.m : g.n,
                          forward ? CUFFT_D2Z : CUFFT_Z2D, count * g.b));
    }
    Plan(const Plan &) = delete;
    ~Plan() { cufftDestroy(id); }
};
struct Elastic {
    Shape g;
    Plan forward, reverse;
    Device<double> input, output;
    Device<Z> freq, spectrum;
    // 时域核保留作直接求和的独立基准。核中并入 1/G，逆变换缩放由调用方处理。
    Device<double> spatial;
    Elastic(const vector<Case> &cases, int nx = 0, int ny = 0)
        : g(cases, nx, ny), forward(g, 2, true), reverse(g, 2, false), input(2 * g.b * g.n),
          output(input.size), freq(g.b * 2 * g.m), spectrum(2 * freq.size),
          spatial(2 * input.size), prep(g, 4, true), v(spatial.size) {}
    Plan prep;
    vector<double> v;
    vector<std::array<double, 8>> prev;
    void refresh(const vector<Case> &cases) {
        // 核是零平移、无材料耦合的分片常数弹性核，由网格、窗口、间距和材料决定。
        // 窗口平移不改变相对偏移。
        vector<std::array<double, 8>> key;
        for (auto &c : cases)
            key.push_back({double(c.mx), double(c.my), double(c.w), double(c.rows), c.h[2],
                           c.h[3], c.h[6], c.h[7]});
        if (key == prev)
            return;
        std::fill(v.begin(), v.end(), 0.);
        for (int k = 0; k < g.b; k++) {
            auto &c = cases[k];
            for (int plane = 0; plane < 4; plane++)
                for (int y = 1 - c.rows; y < c.rows; y++)
                    for (int x = 1 - c.w; x < c.w; x++)
                        v[(4 * k + plane) * g.n + ((y + g.ny) % g.ny) * g.nx + (x + g.nx) % g.nx] =
                            c.a(plane, x, y) * (1. / c.h[6]);
        }
        spatial.put(v.data());
        FFT(cufftExecD2Z(prep.id, spatial.p, spectrum.p));
        CUDA(cudaDeviceSynchronize());
        prev = std::move(key);
    }
    void apply() { apply(g, forward, reverse); }
    void apply(Shape batch, const Plan &fwd, const Plan &rev) {
        FFT(cufftExecD2Z(fwd.id, input.p, freq.p));
        multiply<<<dim3(blocks(batch.m), batch.b), 256>>>(batch, freq.p, spectrum.p);
        FFT(cufftExecZ2D(rev.id, freq.p, output.p));
    }
};
