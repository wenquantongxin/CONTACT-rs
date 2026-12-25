// 设备侧线搜索。对应 src/tangential/gd/search.rs，试探只读 q=A·dv。
// Adapted from CONTACT gdsteady.f90, Copyright 2020–2023 Vtech CMCC, Apache-2.0.
#pragma once
#include "cell.cuh"
#include "elastic.cuh"

constexpr double tiny = 1.e-12;
constexpr int threads = 256;
__device__ inline Vec add(Vec a, Vec b) { return {a.x + b.x, a.y + b.y}; }
__device__ inline Vec sub(Vec a, Vec b) { return {a.x - b.x, a.y - b.y}; }
__device__ inline Vec mul(Vec a, double v) { return {a.x * v, a.y * v}; }
__device__ inline double dot(Vec a, Vec b) { return a.x * b.x + a.y * b.y; }
__device__ inline double sq(Vec a) { return dot(a, a); }
__device__ inline Vec unit(Vec a) {
    double d = atan2(a.y, a.x);
    return {cos(d), sin(d)};
}
__device__ inline Vec tangent(Vec a) { return {-a.y, a.x}; }

struct Cell {
    Vec p, s, t, r, v, q, dp, dv, trial, ws;
    double bound, scale, delta, pn;
    bool slip, changed;
};
struct Patch {
    Coef self;
    double eps, facnel, mu, unit_x, unit_y;
    int w, h, nc, pot, maxgs, maxin;
    // 单独的转置存储，扫一行的线程在同一 x 上访问相邻 y。
    __host__ __device__ int at(int x, int y) const { return x * h + y; }
};
enum Code {
    Active = 0,
    Converged = 1,
    Stalled = 2,
    SearchFailed = 3,
    Invalid = 4,
    Limit = 5,
    Restart = 6
};
struct State {
    double alpha0, alpha, beta, first, dif, difid;
    int it, steps, calls, trials, down, status;
    bool was_down;
};
struct Sample {
    double a, rho, d;
};
struct Search {
    Sample table[99], x, w, v;
    double lo, hi, prev, older, alpha;
    bool bracket;
    __device__ void update(Sample u) {
        if (u.rho <= x.rho) {
            if (u.a >= x.a)
                lo = x.a;
            else
                hi = x.a;
            v = w;
            w = x;
            x = u;
        } else {
            if (u.a < x.a)
                lo = u.a;
            else
                hi = u.a;
            if (u.rho <= w.rho || w.a == x.a) {
                v = w;
                w = u;
            } else if (u.rho <= v.rho || v.a == x.a || v.a == w.a)
                v = u;
        }
    }
    __device__ double advance() {
        double mid = 0.5 * (lo + hi), tol = 0.001 * fabs(x.a) + tiny;
        if (fabs(x.a - mid) <= 2 * tol - 0.5 * (hi - lo))
            return alpha;
        double r = (x.a - w.a) * (x.rho - v.rho), q = (x.a - v.a) * (x.rho - w.rho);
        double p = (x.a - v.a) * q - (x.a - w.a) * r;
        q = 2 * (q - r);
        if (q > 0)
            p = -p;
        q = fabs(q);
        double d;
        if (fabs(p) < fabs(0.5 * q * older) && p > q * (lo - x.a) && p < q * (hi - x.a) &&
            fabs(older) > tol) {
            d = p / q;
            if (x.a + d - lo < 2 * tol || hi - (x.a + d) < 2 * tol)
                d = copysign(tol, mid - x.a);
        } else {
            prev = x.a >= mid ? lo - x.a : hi - x.a;
            d = 0.381966 * prev;
        }
        older = prev;
        prev = d;
        return x.a + d;
    }
    // 0 继续，1 找到区间内的步长，-1 要求由调用方重新求解。
    __device__ int consider(int j, Sample u, double initial) {
        if (!isfinite(u.rho))
            return -1;
        int i = j - 1;
        while (i > 0 && table[i - 1].a >= alpha) {
            table[i] = table[i - 1];
            --i;
        }
        table[i] = u;
        if (bracket)
            update(u);
        else
            for (i = 1; i < j - 1; i++) {
                auto a = table[i - 1], b = table[i], c = table[i + 1];
                if (b.rho <= fmin(a.rho, c.rho)) {
                    bracket = true;
                    lo = a.a;
                    hi = c.a;
                    x = b;
                    w = a.rho < c.rho ? a : c;
                    v = a.rho < c.rho ? c : a;
                    prev = x.a - w.a;
                    older = w.a - v.a;
                    break;
                }
            }
        if (j == 99) {
            if (!bracket)
                return -1;
            Sample best = table[0];
            for (i = 1; i < j; i++)
                if (table[i].rho < best.rho)
                    best = table[i];
            alpha = best.a;
            return 1;
        }
        double last = alpha;
        if (bracket)
            alpha = advance();
        else if (j == 1)
            alpha = 0.6 * initial;
        else {
            bool right = table[j - 1].rho < table[0].rho;
            i = right ? j - 2 : 0;
            auto a = table[i], b = table[i + 1];
            double da = b.a - a.a, sign = right ? 1. : -1., step = 3 * sign * da;
            double origin = right ? b.a : a.a;
            alpha = origin + (j < 3 ? fmin(step, -sign * a.d / ((b.d - a.d) / da)) : step);
        }
        if (!isfinite(alpha))
            return -1;
        if (fabs(alpha - last) < 0.001 * fmax(fabs(alpha), fabs(last)))
            return bracket ? 1 : -1;
        return 0;
    }
};

template <int N> struct Sums {
    double x[N];
};
// 固定树形归约。每斑一个线程块，无跨斑原子累加。
template <int N> __device__ Sums<N> reduce(Sums<N> v) {
    __shared__ Sums<N> shared[threads / 32];
    int t = threadIdx.x;
#pragma unroll
    for (int off = 16; off > 0; off >>= 1)
#pragma unroll
        for (int j = 0; j < N; j++)
            v.x[j] += __shfl_down_sync(0xffffffff, v.x[j], off);
    if (!(t % 32))
        shared[t / 32] = v;
    __syncthreads();
    if (t < 32) {
        // project 用 128 个线程，finish_step 等用 256 个。未参与的 warp 补零。
        v = t < blockDim.x / 32 ? shared[t] : Sums<N>{};
#pragma unroll
        for (int off = threads / 64; off > 0; off >>= 1)
#pragma unroll
            for (int j = 0; j < N; j++)
                v.x[j] += __shfl_down_sync(0xffffffff, v.x[j], off);
    }
    __syncthreads();
    return v; // 仅线程 0 读取总和
}

// 每列递推依赖上游压力。只在本行内传播，空隙处清零。
// 非紧凑路径由整个线程块合装一条带。
// 试探时只需保存滑移单元的方向，最后一次才保存所有面力。
constexpr int tile = 1536;
// 同一轮线搜索反复读取这三列。单独连续存储，避免按 Cell 的大跨度访存。
struct Line {
    Vec *dp, *dv;
    double *limit;
    Vec *trial, *s, *q, *factor;
    Vec *rr, *ss, *sq0;
    __device__ Line at(int i) const {
        return {dp + i, dv + i, limit + i, trial + i, s + i, q + i, factor + i,
                rr + i, ss + i, sq0 + i};
    }
};

// 上游值只在本行传播。试探只写滑动单元，接受时才写入全部接触面力。
__device__ inline void clip_one(int j, Vec inc, double limit, bool last, Cell *cells, Line line,
                                Vec &up, bool &ok) {
    if (limit == 0.) {
        up = {};
        return;
    }
    Vec next = add(up, inc);
    double len2 = sq(next);
    if (limit < 0. || len2 >= limit * limit) {
        if (len2 == 0. || !isfinite(len2))
            ok = false;
        next = mul(next, fabs(limit) * rsqrt(len2));
    }
    if (last)
        cells[j].trial = next;
    else if (limit < 0.)
        line.trial[j] = next;
    up = next;
}

// 一个线程处理一行。整束线程沿连续的 y 取数，再严格按 x 递减的次序投影。
template <int N>
__device__ bool clip_rows(Patch p, Cell *cells, double alpha, bool last, Line line) {
    const int t = threadIdx.x;
    bool ok = true;
    if (t < p.h) {
        Vec up{};
        int top = (p.w - 1) * p.h + t;
        for (; top >= (N - 1) * p.h; top -= N * p.h) {
            Vec inc[N];
            double lim[N];
#pragma unroll
            for (int r = 0; r < N; ++r) {
                const int j = top - r * p.h;
                inc[r] = add(line.dp[j], mul(line.dv[j], alpha));
                lim[r] = line.limit[j];
            }
#pragma unroll
            for (int r = 0; r < N; ++r)
                clip_one(top - r * p.h, inc[r], lim[r], last, cells, line, up, ok);
        }
        for (int j = top; j >= 0; j -= p.h)
            clip_one(j, add(line.dp[j], mul(line.dv[j], alpha)), line.limit[j], last, cells,
                     line, up, ok);
    }
    return __syncthreads_and(ok);
}

template <bool packed>
__device__ bool clip(Patch p, Cell *cells, double alpha, bool last, Line line) {
    if constexpr (packed)
        return clip_rows<8>(p, cells, alpha, last, line);
    __shared__ Vec inc[tile];
    __shared__ double lim[tile];
    int t = threadIdx.x;
    bool ok = true;
    Vec up{};
    int stride = (tile / p.h) * p.h;
    for (int end = p.w * p.h; end > 0;) {
        int start = max(0, end - stride);
        for (int i = t; i < end - start; i += threads) {
            int j = start + i;
            const Cell &c = cells[j];
            inc[i] = add(c.dp, mul(c.dv, alpha));
            lim[i] = c.slip ? -c.bound : c.bound;
        }
        __syncthreads();
        if (t < p.h) {
            for (int i = end - start - p.h + t; i >= 0; i -= p.h) {
                double v = lim[i];
                if (v == 0.) {
                    up = {};
                    continue;
                }
                Vec next = add(up, inc[i]);
                double len2 = sq(next);
                if (v < 0. || len2 >= v * v) {
                    if (len2 == 0. || !isfinite(len2))
                        ok = false;
                    next = mul(next, fabs(v) * rsqrt(len2));
                }
                if (last || v < 0.)
                    cells[start + i].trial = next;
                up = next;
            }
        }
        __syncthreads();
        end = start;
    }
    return __syncthreads_and(ok);
}
template <bool slope, bool packed>
__device__ void evaluate(const Cell &c, Line line, int i, double a, Sums<6> &sum) {
    Vec s = packed ? line.s[i] : c.s, q = packed ? line.q[i] : c.q;
    double d2 = packed ? line.factor[i].x : c.scale * c.scale;
    if (packed || c.slip) {
        Vec trial = packed ? line.trial[i] : c.trial;
        Vec n = mul(trial, rsqrt(sq(trial)));
        double sn = dot(s, n);
        if (sn <= 0) {
            Vec t = tangent(n);
            double st = dot(s, t), qt = dot(q, t);
            if constexpr (slope) {
                double vt = packed ? line.factor[i].y : dot(c.v, c.t);
                double bound = packed ? -line.limit[i] : c.bound;
                double d = bound * vt / (fmax(bound * bound, tiny) + a * a * (vt * vt));
                double rt = -st, qn = dot(q, n);
                sum.x[2] -= 2 * d2 * (rt * qt - rt * sn * d);
                sum.x[3] -= 2 * d2 * (-qt * qt + qt * sn * d - rt * qn * d);
                sum.x[4] -= 2 * d2 * (qt * qn * d);
            }
            double f = st + a * qt;
            sum.x[5] += d2 * (f * f);
            return;
        }
    }
    if constexpr (slope) {
        sum.x[0] += 2 * d2 * dot(s, q);
        sum.x[1] += 2 * d2 * sq(q);
    }
    sum.x[5] += d2 * sq(add(s, mul(q, a)));
}

// 仅前两个试探点需要导数。后续 Brent 搜索只读目标值，保留同一归约树。
template <bool slope, bool packed>
__device__ Sums<6> merit(const Cell *cells, Line line, int n, double a, int count,
                         const int *list, unsigned long long bits) {
    Sums<6> e{};
    int t = threadIdx.x;
    // 大滑移区在原线程内压缩。依次访问 t、t+256、… 上置位的下标，
    // 不改变每个线程的加法次序或跨线程的归约树。更大窗口回到逐点遍历。
    if (packed && count > 1536 && n <= 64 * threads) {
        while (bits) {
            int i = t + threads * (__ffsll(bits) - 1);
            evaluate<slope, packed>(cells[i], line, i, a, e);
            bits &= bits - 1;
        }
    } else if (count > 1536) {
        for (int i = t; i < n; i += threads)
            if (packed ? line.limit[i] < 0 : cells[i].slip)
                evaluate<slope, packed>(cells[i], line, i, a, e);
    } else {
        for (int z = t; z < count; z += threads)
            evaluate<slope, packed>(cells[list[z]], line, list[z], a, e);
    }
    if constexpr (slope)
        return reduce(e);
    e.x[5] = reduce(Sums<1>{{e.x[5]}}).x[0];
    return e;
}
// 另用多线程块将重复读取的数据整理成连续数组，投影自身的按行递推不承担额外写入。
__global__ void gather(const Patch *patches, Cell *all, const State *states, Shape g,
                       const double *out, Line data) {
    int k = blockIdx.y, i = blockIdx.x * blockDim.x + threadIdx.x;
    if (states[k].status)
        return;
    Patch p = patches[k];
    if (i >= p.h * p.w)
        return;
    int j = k * (g.n / 4) + i;
    Cell &c = all[j];
    data.dp[j] = c.dp;
    data.dv[j] = c.dv;
    data.limit[j] = c.slip ? -c.bound : c.bound;
    if (c.bound) {
        int a = g.index(k, i / p.h, i % p.h);
        c.q = {out[a] / g.n, out[a + g.n] / g.n};
        // 单元内计算仍按原次序，跨单元求和留在每斑的原有归约树。
        double d = c.scale * c.scale;
        data.rr[j] = {sq(c.r), dot(c.r, c.q) * c.scale};
        data.ss[j] = {sq(mul(c.q, c.scale)), c.slip ? 0. : d * sq(c.s)};
        if (!c.slip)
            data.sq0[j] = {2 * d * dot(c.s, c.q), d * sq(c.q)};
        // merit 只在滑移点调用。dp、dv、q 的结合顺序保持原样。
        if (c.slip) {
            data.s[j] = c.s;
            data.q[j] = c.q;
            data.factor[j] = {c.scale * c.scale, dot(c.v, c.t)};
        }
    }
}
template <bool packed>
__global__ void search_step(const Patch *patches, Cell *all, State *states, Shape g,
                            const double *out, Line data) {
    const int k = blockIdx.x, t = threadIdx.x;
    State &state = states[k];
    if (state.status)
        return;
    const Patch p = patches[k];
    Cell *cells = all + k * (g.n / 4);
    Line line = packed ? data.at(k * (g.n / 4)) : Line{};
    Sums<6> sums{};
    unsigned long long bits = 0;
    // 粘着项对试探步长是二次多项式。先按斑归约系数，只对滑动点重复计算。
    // 方向用向量归一化。此处与 CPU 三角函数路径数学等价，舍入不同。
    __shared__ int slip_list[1536];
    for (int i = t; i < p.w * p.h; i += threads) {
        if constexpr (packed) {
            double bound = line.limit[i];
            if (bound < 0. && i < 64 * threads)
                bits |= 1ULL << (i / threads);
            if (bound) {
                Vec r = line.rr[i], s = line.ss[i];
                sums.x[0] += r.x;
                sums.x[1] += r.y;
                sums.x[2] += s.x;
                if (bound > 0) {
                    Vec q = line.sq0[i];
                    sums.x[3] += s.y;
                    sums.x[4] += q.x;
                    sums.x[5] += q.y;
                }
            }
            continue;
        }
        Cell &c = cells[i];
        if (!c.bound)
            continue;

        if constexpr (!packed) {
            int j = g.index(k, i / p.h, i % p.h);
            c.q = {out[j] / g.n, out[j + g.n] / g.n};
        }
        sums.x[0] += sq(c.r);
        sums.x[1] += dot(c.r, c.q) * c.scale;
        sums.x[2] += sq(mul(c.q, c.scale));
        if (!c.slip) {
            double d = c.scale * c.scale;
            sums.x[3] += d * sq(c.s);
            sums.x[4] += 2 * d * dot(c.s, c.q);
            sums.x[5] += d * sq(c.q);
        }
    }
    sums = reduce(sums);
    // 每个 warp 扫一段连续下标。按段编号和 lane 编号稳定压缩，保留原归约树。
    // 仍用 1536 作分界。超过时 merit 依然按原全斑下标和线程号归约。
    constexpr int warps = threads / 32;
    __shared__ int counts[warps];
    int warp = t / 32, lane = t % 32;
    int n = p.w * p.h, words = (n + 31) / 32;
    int begin = 32 * (words * warp / warps), end = 32 * (words * (warp + 1) / warps);
    int count = 0;
    for (int base = begin; base < end; base += 32) {
        int i = base + lane;
        bool slip = i < n && (packed ? line.limit[i] < 0 : cells[i].slip);
        count += __popc(__ballot_sync(0xffffffff, slip));
    }
    if (!lane)
        counts[warp] = count;
    __syncthreads();
    int slip_count = 0, pos = 0;
#pragma unroll
    for (int w = 0; w < warps; ++w) {
        if (w < warp)
            pos += counts[w];
        slip_count += counts[w];
    }
    if (slip_count > 0 && slip_count <= 1536) {
        for (int base = begin; base < end; base += 32) {
            int i = base + lane;
            bool slip = i < n && (packed ? line.limit[i] < 0 : cells[i].slip);
            unsigned mask = __ballot_sync(0xffffffff, slip);
            if (slip)
                slip_list[pos + __popc(mask & ((1u << lane) - 1))] = i;
            pos += __popc(mask);
        }
    }
    __syncthreads();
    __shared__ Search search;
    __shared__ int status;
    if (!t) {
        state.alpha0 = state.it == 0 ? sums.x[0] / sums.x[1] : 0.5 * (state.alpha0 + state.alpha);
        search.alpha = 0;
        search.bracket = false;
    }
    __syncthreads();
    for (int j = 1; j <= 99; j++) {
        double a = search.alpha;
        if ((!packed || slip_count) && !clip<packed>(p, cells, a, false, line)) {
            if (!t)
                state.status = Invalid;
            return;
        }
        Sums<6> e{};
        if (!packed || slip_count) {
            e = (!packed || j <= 2)
                    ? merit<true, packed>(cells, line, p.w * p.h, a, slip_count, slip_list, bits)
                    : merit<false, packed>(cells, line, p.w * p.h, a, slip_count, slip_list, bits);
        } else {
            // 全黏着时没有 clip 或归约提供的屏障。所有线程必须先读完上一轮
            // 的 status 和本轮的 alpha，线程 0 才能覆盖这两个共享值。
            __syncthreads();
        }
        if (!t) {
            e.x[0] += sums.x[4];
            e.x[1] += 2 * sums.x[5];
            e.x[5] += sums.x[3] + a * (sums.x[4] + a * sums.x[5]);
            ++state.trials;
            double deriv =
                (!packed || j <= 2) ? e.x[0] + e.x[2] + a * (e.x[1] + e.x[3]) + a * a * e.x[4] : 0.;
            status = search.consider(j, {a, e.x[5], deriv}, state.alpha0);
        }
        __syncthreads();
        if (status != 0)
            break;
    }
    if (status != 1 || !clip<packed>(p, cells, search.alpha, true, line)) {
        if (!t)
            state.status = SearchFailed;
        return;
    }
    if (!t) {
        state.alpha = search.alpha;
        state.beta = search.alpha * sqrt(sums.x[2]) / sqrt(sums.x[0]);
        if (!isfinite(state.beta))
            state.status = Invalid;
    }
}
