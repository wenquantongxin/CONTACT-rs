// GdParams::performance(), 正向、常摩擦、冷启动、等材弹性。
// 对应 src/tangential/gd/mod.rs 与 solve.rs::check_outer。
// Adapted from CONTACT gdsteady.f90, Copyright 2020–2023 Vtech CMCC, Apache-2.0.
#pragma once
#include "search.cuh"

__device__ inline void residual(Cell &c, Coef self, bool prior,
                                bool reuse = false, localcell::Update current = {}) {
    double f = c.slip ? slip_fraction(c.p, c.s, c.bound, self, reuse, current) : -1.;
    // d_ifc=2, d_lin=-1, d_cns=1, d_slp=2.6, pow_s=1。
    c.scale = f >= 0 ? 2.6 * f : fmin(c.slip ? 3. : (prior ? 1. : 2.), 50 * c.scale);
    c.r = c.slip ? mul(mul(c.t, -dot(c.t, c.s)), c.scale) : mul(c.s, -c.scale);
}
// 整个线程块共同检查 max |p − Π(p − s/c)|。任一接触单元超限即可，无须传回最大值。
__device__ inline bool projection_failed(const Patch &p, const Cell *cells, double tol) {
    double diagonal = fmax(p.self.a, p.self.d);
    bool failed = false;
    for (int i = threadIdx.x; i < p.w * p.h; i += blockDim.x) {
        const Cell &v = cells[i];
        if (!v.bound)
            continue;
        Vec trial = sub(v.p, {v.s.x / diagonal, v.s.y / diagonal});
        double norm = sqrt(sq(trial));
        Vec projected = norm > v.bound ? mul(trial, v.bound / norm) : trial;
        if (!(sqrt(sq(sub(v.p, projected))) <= tol)) {
            failed = true;
            break;
        }
    }
    return __syncthreads_or(failed);
}

struct Input {
    Vec ws;
    double bound, pn;
};
__global__ void initialize(const Patch *patches, const Input *in, Cell *all, State *states,
                           Shape g) {
    int k = blockIdx.y, t = blockIdx.x * blockDim.x + threadIdx.x;
    Patch p = patches[k];
    if (!t) {
        State st = {};
        st.beta = 1;
        st.calls = 1;
        states[k] = st;
    }
    if (t >= p.w * p.h)
        return;
    int i = k * (g.n / 4) + t;
    Cell c = {};
    c.ws = c.s = in[i].ws;
    c.bound = in[i].bound;
    c.pn = in[i].pn;
    c.scale = 1.;
    c.t = {0., 1.};
    // 冷启动 dp=0，初次 A·dp 恰为零。
    if (c.bound)
        residual(c, p.self, t >= p.h && in[i - p.h].bound > 0);
    all[i] = c;
}
__global__ void project(const Patch *patches, Cell *all, State *states, Shape g, double *input) {
    int k = blockIdx.x, y = threadIdx.x;
    State &st = states[k];
    if (st.status)
        return;
    Patch p = patches[k];
    Cell *c = all + k * (g.n / 4);
    // 冷启动时 p = 0，投影缺陷门槛中 max(1e−6, facnel·rms(p)) 取下限。
    if (st.calls == 1 && st.it == 0) {
        bool nonzero = false;
        for (int i = y; i < p.w * p.h; i += blockDim.x)
            nonzero |= !(fabs(c[i].r.x) < tiny && fabs(c[i].r.y) < tiny);
        if (!__syncthreads_or(nonzero) && !projection_failed(p, c, 5. * p.eps * 1.e-6)) {
            if (!y) {
                st.status = Converged;
                st.difid = 1.;
            }
            return;
        }
    }
    bool down = st.beta <= 0.05 && !st.was_down;
    __syncthreads();
    if (!y) {
        st.was_down = down;
        if (down)
            st.down++;
    }
    for (; y < p.h; y += blockDim.x) {
        // 分组先读相互独立的输入，再按 x 递减的原次序递推。最后一组仅访问合法列。
        Vec up{}, upstream_r{};
        bool upstream_contact = false;
        constexpr int cols = 4;
        struct Column {
            Vec t, r;
            double bound;
            bool slip;
        };
        for (int end = p.w - 1; end >= 0; end -= cols) {
            Column col[cols];
#pragma unroll
            for (int d = 0; d < cols; d++) {
                const Cell &v = c[p.at(max(end - d, 0), y)];
                col[d] = {v.t, v.r, v.bound, v.slip};
            }
#pragma unroll
            for (int d = 0; d < cols; d++) {
                if (end < d)
                    break;
                int i = p.at(end - d, y), j = g.index(k, end - d, y);
                const auto &v = col[d];
                Vec next{};
                if (v.bound > 0) {
                    if (v.slip) {
                        double vt = dot(v.t, v.r);
                        next = mul(v.t, copysign(fmin(fabs(vt), 1000 * v.bound), vt));
                    } else {
                        next = add(up, v.r);
                        if (down && upstream_contact)
                            next = sub(next, upstream_r);
                    }
                }
                Vec dv = (v.bound && !v.slip && !down) ? v.r : sub(next, up);
                c[i].v = next;
                c[i].dv = dv;
                upstream_contact = v.bound > 0;
                upstream_r = v.r;
                up = next;
                input[j] = dv.x;
                input[j + g.n] = dv.y;
            }
        }
    }
}
__global__ void accept_step(const Patch *patches, Cell *all, const State *states, Shape g,
                            double *input) {
    int k = blockIdx.y, i = blockIdx.x * blockDim.x + threadIdx.x;
    if (states[k].status)
        return;
    Patch p = patches[k];
    if (i >= p.h * p.w)
        return;
    Cell &v = all[k * (g.n / 4) + i];
    Vec next = v.bound ? v.trial : Vec{};
    v.delta = sq(sub(next, v.p));
    v.p = next;
    if (v.bound)
        v.t = tangent(unit(next));
    Vec up = (i + p.h < p.w * p.h && (&v)[p.h].bound) ? (&v)[p.h].trial : Vec{};
    v.dp = sub(next, up);
    int j = g.index(k, i / p.h, i % p.h);
    input[j] = v.dp.x;
    input[j + g.n] = v.dp.y;
}
__global__ void update_partition(const Patch *patches, Cell *all, const State *states, Shape g,
                                 const double *out) {
    int k = blockIdx.y, i = blockIdx.x * blockDim.x + threadIdx.x;
    if (states[k].status)
        return;
    Patch p = patches[k];
    if (i >= p.h * p.w)
        return;
    Cell &v = all[k * (g.n / 4) + i];
    if (!v.bound)
        return;
    int j = g.index(k, i / p.h, i % p.h);
    v.s = add(v.ws, {out[j] / g.n, out[j + g.n] / g.n});
    bool old = v.slip;
    localcell::Update opt{};
    v.slip = new_slip(old, v.p, v.s, {v.t.y, -v.t.x}, v.scale, v.bound, p.self, opt);
    v.changed = old != v.slip;
    // 滑动点缩放不访问邻点。若本轮保持滑动，new_slip 一定已经得到 opt。
    if (v.slip)
        residual(v, p.self, false, old, opt);
}
// 分区全部更新后再读尾侧邻点。逐格局部求解不占用归约块。
__global__ void scale_cells(const Patch *patches, Cell *all, const State *states, Shape g) {
    int k = blockIdx.y, i = blockIdx.x * blockDim.x + threadIdx.x;
    if (states[k].status)
        return;
    Patch p = patches[k];
    if (i >= p.h * p.w)
        return;
    Cell *c = all + k * (g.n / 4);
    if (c[i].bound && !c[i].slip)
        residual(c[i], p.self, i >= p.h && c[i - p.h].bound && !c[i - p.h].slip);
}
__global__ void finish_step(const Patch *patches, Cell *all, State *states, Shape g) {
    int k = blockIdx.x, t = threadIdx.x;
    State &st = states[k];
    if (st.status)
        return;
    Patch p = patches[k];
    int n = p.w * p.h;
    Cell *c = all + k * (g.n / 4);
    Sums<4> sums{};
    for (int i = t; i < n; i += threads) {
        Cell &v = c[i];
        if (!v.bound)
            continue;

        sums.x[0] += v.delta;
        sums.x[1] += sq(v.p);
        sums.x[2] += sq(v.r);
        sums.x[3] += v.changed;
    }
    sums = reduce(sums);
    __shared__ bool stop;
    __shared__ double projection_tol;
    if (!t) {
        ++st.it;
        ++st.steps;
        double fac = st.beta >= 0.1 ? 1. : (st.beta >= 0.001 ? 0.1 / st.beta : 100.);
        st.dif = p.facnel * sqrt(sums.x[0] / (2 * p.pot)) * fac;
        st.difid = p.eps * fmax(1.e-6, p.facnel * sqrt(sums.x[1] / (2 * p.pot)));
        if (st.it == 1)
            st.first = st.dif;
        stop = (sums.x[3] == 0 && st.dif <= st.difid) || st.it >= p.maxgs;
        if (!isfinite(st.dif) || !isfinite(st.difid) || !isfinite(sums.x[2])) {
            st.status = Invalid;
            stop = false;
        }
        if (stop) {
            double conv = 1.;
            if (st.dif * st.first > 0 && st.it > 1)
                conv = exp(log(st.dif / st.first) / (st.it - 1));
            double diagonal = fmax(p.self.a, p.self.d);
            double res = sqrt(sums.x[2] / (2 * p.nc)) / diagonal;
            bool shrinking = conv < 1. - tiny;
            double tau = shrinking ? 5 * st.difid / (1. - conv) : 5 * st.difid;
            if (((sums.x[3] > 0 || (st.dif > st.difid && conv > 1.)) && st.it >= p.maxgs) ||
                (shrinking && res > tau))
                st.status = Stalled;
            else if (st.dif > st.difid)
                st.status = Limit;
            else
                projection_tol = 10. * tau;
        }
    }
    __syncthreads();
    if (!stop || st.status)
        return;
    // 此处仅剩划分不变且 dif ≤ difid 的收敛候选。达到上限但未收敛时不作此检查。
    if (projection_failed(p, c, projection_tol)) {
        if (!t)
            st.status = Stalled;
        return;
    }
    // T5 与 T7。若 T5 拉回，则先重新求 A·dp 再开始下一轮。
    bool change = false;
    double tol = sqrt(2.) * st.dif;
    for (int i = t; i < n; i += threads) {
        Cell &v = c[i];
        if (!v.bound || v.slip)
            continue;
        double norm = sqrt(sq(v.p));
        if (norm >= v.bound + tol) {
            change = v.slip = true;
            v.p = {v.p.x * p.mu * v.pn / norm, v.p.y * p.mu * v.pn / norm};
        }
    }
    bool t5 = __syncthreads_or(change);
    if (!t5) {
        for (int i = t; i < n; i += threads) {
            Cell &v = c[i];
            if (!v.bound || !v.slip)
                continue;
            double limit = 2 * st.dif * p.unit_x * fabs(v.p.x) +
                           2 * st.dif * p.unit_y * fabs(v.p.y) +
                           st.dif * (fabs(v.s.x) + fabs(v.s.y));
            if (dot(v.s, v.p) > limit) {
                v.slip = false;
                change = true;
            }
        }
    }
    bool repeat = __syncthreads_or(change);
    if (!repeat) {
        if (!t)
            st.status = Converged;
        return;
    }
    if (__syncthreads_or(st.calls >= p.maxin)) {
        if (!t)
            st.status = Limit;
        return;
    }
    for (int i = t; i < n; i += threads) {
        Cell &v = c[i];
        v.dp = sub(v.p, i + p.h < n ? c[i + p.h].p : Vec{});
        v.t = tangent(unit(v.p));
        v.scale = 1.;
        // T5 只作同方向极小拉回。随后的新滑动点须用新位移初始化。
    }
    if (!t) {
        ++st.calls;
        st.it = 0;
        st.beta = 1.;
        st.was_down = false;
        st.status = Restart;
    }
}

// 外层发生改变时只为需要重启的斑重构输入，其余斑的下一步会覆盖输入。
template <bool write>
__global__ void restart(const Patch *patches, Cell *all, const State *states, Shape g,
                        double *space) {
    int k = blockIdx.y, i = blockIdx.x * blockDim.x + threadIdx.x;
    if (states[k].status != Restart)
        return;
    Patch p = patches[k];
    if (i >= p.h * p.w)
        return;
    Cell *v = all + k * (g.n / 4) + i;
    int j = g.index(k, i / p.h, i % p.h);
    if (write) {
        space[j] = v->dp.x;
        space[j + g.n] = v->dp.y;
    } else if (v->bound) {
        v->s = add(v->ws, {space[j] / g.n, space[j + g.n] / g.n});
        residual(*v, p.self, i >= p.h && v[-p.h].bound && !v[-p.h].slip);
    }
}
struct Value {
    Vec p, slip;
    int state;
};
__global__ void collect(const Patch *patches, const Cell *all, Value *values, Shape g) {
    int k = blockIdx.y, i = blockIdx.x * blockDim.x + threadIdx.x;
    Patch p = patches[k];
    if (i >= p.h * p.w)
        return;
    int j = k * (g.n / 4) + i;
    const Cell &v = all[j];
    values[j] = {v.p, v.slip ? v.s : Vec{}, !v.bound ? 0 : (v.slip ? 2 : 1)};
}
