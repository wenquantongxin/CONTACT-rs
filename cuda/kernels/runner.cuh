// GPU GDsteady 的一组斑。主机准备输入、检查各轮的状态、取回逐单元的面力、滑移和状态。
// 线搜索用按列连续排放的临时量，收敛的斑退出 FFT 批次。
#include "active.cuh"
#include "iteration.cuh"

using Batch = vector<Case>;
struct LineWorkspace {
    Device<Vec> dp, dv;
    Device<double> limit;
    // 按列连续排放线搜索的临时量，按斑基址切片。
    Device<Vec> scratch;
    explicit LineWorkspace(size_t n) : dp(n), dv(n), limit(n), scratch(7 * n) {}
    Line view() {
        size_t n = dp.size;
        return {dp.p, dv.p, limit.p, scratch.p, scratch.p + n, scratch.p + 2 * n,
                scratch.p + 3 * n, scratch.p + 4 * n, scratch.p + 5 * n, scratch.p + 6 * n};
    }
};
struct Runner {
    Elastic op;
    Shape g;
    ActiveFft schedule;
    Device<Patch> patches;
    Device<Input> inputs;
    Device<Cell> cells;
    Device<State> states;
    LineWorkspace workspace;
    Device<Value> values;
    vector<Input> init;
    vector<State> st;
    vector<Value> host;
    vector<Patch> data;
    dim3 grid;
    Runner(const Batch &cases, int nx, int ny)
        : op(cases, nx, ny), g(op.g), schedule(op, true), patches(g.b),
          inputs(g.b * (g.n / 4)), cells(inputs.size), states(g.b), workspace(inputs.size),
          values(inputs.size), init(inputs.size), st(g.b), host(inputs.size), data(g.b),
          grid(blocks(g.n / 4), g.b) {}
    void prepare(const Batch &cases) {
        op.refresh(cases);
        // 含累计量 unit_x 和 unit_y，必须逐次清零。
        std::fill(data.begin(), data.end(), Patch{});
        values.clear();
        for (int k = 0; k < g.b; k++) {
            const auto &c = cases[k];
            auto &p = data[k];
            double inv = 1. / c.h[6];
            p.self = {c.a(0, 0, 0) * inv, c.a(1, 0, 0) * inv, c.a(2, 0, 0) * inv,
                      c.a(3, 0, 0) * inv};
            p.w = c.w;
            p.h = c.rows;
            p.nc = c.nc;
            p.pot = c.pot;
            require(p.h <= threads, "patch too tall for line search");
            p.eps = c.h[13];
            p.maxgs = c.maxgs;
            p.maxin = c.maxin;
            p.facnel = double(sqrtf(float(c.pot) / float(c.nc)));
            p.mu = c.h[8];
            for (int x = 0; x < c.w; x++)
                for (int y = 0; y < c.rows; y++) {
                    int i = c.loc(x, y);
                    double pn = c.f(0, i);
                    init[k * (g.n / 4) + p.at(x, y)] = {c.rigid(i), p.mu * pn, pn};
                }
            int cx = std::max(0, c.mx / 2 - 1), cy = std::max(0, c.my / 2 - 1);
            for (int y = 0; y < c.my; y++) {
                int lo = c.mx - 1, hi = 1;
                for (int x = 0; x < c.mx; x++)
                    if (c.f(0, y * c.mx + x) > 0) {
                        lo = std::min(lo, x);
                        hi = std::max(hi, x + 2);
                    }
                Vec sum{};
                for (int x = std::max(0, lo - 1); x < std::min(c.mx, hi); ++x) {
                    sum.x += c.a(0, cx - x, cy - y);
                    sum.y += c.a(3, cx - x, cy - y);
                }
                p.unit_x += sum.x;
                p.unit_y += sum.y;
            }
            p.unit_x = fabs(p.unit_x * inv);
            p.unit_y = fabs(p.unit_y * inv);
        }
    }
    void run() {
        schedule.reset(g);
        patches.put(data.data());
        inputs.put(init.data());
        op.input.clear();
        initialize<<<grid, threads>>>(patches.p, inputs.p, cells.p, states.p, g);
        for (;;) {
            project<<<g.b, 128>>>(patches.p, cells.p, states.p, g, op.input.p);
            schedule.apply();
            auto line = workspace.view();
            gather<<<grid, threads>>>(patches.p, cells.p, states.p, g, op.output.p, line);
            search_step<true><<<g.b, threads>>>(patches.p, cells.p, states.p, g, op.output.p, line);
            accept_step<<<grid, threads>>>(patches.p, cells.p, states.p, g, op.input.p);
            schedule.apply();
            update_partition<<<grid, threads>>>(patches.p, cells.p, states.p, g, op.output.p);
            scale_cells<<<grid, threads>>>(patches.p, cells.p, states.p, g);
            finish_step<<<g.b, threads>>>(patches.p, cells.p, states.p, g);
            states.get(st.data());
            bool again = false, reset = false;
            for (auto &s : st) {
                again |= s.status == Active;
                reset |= s.status == Restart;
            }
            if (reset) {
                restart<true><<<grid, threads>>>(patches.p, cells.p, states.p, g, op.input.p);
                schedule.apply();
                restart<false><<<grid, threads>>>(patches.p, cells.p, states.p, g, op.output.p);
                for (auto &s : st)
                    if (s.status == Restart)
                        s.status = Active;
                states.put(st.data());
            }
            if (!again && !reset)
                break;
            schedule.shrink(g, st);
        }
        collect<<<grid, threads>>>(patches.p, cells.p, values.p, g);
        values.get(host.data());
    }
};
