// CONTACT-rs 的 CUDA 批设备：一次调用求解一组法向问题或一组切向问题。
// 设备对象持有两个工作区池。借用的数组只在本次调用内有效。单设备，同步调用，不可重入。
#include "norm.cuh"
#include "runner.cuh"
#include <cstring>
#include <map>
#include <optional>

extern "C" {
// 两种任务的 status：0 不接（没有求解），1 收敛，2 到迭代上限，3 迭代失败。code 是核里的状态。
struct contact_rs_cuda_normal_job {
    int mx, my, maxcg;
    double dx, dy, g, nu, pen, eps;
    const double *h;           // 未变形距离，x 最快
    const unsigned char *mask; // 初始接触集
    const double *a;           // 影响系数的 (3,3) 平面，未除以 G，零偏移在 (mx,my)
    double *pn;                // 输出：压力
    unsigned char *active;     // 输出：退出时的接触集
    int status, code, steps, count;
    double err, rms, first;
};
struct contact_rs_cuda_tangential_job {
    int mx, my, maxgs, maxin;
    double dx, dy, x0, y0, g, nu, mu, cksi, ceta, cphi, chi, eps;
    const double *pn; // 法向压力，接触集即压力为正的单元
    const double *cs; // InfluenceMatrix::as_fortran_slice()
    // 输出，由调用方清零，只写活动窗口内的单元：面力，滑动单元上的原始滑移，
    // 状态（0 外部，1 黏着，2 滑动）。
    double *px, *py, *sx, *sy;
    unsigned char *state;
    int status, code, steps, calls;
    double dif;
};
}

namespace {
constexpr int declined = 0, solved = 1, at_limit = 2, failed = 3;

// 斑的 FFT 尺寸只由它自己决定：一维取不小于 n 的 base·2^k，FFT 为它的两倍。同批里两维的
// 尺寸档都相同的斑才合成一组，所以一个斑的结果与同批的其他斑无关。
int rung(int n, int base) {
    int r = base;
    while (r < n)
        r *= 2;
    return r;
}
// 法向取 3·2^k，切向的活动窗口取 5·2^k。法向核的网格每维不超过 1024，切向核的 FFT 每维
// 不超过 1024，两种尺寸档因此分别到 768 和 320 为止。
constexpr int normal_base = 3, normal_limit = 768, tangential_base = 5, tangential_limit = 320;
constexpr int batch_limit = 64;

// 键是批长与两维的尺寸，最近使用的在前。满了先释放最久未用的，再建新的。
template <class Solver, size_t Capacity> struct Pool {
    using Key = std::array<int, 3>;
    vector<std::pair<Key, std::unique_ptr<Solver>>> items;
    template <class Make> Solver &get(Key key, Make make) {
        auto it = std::find_if(items.begin(), items.end(),
                               [&](const auto &item) { return item.first == key; });
        if (it == items.end()) {
            if (items.size() == Capacity)
                items.pop_back();
            items.emplace(items.begin(), key, make());
        } else
            std::rotate(items.begin(), it, it + 1);
        return *items.front().second;
    }
};
struct Pools {
    Pool<normcg::Solver, 3> normal;
    Pool<Runner, 5> tangential;
};

using Groups = std::map<std::array<int, 2>, vector<int>>;

void solve(Pools &pools, int count, contact_rs_cuda_normal_job *jobs) {
    Groups groups;
    for (int i = 0; i < count; ++i) {
        auto &j = jobs[i];
        j.status = declined;
        // 不多于 400 格时 NormCG 隔几步才检查接触集（src/normal/solve.rs 的 inner_period），
        // 核里没有这一支。无效的标量留给主机报告。
        if (j.mx < 1 || j.my < 1 || j.mx > normal_limit || j.my > normal_limit ||
            j.mx * j.my <= 400 || j.maxcg < 1 || !(j.eps > 0 && j.eps < 1) ||
            !std::isfinite(j.pen) || !(std::isfinite(j.g) && j.g > 0))
            continue;
        groups[{rung(j.mx, normal_base), rung(j.my, normal_base)}].push_back(i);
    }
    for (const auto &group : groups) {
        const auto &size = group.first;
        const auto &members = group.second;
        for (size_t first = 0; first < members.size(); first += batch_limit) {
            const int b = int(std::min<size_t>(batch_limit, members.size() - first));
            vector<normcg::Input> inputs;
            for (int k = 0; k < b; ++k) {
                const auto &j = jobs[members[first + k]];
                inputs.push_back({j.mx, j.my, j.pen, j.eps, j.g, j.h, j.mask, j.a, nullptr, j.pn,
                                  j.dx, j.dy, j.nu, j.maxcg, j.active});
            }
            auto &solver = pools.normal.get({b, size[0], size[1]}, [&] {
                return std::make_unique<normcg::Solver>(b, size[0], size[1]);
            });
            const auto results = solver.solve(inputs);
            for (int k = 0; k < b; ++k) {
                auto &j = jobs[members[first + k]];
                const auto &r = results[k];
                j.status = r.status == 1 ? solved : r.status == 3 ? at_limit : failed;
                j.code = r.status;
                j.steps = r.steps;
                j.count = r.active;
                j.err = r.err;
                j.rms = r.rms;
                j.first = r.first;
            }
        }
    }
}

void solve(Pools &pools, int count, contact_rs_cuda_tangential_job *jobs) {
    vector<std::optional<Case>> cases(count);
    Groups groups;
    for (int i = 0; i < count; ++i) {
        auto &j = jobs[i];
        j.status = declined;
        const double head[14] = {double(j.mx), double(j.my), j.dx,   j.dy,   j.x0,  j.y0, j.g,
                                 j.nu,         j.mu,         j.cksi, j.ceta, j.cphi, j.chi, j.eps};
        try {
            cases[i].emplace(head, j.pn, j.cs);
        } catch (const std::runtime_error &) {
            continue; // 核不支持的网格、滚动方向或接触区，以及留给主机报告的无效输入
        }
        auto &c = *cases[i];
        if (c.rows > threads || c.w > tangential_limit || c.rows > tangential_limit ||
            j.maxgs < 1 || j.maxin < 1)
            continue;
        c.maxgs = j.maxgs;
        c.maxin = j.maxin;
        groups[{rung(c.w, tangential_base), rung(c.rows, tangential_base)}].push_back(i);
    }
    for (const auto &group : groups) {
        const auto &size = group.first;
        const auto &members = group.second;
        for (size_t first = 0; first < members.size(); first += batch_limit) {
            const int b = int(std::min<size_t>(batch_limit, members.size() - first));
            Batch batch;
            for (int k = 0; k < b; ++k)
                batch.push_back(*cases[members[first + k]]);
            const int nx = 2 * size[0], ny = 2 * size[1];
            auto &runner = pools.tangential.get(
                {b, nx, ny}, [&] { return std::make_unique<Runner>(batch, nx, ny); });
            runner.prepare(batch);
            runner.run();
            for (int k = 0; k < b; ++k) {
                auto &j = jobs[members[first + k]];
                const auto &c = batch[k];
                const auto &s = runner.st[k];
                j.status = s.status == Converged ? solved : s.status == Limit ? at_limit : failed;
                j.code = s.status;
                j.steps = s.steps;
                j.calls = s.calls;
                j.dif = s.dif;
                // 设备上的窗口按列排放，全网格按 x 最快。
                for (int x = 0; x < c.w; ++x)
                    for (int y = 0; y < c.rows; ++y) {
                        const int i = c.loc(x, y);
                        const auto &v = runner.host[k * (runner.g.n / 4) + x * c.rows + y];
                        j.px[i] = v.p.x;
                        j.py[i] = v.p.y;
                        j.sx[i] = v.slip.x;
                        j.sy[i] = v.slip.y;
                        j.state[i] = static_cast<unsigned char>(v.state);
                    }
            }
        }
    }
}

void report(const char *what, char *error, size_t capacity) {
    if (capacity) {
        std::strncpy(error, what, capacity - 1);
        error[capacity - 1] = 0;
    }
}

// 运行出错时工作区可能停在半途，一并丢弃。返回非零，本次交来的任务全部作废。
template <class Job>
int run(void *device, int count, Job *jobs, char *error, size_t capacity) {
    auto &pools = *static_cast<Pools *>(device);
    try {
        solve(pools, count, jobs);
        return 0;
    } catch (const std::exception &e) {
        pools = {};
        report(e.what(), error, capacity);
        return 1;
    }
}
} // namespace

extern "C" {
// 没有可用的设备时返回空指针，原因写进 error。
void *contact_rs_cuda_create(char *error, size_t capacity) try {
    CUDA(cudaFree(nullptr));
    return new Pools;
} catch (const std::exception &e) {
    report(e.what(), error, capacity);
    return nullptr;
}
void contact_rs_cuda_destroy(void *device) { delete static_cast<Pools *>(device); }
int contact_rs_cuda_solve_normal(void *device, int count, contact_rs_cuda_normal_job *jobs,
                                 char *error, size_t capacity) {
    return run(device, count, jobs, error, capacity);
}
int contact_rs_cuda_solve_tangential(void *device, int count,
                                     contact_rs_cuda_tangential_job *jobs, char *error,
                                     size_t capacity) {
    return run(device, count, jobs, error, capacity);
}
}
