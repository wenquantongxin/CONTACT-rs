// 单独用 nvcc --fmad=false 编译运行，直接检验局部求解与收敛核对，不经全场迭代。
#include "iteration.cuh"
#include <cstdio>

__global__ void local_trial(double y, localcell::Update *out) {
    // 消去旧面力后自由滑移为 (0, y)，模长为零，包含平方和下溢的情形。
    *out = localcell::solve(make_double2(5., 0.), make_double2(10., y), 5.,
                            Coef{2., 0., 0., 3.});
}

__global__ void audit_trial(Patch p, const Cell *cells, bool *out) {
    bool failed = corrections_failed(p, cells, 0.98, 0.98 / sqrt(2.));
    if (!threadIdx.x)
        *out = failed;
}

static bool check_audit(Cell *cells, bool *out) {
    // 每行一格。第一行和第二行的修正分别为 x0、x1，其余行均为零。
    // 反号消去合力，孤立的峰值以其余 127 行稀释均方根。
    struct Trial {
        const char *name;
        int rows;
        double x0, x1;
        bool reject;
    };
    const Trial trials[] = {
        {"control", 2, 1.e-4, 1.e-4, false},
        {"force", 2, 3.e-4, 3.e-4, true},
        {"rms", 2, 6.e-4, -6.e-4, true},
        {"peak", 128, 2.5e-3, 0., true},
    };
    Patch p{};
    p.w = 1;
    p.self = {1., 0., 0., 1.};
    p.eps = 1.e-5;
    bool ok = true;
    for (const auto &trial : trials) {
        p.h = p.nc = p.pot = trial.rows;
        for (int i = 0; i < trial.rows; ++i) {
            cells[i] = Cell{};
            cells[i].bound = 1.;
            cells[i].p.x = 0.98;
        }
        cells[0].s.x = trial.x0;
        cells[1].s.x = trial.x1;
        for (int threads : {128, 256}) {
            audit_trial<<<1, threads>>>(p, cells, out);
            if (cudaDeviceSynchronize() != cudaSuccess)
                return false;
            if (*out != trial.reject) {
                std::fprintf(stderr, "corrections_failed: %s (%d threads)\n", trial.name, threads);
                ok = false;
            }
        }
    }
    return ok;
}

int main() {
    struct Results {
        localcell::Update local;
        Cell cells[128];
        bool failed;
    };
    Results *r;
    if (cudaMallocManaged(&r, sizeof(*r)) != cudaSuccess)
        return 1;
    bool ok = true;
    for (double y : {0., 1.e-200}) {
        local_trial<<<1, 1>>>(y, &r->local);
        const auto &u = r->local;
        ok &= cudaDeviceSynchronize() == cudaSuccess && !u.sliding && u.traction.x == 0. &&
              std::abs(3. * u.traction.y + y) <= y * 1.e-15 &&
              std::isfinite(u.slip.x) && std::isfinite(u.slip.y);
    }
    ok &= check_audit(r->cells, &r->failed);
    return cudaFree(r) == cudaSuccess && ok ? 0 : 1;
}
