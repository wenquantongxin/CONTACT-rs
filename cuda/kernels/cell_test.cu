// 单独用 nvcc --fmad=false 编译运行，直接检验设备端的局部求解，不经全场迭代。
#include "cell.cuh"

__global__ void underflow_trial(localcell::Update *out) {
    // 消去旧面力后自由滑移为 (0, 1e-200)，分量非零，平方和下溢为零。
    *out = localcell::solve(make_double2(5., 0.), make_double2(10., 1e-200), 5.,
                            Coef{2., 0., 0., 3.});
}

int main() {
    localcell::Update *out;
    if (cudaMallocManaged(&out, sizeof(*out)) != cudaSuccess)
        return 1;
    underflow_trial<<<1, 1>>>(out);
    const bool ok = cudaDeviceSynchronize() == cudaSuccess && !out->sliding &&
                    out->traction.x == 0. && std::abs(3. * out->traction.y + 1e-200) < 1e-215 &&
                    std::isfinite(out->slip.x) && std::isfinite(out->slip.y);
    return cudaFree(out) == cudaSuccess && ok ? 0 : 1;
}
