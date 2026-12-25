#pragma once

#include <cmath>
#include <cuda_runtime.h>

// GDsteady 等材弹性单元，参考 src/tangential/{element.rs,gd/mod.rs}。
// 对应 CONTACT 的 plstrc 与 gdsteady.f90，Copyright 2020–2023 Vtech CMCC，Apache-2.0。
// 仅用于接触单元，bound = μ·pn > 0。自身项为 cs(0,0)/G，保留交叉项。
// 编译用 --fmad=false。三角函数的末位仍可能与 CPU 不同。
struct Coef {
    double a, b, c, d;
};

namespace localcell {

constexpr double pi = 0x1.921fb54442d18p+1;
constexpr double tau = 2.0 * pi;

__device__ inline double dot2(double2 p, double2 q) { return p.x * q.x + p.y * q.y; }

__device__ inline double wrap(double a) { return fabs(a) >= pi ? a - round(a / tau) * tau : a; }

__device__ inline double2 slip_at(double2 s0, Coef k, double2 p) {
    return make_double2(s0.x + k.a * p.x + k.b * p.y, s0.y + k.c * p.x + k.d * p.y);
}

struct Update {
    double2 traction;
    double2 slip;
    bool sliding;
};

__device__ inline Update adhesion(double2 old, double2 s, double2 free, Coef k) {
    const double inv = 1. / (k.a * k.d - k.b * k.c);
    const double2 adh = make_double2(old.x + (-k.d * s.x + k.b * s.y) * inv,
                                     old.y + (k.c * s.x - k.a * s.y) * inv);
    return {adh, slip_at(free, k, adh), false};
}

// 旧状态为滑动，局部容差 1e-6、松弛系数为 1。M=0 的尝试序列为 S、P、H、S。
// 塑性尝试必失败且不改变数据，第四次的滑动解等于第一次的解。
__device__ inline Update solve(double2 old, double2 s, double g, Coef k) {
    const double x = s.x - k.a * old.x - k.b * old.y;
    const double y = s.y - k.c * old.x - k.d * old.y;
    const double2 free = make_double2(x, y);
    // 与 solve_element 一致。模长为零（含平方下溢）时 S 没有方向，P 无效，直接取 H。
    const double norm = sqrt(dot2(free, free));
    if (norm == 0.)
        return adhesion(old, s, free, k);
    double2 p = make_double2(-g * x / norm, -g * y / norm);
    double2 si = slip_at(free, k, p);
    for (int it = 0; it < 10; ++it) {
        const double f1 = p.y * si.x - p.x * si.y;
        const double f2 = dot2(p, p) - g * g;
        if (it > 0 && !(fabs(f1) + fabs(f2) >= 1e-4 * 1e-6 * g))
            break;
        const double g11 = -2. * k.c * p.x - y + (k.a - k.d) * p.y;
        const double g12 = 2. * k.b * p.y + x + (k.a - k.d) * p.x;
        const double g21 = 2. * p.x, g22 = 2. * p.y;
        const double det = g11 * g22 - g12 * g21;
        if (det == 0.)
            break;
        p.x += -(g22 * f1 - g12 * f2) / det;
        p.y += -(-g21 * f1 + g11 * f2) / det;
        si = slip_at(free, k, p);
    }

    // 即使松弛系数为 1，也沿用方向差和 atan2 的顺序。判向及返回用松弛前的 si。
    const double a0 = atan2(old.y, old.x);
    double delta = atan2(p.y, p.x) - a0;
    if (delta < -pi)
        delta += tau;
    else if (delta > pi)
        delta -= tau;
    p = make_double2(g * cos(a0 + delta), g * sin(a0 + delta));
    const double direction = fabs(p.x) > fabs(p.y) ? p.x * si.x : p.y * si.y;
    if (direction > 0.) {
        const auto adh = adhesion(old, s, free, k);
        if (sqrt(dot2(adh.traction, adh.traction)) <= g)
            return adh;
    }
    return {p, si, true};
}

} // namespace localcell

// 返回新状态是否滑动。n 为当前 p 的方向，scale 为更新前的对角缩放。
__device__ inline bool new_slip(bool was_slip, double2 p, double2 s, double2 n, double scale,
                                double bound, Coef coef, localcell::Update &opt) {
    if (!was_slip)
        return sqrt(localcell::dot2(p, p)) >= bound - 1e-12;
    const bool positive = localcell::dot2(n, s) > 0.;
    if (positive && scale >= 0.001)
        return false;
    opt = localcell::solve(p, s, bound, coef);
    return !((positive && !opt.sliding) || localcell::dot2(n, opt.traction) / bound <= -0.5);
}

// 返回滑动方向的角误差比。局部解已恢复黏着或偏转后仍退化时返回 -1，
// 由调用方取黏着缩放。此时全局单元仍处在滑动分支，连续黏着计数为零。
__device__ inline double slip_fraction(double2 p, double2 s, double bound, Coef coef,
                                       bool reuse, localcell::Update current) {
    double th_s = atan2(-s.y, -s.x);
    double err = localcell::wrap(th_s - atan2(p.y, p.x));
    if (fabs(err) <= 1e-6) {
        // 偏转后的局部问题输入已变，必须另算一次。
        reuse = false;
        const double angle = atan2(p.y, p.x) + 0.1;
        const double2 old = p;
        p = make_double2(cos(angle) * bound, sin(angle) * bound);
        s = localcell::slip_at(s, coef, make_double2(p.x - old.x, p.y - old.y));
        th_s = atan2(-s.y, -s.x);
        err = localcell::wrap(th_s - atan2(p.y, p.x));
        if (fabs(err) <= 1e-6)
            return -1.;
    }
    const auto opt = reuse ? current : localcell::solve(p, s, bound, coef);
    if (!opt.sliding)
        return -1.;
    const double shift = localcell::wrap(atan2(-opt.slip.y, -opt.slip.x) - th_s);
    return fabs(shift) / fabs(err);
}
