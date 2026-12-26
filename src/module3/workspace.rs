//! 缓存归调用者所有。只记忆完全相同的法向问题，不用邻近问题的解作迭代初值。
use super::{
    device::BatchEnd, output::Energy, solve::Settings, NormalControl, PatchError, UniformGrid,
};
use crate::influence::{elastic_piecewise_constant, ElasticParams, GridSpec, InfluenceMatrix};
use crate::normal::{
    solve_with_workspace, NormalError, NormalProblem, NormalSolution, NormalWorkspace,
    SubPatchInteraction,
};
use crate::tangential::{GdStats, RollingAlgorithm, RollingWorkspace};
use std::collections::VecDeque;
use std::sync::{Arc, Mutex};

/// 可选的跨工作区法向解缓存。例如同一组差分列可共享一份基准压力。
/// 用 [`Clone`] 分发同一实例，只共享完全匹配的已收敛结果。
/// 查找和登记在锁内完成，迭代在锁外执行。并发未命中允许重复计算。
#[derive(Clone)]
pub struct SharedNormalCache {
    capacity: usize,
    entries: Arc<Mutex<VecDeque<StoredNormal>>>,
}

impl SharedNormalCache {
    /// 所有参与工作区和所有网格合计最多保存的解数。零表示不缓存。
    pub fn new(capacity: usize) -> Self {
        Self {
            capacity,
            entries: Arc::default(),
        }
    }

    /// 清空所有持有者共享的法向解。不改变私有的网格与算子缓存。
    pub fn clear(&self) {
        self.entries.lock().unwrap().clear();
    }
}

/// 工作区自创建或重置统计以来的累计计数。命中法向解时，斑上的迭代数仍为原解的计数。
#[derive(Default, Debug, Copy, Clone, PartialEq, Eq)]
pub struct WorkspaceStats {
    /// 构造的弹性影响矩阵数。
    pub matrix_builds: usize,
    /// 命中网格与组合材料的次数。
    pub matrix_hits: usize,
    /// 实际调用 NormCG 的次数。
    pub normal_solves: usize,
    /// 直接复用已收敛法向解的次数。
    pub normal_hits: usize,
    /// 实际执行的 NormCG 迭代总数。
    pub normal_iterations: usize,
    /// 法向求解未收敛次数。
    pub normal_unconverged: usize,
    /// 切向求解未收敛次数。
    pub tangential_unconverged: usize,
    /// 切向求解数，主机上的和批设备给出的都算；接触区为空的不算。
    pub tangential_solves: usize,
    /// 主机上 SteadyGS 被采用的扫描总数。
    pub steady_gs_sweeps: usize,
    /// 主机上 ConvexGS 被采用的扫描总数。
    pub convex_gs_sweeps: usize,
    /// 交给批设备的法向问题数。
    pub device_normal_offers: usize,
    /// 其中由设备给出解的个数；其余的留给了主机。
    pub device_normal_solved: usize,
    /// 交给批设备的切向问题数。
    pub device_tangential_offers: usize,
    /// 其中由设备给出解的个数；其余的留给了主机。
    pub device_tangential_solved: usize,
    /// GDsteady 在主机上的累计工作量与回退。
    pub gd: GdStats,
}

/// 可跨给定位姿和单斑求解复用的工作区。每个并行任务应独占一个工作区。
///
/// 按最近使用顺序保留网格。网格、组合材料相同才复用影响矩阵、逆核和频谱。
/// ConvexGS 的平移系数按需构造，每个网格只保留最近一次所用滚动角的系数。
/// 等材弹性下切向不反作用于法向，纯速度扰动可复用完全相同的法向解。
/// 从不继承上一轮的切向解或共轭方向。默认保留两种网格，每种保留一个法向解。
pub struct ContactWorkspace {
    /// 稳态切向算法。默认为 SteadyGS，尾缘接触时采用 ConvexGS。切换算法不改变法向解。
    pub algorithm: RollingAlgorithm,
    capacity: usize,
    normals: usize,
    shared: Option<SharedNormalCache>,
    grids: VecDeque<Box<GridWorkspace>>,
    stats: WorkspaceStats,
    /// 只在一次成批调用内有：通往协调线程的那一端。
    pub(super) batch: Option<BatchEnd>,
}

impl Default for ContactWorkspace {
    fn default() -> Self {
        Self::new(2, 1)
    }
}

impl ContactWorkspace {
    /// 指定最多保存的网格数（至少一个）和每种网格的法向解数（零表示不缓存法向解）。
    pub fn new(grids: usize, normals_per_grid: usize) -> Self {
        Self {
            algorithm: RollingAlgorithm::default(),
            capacity: grids.max(1),
            normals: normals_per_grid,
            shared: None,
            grids: VecDeque::new(),
            stats: WorkspaceStats::default(),
            batch: None,
        }
    }

    /// 用指定的共享缓存代替私有法向解缓存。可变的迭代和 FFT 工作区仍归本实例。
    pub fn with_shared_normals(grids: usize, cache: SharedNormalCache) -> Self {
        Self {
            shared: Some(cache),
            ..Self::new(grids, 0)
        }
    }

    /// 当前累计统计，含未收敛与回退次数。
    pub fn stats(&self) -> WorkspaceStats {
        self.stats
    }

    /// 清零统计，保留缓存与算法选择。
    pub fn reset_stats(&mut self) {
        self.stats = WorkspaceStats::default();
    }

    /// 释放私有工作缓存，保留共享法向解、累计统计与算法选择。
    pub fn clear(&mut self) {
        self.grids.clear();
    }

    pub(super) fn acquire(
        &mut self,
        g: UniformGrid,
        s: &Settings,
    ) -> Result<(&mut GridWorkspace, &mut WorkspaceStats, Option<&BatchEnd>), PatchError> {
        let key = GridKey {
            mx: g.mx,
            my: g.my,
            values: [g.dx, g.dy, s.shear_modulus, s.poisson].map(f64::to_bits),
        };
        if let Some(i) = self.grids.iter().position(|e| e.normal.key == key) {
            if i != 0 {
                let recent = self.grids.remove(i).unwrap();
                self.grids.push_front(recent);
            }
            self.stats.matrix_hits += 1;
        } else {
            if self.grids.len() == self.capacity {
                self.grids.pop_back();
            }
            let elastic = elastic_piecewise_constant(
                ElasticParams {
                    ak: 0.,
                    nu: s.poisson,
                },
                GridSpec {
                    mx: g.mx,
                    my: g.my,
                    dx: g.dx,
                    dy: g.dy,
                    xshift: 0.,
                    yshift: 0.,
                },
            )?;
            self.grids.push_front(Box::new(GridWorkspace {
                elastic: Arc::new(elastic),
                normal: NormalCache {
                    key,
                    capacity: self.shared.as_ref().map_or(self.normals, |c| c.capacity),
                    shared: self.shared.clone(),
                    work: NormalWorkspace::default(),
                    solutions: VecDeque::new(),
                },
                rolling: RollingWorkspace::default(),
                energy: None,
            }));
            self.stats.matrix_builds += 1;
        }
        Ok((
            self.grids.front_mut().unwrap(),
            &mut self.stats,
            self.batch.as_ref(),
        ))
    }
}

#[derive(PartialEq, Eq, Clone, Copy)]
struct GridKey {
    mx: usize,
    my: usize,
    values: [u64; 4],
}

pub(super) struct GridWorkspace {
    pub elastic: Arc<InfluenceMatrix>,
    pub normal: NormalCache,
    pub rolling: RollingWorkspace,
    pub energy: Option<Energy>,
}

pub(super) struct NormalCache {
    key: GridKey,
    shared: Option<SharedNormalCache>,
    capacity: usize,
    work: NormalWorkspace,
    solutions: VecDeque<StoredNormal>,
}

struct StoredNormal {
    key: GridKey,
    control: NormalControl,
    eps: f64,
    maxcg: usize,
    h: Vec<f64>,
    mask: Vec<bool>,
    pn: Vec<f64>,
    result: NormalSolution,
}

fn same(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
}

impl StoredNormal {
    fn matches(&self, p: &NormalProblem<'_>) -> bool {
        let control_matches = match (self.control, p.control) {
            (NormalControl::Penetration(a), NormalControl::Penetration(b))
            | (NormalControl::Force(a), NormalControl::Force(b)) => a.to_bits() == b.to_bits(),
            _ => false,
        };
        control_matches
            && self.eps.to_bits() == p.solver.eps.to_bits()
            && self.maxcg == p.solver.maxcg
            && same(&self.h, p.h)
            && p.initial
                .is_some_and(|v| self.mask == v.in_contact && same(&self.pn, v.pressure))
    }
}

impl NormalCache {
    fn with_solutions<T>(&mut self, f: impl FnOnce(&mut VecDeque<StoredNormal>) -> T) -> T {
        if let Some(shared) = &self.shared {
            f(&mut shared.entries.lock().unwrap())
        } else {
            f(&mut self.solutions)
        }
    }

    // solve_grid 固定预条件与卷积方式，初始划分及压力另作逐位比较。
    // 子斑权重或既有滑动区会改变求解或输出，保守地只复用其算子。
    pub fn solve(
        &mut self,
        p: &NormalProblem<'_>,
        sub: Option<SubPatchInteraction<'_>>,
        slip: &mut [bool],
        stats: &mut WorkspaceStats,
    ) -> Result<NormalSolution, NormalError> {
        let cache = self.capacity > 0 && sub.is_none() && !slip.iter().any(|&v| v);
        let key = self.key;
        if cache {
            let found = self.with_solutions(|solutions| {
                let i = solutions
                    .iter()
                    .position(|e| e.key == key && e.matches(p))?;
                let hit = solutions.remove(i)?;
                let n = hit.result.clone();
                solutions.push_front(hit);
                Some(n)
            });
            if let Some(n) = found {
                stats.normal_hits += 1;
                return Ok(n);
            }
        }
        stats.normal_solves += 1;
        let n = solve_with_workspace(p, sub, Some(slip), &mut self.work)?;
        stats.normal_iterations += n.iterations;
        stats.normal_unconverged += usize::from(!n.converged);
        if let Some(initial) = p.initial.filter(|_| cache && n.converged) {
            let entry = StoredNormal {
                key,
                control: p.control,
                eps: p.solver.eps,
                maxcg: p.solver.maxcg,
                h: p.h.to_vec(),
                mask: initial.in_contact.to_vec(),
                pn: initial.pressure.to_vec(),
                result: n.clone(),
            };
            let capacity = self.capacity;
            self.with_solutions(|solutions| {
                if solutions.len() == capacity {
                    solutions.pop_back();
                }
                solutions.push_front(entry);
            });
        }
        Ok(n)
    }
}

#[cfg(test)]
mod tests;
