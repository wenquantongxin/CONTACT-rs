/// 一个真实斑的一次法、切向求解计数（m_snorm.f90:131–203、m_stang.f90:380–387、701–702）。
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SolverCounts {
    /// 初始接触单元数。
    pub contact0: usize,
    /// 初始外部单元数。
    pub exterior0: usize,
    /// 求解后接触单元数。
    pub contact: usize,
    /// 求解后外部单元数。
    pub exterior: usize,
    /// NormCG 迭代数。
    pub cg_iterations: usize,
    /// 首轮切向求解的初始粘着数。
    pub adhesion0: usize,
    /// 首轮切向求解的初始滑动数。
    pub slip0: usize,
    /// 最终粘着单元数。
    pub adhesion: usize,
    /// 最终滑动单元数。
    pub slip: usize,
    /// 被采用的切向内层迭代数。SteadyGS、ConvexGS 计扫描次数，GDsteady 计梯度迭代；回退前的尝试见工作区统计。
    pub gs_iterations: usize,
    /// 潜在接触区边界上的接触单元数。非零表示潜在接触区可能偏小（`contact_addon.f90:3892–3900`）。
    /// 少于三列时不检查中间各行，少于三行时不检查中间各列。计数为零不能排除尾缘接触。
    pub edge_contacts: usize,
}

/// eldiv_count_atbnd（`m_gridfunc.f90:437–490`）。退化网格的首末行或列可能重合。
pub(super) fn edge_contacts(grid: super::UniformGrid, mask: &[bool]) -> usize {
    let (mx, my) = (grid.mx, grid.my);
    let rows = if mx >= 3 { 1 } else { (my - 1).max(1) };
    mask.chunks_exact(mx)
        .enumerate()
        .step_by(rows)
        .map(|(iy, row)| {
            let cols = if my >= 3 && (iy == 0 || iy + 1 == my) {
                1
            } else {
                (mx - 1).max(1)
            };
            row.iter().step_by(cols).filter(|&&inside| inside).count()
        })
        .sum()
}

#[cfg(test)]
mod tests {
    use super::{super::UniformGrid, edge_contacts};

    #[test]
    fn boundary_count_follows_fortran_even_on_thin_grids() {
        for (mx, my, want) in [
            (1, 1, 1),
            (5, 1, 2),
            (1, 5, 2),
            (2, 5, 4),
            (5, 2, 4),
            (5, 4, 14),
        ] {
            let grid = UniformGrid {
                mx,
                my,
                dx: 1.,
                dy: 1.,
            };
            let mut mask = vec![true; mx * my];
            assert_eq!(edge_contacts(grid, &mask), want);
            mask[0] = false;
            assert_eq!(edge_contacts(grid, &mask), want - 1);
        }
    }
}
