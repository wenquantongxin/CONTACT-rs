//! 单个平面接触斑的全弹性法向与稳态滚动求解（m_scontc.f90:37–200、356–552）。
//! 坐标采用 CONTACT 单位制，长度为 mm，力为 N。逐单元场以纵向下标变化最快。
mod counts;
mod device;
mod geometry;
mod output;
mod solve;
mod workspace;
pub use crate::normal::{NormalControl, UniformGrid};
pub use crate::tangential::Creepage;
pub use counts::SolverCounts;
pub(crate) use device::in_batches;
pub use device::{
    BatchDevice, DeviceWork, HostDevice, NormalRequest, TangentialOutcome, TangentialRequest,
};
pub(crate) use solve::{solve_grid, Mesh, Motion, Seed, Settings, SolvedGrid};
pub use solve::{solve_patch, solve_patch_with_workspace};
pub use workspace::{ContactWorkspace, SharedNormalCache, WorkspaceStats};

use crate::{
    hertz::HertzError, influence::InfluenceError, normal::NormalError, tangential::TangentialError,
};

/// 两个相同弹性体的组合剪切模量（N/mm²）与组合泊松比（`m_hierarch_data.f90:1595–1605`）。
///
/// 输入为单个弹性体的剪切模量和泊松比。按 CONTACT 二进制的运算次序，
/// 先求剪切模量的倒数，两项泊松比均乘以这个倒数，再用组合剪切模量加权。
pub fn combined_material(shear_modulus: f64, poisson: f64) -> (f64, f64) {
    let reciprocal = 1. / shear_modulus;
    let ga = 2. / (reciprocal + reciprocal);
    let weighted_poisson = poisson * reciprocal;
    let nu = ga * (weighted_poisson + weighted_poisson) / 2.;
    (ga, nu)
}

/// 定义潜在接触区及未变形距离（m_hierarch_data.f90:1853–2011、m_sdis.f90:321–477）。
#[derive(Clone, Copy, Debug)]
pub enum PotentialContact<'a> {
    /// IPOTCN=3、IBASE=9。首单元中心与完整 h 均在本斑坐标系内（m_sdis.f90:419–422）。
    Grid {
        /// 网格尺寸及两向步长（m_hierarch_data.f90:1871–1909）。
        grid: UniformGrid,
        /// 首列中心的纵坐标（mm）（m_hierarch_data.f90:1871–1909）。
        xc1: f64,
        /// 首行中心的横坐标（mm）（m_hierarch_data.f90:1871–1909）。
        yc1: f64,
        /// 逐单元未变形距离（mm，m_sdis.f90:345–356、419–422）。
        h: &'a [f64],
    },
    /// IPOTCN=−1、−2、−3。由 Hertz 解和放大系数构造以椭圆中心为原点的网格（m_hierarch_data.f90:1997–2009）。
    Hertz {
        /// 给定的曲率、半轴比或半轴（m_hertz.f90:43–83）。
        geometry: HertzGeometry,
        /// 纵向单元数（m_hierarch_data.f90:1997–2009）。
        mx: usize,
        /// 横向单元数（m_hierarch_data.f90:1997–2009）。
        my: usize,
        /// 潜在区相对 Hertz 椭圆的线性放大系数（m_hierarch_data.f90:1997–2009）。
        scale: f64,
    },
}
/// 三维 Hertz 输入几何（contact_addon.f90:1980–2101，m_hertz.f90:30–92）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum HertzGeometry {
    /// IPOTCN=−1，给定两个方向的二次型系数（contact_addon.f90:2081–2089）。
    Curvatures {
        /// x² 的系数（1/mm）（contact_addon.f90:2069–2088）。
        a1: f64,
        /// y² 的系数（1/mm）（contact_addon.f90:2081–2089）。
        b1: f64,
    },
    /// IPOTCN=−2，给定纵向系数与半轴比（contact_addon.f90:2070–2078）。
    Ellipticity {
        /// x² 的系数（1/mm）（contact_addon.f90:2069–2088）。
        a1: f64,
        /// 给定半轴比 aa/bb（contact_addon.f90:2070–2078）。
        aob: f64,
    },
    /// IPOTCN=−3，给定两条半轴（contact_addon.f90:2061–2067）。
    SemiAxes {
        /// 纵向半轴（mm）（contact_addon.f90:2061–2067）。
        aa: f64,
        /// 横向半轴（mm）（contact_addon.f90:2061–2067）。
        bb: f64,
    },
}
/// 单接触斑的输入。法向可指定力或压入量，切向取 T=3、F=0（m_scontc.f90:37–200）。
#[derive(Clone, Copy, Debug)]
pub struct PatchProblem<'a> {
    /// 显式网格或用于生成网格的 Hertz 几何（m_scontc.f90:81–161）。
    pub potential: PotentialContact<'a>,
    /// 给定法向力（N）或压入量（mm）（contact_addon.f90:2302–2365）。
    pub control: NormalControl,
    /// 刚体蠕滑率，自旋中心取网格坐标原点（m_sdis.f90:531–579）。
    pub creepage: Creepage,
    /// 参考滚动速度（mm/s），按库入口取绝对值并以 1e-9 为下限（contact_addon.f90:1615）。
    pub veloc: f64,
    /// 滚动方向（rad），取 0 或 π（contact_addon.f90:1627–1675）。
    pub chi: f64,
    /// 两体相同的剪切模量（N/mm²）（m_hierarch_data.f90:1601–1603）。
    pub shear_modulus: f64,
    /// 两体相同的泊松比（m_hierarch_data.f90:1601–1603）。
    pub poisson: f64,
    /// 常数摩擦系数，库入口下限为 1e-6（contact_addon.f90:1825–1829）。
    pub fstat: f64,
    /// 动摩擦系数，须等于静摩擦系数（contact_addon.f90:1825–1829）。
    pub fkin: f64,
    /// 法、切向内迭代上限（m_hierarch_data.f90:1781）。
    pub maxgs: usize,
    /// 外层切向迭代上限（m_hierarch_data.f90:1782）。
    pub maxin: usize,
    /// 法切交替次数，本路径为 1（m_hierarch_data.f90:1784）。
    pub maxout: usize,
    /// 法、切向相对收敛容差（m_hierarch_data.f90:1786）。
    pub eps: f64,
}
/// cntc_getHertzContact 的第 1–7、10 项（contact_addon.f90:5051–5096）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HertzValues {
    /// x² 的系数（1/mm）（contact_addon.f90:5084–5094）。
    pub a1: f64,
    /// y² 的系数（1/mm）（contact_addon.f90:5084–5094）。
    pub b1: f64,
    /// 纵向半轴（mm）（contact_addon.f90:5084–5094）。
    pub aa: f64,
    /// 横向半轴（mm）（contact_addon.f90:5084–5094）。
    pub bb: f64,
    /// 等效曲率半径（mm）（contact_addon.f90:5084–5094）。
    pub rho: f64,
    /// 等效接触半径（mm）（contact_addon.f90:5084–5094）。
    pub cp: f64,
    /// 潜在区的放大系数（contact_addon.f90:5084–5094）。
    pub scale: f64,
    /// Hertz 半轴比。IPOTCN=−2 时库保留输入值（contact_addon.f90:5084–5094）。
    pub aob: f64,
}
/// 根据 CONTACT 的面力及滑移场计算的 RE 83 磨耗数与横向分布（contact_addon.f90:5702–5821）。
#[derive(Clone, Debug, PartialEq)]
pub struct Wear {
    /// 有符号的蠕滑功之和 Σ(p·w) dx dy（N）（场量见 contact_addon.f90:5770–5777、5814–5821）。
    pub number: f64,
    /// 各横向行的中心位置（mm），按输出网格行序（m_hierarch_data.f90:1871–1909）。
    pub row_y: Vec<f64>,
    /// 各行的 Σ(p·w) dx（N/mm），计入粘着区（场量见 contact_addon.f90:5770–5777、5814–5821）。
    pub creep_density: Vec<f64>,
    /// 各行的 −Σ(p·s) dx（N/mm），s 为 ss/dq（场量见 contact_addon.f90:5770–5777、5806–5813）。
    pub slip_density: Vec<f64>,
}
/// 一个接触斑的局部结果（m_soutpt.f90:383–544、contact_addon.f90:5051–5876）。
#[derive(Clone, Debug)]
pub struct PatchResult {
    /// 实际求解的均匀网格（m_hierarch_data.f90:1871–1909）。
    pub grid: UniformGrid,
    /// 首列中心的纵坐标（mm）（m_hierarch_data.f90:1871–1909）。
    pub xc1: f64,
    /// 首行中心的横坐标（mm）（m_hierarch_data.f90:1871–1909）。
    pub yc1: f64,
    /// Hertz 网格所用解析解的几何量（contact_addon.f90:5084–5094）。
    pub hertz: Option<HertzValues>,
    /// 逐单元未变形距离（mm，m_sdis.f90:345–356、419–422）。
    pub h: Vec<f64>,
    /// 法向求解所得或指定的压入量（mm，m_snorm.f90:199–216）。
    pub pen: f64,
    /// 依次为法向力、两项切向力（N）及对坐标原点的自旋力矩（N·mm）（contact_addon.f90:5305–5348）。
    pub contact_forces: [f64; 4],
    /// 法向压力（N/mm²）（contact_addon.f90:5778–5781）。
    pub pn: Vec<f64>,
    /// 纵向切应力（N/mm²）（contact_addon.f90:5770–5773）。
    pub px: Vec<f64>,
    /// 横向切应力（N/mm²）（contact_addon.f90:5774–5777）。
    pub py: Vec<f64>,
    /// 纵向相对滑移 ss_x/dq（contact_addon.f90:5806–5809）。
    pub sx: Vec<f64>,
    /// 横向相对滑移 ss_y/dq（contact_addon.f90:5810–5813）。
    pub sy: Vec<f64>,
    /// 纵向刚性滑移 hs_x/dq（contact_addon.f90:5814–5817）。
    pub wx: Vec<f64>,
    /// 横向刚性滑移 hs_y/dq（contact_addon.f90:5818–5821）。
    pub wy: Vec<f64>,
    /// 单元状态，0 为外部、1 为粘着、2 为滑动（contact_addon.f90:5531–5582）。
    pub eldiv: Vec<u8>,
    /// 法向压力绝对值的最大值（N/mm²）（contact_addon.f90:5586–5617）。
    pub pmax: f64,
    /// 切应力向量模的最大值（N/mm²，contact_addon.f90:5642–5649）。
    pub ptmax: f64,
    /// 接触、粘着和滑动面积（mm²，contact_addon.f90:5517–5519）。
    pub areas: [f64; 3],
    /// 弹性储能（J）（m_soutpt.f90:476–485）。
    pub elastic_energy: f64,
    /// 摩擦功率（W），按 CONTACT 的符号约定（m_soutpt.f90:529）。
    pub frictional_power: f64,
    /// 磨耗数与逐行分布（场量见 contact_addon.f90:5770–5821）。
    pub wear: Wear,
    /// 初始与最终划分、法切迭代次数（m_snorm.f90:131–203、m_stang.f90:380–387、701–702）。
    pub counts: SolverCounts,
    /// 法向迭代是否在上限内达到容差。无接触时为 `true`。
    pub normal_converged: bool,
    /// 切向迭代是否在上限内达到容差且划分稳定。无需切向求解时为 `true`。
    pub tangential_converged: bool,
}
/// 单斑输入、Hertz 几何或数值求解错误（m_scontc.f90:37–200）。
#[derive(Debug, PartialEq)]
pub enum PatchError {
    /// 输入量、网格、控制位或材料参数不适用于当前路径。
    InvalidInput,
    /// 解析 Hertz 求解失败。
    Hertz(HertzError),
    /// 弹性影响系数或卷积工作区构造失败。
    Influence(InfluenceError),
    /// 法向求解失败。
    Normal(NormalError),
    /// 切向求解失败。
    Tangential(TangentialError),
}
impl std::fmt::Display for PatchError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "单接触斑求解失败（{self:?}）")
    }
}
impl std::error::Error for PatchError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::InvalidInput => None,
            Self::Hertz(e) => Some(e),
            Self::Influence(e) => Some(e),
            Self::Normal(e) => Some(e),
            Self::Tangential(e) => Some(e),
        }
    }
}
impl From<HertzError> for PatchError {
    fn from(e: HertzError) -> Self {
        Self::Hertz(e)
    }
}
impl From<InfluenceError> for PatchError {
    fn from(e: InfluenceError) -> Self {
        Self::Influence(e)
    }
}
impl From<NormalError> for PatchError {
    fn from(e: NormalError) -> Self {
        Self::Normal(e)
    }
}
impl From<TangentialError> for PatchError {
    fn from(e: TangentialError) -> Self {
        Self::Tangential(e)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn combined_material_matches_the_library_rounding() {
        let combined_nu = 0.282_000_000_000_000_03_f64;
        for (g, nu, expected_nu) in [
            (82_000., 0.282, combined_nu),
            (82_000., combined_nu, combined_nu),
            (82_031.25, 0.28, 0.28),
        ] {
            let (ga, result_nu) = combined_material(g, nu);
            assert_eq!(ga.to_bits(), g.to_bits());
            assert_eq!(result_nu.to_bits(), expected_nu.to_bits());
        }
    }

    #[test]
    fn settings_validate_raw_material_then_store_combined_values() {
        let solver = crate::tangential::SteadyRollingSolverParams::default();
        let settings = Settings::new(93., 0.28, 0.3, 0.3, 1, solver).unwrap();
        assert_eq!(settings.shear_modulus.to_bits(), 93_f64.to_bits() - 1);
        assert_eq!(settings.poisson.to_bits(), 0.28_f64.to_bits() - 1);

        // 此处组合会将 −1 舍入到合法范围内，但原始输入恰在开区间端点。
        assert!(matches!(
            Settings::new(93., -1., 0.3, 0.3, 1, solver),
            Err(PatchError::InvalidInput)
        ));
    }

    fn problem(potential: PotentialContact<'_>) -> PatchProblem<'_> {
        PatchProblem {
            potential,
            control: NormalControl::Penetration(-0.01),
            creepage: Creepage {
                cksi: 0.1,
                ceta: -0.2,
                cphi: 0.01,
            },
            veloc: 2000.,
            chi: 0.,
            shear_modulus: 82000.,
            poisson: 0.28,
            fstat: 0.3,
            fkin: 0.3,
            maxgs: 999,
            maxin: 100,
            maxout: 1,
            eps: 1e-5,
        }
    }

    #[test]
    fn separated_grid_keeps_rigid_slip_while_work_vanishes() {
        let grid = UniformGrid {
            mx: 3,
            my: 2,
            dx: 0.5,
            dy: 1.,
        };
        let p = problem(PotentialContact::Grid {
            grid,
            xc1: -1.,
            yc1: -0.5,
            h: &[0.; 6],
        });
        let out = solve_patch(&p).unwrap();
        assert!(out.normal_converged && out.tangential_converged);
        assert_eq!(out.areas, [0.; 3]);
        assert_eq!(out.wear.creep_density, [0.; 2]);
        assert_eq!(out.wear.slip_density, [0.; 2]);
        assert_eq!(out.wear.row_y, [-0.5, 0.5]);

        for i in 0..6 {
            let y = -0.5 + (i / 3) as f64 * grid.dy;
            assert_eq!(out.wx[i], -(-y * p.creepage.cphi + p.creepage.cksi));
            let x = -1. + (i % 3) as f64 * grid.dx;
            let wy = -((x + grid.dx * (1. / 6.)) * p.creepage.cphi + p.creepage.ceta);
            assert_eq!(out.wy[i], wy);
        }
    }

    #[test]
    fn iteration_limits_are_reported_separately_on_success() {
        let mut p = problem(PotentialContact::Hertz {
            geometry: HertzGeometry::SemiAxes { aa: 2., bb: 1. },
            mx: 9,
            my: 9,
            scale: 1.5,
        });
        p.control = NormalControl::Force(1000.);
        p.maxgs = 1;
        let limited = solve_patch(&p).unwrap();
        assert!(!limited.normal_converged);
        assert!(!limited.tangential_converged);
        p.maxgs = 999;
        let full = solve_patch(&p).unwrap();
        assert!(full.normal_converged && full.tangential_converged);
        // 只使切向求解达到扫描上限。
        let mut work = ContactWorkspace::default();
        work.algorithm = crate::tangential::RollingAlgorithm::ConvexGs {
            omegah: 0.001,
            omegas: 0.001,
        };
        p.maxgs = 50;
        p.creepage = Creepage {
            cksi: 1e-5,
            ceta: 0.,
            cphi: 0.,
        };
        let slow = solve_patch_with_workspace(&p, &mut work).unwrap();
        assert!(slow.normal_converged);
        assert!(!slow.tangential_converged);
    }

    #[test]
    fn hertz_controls_and_mesh_return_typed_errors() {
        let p = problem(PotentialContact::Hertz {
            geometry: HertzGeometry::SemiAxes { aa: 2., bb: 1. },
            mx: 1,
            my: 1,
            scale: 1.,
        });
        for control in [
            NormalControl::Penetration(-1.),
            NormalControl::Penetration(0.),
            NormalControl::Force(0.),
            NormalControl::Force(f64::NAN),
        ] {
            assert_eq!(
                solve_patch(&PatchProblem { control, ..p }).unwrap_err(),
                PatchError::InvalidInput
            );
        }
        let force = PatchProblem {
            control: NormalControl::Force(1000.),
            ..p
        };
        let single = solve_patch(&force).unwrap();
        assert_eq!(single.counts.edge_contacts, 1);
        assert!((single.contact_forces[0] - 1000.).abs() < 1e-9);
        for (mx, my, scale) in [(0, 1, 1.), (usize::MAX, 2, 1.), (1, 1, f64::INFINITY)] {
            let potential = PotentialContact::Hertz {
                geometry: HertzGeometry::SemiAxes { aa: 2., bb: 1. },
                mx,
                my,
                scale,
            };
            assert_eq!(
                solve_patch(&PatchProblem { potential, ..force }).unwrap_err(),
                PatchError::InvalidInput
            );
        }
    }
}
