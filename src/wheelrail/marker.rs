//! 轨道、轮对和接触坐标系共用的刚体标记（m_markers.f90）。
use std::ops::{Add, Mul, Neg, Sub};

/// 三维向量（m_markers.f90 的 t_vec）。
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Vec3 {
    /// 纵向分量。
    pub x: f64,
    /// 横向分量。
    pub y: f64,
    /// 垂向分量。
    pub z: f64,
}
impl Vec3 {
    /// 由三个分量构造向量（m_markers.f90 的 vec）。
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }
    /// 内积（m_markers.f90 的 vec_dot）。
    pub fn dot(self, b: Self) -> f64 {
        self.x * b.x + self.y * b.y + self.z * b.z
    }
    /// 右手系叉积（m_markers.f90:478-489）。
    pub fn cross(self, b: Self) -> Self {
        Self::new(
            self.y * b.z - self.z * b.y,
            self.z * b.x - self.x * b.z,
            self.x * b.y - self.y * b.x,
        )
    }
}
impl Add for Vec3 {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self::new(self.x + b.x, self.y + b.y, self.z + b.z)
    }
}
impl Sub for Vec3 {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self::new(self.x - b.x, self.y - b.y, self.z - b.z)
    }
}
impl Neg for Vec3 {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(-self.x, -self.y, -self.z)
    }
}
impl Mul<f64> for Vec3 {
    type Output = Self;
    fn mul(self, b: f64) -> Self {
        Self::new(self.x * b, self.y * b, self.z * b)
    }
}

/// 由三列基向量组成的旋转矩阵（m_markers.f90:742-873）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RotMat {
    /// 局部 x、y、z 三根轴在父坐标系中的方向。
    pub columns: [Vec3; 3],
}
impl RotMat {
    /// 单位旋转（m_markers.f90 的 rotmat_identity）。
    pub const IDENTITY: Self = Self {
        columns: [
            Vec3::new(1., 0., 0.),
            Vec3::new(0., 1., 0.),
            Vec3::new(0., 0., 1.),
        ],
    };
    /// 绕 x 轴侧滚（m_markers.f90:786-805）。
    pub fn rx(roll: f64) -> Self {
        let (s, c) = roll.sin_cos();
        Self {
            columns: [
                Self::IDENTITY.columns[0],
                Vec3::new(0., c, s),
                Vec3::new(0., -s, c),
            ],
        }
    }
    /// 绕 y 轴点头（m_markers.f90:831-851）。
    pub fn ry(pitch: f64) -> Self {
        let (s, c) = pitch.sin_cos();
        Self {
            columns: [
                Vec3::new(c, 0., -s),
                Self::IDENTITY.columns[1],
                Vec3::new(s, 0., c),
            ],
        }
    }
    /// 绕 z 轴摇头（m_markers.f90:809-829）。
    pub fn rz(yaw: f64) -> Self {
        let (s, c) = yaw.sin_cos();
        Self {
            columns: [
                Vec3::new(c, s, 0.),
                Vec3::new(-s, c, 0.),
                Self::IDENTITY.columns[2],
            ],
        }
    }
    /// 转置旋转矩阵（m_markers.f90:877-892）。
    pub fn transpose(self) -> Self {
        let [a, b, c] = self.columns;
        Self {
            columns: [
                Vec3::new(a.x, b.x, c.x),
                Vec3::new(a.y, b.y, c.y),
                Vec3::new(a.z, b.z, c.z),
            ],
        }
    }
    /// 提取摇头角（m_markers.f90:1021-1034）。
    pub fn yaw(self) -> f64 {
        (-self.columns[1].x).clamp(-1., 1.).asin()
    }
    /// 提取侧滚角（m_markers.f90:1002-1018）。
    pub fn roll(self) -> f64 {
        (self.columns[1].z / self.yaw().cos()).clamp(-1., 1.).asin()
    }
    /// 提取点头角（m_markers.f90:1039-1055）。
    pub fn pitch(self) -> f64 {
        self.columns[2].x.atan2(self.columns[0].x)
    }
}
impl Mul<Vec3> for RotMat {
    type Output = Vec3;
    fn mul(self, v: Vec3) -> Vec3 {
        self.columns[0] * v.x + self.columns[1] * v.y + self.columns[2] * v.z
    }
}
impl Mul for RotMat {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        Self {
            columns: b.columns.map(|v| self * v),
        }
    }
}

/// 局部坐标系在父系中的原点及朝向（m_markers.f90:1192-1425）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Marker {
    /// 局部原点在父系中的坐标。
    pub origin: Vec3,
    /// 局部基向量在父系中的方向。
    pub rotation: RotMat,
}
impl Marker {
    /// 构造给定原点及朝向的标记（m_markers.f90 的 marker）。
    pub const fn new(origin: Vec3, rotation: RotMat) -> Self {
        Self { origin, rotation }
    }
    /// 全局点转换到本标记的局部坐标（vec_2loc，m_markers.f90:548-565）。
    pub fn point_to_local(self, p: Vec3) -> Vec3 {
        self.rotation.transpose() * (p - self.origin)
    }
    /// 局部点转换到父坐标系（vec_2glob，m_markers.f90:509-521）。
    pub fn point_to_global(self, p: Vec3) -> Vec3 {
        // 与生产库 vec_2glob_m 的两组加法一致。
        let [i, j, k] = self.rotation.columns;
        (self.origin + i * p.x) + (j * p.y + k * p.z)
    }
    /// 父坐标系在本标记中的表示（marker_transpose，m_markers.f90:1333-1349）。
    pub fn transpose(self) -> Self {
        let r = self.rotation.transpose();
        Self::new(r * (-self.origin), r)
    }
    /// 本标记定义在 parent 中，返回其全局表示（marker_2glob，m_markers.f90:1389-1402）。
    pub fn to_global(self, parent: Self) -> Self {
        Self::new(
            parent.point_to_global(self.origin),
            parent.rotation * self.rotation,
        )
    }
    /// 两个标记已在同一父系中，返回本标记在 reference 中的表示（m_markers.f90:1406-1425）。
    pub fn to_local(self, reference: Self) -> Self {
        self.to_global(reference.transpose())
    }
}
