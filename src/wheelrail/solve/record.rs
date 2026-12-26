//! 求解记录：一次运行里交给标记入口的各次调用，连同建立模型所需的一切和每次调用的工作量，
//! 写成一个文本文件。写下的设置、点列和各车轮的输入都能逐位读回，模型按 C 接口的型面处理重建。
//! 格式与重放见 `docs/extensions/SOLVE_RECORDS.md`。
use super::markers::{marker_profiles, MarkerModel, MarkerSettings, WheelMarkers};
use super::WheelRailError;
use crate::module3::{DeviceWork, WorkspaceStats};
use crate::profile::{ProfileError, ProfileKind};
use crate::tangential::GdStats;
use crate::wheelrail::marker::{Marker, RotMat, Vec3};
use crate::wheelrail::Side;
use std::collections::HashSet;
use std::fmt::Write as _;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;
use std::sync::Mutex;

const TITLE: &str = "contact-rs solve record 1";

/// 每次调用的工作量各数在文件里的次序：工作区统计、其中 GDsteady 的统计、批设备的处置。
const WORK_NAMES: [&str; 31] = [
    "matrix_builds",
    "matrix_hits",
    "normal_solves",
    "normal_hits",
    "normal_iterations",
    "normal_unconverged",
    "tangential_unconverged",
    "tangential_solves",
    "steady_gs_sweeps",
    "convex_gs_sweeps",
    "device_normal_offers",
    "device_normal_solved",
    "device_tangential_offers",
    "device_tangential_solved",
    "gd_calls",
    "gd_iterations",
    "gd_products",
    "gd_line_trials",
    "gd_down_steps",
    "gd_fallbacks",
    "gd_unsupported",
    "gd_stagnations",
    "gd_line_failures",
    "on_device_normal_declined",
    "on_device_normal_solved",
    "on_device_normal_iterations",
    "on_device_tangential_declined",
    "on_device_tangential_solved",
    "on_device_tangential_iterations",
    "on_device_tangential_returned",
    "on_device_tangential_returned_iterations",
];

/// 记录的头部：建立模型所需的一切，和原运行怎样求解。
#[derive(Clone, Debug, PartialEq)]
pub struct RecordHeader {
    pub settings: MarkerSettings,
    /// 整斑指数摩擦律的 A 和 B（见 [`MarkerModel::with_exponential_patch_friction`]）；常数摩擦时
    /// 没有。
    pub friction_law: Option<[f64; 2]>,
    /// 钢轨进入型面处理之前的点列 (y, z)（m）。
    pub rail: Vec<[f64; 2]>,
    /// 车轮进入型面处理之前的点列 (y, z)（m）。
    pub wheel: Vec<[f64; 2]>,
    /// 原运行里一个工作区保留的网格数。
    pub grid_capacity: usize,
    /// 原运行里各工作区合用的法向解数。
    pub normal_solution_capacity: usize,
    /// 原运行的载荷是否交给批设备求解。
    pub loads_on_device: bool,
}

impl RecordHeader {
    /// 由头部重建的模型，型面处理与 C 接口建立模型时的相同。
    pub fn model(&self) -> Result<MarkerModel, RecordError> {
        let [rail, wheel] = marker_profiles(&self.rail, &self.wheel)
            .map_err(|(kind, error)| RecordError::Profile(kind, error))?;
        let model = MarkerModel::new(&self.settings, rail, wheel);
        match self.friction_law {
            Some([a, b]) => model.and_then(|m| m.with_exponential_patch_friction(a, b)),
            None => model,
        }
        .map_err(RecordError::Model)
    }
}

/// 一次调用在原运行里的工作量：参与的各工作区统计的增量之和，与批设备处置计数的增量。
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct CallWork {
    pub workspace: WorkspaceStats,
    pub device: DeviceWork,
}

impl CallWork {
    /// 各工作区的统计相加，连同设备的计数。
    pub fn of(workspaces: impl IntoIterator<Item = WorkspaceStats>, device: DeviceWork) -> Self {
        let mut sum = [0; 31];
        for stats in workspaces {
            let one = numbers(&Self {
                workspace: stats,
                device: DeviceWork::default(),
            });
            sum.iter_mut().zip(one).for_each(|(s, v)| *s += v);
        }
        Self {
            device,
            ..from_numbers(sum)
        }
    }

    /// 把另一次调用的工作量加进来。
    pub fn add(&mut self, other: &Self) {
        let mut sum = numbers(self);
        sum.iter_mut()
            .zip(numbers(other))
            .for_each(|(s, v)| *s += v);
        *self = from_numbers(sum);
    }

    /// 各数连同它们在文件里的名字，次序同文件。
    pub fn named(&self) -> [(&'static str, usize); 31] {
        let values = numbers(self);
        std::array::from_fn(|i| (WORK_NAMES[i], values[i]))
    }
}

fn numbers(work: &CallWork) -> [usize; 31] {
    let (w, g, d) = (&work.workspace, &work.workspace.gd, &work.device);
    [
        w.matrix_builds,
        w.matrix_hits,
        w.normal_solves,
        w.normal_hits,
        w.normal_iterations,
        w.normal_unconverged,
        w.tangential_unconverged,
        w.tangential_solves,
        w.steady_gs_sweeps,
        w.convex_gs_sweeps,
        w.device_normal_offers,
        w.device_normal_solved,
        w.device_tangential_offers,
        w.device_tangential_solved,
        g.calls,
        g.iterations,
        g.products,
        g.line_trials,
        g.down_steps,
        g.fallbacks,
        g.unsupported,
        g.stagnations,
        g.line_failures,
        d.normal_declined,
        d.normal_solved,
        d.normal_iterations,
        d.tangential_declined,
        d.tangential_solved,
        d.tangential_iterations,
        d.tangential_returned,
        d.tangential_returned_iterations,
    ]
}

fn from_numbers(n: [usize; 31]) -> CallWork {
    CallWork {
        workspace: WorkspaceStats {
            matrix_builds: n[0],
            matrix_hits: n[1],
            normal_solves: n[2],
            normal_hits: n[3],
            normal_iterations: n[4],
            normal_unconverged: n[5],
            tangential_unconverged: n[6],
            tangential_solves: n[7],
            steady_gs_sweeps: n[8],
            convex_gs_sweeps: n[9],
            device_normal_offers: n[10],
            device_normal_solved: n[11],
            device_tangential_offers: n[12],
            device_tangential_solved: n[13],
            gd: GdStats {
                calls: n[14],
                iterations: n[15],
                products: n[16],
                line_trials: n[17],
                down_steps: n[18],
                fallbacks: n[19],
                unsupported: n[20],
                stagnations: n[21],
                line_failures: n[22],
            },
        },
        device: DeviceWork {
            normal_declined: n[23],
            normal_solved: n[24],
            normal_iterations: n[25],
            tangential_declined: n[26],
            tangential_solved: n[27],
            tangential_iterations: n[28],
            tangential_returned: n[29],
            tangential_returned_iterations: n[30],
        },
    }
}

/// 记录里的一项在原运行里怎样求解。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Route {
    /// 各车轮在主机上逐个求解的一次调用。
    Host,
    /// 各车轮成批交给批设备的一次调用。
    Device,
    /// 只有输入：这一项不对应一次求解调用，工作量各数为零。
    InputsOnly,
}

/// 记录里的一项：一次求解调用，或只有输入的一组车轮。
#[derive(Clone, Debug, PartialEq)]
pub struct RecordedCall {
    /// 记下它的一方给的类别，不为空，也不含空白。
    pub kind: String,
    pub route: Route,
    /// 各车轮，次序同当时。
    pub wheels: Vec<WheelMarkers>,
    /// 这次调用在原运行里的工作量。
    pub work: CallWork,
}

/// 读记录，或由它重建模型失败的原因。
#[derive(Debug)]
pub enum RecordError {
    Io(io::Error),
    /// 文件的这一行（从 1 起）不合格式。
    Format {
        line: usize,
        reason: &'static str,
    },
    /// 这个型面的点列不成型面。
    Profile(ProfileKind, ProfileError),
    /// 设置或摩擦律不成模型。
    Model(WheelRailError),
}

impl std::fmt::Display for RecordError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Io(error) => write!(f, "求解记录读写失败（{error}）"),
            Self::Format { line, reason } => write!(f, "求解记录第 {line} 行：{reason}"),
            Self::Profile(kind, error) => write!(f, "求解记录的 {kind:?} 型面：{error}"),
            Self::Model(error) => write!(f, "求解记录的模型：{error}"),
        }
    }
}

impl std::error::Error for RecordError {}

impl From<io::Error> for RecordError {
    fn from(error: io::Error) -> Self {
        Self::Io(error)
    }
}

/// 往一个文件里追加调用的记录器。可由多条线程共用：一行在调用线程里拼好，只在写出时持锁。
pub struct SolveRecorder {
    out: Mutex<BufWriter<File>>,
}

impl SolveRecorder {
    /// 新建文件并写下头部。同名文件被覆盖。
    pub fn create(path: &Path, header: &RecordHeader) -> io::Result<Self> {
        let s = &header.settings;
        let mut text = format!(
            "{TITLE}\n# SI units; a marker is its origin and the columns of its rotation\n"
        );
        write_line(
            &mut text,
            "settings",
            &[
                s.nominal_radius,
                s.youngs_modulus,
                s.poisson,
                s.friction,
                s.dx,
                s.ds,
                s.eps,
            ],
            &[s.maxgs, s.maxin, s.npot_max],
        );
        match header.friction_law {
            Some(law) => write_line(&mut text, "friction exponential", &law, &[]),
            None => text.push_str("friction constant\n"),
        }
        let solved = if header.loads_on_device {
            "device"
        } else {
            "host"
        };
        let _ = writeln!(
            text,
            "origin {} {} {solved}",
            header.grid_capacity, header.normal_solution_capacity
        );
        let _ = writeln!(text, "work {}", WORK_NAMES.join(" "));
        for (name, points) in [("rail", &header.rail), ("wheel", &header.wheel)] {
            let _ = write!(text, "{name} {}", points.len());
            points
                .iter()
                .flatten()
                .for_each(|v| push_float(&mut text, *v));
            text.push('\n');
        }
        let mut out = BufWriter::new(File::create(path)?);
        out.write_all(text.as_bytes())?;
        Ok(Self {
            out: Mutex::new(out),
        })
    }

    /// 追加一项。类别为空或含空白时不写。
    pub fn append(&self, call: &RecordedCall) -> io::Result<()> {
        let kind = &call.kind;
        if kind.is_empty() || kind.contains(char::is_whitespace) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "the kind of a recorded call is one word",
            ));
        }
        let route = match call.route {
            Route::Host => "host",
            Route::Device => "device",
            Route::InputsOnly => "inputs",
        };
        let mut line = format!("call {kind} {route} {}", call.wheels.len());
        for count in numbers(&call.work) {
            let _ = write!(line, " {count}");
        }
        for w in &call.wheels {
            line.push_str(match w.side {
                Side::Left => " L",
                Side::Right => " R",
            });
            for v in components(w) {
                push_float(&mut line, v);
            }
        }
        line.push('\n');
        self.out.lock().unwrap().write_all(line.as_bytes())
    }

    /// 把缓冲的写出并关闭文件。
    pub fn finish(self) -> io::Result<()> {
        self.out.into_inner().unwrap().flush()
    }
}

/// 一个车轮的 30 个数：钢轨标记、车轮标记各 12 个（原点，再是旋转的三列），速度，角速度。
fn components(w: &WheelMarkers) -> [f64; 30] {
    let mut out = [0.; 30];
    let vectors = [w.rail.origin]
        .into_iter()
        .chain(w.rail.rotation.columns)
        .chain([w.wheel.origin])
        .chain(w.wheel.rotation.columns)
        .chain([w.velocity, w.angular_velocity]);
    for (i, v) in vectors.enumerate() {
        out[3 * i..3 * i + 3].copy_from_slice(&[v.x, v.y, v.z]);
    }
    out
}

fn wheel_of(side: Side, v: &[f64; 30]) -> WheelMarkers {
    let vector = |i: usize| Vec3::new(v[3 * i], v[3 * i + 1], v[3 * i + 2]);
    let marker = |i: usize| {
        Marker::new(
            vector(i),
            RotMat {
                columns: [vector(i + 1), vector(i + 2), vector(i + 3)],
            },
        )
    };
    WheelMarkers {
        side,
        rail: marker(0),
        wheel: marker(4),
        velocity: vector(8),
        angular_velocity: vector(9),
    }
}

// 最短而能逐位读回的十进制写法，负零带符号。
fn push_float(text: &mut String, value: f64) {
    let _ = write!(text, " {value:?}");
}

fn write_line(text: &mut String, name: &str, floats: &[f64], counts: &[usize]) {
    text.push_str(name);
    floats.iter().for_each(|v| push_float(text, *v));
    for count in counts {
        let _ = write!(text, " {count}");
    }
    text.push('\n');
}

/// 一行的各词，按次序取用。
struct Words<'a> {
    line: usize,
    words: std::str::SplitWhitespace<'a>,
}

impl<'a> Words<'a> {
    fn fail<T>(&self, reason: &'static str) -> Result<T, RecordError> {
        Err(RecordError::Format {
            line: self.line,
            reason,
        })
    }
    fn word(&mut self) -> Result<&'a str, RecordError> {
        match self.words.next() {
            Some(word) => Ok(word),
            None => self.fail("too few entries"),
        }
    }
    fn expect(&mut self, name: &'static str) -> Result<(), RecordError> {
        if self.word()? == name {
            Ok(())
        } else {
            self.fail("an unexpected line")
        }
    }
    fn float(&mut self) -> Result<f64, RecordError> {
        match self.word()?.parse() {
            Ok(value) => Ok(value),
            Err(_) => self.fail("an entry is no number"),
        }
    }
    fn count(&mut self) -> Result<usize, RecordError> {
        match self.word()?.parse() {
            Ok(value) => Ok(value),
            Err(_) => self.fail("an entry is no count"),
        }
    }
    fn end(mut self) -> Result<(), RecordError> {
        match self.words.next() {
            None => Ok(()),
            Some(_) => self.fail("too many entries"),
        }
    }
}

/// 读回一份记录：头部，和按文件次序的各次调用。
pub fn read_record(path: &Path) -> Result<(RecordHeader, Vec<RecordedCall>), RecordError> {
    let mut lines = BufReader::new(File::open(path)?).lines().enumerate();
    let mut text = String::new();
    // 下一个不是注释的行；文件到头时为假。
    let mut next = |text: &mut String| -> Result<Option<usize>, RecordError> {
        for (index, line) in lines.by_ref() {
            *text = line?;
            if !text.starts_with('#') {
                return Ok(Some(index + 1));
            }
        }
        Ok(None)
    };
    let missing = |line| RecordError::Format {
        line,
        reason: "the record ends in its header",
    };
    let mut header_line = |text: &mut String, last: &mut usize| -> Result<(), RecordError> {
        *last = next(text)?.ok_or(missing(*last + 1))?;
        Ok(())
    };

    let mut line = 0;
    header_line(&mut text, &mut line)?;
    if text != TITLE {
        return Err(RecordError::Format {
            line,
            reason: "not a solve record of this version",
        });
    }

    header_line(&mut text, &mut line)?;
    let mut w = Words {
        line,
        words: text.split_whitespace(),
    };
    w.expect("settings")?;
    let settings = MarkerSettings {
        nominal_radius: w.float()?,
        youngs_modulus: w.float()?,
        poisson: w.float()?,
        friction: w.float()?,
        dx: w.float()?,
        ds: w.float()?,
        eps: w.float()?,
        maxgs: w.count()?,
        maxin: w.count()?,
        npot_max: w.count()?,
    };
    w.end()?;

    header_line(&mut text, &mut line)?;
    let mut w = Words {
        line,
        words: text.split_whitespace(),
    };
    w.expect("friction")?;
    let friction_law = match w.word()? {
        "constant" => None,
        "exponential" => Some([w.float()?, w.float()?]),
        _ => return w.fail("an unknown friction"),
    };
    w.end()?;

    header_line(&mut text, &mut line)?;
    let mut w = Words {
        line,
        words: text.split_whitespace(),
    };
    w.expect("origin")?;
    let (grid_capacity, normal_solution_capacity) = (w.count()?, w.count()?);
    let loads_on_device = match w.word()? {
        "host" => false,
        "device" => true,
        _ => return w.fail("neither host nor device"),
    };
    w.end()?;

    header_line(&mut text, &mut line)?;
    let mut w = Words {
        line,
        words: text.split_whitespace(),
    };
    w.expect("work")?;
    for name in WORK_NAMES {
        if w.word()? != name {
            return w.fail("other counts of work than this version writes");
        }
    }
    w.end()?;

    let mut profiles = [Vec::new(), Vec::new()];
    for (name, points) in ["rail", "wheel"].into_iter().zip(&mut profiles) {
        header_line(&mut text, &mut line)?;
        let mut w = Words {
            line,
            words: text.split_whitespace(),
        };
        w.expect(name)?;
        for _ in 0..w.count()? {
            points.push([w.float()?, w.float()?]);
        }
        w.end()?;
    }
    let [rail, wheel] = profiles;

    let mut calls = Vec::new();
    while let Some(line) = next(&mut text)? {
        let mut w = Words {
            line,
            words: text.split_whitespace(),
        };
        w.expect("call")?;
        let kind = w.word()?.to_string();
        let route = match w.word()? {
            "host" => Route::Host,
            "device" => Route::Device,
            "inputs" => Route::InputsOnly,
            _ => return w.fail("neither host, device nor inputs"),
        };
        let wheel_count = w.count()?;
        let mut work = [0; 31];
        for slot in &mut work {
            *slot = w.count()?;
        }
        let mut wheels = Vec::with_capacity(wheel_count);
        for _ in 0..wheel_count {
            let side = match w.word()? {
                "L" => Side::Left,
                "R" => Side::Right,
                _ => return w.fail("a side is neither L nor R"),
            };
            let mut values = [0.; 30];
            for slot in &mut values {
                *slot = w.float()?;
            }
            wheels.push(wheel_of(side, &values));
        }
        w.end()?;
        calls.push(RecordedCall {
            kind,
            route,
            wheels,
            work: from_numbers(work),
        });
    }
    Ok((
        RecordHeader {
            settings,
            friction_law,
            rail,
            wheel,
            grid_capacity,
            normal_solution_capacity,
            loads_on_device,
        },
        calls,
    ))
}

/// 一个车轮的输入与记录里此前各项的车轮相比。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Seen {
    /// 此前有一个车轮，侧别、两个标记、速度和角速度都与它逐位相同。
    Same,
    /// 没有全同的，但有一个侧别和两个标记与它逐位相同：只有速度或角速度不同。
    SameMarkers,
    /// 此前没有侧别和两个标记都与它相同的车轮。
    New,
}

/// 逐项、逐个车轮给出它与此前各项的车轮的关系。同一项里的车轮互不相比。
pub fn seen_before(calls: &[RecordedCall]) -> Vec<Vec<Seen>> {
    let bits = |w: &WheelMarkers| {
        let mut key = [0u64; 31];
        key[0] = u64::from(w.side == Side::Right);
        for (slot, v) in key[1..].iter_mut().zip(components(w)) {
            *slot = v.to_bits();
        }
        key
    };
    let mut whole: HashSet<[u64; 31]> = HashSet::new();
    let mut markers: HashSet<[u64; 25]> = HashSet::new();
    let placed = |key: &[u64; 31]| -> [u64; 25] { key[..25].try_into().unwrap() };
    calls
        .iter()
        .map(|call| {
            let keys: Vec<_> = call.wheels.iter().map(bits).collect();
            let seen = keys
                .iter()
                .map(|key| {
                    if whole.contains(key) {
                        Seen::Same
                    } else if markers.contains(&placed(key)) {
                        Seen::SameMarkers
                    } else {
                        Seen::New
                    }
                })
                .collect();
            for key in keys {
                markers.insert(placed(&key));
                whole.insert(key);
            }
            seen
        })
        .collect()
}
