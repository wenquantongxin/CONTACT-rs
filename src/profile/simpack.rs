use super::{Point, ProfileError, ProfileKind};

pub(super) struct Settings {
    pub min_distance: f64,
    pub shift: Point,
    pub rotation: f64,
    pub y_bounds: (f64, f64),
    pub z_bounds: (f64, f64),
    pub mirror_y: i32,
    pub mirror_z: i32,
    pub inversion: i32,
    pub length_units: f64,
    pub angle_units: f64,
}
impl Default for Settings {
    fn default() -> Self {
        Self {
            min_distance: 1e-4,
            shift: (0.0, 0.0),
            rotation: 0.0,
            y_bounds: (-1e9, 1e9),
            z_bounds: (-1e9, 1e9),
            mirror_y: 0,
            mirror_z: 0,
            inversion: -99,
            length_units: 1.0,
            angle_units: 1.0,
        }
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Section {
    Outside,
    Header,
    Spline,
    Points,
}

impl Section {
    fn marker(self, key: &str) -> Result<Self, ProfileError> {
        use Section::*;
        match (self, key) {
            (Outside, "header.begin") => Ok(Header),
            (Header, "header.end") => Ok(Outside),
            (Outside, "spline.begin") => Ok(Spline),
            (Spline, "spline.end") => Ok(Outside),
            (Spline, "point.begin") => Ok(Points),
            (Points, "point.end") => Ok(Spline),
            (
                _,
                "header.begin" | "header.end" | "spline.begin" | "spline.end" | "point.begin"
                | "point.end",
            ) => Err(ProfileError::Input(101)),
            _ => Err(ProfileError::Input(102)),
        }
    }
}

// m_readline.f90:450-642。引号内的等号和注释符均属于值，adjustl 只移动空格。
fn split_line(line: &str) -> (Option<&str>, &str) {
    let mut quoted = false;
    let mut equals = None;
    let mut end = line.len();
    for (i, c) in line.char_indices() {
        match c {
            '"' | '\'' => quoted = !quoted,
            '!' | '%' if !quoted => {
                end = i;
                break;
            }
            '=' if !quoted && equals.is_none() => equals = Some(i),
            _ => {}
        }
    }
    match equals {
        Some(i) => (
            Some(line[..i].trim_matches(' ')),
            line[i + 1..end].trim_matches(' '),
        ),
        None => (None, line[..end].trim_matches(' ')),
    }
}

// 对应 list-directed READ：接受 D 指数、无指数符的指数、重复计数及逗号空项。
// values 在相邻记录之间保留；单列点的第二个坐标继承上一次读入的值。
fn number(word: &str) -> Option<f64> {
    if let Ok(v) = word.parse() {
        return Some(v);
    }
    if word.contains(['d', 'D']) {
        return word.replace(['d', 'D'], "e").parse().ok();
    }
    let i = word.get(1..)?.find(['+', '-'])? + 1;
    format!("{}e{}", &word[..i], &word[i..]).parse().ok()
}

fn read_numbers(text: &str, values: &mut [f64; 20], keyed: bool) -> usize {
    if keyed && text.contains('/') {
        return 0;
    }
    let (text, slash) = text
        .split_once('/')
        .map_or((text, false), |(prefix, _)| (prefix, true));
    if text.trim().is_empty() && !slash {
        return 0;
    }
    let mut n = 0;
    for group in text.split_terminator(',') {
        if group.trim().is_empty() {
            n += 1;
        } else {
            for word in group.split_ascii_whitespace() {
                let (count, digits) = if let Some((rep, v)) = word.split_once('*') {
                    let Ok(rep) = rep.parse::<usize>() else {
                        return n;
                    };
                    if rep == 0 {
                        return n;
                    }
                    (rep, v)
                } else {
                    (1, word)
                };
                let stop = n.saturating_add(count).min(values.len());
                if !digits.is_empty() {
                    let Some(v) = number(digits) else {
                        return n;
                    };
                    values[n..stop].fill(v);
                }
                n = stop;
                if n == values.len() {
                    return n;
                }
            }
        }
        if n == values.len() {
            return n;
        }
    }
    if slash {
        values.len()
    } else {
        n
    }
}

impl Settings {
    fn set(&mut self, key: &str, v: f64, n: usize) -> Result<(), ProfileError> {
        match key {
            "approx.smooth" if n != 1 => return Err(ProfileError::Input(131)),
            "point.dist.min" => self.min_distance = v.max(1e-6),
            "shift.y" => self.shift.0 = v,
            "shift.z" => self.shift.1 = v,
            "rotate" => self.rotation = v,
            "inversion" => self.inversion = v.round() as i32,
            "mirror.y" => self.mirror_y = v.round() as i32,
            "mirror.z" => self.mirror_z = v.round() as i32,
            "bound.y.min" => self.y_bounds.0 = v,
            "bound.y.max" => self.y_bounds.1 = v,
            "bound.z.min" => self.z_bounds.0 = v,
            "bound.z.max" => self.z_bounds.1 = v,
            "units.len.f" => self.length_units = v,
            "units.ang.f" => self.angle_units = v,
            _ => {}
        }
        Ok(())
    }
}

pub(super) fn parse(
    text: &[u8],
    kind: ProfileKind,
) -> Result<(Vec<Point>, Settings), ProfileError> {
    let mut points = Vec::new();
    let mut settings = Settings::default();
    let mut section = Section::Outside;
    let mut values = [0.0; 20];
    for line in text.split(|&b| b == b'\n') {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        // Fortran 的 CHARACTER*256 记录先按字节截取；注释允许含本地编码。
        let raw = String::from_utf8_lossy(&line[..line.len().min(256)]);
        let (key, rhs) = split_line(&raw);
        if key.is_some() || !rhs.is_empty() {
            let n = read_numbers(rhs, &mut values, key.is_some());
            let keyword = key.or_else(|| (n == 0).then_some(rhs));
            if let Some(k) = keyword {
                if (key.is_none() || rhs.is_empty()) && n == 0 {
                    section = section.marker(k)?;
                } else if section == Section::Header {
                    if n != 1 {
                        return Err(ProfileError::Input(111));
                    }
                    if k == "type" {
                        let wheel = values[0].round();
                        match kind {
                            ProfileKind::Rail if wheel != 0.0 => {
                                return Err(ProfileError::Input(112))
                            }
                            ProfileKind::Wheel if wheel != 1.0 => {
                                return Err(ProfileError::Input(113))
                            }
                            _ => {}
                        }
                    }
                } else if section == Section::Spline {
                    settings.set(k, values[0], n)?;
                }
            } else if section == Section::Points && (1..=3).contains(&n) {
                points.push((values[0], values[1]));
            }
            // getNonemptyLine 跳过空行与纯注释行；有效记录处理完后才在原文中查找结束标记。
            if raw.contains("spline.end") {
                return Ok((points, settings));
            }
        }
    }
    Err(ProfileError::Input(100))
}
