//! ConvexGS 与 GDsteady 的库参照。场只记录接触单元，历史在每轮 TANG 重新编号。
use contact_rs::normal::UniformGrid;
use contact_rs::tangential::{Creepage, TangentialIteration};
use std::collections::{HashMap, HashSet};
use std::path::Path;

type Row = HashMap<String, String>;

/// 这里的参照表不含带引号的逗号或换行。
fn table(path: &Path) -> Vec<Row> {
    let text = std::fs::read_to_string(path)
        .unwrap_or_else(|e| panic!("无法读取 {}: {e}", path.display()));
    let mut lines = text
        .lines()
        .enumerate()
        .filter(|(_, s)| !s.starts_with('#') && !s.trim().is_empty());
    let cols: Vec<_> = lines.next().expect("表头").1.split(',').collect();
    assert_eq!(
        cols.iter().collect::<HashSet<_>>().len(),
        cols.len(),
        "{path:?}：列名重复"
    );
    lines
        .map(|(i, line)| {
            let values = line.split(',');
            assert_eq!(
                values.clone().count(),
                cols.len(),
                "{path:?} 第 {} 行的列数",
                i + 1
            );
            cols.iter()
                .zip(values)
                .map(|(c, v)| (c.to_string(), v.to_string()))
                .collect()
        })
        .collect()
}

pub fn f(r: &Row, c: &str) -> f64 {
    r[c].parse()
        .unwrap_or_else(|e| panic!("列 {c} = {:?}: {e}", r[c]))
}

pub fn u(r: &Row, c: &str) -> usize {
    r[c].parse()
        .unwrap_or_else(|e| panic!("列 {c} = {:?}: {e}", r[c]))
}

pub struct Run {
    pub case: Row,
    pub tag: String,
    pub eps: f64,
    pub result: Row,
    pub grid: UniformGrid,
    pub el: Vec<u8>,
    /// 全网格上的 pn、px、py、sx、sy。
    pub fields: [Vec<f64>; 5],
    pub history: Vec<TangentialIteration>,
}

impl Run {
    pub fn creepage(&self) -> Creepage {
        Creepage {
            cksi: f(&self.case, "cksi"),
            ceta: f(&self.case, "ceta"),
            cphi: f(&self.case, "cphi"),
        }
    }

    fn add_field(&mut self, row: &Row) {
        let (x, y) = (u(row, "ix"), u(row, "iy"));
        let g = self.grid;
        assert!(x < g.mx && y < g.my, "{}：坐标越界 ({x}, {y})", self.tag);
        let i = x + g.mx * y;
        assert_eq!(self.el[i], 0, "{}：重复坐标 ({x}, {y})", self.tag);
        let el = u(row, "el");
        assert!(matches!(el, 1 | 2), "{}：接触单元状态 {el}", self.tag);
        self.el[i] = el as u8;
        for (field, name) in self.fields.iter_mut().zip(["pn", "px", "py", "sx", "sy"]) {
            field[i] = f(row, name);
        }
    }

    fn add_step(&mut self, row: &Row, column: &str) {
        let iteration = u(row, column);
        let (call, prev) = self
            .history
            .last()
            .map_or((0, 0), |h| (h.call, h.iteration));
        let call = if iteration == 1 {
            call + 1
        } else {
            assert_eq!(iteration, prev + 1, "{}：第 {call} 轮步号", self.tag);
            call
        };
        self.history.push(TangentialIteration {
            call,
            iteration,
            adhesion: u(row, "nadh"),
            slip: u(row, "nslip"),
            dif: f(row, "dif"),
            difid: f(row, "difid"),
        });
    }

    fn check_counts(&self, length: &str) {
        let counts = [1, 2].map(|state| self.el.iter().filter(|&&el| el == state).count());
        let n = counts[0] + counts[1];
        assert!(n > 0, "{}：没有场数据", self.tag);
        assert_eq!(
            counts,
            [u(&self.result, "nadh"), u(&self.result, "nslip")],
            "{}：粘滑单元数",
            self.tag
        );
        assert_eq!(
            self.history.len(),
            u(&self.result, length),
            "{}：记录数",
            self.tag
        );
        let last = self.history.last().expect("缺少迭代记录");
        assert_eq!(
            last.call,
            u(&self.result, "ittang"),
            "{}：TANG 轮数",
            self.tag
        );
        for h in &self.history {
            assert_eq!(
                h.adhesion + h.slip,
                n,
                "{}：第 {} 轮第 {} 步的接触单元数",
                self.tag,
                h.call,
                h.iteration
            );
        }
    }
}

pub fn read_runs(solver: &str) -> Vec<Run> {
    let (step, length) = match solver {
        "gdsteady" => ("itgd", "steps"),
        "convexgs" => ("itgs", "nhist"),
        _ => panic!("未知的参照表 {solver}"),
    };
    // 设备验收从 cuda/ 编译，数据在主库。
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let root = if root.ends_with("cuda") {
        root.parent().unwrap()
    } else {
        root
    };
    let dir = root.join("tests/data").join(solver);
    let mut cases = HashMap::new();
    for row in table(&dir.join("cases.csv")) {
        let name = row["case"].clone();
        assert!(cases.insert(name.clone(), row).is_none(), "重复算例 {name}");
    }
    let tag = |r: &Row| format!("{}/{}", r["case"], r["run"]);
    let mut runs = Vec::new();
    let mut index = HashMap::new();
    for result in table(&dir.join("results.csv")) {
        let key = tag(&result);
        assert!(
            index.insert(key.clone(), runs.len()).is_none(),
            "重复运行 {key}"
        );
        let case = cases[&result["case"]].clone();
        let grid = UniformGrid {
            mx: u(&case, "mx"),
            my: u(&case, "my"),
            dx: f(&case, "dx"),
            dy: f(&case, "dy"),
        };
        let n = grid.mx * grid.my;
        runs.push(Run {
            tag: key,
            eps: f(&result, "eps"),
            case,
            result,
            grid,
            el: vec![0; n],
            fields: std::array::from_fn(|_| vec![0.; n]),
            history: vec![],
        });
    }
    assert_eq!(
        runs.iter()
            .map(|r| &r.case["case"])
            .collect::<HashSet<_>>()
            .len(),
        cases.len(),
        "缺少算例的运行记录"
    );
    for row in table(&dir.join("fields.csv")) {
        runs[index[&tag(&row)]].add_field(&row);
    }
    for row in table(&dir.join("history.csv")) {
        runs[index[&tag(&row)]].add_step(&row, step);
    }
    for run in &runs {
        run.check_counts(length);
    }
    runs
}
