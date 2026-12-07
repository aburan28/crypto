//! Census rows as recorded. Every key is read with `get` (panics when absent).
use crate::json;

pub struct Kernel {
    pub l: i64,
    pub val: u64,
    pub aa: bool,
    pub label: i32, // +1 jac, -1 twist, 0 degenerate, as recorded
}

pub struct Row {
    pub p: u64,
    pub curve: u64,
    pub draw: i64,
    pub f: Vec<u64>,
    pub n: [i64; 3],
    pub nj: u64,
    pub t: u64,
    pub c: u64,
    pub k: [Kernel; 2],
}

fn code(s: &str) -> i32 {
    match s {
        "jac" => 1,
        "twist" => -1,
        "degenerate" => 0,
        other => panic!("unknown label {:?}", other),
    }
}

pub fn load(path: &str) -> Vec<Row> {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("read {}: {}", path, e));
    let mut rows = Vec::new();
    for line in text.lines() {
        if line.trim().is_empty() {
            continue;
        }
        let j = json::parse(line);
        let ks = j.get("kernels").arr();
        assert_eq!(ks.len(), 2, "each row must carry exactly two kernels");
        let mk = |x: &json::J| Kernel {
            l: x.get("L").int(),
            val: x.get("val").int() as u64,
            aa: x.get("aa").boolean(),
            label: code(x.get("label").string()),
        };
        let nn = j.get("N").arr();
        assert_eq!(nn.len(), 3);
        rows.push(Row {
            p: j.get("p").int() as u64,
            curve: j.get("curve").int() as u64,
            draw: j.get("draw").int(),
            f: j.get("f").arr().iter().map(|x| x.int() as u64).collect(),
            n: [nn[0].int(), nn[1].int(), nn[2].int()],
            nj: j.get("nJ").int() as u64,
            t: j.get("t").int() as u64,
            c: j.get("c").int() as u64,
            k: [mk(&ks[0]), mk(&ks[1])],
        });
    }
    rows
}
