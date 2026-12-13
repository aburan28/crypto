//! Optional proof search with the native HiGHS C API. No solver status
//! or floating-point value is trusted by the standalone certificate reader.
use std::ffi::{c_char, c_void};
type H = *mut c_void;
#[link(name = "highs")]
extern "C" {
    fn Highs_create() -> H;
    fn Highs_run(h: H) -> i32;
    fn Highs_readModel(h: H, f: *const c_char) -> i32;
    fn Highs_setBoolOptionValue(h: H, k: *const c_char, v: i32) -> i32;
    fn Highs_setStringOptionValue(h: H, k: *const c_char, v: *const c_char) -> i32;
    fn Highs_setIntOptionValue(h: H, k: *const c_char, v: i32) -> i32;
    fn Highs_getNumCol(h: H) -> i32;
    fn Highs_getNumRow(h: H) -> i32;
    fn Highs_getSolution(h: H, x: *mut f64, rc: *mut f64, r: *mut f64, y: *mut f64) -> i32;
    fn Highs_getModelStatus(h: H) -> i32;
    fn Highs_getObjectiveValue(h: H) -> f64;
    fn Highs_changeColBounds(h: H, j: i32, l: f64, u: f64) -> i32;
    fn Highs_setDoubleOptionValue(h: H, k: *const c_char, v: f64) -> i32;
    fn Highs_getBasis(h: H, c: *mut i32, r: *mut i32) -> i32;
    fn Highs_setBasis(h: H, c: *const i32, r: *const i32) -> i32;
    fn Highs_getColName(h: H, j: i32, name: *mut c_char) -> i32;
    fn Highs_destroy(h: H);
}
unsafe fn start(path: &str) -> H {
    let h = Highs_create();
    Highs_setBoolOptionValue(h, c"output_flag".as_ptr(), 0);
    Highs_setIntOptionValue(h, c"threads".as_ptr(), 1);
    Highs_setStringOptionValue(h, c"presolve".as_ptr(), c"off".as_ptr());
    assert_eq!(
        Highs_readModel(h, std::ffi::CString::new(path).unwrap().as_ptr()),
        0
    );
    h
}

use std::io::{BufWriter, Write};
const ROWS: usize = 390;
type Basis = (Vec<i32>, Vec<i32>);
struct Task {
    basis: Basis,
    path: Vec<(usize, bool)>,
}
struct Job<'a> {
    h: H,
    k: usize,
    cols: &'a [Vec<usize>],
    names: Vec<usize>,
    state: Vec<i8>,
    x: Vec<f64>,
    y: Vec<f64>,
    visits: usize,
    calls: usize,
    active: Vec<(usize, bool)>,
    f: BufWriter<std::fs::File>,
}
fn file(dir: &str, i: usize) -> String {
    format!("{dir}/part-{i}")
}
impl<'a> Job<'a> {
    unsafe fn make(dir: &str, k: usize, cols: &'a [Vec<usize>], i: usize) -> Self {
        let h = start(&format!("{dir}/cover.lp"));
        let n = Highs_getNumCol(h) as usize;
        assert_eq!(Highs_getNumRow(h), ROWS as i32);
        assert_eq!(
            Highs_setDoubleOptionValue(h, c"objective_bound".as_ptr(), k as f64 + 0.0004),
            0
        );
        let names = (0..n)
            .map(|j| {
                let mut name = [0i8; 512];
                assert_eq!(Highs_getColName(h, j as i32, name.as_mut_ptr()), 0);
                std::ffi::CStr::from_ptr(name.as_ptr()).to_str().unwrap()[1..]
                    .parse()
                    .unwrap()
            })
            .collect::<Vec<usize>>();
        Self {
            h,
            k,
            cols,
            names,
            state: vec![0; n],
            x: vec![0.; n],
            y: vec![0.; ROWS],
            visits: 0,
            calls: 0,
            active: vec![],
            f: BufWriter::new(std::fs::File::create(file(dir, i)).unwrap()),
        }
    }
    unsafe fn fix(&mut self, j: usize, yes: bool) {
        self.active.push((j, yes));
        self.state[j] = if yes { 1 } else { -1 };
        let z = if yes { 1. } else { 0. };
        assert_eq!(Highs_changeColBounds(self.h, j as i32, z, z), 0);
    }
    unsafe fn undo(&mut self) {
        let (j, _) = self.active.pop().unwrap();
        self.state[j] = 0;
        assert_eq!(Highs_changeColBounds(self.h, j as i32, 0., 1e30), 0);
    }
    fn leaf(&mut self) -> bool {
        let mut w = self
            .y
            .iter()
            .map(|x| (x.max(0.) * 1e8).round() as u64)
            .collect::<Vec<_>>();
        let mut budget = self.k;
        for &(j, yes) in &self.active {
            if yes {
                budget -= 1;
                for &i in &self.cols[self.names[j]] {
                    w[i] = 0;
                }
            }
        }
        let total = w.iter().sum::<u64>();
        if total == 0 {
            return false;
        }
        for (&slot, &b) in self.names.iter().zip(&self.state) {
            if b == 0 && self.cols[slot].iter().map(|&i| w[i]).sum::<u64>() * budget as u64 >= total
            {
                return false;
            }
        }
        write!(self.f, "L").unwrap();
        for (i, &a) in w.iter().enumerate() {
            if a != 0 {
                write!(self.f, " {i} {a}").unwrap();
            }
        }
        writeln!(self.f).unwrap();
        true
    }
    unsafe fn rec(&mut self, mut forks: Option<&mut Vec<Task>>) {
        self.visits += 1;
        let h = self.h;
        for pass in 0..2 {
            self.calls += 1;
            assert!(Highs_run(h) >= 0);
            let status = Highs_getModelStatus(h);
            assert!(matches!(status, 7 | 11), "status {status}");
            assert_eq!(
                Highs_getSolution(
                    h,
                    self.x.as_mut_ptr(),
                    std::ptr::null_mut(),
                    std::ptr::null_mut(),
                    self.y.as_mut_ptr()
                ),
                0
            );
            if pass == 1 {
                Highs_setDoubleOptionValue(h, c"objective_bound".as_ptr(), self.k as f64 + 0.0004);
            }
            if status == 7 && Highs_getObjectiveValue(h) < self.k as f64 + 1e-6 {
                break;
            }
            if self.leaf() {
                return;
            }
            assert!(
                pass == 0,
                "failed leaf {} {}",
                status,
                Highs_getObjectiveValue(h)
            );
            Highs_setDoubleOptionValue(h, c"objective_bound".as_ptr(), 1e30);
        }
        let j = (0..self.x.len())
            .filter(|&j| self.state[j] == 0 && self.x[j] > 1e-7)
            .max_by_key(|&j| (self.x[j] * 1e8) as i64)
            .unwrap_or_else(|| {
                panic!(
                    "projected cover {:?}",
                    self.active
                        .iter()
                        .filter_map(|&(i, b)| b.then_some(self.names[i]))
                        .collect::<Vec<_>>()
                )
            });
        writeln!(self.f, "B {}", self.names[j]).unwrap();
        let mut cb = vec![0; self.state.len()];
        let mut rb = vec![0; ROWS];
        assert_eq!(Highs_getBasis(h, cb.as_mut_ptr(), rb.as_mut_ptr()), 0);
        self.fix(j, true);
        if let Some(tasks) = forks.as_mut() {
            writeln!(self.f, "P {}", tasks.len() + 1).unwrap();
            tasks.push(Task {
                basis: (cb, rb),
                path: self.active.clone(),
            });
            self.undo();
        } else {
            self.rec(None);
            self.undo();
            assert_eq!(Highs_setBasis(h, cb.as_ptr(), rb.as_ptr()), 0);
        }
        self.fix(j, false);
        self.rec(forks);
        self.undo();
    }
}
impl Drop for Job<'_> {
    fn drop(&mut self) {
        unsafe { Highs_destroy(self.h) }
    }
}
fn main() {
    let a = std::env::args().collect::<Vec<_>>();
    let dir = &a[1];
    let k = a[2].parse().unwrap();
    let mut cols = vec![vec![]; 31792];
    for (i, line) in std::fs::read_to_string(format!("{dir}/cover.lp"))
        .unwrap()
        .lines()
        .skip(3)
        .take(ROWS)
        .enumerate()
    {
        for word in line.split_whitespace().filter_map(|s| s.strip_prefix('x')) {
            cols[word.parse::<usize>().unwrap()].push(i);
        }
    }
    let mut tasks = vec![];
    unsafe {
        let mut job = Job::make(dir, k, &cols, 0);
        job.rec(Some(&mut tasks));
        println!("root {} {}", job.visits, job.calls);
    }
    let next = std::sync::atomic::AtomicUsize::new(0);
    std::thread::scope(|scope| {
        for _ in 0..4 {
            scope.spawn(|| loop {
                let j = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                let Some(t) = tasks.get(j) else {
                    break;
                };
                unsafe {
                    let mut sub = Job::make(dir, k, &cols, j + 1);
                    for &(c, b) in &t.path {
                        sub.fix(c, b);
                    }
                    assert_eq!(
                        Highs_setBasis(sub.h, t.basis.0.as_ptr(), t.basis.1.as_ptr()),
                        0
                    );
                    sub.rec(None);
                    println!("part {} {} {}", j + 1, sub.visits, sub.calls);
                }
            });
        }
    });
}
