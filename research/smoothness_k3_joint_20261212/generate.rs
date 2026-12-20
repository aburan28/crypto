//! Optional discovery via the HiGHS C API. Run in the output directory
//! containing projection.tsv and top/. Check the emitted proofs with verify.rs.
const N: usize = 31792;
fn cases() -> Vec<Vec<[usize; 2]>> {
    std::fs::read_to_string("top/support-4.tsv")
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| {
            l.split('\t')
                .nth(2)
                .unwrap()
                .split(';')
                .map(|w| {
                    let mut a = w.split(',').map(|x| x.parse().unwrap());
                    let x = a.next().unwrap();
                    [x, a.next().unwrap_or(x)]
                })
                .collect()
        })
        .collect()
}
use std::ffi::{c_char, c_void};
use std::ptr::null;
type H = *mut c_void;
#[link(name = "highs")]
extern "C" {
    fn Highs_create() -> H;
    fn Highs_destroy(h: H);
    fn Highs_setBoolOptionValue(h: H, k: *const c_char, v: i32) -> i32;
    fn Highs_setStringOptionValue(h: H, k: *const c_char, v: *const c_char) -> i32;
    fn Highs_setIntOptionValue(h: H, k: *const c_char, v: i32) -> i32;
    fn Highs_run(h: H) -> i32;
    fn Highs_getObjectiveValue(h: H) -> f64;
    fn Highs_getModelStatus(h: H) -> i32;
    fn Highs_addCols(
        h: H,
        n: i32,
        c: *const f64,
        l: *const f64,
        u: *const f64,
        nz: i32,
        s: *const i32,
        i: *const i32,
        v: *const f64,
    ) -> i32;
    fn Highs_addRows(
        h: H,
        n: i32,
        l: *const f64,
        u: *const f64,
        nz: i32,
        s: *const i32,
        i: *const i32,
        v: *const f64,
    ) -> i32;
    fn Highs_getSolution(h: H, x: *mut f64, c: *mut f64, r: *mut f64, y: *mut f64) -> i32;
    fn Highs_changeColBounds(h: H, i: i32, l: f64, u: f64) -> i32;
}
const START: usize = 15504;
const K: usize = N + 176;
unsafe fn init() -> H {
    let h = Highs_create();
    Highs_setBoolOptionValue(h, c"output_flag".as_ptr(), 0);
    Highs_setStringOptionValue(h, c"presolve".as_ptr(), c"off".as_ptr());
    Highs_setIntOptionValue(h, c"threads".as_ptr(), 1);
    let mut costs = [1.; K];
    costs[N..].fill(0.);
    let z = [0.; K];
    let u = [1e30; K];
    assert_eq!(
        Highs_addCols(
            h,
            (K - START) as i32,
            costs[START..].as_ptr(),
            z.as_ptr(),
            u.as_ptr(),
            0,
            null(),
            null(),
            null()
        ),
        0
    );
    let idx = (N - START..K - START).map(|x| x as i32).collect::<Vec<_>>();
    assert_eq!(
        Highs_addRows(h, 1, &1., &1., 176, &0, idx.as_ptr(), [1.; 176].as_ptr()),
        0
    );
    h
}
unsafe fn push(h: H, rs: &[(usize, Vec<usize>)], pairs: &[[usize; 2]]) {
    let mut idx = vec![];
    let mut start = vec![];
    for (_, row) in rs {
        start.push(idx.len() as i32);
        idx.extend(row.iter().map(|&x| (x - START) as i32));
        for (k, &[a, b]) in pairs.iter().enumerate() {
            if row.binary_search(&a).is_ok() || row.binary_search(&b).is_ok() {
                idx.push((N - START + k) as i32);
            }
        }
    }
    assert_eq!(
        Highs_addRows(
            h,
            rs.len() as i32,
            vec![1.; rs.len()].as_ptr(),
            vec![1e30; rs.len()].as_ptr(),
            idx.len() as i32,
            start.as_ptr(),
            idx.as_ptr(),
            vec![1.; idx.len()].as_ptr()
        ),
        0
    );
}
unsafe fn solve() {
    let cs = cases();
    let pairs = &cs[276];
    let mut rows = std::fs::read_to_string("projection.tsv")
        .unwrap()
        .lines()
        .enumerate()
        .filter_map(|(i, l)| {
            let s = l.split_once('\t').unwrap().1;
            (!s.is_empty()).then(|| {
                (
                    i,
                    s.split(',')
                        .map(|x| x.parse().unwrap())
                        .collect::<Vec<usize>>(),
                )
            })
        })
        .collect::<Vec<_>>();
    let initial = rows
        .iter()
        .cloned()
        .collect::<std::collections::BTreeMap<_, _>>();
    let h = init();
    push(h, &rows, pairs);
    let mut x = [0.; K];
    let now = std::time::Instant::now();
    for step in 0..=12 {
        assert_eq!(Highs_run(h), 0);
        assert_eq!(Highs_getModelStatus(h), 7);
        let mut y = vec![0.; rows.len() + 1];
        assert_eq!(
            Highs_getSolution(
                h,
                x[START..].as_mut_ptr(),
                std::ptr::null_mut(),
                std::ptr::null_mut(),
                y.as_mut_ptr()
            ),
            0
        );
        let obj = Highs_getObjectiveValue(h);
        println!(
            "step={step} rows={} obj={obj:.7} ms={}",
            rows.len(),
            now.elapsed().as_millis()
        );
        if step >= 11 {
            let mut cert = String::new();
            for ((i, r), &w) in rows.iter().zip(&y[1..]) {
                let t = (w * 1e7).round() as u64;
                if t == 0 {
                    continue;
                }
                let mut bits = vec![];
                for &[a, b] in &cs[*i] {
                    let first = r.binary_search(&a).is_ok();
                    assert!(first || r.binary_search(&b).is_ok());
                    if a != b {
                        bits.push(u32::from(!first));
                    }
                }
                let code = bits
                    .chunks(4)
                    .map(|chunk| {
                        std::char::from_digit(chunk.iter().rev().fold(0, |z, &b| z * 2 + b), 16)
                            .unwrap()
                    })
                    .collect::<String>();
                cert += &format!("{} {t} {code}\n", i + 1);
            }
            std::fs::write(format!("proof-{}", step % 2), cert).unwrap();
            if step == 11 {
                // Replace the odd group by the even group after saving the first dual.
                for j in (1..176).step_by(2) {
                    assert_eq!(Highs_changeColBounds(h, (N - START + j) as i32, 0., 0.), 0);
                }
                for j in (0..176).step_by(2) {
                    assert_eq!(Highs_changeColBounds(h, (N - START + j) as i32, 0., 1.), 0);
                }
            }
            continue;
        }
        if step == 10 {
            for j in (0..176).step_by(2) {
                assert_eq!(Highs_changeColBounds(h, (N - START + j) as i32, 0., 0.), 0);
            }
            continue;
        }
        let mut add = vec![];
        let mut pay = x;
        for (j, &[a, b]) in pairs.iter().enumerate() {
            pay[a] += x[N + j];
            pay[b] += x[N + j];
        }
        for (&i, def) in &initial {
            let mut r = vec![];
            for &[a, b] in &cs[i] {
                let za = (pay[a] * 1e9).round() as i64;
                let zb = (pay[b] * 1e9).round() as i64;
                r.push(if za < zb || (za == zb && def.binary_search(&a).is_ok()) {
                    a
                } else {
                    b
                });
            }
            r.sort_unstable();
            r.dedup();
            let mut cost = r.iter().map(|&j| x[j]).sum::<f64>();
            for (j, &[a, b]) in pairs.iter().enumerate() {
                if x[N + j] > 0. && (r.binary_search(&a).is_ok() || r.binary_search(&b).is_ok()) {
                    cost += x[N + j];
                }
            }
            if cost < 0.999999 {
                add.push(((cost * 1e9) as i64, (i, r)));
            }
        }
        add.sort_unstable();
        let add = add.into_iter().take(240).map(|x| x.1).collect::<Vec<_>>();
        push(h, &add, pairs);
        rows.extend(add);
    }
    Highs_destroy(h);
}
fn main() {
    unsafe { solve() }
}
