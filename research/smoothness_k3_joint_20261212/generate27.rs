//! Optional discovery via the HiGHS C API. Run in the output directory
//! containing projection.tsv, active-mixed and top/. See regenerate.sh.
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
    let mut g = vec![0; N];
    for l in std::fs::read_to_string("top/pool-4.tsv")
        .unwrap()
        .lines()
        .skip(1)
    {
        let (a, b) = l.split_once('\t').unwrap();
        g[a.parse::<usize>().unwrap()] = b
            .split(',')
            .nth(8)
            .unwrap()
            .parse::<i32>()
            .unwrap()
            .unsigned_abs() as usize;
    }
    // Mark the mixed subsystem.
    let mut groups = vec![vec![]; 2];
    for (i, r) in cs.iter().enumerate() {
        let v = r
            .iter()
            .filter(|[x, y]| x == y)
            .map(|e| e[0])
            .collect::<Vec<_>>();
        if v.len() > 0 && v.iter().all(|&x| g[x] == 1) {
            groups[0].push(i);
        }
        if v.len() > 0
            && v.iter().all(|&x| g[x] > 0)
            && v.iter().any(|&x| g[x] == 2)
            && v.iter().any(|&x| g[x] == 1)
        {
            groups[1].push(i);
        }
    }
    let mut set = std::collections::BTreeSet::new();
    for &i in &groups[1] {
        for &[x, y] in &cs[i] {
            set.extend([x, y]);
        }
    }
    let mode = std::env::args().nth(1).unwrap().parse::<usize>().unwrap();
    assert!(matches!(mode, 2 | 4));
    let mut live = std::collections::BTreeSet::new();
    for j in std::fs::read_to_string("active-mixed")
        .unwrap()
        .split_whitespace()
    {
        live.insert(j.parse::<usize>().unwrap());
    }
    if mode == 2 {
        for &j in set.difference(&live) {
            Highs_changeColBounds(h, (j - START) as i32, 0., 0.);
        }
        for (k, &[x, z]) in pairs.iter().enumerate() {
            if [x, z].iter().any(|j| set.contains(j) && !live.contains(j)) {
                Highs_changeColBounds(h, (N - START + k) as i32, 0., 0.);
            }
        }
    }
    let mut idx = set.iter().map(|&j| (j - START) as i32).collect::<Vec<_>>();
    let mut coeff = vec![1.; idx.len()];
    for (j, &[x, y]) in pairs.iter().enumerate() {
        let ct = set.contains(&x) as i32 + set.contains(&y) as i32;
        if ct > 0 {
            idx.push((N - START + j) as i32);
            coeff.push(ct as f64);
        }
    }
    println!("in forced {}", idx.len() - set.len());
    assert_eq!(
        Highs_addRows(
            h,
            1,
            &(if mode >= 3 { 5. } else { 4. }),
            &(if mode == 2 { 4. } else { 1e30 }),
            idx.len() as i32,
            &0,
            idx.as_ptr(),
            coeff.as_ptr()
        ),
        0
    );
    rows.push((0, vec![]));
    let now = std::time::Instant::now();
    let parity = std::env::args().nth(2).unwrap().parse::<usize>().unwrap();
    let valid = |j: usize| {
        mode != 2
            || !pairs[j]
                .iter()
                .any(|x| set.contains(x) && !live.contains(x))
    };
    let tree = std::env::args().nth(3).is_some();
    assert!(if tree {
        mode == 4 && parity < 176
    } else {
        parity < 2
    });
    let mut open = (parity..176)
        .step_by(2)
        .filter(|&j| valid(j))
        .collect::<std::collections::BTreeSet<_>>();
    let mut work = if tree {
        vec![vec![parity]]
    } else {
        vec![open.iter().copied().collect::<Vec<_>>()]
    };
    let mut serial = 0;
    let mut previous: Vec<i32> = vec![];
    let mut paths = vec![vec![]];
    if tree {
        for j in 0..176 {
            assert_eq!(
                Highs_changeColBounds(
                    h,
                    (N - START + j) as i32,
                    0.,
                    if j == parity { 1. } else { 0. }
                ),
                0
            );
        }
    }
    while let Some(mut batch) = work.pop() {
        batch.retain(|j| open.contains(j));
        if batch.is_empty() {
            continue;
        }
        println!(
            "remain={} batch={} first={}",
            open.len(),
            batch.len(),
            batch[0]
        );
        let path: Vec<i32> = if tree { paths.pop().unwrap() } else { vec![] };
        for &j in &previous {
            Highs_changeColBounds(h, j.abs() - START as i32, 0., 1e30);
        }
        let inc = path
            .iter()
            .filter(|&&j| j > 0)
            .map(|&j| j as usize)
            .collect::<Vec<_>>();
        for &j in &path {
            let b = if j > 0 { 1. } else { 0. };
            assert_eq!(Highs_changeColBounds(h, j.abs() - START as i32, b, b), 0);
        }
        previous = path.clone();
        if !tree {
            for j in 0..176 {
                assert_eq!(
                    Highs_changeColBounds(
                        h,
                        (N - START + j) as i32,
                        0.,
                        if batch.contains(&j) { 1. } else { 0. }
                    ),
                    0
                );
            }
        }
        for step in 0..=30 {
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
            if obj > 24.0004 {
                let mut load = vec![0i64; N];
                let mut total = 0;
                let mut paid = [0i64; 176];
                let mut cert = String::new();
                let mut coefficient = 0;
                for ((i, r), &w) in rows.iter().zip(&y[1..]) {
                    let t = (w * 1e7).round() as i64;
                    if r.is_empty() {
                        coefficient = t;
                        continue;
                    }
                    if t <= 0 {
                        continue;
                    }
                    total += t;
                    for &j in r {
                        load[j] += t;
                    }
                    for (j, &[a, b]) in pairs.iter().enumerate() {
                        if r.binary_search(&a).is_ok()
                            || r.binary_search(&b).is_ok()
                            || inc.iter().any(|j| r.binary_search(j).is_ok())
                        {
                            paid[j] += t;
                        }
                    }
                    let mut bits = vec![];
                    for &[a, b] in &cs[*i] {
                        let first = r.binary_search(&a).is_ok();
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
                assert!(mode == 2 || coefficient >= 0);
                for &j in &set {
                    load[j] += coefficient;
                }
                total += coefficient * if mode == 2 { 4 } else { 5 };
                let cap = (START..N)
                    .filter(|&j| !path.iter().any(|q| q.abs() as usize == j))
                    .filter(|j| mode != 2 || !set.contains(j) || live.contains(j))
                    .map(|j| load[j])
                    .max()
                    .unwrap();
                if tree {
                    let [a, b] = pairs[parity];
                    let remain = total
                        - paid[parity]
                        - coefficient
                            * ((set.contains(&a) as i64)
                                + (set.contains(&b) as i64)
                                + inc.iter().filter(|j| set.contains(j)).count() as i64);
                    assert!(remain > (24 - inc.len() as i64) * cap);
                    let code = path
                        .iter()
                        .map(|j| j.to_string())
                        .collect::<Vec<_>>()
                        .join(" ");
                    std::fs::write(
                        format!("repair27/{mode}-x{parity}-{serial:03}"),
                        format!("{mode} {coefficient} {parity} {code}\n{cert}"),
                    )
                    .unwrap();
                    serial += 1;
                    break;
                }

                let mut solved = vec![];
                for &j in &open {
                    let [a, b] = pairs[j];
                    let remain = total
                        - paid[j]
                        - coefficient * ((set.contains(&a) as i64) + (set.contains(&b) as i64));
                    if remain > 24 * cap {
                        solved.push(j);
                    }
                }
                println!(
                    "solved {} of {} coeff={coefficient} cap={cap}",
                    solved.len(),
                    batch.len()
                );
                assert!(batch.iter().all(|j| solved.contains(j)));
                for j in solved {
                    open.remove(&j);
                }
                std::fs::write(
                    format!("cert27/{mode}-{parity}-{serial:03}"),
                    format!("{mode} {coefficient}\n{cert}"),
                )
                .unwrap();
                serial += 1;
                break;
            }
            if tree && (step >= 14 || step >= 4 && obj < 23.93) {
                assert!(path.len() < 12);
                let v = (START..N)
                    .filter(|j| {
                        !pairs[parity].contains(j)
                            && !path.iter().any(|q| q.abs() as usize == *j)
                            && x[*j] > 1e-6
                            && x[*j] < 0.999999
                    })
                    .min_by_key(|&j| ((x[j] - 0.5).abs() * 100000.) as i64)
                    .unwrap();
                let mut left = path.clone();
                left.push(-(v as i32));
                let mut right = path.clone();
                right.push(v as i32);
                paths.push(left);
                paths.push(right);
                work.push(batch.clone());
                work.push(batch.clone());
                break;
            }

            if (batch.len() > 1
                && (step >= if rows.len() < 3000 { 4 } else { 2 } || step >= 1 && obj < 23.78))
                || step == 30
            {
                if batch.len() == 1 {
                    println!("FAILED {:?}", batch);
                    break;
                }
                let mut right = batch.clone();
                let mut left = vec![];
                let mut id = 0;
                right.retain(|&j| {
                    id += 1;
                    if id % 2 == 1 {
                        left.push(j);
                        false
                    } else {
                        true
                    }
                });
                work.push(right);
                work.push(left);
                break;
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
                    if x[N + j] > 0. && (r.binary_search(&a).is_ok() || r.binary_search(&b).is_ok())
                    {
                        cost += x[N + j];
                    }
                }
                if cost < 0.999999 {
                    add.push(((cost * 1e9) as i64, (i, r)));
                }
            }
            add.sort_unstable();
            let add = add.into_iter().take(240).map(|x| x.1).collect::<Vec<_>>();
            if add.is_empty() {
                continue;
            }
            push(h, &add, pairs);
            rows.extend(add);
        }
    }
    if !tree {
        println!("OPEN {:?}", open);
    } else {
        assert!(paths.is_empty());
        println!("DONE {serial}");
    }
    Highs_destroy(h);
}
fn main() {
    unsafe { solve() }
}
