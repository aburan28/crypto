//! Conditional cover discovery via the HiGHS C API. Run in the output directory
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

type H = *mut c_void;
#[link(name = "highs")]
extern "C" {
    fn Highs_deleteRowsByMask(h: H, mask: *mut i32) -> i32;
    fn Highs_changeRowBounds(h: H, i: i32, l: f64, u: f64) -> i32;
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

#[derive(Clone)]
struct List {
    row: usize,
    slots: Vec<usize>,
}
struct Cut {
    parts: Vec<List>,
    co: Vec<(usize, u8)>,
    b: u8,
}
struct LP {
    h: H,
    cols: Vec<usize>,
    idx: Vec<i32>,
    rows: Vec<Cut>,
    allow: Vec<bool>,
    hits: Vec<usize>,
}
impl LP {
    unsafe fn init(allow: Vec<bool>, pairs: &[[usize; 2]]) -> Self {
        let h = Highs_create();
        Highs_setBoolOptionValue(h, c"output_flag".as_ptr(), 0);
        Highs_setStringOptionValue(h, c"presolve".as_ptr(), c"off".as_ptr());
        Highs_setIntOptionValue(h, c"threads".as_ptr(), 1);
        let mut hits = vec![0; N];
        for (i, &[a, b]) in pairs.iter().enumerate() {
            assert!(hits[a] == 0 && hits[b] == 0);
            hits[a] = N + i;
            hits[b] = N + i;
        }
        LP {
            h,
            cols: vec![],
            idx: vec![-1; K],
            rows: vec![],
            allow,
            hits,
        }
    }
    unsafe fn extend(&mut self, js: &[usize]) {
        let old = self.cols.len();
        let mut cost = vec![];
        let mut m = vec![];
        for &j in js {
            if self.idx[j] >= 0 || !self.allow[j] {
                continue;
            }
            self.idx[j] = self.cols.len() as i32;
            self.cols.push(j);
            cost.push(if j < N { 1. } else { 0. });
            m.push(vec![]);
        }
        if m.is_empty() {
            return;
        }
        for (i, r) in self.rows.iter().enumerate() {
            for &(j, v) in &r.co {
                let k = self.idx[j];
                if k >= old as i32 {
                    m[k as usize - old].push((i as i32, v as f64));
                }
            }
        }
        let mut ptr = vec![];
        let mut ind = vec![];
        let mut val = vec![];
        for c in m {
            ptr.push(val.len() as i32);
            for (i, v) in c {
                ind.push(i);
                val.push(v);
            }
        }
        assert_eq!(
            Highs_addCols(
                self.h,
                cost.len() as i32,
                cost.as_ptr(),
                vec![0.; cost.len()].as_ptr(),
                vec![1e30; cost.len()].as_ptr(),
                val.len() as i32,
                ptr.as_ptr(),
                ind.as_ptr(),
                val.as_ptr()
            ),
            0
        );
    }
    unsafe fn add(&mut self, cs: Vec<Cut>, eq: bool) {
        if cs.is_empty() {
            return;
        }
        let mut ptr = vec![];
        let mut ind = vec![];
        let mut val = vec![];
        let mut l = vec![];
        let mut u = vec![];
        for r in &cs {
            ptr.push(val.len() as i32);
            l.push(r.b as f64);
            u.push(if eq { r.b as f64 } else { 1e30 });
            for &(j, v) in &r.co {
                let k = self.idx[j];
                if k >= 0 {
                    ind.push(k);
                    val.push(v as f64);
                }
            }
        }
        assert_eq!(
            Highs_addRows(
                self.h,
                cs.len() as i32,
                l.as_ptr(),
                u.as_ptr(),
                val.len() as i32,
                ptr.as_ptr(),
                ind.as_ptr(),
                val.as_ptr()
            ),
            0
        );
        self.rows.extend(cs);
    }
    fn cuts(&self, parts: Vec<Vec<List>>) -> Vec<Cut> {
        let mut seen = vec![0u8; K];
        let mut stamp = vec![0; K];
        let mut tok = 0;
        parts
            .into_iter()
            .map(|p| {
                let mut js = vec![];
                for r in &p {
                    tok += 1;
                    for &j in &r.slots {
                        for k in [j, self.hits[j]] {
                            if k == 0 || stamp[k] == tok {
                                continue;
                            }
                            stamp[k] = tok;
                            if seen[k] == 0 {
                                js.push(k);
                            }
                            seen[k] += 1;
                        }
                    }
                }
                let co = js
                    .into_iter()
                    .map(|j| {
                        let t = seen[j];
                        seen[j] = 0;
                        (j, (t + 1) / 2)
                    })
                    .collect();
                Cut {
                    b: (p.len() as u8 + 1) / 2,
                    parts: p,
                    co,
                }
            })
            .collect()
    }
    unsafe fn trim(&mut self, y: &[f64], keep: usize) {
        let n = self.rows.len();
        if n < 2450 {
            return;
        }
        let mut m = (0..n)
            .map(|i| (i >= keep && i + 250 < n && y[i].abs() < 1e-9) as i32)
            .collect::<Vec<_>>();
        let mut i = 0;
        self.rows.retain(|_| {
            i += 1;
            m[i - 1] == 0
        });
        assert_eq!(Highs_deleteRowsByMask(self.h, m.as_mut_ptr()), 0);
    }
    unsafe fn solve(&mut self) -> (Vec<f64>, Vec<f64>, f64, Vec<usize>) {
        assert_eq!(Highs_run(self.h), 0);
        assert_eq!(Highs_getModelStatus(self.h), 7);
        let mut x = vec![0.; K];
        let mut y = vec![0.; self.rows.len()];
        let mut val = vec![0.; self.cols.len()];
        assert_eq!(
            Highs_getSolution(
                self.h,
                val.as_mut_ptr(),
                std::ptr::null_mut(),
                std::ptr::null_mut(),
                y.as_mut_ptr()
            ),
            0
        );
        for (&j, &v) in self.cols.iter().zip(&val) {
            x[j] = v;
        }
        let mut charge = vec![0.; K];
        for (r, &w) in self.rows.iter().zip(&y) {
            if w.abs() < 1e-9 {
                continue;
            }
            for &(j, v) in &r.co {
                charge[j] += w * v as f64;
            }
        }
        let mut missing = (START..N)
            .filter(|&j| self.allow[j] && self.idx[j] < 0 && charge[j] > 1.0000001)
            .collect::<Vec<_>>();
        if missing.len() > 190 {
            missing.sort_by_key(|&j| std::cmp::Reverse((charge[j] * 1e8) as i64));
            missing.truncate(190);
        }
        (x, y, Highs_getObjectiveValue(self.h), missing)
    }
}
unsafe fn solve() {
    let cs = cases();
    let pairs = &cs[276];
    let rows = std::fs::read_to_string("projection.tsv")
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
    if mode % 2 == 1 {
        for &i in &groups[0] {
            for &[x, z] in &cs[i] {
                set.remove(&x);
                set.remove(&z);
            }
        }
    }
    let mut live = std::collections::BTreeSet::new();
    for j in std::fs::read_to_string("active-mixed")
        .unwrap()
        .split_whitespace()
    {
        live.insert(j.parse::<usize>().unwrap());
    }

    let now = std::time::Instant::now();
    let valid = |j: usize| {
        mode != 2
            || pairs[j]
                .iter()
                .all(|k| !set.contains(k) || live.contains(k))
    };
    let allow = (0..K)
        .map(|j| j >= N || mode != 2 || !set.contains(&j) || live.contains(&j))
        .collect::<Vec<_>>();
    let mut lp = LP::init(allow, pairs);
    let mut count = vec![0; N];
    for row in &cs {
        for &[j, k] in row {
            if j == k {
                count[j] += 1;
            }
        }
    }
    let mut start = (START..N).filter(|&j| count[j] >= 82).collect::<Vec<_>>();
    for (_, r) in &rows {
        if !r.iter().any(|&j| lp.allow[j] && count[j] >= 82) {
            start.push(
                *r.iter()
                    .filter(|&&j| lp.allow[j])
                    .max_by_key(|&&j| count[j])
                    .unwrap(),
            );
        }
    }
    start.extend(N..K);
    start.extend(&live);
    lp.extend(&start);
    lp.add(
        vec![Cut {
            parts: vec![],
            b: 1,
            co: (N..K).map(|j| (j, 1)).collect(),
        }],
        true,
    );
    let mut co = set.iter().map(|&j| (j, 1)).collect::<Vec<_>>();
    for (j, &[a, b]) in pairs.iter().enumerate() {
        let t = set.contains(&a) as u8 + set.contains(&b) as u8;
        if t > 0 {
            co.push((N + j, t));
        }
    }
    lp.add(
        vec![Cut {
            parts: vec![],
            b: if mode == 2 { 4 } else { 5 },
            co,
        }],
        mode == 2,
    );
    let threshold = std::env::args().nth(4).unwrap().parse::<u8>().unwrap();
    let repair = threshold == 0;
    let budget = if repair { 31 } else { 26 };
    let target = budget as f64 + 0.00005;
    if !repair {
        let marked = |j: usize| g[j] != 0;
        let mut co = (START..N)
            .filter(|&j| marked(j))
            .map(|j| (j, 1))
            .collect::<Vec<_>>();
        for (j, &[a, b]) in pairs.iter().enumerate() {
            let t = marked(a) as u8 + marked(b) as u8;
            if t > 0 {
                co.push((N + j, t));
            }
        }
        if threshold < 16 {
            lp.add(
                vec![Cut {
                    parts: vec![],
                    b: threshold,
                    co,
                }],
                false,
            );
        } else {
            // Limit the complementary count. A priced slack column keeps restricted
            // models feasible. No slack variable appears in the integer replay.
            lp.add(
                vec![Cut {
                    parts: vec![],
                    b: 28 - threshold,
                    co,
                }],
                false,
            );
            Highs_changeRowBounds(lp.h, 2, -1e30, (28 - threshold) as f64);
            assert_eq!(
                Highs_addCols(lp.h, 1, &1., &0., &1e30, 1, &0, &2, &(-1.)),
                0
            );
            lp.cols.push(0);
        }
    }
    let rs = lp.cuts(
        rows.into_iter()
            .map(|(row, slots)| vec![List { row, slots }])
            .collect(),
    );
    lp.add(rs, false);

    let id = std::env::args().nth(2).unwrap().parse::<usize>().unwrap();
    let stride = std::env::args().nth(3).unwrap().parse::<usize>().unwrap();
    let mut open = (id..176)
        .step_by(stride)
        .filter(|&q| valid(q))
        .collect::<std::collections::BTreeSet<_>>();
    let mut todo = vec![];
    let mut common = Vec::<usize>::new();
    if repair {
        common = std::fs::read_to_string("retained")
            .unwrap()
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        lp.extend(&common);
        let mut groups = std::collections::BTreeMap::new();
        for &q in &open {
            let fixed = common
                .iter()
                .copied()
                .filter(|j| !pairs[q].contains(j))
                .map(|j| j as i32)
                .collect::<Vec<_>>();
            groups.entry(fixed).or_insert(vec![]).push(q);
        }
        for (p, b) in groups {
            todo.push((b, p));
        }
    } else {
        todo.push((open.iter().copied().collect::<Vec<_>>(), Vec::<i32>::new()));
    }
    let mut serial = 0;
    let mut previous = Vec::<i32>::new();
    let mut epoch = 0;
    while let Some((mut batch, path)) = todo.pop() {
        batch.retain(|j| open.contains(j));
        if batch.is_empty() {
            continue;
        }
        let q = batch[0];
        for j in 0..176 {
            Highs_changeColBounds(
                lp.h,
                lp.idx[N + j],
                0.,
                if batch.contains(&j) { 1. } else { 0. },
            );
        }
        for &v in &previous {
            Highs_changeColBounds(lp.h, lp.idx[v.unsigned_abs() as usize], 0., 1e30);
        }
        for &v in &path {
            let p = if v > 0 { 1. } else { 0. };
            Highs_changeColBounds(lp.h, lp.idx[v.unsigned_abs() as usize], p, p);
        }
        previous = path.clone();
        println!("PENDING {} batch {batch:?} path {path:?}", open.len());
        for step in 0..=90 {
            let (x, y, obj, missing) = lp.solve();
            epoch += 1;
            println!(
                "step={step} obj={obj:.7} r={} c={} add={} ms={}",
                lp.rows.len(),
                lp.cols.len(),
                missing.len(),
                now.elapsed().as_millis()
            );
            if obj > target && missing.is_empty() {
                let coeff = (y[1] * 1e7).round() as i64;
                assert!(mode == 2 || coeff >= 0);
                let mut charge = vec![0i64; K];
                let mut value = 0;
                let mut cert = format!("{mode} {coeff}");
                if !repair {
                    let gamma = (y[2] * if threshold < 16 { 1e7 } else { -1e7 }).round() as i64;
                    assert!(gamma >= 0);
                    cert += &format!(" {threshold} {gamma}");
                }
                for &v in &path {
                    cert += &format!(" {v}");
                }
                cert.push('\n');
                for (t, (r, &w)) in lp.rows.iter().zip(&y).enumerate().skip(1) {
                    let w = (w * 1e7).round() as i64;
                    if w == 0 || t >= if repair { 2 } else { 3 } && w < 0 {
                        continue;
                    }
                    value += w * r.b as i64;
                    for &(j, u) in &r.co {
                        charge[j] += w * u as i64;
                    }
                    if t == 1 || !repair && t == 2 {
                        continue;
                    }
                    cert += &format!("{w}");
                    for p in &r.parts {
                        let mut bits = vec![];
                        for &[a, b] in &cs[p.row] {
                            if a != b {
                                bits.push(u32::from(p.slots.binary_search(&a).is_err()));
                            }
                        }
                        let code = bits
                            .chunks(4)
                            .map(|z| {
                                std::char::from_digit(z.iter().rev().fold(0, |v, b| v * 2 + b), 16)
                                    .unwrap()
                            })
                            .collect::<String>();
                        cert += &format!(" {}:{code}", p.row + 1);
                    }
                    cert.push('\n');
                }
                let mut rem = budget;
                for &v in &path {
                    if v > 0 {
                        rem -= 1;
                        value -= charge[v as usize];
                    }
                }
                let cap = (START..N)
                    .filter(|&j| {
                        lp.allow[j] && !path.iter().any(|v| v.unsigned_abs() as usize == j)
                    })
                    .map(|j| charge[j])
                    .max()
                    .unwrap();
                let solved = open
                    .iter()
                    .copied()
                    .filter(|&j| value - charge[N + j] > cap * rem)
                    .collect::<Vec<_>>();
                assert!(batch.iter().all(|j| solved.contains(j)));
                for &j in &solved {
                    if path.is_empty()
                        || repair
                            && common
                                .iter()
                                .filter(|k| !pairs[j].contains(k))
                                .map(|j| *j as i32)
                                .eq(path.iter().copied())
                    {
                        open.remove(&j);
                    }
                }
                println!("PROOF {serial} {cap} solved {solved:?}");
                std::fs::write(format!("part/{threshold}-{mode}-{id:03}-{serial:04}"), cert)
                    .unwrap();
                serial += 1;
                break;
            }
            let split = if repair {
                (step >= 2 && obj < 30.85 && epoch >= 10)
                    || (step >= 7 && epoch >= 14 && obj < target)
            } else {
                (step >= 4 && obj < 25.85 && epoch >= 12)
                    || (step >= 10 && epoch >= 16 && obj < target)
            };
            if batch.len() > 1 && split {
                let mut left = vec![];
                let mut right = vec![];
                for (p, &j) in batch.iter().enumerate() {
                    if p % 2 == 0 {
                        left.push(j);
                    } else {
                        right.push(j);
                    }
                }
                todo.push((right, path.clone()));
                todo.push((left, path.clone()));
                break;
            }
            if !repair
                && batch.len() == 1
                && obj < target
                && ((step >= 8 && obj < 25.94 && epoch >= 19) || step >= 18)
            {
                assert!(path.len() < 12, "unresolved forced pair {q}");
                let v = (START..N)
                    .filter(|j| {
                        !pairs[q].contains(j)
                            && (mode != 2 || !set.contains(j))
                            && !path.iter().any(|v| v.unsigned_abs() as usize == *j)
                            && x[*j] > 1e-5
                            && x[*j] < 0.99999
                    })
                    .min_by_key(|&j| ((x[j] - 0.5).abs() * 1e6) as i64)
                    .unwrap();
                let mut left = path.clone();
                left.push(-(v as i32));
                let mut right = path.clone();
                right.push(v as i32);
                todo.push((batch.clone(), left));
                todo.push((batch.clone(), right));
                break;
            }
            assert!(step < 90);
            lp.trim(&y, if repair { 2 } else { 3 });
            lp.extend(&missing);
            if obj > target {
                continue;
            }
            let mut add = vec![];
            let mut tight = vec![];
            let mut pay = x.clone();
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
                if epoch >= 4 && cost < 1.16 {
                    tight.push((i, r.clone(), cost));
                }
                if cost < 0.999999 {
                    add.push(((cost * 1e9) as i64, (i, r)));
                }
            }
            add.sort_unstable();
            let mut add = add
                .into_iter()
                .take(200)
                .map(|x| {
                    vec![List {
                        row: x.1 .0,
                        slots: x.1 .1,
                    }]
                })
                .collect::<Vec<_>>();

            if epoch >= 4 {
                let n = tight.len();
                let mut shared = vec![0.; n * n];
                let mut rev = vec![vec![]; K];
                let mut live = vec![];
                for (i, (_, r, _)) in tight.iter().enumerate() {
                    let mut t = r
                        .iter()
                        .copied()
                        .filter(|&j| x[j] > 1e-8)
                        .collect::<Vec<_>>();
                    for (k, &[a, b]) in pairs.iter().enumerate() {
                        if x[N + k] > 1e-8
                            && (r.binary_search(&a).is_ok() || r.binary_search(&b).is_ok())
                        {
                            t.push(N + k);
                        }
                    }
                    for &j in &t {
                        for &k in &rev[j] {
                            shared[i * n + k] += x[j];
                        }
                        rev[j].push(i);
                    }
                    live.push(t);
                }
                let mut cuts = vec![];
                let mut touched = vec![false; K];
                for i in 0..n {
                    let di = tight[i].2 - 1.;
                    for j in 0..i {
                        let a = shared[i * n + j];
                        let dj = tight[j].2 - 1.;
                        if a <= di + 0.000002 || a <= dj + 0.000002 {
                            continue;
                        }
                        let mut inter = vec![];
                        for &p in &live[i] {
                            if live[j].binary_search(&p).is_ok() {
                                touched[p] = true;
                                inter.push(p);
                            }
                        }
                        for k in 0..j {
                            let dk = tight[k].2 - 1.;
                            let b = shared[i * n + k];
                            let c = shared[j * n + k];
                            let v = a + b + c - di - dj - dk;
                            if v <= 1.000005 || b <= dk || c <= dk {
                                continue;
                            }
                            let excess = v - 2.
                                * live[k]
                                    .iter()
                                    .filter(|&&p| touched[p])
                                    .map(|&p| x[p])
                                    .sum::<f64>();
                            if excess > 1.000005 {
                                cuts.push(((excess * 1e7) as i64, [i, j, k]));
                            }
                        }
                        for p in inter {
                            touched[p] = false;
                        }
                    }
                }
                cuts.sort_unstable();
                cuts.reverse();
                println!("n={n} cuts={} top {:?}", cuts.len(), cuts.first());
                let mut times = vec![0; n];
                let mut cnt = 0;
                for (_, ids) in cuts {
                    if ids.iter().any(|&p| times[p] >= 4) {
                        continue;
                    }
                    if cnt >= 150 {
                        break;
                    }
                    cnt += 1;
                    add.push(
                        ids.iter()
                            .map(|&p| {
                                times[p] += 1;
                                List {
                                    row: tight[p].0,
                                    slots: tight[p].1.clone(),
                                }
                            })
                            .collect(),
                    );
                }
            }
            let cuts = lp.cuts(add);
            lp.add(cuts, false);
        }
    }
    println!("DONE {serial} ms={}", now.elapsed().as_millis());
    Highs_destroy(lp.h);
}
fn main() {
    unsafe { solve() }
}
