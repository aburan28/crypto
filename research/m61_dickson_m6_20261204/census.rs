//! Bounded E40 six-column toy census. The 3+3 table is a cubic reference,
//! not a fast extractor. Build: rustc -O -D warnings census.rs -o census
//! Run: census > raw.tsv

use std::cell::Cell;
use std::collections::{BTreeSet, HashMap};
use std::time::Instant;

#[derive(Clone, Copy, Debug, Default)]
struct Ops {
    add: u128,
    mul: u128,
    inv: u128,
    group: u128,
}
impl Ops {
    fn delta(self, old: Self) -> Self {
        Self {
            add: self.add - old.add,
            mul: self.mul - old.mul,
            inv: self.inv - old.inv,
            group: self.group - old.group,
        }
    }
}
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
struct P {
    x: u64,
    y: u64,
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct C {
    a: u64,
    b: u64,
}
struct F {
    p: u64,
    ops: Cell<Ops>,
}
impl F {
    fn new(p: u64) -> Self {
        Self {
            p,
            ops: Cell::new(Ops::default()),
        }
    }
    fn add(&self, a: u64, b: u64) -> u64 {
        let mut o = self.ops.get();
        o.add += 1;
        self.ops.set(o);
        ((a as u128 + b as u128) % self.p as u128) as u64
    }
    fn sub(&self, a: u64, b: u64) -> u64 {
        let mut o = self.ops.get();
        o.add += 1;
        self.ops.set(o);
        if a >= b {
            a - b
        } else {
            self.p - (b - a)
        }
    }
    fn mul(&self, a: u64, b: u64) -> u64 {
        let mut o = self.ops.get();
        o.mul += 1;
        self.ops.set(o);
        ((a as u128 * b as u128) % self.p as u128) as u64
    }
    fn pow(&self, mut a: u64, mut e: u64) -> u64 {
        let mut z = 1;
        while e > 0 {
            if e & 1 == 1 {
                z = self.mul(z, a)
            }
            e >>= 1;
            if e > 0 {
                a = self.mul(a, a)
            }
        }
        z
    }
    fn inv(&self, a: u64) -> u64 {
        assert_ne!(a, 0);
        let mut o = self.ops.get();
        o.inv += 1;
        self.ops.set(o);
        self.pow(a, self.p - 2)
    }
    fn neg(&self, a: u64) -> u64 {
        self.sub(0, a)
    }
    fn rhs(&self, x: u64) -> u64 {
        self.add(self.sub(self.mul(self.mul(x, x), x), self.mul(3, x)), 40)
    }
    fn on(&self, q: P) -> bool {
        q.x < self.p && q.y < self.p && self.mul(q.y, q.y) == self.rhs(q.x)
    }
    fn sqrt(&self, a: u64) -> Option<u64> {
        let y = self.pow(a, (self.p + 1) / 4);
        if self.mul(y, y) == a {
            Some(y)
        } else {
            None
        }
    }
    fn cmul(&self, x: C, y: C) -> C {
        C {
            a: self.sub(self.mul(x.a, y.a), self.mul(x.b, y.b)),
            b: self.add(self.mul(x.a, y.b), self.mul(x.b, y.a)),
        }
    }
    fn cpow(&self, mut x: C, mut e: u64) -> C {
        let mut z = C { a: 1, b: 0 };
        while e > 0 {
            if e & 1 == 1 {
                z = self.cmul(z, x)
            }
            e >>= 1;
            if e > 0 {
                x = self.cmul(x, x)
            }
        }
        z
    }
    fn dickson(&self, mut x: u64, b: u64) -> u64 {
        for _ in 0..b.trailing_zeros() {
            x = self.sub(self.mul(x, x), 2)
        }
        x
    }
    fn point(&self, a: Option<P>, b: Option<P>) -> Option<P> {
        let mut o = self.ops.get();
        o.group += 1;
        self.ops.set(o);
        let (Some(a), Some(b)) = (a, b) else {
            return a.or(b);
        };
        if a.x == b.x && self.add(a.y, b.y) == 0 {
            return None;
        }
        let slope = if a.x == b.x {
            self.mul(
                self.sub(self.mul(3, self.mul(a.x, a.x)), 3),
                self.inv(self.mul(2, a.y)),
            )
        } else {
            self.mul(self.sub(b.y, a.y), self.inv(self.sub(b.x, a.x)))
        };
        let x = self.sub(self.sub(self.mul(slope, slope), a.x), b.x);
        let y = self.sub(self.mul(slope, self.sub(a.x, x)), a.y);
        let q = P { x, y };
        debug_assert!(self.on(q));
        Some(q)
    }
    fn minus(&self, q: Option<P>) -> Option<P> {
        q.map(|v| P {
            x: v.x,
            y: self.neg(v.y),
        })
    }
    fn scalar(&self, q: P, mut k: u64) -> Option<P> {
        let mut z = None;
        let mut t = Some(q);
        while k > 0 {
            if k & 1 == 1 {
                z = self.point(z, t)
            }
            k >>= 1;
            if k > 0 {
                t = self.point(t, t)
            }
        }
        z
    }
}
fn torus_base(f: &F, b: u64) -> Vec<P> {
    let a = 5u64;
    let a2 = f.mul(a, a);
    let den = f.inv(f.add(a2, 1));
    let g = C {
        a: f.mul(f.sub(a2, 1), den),
        b: f.mul(f.mul(2, a), den),
    };
    assert_eq!(f.cpow(g, f.p + 1), C { a: 1, b: 0 });
    assert_eq!(f.cpow(g, (f.p + 1) / 2), C { a: f.p - 1, b: 0 });
    let mut z = f.cpow(g, (f.p + 1) / (4 * b));
    assert_eq!(f.cpow(z, 2 * b), C { a: f.p - 1, b: 0 });
    let step = f.cmul(z, z);
    let mut roots = BTreeSet::new();
    for _ in 0..b {
        let x = f.add(z.a, z.a);
        assert_eq!(f.dickson(x, b), 0);
        assert!(roots.insert(x));
        z = f.cmul(z, step);
    }
    let mut out = Vec::new();
    for x in roots {
        if let Some(y) = f.sqrt(f.rhs(x)) {
            assert_ne!(y, 0);
            let q = P {
                x,
                y: y.min(f.p - y),
            };
            assert!(f.on(q));
            out.push(q);
        }
    }
    out
}
fn signed(f: &F, base: &[P], i: usize, neg: bool) -> P {
    let q = base[i];
    P {
        x: q.x,
        y: if neg { f.neg(q.y) } else { q.y },
    }
}
#[derive(Clone, Copy)]
struct Triple {
    idx: [u8; 3],
    mask: u8,
    sum: Option<P>,
}
fn triples(f: &F, base: &[P]) -> Vec<Triple> {
    let mut out = Vec::new();
    let l = base.len();
    for i in 0..l {
        for j in i + 1..l {
            for k in j + 1..l {
                for mask in 0..8 {
                    let a = signed(f, base, i, mask & 1 != 0);
                    let b = signed(f, base, j, mask & 2 != 0);
                    let c = signed(f, base, k, mask & 4 != 0);
                    let sum = f.point(f.point(Some(a), Some(b)), Some(c));
                    out.push(Triple {
                        idx: [i as u8, j as u8, k as u8],
                        mask,
                        sum,
                    });
                }
            }
        }
    }
    out
}
fn key(a: Triple, b: Triple) -> ([u8; 6], u8) {
    (
        [a.idx[0], a.idx[1], a.idx[2], b.idx[0], b.idx[1], b.idx[2]],
        a.mask | (b.mask << 3),
    )
}
fn witness_string((idx, mask): ([u8; 6], u8)) -> String {
    format!(
        "{},{},{},{},{},{}:{mask}",
        idx[0], idx[1], idx[2], idx[3], idx[4], idx[5]
    )
}
#[derive(Default)]
struct Found {
    count: u64,
    candidates: u64,
    first: Option<([u8; 6], u8)>,
    rows: Vec<([u8; 6], u8)>,
}
fn query(f: &F, triples: &[Triple], index: &HashMap<Option<P>, Vec<usize>>, target: P) -> Found {
    let mut out = Found::default();
    for &a in triples {
        let want = f.point(Some(target), f.minus(a.sum));
        if let Some(indices) = index.get(&want) {
            for &j in indices {
                let b = triples[j];
                out.candidates += 1;
                if a.idx[2] >= b.idx[0] {
                    continue;
                }
                let pair = key(a, b);
                out.count += 1;
                if out.first.is_none_or(|old| pair < old) {
                    out.first = Some(pair)
                }
                out.rows.push(pair);
            }
        }
    }
    out
}
#[derive(Clone, Copy, Debug)]
struct J {
    x: u64,
    y: u64,
    z: u64,
}
impl J {
    fn zero() -> Self {
        Self { x: 0, y: 1, z: 0 }
    }
    fn from(q: P) -> Self {
        Self {
            x: q.x,
            y: q.y,
            z: 1,
        }
    }
    fn double(self, f: &F) -> Self {
        if self.z == 0 || self.y == 0 {
            return Self::zero();
        }
        let xx = f.mul(self.x, self.x);
        let yy = f.mul(self.y, self.y);
        let yyyy = f.mul(yy, yy);
        let zz = f.mul(self.z, self.z);
        let s = f.mul(
            2,
            f.sub(f.sub(f.mul(f.add(self.x, yy), f.add(self.x, yy)), xx), yyyy),
        );
        let m = f.sub(f.mul(3, xx), f.mul(3, f.mul(zz, zz)));
        let x = f.sub(f.mul(m, m), f.mul(2, s));
        let y = f.sub(f.mul(m, f.sub(s, x)), f.mul(8, yyyy));
        let z = f.mul(2, f.mul(self.y, self.z));
        Self { x, y, z }
    }
    fn add(self, q: P, f: &F) -> Self {
        if self.z == 0 {
            return Self::from(q);
        }
        let zz = f.mul(self.z, self.z);
        let u = f.mul(q.x, zz);
        let s = f.mul(q.y, f.mul(self.z, zz));
        if u == self.x {
            if s == self.y {
                return self.double(f);
            }
            return Self::zero();
        }
        let h = f.sub(u, self.x);
        let hh = f.mul(h, h);
        let i = f.mul(4, hh);
        let j = f.mul(h, i);
        let r = f.mul(2, f.sub(s, self.y));
        let v = f.mul(self.x, i);
        let x = f.sub(f.sub(f.mul(r, r), j), f.mul(2, v));
        let y = f.sub(f.mul(r, f.sub(v, x)), f.mul(2, f.mul(self.y, j)));
        let z = f.mul(2, f.mul(self.z, h));
        Self { x, y, z }
    }
    fn affine(self, f: &F) -> Option<P> {
        if self.z == 0 {
            return None;
        }
        let iz = f.inv(self.z);
        let iz2 = f.mul(iz, iz);
        let p = P {
            x: f.mul(self.x, iz2),
            y: f.mul(self.y, f.mul(iz2, iz)),
        };
        assert!(f.on(p));
        Some(p)
    }
}
fn choose6(l: usize, mut act: impl FnMut([u8; 6])) {
    for a in 0..l {
        for b in a + 1..l {
            for c in b + 1..l {
                for d in c + 1..l {
                    for e in d + 1..l {
                        for g in e + 1..l {
                            act([a as u8, b as u8, c as u8, d as u8, e as u8, g as u8]);
                        }
                    }
                }
            }
        }
    }
}
fn direct(f: &F, base: &[P]) -> HashMap<Option<P>, Found> {
    let mut map: HashMap<Option<P>, Found> = HashMap::new();
    choose6(base.len(), |idx| {
        for mask in 0..64u8 {
            let mut sum = J::zero();
            for t in 0..6 {
                sum = sum.add(signed(f, base, idx[t] as usize, mask & (1 << t) != 0), f)
            }
            let entry = map.entry(sum.affine(f)).or_default();
            entry.count += 1;
            let pair = (idx, mask);
            if entry.first.is_none_or(|old| pair < old) {
                entry.first = Some(pair)
            }
        }
    });
    map
}
fn order_scan(f: &F) -> u64 {
    let mut n = 1;
    for x in 0..f.p {
        let rhs = f.rhs(x);
        n += if rhs == 0 {
            1
        } else if f.pow(rhs, (f.p - 1) / 2) == 1 {
            2
        } else {
            0
        };
    }
    n
}
fn rank(rows: &[([u8; 6], u8)], l: usize, q: u64) -> usize {
    let f = F::new(q);
    let mut a = Vec::<Vec<u64>>::new();
    for &(idx, mask) in rows {
        let mut row = vec![0; l];
        for t in 0..6 {
            row[idx[t] as usize] = if mask & (1 << t) != 0 { q - 1 } else { 1 }
        }
        a.push(row);
    }
    let mut r = 0;
    for c in 0..l {
        if let Some(pivot) = (r..a.len()).find(|&j| a[j][c] != 0) {
            a.swap(r, pivot);
            let inv = f.inv(a[r][c]);
            for v in &mut a[r][c..] {
                *v = f.mul(*v, inv)
            }
            for j in 0..a.len() {
                if j == r {
                    continue;
                }
                let v = a[j][c];
                if v != 0 {
                    for t in c..l {
                        a[j][t] = f.sub(a[j][t], f.mul(v, a[r][t]))
                    }
                }
            }
            r += 1;
        }
    }
    r
}
fn solve(equations: &[(([u8; 6], u8), u64)], l: usize, q: u64) -> Option<(Vec<u64>, Ops)> {
    let f = F::new(q);
    let mut a = Vec::<Vec<u64>>::new();
    for &((idx, mask), k) in equations {
        let mut row = vec![0; l + 1];
        for t in 0..6 {
            row[idx[t] as usize] = if mask & (1 << t) != 0 { q - 1 } else { 1 }
        }
        row[l] = k % q;
        a.push(row);
    }
    let mut r = 0;
    for c in 0..l {
        let pivot = (r..a.len()).find(|&j| a[j][c] != 0)?;
        a.swap(r, pivot);
        let inverse = f.inv(a[r][c]);
        for j in c..=l {
            a[r][j] = f.mul(a[r][j], inverse)
        }
        for i in 0..a.len() {
            if i == r {
                continue;
            }
            let factor = a[i][c];
            if factor != 0 {
                for j in c..=l {
                    a[i][j] = f.sub(a[i][j], f.mul(factor, a[r][j]))
                }
            }
        }
        r += 1;
    }
    let answer: Vec<u64> = a[..l].iter().map(|row| row[l]).collect();
    for &((idx, mask), k) in equations {
        let mut lhs = 0;
        for t in 0..6 {
            lhs = if mask & (1 << t) != 0 {
                f.sub(lhs, answer[idx[t] as usize])
            } else {
                f.add(lhs, answer[idx[t] as usize])
            };
        }
        assert_eq!(lhs, k % q);
    }
    Some((answer, f.ops.get()))
}
fn crt_logs(a: &[u64], b: &[u64]) -> Vec<u64> {
    let f = F::new(3541);
    let inverse = f.inv(37);
    a.iter()
        .zip(b)
        .map(|(&x, &y)| {
            let t = f.mul(f.sub(y, x), inverse);
            let d = x + 37 * t;
            assert!(d < 131017);
            d
        })
        .collect()
}
fn poly_mul(f: &F, a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut v = vec![0; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            v[i + j] = f.add(v[i + j], f.mul(x, y));
        }
    }
    v
}
fn section_check(f: &F, base: &[P], target: P, pair: ([u8; 6], u8), b: u64) {
    let (idx, mask) = pair;
    let mut pts = [P { x: 0, y: 0 }; 6];
    let mut affine = None;
    let mut jac = J::zero();
    for t in 0..6 {
        pts[t] = signed(f, base, idx[t] as usize, mask & (1 << t) != 0);
        affine = f.point(affine, Some(pts[t]));
        jac = jac.add(pts[t], f);
    }
    assert_eq!(affine, Some(target));
    assert_eq!(jac.affine(f), Some(target));
    let mut mat = [[0u64; 7]; 7];
    for (row, q) in pts
        .iter()
        .copied()
        .chain([P {
            x: target.x,
            y: f.neg(target.y),
        }])
        .enumerate()
    {
        let x2 = f.mul(q.x, q.x);
        let x3 = f.mul(x2, q.x);
        mat[row] = [x3, x2, q.x, 1, f.mul(q.x, q.y), q.y, f.neg(f.mul(x2, q.y))];
    }
    for c in 0..6 {
        let pivot = (c..7).find(|&j| mat[j][c] != 0).expect("section deficient");
        mat.swap(c, pivot);
        let inv = f.inv(mat[c][c]);
        for j in c..7 {
            mat[c][j] = f.mul(mat[c][j], inv)
        }
        for i in 0..7 {
            if i == c {
                continue;
            }
            let v = mat[i][c];
            if v != 0 {
                for j in c..7 {
                    mat[i][j] = f.sub(mat[i][j], f.mul(v, mat[c][j]))
                }
            }
        }
    }
    assert_eq!(mat[6], [0; 7]);
    let a = [mat[3][6], mat[2][6], mat[1][6], mat[0][6]];
    let u = [mat[5][6], mat[4][6], 1];
    let curve = [40, f.p - 3, 0, 1];
    let uu = poly_mul(f, &u, &u);
    let ff = poly_mul(f, &curve, &uu);
    let aa = poly_mul(f, &a, &a);
    let mut num = [0u64; 8];
    for i in 0..8 {
        num[i] = f.sub(ff[i], if i < aa.len() { aa[i] } else { 0 })
    }
    assert_eq!(num[7], 1);
    let mut q = [0u64; 7];
    q[6] = 1;
    for i in (1..=6).rev() {
        q[i - 1] = f.add(num[i], f.mul(target.x, q[i]))
    }
    assert_eq!(num[0], f.neg(f.mul(target.x, q[0])));
    let mut roots = vec![1u64];
    for pt in pts {
        roots = poly_mul(f, &roots, &[f.neg(pt.x), 1]);
        let denom = f.add(f.add(f.mul(pt.x, pt.x), f.mul(u[1], pt.x)), u[0]);
        assert_ne!(denom, 0);
        let ax = a.iter().rev().fold(0, |z, &v| f.add(f.mul(z, pt.x), v));
        assert_eq!(f.add(ax, f.mul(denom, pt.y)), 0);
    }
    assert_eq!(q.to_vec(), roots);
    let mut dick = vec![0, 1];
    for _ in 0..b.trailing_zeros() {
        dick = poly_mul(f, &dick, &dick);
        dick[0] = f.sub(dick[0], 2);
    }
    for i in (6..dick.len()).rev() {
        let z = dick[i];
        for j in 0..6 {
            dick[i - 6 + j] = f.sub(dick[i - 6 + j], f.mul(z, q[j]));
        }
    }
    assert!(dick[..6].iter().all(|&v| v == 0));
}
fn run(b: u64) {
    let clock = Instant::now();
    let f = F::new(131071);
    let g = P { x: 0, y: 81538 };
    assert!(f.on(g));
    let n = order_scan(&f);
    assert_eq!(n, 131017);
    assert_eq!(f.scalar(g, n), None);
    for divisor in [37, 3541] {
        assert_ne!(f.scalar(g, n / divisor), None)
    }
    let before = f.ops.get();
    let base = torus_base(&f, b);
    let setup = f.ops.get().delta(before);
    let l = base.len();
    assert_eq!(l, if b == 16 { 8 } else { 11 });
    let mut direct_roots = Vec::new();
    for x in 0..f.p {
        if f.dickson(x, b) == 0 {
            direct_roots.push(x)
        }
    }
    assert_eq!(direct_roots.len(), b as usize);
    let independent_rational: Vec<_> = direct_roots
        .iter()
        .copied()
        .filter(|&x| {
            let rhs = f.rhs(x);
            rhs == 0 || f.pow(rhs, (f.p - 1) / 2) == 1
        })
        .collect();
    assert_eq!(
        independent_rational,
        base.iter().map(|q| q.x).collect::<Vec<_>>()
    );
    for q in &base {
        assert!(direct_roots.contains(&q.x))
    }
    let before = f.ops.get();
    let ts = triples(&f, &base);
    let mut index: HashMap<Option<P>, Vec<usize>> = HashMap::new();
    for (i, t) in ts.iter().enumerate() {
        index.entry(t.sum).or_default().push(i)
    }
    let table_ops = f.ops.get().delta(before);
    let before = f.ops.get();
    let reference = direct(&f, &base);
    let direct_ops = f.ops.get().delta(before);
    let expected = (0..6).fold(64u64, |v, i| v * (l - i) as u64) / 720;
    assert_eq!(reference.values().map(|v| v.count).sum::<u64>(), expected);
    let mut rows = Vec::new();
    let mut equations = Vec::new();
    let mut complete = 0;
    let mut hits = 0;
    let mut base_direct = 0;
    let mut candidate_pairs = 0u64;
    let mut search_ops = Ops::default();
    let mut first_check = false;
    let mut first_witness = None;
    for k in 1..=128u64 {
        let target = f.scalar(g, k).expect("target infinity");
        if let Some(column) = base.iter().position(|q| q.x == target.x) {
            base_direct += 1;
            println!(
                "direct_base\tB={b}\tk={k}\tx={}\ty={}\tcolumn={column}",
                target.x, target.y
            );
            continue;
        }
        let before = f.ops.get();
        let found = query(&f, &ts, &index, target);
        let ops = f.ops.get().delta(before);
        search_ops.add += ops.add;
        search_ops.mul += ops.mul;
        search_ops.inv += ops.inv;
        search_ops.group += ops.group;
        let reference_row = reference.get(&Some(target));
        let direct_count = reference_row.map_or(0, |v| v.count);
        assert_eq!(found.count, direct_count, "3+3 versus direct k={k} B={b}");
        assert_eq!(found.first, reference_row.and_then(|v| v.first));
        candidate_pairs += found.candidates;
        complete += 1;
        if found.count > 0 {
            hits += 1;
            rows.extend(found.rows.iter().copied());
            equations.extend(found.rows.iter().copied().map(|row| (row, k)));
            if !first_check {
                let witness = found.first.unwrap();
                section_check(&f, &base, target, witness, b);
                first_witness = Some((target, witness));
                first_check = true
            }
        }
        let first = found.first.map_or("-".to_string(), witness_string);
        println!("row\tB={b}\tk={k}\tx={}\ty={}\tL={l}\tM={}\tcandidates={}\tcount={}\tfirst={}\tmul={}\tinv={}\tgroup={}",
            target.x,target.y,ts.len(),found.candidates,found.count,
            first,ops.mul,ops.inv,ops.group);
        for relation in found.rows {
            println!(
                "relation\tB={b}\tk={k}\twitness={}",
                witness_string(relation)
            );
        }
    }
    // One-field mutation: the original first witness must not verify at x+1.
    if b == 32 {
        assert!(
            first_check,
            "mutation and section control require a witness"
        )
    }
    if let Some((t, (idx, mask))) = first_witness {
        let corrupt = P {
            x: (t.x + 1) % f.p,
            y: t.y,
        };
        let mut s = None;
        for j in 0..6 {
            s = f.point(
                s,
                Some(signed(&f, &base, idx[j] as usize, mask & (1 << j) != 0)),
            )
        }
        assert_eq!(s, Some(t));
        assert_ne!(s, Some(corrupt));
    }
    let rank37 = rank(&rows, l, 37);
    let rank3541 = rank(&rows, l, 3541);
    let mut descent_queries = 0;
    let mut descent_shift = None;
    let mut solve_mul = 0;
    let mut solve_inv = 0;
    let descent_before = f.ops.get();
    if let (Some((a, ops37)), Some((b_logs, ops3541))) =
        (solve(&equations, l, 37), solve(&equations, l, 3541))
    {
        solve_mul = ops37.mul + ops3541.mul;
        solve_inv = ops37.inv + ops3541.inv;
        let logs = crt_logs(&a, &b_logs);
        for (j, &log) in logs.iter().enumerate() {
            assert_eq!(f.scalar(g, log), Some(base[j]));
        }
        let held_out = f.scalar(g, 257).unwrap();
        let mut shifted = Some(held_out);
        for t in 0..128u64 {
            let target = shifted.unwrap();
            if let Some((j, column)) = base.iter().enumerate().find(|(_, q)| q.x == target.x) {
                let sum = if column.y == target.y {
                    logs[j]
                } else {
                    (n - logs[j]) % n
                };
                let recovered = (sum + n - t) % n;
                assert_eq!(f.scalar(g, recovered), Some(held_out));
                assert_eq!(recovered, 257);
                descent_shift = Some(t);
                println!("descent\tB={b}\tt={t}\tx={}\ty={}\tcolumn={j}\twitness=-\trecovered={recovered}",target.x,target.y);
                break;
            }
            descent_queries += 1;
            let found = query(&f, &ts, &index, target);
            assert_eq!(
                found.count,
                reference.get(&Some(target)).map_or(0, |v| v.count)
            );
            if let Some((idx, mask)) = found.first {
                let mut sum = 0;
                for j in 0..6 {
                    let log = logs[idx[j] as usize];
                    sum = if mask & (1 << j) != 0 {
                        (sum + n - log) % n
                    } else {
                        (sum + log) % n
                    };
                }
                let recovered = (sum + n - t) % n;
                assert_eq!(f.scalar(g, recovered), Some(held_out));
                assert_eq!(recovered, 257);
                descent_shift = Some(t);
                println!("descent\tB={b}\tt={t}\tx={}\ty={}\tcolumn=-\twitness={}\trecovered={recovered}",
                    target.x,target.y,witness_string((idx,mask)));
                break;
            }
            shifted = f.point(shifted, Some(g));
        }
    }
    let descent_ops = f.ops.get().delta(descent_before);
    println!("summary\tB={b}\tL={l}\tM={}\ttotal={}\tsupport={}\tqueries={}\tdirect_base={}\thit_queries={}\trows={}\tcandidates={}\trank37={}\trank3541={}\tdescent_queries={}\tdescent_shift={:?}\tsetup_mul={}\ttable_mul={}\tdirect_mul={}\tsearch_mul={}\tsolve_mul={}\tdescent_mul={}\ttable_inv={}\tdirect_inv={}\tsearch_inv={}\tsolve_inv={}\tdescent_inv={}\telapsed_ms={}",
        ts.len(),expected,reference.len(),complete,base_direct,hits,rows.len(),candidate_pairs,
        rank37,rank3541,descent_queries,descent_shift,setup.mul,table_ops.mul,direct_ops.mul,search_ops.mul,
        solve_mul,descent_ops.mul,table_ops.inv,direct_ops.inv,search_ops.inv,
        solve_inv,descent_ops.inv,clock.elapsed().as_millis());
}
fn main() {
    run(16);
    run(32);
}
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn affine_and_jacobian_point_laws_agree() {
        let f = F::new(131071);
        let g = P { x: 0, y: 81538 };
        let mut affine = None;
        let mut jacobian = J::zero();
        for _ in 1..=128 {
            affine = f.point(affine, Some(g));
            jacobian = jacobian.add(g, &f);
            assert_eq!(affine, jacobian.affine(&f));
        }
    }

    #[test]
    fn normalized_dickson_torus_roots() {
        let f = F::new(131071);
        for b in [16, 32] {
            let base = torus_base(&f, b);
            assert_eq!(base.len(), if b == 16 { 8 } else { 11 });
            assert!(base.iter().all(|q| f.dickson(q.x, b) == 0 && f.on(*q)));
        }
    }
}
