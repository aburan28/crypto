//! Discovery on the plane quartic of halves. Only lift() is needed for replay.
use super::*;
use crate::{intrinsic::product, nullspace};
type Poly = Vec<u64>;
type K = [i32; 8];
fn mask(k: &K) -> u64 {
    k.iter().rev().fold(0, |v, x| 2 * v + (x & 1) as u64)
}
fn reps(k: &mut K, i: usize, left: i32, sum: i32, out: &mut std::collections::BTreeMap<u64, K>) {
    if i == 8 {
        if sum * sum == left {
            out.entry(mask(k)).or_insert(*k);
        }
        return;
    }
    let bound = left.isqrt();
    for v in -bound..=bound {
        if i == 0 || (k[0] - v) % 3 == 0 {
            k[i] = v;
            reps(k, i + 1, left - v * v, sum + v, out);
        }
    }
}
pub(super) fn inherited(g: &Geometry, k: &K, s: u64) -> Pt {
    let f = g.short.f;
    let curve = g.short.fibre(s);
    let r = k[0].rem_euclid(3);
    let trace = curve.add(value(f, &g.line, s), value(f, &g.other, s));
    let mut q = curve.mul(r as i64, trace);
    for (i, &c) in k.iter().enumerate() {
        let coeff = c - r * (if i == 0 { -2 } else { 1 });
        assert_eq!(coeff % 3, 0);
        q = curve.add(q, curve.mul((coeff / 3) as i64, value(f, &g.roots[i], s)));
    }
    q
}

fn powers(f: Fp, t: u64, n: usize) -> Poly {
    (0..=n).map(|i| f.pow(t, i as u64)).collect()
}
fn trace(g: &Geometry, k: &K) -> [Poly; 2] {
    let f = g.short.f;
    let mut samples = vec![];
    for s in 0..f.p {
        let a = eval(f, &g.alpha, s);
        if a == 0 || g.short.fibre(s).is_singular() {
            continue;
        }
        let t = f.mul(f.neg(eval(f, &g.beta, s)), f.inv(a));
        let q = inherited(g, k, s);
        if q.inf || samples.iter().any(|&(u, _, _)| t == u) {
            continue;
        }
        samples.push((
            t,
            f.mul(q.x, f.inv(f.pow(a, 2))),
            f.mul(q.y, f.inv(f.pow(a, 3))),
        ));
        if samples.len() == 18 {
            break;
        }
    }
    let x = interpolate(
        f,
        &samples[..3]
            .iter()
            .map(|&(t, x, _)| (t, x))
            .collect::<Vec<_>>(),
    );
    let y = interpolate(
        f,
        &samples[..4]
            .iter()
            .map(|&(t, _, y)| (t, y))
            .collect::<Vec<_>>(),
    );
    for (t, u, v) in samples {
        assert_eq!((eval(f, &x, t), eval(f, &y, t)), (u, v));
    }
    [x, y]
}

struct Form {
    k: K,
    x: Poly,
    y: Poly,
    q: [Poly; 5],
}
fn combine(f: Fp, terms: &[(i64, Poly)]) -> Poly {
    let mut result = vec![0; terms.iter().map(|(_, p)| p.len()).max().unwrap()];
    for (scale, v) in terms {
        for (a, &b) in result.iter_mut().zip(v) {
            *a = f.add(*a, f.mul(scale.rem_euclid(f.p as i64) as u64, b));
        }
    }
    result
}
fn exact(f: Fp, mut a: Poly, b: &[u64]) -> Option<Poly> {
    let n = b.iter().rposition(|&v| v != 0)?;
    let mut q = vec![0; a.len().saturating_sub(n).max(1)];
    let inv = f.inv(b[n]);
    for i in (n..a.len()).rev() {
        let c = f.mul(a[i], inv);
        q[i - n] = c;
        for j in 0..=n {
            a[i - n + j] = f.sub(a[i - n + j], f.mul(c, b[j]));
        }
    }
    a.iter().all(|&v| v == 0).then_some(q)
}
fn square(f: Fp, a: &[u64]) -> Option<Poly> {
    let i = a.iter().position(|&v| v != 0)?;
    if i % 2 != 0 {
        return None;
    }
    let mut q = vec![0; a.len().div_ceil(2)];
    let j = i / 2;
    q[j] = f.sqrt(a[i])?;
    let inv = f.inv(f.mul(2, q[j]));
    for n in j + 1..q.len() {
        let known = (j + 1..n).fold(0, |v, r| f.add(v, f.mul(q[r], q[n + j - r])));
        q[n] = f.mul(f.sub(a[n + j], known), inv);
    }
    (product(f, &q, &q) == a).then_some(q)
}
impl Form {
    fn new(m: &Model, g: &Geometry, k: K) -> Self {
        let f = g.short.f;
        let [x, y] = trace(g, &k);
        let q = [
            combine(f, &[(-3, product(f, &x, &x)), (-4, m.a.clone())]),
            combine(f, &[(-8, y.clone())]),
            combine(f, &[(-6, x.clone())]),
            vec![0],
            vec![1],
        ];
        Self { k, x, y, q }
    }
    fn at(&self, f: Fp, t: u64) -> [u64; 5] {
        self.q.each_ref().map(|v| eval(f, v, t))
    }
    fn roots(&self, f: Fp, t: u64) -> Vec<(u64, u64)> {
        let q = self.at(f, t);
        let mut out = (0..f.p)
            .filter(|&u| eval(f, &q, u) == 0)
            .map(|u| (u, 1))
            .collect::<Vec<_>>();
        if q[4] == 0 {
            out.push((1, 0));
        }
        out
    }
}
pub(super) fn run(m: &Model, g: &Geometry, i: usize) {
    let f = g.short.f;
    let branch = m.cover.branch.map(Option::unwrap);
    let allowed = parity::measure(g);
    let mut classes = std::collections::BTreeMap::new();
    reps(&mut [0; 8], 0, 18, 0, &mut classes);
    assert_eq!(classes.len(), 120);
    for (&v, &k) in &classes {
        if !allowed.contains(&v) {
            continue;
        }
        let form = Form::new(m, g, k);
        let pairs = branch.map(|t| form.roots(f, t));
        println!("case={i} mask={v} k={k:?} branches={branch:?} pairs={pairs:?}");
        let hit = match i {
            2 => form.conics(m, branch, &pairs),
            7 => form.contact(m, branch, &pairs),
            _ => panic!("use hunt for fixtures 2 and 7"),
        };
        if hit {
            return;
        }
    }
    panic!("discovery transcript did not reproduce")
}
impl Form {
    // For a linear denominator the two branch values leave a free multiple of D.
    fn conics(&self, m: &Model, [l, r]: [u64; 2], pairs: &[Vec<(u64, u64)>; 2]) -> bool {
        let f = m.fixture.curve.f;
        let mut checks = vec![];
        for t in 0..48 {
            let d = eval(f, &m.d, t);
            let co = self.at(f, t);
            let signs = (0..f.p)
                .map(|u| f.legendre(f.mul(d, eval(f, &co, u))) >= 0)
                .collect::<Vec<_>>();
            checks.push((t, d, signs));
        }
        for &(u, _) in &pairs[0] {
            for &(v, _) in &pairs[1] {
                for j in 0..=f.p {
                    let b = if j == f.p { [1, 0] } else { [j, 1] };
                    let (x, y) = (eval(f, &b, l), eval(f, &b, r));
                    if x == 0 || y == 0 {
                        continue;
                    }
                    let a = interpolate(f, &[(l, f.mul(x, u)), (r, f.mul(y, v))]);
                    let tests = checks
                        .iter()
                        .filter_map(|(t, d, signs)| {
                            let den = eval(f, &b, *t);
                            if den == 0 {
                                return None;
                            }
                            let inv = f.inv(den);
                            Some((f.mul(inv, eval(f, &a, *t)), f.mul(inv, *d), signs))
                        })
                        .collect::<Vec<_>>();
                    for k in 0..f.p {
                        if tests
                            .iter()
                            .all(|(c, e, signs)| signs[((c + e * k) % f.p) as usize])
                        {
                            let aa = combine(f, &[(1, a.clone()), (k as i64, m.d.to_vec())]);
                            if self.test(m, &aa, &b).is_some() {
                                return true;
                            }
                        }
                    }
                }
            }
        }
        false
    }
    fn test(&self, m: &Model, a: &[u64], b: &[u64]) -> Option<Poly> {
        let f = m.fixture.curve.f;
        let mut h = self.q[4].clone();
        let mut power = vec![1];
        for v in self.q[..4].iter().rev() {
            power = product(f, &power, b);
            h = combine(f, &[(1, product(f, &h, a)), (1, product(f, &power, v))]);
        }
        let w = square(f, &exact(f, h, &m.d)?)?;
        if gcd_degree(f, a.to_vec(), b.to_vec()) != 0 {
            return None;
        }
        println!("HIT k={:?} a={a:?} b={b:?} w={w:?}", self.k);
        Some(w)
    }

    fn contact(&self, m: &Model, branch: [u64; 2], pairs: &[Vec<(u64, u64)>; 2]) -> bool {
        let f = m.fixture.curve.f;
        let mut points = vec![];
        let mut tangents = std::collections::BTreeMap::new();
        let mut split = vec![];
        for t in 0..f.p {
            let co = self.at(f, t);
            for u in 0..f.p {
                let u2 = (u * u) % f.p;
                if !(co[0] + u * co[1] + u2 * co[2] + u2 * u2).is_multiple_of(f.p) {
                    continue;
                }
                let du = f.add(
                    co[1],
                    f.add(f.mul(2, f.mul(co[2], u)), f.mul(4, f.mul(u, u2))),
                );
                if du == 0 {
                    continue;
                }
                let dt = self.q.each_ref().map(|v| {
                    eval(
                        f,
                        &v.iter()
                            .enumerate()
                            .skip(1)
                            .map(|(i, &v)| f.mul(i as u64, v))
                            .collect::<Poly>(),
                        t,
                    )
                });
                let slope = f.mul(f.neg(eval(f, &dt, u)), f.inv(du));
                let line = [f.sub(f.mul(slope, t), u), f.neg(slope), 1];
                let pt = (t, u, slope);
                if let Some(old) = tangents.insert(line, pt) {
                    split.push((line, [old, pt]));
                }
                points.push(pt);
            }
        }
        println!("split bitangents {}", split.len());
        let dot =
            |a: &[u64], b: &[u64]| a.iter().zip(b).fold(0, |v, (&x, &y)| f.add(v, f.mul(x, y)));
        let conic = |(t, u, _): Point| vec![1, t, u, f.mul(t, t), f.mul(t, u), f.mul(u, u)];
        let deriv = |(t, u, h): Point| {
            vec![
                0,
                1,
                h,
                f.mul(2, t),
                f.add(u, f.mul(t, h)),
                f.mul(2, f.mul(u, h)),
            ]
        };
        // Use all quartic monomials except u^4, which F eliminates.
        let mono = |(t, u, _): Point| -> Poly {
            (0..=3)
                .flat_map(|j| (0..=4 - j).map(move |i| f.mul(f.pow(t, i), f.pow(u, j))))
                .collect()
        };
        let samples = points
            .iter()
            .take(50)
            .map(|&p| (p, mono(p), conic(p)))
            .collect::<Vec<_>>();
        for &(l, _) in &pairs[0] {
            for &(r, _) in &pairs[1] {
                let bp = [(branch[0], l, 0), (branch[1], r, 0)];
                let mut tries = 0;
                for &p in &points {
                    if branch.contains(&p.0) {
                        continue;
                    }
                    let basis =
                        nullspace(&f, &[conic(bp[0]), conic(bp[1]), conic(p), deriv(p)], 6).0;
                    if basis.len() != 2 {
                        continue;
                    }
                    let mut matches = HashMap::new();
                    for &q in &points {
                        if branch.contains(&q.0) || q.0 <= p.0 {
                            continue;
                        }
                        let ev = conic(q);
                        let (a, b) = (dot(&ev, &basis[0]), dot(&ev, &basis[1]));
                        if b == 0 {
                            continue;
                        }
                        let dv = deriv(q);
                        if f.mul(a, dot(&dv, &basis[1])) != f.mul(b, dot(&dv, &basis[0])) {
                            continue;
                        }
                        let k = f.mul(f.neg(a), f.inv(b));
                        let Some(s) = matches.insert(k, q) else {
                            continue;
                        };
                        let c = combine(f, &[(1, basis[0].clone()), (k as i64, basis[1].clone())]);
                        tries += 1;
                        println!("contact {l} {r} {p:?} {s:?} {q:?} c={c:?}");
                        for i in 0..split.len() {
                            for j in 0..i {
                                for h in 0..j {
                                    let mut rows =
                                        vec![mono(bp[0]), mono(bp[1]), mono(p), mono(s), mono(q)];
                                    for z in [i, j, h] {
                                        rows.extend(split[z].1.map(mono));
                                    }
                                    let space = nullspace(&f, &rows, 14).0;
                                    if space.len() != 3 {
                                        continue;
                                    }
                                    let mut data = vec![];
                                    for &((t, u, _), ref ev, ref cv) in &samples {
                                        let factor =
                                            [i, j, h].iter().fold(dot(&c, cv), |v, &idx| {
                                                f.mul(v, dot(&split[idx].0, cv))
                                            });
                                        let a =
                                            space.iter().map(|v| dot(v, ev)).collect::<Vec<_>>();
                                        let mut row = vec![];
                                        for ii in 0..3 {
                                            for jj in 0..=ii {
                                                row.push(f.mul(
                                                    if ii == jj { 1 } else { 2 },
                                                    f.mul(a[ii], a[jj]),
                                                ));
                                            }
                                        }
                                        row.extend(
                                            powers(f, t, 3)
                                                .iter()
                                                .map(|&w| f.neg(f.mul(w, factor))),
                                        );
                                        row.extend(
                                            powers(f, t, 2)
                                                .iter()
                                                .map(|&w| f.mul(f.mul(w, factor), u)),
                                        );
                                        data.push(row);
                                    }
                                    for &(t, u, _) in &bp {
                                        let mut row = vec![0; 6];
                                        row.extend(powers(f, t, 3));
                                        row.extend(
                                            powers(f, t, 2).iter().map(|&w| f.neg(f.mul(w, u))),
                                        );
                                        data.push(row);
                                    }
                                    // J^2 = (a-u b) C L_i L_j L_h on the quartic.
                                    // Linearize products of the three coefficients of J,
                                    // then require their symmetric matrix to have rank one.
                                    let ker = nullspace(&f, &data, 13).0;
                                    let conditions = nullspace(
                                        &f,
                                        &ker.iter()
                                            .map(|row| row[..6].to_vec())
                                            .collect::<Vec<_>>(),
                                        6,
                                    )
                                    .0;
                                    if conditions.is_empty() {
                                        continue;
                                    }
                                    for x in 0..f.p {
                                        let mut roots = None;
                                        for cond in &conditions {
                                            let eq = [
                                                cond[5],
                                                f.add(cond[3], f.mul(x, cond[4])),
                                                eval(f, &cond[..3], x),
                                            ];
                                            if eq != [0; 3] {
                                                roots = Some(quadratic_roots(f, eq));
                                                break;
                                            }
                                        }
                                        for Direction(y, z) in roots.unwrap_or_default() {
                                            if z == 0 {
                                                continue;
                                            }
                                            let mon =
                                                [1, x, f.mul(x, x), y, f.mul(x, y), f.mul(y, y)];
                                            if conditions.iter().any(|v| dot(v, &mon) != 0) {
                                                continue;
                                            }
                                            let reduced = data
                                                .iter()
                                                .map(|row| {
                                                    let mut v = row[6..].to_vec();
                                                    v.push(dot(&mon, row));
                                                    v
                                                })
                                                .collect::<Vec<_>>();
                                            let sol = nullspace(&f, &reduced, 8).0;
                                            if sol.len() == 1
                                                && sol[0][7] != 0
                                                && self
                                                    .test(m, &sol[0][..4], &sol[0][4..7])
                                                    .is_some()
                                            {
                                                return true;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                        if tries >= 2 {
                            break;
                        }
                    }
                    if tries >= 2 {
                        break;
                    }
                }
            }
        }
        false
    }
}
type Point = (u64, u64, u64);

pub(super) fn lift(m: &Model, g: &Geometry, i: usize) -> Triple {
    let f = g.short.f;
    let (k, a, b, h) = if i == 2 {
        (
            [-1, 2, -1, -1, -1, -1, 2, 2],
            vec![617, 689, 1272],
            vec![455, 1],
            6,
        )
    } else {
        (
            [-2, 1, 1, 1, 1, 1, -2, -2],
            vec![850, 4077, 1126, 1698],
            vec![1004, 903, 1338],
            8,
        )
    };
    let form = Form::new(m, g, k);
    let w = form.test(m, &a, &b).unwrap();
    let mut samples = vec![];
    for s in 0..f.p {
        let scale = eval(f, &g.alpha, s);
        if scale == 0 || g.short.fibre(s).is_singular() {
            continue;
        }
        let t = f.mul(f.neg(eval(f, &g.beta, s)), f.inv(scale));
        let den = eval(f, &b, t);
        if den == 0 {
            continue;
        }
        let u = f.mul(eval(f, &a, t), f.inv(den));
        let derivative = |v: Quadratic| f.add(v[1], f.mul(2, f.mul(s, v[2])));
        let root = f.add(derivative(g.beta), f.mul(t, derivative(g.alpha)));
        assert_eq!(f.pow(root, 2), eval(f, &m.d, t));
        let delta = f.mul(f.mul(root, eval(f, &w, t)), f.inv(f.pow(den, 2)));
        let (tx, ty) = (eval(f, &form.x, t), eval(f, &form.y, t));
        let x = f.mul(f.add(f.sub(f.pow(u, 2), tx), delta), f.inv(2));
        let y = f.sub(f.mul(u, f.sub(x, tx)), ty);
        samples.push((
            s,
            Pt {
                inf: false,
                x: f.mul(x, f.pow(scale, 2)),
                y: f.mul(y, f.pow(scale, 3)),
            },
        ));
        if samples.len() == 25 {
            break;
        }
    }
    certificate(&g.short, h, &samples)
}

#[test]
fn trace_cosets_have_short_representatives() {
    let mut classes = std::collections::BTreeMap::new();
    classes.insert(0, [0; 8]);
    for (norm, count) in [(2, 121), (4, 256)] {
        reps(&mut [0; 8], 0, 9 * norm, 0, &mut classes);
        assert_eq!(classes.len(), count);
        for (id, k) in &classes {
            assert_eq!(mask(k), *id);
            assert!(k.iter().all(|v| (v - k[0]) % 3 == 0));
            assert!(
                k.iter().map(|x| x * x).sum::<i32>() + k.iter().sum::<i32>().pow(2) <= 9 * norm
            );
        }
    }
}
