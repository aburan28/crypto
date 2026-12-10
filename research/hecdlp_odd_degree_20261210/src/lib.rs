//! `F_p` 3-torsion of Honda–Tate split genus-2 classes versus `E1 × E2`.
//!
//! Standalone except path-deps on the frozen census, walk, and glue crates.
//! `[pcc:unverified]`.

use hecdlp_bad_isogeny_class_20261209 as census;
use hecdlp_bad_isogeny_class_20261209::{
    elliptic_trace, is_squarefree, quintic_poly, squares_table, SplitKind, Weil,
    EXHAUSTIVE_QUINTIC,
};
use hecdlp_glue_split_class_20261209::delta0_keys;
use hecdlp_richelot_split_walk_20261209::{
    even_sextic_keys, quintic_split_models, simple_first_model, weil_of,
};
use std::collections::{BTreeMap, BTreeSet};

pub const STUDY: &str = "hecdlp_odd_degree_20261210";
pub const MASTER_SEED_HEX: &str =
    "8a47593587be80f88464c147f5e0a8be7aa6c4195e6a432264fbfa44af7f1ab2";
pub const ARM_A_U64: u64 = 2_382_406_813_609_081_110;
pub const ARM_B_U64: u64 = 16_719_545_586_465_085_236;
pub const HOLDOUT_U64: u64 = 14_322_835_821_995_421_700;
pub const WALK_PRIMES: [u64; 4] = EXHAUSTIVE_QUINTIC;

pub type Poly = Vec<u64>;

fn add(p: u64, a: u64, b: u64) -> u64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}
fn sub(p: u64, a: u64, b: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}
fn mul(p: u64, a: u64, b: u64) -> u64 {
    a * b % p
}
fn neg(p: u64, a: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}
fn pw(p: u64, mut a: u64, mut e: u64) -> u64 {
    let mut r = 1u64;
    a %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = mul(p, r, a);
        }
        a = mul(p, a, a);
        e >>= 1;
    }
    r
}
fn inv(p: u64, a: u64) -> u64 {
    pw(p, a, p - 2)
}

fn trim(mut a: Poly) -> Poly {
    while a.last() == Some(&0) {
        a.pop();
    }
    a
}
fn deg(a: &[u64]) -> isize {
    if a.is_empty() {
        -1
    } else {
        a.len() as isize - 1
    }
}
fn lc(a: &[u64]) -> u64 {
    *a.last().unwrap_or(&0)
}
fn coeff(a: &[u64], i: usize) -> u64 {
    a.get(i).copied().unwrap_or(0)
}
fn padd(p: u64, a: &[u64], b: &[u64]) -> Poly {
    let n = a.len().max(b.len());
    let r: Poly = (0..n).map(|i| add(p, coeff(a, i), coeff(b, i))).collect();
    trim(r)
}
fn psub(p: u64, a: &[u64], b: &[u64]) -> Poly {
    let n = a.len().max(b.len());
    let r: Poly = (0..n).map(|i| sub(p, coeff(a, i), coeff(b, i))).collect();
    trim(r)
}
fn pneg(p: u64, a: &[u64]) -> Poly {
    trim(a.iter().map(|&x| neg(p, x)).collect())
}
fn pscale(p: u64, a: &[u64], s: u64) -> Poly {
    trim(a.iter().map(|&x| mul(p, x, s)).collect())
}
fn pmul(p: u64, a: &[u64], b: &[u64]) -> Poly {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut r = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            r[i + j] = add(p, r[i + j], mul(p, ai, bj));
        }
    }
    trim(r)
}
fn pdivrem(p: u64, a: &[u64], b: &[u64]) -> (Poly, Poly) {
    assert!(!b.is_empty(), "division by zero poly");
    if a.len() < b.len() {
        return (vec![], trim(a.to_vec()));
    }
    let il = inv(p, lc(b));
    let mut r = a.to_vec();
    let mut q = vec![0u64; a.len() - b.len() + 1];
    let bn = b.len();
    for i in (0..=a.len() - bn).rev() {
        let top = coeff(&r, i + bn - 1);
        if top == 0 {
            continue;
        }
        let coef = mul(p, top, il);
        q[i] = coef;
        for (j, &bj) in b.iter().enumerate() {
            let idx = i + j;
            if idx < r.len() {
                r[idx] = sub(p, r[idx], mul(p, coef, bj));
            }
        }
    }
    (trim(q), trim(r))
}
fn pmod(p: u64, a: &[u64], b: &[u64]) -> Poly {
    pdivrem(p, a, b).1
}
fn pmonic(p: u64, a: &[u64]) -> Poly {
    if a.is_empty() {
        vec![]
    } else {
        pscale(p, a, inv(p, lc(a)))
    }
}
fn pxgcd(p: u64, a: &[u64], b: &[u64]) -> (Poly, Poly, Poly) {
    let mut r0 = trim(a.to_vec());
    let mut r1 = trim(b.to_vec());
    let mut s0 = vec![1u64];
    let mut s1: Poly = vec![];
    let mut t0: Poly = vec![];
    let mut t1 = vec![1u64];
    while !r1.is_empty() {
        let (q, r) = pdivrem(p, &r0, &r1);
        let s2 = psub(p, &s0, &pmul(p, &q, &s1));
        let t2 = psub(p, &t0, &pmul(p, &q, &t1));
        r0 = r1;
        r1 = r;
        s0 = s1;
        s1 = s2;
        t0 = t1;
        t1 = t2;
    }
    if r0.is_empty() {
        return (vec![], vec![], vec![]);
    }
    let il = inv(p, lc(&r0));
    (pscale(p, &r0, il), pscale(p, &s0, il), pscale(p, &t0, il))
}
fn peval(p: u64, a: &[u64], x: u64) -> u64 {
    let mut acc = 0u64;
    for &c in a.iter().rev() {
        acc = add(p, mul(p, acc, x), c);
    }
    acc
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Div {
    pub u: Poly,
    pub v: Poly,
}

impl Div {
    pub fn id() -> Self {
        Div {
            u: vec![1],
            v: vec![],
        }
    }
    pub fn is_id(&self) -> bool {
        self.u == [1]
    }
}

fn pack(p: u64, u: Poly, v: Poly) -> Div {
    let u = pmonic(p, &u);
    if u == [1] {
        return Div::id();
    }
    let v = trim(pmod(p, &v, &u));
    Div { u, v }
}

pub fn cantor_add(p: u64, f: &[u64], d1: &Div, d2: &Div) -> Div {
    if d1.is_id() {
        return d2.clone();
    }
    if d2.is_id() {
        return d1.clone();
    }
    let (g1, e1, e2) = pxgcd(p, &d1.u, &d2.u);
    let (u, v) = if g1.len() == 1 {
        let u = pmul(p, &d1.u, &d2.u);
        let dv = psub(p, &d2.v, &d1.v);
        let t = pmul(p, &pmul(p, &e1, &d1.u), &dv);
        let v = padd(p, &d1.v, &t);
        let v = pmod(p, &v, &u);
        (u, v)
    } else {
        let vsum = padd(p, &d1.v, &d2.v);
        let (d, c1, c2) = pxgcd(p, &g1, &vsum);
        let s1 = pmul(p, &c1, &e1);
        let s2 = pmul(p, &c1, &e2);
        let uu = pmul(p, &d1.u, &d2.u);
        let dd = pmul(p, &d, &d);
        let (u_q, u_r) = pdivrem(p, &uu, &dd);
        assert!(u_r.is_empty(), "inexact u division");
        let t1 = pmul(p, &pmul(p, &s1, &d1.u), &d2.v);
        let t2 = pmul(p, &pmul(p, &s2, &d2.u), &d1.v);
        let vv = padd(p, &pmul(p, &d1.v, &d2.v), f);
        let t3 = pmul(p, &c2, &vv);
        let num = padd(p, &padd(p, &t1, &t2), &t3);
        let (v_q, v_r) = pdivrem(p, &num, &d);
        assert!(v_r.is_empty(), "inexact v division");
        let v_rem = pmod(p, &v_q, &u_q);
        (u_q, v_rem)
    };
    let mut u = u;
    let mut v = v;
    let mut steps = 0u32;
    while deg(&u) > 2 {
        let old = deg(&u);
        let num = psub(p, f, &pmul(p, &v, &v));
        let (u_next, rem) = pdivrem(p, &num, &u);
        assert!(rem.is_empty(), "inexact reduction division");
        let u_m = pmonic(p, &u_next);
        v = pmod(p, &pneg(p, &v), &u_m);
        u = u_m;
        steps += 1;
        assert!(deg(&u) < old, "reduction did not drop degree");
        assert!(steps < 8, "reduction did not terminate");
    }
    pack(p, u, v)
}

pub fn cantor_neg(p: u64, d: &Div) -> Div {
    if d.is_id() {
        return Div::id();
    }
    Div {
        u: d.u.clone(),
        v: pneg(p, &d.v),
    }
}

pub fn cantor_mul3(p: u64, f: &[u64], d: &Div) -> Div {
    let d2 = cantor_add(p, f, d, d);
    cantor_add(p, f, &d2, d)
}

fn sqrt_fp(p: u64, a: u64, is_sq: &[bool]) -> Option<u64> {
    if a == 0 {
        return Some(0);
    }
    if !is_sq[a as usize] {
        return None;
    }
    (0..p).find(|&x| mul(p, x, x) == a)
}

/// Every reduced Mumford divisor of `y² = f` over `F_p`.
pub fn reduced_divisors(p: u64, f: &[u64], is_sq: &[bool]) -> Vec<Div> {
    let mut out = vec![Div::id()];
    for x in 0..p {
        let y2 = peval(p, f, x);
        let Some(y) = sqrt_fp(p, y2, is_sq) else {
            continue;
        };
        let u = vec![neg(p, x), 1];
        let vy = if y == 0 { vec![] } else { vec![y] };
        out.push(Div {
            u: u.clone(),
            v: vy,
        });
        if y != 0 {
            out.push(Div {
                u,
                v: vec![neg(p, y)],
            });
        }
    }
    let two = 2 % p;
    for u0 in 0..p {
        for u1 in 0..p {
            let u = vec![u0, u1, 1];
            let rem = pmod(p, f, &u);
            let r = coeff(&rem, 1);
            let s = coeff(&rem, 0);
            for v1 in 0..p {
                if v1 == 0 {
                    if r != 0 {
                        continue;
                    }
                    let Some(v0) = sqrt_fp(p, s, is_sq) else {
                        continue;
                    };
                    out.push(Div {
                        u: u.clone(),
                        v: if v0 == 0 { vec![] } else { vec![v0] },
                    });
                    if v0 != 0 {
                        out.push(Div {
                            u: u.clone(),
                            v: vec![neg(p, v0)],
                        });
                    }
                    continue;
                }
                let rhs = add(p, r, mul(p, mul(p, v1, v1), u1));
                let v0 = mul(p, rhs, inv(p, mul(p, two, v1)));
                let left = sub(p, mul(p, v0, v0), mul(p, mul(p, v1, v1), u0));
                if left != s {
                    continue;
                }
                let v = if v1 == 0 && v0 == 0 {
                    vec![]
                } else if v1 == 0 {
                    vec![v0]
                } else {
                    vec![v0, v1]
                };
                out.push(Div { u: u.clone(), v });
            }
        }
    }
    out = out
        .into_iter()
        .map(|d| pack(p, d.u, d.v))
        .collect();
    out.sort();
    out.dedup();
    out
}

#[derive(Clone, Debug)]
pub struct Jac3 {
    pub jac_enum: u64,
    pub jac3: u64,
    pub rank: u32,
}

pub fn jac3_of(p: u64, f: &[u64], is_sq: &[bool]) -> Jac3 {
    let divs = reduced_divisors(p, f, is_sq);
    let mut n3 = 0u64;
    for d in &divs {
        if cantor_mul3(p, f, d).is_id() {
            n3 += 1;
        }
    }
    let rank = match n3 {
        1 => 0,
        3 => 1,
        9 => 2,
        27 => 3,
        81 => 4,
        other => panic!("Jac[3] count {other} is not a power of 3"),
    };
    Jac3 {
        jac_enum: divs.len() as u64,
        jac3: n3,
        rank,
    }
}

#[derive(Clone, Copy, Debug)]
struct Pt {
    inf: bool,
    x: u64,
    y: u64,
}

fn ell_add(p: u64, a: u64, p1: Pt, p2: Pt) -> Pt {
    if p1.inf {
        return p2;
    }
    if p2.inf {
        return p1;
    }
    if p1.x == p2.x && add(p, p1.y, p2.y) == 0 {
        return Pt {
            inf: true,
            x: 0,
            y: 0,
        };
    }
    let lam = if p1.x == p2.x && p1.y == p2.y {
        if p1.y == 0 {
            return Pt {
                inf: true,
                x: 0,
                y: 0,
            };
        }
        let num = add(p, mul(p, 3, mul(p, p1.x, p1.x)), a);
        mul(p, num, inv(p, mul(p, two_or(p), p1.y)))
    } else {
        mul(p, sub(p, p2.y, p1.y), inv(p, sub(p, p2.x, p1.x)))
    };
    let x3 = sub(p, mul(p, lam, lam), add(p, p1.x, p2.x));
    let y3 = sub(p, mul(p, lam, sub(p, p1.x, x3)), p1.y);
    Pt {
        inf: false,
        x: x3,
        y: y3,
    }
}
fn two_or(p: u64) -> u64 {
    2 % p
}
fn ell_mul3(p: u64, a: u64, pt: Pt) -> Pt {
    let d = ell_add(p, a, pt, pt);
    ell_add(p, a, d, pt)
}

fn disc_weier(p: u64, aa: u64, bb: u64) -> u64 {
    let four = 4 % p;
    let aa3 = mul(p, mul(p, aa, aa), aa);
    let four_a3 = mul(p, four, aa3);
    let twentyseven = 27 % p;
    let b2 = mul(p, bb, bb);
    add(p, four_a3, mul(p, twentyseven, b2))
}

pub fn elliptic_3_counts(p: u64, trace: i64, is_sq: &[bool]) -> (Option<u64>, BTreeSet<u64>) {
    let mut seen = BTreeSet::new();
    let mut first = None;
    for aa in 0..p {
        for bb in 0..p {
            if disc_weier(p, aa, bb) == 0 {
                continue;
            }
            let cubic = vec![bb, aa, 0, 1];
            if !is_squarefree(&cubic, p) {
                continue;
            }
            let Some(t) = elliptic_trace(&cubic, p, is_sq) else {
                continue;
            };
            if t != trace {
                continue;
            }
            let mut n3 = 1u64;
            for x in 0..p {
                let rhs = peval(p, &cubic, x);
                let Some(y) = sqrt_fp(p, rhs, is_sq) else {
                    continue;
                };
                for &yy in &[y, neg(p, y)] {
                    if y == 0 && yy != y {
                        continue;
                    }
                    let pt = Pt {
                        inf: false,
                        x,
                        y: yy,
                    };
                    if ell_mul3(p, aa, pt).inf {
                        n3 += 1;
                    }
                    if y == 0 {
                        break;
                    }
                }
            }
            seen.insert(n3);
            if first.is_none() {
                first = Some(n3);
            }
        }
    }
    (first, seen)
}

#[derive(Clone, Debug)]
pub struct Class3 {
    pub key: (i64, i64),
    pub t1: i64,
    pub t2: i64,
    pub weil_jac: u64,
    pub jac_enum: u64,
    pub jac3: u64,
    pub rank: u32,
    pub e3_a: Option<u64>,
    pub e3_b: Option<u64>,
    pub match_lex: bool,
    pub match_any: bool,
}

impl Class3 {
    pub fn h_3eq(&self) -> bool {
        self.match_lex
    }
    pub fn h_any(&self) -> bool {
        self.match_any
    }
    pub fn h_rank2(&self) -> bool {
        self.rank >= 2
    }
}

fn split_traces(w: Weil) -> Option<(i64, i64)> {
    match w.kind {
        SplitKind::Split { t1, t2 } => Some((t1, t2)),
        _ => None,
    }
}

fn products(a: &BTreeSet<u64>, b: &BTreeSet<u64>) -> BTreeSet<u64> {
    let mut s = BTreeSet::new();
    for &x in a {
        for &y in b {
            s.insert(x * y);
        }
    }
    s
}

fn measure_model(
    p: u64,
    f: &[u64],
    w: Weil,
    is_sq: &[bool],
    e3_cache: &mut BTreeMap<i64, (Option<u64>, BTreeSet<u64>)>,
) -> Class3 {
    let j = jac3_of(p, f, is_sq);
    assert_eq!(j.jac_enum, w.jac, "H-enum failed: enumerated {} != weil {}", j.jac_enum, w.jac);
    let (t1, t2) = split_traces(w).expect("split");
    let ea = e3_cache
        .entry(t1)
        .or_insert_with(|| elliptic_3_counts(p, t1, is_sq))
        .clone();
    let eb = e3_cache
        .entry(t2)
        .or_insert_with(|| elliptic_3_counts(p, t2, is_sq))
        .clone();
    let match_lex = matches!((ea.0, eb.0), (Some(x), Some(y)) if x * y == j.jac3);
    let match_any = products(&ea.1, &eb.1).contains(&j.jac3);
    Class3 {
        key: (w.t, w.s),
        t1,
        t2,
        weil_jac: w.jac,
        jac_enum: j.jac_enum,
        jac3: j.jac3,
        rank: j.rank,
        e3_a: ea.0,
        e3_b: eb.0,
        match_lex,
        match_any,
    }
}

#[derive(Clone, Debug)]
pub struct Prime3 {
    pub p: u64,
    pub target: usize,
    pub eq_hits: BTreeSet<(i64, i64)>,
    pub any_hits: BTreeSet<(i64, i64)>,
    pub rank2_hits: BTreeSet<(i64, i64)>,
    pub miss_eq: BTreeSet<(i64, i64)>,
    pub classes: Vec<Class3>,
    pub extra_eq_classes: usize,
    pub extra_any_classes: usize,
    pub extra_rank2_classes: usize,
    pub extra_models: u64,
}

impl Prime3 {
    pub fn h_3eq(&self) -> bool {
        self.eq_hits.len() == self.target
    }
    pub fn h_any(&self) -> bool {
        self.any_hits.len() == self.target
    }
    pub fn h_rank2(&self) -> bool {
        self.rank2_hits.len() == self.target
    }
}

pub fn target_keys(p: u64) -> BTreeSet<(i64, i64)> {
    let models = quintic_split_models(p);
    let even = even_sextic_keys(p);
    let d0 = delta0_keys(p);
    models
        .keys()
        .copied()
        .filter(|k| !even.contains(k) && !d0.contains(k))
        .collect()
}

pub fn scan_arm(p: u64, use_last: bool) -> Prime3 {
    let is_sq = squares_table(p);
    let nu = census::nonsquare(p, &is_sq);
    let models = quintic_split_models(p);
    let targets = target_keys(p);
    let mut e3_cache: BTreeMap<i64, (Option<u64>, BTreeSet<u64>)> = BTreeMap::new();
    let mut eq_hits = BTreeSet::new();
    let mut any_hits = BTreeSet::new();
    let mut rank2_hits = BTreeSet::new();
    let mut miss_eq = BTreeSet::new();
    let mut classes = Vec::new();
    for key in &targets {
        let cm = models.get(key).expect("model");
        let poly = if use_last {
            cm.last.as_ref().unwrap()
        } else {
            cm.first.as_ref().unwrap()
        };
        let w = weil_of(p, poly, &is_sq, nu).expect("weil");
        let h = measure_model(p, poly, w, &is_sq, &mut e3_cache);
        if h.match_lex {
            eq_hits.insert(*key);
        } else {
            miss_eq.insert(*key);
        }
        if h.match_any {
            any_hits.insert(*key);
        }
        if h.rank >= 2 {
            rank2_hits.insert(*key);
        }
        classes.push(h);
    }
    let mut extra_eq = BTreeSet::new();
    let mut extra_any = BTreeSet::new();
    let mut extra_r2 = BTreeSet::new();
    let mut extra_models = 0u64;
    for c0 in 0..p {
        for c1 in 0..p {
            for c2 in 0..p {
                for c3 in 0..p {
                    for c4 in 0..p {
                        let poly = quintic_poly([c0, c1, c2, c3, c4]);
                        if !is_squarefree(&poly, p) {
                            continue;
                        }
                        let Some(w) = weil_of(p, &poly, &is_sq, nu) else {
                            continue;
                        };
                        let key = (w.t, w.s);
                        if !targets.contains(&key) {
                            continue;
                        }
                        extra_models += 1;
                        let h = measure_model(p, &poly, w, &is_sq, &mut e3_cache);
                        if h.match_lex {
                            extra_eq.insert(key);
                        }
                        if h.match_any {
                            extra_any.insert(key);
                        }
                        if h.rank >= 2 {
                            extra_r2.insert(key);
                        }
                    }
                }
            }
        }
    }
    Prime3 {
        p,
        target: targets.len(),
        eq_hits,
        any_hits,
        rank2_hits,
        miss_eq,
        classes,
        extra_eq_classes: extra_eq.len(),
        extra_any_classes: extra_any.len(),
        extra_rank2_classes: extra_r2.len(),
        extra_models,
    }
}

pub fn holdout_key(g: &Prime3) -> Option<(i64, i64)> {
    g.eq_hits.union(&g.miss_eq).copied().max()
}

pub fn h_pos_even_sextic_p11() -> bool {
    let p = 11u64;
    let is_sq = squares_table(p);
    let nu = census::nonsquare(p, &is_sq);
    let even = even_sextic_keys(p);
    let models = quintic_split_models(p);
    let mut cache = BTreeMap::new();
    for (key, cm) in &models {
        if !even.contains(key) {
            continue;
        }
        let poly = cm.first.as_ref().unwrap();
        let w = weil_of(p, poly, &is_sq, nu).expect("weil");
        let h = measure_model(p, poly, w, &is_sq, &mut cache);
        if h.match_any {
            return true;
        }
    }
    false
}

pub fn h_neg_simple_p5() -> bool {
    let p = 5u64;
    let is_sq = squares_table(p);
    let (w, poly) = simple_first_model(p).expect("simple");
    let j = jac3_of(p, &poly, &is_sq);
    j.jac_enum == w.jac
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seed_pins() {
        assert_eq!(ARM_A_U64, 2_382_406_813_609_081_110);
        assert_eq!(ARM_B_U64, 16_719_545_586_465_085_236);
        assert_eq!(HOLDOUT_U64, 14_322_835_821_995_421_700);
        assert_eq!(MASTER_SEED_HEX.len(), 64);
        assert_eq!(WALK_PRIMES, [5, 7, 11, 13]);
        assert_eq!(
            MASTER_SEED_HEX,
            "8a47593587be80f88464c147f5e0a8be7aa6c4195e6a432264fbfa44af7f1ab2"
        );
    }

    #[test]
    fn cantor_identity_and_inverse() {
        let p = 5u64;
        let is_sq = squares_table(p);
        let f = vec![1, 1, 0, 0, 0, 1];
        assert!(is_squarefree(&f, p));
        let divs = reduced_divisors(p, &f, &is_sq);
        assert!(!divs.is_empty());
        for d in &divs {
            let s = cantor_add(p, &f, d, &Div::id());
            assert_eq!(&s, d);
            let z = cantor_add(p, &f, d, &cantor_neg(p, d));
            assert!(z.is_id(), "D + (-D) != 0 for {d:?}");
        }
    }

    #[test]
    fn h_enum_simple_p5() {
        assert!(h_neg_simple_p5());
    }

    #[test]
    fn cantor_closed_on_enumerated_jac() {
        let p = 5u64;
        let is_sq = squares_table(p);
        let f = vec![1, 1, 0, 0, 0, 1];
        let divs = reduced_divisors(p, &f, &is_sq);
        let set: BTreeSet<_> = divs.iter().cloned().collect();
        for a in &divs {
            for b in &divs {
                let s = cantor_add(p, &f, a, b);
                assert!(set.contains(&s), "sum not reduced: {a:?} + {b:?} = {s:?}");
            }
        }
    }
}

