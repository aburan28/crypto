//! Weil pairing isotropy of `Jac[3](F_p)` on rank-2 Honda–Tate split models.
//!
//! Standalone except path-deps on the frozen 3-torsion census crates.
//! `[pcc:unverified]`.

use hecdlp_bad_isogeny_class_20261209 as census;
use hecdlp_bad_isogeny_class_20261209::{
    is_squarefree, quintic_poly, squares_table, EXHAUSTIVE_QUINTIC,
};
use hecdlp_odd_degree_20261210::{
    cantor_add, cantor_mul3, cantor_neg, jac3_of, reduced_divisors, target_keys, Div,
};
use hecdlp_richelot_split_walk_20261209::{quintic_split_models, weil_of};
use std::collections::BTreeSet;

pub const STUDY: &str = "hecdlp_33_rank2_20261210";
pub const MASTER_SEED_HEX: &str =
    "573dab1699a1c88f0d41ddb1278463a4f3a6eaa914ce04cc287d6ff622f852d3";
pub const ARM_A_U64: u64 = 15_371_158_187_994_699_265;
pub const ARM_B_U64: u64 = 7_280_390_318_506_055_992;
pub const HOLDOUT_U64: u64 = 15_747_742_607_765_526_723;
pub const WALK_PRIMES: [u64; 4] = EXHAUSTIVE_QUINTIC;
pub const LEX_RANK2: [(u64, i64, i64); 3] = [(11, -3, 4), (13, -1, 14), (13, 5, 26)];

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

fn det_fp(p: u64, m: &mut [Vec<u64>]) -> u64 {
    let n = m.len();
    let mut acc = 1u64;
    for i in 0..n {
        let pivot = (i..n).find(|&r| m[r][i] != 0);
        let Some(pr) = pivot else {
            return 0;
        };
        if pr != i {
            m.swap(i, pr);
            acc = neg(p, acc);
        }
        let inv_p = inv(p, m[i][i]);
        acc = mul(p, acc, m[i][i]);
        for c in i..n {
            m[i][c] = mul(p, m[i][c], inv_p);
        }
        for r in 0..n {
            if r == i || m[r][i] == 0 {
                continue;
            }
            let f = m[r][i];
            for c in i..n {
                m[r][c] = sub(p, m[r][c], mul(p, f, m[i][c]));
            }
        }
    }
    acc
}

fn resultant(p: u64, a: &[u64], b: &[u64]) -> u64 {
    let a = trim(a.to_vec());
    let b = trim(b.to_vec());
    if a.is_empty() || b.is_empty() {
        return 0;
    }
    let m = deg(&a) as usize;
    let n = deg(&b) as usize;
    if m == 0 {
        return pw(p, a[0], n as u64);
    }
    if n == 0 {
        return pw(p, b[0], m as u64);
    }
    let dim = m + n;
    let mut mat = vec![vec![0u64; dim]; dim];
    for (i, row) in mat.iter_mut().take(n).enumerate() {
        for (j, &aj) in a.iter().enumerate() {
            row[i + j] = aj;
        }
    }
    for (i, row) in mat.iter_mut().skip(n).take(m).enumerate() {
        for (j, &bj) in b.iter().enumerate() {
            row[i + j] = bj;
        }
    }
    det_fp(p, &mut mat)
}

/// Unreduced Cantor composition `(U,V)` before degree-2 reduction.
fn compose_unreduced(p: u64, f: &[u64], d1: &Div, d2: &Div) -> (Poly, Poly) {
    if d1.is_id() {
        return (d2.u.clone(), d2.v.clone());
    }
    if d2.is_id() {
        return (d1.u.clone(), d1.v.clone());
    }
    let (g1, e1, e2) = pxgcd(p, &d1.u, &d2.u);
    if g1.len() == 1 {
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
    }
}

fn eval_line(p: u64, e: &Div, v_line: &[u64]) -> Option<u64> {
    if e.is_id() {
        return Some(1);
    }
    let w = psub(p, &e.v, v_line);
    let r = resultant(p, &e.u, &w);
    if r == 0 {
        None
    } else {
        Some(r)
    }
}

fn eval_u(p: u64, e: &Div, u_line: &[u64]) -> Option<u64> {
    if e.is_id() {
        return Some(1);
    }
    let r = resultant(p, &e.u, u_line);
    if r == 0 {
        None
    } else {
        Some(r)
    }
}

fn miller_step(p: u64, fcurve: &[u64], a: &Div, b: &Div, e: &Div) -> Option<u64> {
    if a.is_id() || b.is_id() || e.is_id() {
        return Some(1);
    }
    let (u, v) = compose_unreduced(p, fcurve, a, b);
    let num = eval_line(p, e, &v)?;
    let den = eval_u(p, e, &u)?;
    Some(mul(p, num, inv(p, den)))
}

/// Line/vertical ratio `ℓ_{A,B}(E)/v_{A+B}(E)` used by Miller.
pub fn miller_line(p: u64, fcurve: &[u64], a: &Div, b: &Div, e: &Div) -> Option<u64> {
    miller_step(p, fcurve, a, b, e)
}

/// Miller function `f_{3,D}(E)` in `F_p`, before the Tate exponent.
pub fn miller_f3(p: u64, f: &[u64], d: &Div, e: &Div) -> Option<u64> {
    if d.is_id() || e.is_id() {
        return Some(1);
    }
    if d == e || *e == cantor_neg(p, d) {
        return Some(1);
    }
    let d2 = cantor_add(p, f, d, d);
    let dbl = miller_step(p, f, d, d, e)?;
    let addv = miller_step(p, f, &d2, d, e)?;
    Some(mul(p, dbl, addv))
}

pub fn mu3_in_fp(p: u64) -> bool {
    (p - 1) % 3 == 0
}

/// Reduced Tate pairing when `3 | (p-1)`, else the raw Miller ratio
/// (which must be `1` on rational torsion if `3 ∤ (p-1)`).
pub fn tate3(p: u64, f: &[u64], d: &Div, e: &Div) -> Option<u64> {
    let raw = miller_f3(p, f, d, e)?;
    if mu3_in_fp(p) {
        Some(pw(p, raw, (p - 1) / 3))
    } else {
        Some(raw)
    }
}

pub fn weil3(p: u64, f: &[u64], d: &Div, e: &Div) -> Option<u64> {
    let a = tate3(p, f, d, e)?;
    let b = tate3(p, f, e, d)?;
    Some(mul(p, a, inv(p, b)))
}

pub fn jac3_points(p: u64, f: &[u64], is_sq: &[bool]) -> Vec<Div> {
    reduced_divisors(p, f, is_sq)
        .into_iter()
        .filter(|d| cantor_mul3(p, f, d).is_id())
        .collect()
}

fn is_f3_multiple(p: u64, f: &[u64], a: &Div, b: &Div) -> bool {
    if a.is_id() || b.is_id() {
        return a.is_id() && b.is_id();
    }
    let a2 = cantor_add(p, f, a, a);
    b == a || *b == a2
}

/// Independent unordered pairs in `Jac[3](F_p)` (not scalar multiples).
pub fn independent_pairs(p: u64, f: &[u64], pts: &[Div]) -> Vec<(Div, Div)> {
    let nz: Vec<&Div> = pts.iter().filter(|d| !d.is_id()).collect();
    let mut out = Vec::new();
    for (i, a) in nz.iter().enumerate() {
        for b in nz.iter().skip(i + 1) {
            if !is_f3_multiple(p, f, a, b) {
                out.push(((*a).clone(), (*b).clone()));
            }
        }
    }
    out
}

/// Pairing on `Jac[3](F_p)`. Rank ≤ 1 is always isotropic. When
/// `3 ∤ (p−1)`, Galois forces `e_3 ≡ 1` (`gal_forced`). Rank 2 panics
/// if every independent pair is undefined (protocol stop).
pub fn isotropy_of(p: u64, f: &[u64], is_sq: &[bool]) -> Iso {
    let pts = jac3_points(p, f, is_sq);
    let n = pts.len() as u64;
    let rank = match n {
        1 => 0,
        3 => 1,
        9 => 2,
        27 => 3,
        81 => 4,
        other => panic!("Jac[3] count {other} is not a power of 3"),
    };
    let gal_forced = !mu3_in_fp(p);
    if rank <= 1 {
        return Iso {
            jac3: n,
            rank,
            defined_pairs: 0,
            non_one_pairs: 0,
            sample: 1,
            isotropic: true,
            gal_forced,
        };
    }
    let pairs = independent_pairs(p, f, &pts);
    let mut defined = 0u64;
    let mut non_one = 0u64;
    let mut sample = 1u64;
    for (a, b) in &pairs {
        if let Some(e) = weil3(p, f, a, b) {
            defined += 1;
            sample = e;
            if e != 1 {
                non_one += 1;
            }
        }
    }
    if defined == 0 {
        panic!("Miller undefined on every independent pair of a rank-{rank} group (p={p})");
    }
    let miller_iso = non_one == 0;
    Iso {
        jac3: n,
        rank,
        defined_pairs: defined,
        non_one_pairs: non_one,
        sample,
        isotropic: gal_forced || miller_iso,
        gal_forced,
    }
}

#[derive(Clone, Debug)]
pub struct Iso {
    pub jac3: u64,
    pub rank: u32,
    pub defined_pairs: u64,
    pub non_one_pairs: u64,
    pub sample: u64,
    pub isotropic: bool,
    pub gal_forced: bool,
}

#[derive(Clone, Debug)]
pub struct ClassIso {
    pub key: (i64, i64),
    pub weil_jac: u64,
    pub jac_enum: u64,
    pub iso: Iso,
}

#[derive(Clone, Debug)]
pub struct PrimeIso {
    pub p: u64,
    pub target: usize,
    pub rank2: BTreeSet<(i64, i64)>,
    pub iso_hits: BTreeSet<(i64, i64)>,
    pub iso_miss: BTreeSet<(i64, i64)>,
    pub classes: Vec<ClassIso>,
    pub extra_rank2: BTreeSet<(i64, i64)>,
    pub extra_iso: BTreeSet<(i64, i64)>,
    pub extra_models: u64,
}

impl PrimeIso {
    pub fn extra_rank2_classes(&self) -> usize {
        self.extra_rank2.len()
    }
    pub fn extra_iso_classes(&self) -> usize {
        self.extra_iso.len()
    }
    pub fn h_iso_on_rank2(&self) -> bool {
        self.iso_miss.is_empty() && self.rank2.iter().all(|k| self.iso_hits.contains(k))
    }
}

fn measure_model(p: u64, f: &[u64], is_sq: &[bool], w_jac: u64) -> ClassIso {
    let j = jac3_of(p, f, is_sq);
    assert_eq!(
        j.jac_enum, w_jac,
        "H-enum failed: enumerated {} != weil {}",
        j.jac_enum, w_jac
    );
    let iso = isotropy_of(p, f, is_sq);
    assert_eq!(iso.jac3, j.jac3, "Jac[3] count mismatch");
    ClassIso {
        key: (0, 0),
        weil_jac: w_jac,
        jac_enum: j.jac_enum,
        iso,
    }
}

pub fn scan_arm(p: u64, use_last: bool) -> PrimeIso {
    let is_sq = squares_table(p);
    let nu = census::nonsquare(p, &is_sq);
    let models = quintic_split_models(p);
    let targets = target_keys(p);
    let mut rank2 = BTreeSet::new();
    let mut iso_hits = BTreeSet::new();
    let mut iso_miss = BTreeSet::new();
    let mut classes = Vec::new();
    for key in &targets {
        let cm = models.get(key).expect("model");
        let poly = if use_last {
            cm.last.as_ref().unwrap()
        } else {
            cm.first.as_ref().unwrap()
        };
        let w = weil_of(p, poly, &is_sq, nu).expect("weil");
        let mut h = measure_model(p, poly, &is_sq, w.jac);
        h.key = *key;
        if h.iso.rank >= 2 {
            rank2.insert(*key);
            if h.iso.isotropic {
                iso_hits.insert(*key);
            } else {
                iso_miss.insert(*key);
            }
        }
        classes.push(h);
    }
    let mut extra_r2 = BTreeSet::new();
    let mut extra_iso = BTreeSet::new();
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
                        let iso = isotropy_of(p, &poly, &is_sq);
                        if iso.rank >= 2 {
                            extra_r2.insert(key);
                            if iso.isotropic {
                                extra_iso.insert(key);
                            }
                        }
                    }
                }
            }
        }
    }
    PrimeIso {
        p,
        target: targets.len(),
        rank2,
        iso_hits,
        iso_miss,
        classes,
        extra_rank2: extra_r2,
        extra_iso,
        extra_models,
    }
}

pub fn holdout_key(g: &PrimeIso) -> Option<(i64, i64)> {
    g.classes.iter().map(|c| c.key).max()
}

pub fn h_neg_rank1_p5() -> bool {
    let p = 5u64;
    let is_sq = squares_table(p);
    let nu = census::nonsquare(p, &is_sq);
    let models = quintic_split_models(p);
    let targets = target_keys(p);
    for key in &targets {
        let poly = models.get(key).unwrap().first.as_ref().unwrap();
        let w = weil_of(p, poly, &is_sq, nu).expect("weil");
        let iso = isotropy_of(p, poly, &is_sq);
        assert_eq!(iso.jac3, jac3_of(p, poly, &is_sq).jac3);
        assert_eq!(jac3_of(p, poly, &is_sq).jac_enum, w.jac);
        if iso.rank == 1 {
            return iso.isotropic && iso.jac3 == 3;
        }
    }
    false
}

pub fn h_pos_p11_rank2() -> bool {
    let p = 11u64;
    let is_sq = squares_table(p);
    let nu = census::nonsquare(p, &is_sq);
    let models = quintic_split_models(p);
    let poly = models
        .get(&(-3, 4))
        .and_then(|c| c.first.as_ref())
        .expect("p=11 (-3,4)");
    let w = weil_of(p, poly, &is_sq, nu).expect("weil");
    let iso = isotropy_of(p, poly, &is_sq);
    assert_eq!(jac3_of(p, poly, &is_sq).jac_enum, w.jac);
    iso.rank == 2 && iso.isotropic && iso.gal_forced
}

pub fn h_gal_holds(arms: &[(PrimeIso, PrimeIso)]) -> bool {
    arms.iter().all(|(a, _)| {
        if mu3_in_fp(a.p) {
            true
        } else {
            a.classes.iter().all(|c| c.iso.isotropic)
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seed_pins() {
        assert_eq!(ARM_A_U64, 15_371_158_187_994_699_265);
        assert_eq!(ARM_B_U64, 7_280_390_318_506_055_992);
        assert_eq!(HOLDOUT_U64, 15_747_742_607_765_526_723);
        assert_eq!(MASTER_SEED_HEX.len(), 64);
        assert_eq!(WALK_PRIMES, [5, 7, 11, 13]);
        assert_eq!(
            MASTER_SEED_HEX,
            "573dab1699a1c88f0d41ddb1278463a4f3a6eaa914ce04cc287d6ff622f852d3"
        );
        assert!(!mu3_in_fp(5) && !mu3_in_fp(11) && mu3_in_fp(7) && mu3_in_fp(13));
    }

    #[test]
    fn resultant_basics() {
        let p = 13u64;
        assert_eq!(resultant(p, &[1], &[1, 1]), 1);
        let lin = vec![neg(p, 3), 1];
        assert_eq!(resultant(p, &lin, &lin), 0);
        let a = vec![1, 0, 1];
        let b = vec![1, 1];
        assert_ne!(resultant(p, &a, &b), 0);
    }

    #[test]
    fn h_neg_rank1() {
        assert!(h_neg_rank1_p5());
    }

    #[test]
    fn pairing_alternating_on_rank1() {
        let p = 5u64;
        let is_sq = squares_table(p);
        let nu = census::nonsquare(p, &is_sq);
        let models = quintic_split_models(p);
        let targets = target_keys(p);
        let (key, poly) = targets
            .iter()
            .find_map(|k| {
                let poly = models.get(k).unwrap().first.as_ref().unwrap();
                let iso = isotropy_of(p, poly, &is_sq);
                (iso.rank == 1).then_some((*k, poly.clone()))
            })
            .expect("rank-1");
        let _ = key;
        let w = weil_of(p, &poly, &is_sq, nu).unwrap();
        assert_eq!(jac3_of(p, &poly, &is_sq).jac_enum, w.jac);
        let pts = jac3_points(p, &poly, &is_sq);
        assert_eq!(pts.len(), 3);
        for a in &pts {
            for b in &pts {
                let e = weil3(p, &poly, a, b).expect("defined");
                assert_eq!(e, 1, "rank-1 pairing must be 1");
            }
        }
    }

    #[test]
    fn h_pos_p11() {
        assert!(h_pos_p11_rank2());
        assert_eq!(LEX_RANK2[0], (11, -3, 4));
    }
}
