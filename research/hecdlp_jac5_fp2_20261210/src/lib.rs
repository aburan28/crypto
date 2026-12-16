//! `Jac[5](F_{p^2})` rank on `p=11` `(3,4)`.
//! `[pcc:unverified]`.

use hecdlp_33_rank2_20261210::isotropy_of;
use hecdlp_bad_isogeny_class_20261209 as census;
use hecdlp_bad_isogeny_class_20261209::{squares_table, SplitKind};
use hecdlp_cosset_33_20261210::isotropic_models_in_class;
use hecdlp_fp2_2torsion_20261209::{Fp2, E};
use hecdlp_jac5_p11_20261210::TARGET;
use hecdlp_richelot_split_walk_20261209::{quintic_split_models, weil_of};

pub const STUDY: &str = "hecdlp_jac5_fp2_20261210";
pub const MASTER_SEED_HEX: &str =
    "fea436f7f868ba9f3f331c18740735400c3a4c34197f827d4ee7398250e0a27c";
pub const ARM_A_U64: u64 = 269_901_432_395_432_949;
pub const ARM_B_U64: u64 = 2_746_549_988_970_349_383;
pub const HOLDOUT_U64: u64 = 4_543_001_570_896_641_538;

pub type Poly = Vec<E>;
pub type FpPoly = Vec<u64>;

fn trim(f: Fp2, mut a: Poly) -> Poly {
    while a.last().is_some_and(|&c| f.is_zero(c)) {
        a.pop();
    }
    a
}
fn deg(a: &[E]) -> isize {
    if a.is_empty() {
        -1
    } else {
        a.len() as isize - 1
    }
}
fn lc(a: &[E]) -> E {
    a.last().copied().unwrap_or((0, 0))
}
fn coeff(a: &[E], i: usize) -> E {
    a.get(i).copied().unwrap_or((0, 0))
}
fn padd(f: Fp2, a: &[E], b: &[E]) -> Poly {
    let n = a.len().max(b.len());
    trim(
        f,
        (0..n)
            .map(|i| f.add(coeff(a, i), coeff(b, i)))
            .collect(),
    )
}
fn psub(f: Fp2, a: &[E], b: &[E]) -> Poly {
    let n = a.len().max(b.len());
    trim(
        f,
        (0..n)
            .map(|i| f.sub(coeff(a, i), coeff(b, i)))
            .collect(),
    )
}
fn pneg(f: Fp2, a: &[E]) -> Poly {
    trim(f, a.iter().map(|&x| f.neg(x)).collect())
}
fn pscale(f: Fp2, a: &[E], s: E) -> Poly {
    trim(f, a.iter().map(|&x| f.mul(x, s)).collect())
}
fn pmul(f: Fp2, a: &[E], b: &[E]) -> Poly {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut r = vec![(0, 0); a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if f.is_zero(ai) {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            r[i + j] = f.add(r[i + j], f.mul(ai, bj));
        }
    }
    trim(f, r)
}
fn pdivrem(f: Fp2, a: &[E], b: &[E]) -> (Poly, Poly) {
    assert!(!b.is_empty(), "division by zero poly");
    let a = trim(f, a.to_vec());
    if a.len() < b.len() {
        return (vec![], a);
    }
    let il = f.inv(lc(b));
    let mut r = a.clone();
    let mut q = vec![(0, 0); a.len() - b.len() + 1];
    let bn = b.len();
    for i in (0..=a.len() - bn).rev() {
        let top = coeff(&r, i + bn - 1);
        if f.is_zero(top) {
            continue;
        }
        let coef = f.mul(top, il);
        q[i] = coef;
        for (j, &bj) in b.iter().enumerate() {
            let idx = i + j;
            if idx < r.len() {
                r[idx] = f.sub(r[idx], f.mul(coef, bj));
            }
        }
    }
    (trim(f, q), trim(f, r))
}
fn pmod(f: Fp2, a: &[E], b: &[E]) -> Poly {
    pdivrem(f, a, b).1
}
fn pmonic(f: Fp2, a: &[E]) -> Poly {
    if a.is_empty() {
        vec![]
    } else {
        pscale(f, a, f.inv(lc(a)))
    }
}
fn pxgcd(f: Fp2, a: &[E], b: &[E]) -> (Poly, Poly, Poly) {
    let mut r0 = trim(f, a.to_vec());
    let mut r1 = trim(f, b.to_vec());
    let mut s0 = vec![f.one()];
    let mut s1: Poly = vec![];
    let mut t0: Poly = vec![];
    let mut t1 = vec![f.one()];
    while !r1.is_empty() {
        let (q, r) = pdivrem(f, &r0, &r1);
        let s2 = psub(f, &s0, &pmul(f, &q, &s1));
        let t2 = psub(f, &t0, &pmul(f, &q, &t1));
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
    let il = f.inv(lc(&r0));
    (pscale(f, &r0, il), pscale(f, &s0, il), pscale(f, &t0, il))
}
fn peval(f: Fp2, a: &[E], x: E) -> E {
    a.iter()
        .rev()
        .fold(f.zero(), |acc, &c| f.add(f.mul(acc, x), c))
}
fn embed_poly(f: Fp2, a: &[u64]) -> Poly {
    trim(f, a.iter().map(|&c| f.embed(c)).collect())
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Div2 {
    pub u: Poly,
    pub v: Poly,
}

impl Div2 {
    pub fn id() -> Self {
        Div2 {
            u: vec![(1, 0)],
            v: vec![],
        }
    }
    pub fn is_id(&self) -> bool {
        self.u == [(1, 0)]
    }
}

fn pack(f: Fp2, u: Poly, v: Poly) -> Div2 {
    let u = pmonic(f, &u);
    if u == [(1, 0)] {
        return Div2::id();
    }
    let v = trim(f, pmod(f, &v, &u));
    Div2 { u, v }
}

pub fn cantor_add2(f: Fp2, curve: &[E], d1: &Div2, d2: &Div2) -> Div2 {
    if d1.is_id() {
        return d2.clone();
    }
    if d2.is_id() {
        return d1.clone();
    }
    let (g1, e1, e2) = pxgcd(f, &d1.u, &d2.u);
    let (u, v) = if g1.len() == 1 {
        let u = pmul(f, &d1.u, &d2.u);
        let dv = psub(f, &d2.v, &d1.v);
        let t = pmul(f, &pmul(f, &e1, &d1.u), &dv);
        let v = padd(f, &d1.v, &t);
        let v = pmod(f, &v, &u);
        (u, v)
    } else {
        let vsum = padd(f, &d1.v, &d2.v);
        let (d, c1, c2) = pxgcd(f, &g1, &vsum);
        let s1 = pmul(f, &c1, &e1);
        let s2 = pmul(f, &c1, &e2);
        let uu = pmul(f, &d1.u, &d2.u);
        let dd = pmul(f, &d, &d);
        let (u_q, u_r) = pdivrem(f, &uu, &dd);
        assert!(u_r.is_empty(), "inexact u division");
        let t1 = pmul(f, &pmul(f, &s1, &d1.u), &d2.v);
        let t2 = pmul(f, &pmul(f, &s2, &d2.u), &d1.v);
        let vv = padd(f, &pmul(f, &d1.v, &d2.v), curve);
        let t3 = pmul(f, &c2, &vv);
        let num = padd(f, &padd(f, &t1, &t2), &t3);
        let (v_q, v_r) = pdivrem(f, &num, &d);
        assert!(v_r.is_empty(), "inexact v division");
        let v_rem = pmod(f, &v_q, &u_q);
        (u_q, v_rem)
    };
    let mut u = u;
    let mut v = v;
    let mut steps = 0u32;
    while deg(&u) > 2 {
        let old = deg(&u);
        let num = psub(f, curve, &pmul(f, &v, &v));
        let (u_next, rem) = pdivrem(f, &num, &u);
        assert!(rem.is_empty(), "inexact reduction division");
        let u_m = pmonic(f, &u_next);
        v = pmod(f, &pneg(f, &v), &u_m);
        u = u_m;
        steps += 1;
        assert!(deg(&u) < old, "reduction did not drop degree");
        assert!(steps < 8, "reduction did not terminate");
    }
    pack(f, u, v)
}

pub fn cantor_neg2(f: Fp2, d: &Div2) -> Div2 {
    if d.is_id() {
        return Div2::id();
    }
    Div2 {
        u: d.u.clone(),
        v: pneg(f, &d.v),
    }
}

pub fn cantor_mul5_fp2(f: Fp2, curve: &[E], d: &Div2) -> Div2 {
    let d2 = cantor_add2(f, curve, d, d);
    let d4 = cantor_add2(f, curve, &d2, &d2);
    cantor_add2(f, curve, &d4, d)
}

/// `#E(F_{p^2}) = p^2 + 1 − (t^2 − 2p)`.
pub fn ell_count_fp2(p: u64, t: i64) -> u64 {
    let p = p as i128;
    let t = t as i128;
    let n = p * p + 1 - (t * t - 2 * p);
    assert!(n > 0, "elliptic count over F_p2 is not positive");
    n as u64
}

pub fn jac_order_fp2(p: u64, kind: &SplitKind) -> Option<u64> {
    match *kind {
        SplitKind::Split { t1, t2 } => Some(ell_count_fp2(p, t1) * ell_count_fp2(p, t2)),
        _ => None,
    }
}

pub fn mu5_in_fp2(p: u64) -> bool {
    let q = p * p;
    (q - 1) % 5 == 0
}

/// Every reduced Mumford divisor of `y² = curve` over `F_{p^2}`.
pub fn reduced_divisors_fp2(f: Fp2, curve: &[E]) -> Vec<Div2> {
    let p = f.p;
    let mut out = vec![Div2::id()];
    for x0 in 0..p {
        for x1 in 0..p {
            let x = (x0, x1);
            let y2 = peval(f, curve, x);
            let Some(y) = f.sqrt(y2) else {
                continue;
            };
            let u = vec![f.neg(x), f.one()];
            let vy = if f.is_zero(y) {
                vec![]
            } else {
                vec![y]
            };
            out.push(Div2 {
                u: u.clone(),
                v: vy,
            });
            if !f.is_zero(y) {
                out.push(Div2 {
                    u,
                    v: vec![f.neg(y)],
                });
            }
        }
    }
    let two = f.embed(2);
    for u00 in 0..p {
        for u01 in 0..p {
            let u0 = (u00, u01);
            for u10 in 0..p {
                for u11 in 0..p {
                    let u1 = (u10, u11);
                    let u = vec![u0, u1, f.one()];
                    let rem = pmod(f, curve, &u);
                    let r = coeff(&rem, 1);
                    let s = coeff(&rem, 0);
                    for v10 in 0..p {
                        for v11 in 0..p {
                            let v1 = (v10, v11);
                            if f.is_zero(v1) {
                                if !f.is_zero(r) {
                                    continue;
                                }
                                let Some(v0) = f.sqrt(s) else {
                                    continue;
                                };
                                out.push(Div2 {
                                    u: u.clone(),
                                    v: if f.is_zero(v0) { vec![] } else { vec![v0] },
                                });
                                if !f.is_zero(v0) {
                                    out.push(Div2 {
                                        u: u.clone(),
                                        v: vec![f.neg(v0)],
                                    });
                                }
                                continue;
                            }
                            let rhs = f.add(r, f.mul(f.mul(v1, v1), u1));
                            let v0 = f.mul(rhs, f.inv(f.mul(two, v1)));
                            let left = f.sub(f.mul(v0, v0), f.mul(f.mul(v1, v1), u0));
                            if left != s {
                                continue;
                            }
                            let v = if f.is_zero(v1) && f.is_zero(v0) {
                                vec![]
                            } else if f.is_zero(v1) {
                                vec![v0]
                            } else {
                                vec![v0, v1]
                            };
                            out.push(Div2 { u: u.clone(), v });
                        }
                    }
                }
            }
        }
    }
    out = out.into_iter().map(|d| pack(f, d.u, d.v)).collect();
    out.sort();
    out.dedup();
    out
}

pub fn jac5_points_fp2(f: Fp2, curve: &[E]) -> Vec<Div2> {
    reduced_divisors_fp2(f, curve)
        .into_iter()
        .filter(|d| cantor_mul5_fp2(f, curve, d).is_id())
        .collect()
}

#[derive(Clone, Debug)]
pub struct Jac5Fp2 {
    pub jac_enum: u64,
    pub jac5: u64,
    pub rank: u32,
    pub isotropic: bool,
}

pub fn jac5_fp2_of(f: Fp2, curve: &[E]) -> Jac5Fp2 {
    let divs = reduced_divisors_fp2(f, curve);
    let n_jac = divs.len() as u64;
    let mut n5 = 0u64;
    for d in &divs {
        if cantor_mul5_fp2(f, curve, d).is_id() {
            n5 += 1;
        }
    }
    let rank = match n5 {
        1 => 0,
        5 => 1,
        25 => 2,
        125 => 3,
        625 => 4,
        other => panic!("Jac[5](F_p2) count {other} is not a power of 5"),
    };
    Jac5Fp2 {
        jac_enum: n_jac,
        jac5: n5,
        rank,
        isotropic: rank <= 1,
    }
}

#[derive(Clone, Debug)]
pub struct Model5Fp2 {
    pub p: u64,
    pub key: (i64, i64),
    pub role: &'static str,
    pub weil_jac_fp: u64,
    pub jac_fp2: u64,
    pub jac_enum: u64,
    pub t1: i64,
    pub t2: i64,
    pub jac3: u64,
    pub rank3: u32,
    pub jac5: u64,
    pub rank5: u32,
    pub isotropic5: bool,
    pub five_divides: bool,
    pub val25: bool,
    pub mu5: bool,
    pub img_attempted: bool,
}

impl Model5Fp2 {
    pub fn kernel_ok(&self) -> bool {
        self.rank5 == 2 && self.isotropic5
    }
}

fn load_poly(p: u64, key: (i64, i64), want_isotropic: bool) -> FpPoly {
    let is_sq = squares_table(p);
    let cm = quintic_split_models(p);
    if let Some(poly) = cm.get(&key).and_then(|c| c.first.clone()) {
        if !want_isotropic {
            return poly;
        }
        let iso = isotropy_of(p, &poly, &is_sq);
        if iso.rank >= 2 && iso.isotropic {
            return poly;
        }
    }
    let models = isotropic_models_in_class(p, key);
    assert!(
        !models.is_empty(),
        "no rank-2 isotropic model in class p={p} {key:?}"
    );
    models.into_iter().next().unwrap()
}

fn split_traces(kind: &SplitKind) -> (i64, i64) {
    match *kind {
        SplitKind::Split { t1, t2 } => (t1, t2),
        other => panic!("named model is not Honda-Tate split: {other:?}"),
    }
}

fn measure(p: u64, key: (i64, i64), role: &'static str, poly: &FpPoly) -> Model5Fp2 {
    let is_sq = squares_table(p);
    let nu = census::nonsquare(p, &is_sq);
    let w = weil_of(p, poly, &is_sq, nu).expect("weil");
    assert_eq!((w.t, w.s), key);
    let (t1, t2) = split_traces(&w.kind);
    let jac_fp2 = jac_order_fp2(p, &w.kind).expect("split jac order");
    let f2 = Fp2::new(p, nu);
    let curve = embed_poly(f2, poly);
    let iso3 = isotropy_of(p, poly, &is_sq);
    eprintln!(
        "    enum Jac(F_p2) p={p} {:?} expected {jac_fp2}...",
        key
    );
    let j5 = jac5_fp2_of(f2, &curve);
    assert_eq!(j5.jac_enum, jac_fp2, "H-enum failed p={p} {key:?}");
    Model5Fp2 {
        p,
        key,
        role,
        weil_jac_fp: w.jac,
        jac_fp2,
        jac_enum: j5.jac_enum,
        t1,
        t2,
        jac3: iso3.jac3,
        rank3: iso3.rank,
        jac5: j5.jac5,
        rank5: j5.rank,
        isotropic5: j5.isotropic,
        five_divides: jac_fp2 % 5 == 0,
        val25: jac_fp2 % 25 == 0,
        mu5: mu5_in_fp2(p),
        img_attempted: false,
    }
}

pub fn scan_target() -> Model5Fp2 {
    let (p, t, s) = TARGET;
    let poly = load_poly(p, (t, s), true);
    measure(p, (t, s), "isotropic-target", &poly)
}

pub fn scan_control(p: u64, key: (i64, i64)) -> Model5Fp2 {
    let want_iso = matches!(key, (-3, 4) | (1, 6));
    let poly = load_poly(p, key, want_iso);
    let role = if want_iso {
        "isotropic-control"
    } else {
        "symplectic-control"
    };
    measure(p, key, role, &poly)
}

pub fn h_pos(g: &Model5Fp2) -> bool {
    g.five_divides && g.jac5 >= 5 && g.mu5
}

pub fn h_neg(controls: &[Model5Fp2]) -> bool {
    controls
        .iter()
        .filter(|g| !g.five_divides)
        .all(|g| g.jac5 == 1)
}

pub fn h_val25(g: &Model5Fp2) -> bool {
    g.val25
}

pub fn h_rank2(g: &Model5Fp2) -> bool {
    g.rank5 == 2 && g.jac5 == 25
}

pub fn h_iso(g: &Model5Fp2) -> bool {
    g.isotropic5
}

pub fn h_kernel(g: &Model5Fp2) -> bool {
    g.kernel_ok()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seed_pins() {
        assert_eq!(MASTER_SEED_HEX.len(), 64);
        assert_eq!(ARM_A_U64, 269_901_432_395_432_949);
        assert_eq!(ARM_B_U64, 2_746_549_988_970_349_383);
        assert_eq!(HOLDOUT_U64, 4_543_001_570_896_641_538);
        assert_eq!(TARGET, (11, 3, 4));
        assert!(mu5_in_fp2(11));
        assert!(!mu5_in_fp2(13));
    }

    #[test]
    fn honda_tate_fp2_order() {
        // p=11 (3,4): t1=6, t2=-3; #E1=108, #E2=135, product 14580.
        assert_eq!(ell_count_fp2(11, 6), 108);
        assert_eq!(ell_count_fp2(11, -3), 135);
        let kind = SplitKind::Split { t1: 6, t2: -3 };
        assert_eq!(jac_order_fp2(11, &kind), Some(14580));
        assert_eq!(14580 % 5, 0);
        assert_ne!(14580 % 25, 0);
        // holdout p=13 (5,26): t1=5, t2=0; product 33516, 5 does not divide.
        assert_eq!(ell_count_fp2(13, 5) * ell_count_fp2(13, 0), 33516);
        assert_ne!(33516 % 5, 0);
    }

    #[test]
    fn mul5_identity() {
        let f = Fp2::new(11, 2);
        let curve = embed_poly(f, &[1, 0, 0, 0, 0, 1]);
        assert!(cantor_mul5_fp2(f, &curve, &Div2::id()).is_id());
        let d = cantor_neg2(f, &Div2::id());
        assert!(d.is_id());
    }
}
