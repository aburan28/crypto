//! `Jac[5](F_p)` rank and Weil isotropy on `p=11` `(3,4)`.
//! `[pcc:unverified]`.
//!
//! Scope expansion: uses `hecdlp_33_rank2_20261210::miller_line`.

use hecdlp_33_rank2_20261210::{isotropy_of, miller_line};
use hecdlp_bad_isogeny_class_20261209 as census;
use hecdlp_bad_isogeny_class_20261209::squares_table;
use hecdlp_cosset_33_20261210::isotropic_models_in_class;
use hecdlp_odd_degree_20261210::{cantor_add, cantor_neg, jac3_of, reduced_divisors, Div};
use hecdlp_richelot_split_walk_20261209::{quintic_split_models, weil_of};

pub const STUDY: &str = "hecdlp_jac5_p11_20261210";
pub const MASTER_SEED_HEX: &str =
    "74eb4d5976334c6d45558912f4a905a6d27173fe482407a74d1c866e31151b13";
pub const ARM_A_U64: u64 = 2_633_603_447_627_037_364;
pub const ARM_B_U64: u64 = 3_606_132_032_557_203_620;
pub const HOLDOUT_U64: u64 = 14_041_613_444_999_376_840;
pub const TARGET: (u64, i64, i64) = (11, 3, 4);
pub const NEG_CONTROLS: [(u64, i64, i64); 4] = [(11, -3, 4), (13, 1, 6), (13, -1, 14), (13, 5, 26)];

pub type Poly = Vec<u64>;

fn mul(p: u64, a: u64, b: u64) -> u64 {
    a * b % p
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

pub fn cantor_mul5(p: u64, f: &[u64], d: &Div) -> Div {
    let d2 = cantor_add(p, f, d, d);
    let d4 = cantor_add(p, f, &d2, &d2);
    cantor_add(p, f, &d4, d)
}

pub fn mu5_in_fp(p: u64) -> bool {
    (p - 1) % 5 == 0
}

/// Miller `f_{5,D}(E)` in `F_p`, before the Tate exponent.
pub fn miller_f5(p: u64, f: &[u64], d: &Div, e: &Div) -> Option<u64> {
    if d.is_id() || e.is_id() {
        return Some(1);
    }
    if d == e || *e == cantor_neg(p, d) {
        return Some(1);
    }
    let d2 = cantor_add(p, f, d, d);
    let d4 = cantor_add(p, f, &d2, &d2);
    let l1 = miller_line(p, f, d, d, e)?;
    let l2 = miller_line(p, f, &d2, &d2, e)?;
    let l3 = miller_line(p, f, &d4, d, e)?;
    Some(mul(p, mul(p, mul(p, l1, l1), l2), l3))
}

pub fn tate5(p: u64, f: &[u64], d: &Div, e: &Div) -> Option<u64> {
    let raw = miller_f5(p, f, d, e)?;
    if mu5_in_fp(p) {
        Some(pw(p, raw, (p - 1) / 5))
    } else {
        Some(raw)
    }
}

pub fn weil5(p: u64, f: &[u64], d: &Div, e: &Div) -> Option<u64> {
    let a = tate5(p, f, d, e)?;
    let b = tate5(p, f, e, d)?;
    Some(mul(p, a, inv(p, b)))
}

pub fn jac5_points(p: u64, f: &[u64], is_sq: &[bool]) -> Vec<Div> {
    reduced_divisors(p, f, is_sq)
        .into_iter()
        .filter(|d| cantor_mul5(p, f, d).is_id())
        .collect()
}

fn is_f5_multiple(p: u64, f: &[u64], a: &Div, b: &Div) -> bool {
    let mut s = Div::id();
    for _ in 0..5 {
        if s == *b {
            return true;
        }
        s = cantor_add(p, f, &s, a);
    }
    false
}

pub fn independent_pairs5(p: u64, f: &[u64], pts: &[Div]) -> Vec<(Div, Div)> {
    let nz: Vec<&Div> = pts.iter().filter(|d| !d.is_id()).collect();
    let mut out = Vec::new();
    for (i, a) in nz.iter().enumerate() {
        for b in nz.iter().skip(i + 1) {
            if !is_f5_multiple(p, f, a, b) {
                out.push(((*a).clone(), (*b).clone()));
            }
        }
    }
    out
}

#[derive(Clone, Debug)]
pub struct Jac5 {
    pub jac5: u64,
    pub rank: u32,
    pub defined_pairs: u64,
    pub non_one_pairs: u64,
    pub sample: u64,
    pub isotropic: bool,
}

pub fn jac5_of(p: u64, f: &[u64], is_sq: &[bool]) -> Jac5 {
    let pts = jac5_points(p, f, is_sq);
    let n = pts.len() as u64;
    let rank = match n {
        1 => 0,
        5 => 1,
        25 => 2,
        125 => 3,
        625 => 4,
        other => panic!("Jac[5] count {other} is not a power of 5"),
    };
    if rank <= 1 {
        return Jac5 {
            jac5: n,
            rank,
            defined_pairs: 0,
            non_one_pairs: 0,
            sample: 1,
            isotropic: true,
        };
    }
    let pairs = independent_pairs5(p, f, &pts);
    let mut defined = 0u64;
    let mut non_one = 0u64;
    let mut sample = 1u64;
    for (a, b) in &pairs {
        if let Some(e) = weil5(p, f, a, b) {
            defined += 1;
            sample = e;
            if e != 1 {
                non_one += 1;
            }
        }
    }
    if defined == 0 {
        panic!("rank {rank} Jac[5] had no defined independent Weil pair");
    }
    Jac5 {
        jac5: n,
        rank,
        defined_pairs: defined,
        non_one_pairs: non_one,
        sample,
        isotropic: non_one == 0,
    }
}

#[derive(Clone, Debug)]
pub struct Model5 {
    pub p: u64,
    pub key: (i64, i64),
    pub role: &'static str,
    pub weil_jac: u64,
    pub jac_enum: u64,
    pub jac3: u64,
    pub rank3: u32,
    pub iso3: bool,
    pub jac5: u64,
    pub rank5: u32,
    pub isotropic5: bool,
    pub five_divides: bool,
    pub mu5: bool,
    pub img_attempted: bool,
}

impl Model5 {
    pub fn kernel_ok(&self) -> bool {
        self.rank5 == 2 && self.isotropic5
    }
}

fn load_poly(p: u64, key: (i64, i64), want_isotropic: bool) -> Poly {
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

fn measure(p: u64, key: (i64, i64), role: &'static str, poly: &Poly) -> Model5 {
    let is_sq = squares_table(p);
    let nu = census::nonsquare(p, &is_sq);
    let w = weil_of(p, poly, &is_sq, nu).expect("weil");
    assert_eq!((w.t, w.s), key);
    let j3 = jac3_of(p, poly, &is_sq);
    assert_eq!(j3.jac_enum, w.jac, "H-enum failed");
    let iso3 = isotropy_of(p, poly, &is_sq);
    let j5 = jac5_of(p, poly, &is_sq);
    Model5 {
        p,
        key,
        role,
        weil_jac: w.jac,
        jac_enum: j3.jac_enum,
        jac3: iso3.jac3,
        rank3: iso3.rank,
        iso3: iso3.isotropic,
        jac5: j5.jac5,
        rank5: j5.rank,
        isotropic5: j5.isotropic,
        five_divides: w.jac % 5 == 0,
        mu5: mu5_in_fp(p),
        img_attempted: false,
    }
}

pub fn scan_target() -> Model5 {
    let (p, t, s) = TARGET;
    let poly = load_poly(p, (t, s), true);
    measure(p, (t, s), "isotropic-target", &poly)
}

pub fn scan_control(p: u64, key: (i64, i64)) -> Model5 {
    let want_iso = matches!(key, (-3, 4) | (1, 6));
    let poly = load_poly(p, key, want_iso);
    let role = if want_iso {
        "isotropic-control"
    } else {
        "symplectic-control"
    };
    measure(p, key, role, &poly)
}

pub fn h_pos() -> bool {
    let g = scan_target();
    g.five_divides && g.jac5 >= 5 && g.mu5
}

pub fn h_neg() -> bool {
    NEG_CONTROLS.iter().all(|&(p, t, s)| {
        let g = scan_control(p, (t, s));
        !g.five_divides && g.jac5 == 1
    })
}

pub fn h_rank2(g: &Model5) -> bool {
    g.rank5 == 2 && g.jac5 == 25
}

pub fn h_iso(g: &Model5) -> bool {
    g.isotropic5
}

pub fn h_kernel(g: &Model5) -> bool {
    g.kernel_ok()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seed_pins() {
        assert_eq!(MASTER_SEED_HEX.len(), 64);
        assert_eq!(ARM_A_U64, 2_633_603_447_627_037_364);
        assert_eq!(ARM_B_U64, 3_606_132_032_557_203_620);
        assert_eq!(HOLDOUT_U64, 14_041_613_444_999_376_840);
        assert_eq!(TARGET, (11, 3, 4));
        assert!(mu5_in_fp(11));
        assert!(!mu5_in_fp(13));
    }

    #[test]
    fn mul5_identity() {
        assert!(cantor_mul5(11, &[1, 0, 0, 0, 0, 1], &Div::id()).is_id());
    }

    #[test]
    fn h_neg_no_five() {
        assert!(h_neg());
    }
}
