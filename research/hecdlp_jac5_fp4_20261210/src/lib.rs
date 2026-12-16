//! `#Jac(F_{p^4})` 5-valuation on `p=11` `(3,4)` from Weil traces.
//! `[pcc:unverified]`. Enumeration over `F_{p^4}` is out of bound.

use hecdlp_33_rank2_20261210::isotropy_of;
use hecdlp_bad_isogeny_class_20261209 as census;
use hecdlp_bad_isogeny_class_20261209::{squares_table, SplitKind};
use hecdlp_cosset_33_20261210::isotropic_models_in_class;
use hecdlp_jac5_fp2_20261210::jac_order_fp2;
use hecdlp_jac5_p11_20261210::TARGET;
use hecdlp_richelot_split_walk_20261209::{quintic_split_models, weil_of};

pub const STUDY: &str = "hecdlp_jac5_fp4_20261210";
pub const MASTER_SEED_HEX: &str =
    "644117f851433874daa2034229ed736ee84746a7d566b6d8d520bc6af8a10df4";
pub const ARM_A_U64: u64 = 16_974_961_350_732_385_182;
pub const ARM_B_U64: u64 = 15_169_110_271_722_214_738;
pub const HOLDOUT_U64: u64 = 258_973_152_543_537_529;

pub type FpPoly = Vec<u64>;

/// `a_0 = 2`, `a_1 = t`, `a_k = t a_{k-1} − p a_{k-2}`.
pub fn ell_trace_ak(p: i128, t: i128, k: u32) -> i128 {
    if k == 0 {
        return 2;
    }
    if k == 1 {
        return t;
    }
    let mut a0 = 2i128;
    let mut a1 = t;
    for _ in 2..=k {
        let next = t.checked_mul(a1).expect("trace overflow")
            - p.checked_mul(a0).expect("trace overflow");
        a0 = a1;
        a1 = next;
    }
    a1
}

pub fn pow_i128(base: u64, exp: u32) -> i128 {
    let mut r = 1i128;
    let b = base as i128;
    for _ in 0..exp {
        r = r.checked_mul(b).expect("p^k overflow");
    }
    r
}

/// `#E(F_{p^k}) = p^k + 1 − a_k`.
pub fn ell_count_fpk(p: u64, t: i64, k: u32) -> u64 {
    let p_i = p as i128;
    let t_i = t as i128;
    let q = pow_i128(p, k);
    let ak = ell_trace_ak(p_i, t_i, k);
    let n = q + 1 - ak;
    assert!(n > 0, "elliptic count over F_p^{k} is not positive");
    u64::try_from(n).expect("elliptic count does not fit u64")
}

pub fn jac_order_fpk(p: u64, t1: i64, t2: i64, k: u32) -> u64 {
    ell_count_fpk(p, t1, k)
        .checked_mul(ell_count_fpk(p, t2, k))
        .expect("Jac order overflow")
}

pub fn mu5_in_fpk(p: u64, k: u32) -> bool {
    (pow_i128(p, k) - 1) % 5 == 0
}

fn val5(n: u64) -> u32 {
    let mut v = 0u32;
    let mut m = n;
    while m % 5 == 0 {
        v += 1;
        m /= 5;
    }
    v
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

#[derive(Clone, Debug)]
pub struct Model5Fp4 {
    pub p: u64,
    pub key: (i64, i64),
    pub role: &'static str,
    pub weil_jac_fp: u64,
    pub jac_fp: u64,
    pub jac_fp2: u64,
    pub jac_fp2_ref: u64,
    pub jac_fp4: u64,
    pub t1: i64,
    pub t2: i64,
    pub e1_fp4: u64,
    pub e2_fp4: u64,
    pub val5_e1: u32,
    pub val5_e2: u32,
    pub val5_jac: u32,
    pub five_divides: bool,
    pub val25: bool,
    pub mu5: bool,
    pub rank5_bound: u32,
    pub img_attempted: bool,
}

impl Model5Fp4 {
    pub fn enum_ok(&self) -> bool {
        self.jac_fp == self.weil_jac_fp && self.jac_fp2 == self.jac_fp2_ref
    }

    pub fn rank_at_most_one(&self) -> bool {
        !self.val25
    }
}

fn measure(p: u64, key: (i64, i64), role: &'static str, poly: &FpPoly) -> Model5Fp4 {
    let is_sq = squares_table(p);
    let nu = census::nonsquare(p, &is_sq);
    let w = weil_of(p, poly, &is_sq, nu).expect("weil");
    assert_eq!((w.t, w.s), key);
    let (t1, t2) = split_traces(&w.kind);
    let jac_fp = jac_order_fpk(p, t1, t2, 1);
    let jac_fp2 = jac_order_fpk(p, t1, t2, 2);
    let jac_fp2_ref = jac_order_fp2(p, &w.kind).expect("split jac order F_p2");
    let e1_fp4 = ell_count_fpk(p, t1, 4);
    let e2_fp4 = ell_count_fpk(p, t2, 4);
    let jac_fp4 = e1_fp4
        .checked_mul(e2_fp4)
        .expect("Jac F_p4 overflow");
    let val5_e1 = val5(e1_fp4);
    let val5_e2 = val5(e2_fp4);
    let val5_jac = val5(jac_fp4);
    assert_eq!(val5_jac, val5_e1 + val5_e2);
    let val25 = jac_fp4 % 25 == 0;
    let five_divides = jac_fp4 % 5 == 0;
    let rank5_bound = if val25 {
        2
    } else if five_divides {
        1
    } else {
        0
    };
    Model5Fp4 {
        p,
        key,
        role,
        weil_jac_fp: w.jac,
        jac_fp,
        jac_fp2,
        jac_fp2_ref,
        jac_fp4,
        t1,
        t2,
        e1_fp4,
        e2_fp4,
        val5_e1,
        val5_e2,
        val5_jac,
        five_divides,
        val25,
        mu5: mu5_in_fpk(p, 4),
        rank5_bound,
        img_attempted: false,
    }
}

pub fn scan_target() -> Model5Fp4 {
    let (p, t, s) = TARGET;
    let poly = load_poly(p, (t, s), true);
    measure(p, (t, s), "isotropic-target", &poly)
}

pub fn scan_control(p: u64, key: (i64, i64)) -> Model5Fp4 {
    let want_iso = matches!(key, (-3, 4) | (1, 6));
    let poly = load_poly(p, key, want_iso);
    let role = if want_iso {
        "isotropic-control"
    } else {
        "symplectic-control"
    };
    measure(p, key, role, &poly)
}

pub fn h_enum(g: &Model5Fp4) -> bool {
    g.enum_ok()
}

pub fn h_pos(g: &Model5Fp4) -> bool {
    g.five_divides && g.mu5
}

pub fn h_neg(controls: &[Model5Fp4]) -> bool {
    // Group-order statement: every named control with 5 not dividing
    // #Jac(F_p4) is recorded as 5-free (rank bound 0). Vacuous for
    // controls where 5 does divide.
    controls.iter().filter(|g| !g.five_divides).all(|g| g.rank5_bound == 0)
}

pub fn h_val25(g: &Model5Fp4) -> bool {
    g.val25
}

/// Rank 2 is only possible if 25 divides. Enumeration is out of bound,
/// so this is never recorded true from a valuation alone.
pub fn h_rank2(g: &Model5Fp4) -> bool {
    let _necessary = g.val25;
    false
}

pub fn h_iso(g: &Model5Fp4) -> bool {
    g.rank_at_most_one()
}

pub fn h_kernel(g: &Model5Fp4) -> bool {
    h_rank2(g) && h_iso(g)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seed_pins() {
        assert_eq!(MASTER_SEED_HEX.len(), 64);
        assert_eq!(ARM_A_U64, 16_974_961_350_732_385_182);
        assert_eq!(ARM_B_U64, 15_169_110_271_722_214_738);
        assert_eq!(HOLDOUT_U64, 258_973_152_543_537_529);
        assert_eq!(TARGET, (11, 3, 4));
        assert!(mu5_in_fpk(11, 4));
        assert!(mu5_in_fpk(13, 4));
        assert!(!mu5_in_fpk(13, 1));
    }

    #[test]
    fn recurrence_matches_k1_k2() {
        assert_eq!(ell_count_fpk(11, 6, 1), 11 + 1 - 6);
        assert_eq!(ell_count_fpk(11, -3, 1), 15);
        assert_eq!(ell_count_fpk(11, 6, 2), hecdlp_jac5_fp2_20261210::ell_count_fp2(11, 6));
        assert_eq!(ell_count_fpk(11, -3, 2), hecdlp_jac5_fp2_20261210::ell_count_fp2(11, -3));
        assert_eq!(hecdlp_jac5_fp2_20261210::ell_count_fp2(11, 6), 108);
        assert_eq!(hecdlp_jac5_fp2_20261210::ell_count_fp2(11, -3), 135);
        let kind = SplitKind::Split { t1: 6, t2: -3 };
        assert_eq!(jac_order_fp2(11, &kind), Some(14580));
        assert_eq!(jac_order_fpk(11, 6, -3, 2), 14580);
        assert_eq!(jac_order_fpk(11, 6, -3, 1), 90);
    }

    #[test]
    fn target_fp4_five_valuation() {
        // a4(p=11,t=6)=-46, #E1=14688; a4(t=-3)=-73, #E2=14715.
        assert_eq!(ell_trace_ak(11, 6, 4), -46);
        assert_eq!(ell_trace_ak(11, -3, 4), -73);
        assert_eq!(ell_count_fpk(11, 6, 4), 14688);
        assert_eq!(ell_count_fpk(11, -3, 4), 14715);
        let n = jac_order_fpk(11, 6, -3, 4);
        assert_eq!(n, 14688 * 14715);
        assert_eq!(n % 5, 0);
        assert_ne!(n % 25, 0);
        assert_eq!(val5(n), 1);
        // holdout p=13 t1=5 t2=0: 5 does not divide #Jac(F_p4).
        let h = jac_order_fpk(13, 5, 0, 4);
        assert_ne!(h % 5, 0);
    }
}
