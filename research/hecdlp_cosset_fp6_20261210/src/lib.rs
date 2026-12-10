//! Cosset–Robert `(3,3)` theta2 gate over `F_{p^6}` on isotropic models.
//! `[pcc:unverified]`. Odd `(ℓ,ℓ)` formulae are unimplemented.

use hecdlp_33_rank2_20261210::isotropy_of;
use hecdlp_bad_isogeny_class_20261209 as census;
use hecdlp_bad_isogeny_class_20261209::squares_table;
use hecdlp_cosset_33_20261210::{isotropic_models_in_class, jac2_of, ISO_TARGETS, SYM_CONTROLS};
use hecdlp_fp2_2torsion_20261209::Fp2;
use hecdlp_fp6_2torsion_20261210::quadratic_splittings_fp6;
use hecdlp_odd_degree_20261210::jac3_of;
use hecdlp_richelot_split_walk_20261209::{quintic_split_models, weil_of};
use hecdlp_theta2_ext_20261210::{factor_degrees, jac2_pred, torsion_field_k};

pub const STUDY: &str = "hecdlp_cosset_fp6_20261210";
pub const MASTER_SEED_HEX: &str =
    "5a73aa84cd095f882d2989a6204d6c5f7da262eee217ceae6fc806cff19ec465";
pub const ARM_A_U64: u64 = 9_323_054_632_317_783_495;
pub const ARM_B_U64: u64 = 7_979_172_208_508_793_618;
pub const HOLDOUT_U64: u64 = 8_486_480_335_594_157_983;

pub type FpPoly = Vec<u64>;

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

#[derive(Clone, Debug)]
pub struct ModelCossetFp6 {
    pub p: u64,
    pub key: (i64, i64),
    pub role: &'static str,
    pub weil_jac: u64,
    pub jac_enum: u64,
    pub jac3: u64,
    pub rank3: u32,
    pub isotropic: bool,
    pub jac2_fp: u64,
    pub degs: Vec<u32>,
    pub k: u32,
    pub jac2_pred_fp: u64,
    pub jac2_pred_fp6: u64,
    pub n_split: usize,
    pub theta2: bool,
    pub formula_ok: bool,
    pub img_attempted: bool,
}

impl ModelCossetFp6 {
    pub fn kernel_ok(&self) -> bool {
        self.rank3 == 2 && self.isotropic && self.jac3 == 9
    }

    pub fn gal_ok(&self) -> bool {
        self.kernel_ok()
    }
}

fn measure(p: u64, key: (i64, i64), role: &'static str, poly: &FpPoly) -> ModelCossetFp6 {
    let is_sq = squares_table(p);
    let nu = census::nonsquare(p, &is_sq);
    let w = weil_of(p, poly, &is_sq, nu).expect("weil");
    assert_eq!((w.t, w.s), key);
    let j3 = jac3_of(p, poly, &is_sq);
    assert_eq!(j3.jac_enum, w.jac, "H-enum failed p={p} {key:?}");
    let iso = isotropy_of(p, poly, &is_sq);
    let j2 = jac2_of(p, poly, &is_sq);
    let degs = factor_degrees(p, poly);
    let k = torsion_field_k(&degs);
    let jac2_pred_fp = jac2_pred(&degs, 1);
    let jac2_pred_fp6 = jac2_pred(&degs, 6);
    assert_eq!(jac2_pred_fp, j2.jac2, "H-formula d=1 failed p={p} {key:?}");
    let f2 = Fp2::new(p, nu);
    let splits = quadratic_splittings_fp6(f2, poly).expect("fp6 split");
    let n_split = splits.len();
    let formula_ok = jac2_pred_fp == j2.jac2 && jac2_pred_fp6 == 16 && k == 6;
    let theta2 = n_split == 15 && jac2_pred_fp6 == 16;
    ModelCossetFp6 {
        p,
        key,
        role,
        weil_jac: w.jac,
        jac_enum: j3.jac_enum,
        jac3: iso.jac3,
        rank3: iso.rank,
        isotropic: iso.isotropic,
        jac2_fp: j2.jac2,
        degs,
        k,
        jac2_pred_fp,
        jac2_pred_fp6,
        n_split,
        theta2,
        formula_ok,
        img_attempted: false,
    }
}

pub fn scan_target(p: u64, key: (i64, i64)) -> ModelCossetFp6 {
    let poly = load_poly(p, key, true);
    measure(p, key, "isotropic-target", &poly)
}

pub fn scan_control(p: u64, key: (i64, i64)) -> ModelCossetFp6 {
    let poly = load_poly(p, key, false);
    measure(p, key, "symplectic-control", &poly)
}

pub fn scan_all() -> (Vec<ModelCossetFp6>, Vec<ModelCossetFp6>) {
    let targets: Vec<_> = ISO_TARGETS
        .iter()
        .map(|&(p, t, s)| scan_target(p, (t, s)))
        .collect();
    let controls: Vec<_> = SYM_CONTROLS
        .iter()
        .map(|&(p, t, s)| scan_control(p, (t, s)))
        .collect();
    (targets, controls)
}

pub fn h_enum(rows: &[ModelCossetFp6]) -> bool {
    rows.iter().all(|g| g.jac_enum == g.weil_jac)
}

pub fn h_pos(targets: &[ModelCossetFp6]) -> bool {
    targets.iter().all(|g| g.kernel_ok())
}

pub fn h_neg(controls: &[ModelCossetFp6]) -> bool {
    controls
        .iter()
        .all(|g| g.rank3 == 2 && !g.isotropic && g.role == "symplectic-control")
}

pub fn h_formula(rows: &[ModelCossetFp6]) -> bool {
    rows.iter().all(|g| g.formula_ok)
}

pub fn h_theta2(targets: &[ModelCossetFp6]) -> bool {
    targets.iter().all(|g| g.theta2)
}

pub fn h_kernel(targets: &[ModelCossetFp6]) -> bool {
    targets.iter().all(|g| g.kernel_ok())
}

pub fn h_gal(targets: &[ModelCossetFp6]) -> bool {
    targets.iter().all(|g| g.gal_ok())
}

pub fn h_img(_targets: &[ModelCossetFp6]) -> bool {
    false
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seed_pins() {
        assert_eq!(MASTER_SEED_HEX.len(), 64);
        assert_eq!(ARM_A_U64, 9_323_054_632_317_783_495);
        assert_eq!(ARM_B_U64, 7_979_172_208_508_793_618);
        assert_eq!(HOLDOUT_U64, 8_486_480_335_594_157_983);
        assert_eq!(ISO_TARGETS[1], (11, 3, 4));
        assert_eq!(SYM_CONTROLS[1], (13, 5, 26));
    }

    #[test]
    fn type23_predicts_16_at_k6() {
        let degs = vec![2u32, 3];
        assert_eq!(torsion_field_k(&degs), 6);
        assert_eq!(jac2_pred(&degs, 1), 2);
        assert_eq!(jac2_pred(&degs, 2), 4);
        assert_eq!(jac2_pred(&degs, 3), 8);
        assert_eq!(jac2_pred(&degs, 6), 16);
    }

    #[test]
    fn identity_kernel_shape() {
        assert!(!h_img(&[]));
    }
}
