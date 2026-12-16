//! Cosset–Robert `(3,3)` theta-structure gate on isotropic `Jac[3]` models.
//! `[pcc:unverified]`.

use hecdlp_33_rank2_20261210::{isotropy_of, mu3_in_fp};
use hecdlp_bad_isogeny_class_20261209 as census;
use hecdlp_bad_isogeny_class_20261209::{is_squarefree, quintic_poly, squares_table};
use hecdlp_odd_degree_20261210::{cantor_add, jac3_of, reduced_divisors, Div};
use hecdlp_richelot_split_walk_20261209::{quintic_split_models, weil_of};

pub const STUDY: &str = "hecdlp_cosset_33_20261210";
pub const MASTER_SEED_HEX: &str =
    "58d6e8b5b63176ce22a74ab833433907f1af019e7567fa28d6b0417e311849ce";
pub const ARM_A_U64: u64 = 10_341_271_366_089_942_555;
pub const ARM_B_U64: u64 = 15_404_564_156_358_577_111;
pub const HOLDOUT_U64: u64 = 2_094_445_192_959_697_302;

pub const ISO_TARGETS: [(u64, i64, i64); 3] = [(11, -3, 4), (11, 3, 4), (13, 1, 6)];
pub const SYM_CONTROLS: [(u64, i64, i64); 2] = [(13, -1, 14), (13, 5, 26)];

pub type Poly = Vec<u64>;

pub fn cantor_mul2(p: u64, f: &[u64], d: &Div) -> Div {
    cantor_add(p, f, d, d)
}

#[derive(Clone, Debug)]
pub struct Jac2 {
    pub jac2: u64,
    pub rank: u32,
}

pub fn jac2_of(p: u64, f: &[u64], is_sq: &[bool]) -> Jac2 {
    let n2 = reduced_divisors(p, f, is_sq)
        .into_iter()
        .filter(|d| cantor_mul2(p, f, d).is_id())
        .count() as u64;
    let rank = match n2 {
        1 => 0,
        2 => 1,
        4 => 2,
        8 => 3,
        16 => 4,
        other => panic!("Jac[2] count {other} is not a power of 2"),
    };
    Jac2 { jac2: n2, rank }
}

#[derive(Clone, Debug)]
pub struct ModelGate {
    pub p: u64,
    pub key: (i64, i64),
    pub role: &'static str,
    pub weil_jac: u64,
    pub jac_enum: u64,
    pub jac3: u64,
    pub rank3: u32,
    pub isotropic: bool,
    pub jac2: u64,
    pub rank2: u32,
    pub theta2: bool,
    pub img_attempted: bool,
    pub img_product: bool,
}

impl ModelGate {
    pub fn kernel_ok(&self) -> bool {
        self.rank3 == 2 && self.isotropic
    }
}

fn measure(
    p: u64,
    f: &[u64],
    is_sq: &[bool],
    w_jac: u64,
    key: (i64, i64),
    role: &'static str,
) -> ModelGate {
    let j3 = jac3_of(p, f, is_sq);
    assert_eq!(j3.jac_enum, w_jac, "H-enum failed");
    let iso = isotropy_of(p, f, is_sq);
    assert_eq!(iso.jac3, j3.jac3);
    let j2 = jac2_of(p, f, is_sq);
    let theta2 = j2.jac2 == 16;
    ModelGate {
        p,
        key,
        role,
        weil_jac: w_jac,
        jac_enum: j3.jac_enum,
        jac3: iso.jac3,
        rank3: iso.rank,
        isotropic: iso.isotropic,
        jac2: j2.jac2,
        rank2: j2.rank,
        theta2,
        img_attempted: false,
        img_product: false,
    }
}

/// Lex-ordered rank-2 isotropic odd quintics in Honda–Tate class `key`.
pub fn isotropic_models_in_class(p: u64, key: (i64, i64)) -> Vec<Poly> {
    let is_sq = squares_table(p);
    let nu = census::nonsquare(p, &is_sq);
    let mut found = Vec::new();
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
                        if (w.t, w.s) != key {
                            continue;
                        }
                        let iso = isotropy_of(p, &poly, &is_sq);
                        if iso.rank >= 2 && iso.isotropic {
                            found.push(poly);
                        }
                    }
                }
            }
        }
    }
    found.sort();
    found
}

pub fn scan_target(p: u64, key: (i64, i64), use_last: bool) -> ModelGate {
    let is_sq = squares_table(p);
    let nu = census::nonsquare(p, &is_sq);
    let cm = quintic_split_models(p);
    if let Some(poly) = cm.get(&key).and_then(|c| {
        if use_last {
            c.last.clone()
        } else {
            c.first.clone()
        }
    }) {
        let iso = isotropy_of(p, &poly, &is_sq);
        if iso.rank >= 2 && iso.isotropic {
            let w = weil_of(p, &poly, &is_sq, nu).expect("weil");
            return measure(p, &poly, &is_sq, w.jac, key, "isotropic");
        }
    }
    let models = isotropic_models_in_class(p, key);
    assert!(
        !models.is_empty(),
        "no rank-2 isotropic model in class p={p} {key:?}"
    );
    let poly = if use_last {
        models.last().unwrap()
    } else {
        models.first().unwrap()
    };
    let w = weil_of(p, poly, &is_sq, nu).expect("weil");
    measure(p, poly, &is_sq, w.jac, key, "isotropic")
}

pub fn scan_control(p: u64, key: (i64, i64)) -> ModelGate {
    let is_sq = squares_table(p);
    let nu = census::nonsquare(p, &is_sq);
    let cm = quintic_split_models(p);
    let poly = cm
        .get(&key)
        .and_then(|c| c.first.as_ref())
        .expect("control");
    let w = weil_of(p, poly, &is_sq, nu).expect("weil");
    measure(p, poly, &is_sq, w.jac, key, "symplectic-control")
}

pub fn h_pos() -> bool {
    let g = scan_target(11, (-3, 4), false);
    g.kernel_ok() && g.jac3 == 9 && g.gal_forced_ok()
}

impl ModelGate {
    pub fn gal_forced_ok(&self) -> bool {
        !mu3_in_fp(self.p) || self.isotropic
    }
}

pub fn h_neg_symplectic() -> bool {
    SYM_CONTROLS.iter().all(|&(p, t, s)| {
        let g = scan_control(p, (t, s));
        g.rank3 == 2 && !g.isotropic && g.role == "symplectic-control"
    })
}

pub fn h_theta2_all(targets: &[ModelGate]) -> bool {
    targets.iter().all(|g| g.theta2)
}

pub fn h_kernel_all(targets: &[ModelGate]) -> bool {
    targets.iter().all(|g| g.kernel_ok())
}

pub fn h_img_all(targets: &[ModelGate]) -> bool {
    let attempted: Vec<_> = targets.iter().filter(|g| g.img_attempted).collect();
    attempted.is_empty() || attempted.iter().all(|g| g.img_product)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seed_pins() {
        assert_eq!(MASTER_SEED_HEX.len(), 64);
        assert_eq!(ARM_A_U64, 10_341_271_366_089_942_555);
        assert_eq!(ARM_B_U64, 15_404_564_156_358_577_111);
        assert_eq!(HOLDOUT_U64, 2_094_445_192_959_697_302);
        assert_eq!(ISO_TARGETS[0], (11, -3, 4));
        assert_eq!(SYM_CONTROLS[1], (13, 5, 26));
    }

    #[test]
    fn h_pos_p11_kernel() {
        assert!(h_pos());
    }

    #[test]
    fn jac2_identity_only_at_least() {
        let p = 5u64;
        let is_sq = squares_table(p);
        let nu = census::nonsquare(p, &is_sq);
        let models = quintic_split_models(p);
        let poly = models
            .values()
            .find_map(|c| c.first.clone())
            .expect("model");
        let w = weil_of(p, &poly, &is_sq, nu).unwrap();
        assert_eq!(jac3_of(p, &poly, &is_sq).jac_enum, w.jac);
        let j2 = jac2_of(p, &poly, &is_sq);
        assert!(j2.jac2 >= 1);
        assert!(j2.jac2 <= 16);
    }
}
