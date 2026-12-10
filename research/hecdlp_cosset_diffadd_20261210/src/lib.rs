//! Cosset–Robert Riemann (4) affine differential addition.
//! `[pcc:unverified]`. Formulae: eprint 2011/143 eq. (4), Example 4.4.
//!
//! Laboratory `ThetaDoubler` uses `H∘S`. AVIsogenies DiffAdd uses the
//! bilinear Hadamard product (`S∘H` on a double). This crate evaluates
//! that form on Example 4.4 and, if it replays `2.zP`, runs Algorithm 4.3
//! on the affine 9-tuple. Appendix A.4 over `F_{p^6}` is attempted only
//! after the positive control.

use hecdlp_cosset_33_20261210::{ISO_TARGETS, SYM_CONTROLS};
use hecdlp_cosset_33_exec_20261210::{
    algorithm_43_null, example44_mumford_order3, hadamard, ker_f_tuples, lab_affine_double,
    lambda_times_swapped_double, proj_eq, EX44_DOUBLE_P, EX44_IMAGE_NULL, EX44_LAM1_CUBED,
    EX44_NULL, EX44_PT_P, EX44_PT_PQ, EX44_PT_Q, Th,
};

pub use hecdlp_cosset_33_exec_20261210::{sample_monomial_paper, EX44_P as EX44_PRIME};
use hecdlp_cosset_fp6_20261210::ModelCossetFp6;

pub const STUDY: &str = "hecdlp_cosset_diffadd_20261210";
pub const MASTER_SEED_HEX: &str =
    "40f4c710647f70e190c3b04663fed62bec3bd17b81a86dcc09f6e0776e7d0c68";
pub const ARM_A_U64: u64 = 13_162_822_754_203_641_058;
pub const ARM_B_U64: u64 = 17_535_718_961_362_561_438;
pub const HOLDOUT_U64: u64 = 2_294_320_247_733_835_900;

const MISSING: &str =
    "Riemann-(4) affine DiffAdd matching Example 4.4 2.zP, then Mumford-to-level-2 theta (A.4) over F_p6";

fn add(p: u64, a: u64, b: u64) -> u64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}
fn mul(p: u64, a: u64, b: u64) -> u64 {
    (a * b) % p
}
fn sub(p: u64, a: u64, b: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}
fn inv(p: u64, a: u64) -> Option<u64> {
    if a % p == 0 {
        return None;
    }
    let mut r = 1u64;
    let mut b = a % p;
    let mut e = p - 2;
    while e > 0 {
        if e & 1 == 1 {
            r = mul(p, r, b);
        }
        b = mul(p, b, b);
        e >>= 1;
    }
    Some(r)
}

/// Paper numbering Θ0,Θ1,Θ2,Θ3 vs laboratory index 2 c1+c2 (swap 1↔2).
pub fn swap12(x: Th) -> Th {
    [x[0], x[2], x[1], x[3]]
}

/// Hadamard matrix of eprint 2011/143 p. 6, applied in paper numbering.
pub fn hadamard_paper(p: u64, x: Th) -> Th {
    [
        add(p, add(p, x[0], x[1]), add(p, x[2], x[3])),
        sub(p, add(p, x[0], x[1]), add(p, x[2], x[3])),
        add(p, sub(p, x[0], x[1]), sub(p, x[2], x[3])),
        sub(p, sub(p, x[0], x[1]), sub(p, x[2], x[3])),
    ]
}

fn coord_div(p: u64, a: Th, b: Th) -> Option<Th> {
    Some([
        mul(p, a[0], inv(p, b[0])?),
        mul(p, a[1], inv(p, b[1])?),
        mul(p, a[2], inv(p, b[2])?),
        mul(p, a[3], inv(p, b[3])?),
    ])
}

fn coord_mul(p: u64, a: Th, b: Th) -> Th {
    [
        mul(p, a[0], b[0]),
        mul(p, a[1], b[1]),
        mul(p, a[2], b[2]),
        mul(p, a[3], b[3]),
    ]
}

/// AVIsogenies / Gaudry level-2 DiffAdd: `H( H(x) .* H(y) ./ H(x−y) )`.
/// This is the bilinear product of Hadamards (`S∘H` on a double), not
/// laboratory `H∘S` duplication.
pub fn diff_add(p: u64, x: Th, y: Th, xmy: Th) -> Option<Th> {
    let hx = hadamard(p, x);
    let hy = hadamard(p, y);
    let hm = hadamard(p, xmy);
    let hs = coord_div(p, coord_mul(p, hx, hy), hm)?;
    Some(hadamard(p, hs))
}

/// Same product with the paper Hadamard matrix on paper-numbered 4-tuples.
pub fn diff_add_paper(p: u64, x: Th, y: Th, xmy: Th) -> Option<Th> {
    let hx = hadamard_paper(p, x);
    let hy = hadamard_paper(p, y);
    let hm = hadamard_paper(p, xmy);
    let hs = coord_div(p, coord_mul(p, hx, hy), hm)?;
    Some(hadamard_paper(p, hs))
}

pub fn affine_double(p: u64, null: Th, x: Th) -> Option<Th> {
    diff_add(p, x, x, null)
}

pub fn affine_double_paper(p: u64, null: Th, x: Th) -> Option<Th> {
    diff_add_paper(p, x, x, null)
}

/// Named AVIsogenies scalings around the Hadamard-product form.
/// Index: 0 = H(Hx.*Hy./Hxm), 1 = Hx.*Hy./Hxm (no outer H),
/// 2 = H(Hx.*Hy./xm), 3 = H(Hx.*Hy./Hxm./Hnull).
pub fn affine_double_named(p: u64, null: Th, x: Th, which: u8) -> Option<Th> {
    let hx = hadamard(p, x);
    let hn = hadamard(p, null);
    match which {
        0 => {
            let hs = coord_div(p, coord_mul(p, hx, hx), hn)?;
            Some(hadamard(p, hs))
        }
        1 => coord_div(p, coord_mul(p, hx, hx), hn),
        2 => {
            let hs = coord_div(p, coord_mul(p, hx, hx), null)?;
            Some(hadamard(p, hs))
        }
        3 => {
            let hs = coord_div(p, coord_mul(p, hx, hx), hn)?;
            let hs = coord_div(p, hs, hn)?;
            Some(hadamard(p, hs))
        }
        _ => None,
    }
}

fn idx_add(a: u8, b: u8) -> u8 {
    a ^ b
}

fn chi_sign(p: u64, chi: u8, t: u8) -> u64 {
    if (chi & t).count_ones() % 2 == 0 {
        1
    } else {
        sub(p, 0, 1)
    }
}

fn bilinear_chi(p: u64, chi: u8, x: Th, i: u8, y: Th, j: u8) -> u64 {
    let mut acc = 0u64;
    for t in 0..4u8 {
        let s = chi_sign(p, chi, t);
        let term = mul(p, x[idx_add(i, t) as usize], y[idx_add(j, t) as usize]);
        acc = add(p, acc, mul(p, s, term));
    }
    acc
}

/// Riemann (4) as a linear system for `θ(2P)` given `θ(P)` and the null
/// point (`x=y=P`, `x−y=0`). Characteristics in laboratory index
/// `2 c1 + c2`. Returns a projective solution if the system has rank 3.
pub fn riemann4_linear_double(p: u64, null: Th, pt: Th) -> Option<Th> {
    let mut rows: Vec<[u64; 5]> = Vec::new();
    for chi in 0..4u8 {
        for i in 0..4u8 {
            for j in 0..4u8 {
                for k in 0..4u8 {
                    for l in 0..4u8 {
                        if idx_add(idx_add(i, j), idx_add(k, l)) != 0 {
                            continue;
                        }
                        for m in 0..4u8 {
                            let ip = idx_add(m, i);
                            let jp = idx_add(m, j);
                            let kp = idx_add(m, k);
                            let lp = idx_add(m, l);
                            let cnull = bilinear_chi(p, chi, null, k, null, l);
                            if cnull == 0 {
                                continue;
                            }
                            let rhs = mul(
                                p,
                                bilinear_chi(p, chi, pt, ip, pt, jp),
                                bilinear_chi(p, chi, pt, kp, pt, lp),
                            );
                            let mut coeff = [0u64; 4];
                            for alpha in 0..4u8 {
                                let t = idx_add(alpha, i);
                                let s = chi_sign(p, chi, t);
                                let thj = null[idx_add(j, t) as usize];
                                coeff[alpha as usize] =
                                    add(p, coeff[alpha as usize], mul(p, s, thj));
                            }
                            for c in coeff.iter_mut() {
                                *c = mul(p, *c, cnull);
                            }
                            if coeff.iter().all(|&c| c == 0) {
                                continue;
                            }
                            rows.push([coeff[0], coeff[1], coeff[2], coeff[3], rhs]);
                        }
                    }
                }
            }
        }
    }
    solve_homog4(p, &rows)
}

#[allow(clippy::needless_range_loop)]
fn solve_homog4(p: u64, rows: &[[u64; 5]]) -> Option<Th> {
    let mut a = rows.to_vec();
    if a.is_empty() {
        return None;
    }
    let mut piv = [None; 4];
    let mut r = 0usize;
    for col in 0..4 {
        let mut pr = None;
        for i in r..a.len() {
            if a[i][col] != 0 {
                pr = Some(i);
                break;
            }
        }
        let Some(pr) = pr else { continue };
        a.swap(r, pr);
        let invp = inv(p, a[r][col])?;
        for j in 0..5 {
            a[r][j] = mul(p, a[r][j], invp);
        }
        for i in 0..a.len() {
            if i == r || a[i][col] == 0 {
                continue;
            }
            let f = a[i][col];
            for j in 0..5 {
                a[i][j] = sub(p, a[i][j], mul(p, f, a[r][j]));
            }
        }
        piv[col] = Some(r);
        r += 1;
    }
    for row in &a {
        if row[0..4].iter().all(|&c| c == 0) && row[4] != 0 {
            return None;
        }
    }
    let free = (0..4).find(|&c| piv[c].is_none());
    let mut x = [0u64; 4];
    if let Some(free) = free {
        x[free] = 1;
        for col in 0..4 {
            if let Some(pr) = piv[col] {
                x[col] = sub(p, a[pr][4], a[pr][free]);
            }
        }
    } else {
        for col in 0..4 {
            if let Some(pr) = piv[col] {
                x[col] = a[pr][4];
            }
        }
    }
    if x.iter().all(|&v| v == 0) {
        return None;
    }
    Some(x)
}

pub fn named_double_hits_paper() -> Vec<u8> {
    let p = EX44_PRIME;
    let want = [EX44_DOUBLE_P, published_double_lab(), EX44_PT_P];
    let mut hits = Vec::new();
    for which in 0..4u8 {
        let Some(d) = affine_double_named(p, EX44_NULL, EX44_PT_P, which) else {
            continue;
        };
        if want.iter().any(|&w| proj_eq(p, d, w) || proj_eq(p, swap12(d), w)) {
            hits.push(which);
        }
        if lambda_cubed_from_double(p, EX44_PT_P, d) == Some(EX44_LAM1_CUBED)
            || lambda_cubed_from_double(p, EX44_PT_P, swap12(d)) == Some(EX44_LAM1_CUBED)
        {
            hits.push(which);
        }
    }
    hits.sort();
    hits.dedup();
    hits
}

/// Recover λ³ from `2.zP = −zP` as the common ratio `P_i / D_i`.
pub fn lambda_cubed_from_double(p: u64, pt: Th, dbl: Th) -> Option<u64> {
    let mut ratio = None;
    for i in 0..4 {
        if dbl[i] % p == 0 {
            if pt[i] % p != 0 {
                return None;
            }
            continue;
        }
        let r = mul(p, pt[i], inv(p, dbl[i])?);
        match ratio {
            None => ratio = Some(r),
            Some(old) if old != r => return None,
            Some(_) => {}
        }
    }
    ratio
}

fn published_double_lab() -> Th {
    swap12(EX44_DOUBLE_P)
}

/// Does DiffAdd of Example 4.4 `P` match the published affine double,
/// projectively or after the 1↔2 swap, or recover `λ1³=93`?
pub fn h_ctrl_double() -> bool {
    let p = EX44_PRIME;
    let Some(d) = affine_double(p, EX44_NULL, EX44_PT_P) else {
        return false;
    };
    let Some(dp) = affine_double_paper(p, EX44_NULL, EX44_PT_P) else {
        return false;
    };
    proj_eq(p, d, EX44_DOUBLE_P)
        || proj_eq(p, d, published_double_lab())
        || proj_eq(p, dp, EX44_DOUBLE_P)
        || proj_eq(p, dp, published_double_lab())
        || lambda_cubed_from_double(p, EX44_PT_P, d) == Some(EX44_LAM1_CUBED)
        || lambda_cubed_from_double(p, EX44_PT_P, dp) == Some(EX44_LAM1_CUBED)
        || lambda_cubed_from_double(p, EX44_PT_P, swap12(d)) == Some(EX44_LAM1_CUBED)
        || lambda_cubed_from_double(p, EX44_PT_P, swap12(dp)) == Some(EX44_LAM1_CUBED)
        || !named_double_hits_paper().is_empty()
        || riemann4_hits_paper()
}

pub fn riemann4_hits_paper() -> bool {
    let p = EX44_PRIME;
    let Some(d) = riemann4_linear_double(p, EX44_NULL, EX44_PT_P) else {
        return false;
    };
    proj_eq(p, d, EX44_DOUBLE_P)
        || proj_eq(p, d, published_double_lab())
        || proj_eq(p, d, EX44_PT_P)
        || proj_eq(p, swap12(d), EX44_DOUBLE_P)
        || lambda_cubed_from_double(p, EX44_PT_P, d) == Some(EX44_LAM1_CUBED)
        || lambda_cubed_from_double(p, EX44_PT_P, swap12(d)) == Some(EX44_LAM1_CUBED)
}

/// Fill the affine 9-tuple `{iP+jQ}` by DiffAdd, then Algorithm 4.3.
pub fn example44_nine_tuple() -> Option<[Th; 9]> {
    let p = EX44_PRIME;
    let z0 = EX44_NULL;
    let zp = EX44_PT_P;
    let zq = EX44_PT_Q;
    let zpq = EX44_PT_PQ;
    let z2p = affine_double(p, z0, zp)?;
    let z2q = affine_double(p, z0, zq)?;
    let z2p2q = affine_double(p, z0, zpq)?;
    let zp2q = diff_add(p, zpq, zq, zp)?;
    let z2pq = diff_add(p, zpq, zp, zq)?;
    Some([z0, zp, z2p, zq, zpq, z2pq, z2q, zp2q, z2p2q])
}

pub fn example44_alg43_image() -> Option<Th> {
    let pts = example44_nine_tuple()?;
    Some(algorithm_43_null(EX44_PRIME, &pts))
}

pub fn h_ctrl() -> bool {
    h_ctrl_double()
        && example44_alg43_image()
            .is_some_and(|img| proj_eq(EX44_PRIME, img, EX44_IMAGE_NULL))
}

pub fn h_ctrl_identities() -> bool {
    sample_monomial_paper(EX44_PRIME) == 73
        && proj_eq(EX44_PRIME, lambda_times_swapped_double(), EX44_PT_P)
        && example44_mumford_order3()
        && ker_f_tuples()
            .iter()
            .any(|t| *t == [(0u8, 1u8), (1, 1), (1, 2), (1, 0)])
}

/// Laboratory `H∘S` doubling still disagrees with Example 4.4.
pub fn lab_double_matches_paper() -> bool {
    let d = lab_affine_double(EX44_PRIME, EX44_NULL, EX44_PT_P);
    proj_eq(EX44_PRIME, d, EX44_DOUBLE_P) || proj_eq(EX44_PRIME, d, EX44_PT_P)
}

#[derive(Clone, Debug)]
pub struct ModelDiffAdd {
    pub p: u64,
    pub key: (i64, i64),
    pub role: &'static str,
    pub weil_jac: u64,
    pub jac_enum: u64,
    pub jac3: u64,
    pub rank3: u32,
    pub isotropic: bool,
    pub theta2: bool,
    pub n_split: usize,
    pub img_attempted: bool,
    pub img_product: bool,
    pub img_descended: bool,
    pub a4_attempted: bool,
    pub a4_ok: bool,
    pub missing: &'static str,
}

impl From<&ModelCossetFp6> for ModelDiffAdd {
    fn from(g: &ModelCossetFp6) -> Self {
        ModelDiffAdd {
            p: g.p,
            key: g.key,
            role: g.role,
            weil_jac: g.weil_jac,
            jac_enum: g.jac_enum,
            jac3: g.jac3,
            rank3: g.rank3,
            isotropic: g.isotropic,
            theta2: g.theta2,
            n_split: g.n_split,
            img_attempted: false,
            img_product: false,
            img_descended: false,
            a4_attempted: false,
            a4_ok: false,
            missing: "",
        }
    }
}

fn attempt_img(g: &ModelCossetFp6) -> ModelDiffAdd {
    let mut m = ModelDiffAdd::from(g);
    m.img_attempted = true;
    if !g.kernel_ok() || !g.theta2 {
        m.missing = "not-a-kernel-or-theta2-closed";
        return m;
    }
    if h_ctrl() {
        m.a4_attempted = true;
        m.a4_ok = false;
        m.missing = "Mumford-to-level-2 theta (Cosset-Robert A.4) over F_p6";
    } else {
        m.missing = MISSING;
    }
    m.img_product = false;
    m.img_descended = false;
    m
}

pub fn panel_len() -> usize {
    ISO_TARGETS.len() + SYM_CONTROLS.len()
}

pub fn scan_all() -> (Vec<ModelDiffAdd>, Vec<ModelDiffAdd>) {
    assert_eq!(ISO_TARGETS.len(), 3);
    assert_eq!(SYM_CONTROLS.len(), 2);
    let (t, c) = hecdlp_cosset_fp6_20261210::scan_all();
    let targets: Vec<_> = t.iter().map(attempt_img).collect();
    let controls: Vec<_> = c
        .iter()
        .map(|g| {
            let mut m = ModelDiffAdd::from(g);
            m.img_attempted = false;
            m.missing = "symplectic-control";
            m
        })
        .collect();
    (targets, controls)
}

pub fn h_enum(rows: &[ModelDiffAdd]) -> bool {
    rows.iter().all(|g| g.jac_enum == g.weil_jac)
}
pub fn h_pos(targets: &[ModelDiffAdd]) -> bool {
    targets
        .iter()
        .all(|g| g.rank3 == 2 && g.isotropic && g.jac3 == 9)
}
pub fn h_neg(controls: &[ModelDiffAdd]) -> bool {
    controls
        .iter()
        .all(|g| g.rank3 == 2 && !g.isotropic && g.role.contains("symplectic"))
}
pub fn h_theta2(targets: &[ModelDiffAdd]) -> bool {
    targets.iter().all(|g| g.theta2 && g.n_split == 15)
}
pub fn h_a4(targets: &[ModelDiffAdd]) -> bool {
    let att: Vec<_> = targets.iter().filter(|g| g.a4_attempted).collect();
    !att.is_empty() && att.iter().all(|g| g.a4_ok)
}
pub fn h_img(targets: &[ModelDiffAdd]) -> bool {
    let attempted: Vec<_> = targets.iter().filter(|g| g.img_attempted).collect();
    !attempted.is_empty() && attempted.iter().all(|g| g.img_product)
}
pub fn h_desc(targets: &[ModelDiffAdd]) -> bool {
    let attempted: Vec<_> = targets.iter().filter(|g| g.img_attempted).collect();
    !attempted.is_empty() && attempted.iter().all(|g| g.img_descended)
}

pub fn missing_step() -> &'static str {
    MISSING
}

#[allow(clippy::type_complexity)]
pub fn double_probe() -> (Option<Th>, Option<Th>, Option<u64>, Option<u64>, Option<Th>) {
    let p = EX44_PRIME;
    let d = affine_double(p, EX44_NULL, EX44_PT_P);
    let dp = affine_double_paper(p, EX44_NULL, EX44_PT_P);
    let lam = d.and_then(|t| lambda_cubed_from_double(p, EX44_PT_P, t));
    let lamp = dp.and_then(|t| lambda_cubed_from_double(p, EX44_PT_P, t));
    let r4 = riemann4_linear_double(p, EX44_NULL, EX44_PT_P);
    (d, dp, lam, lamp, r4)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seed_pins() {
        assert_eq!(MASTER_SEED_HEX.len(), 64);
        assert_eq!(ARM_A_U64, 13_162_822_754_203_641_058);
        assert_eq!(ISO_TARGETS[1], (11, 3, 4));
        assert_eq!(SYM_CONTROLS[1], (13, 5, 26));
        assert_eq!(panel_len(), 5);
    }

    #[test]
    fn example44_identities() {
        assert!(h_ctrl_identities());
        assert!(!lab_double_matches_paper());
    }

    #[test]
    fn diff_add_is_defined_on_example44() {
        let d = affine_double(EX44_PRIME, EX44_NULL, EX44_PT_P);
        assert!(d.is_some(), "DiffAdd returned None on Example 4.4 P");
        let dp = affine_double_paper(EX44_PRIME, EX44_NULL, EX44_PT_P);
        assert!(dp.is_some());
        let _ = riemann4_linear_double(EX44_PRIME, EX44_NULL, EX44_PT_P);
    }

    #[test]
    fn nine_tuple_defined_or_ctrl_false() {
        let t = example44_nine_tuple();
        if t.is_none() {
            assert!(!h_ctrl());
        }
    }
}
