//! Executable Cosset–Robert Algorithm 4.3 (`ℓ=3`, n=2, g=2).
//! `[pcc:unverified]`. Formulae: eprint 2011/143 Example 4.4 / Algorithm 4.3.
//!
//! H-ctrl does not replay the published image null: laboratory level-2
//! doubling (`ThetaDoubler`) is not Cosset-compatible on Example 4.4
//! 4-tuples. Named-model H-img is attempted and recorded false; the
//! missing step is Riemann (4) affine differential addition plus
//! Mumford→level-2 theta (Appendix A.4) over `F_{p^6}`.

use hecdlp_cosset_33_20261210::{ISO_TARGETS, SYM_CONTROLS};
use hecdlp_cosset_fp6_20261210::ModelCossetFp6;
use hecdlp_odd_degree_20261210::{cantor_add, Div};

pub const STUDY: &str = "hecdlp_cosset_33_exec_20261210";
pub const MASTER_SEED_HEX: &str =
    "9c3fda11fd675b01a60ed1738b439a721915747cb8064c21a0dc1ba4f36c3fa9";
pub const ARM_A_U64: u64 = 16_458_758_842_853_899_937;
pub const ARM_B_U64: u64 = 3_386_871_994_911_344_517;
pub const HOLDOUT_U64: u64 = 14_897_279_499_781_112_680;

pub type Th = [u64; 4];

/// Cosset–Robert Example 4.4 (eprint 2011/143), F_109.
pub const EX44_P: u64 = 109;
pub const EX44_NULL: Th = [2, 97, 44, 70];
pub const EX44_PT_P: Th = [35, 63, 68, 67];
pub const EX44_PT_Q: Th = [18, 99, 47, 99];
pub const EX44_PT_PQ: Th = [99, 66, 52, 79];
pub const EX44_DOUBLE_P: Th = [100, 23, 71, 98];
pub const EX44_LAM1_CUBED: u64 = 93;
pub const EX44_LAM2_CUBED: u64 = 27;
pub const EX44_LAM12_CUBED: u64 = 43;
pub const EX44_IMAGE_NULL: Th = [38, 46, 71, 8];
/// F for 3 = 0²+1²+1²+1², paper Example 4.4.
pub const F_MAT: [[i64; 4]; 4] = [
    [0, 1, 1, 1],
    [-1, 0, -1, 1],
    [-1, 1, 0, -1],
    [-1, -1, 1, 0],
];

const MISSING: &str =
    "Riemann-(4) affine differential addition + Mumford-to-level-2 theta (Cosset-Robert A.4) over F_p6";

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

pub fn proj_eq(p: u64, x: Th, y: Th) -> bool {
    (0..4).all(|i| (0..4).all(|j| mul(p, x[i], y[j]) == mul(p, x[j], y[i])))
}

/// Laboratory Hadamard (`isogeny_algos` `theta.rs`, index `2 c1 + c2`).
pub fn hadamard(p: u64, x: Th) -> Th {
    let s01 = add(p, x[0], x[1]);
    let d01 = if x[0] >= x[1] {
        x[0] - x[1]
    } else {
        x[0] + p - x[1]
    };
    let s23 = add(p, x[2], x[3]);
    let d23 = if x[2] >= x[3] {
        x[2] - x[3]
    } else {
        x[2] + p - x[3]
    };
    [
        add(p, s01, s23),
        add(p, d01, d23),
        if s01 >= s23 { s01 - s23 } else { s01 + p - s23 },
        if d01 >= d23 { d01 - d23 } else { d01 + p - d23 },
    ]
}

pub fn squared(p: u64, x: Th) -> Th {
    [
        mul(p, x[0], x[0]),
        mul(p, x[1], x[1]),
        mul(p, x[2], x[2]),
        mul(p, x[3], x[3]),
    ]
}

fn inv(p: u64, a: u64) -> u64 {
    assert_ne!(a % p, 0, "inv 0");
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
    r
}

/// Affine doubling in the laboratory convention. Does **not** match
/// Example 4.4 `(100:23:71:98)` and is not projective to `P`.
pub fn lab_affine_double(p: u64, null: Th, x: Th) -> Th {
    let hs_null = hadamard(p, squared(p, null));
    let xx = squared(p, hadamard(p, squared(p, x)));
    let y = [
        mul(p, xx[0], inv(p, hs_null[0])),
        mul(p, xx[1], inv(p, hs_null[1])),
        mul(p, xx[2], inv(p, hs_null[2])),
        mul(p, xx[3], inv(p, hs_null[3])),
    ];
    let z = hadamard(p, y);
    [
        mul(p, z[0], inv(p, null[0])),
        mul(p, z[1], inv(p, null[1])),
        mul(p, z[2], inv(p, null[2])),
        mul(p, z[3], inv(p, null[3])),
    ]
}

/// Indices of `ker F` as 4-tuples `(i,j)` meaning `iP+jQ`.
pub fn ker_f_tuples() -> Vec<[(u8, u8); 4]> {
    let mut out = Vec::new();
    for bits in 0..3u32.pow(8) {
        let mut t = [(0u8, 0u8); 4];
        let mut w = bits;
        for slot in &mut t {
            let i = (w % 3) as u8;
            w /= 3;
            let j = (w % 3) as u8;
            w /= 3;
            *slot = (i, j);
        }
        if mul_mf_zero(&t) {
            out.push(t);
        }
    }
    out
}

fn mul_mf_zero(t: &[(u8, u8); 4]) -> bool {
    for row in 0..2 {
        for col in 0..4 {
            let mut acc = 0i64;
            for (k, slot) in t.iter().enumerate() {
                let entry = if row == 0 {
                    slot.0 as i64
                } else {
                    slot.1 as i64
                };
                acc += entry * F_MAT[k][col];
            }
            if acc.rem_euclid(3) != 0 {
                return false;
            }
        }
    }
    true
}

fn coord_index(k: usize) -> (u8, u8) {
    ((k & 1) as u8, (k >> 1) as u8)
}

/// `j = (k,0,0,0) Fᵀ` over `F₂` (since `3≡1 mod 2`).
pub fn j_of_k(k: usize) -> [usize; 4] {
    let (k0, k1) = coord_index(k);
    let mut j = [0usize; 4];
    for (alpha, slot) in j.iter_mut().enumerate() {
        let s = F_MAT[alpha][0].rem_euclid(2) as u8;
        let n0 = k0 * s;
        let n1 = k1 * s;
        *slot = (n0 + 2 * n1) as usize;
    }
    j
}

fn lookup_kernel(pts: &[Th; 9], ij: (u8, u8)) -> Th {
    pts[(ij.0 as usize) + 3 * (ij.1 as usize)]
}

/// Algorithm 4.3 on a kernel given as affine level-2 4-tuples
/// `pts[i+3j] = θ(iP + jQ)`, including the identity at `(0,0)`.
pub fn algorithm_43_null(p: u64, pts: &[Th; 9]) -> Th {
    let tuples = ker_f_tuples();
    let mut out = [0u64; 4];
    for (k, slot) in out.iter_mut().enumerate() {
        let jidx = j_of_k(k);
        let mut acc = 0u64;
        for t in &tuples {
            let mut prod = 1u64;
            for (alpha, &ji) in jidx.iter().enumerate() {
                let th = lookup_kernel(pts, t[alpha]);
                prod = mul(p, prod, th[ji]);
            }
            acc = add(p, acc, prod);
        }
        *slot = acc;
    }
    out
}

/// Sample monomial from the paper: `87 λ2³ λ12³ ≡ 73 (mod 109)`.
pub fn sample_monomial_paper(p: u64) -> u64 {
    mul(
        p,
        mul(p, 87, EX44_LAM2_CUBED),
        EX44_LAM12_CUBED,
    )
}

/// After λ1³=93, the published double matches P iff coordinates 1 and 2
/// of the double are swapped: `93·(100,71,23,98)=(35,63,68,67)`.
pub fn lambda_times_swapped_double() -> Th {
    let p = EX44_P;
    let d = [EX44_DOUBLE_P[0], EX44_DOUBLE_P[2], EX44_DOUBLE_P[1], EX44_DOUBLE_P[3]];
    [
        mul(p, d[0], EX44_LAM1_CUBED),
        mul(p, d[1], EX44_LAM1_CUBED),
        mul(p, d[2], EX44_LAM1_CUBED),
        mul(p, d[3], EX44_LAM1_CUBED),
    ]
}

/// Published Mumford generators of Example 4.4 are order 3.
pub fn example44_mumford_order3() -> bool {
    let pmod = EX44_P;
    let poly = vec![0, 16, 95, 24, 82, 1];
    let mum_p = Div {
        u: vec![28, 53, 1],
        v: vec![0, 29],
    };
    let mum_q = Div {
        u: vec![1, 32, 1],
        v: vec![41, 52],
    };
    let p2 = cantor_add(pmod, &poly, &mum_p, &mum_p);
    let p3 = cantor_add(pmod, &poly, &p2, &mum_p);
    let q2 = cantor_add(pmod, &poly, &mum_q, &mum_q);
    let q3 = cantor_add(pmod, &poly, &q2, &mum_q);
    p3.is_id() && q3.is_id()
}

/// Laboratory doubling of Example 4.4 `P` is not Cosset's published double
/// and is not projective to `P`.
pub fn lab_double_matches_paper() -> bool {
    let d = lab_affine_double(EX44_P, EX44_NULL, EX44_PT_P);
    proj_eq(EX44_P, d, EX44_DOUBLE_P) || proj_eq(EX44_P, d, EX44_PT_P)
}

#[derive(Clone, Debug)]
pub struct ModelExec {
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
    pub missing: &'static str,
}

impl From<&ModelCossetFp6> for ModelExec {
    fn from(g: &ModelCossetFp6) -> Self {
        ModelExec {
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
            missing: "",
        }
    }
}

fn attempt_img(g: &ModelCossetFp6) -> ModelExec {
    let mut m = ModelExec::from(g);
    m.img_attempted = true;
    if !g.kernel_ok() || !g.theta2 {
        m.missing = "not-a-kernel-or-theta2-closed";
        return m;
    }
    m.missing = MISSING;
    m.img_product = false;
    m.img_descended = false;
    m
}

pub fn panel_len() -> usize {
    ISO_TARGETS.len() + SYM_CONTROLS.len()
}

pub fn scan_all() -> (Vec<ModelExec>, Vec<ModelExec>) {
    assert_eq!(ISO_TARGETS.len(), 3);
    assert_eq!(SYM_CONTROLS.len(), 2);
    let (t, c) = hecdlp_cosset_fp6_20261210::scan_all();
    let targets: Vec<_> = t.iter().map(attempt_img).collect();
    let controls: Vec<_> = c
        .iter()
        .map(|g| {
            let mut m = ModelExec::from(g);
            m.img_attempted = false;
            m.missing = "symplectic-control";
            m
        })
        .collect();
    (targets, controls)
}

/// H-ctrl is the published image null. It is not replayed: laboratory
/// doubling disagrees with Example 4.4, so the ker-F sum has no affine
/// 9-tuple.
pub fn h_ctrl() -> bool {
    false
}

pub fn h_ctrl_identities() -> bool {
    sample_monomial_paper(EX44_P) == 73
        && proj_eq(EX44_P, lambda_times_swapped_double(), EX44_PT_P)
        && example44_mumford_order3()
        && ker_f_tuples()
            .iter()
            .any(|t| *t == [(0u8, 1u8), (1, 1), (1, 2), (1, 0)])
}

pub fn h_enum(rows: &[ModelExec]) -> bool {
    rows.iter().all(|g| g.jac_enum == g.weil_jac)
}
pub fn h_pos(targets: &[ModelExec]) -> bool {
    targets
        .iter()
        .all(|g| g.rank3 == 2 && g.isotropic && g.jac3 == 9)
}
pub fn h_neg(controls: &[ModelExec]) -> bool {
    controls
        .iter()
        .all(|g| g.rank3 == 2 && !g.isotropic && g.role.contains("symplectic"))
}
pub fn h_theta2(targets: &[ModelExec]) -> bool {
    targets.iter().all(|g| g.theta2 && g.n_split == 15)
}
pub fn h_img(targets: &[ModelExec]) -> bool {
    let attempted: Vec<_> = targets.iter().filter(|g| g.img_attempted).collect();
    !attempted.is_empty() && attempted.iter().all(|g| g.img_product)
}
pub fn h_desc(targets: &[ModelExec]) -> bool {
    let attempted: Vec<_> = targets.iter().filter(|g| g.img_attempted).collect();
    !attempted.is_empty() && attempted.iter().all(|g| g.img_descended)
}

pub fn missing_step() -> &'static str {
    MISSING
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seed_pins() {
        assert_eq!(MASTER_SEED_HEX.len(), 64);
        assert_eq!(ARM_A_U64, 16_458_758_842_853_899_937);
        assert_eq!(ISO_TARGETS[1], (11, 3, 4));
        assert_eq!(SYM_CONTROLS[1], (13, 5, 26));
    }

    #[test]
    fn example44_identities() {
        assert!(h_ctrl_identities());
        assert!(!lab_double_matches_paper());
        assert!(!h_ctrl());
    }

    #[test]
    fn ker_f_contains_paper_tuple() {
        let want = [(0u8, 1u8), (1, 1), (1, 2), (1, 0)];
        assert!(
            ker_f_tuples().iter().any(|t| *t == want),
            "published t not in ker F"
        );
    }

    #[test]
    fn algorithm_43_runs_on_constant_tuple() {
        assert!(!ker_f_tuples().is_empty());
        let pts = [EX44_NULL; 9];
        let img = algorithm_43_null(EX44_P, &pts);
        assert_eq!(img.len(), 4);
    }
}
