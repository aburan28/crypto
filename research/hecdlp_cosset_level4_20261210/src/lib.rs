//! Cosset–Robert level-4 Riemann (4) affine differential addition.
//! `[pcc:unverified]`. Formulae: eprint 2011/143 eq. (4) with n=4,
//! Appendix A.1 Dupont numbering, Example 4.4.
//!
//! PR #7663: level-2 Hadamard-product DiffAdd is `(52:17:9:69)`, not
//! the published affine double; char-2 Riemann (4) is empty. This crate
//! runs equation (4) on 16-tuples.

use hecdlp_cosset_33_20261210::{ISO_TARGETS, SYM_CONTROLS};
use hecdlp_cosset_33_exec_20261210::{
    example44_mumford_order3, ker_f_tuples, lab_affine_double, lambda_times_swapped_double, proj_eq,
    EX44_DOUBLE_P, EX44_IMAGE_NULL, EX44_LAM1_CUBED, EX44_NULL, EX44_PT_P, EX44_PT_Q, EX44_PT_PQ, Th,
};

pub use hecdlp_cosset_33_exec_20261210::{sample_monomial_paper, EX44_P as EX44_PRIME};
use hecdlp_cosset_fp6_20261210::ModelCossetFp6;

pub const STUDY: &str = "hecdlp_cosset_level4_20261210";
pub const MASTER_SEED_HEX: &str =
    "43c9dfa6cfe047216bf7659b184ac27f2f4aedf4b628d82ff584eaaf929ff9ac";
pub const ARM_A_U64: u64 = 16_577_069_263_835_657_716;
pub const ARM_B_U64: u64 = 13_220_463_520_449_108_735;
pub const HOLDOUT_U64: u64 = 708_014_921_064_938_134;

const MISSING: &str = "AVIsogenies Magma replay of Example 4.4 2.zP (Magma absent) or complete Mumford-to-level-4 theta (A.4 Y_l,m) over F_p6";

pub type Th16 = [u64; 16];

pub const EVEN: [usize; 10] = [0, 1, 2, 3, 4, 6, 8, 9, 12, 15];
pub const ODD: [usize; 6] = [5, 7, 10, 11, 13, 14];
pub const REMAINING_EVEN: [usize; 6] = [4, 6, 8, 9, 12, 15];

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
    Some(pow(p, a % p, p - 2))
}
fn pow(p: u64, mut b: u64, mut e: u64) -> u64 {
    let mut r = 1u64;
    while e > 0 {
        if e & 1 == 1 {
            r = mul(p, r, b);
        }
        b = mul(p, b, b);
        e >>= 1;
    }
    r
}

/// Quadratic residue test (Euler).
pub fn is_qr(p: u64, a: u64) -> bool {
    let a = a % p;
    a == 0 || pow(p, a, (p - 1) / 2) == 1
}

/// Square root in `F_p` for `p ≡ 3 (mod 4)` or `p ≡ 5 (mod 8)`.
pub fn sqrt(p: u64, a: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if !is_qr(p, a) {
        return None;
    }
    let s = if p % 4 == 3 {
        pow(p, a, (p + 1) / 4)
    } else if p % 8 == 5 {
        pow(p, a, (p + 3) / 8)
    } else {
        return None;
    };
    if mul(p, s, s) == a {
        Some(s)
    } else {
        None
    }
}

fn both_sqrts(p: u64, a: u64) -> Vec<u64> {
    match sqrt(p, a) {
        None => Vec::new(),
        Some(0) => vec![0],
        Some(s) => {
            let t = sub(p, 0, s);
            if s <= t {
                vec![s, t]
            } else {
                vec![t, s]
            }
        }
    }
}

/// `(Z/4Z)^2` index `4 c1 + c2`.
fn z4_add(i: u8, j: u8) -> u8 {
    let c1 = ((i / 4) + (j / 4)) % 4;
    let c2 = ((i % 4) + (j % 4)) % 4;
    4 * c1 + c2
}

fn z4_neg(i: u8) -> u8 {
    let c1 = (4 - i / 4) % 4;
    let c2 = (4 - i % 4) % 4;
    4 * c1 + c2
}

/// 2-torsion in `(Z/4Z)^2`: each coordinate in `{0,2}`.
const TOR2: [u8; 4] = [0, 2, 8, 10];

fn t_half(t: u8) -> u8 {
    // (c1,c2) in {0,2}^2 → (c1/2, c2/2) as 2-bit
    let c1 = (t / 4) / 2;
    let c2 = (t % 4) / 2;
    2 * c1 + c2
}

fn chi_sign(p: u64, chi: u8, t: u8) -> u64 {
    if (chi & t_half(t)).count_ones() % 2 == 0 {
        1
    } else {
        sub(p, 0, 1)
    }
}

fn bilinear_chi(p: u64, chi: u8, x: Th16, i: u8, y: Th16, j: u8) -> u64 {
    let mut acc = 0u64;
    for &t in &TOR2 {
        let s = chi_sign(p, chi, t);
        let term = mul(
            p,
            x[z4_add(i, t) as usize],
            y[z4_add(j, t) as usize],
        );
        acc = add(p, acc, mul(p, s, term));
    }
    acc
}

/// Laboratory duplication quadratic forms (`isogeny_algos` `fundamental_squares`).
pub fn fundamental_squares(p: u64, n: Th) -> Th16 {
    let mut out = [0u64; 16];
    for a in 0..4usize {
        for b in 0..4usize {
            let (a1, a2, b1, b2) = (a & 1, a >> 1, b & 1, b >> 1);
            let mut s = 0u64;
            for c1 in 0..2usize {
                for c2 in 0..2usize {
                    let ci = 2 * c1 + c2;
                    let cai = 2 * (c1 ^ a1) + (c2 ^ a2);
                    let t = mul(p, n[ci], n[cai]);
                    s = if (b1 * c1 + b2 * c2) % 2 == 1 {
                        sub(p, s, t)
                    } else {
                        add(p, s, t)
                    };
                }
            }
            out[b1 + 2 * b2 + 4 * a1 + 8 * a2] = s;
        }
    }
    out
}

pub fn even_proj(x: Th16) -> Th {
    [x[0], x[1], x[2], x[3]]
}

pub fn dupont_pad(x: Th) -> Th16 {
    let mut o = [0u64; 16];
    o[0] = x[0];
    o[1] = x[1];
    o[2] = x[2];
    o[3] = x[3];
    o
}

/// Even lattice `2(Z/2Z)^2` inside `(Z/4Z)^2`: indices 0,2,8,10.
pub fn even_lattice_pad(x: Th) -> Th16 {
    let mut o = [0u64; 16];
    o[0] = x[0];
    o[2] = x[1];
    o[8] = x[2];
    o[10] = x[3];
    o
}

/// Null lift: `Θ0…Θ3` fixed, odds 0, remaining even = signed sqrts of `fs[i]`.
pub fn null_lift(p: u64, n: Th, signs: u8, scale_inv4: bool) -> Option<Th16> {
    let mut fs = fundamental_squares(p, n);
    if scale_inv4 {
        let i4 = inv(p, 4)?;
        for v in fs.iter_mut() {
            *v = mul(p, *v, i4);
        }
    }
    for &i in &ODD {
        if fs[i] != 0 {
            return None;
        }
    }
    let mut o = dupont_pad(n);
    for (k, &idx) in REMAINING_EVEN.iter().enumerate() {
        let roots = both_sqrts(p, fs[idx]);
        if roots.is_empty() {
            return None;
        }
        let pick = if (signs >> k) & 1 == 1 && roots.len() > 1 {
            roots[1]
        } else {
            roots[0]
        };
        o[idx] = pick;
    }
    Some(o)
}

/// Point lift: `Θ0…Θ3` fixed, odds = lex-first sqrt, remaining even signed.
pub fn point_lift(p: u64, x: Th, signs: u8, scale_inv4: bool) -> Option<Th16> {
    let mut fs = fundamental_squares(p, x);
    if scale_inv4 {
        let i4 = inv(p, 4)?;
        for v in fs.iter_mut() {
            *v = mul(p, *v, i4);
        }
    }
    let mut o = dupont_pad(x);
    for &idx in &ODD {
        o[idx] = sqrt(p, fs[idx])?;
    }
    for (k, &idx) in REMAINING_EVEN.iter().enumerate() {
        let roots = both_sqrts(p, fs[idx]);
        if roots.is_empty() {
            return None;
        }
        let pick = if (signs >> k) & 1 == 1 && roots.len() > 1 {
            roots[1]
        } else {
            roots[0]
        };
        o[idx] = pick;
    }
    Some(o)
}

/// Riemann (4) as a linear system for `θ(2P)` in level 4 (`n=4`, 16 coords).
pub fn riemann4_n4_double(p: u64, null: Th16, pt: Th16) -> Option<Th16> {
    let mut rows: Vec<[u64; 17]> = Vec::new();
    for chi in 0..4u8 {
        for i in 0..16u8 {
            for j in 0..16u8 {
                for k in 0..16u8 {
                    let l = z4_add(z4_add(i, j), z4_neg(k));
                    for m in 0..16u8 {
                            let ip = z4_add(m, i);
                            let jp = z4_add(m, j);
                            let kp = z4_add(m, k);
                            let lp = z4_add(m, l);
                            if z4_add(z4_add(i, k), z4_add(ip, kp)) != 0 {
                                continue;
                            }
                            let cnull = bilinear_chi(p, chi, null, k, null, l);
                            if cnull == 0 {
                                continue;
                            }
                            let rhs = mul(
                                p,
                                bilinear_chi(p, chi, pt, ip, pt, jp),
                                bilinear_chi(p, chi, pt, kp, pt, lp),
                            );
                            let mut coeff = [0u64; 16];
                            for &t in &TOR2 {
                                let s = chi_sign(p, chi, t);
                                let thj = null[z4_add(j, t) as usize];
                                let alpha = z4_add(i, t) as usize;
                                coeff[alpha] = add(p, coeff[alpha], mul(p, s, thj));
                            }
                            for c in coeff.iter_mut() {
                                *c = mul(p, *c, cnull);
                            }
                            if coeff.iter().all(|&c| c == 0) {
                                continue;
                            }
                            let mut row = [0u64; 17];
                            row[..16].copy_from_slice(&coeff);
                            row[16] = rhs;
                            rows.push(row);
                    }
                }
            }
        }
    }
    solve_homog16(p, &rows)
}

#[allow(clippy::needless_range_loop)]
fn solve_homog16(p: u64, rows: &[[u64; 17]]) -> Option<Th16> {
    let mut a = rows.to_vec();
    if a.is_empty() {
        return None;
    }
    let mut piv = [None; 16];
    let mut r = 0usize;
    for col in 0..16 {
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
        for j in 0..17 {
            a[r][j] = mul(p, a[r][j], invp);
        }
        for i in 0..a.len() {
            if i == r || a[i][col] == 0 {
                continue;
            }
            let f = a[i][col];
            for j in 0..17 {
                a[i][j] = sub(p, a[i][j], mul(p, f, a[r][j]));
            }
        }
        piv[col] = Some(r);
        r += 1;
    }
    for row in &a {
        if row[0..16].iter().all(|&c| c == 0) && row[16] != 0 {
            return None;
        }
    }
    let free = (0..16).find(|&c| piv[c].is_none());
    let mut x = [0u64; 16];
    if let Some(free) = free {
        x[free] = 1;
        for col in 0..16 {
            if let Some(pr) = piv[col] {
                x[col] = sub(p, a[pr][16], a[pr][free]);
            }
        }
    } else {
        for col in 0..16 {
            if let Some(pr) = piv[col] {
                x[col] = a[pr][16];
            }
        }
    }
    if x.iter().all(|&v| v == 0) {
        return None;
    }
    Some(x)
}

fn hits_published(p: u64, d: Th) -> bool {
    proj_eq(p, d, EX44_DOUBLE_P)
        || proj_eq(p, d, [EX44_DOUBLE_P[0], EX44_DOUBLE_P[2], EX44_DOUBLE_P[1], EX44_DOUBLE_P[3]])
        || proj_eq(p, d, EX44_PT_P)
        || lambda_cubed_from_double(p, EX44_PT_P, d) == Some(EX44_LAM1_CUBED)
        || lambda_cubed_from_double(
            p,
            EX44_PT_P,
            [d[0], d[2], d[1], d[3]],
        ) == Some(EX44_LAM1_CUBED)
}

fn lambda_cubed_from_double(p: u64, pt: Th, dbl: Th) -> Option<u64> {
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

fn try_pair(p: u64, null: Th16, pt: Th16) -> Option<Th> {
    let d = riemann4_n4_double(p, null, pt)?;
    let e = even_proj(d);
    if hits_published(p, e) {
        Some(e)
    } else {
        None
    }
}

/// Named zero-pads plus bounded square-root sign search (protocol bounds).
pub fn level4_double_hits() -> Vec<String> {
    level4_double_hits_inner()
}

fn level4_double_hits_inner() -> Vec<String> {
    let p = EX44_PRIME;
    let mut hits = Vec::new();
    if let Some(e) = try_pair(p, dupont_pad(EX44_NULL), dupont_pad(EX44_PT_P)) {
        hits.push(format!("dupont-pad:{e:?}"));
    }
    if let Some(e) = try_pair(p, even_lattice_pad(EX44_NULL), even_lattice_pad(EX44_PT_P)) {
        hits.push(format!("even-lattice-pad:{e:?}"));
    }
    for scale in [false, true] {
        let tag = if scale { "inv4" } else { "raw" };
        for ns in 0..64u8 {
            let Some(nl) = null_lift(p, EX44_NULL, ns, scale) else {
                continue;
            };
            let Some(pl0) = point_lift(p, EX44_PT_P, 0, scale) else {
                continue;
            };
            if let Some(e) = try_pair(p, nl, pl0) {
                hits.push(format!("null-sign{ns}-{tag}-P0:{e:?}"));
                break;
            }
        }
        let Some(nl0) = null_lift(p, EX44_NULL, 0, scale) else {
            continue;
        };
        for ps in 0..64u8 {
            let Some(pl) = point_lift(p, EX44_PT_P, ps, scale) else {
                continue;
            };
            if let Some(e) = try_pair(p, nl0, pl) {
                hits.push(format!("null0-P-sign{ps}-{tag}:{e:?}"));
                break;
            }
        }
    }
    hits
}

pub fn h_ctrl_double() -> bool {
    !level4_double_hits().is_empty()
}

pub fn h_magma() -> bool {
    std::process::Command::new("magma")
        .arg("-h")
        .stdout(std::process::Stdio::null())
        .stderr(std::process::Stdio::null())
        .status()
        .map(|s| s.success())
        .unwrap_or(false)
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

pub fn lab_double_matches_paper() -> bool {
    let d = lab_affine_double(EX44_PRIME, EX44_NULL, EX44_PT_P);
    proj_eq(EX44_PRIME, d, EX44_DOUBLE_P) || proj_eq(EX44_PRIME, d, EX44_PT_P)
}

pub fn example44_alg43_image() -> Option<Th> {
    // Level-4 control does not yet produce an affine 9-tuple.
    let _ = (EX44_PT_Q, EX44_PT_PQ);
    None
}

#[derive(Clone, Debug)]
pub struct ModelLevel4 {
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

impl From<&ModelCossetFp6> for ModelLevel4 {
    fn from(g: &ModelCossetFp6) -> Self {
        ModelLevel4 {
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

fn attempt_img(g: &ModelCossetFp6) -> ModelLevel4 {
    let mut m = ModelLevel4::from(g);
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
    m
}

pub fn panel_len() -> usize {
    ISO_TARGETS.len() + SYM_CONTROLS.len()
}

pub fn scan_all() -> (Vec<ModelLevel4>, Vec<ModelLevel4>) {
    assert_eq!(ISO_TARGETS.len(), 3);
    assert_eq!(SYM_CONTROLS.len(), 2);
    let (t, c) = hecdlp_cosset_fp6_20261210::scan_all();
    let targets: Vec<_> = t.iter().map(attempt_img).collect();
    let controls: Vec<_> = c
        .iter()
        .map(|g| {
            let mut m = ModelLevel4::from(g);
            m.img_attempted = false;
            m.missing = "symplectic-control";
            m
        })
        .collect();
    (targets, controls)
}

pub fn h_enum(rows: &[ModelLevel4]) -> bool {
    rows.iter().all(|g| g.jac_enum == g.weil_jac)
}
pub fn h_pos(targets: &[ModelLevel4]) -> bool {
    targets
        .iter()
        .all(|g| g.rank3 == 2 && g.isotropic && g.jac3 == 9)
}
pub fn h_neg(controls: &[ModelLevel4]) -> bool {
    controls
        .iter()
        .all(|g| g.rank3 == 2 && !g.isotropic && g.role.contains("symplectic"))
}
pub fn h_theta2(targets: &[ModelLevel4]) -> bool {
    targets.iter().all(|g| g.theta2 && g.n_split == 15)
}
pub fn h_a4(targets: &[ModelLevel4]) -> bool {
    let att: Vec<_> = targets.iter().filter(|g| g.a4_attempted).collect();
    !att.is_empty() && att.iter().all(|g| g.a4_ok)
}
pub fn h_img(targets: &[ModelLevel4]) -> bool {
    let attempted: Vec<_> = targets.iter().filter(|g| g.img_attempted).collect();
    !attempted.is_empty() && attempted.iter().all(|g| g.img_product)
}
pub fn h_desc(targets: &[ModelLevel4]) -> bool {
    let attempted: Vec<_> = targets.iter().filter(|g| g.img_attempted).collect();
    !attempted.is_empty() && attempted.iter().all(|g| g.img_descended)
}

pub fn missing_step() -> &'static str {
    MISSING
}

pub fn odd_fs_null_zero() -> bool {
    let fs = fundamental_squares(EX44_PRIME, EX44_NULL);
    ODD.iter().all(|&i| fs[i] == 0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seed_pins() {
        assert_eq!(MASTER_SEED_HEX.len(), 64);
        assert_eq!(ARM_A_U64, 16_577_069_263_835_657_716);
        assert_eq!(ISO_TARGETS[1], (11, 3, 4));
        assert_eq!(SYM_CONTROLS[1], (13, 5, 26));
        assert_eq!(panel_len(), 5);
        assert_eq!(EX44_PRIME, 109);
        assert!(sqrt(109, 0).is_some());
    }

    #[test]
    fn example44_identities() {
        assert!(h_ctrl_identities());
        assert!(!lab_double_matches_paper());
        assert!(!h_magma());
    }

    #[test]
    fn duplication_odd_null() {
        assert!(odd_fs_null_zero(), "odd fundamental squares of null should vanish");
    }

    #[test]
    fn riemann4_n4_defined_or_none() {
        let d = riemann4_n4_double(
            EX44_PRIME,
            dupont_pad(EX44_NULL),
            dupont_pad(EX44_PT_P),
        );
        let _ = d;
    }
}
