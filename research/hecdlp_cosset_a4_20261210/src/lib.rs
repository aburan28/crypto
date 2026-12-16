//! Cosset–Robert Appendix A.4: Van Wamelen `Y_{l,m}` from Mumford.
//! `[pcc:unverified]`. Formulae: eprint 2011/143 Theorem A.1 / A.4,
//! Example 4.4, Dupont numbering Appendix A.1.
//!
//! PR #7664: named lifts of published 4-tuples give `level4_double_hits=[]`.
//! This crate converts Example 4.4 Mumford `P` to a level-4 16-tuple.

use hecdlp_bad_isogeny_class_20261209::{nonsquare, squares_table};
use hecdlp_cosset_33_20261210::{ISO_TARGETS, SYM_CONTROLS};
use hecdlp_cosset_33_exec_20261210::{
    example44_mumford_order3, ker_f_tuples, lab_affine_double, lambda_times_swapped_double, proj_eq,
    EX44_DOUBLE_P, EX44_IMAGE_NULL, EX44_LAM1_CUBED, EX44_NULL, EX44_PT_P, EX44_PT_PQ, EX44_PT_Q, Th,
};
use hecdlp_cosset_fp6_20261210::ModelCossetFp6;
use hecdlp_cosset_level4_20261210::{
    even_proj, null_lift, riemann4_n4_double, Th16, EVEN, ODD, REMAINING_EVEN,
};
use hecdlp_fp2_2torsion_20261209::{roots_fp2, Fp2, E};
use std::sync::OnceLock;

pub use hecdlp_cosset_33_exec_20261210::{sample_monomial_paper, EX44_P as EX44_PRIME};

pub const STUDY: &str = "hecdlp_cosset_a4_20261210";
pub const MASTER_SEED_HEX: &str =
    "3329894d874e726c6f68a2dd8fae22404225a9feda9745ddf99b706fd52dde68";
pub const ARM_A_U64: u64 = 5_955_913_157_441_085_839;
pub const ARM_B_U64: u64 = 11_312_947_877_828_775_602;
pub const HOLDOUT_U64: u64 = 8_037_607_994_637_101_827;

const MISSING: &str = "AVIsogenies Magma replay of Example 4.4 2.zP (Magma absent) or complete signed f_A/Thomae matching of A.4 16-tuples over F_p6";

const EX44_POLY: [u64; 6] = [0, 16, 95, 24, 82, 1];
const EX44_U: [u64; 3] = [28, 53, 1];
const EX44_V: [u64; 2] = [0, 29];
const U_MASK: u8 = 0b10101; // {1,3,5}
const FULL_MASK: u8 = 0b11111;

/// Dupont `η_i = (a1,a2; b1,b2)` bits for i=1..5.
const ETA: [(u8, u8, u8, u8); 6] = [
    (0, 0, 0, 0),
    (1, 0, 0, 0),
    (1, 0, 1, 0),
    (0, 1, 1, 0),
    (0, 1, 1, 1),
    (0, 0, 1, 1),
];

fn mul_p(p: u64, a: u64, b: u64) -> u64 {
    (a * b) % p
}

fn eval_poly(f: Fp2, poly: &[u64], x: E) -> E {
    let mut acc = f.zero();
    let mut xp = f.one();
    for &c in poly {
        acc = f.add(acc, f.mul(f.embed(c), xp));
        xp = f.mul(xp, x);
    }
    acc
}

fn in_fp(x: E) -> bool {
    x.1 == 0
}

fn to_fp(x: E) -> Option<u64> {
    if in_fp(x) {
        Some(x.0)
    } else {
        None
    }
}

fn char_of(mask: u8) -> (u8, u8, u8, u8) {
    let mut a1 = 0u8;
    let mut a2 = 0u8;
    let mut b1 = 0u8;
    let mut b2 = 0u8;
    for (bit, e) in ETA.iter().enumerate().skip(1) {
        if mask & (1 << (bit - 1)) != 0 {
            a1 ^= e.0;
            a2 ^= e.1;
            b1 ^= e.2;
            b2 ^= e.3;
        }
    }
    (a1, a2, b1, b2)
}

/// Dupont index `8 a2 + 4 a1 + 2 b2 + b1`.
pub fn dupont_of_mask(mask: u8) -> usize {
    let (a1, a2, b1, b2) = char_of(mask ^ U_MASK);
    (8 * a2 + 4 * a1 + 2 * b2 + b1) as usize
}

pub fn y_lm(f: Fp2, p1: (E, E), p2: (E, E), al: E, am: E) -> Option<E> {
    let dx = f.sub(p2.0, p1.0);
    if f.is_zero(dx) {
        return None;
    }
    let t1 = f.mul(f.sub(p2.0, al), f.sub(p2.0, am));
    let t2 = f.mul(f.sub(p1.0, al), f.sub(p1.0, am));
    let num = f.sub(f.mul(p1.1, t1), f.mul(p2.1, t2));
    Some(f.div(num, dx))
}

fn mumford_points(f: Fp2) -> Option<((E, E), (E, E))> {
    let ur: Vec<E> = roots_fp2(f, &[f.embed(EX44_U[0]), f.embed(EX44_U[1]), f.embed(EX44_U[2])]);
    if ur.len() != 2 {
        return None;
    }
    let y = |x: E| eval_poly(f, &EX44_V, x);
    let p1 = (ur[0], y(ur[0]));
    let p2 = (ur[1], y(ur[1]));
    let fx1 = eval_poly(f, &EX44_POLY, p1.0);
    let fx2 = eval_poly(f, &EX44_POLY, p2.0);
    if f.sq(p1.1) != fx1 || f.sq(p2.1) != fx2 {
        return None;
    }
    Some((p1, p2))
}

/// Van Wamelen `v(a_k)` identities on a numbering of five roots.
pub fn v_identities(f: Fp2, roots: &[E; 5], p1: (E, E), p2: (E, E)) -> bool {
    for k in 0..5 {
        let ak = roots[k];
        let mut lm = Vec::new();
        for i in 0..5 {
            if i != k {
                lm.push(i);
            }
        }
        let l = lm[0];
        let m = lm[1];
        let Some(ykm) = y_lm(f, p1, p2, ak, roots[m]) else {
            return false;
        };
        let Some(ykl) = y_lm(f, p1, p2, ak, roots[l]) else {
            return false;
        };
        let den = f.sub(roots[l], roots[m]);
        if f.is_zero(den) {
            return false;
        }
        let rhs = f.div(f.sub(ykm, ykl), den);
        let lhs = eval_poly(f, &EX44_V, ak);
        if rhs != lhs {
            return false;
        }
    }
    true
}

fn th16_from_fp(x: Th16) -> [E; 16] {
    let mut o = [(0, 0); 16];
    for i in 0..16 {
        o[i] = (x[i], 0);
    }
    o
}

fn th16_to_fp(x: [E; 16]) -> Option<Th16> {
    let mut o = [0u64; 16];
    for i in 0..16 {
        o[i] = to_fp(x[i])?;
    }
    Some(o)
}

fn f_odd(f: Fp2, null: [E; 16], k: usize, sqrt_a21: E) -> Option<E> {
    if f.is_zero(sqrt_a21) {
        return None;
    }
    let invs = f.inv(sqrt_a21);
    let th = |i: usize| null[i];
    let val = match k {
        1 => {
            let num = f.mul(f.mul(th(0), th(4)), f.mul(th(6), th(12)));
            let den = f.mul(f.mul(th(1), th(3)), f.mul(th(9), th(15)));
            if f.is_zero(den) {
                return None;
            }
            f.mul(f.neg(invs), f.div(num, den))
        }
        2 => {
            let num = f.mul(f.mul(th(4), th(6)), th(12));
            let den = f.mul(f.mul(th(2), th(8)), th(15));
            if f.is_zero(den) {
                return None;
            }
            f.mul(f.neg(invs), f.div(num, den))
        }
        3 => {
            let num = f.mul(th(0), th(6));
            let den = f.mul(th(2), th(3));
            if f.is_zero(den) {
                return None;
            }
            f.mul(f.neg(invs), f.div(num, den))
        }
        4 => {
            if f.is_zero(th(1)) {
                return None;
            }
            f.mul(invs, f.div(th(4), th(1)))
        }
        5 => {
            let num = f.mul(th(0), th(12));
            let den = f.mul(th(8), th(9));
            if f.is_zero(den) {
                return None;
            }
            f.mul(f.neg(invs), f.div(num, den))
        }
        _ => return None,
    };
    Some(val)
}

fn f_empty(f: Fp2, null: [E; 16], sqrt_a21: E) -> Option<E> {
    if f.is_zero(sqrt_a21) {
        return None;
    }
    let invs3 = f.inv(f.mul(sqrt_a21, f.sq(sqrt_a21)));
    let th = |i: usize| null[i];
    let num = f.mul(f.sq(th(4)), f.mul(f.sq(th(6)), f.sq(th(12))));
    let den = f.mul(
        f.mul(f.mul(th(1), th(2)), f.mul(th(3), th(8))),
        f.mul(th(9), th(15)),
    );
    if f.is_zero(den) {
        return None;
    }
    Some(f.mul(f.neg(invs3), f.div(num, den)))
}

fn even_mask(bits: u8) -> bool {
    bits.count_ones() == 3
}

/// Fill a Dupont 16-tuple from `t_A / f_A` on one numbering and one null lift.
#[allow(clippy::too_many_arguments)]
fn fill_point(
    f: Fp2,
    roots: &[E; 5],
    p1: (E, E),
    p2: (E, E),
    null: [E; 16],
    tsign: u8,
    c12: E,
    sqrt_a21: E,
) -> Option<[E; 16]> {
    let mut tk = [f.zero(); 6];
    for k in 1..=5 {
        let uak = eval_poly(f, &EX44_U, roots[k - 1]);
        let s = f.sqrt(uak)?;
        tk[k] = if (tsign >> (k - 1)) & 1 == 1 {
            f.neg(s)
        } else {
            s
        };
    }
    let fe = f_empty(f, null, sqrt_a21)?;
    if f.is_zero(fe) {
        return None;
    }
    let mut th = [f.zero(); 16];
    th[dupont_of_mask(FULL_MASK)] = f.div(f.one(), fe);
    for (k, tk_k) in tk.iter().enumerate().skip(1) {
        let fk = f_odd(f, null, k, sqrt_a21)?;
        if f.is_zero(fk) {
            return None;
        }
        let mask = 1u8 << (k - 1);
        th[dupont_of_mask(mask)] = f.div(*tk_k, fk);
    }
    for bits in 0u8..=FULL_MASK {
        if !even_mask(bits) {
            continue;
        }
        let idx = dupont_of_mask(bits);
        let th_idx = null[idx];
        if f.is_zero(th_idx) {
            return None;
        }
        let fa = f.div(null[0], th_idx);
        if f.is_zero(fa) {
            return None;
        }
        let comp = FULL_MASK ^ bits;
        let mut pair = Vec::new();
        for i in 0..5 {
            if comp & (1 << i) != 0 {
                pair.push(i);
            }
        }
        if pair.len() != 2 {
            return None;
        }
        let al = roots[pair[0]];
        let am = roots[pair[1]];
        let y = y_lm(f, p1, p2, al, am)?;
        let tl = tk[pair[0] + 1];
        let tm = tk[pair[1] + 1];
        if f.is_zero(tl) || f.is_zero(tm) || f.is_zero(c12) {
            return None;
        }
        let tlm = f.div(y, f.mul(c12, f.mul(tl, tm)));
        th[idx] = f.div(tlm, fa);
    }
    Some(th)
}

fn hits_p(p: u64, e: Th) -> bool {
    proj_eq(p, e, EX44_PT_P)
        || proj_eq(p, e, [EX44_PT_P[0], EX44_PT_P[2], EX44_PT_P[1], EX44_PT_P[3]])
}

fn hits_double(p: u64, e: Th) -> bool {
    proj_eq(p, e, EX44_DOUBLE_P)
        || proj_eq(
            p,
            e,
            [EX44_DOUBLE_P[0], EX44_DOUBLE_P[2], EX44_DOUBLE_P[1], EX44_DOUBLE_P[3]],
        )
        || proj_eq(p, e, EX44_PT_P)
        || {
            let mut ratio = None;
            let mut ok = true;
            for i in 0..4 {
                if e[i] % p == 0 {
                    if EX44_PT_P[i] % p != 0 {
                        ok = false;
                    }
                    continue;
                }
                let inv = {
                    let mut r = 1u64;
                    let mut b = e[i] % p;
                    let mut exp = p - 2;
                    while exp > 0 {
                        if exp & 1 == 1 {
                            r = mul_p(p, r, b);
                        }
                        b = mul_p(p, b, b);
                        exp >>= 1;
                    }
                    r
                };
                let r = mul_p(p, EX44_PT_P[i], inv);
                match ratio {
                    None => ratio = Some(r),
                    Some(old) if old != r => ok = false,
                    _ => {}
                }
            }
            ok && ratio == Some(EX44_LAM1_CUBED)
        }
}

fn next_perm(a: &mut [usize; 5]) -> bool {
    let mut i = 4usize;
    while i > 0 && a[i - 1] >= a[i] {
        i -= 1;
    }
    if i == 0 {
        return false;
    }
    let mut j = 4;
    while a[j] <= a[i - 1] {
        j -= 1;
    }
    a.swap(i - 1, j);
    a[i..].reverse();
    true
}

#[derive(Clone, Debug, Default)]
pub struct A4Ctrl {
    pub n_roots_fp2: usize,
    pub n_roots_fp: usize,
    pub points_ok: bool,
    pub ylm_ok: bool,
    pub n_p_hits: usize,
    pub n_double_hits: usize,
    pub p_hit: Option<String>,
    pub double_hit: Option<String>,
    pub missing: &'static str,
}

/// Exhaustive A.4 search on Example 4.4 (frozen bounds).
pub fn a4_example44() -> A4Ctrl {
    let p = EX44_PRIME;
    let is_sq = squares_table(p);
    let nr = nonsquare(p, &is_sq);
    let f = Fp2::new(p, nr);
    let curve_e: Vec<E> = EX44_POLY.iter().map(|&c| f.embed(c)).collect();
    let roots_all = roots_fp2(f, &curve_e);
    let mut ctrl = A4Ctrl {
        n_roots_fp2: roots_all.len(),
        n_roots_fp: roots_all.iter().filter(|r| in_fp(**r)).count(),
        missing: MISSING,
        ..A4Ctrl::default()
    };
    if roots_all.len() != 5 {
        ctrl.missing = "Example 4.4 quintic does not split completely over F_p2";
        return ctrl;
    }
    let Some((pt1, pt2)) = mumford_points(f) else {
        ctrl.missing = "Example 4.4 Mumford P does not give two affine points on the curve";
        return ctrl;
    };
    ctrl.points_ok = true;
    let base: [E; 5] = [
        roots_all[0],
        roots_all[1],
        roots_all[2],
        roots_all[3],
        roots_all[4],
    ];
    ctrl.ylm_ok = v_identities(f, &base, pt1, pt2);
    if !ctrl.ylm_ok {
        let mut order = [0, 1, 2, 3, 4];
        loop {
            let roots = [
                base[order[0]],
                base[order[1]],
                base[order[2]],
                base[order[3]],
                base[order[4]],
            ];
            if v_identities(f, &roots, pt1, pt2) {
                ctrl.ylm_ok = true;
                break;
            }
            if !next_perm(&mut order) {
                break;
            }
        }
    }
    if !ctrl.ylm_ok {
        ctrl.missing = "Van Wamelen v(a_k) identities failed on every numbering of Example 4.4 roots";
        return ctrl;
    }
    let mut order = [0, 1, 2, 3, 4];
    'perms: loop {
        let roots = [
            base[order[0]],
            base[order[1]],
            base[order[2]],
            base[order[3]],
            base[order[4]],
        ];
        if !v_identities(f, &roots, pt1, pt2) {
            if !next_perm(&mut order) {
                break;
            }
            continue;
        }
        let d = f.sub(roots[1], roots[0]);
        let Some(s0) = f.sqrt(d) else {
            if !next_perm(&mut order) {
                break;
            }
            continue;
        };
        for sqrt_a21 in [s0, f.neg(s0)] {
            for scale in [false, true] {
                for ns in 0..64u8 {
                    let Some(nl) = null_lift(p, EX44_NULL, ns, scale) else {
                        continue;
                    };
                    let null = th16_from_fp(nl);
                    for tsign in 0..32u8 {
                        for csign in [f.one(), f.neg(f.one())] {
                            let Some(th) =
                                fill_point(f, &roots, pt1, pt2, null, tsign, csign, sqrt_a21)
                            else {
                                continue;
                            };
                            let Some(th_fp) = th16_to_fp(th) else {
                                continue;
                            };
                            let ep = even_proj(th_fp);
                            if hits_p(p, ep) {
                                ctrl.n_p_hits += 1;
                                if ctrl.p_hit.is_none() {
                                    ctrl.p_hit = Some(format!(
                                        "perm{:?}-ns{ns}-sc{scale}-t{tsign}-P:{ep:?}",
                                        order
                                    ));
                                }
                                if ctrl.n_p_hits <= 32 {
                                    if let Some(dbl) = riemann4_n4_double(p, nl, th_fp) {
                                        let de = even_proj(dbl);
                                        if hits_double(p, de) {
                                            ctrl.n_double_hits += 1;
                                            ctrl.double_hit = Some(format!(
                                                "perm{:?}-ns{ns}-sc{scale}-t{tsign}-2P:{de:?}",
                                                order
                                            ));
                                            break 'perms;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        if !next_perm(&mut order) {
            break;
        }
    }
    if ctrl.n_double_hits > 0 {
        ctrl.missing = "A.4 recovered 2.zP; kernel 9-tuple DiffAdd of Q, P+Q still missing";
    } else if ctrl.n_p_hits > 0 {
        ctrl.missing = "A.4 16-tuple even-projects to published P; Riemann (4) double misses 2.zP";
    } else if ctrl.ylm_ok {
        ctrl.missing = "A.4 Y_l,m identities hold; no 16-tuple even-projects to published P (f_A/Thomae numbering)";
    }
    ctrl
}

pub fn a4_cached() -> &'static A4Ctrl {
    static C: OnceLock<A4Ctrl> = OnceLock::new();
    C.get_or_init(a4_example44)
}

pub fn h_ylm() -> bool {
    a4_cached().ylm_ok
}

pub fn h_ctrl_double() -> bool {
    a4_cached().n_double_hits > 0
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
    let _ = (EX44_PT_Q, EX44_PT_PQ, EX44_IMAGE_NULL, EVEN, ODD, REMAINING_EVEN);
    None
}

pub fn missing_step() -> &'static str {
    a4_cached().missing
}

#[derive(Clone, Debug)]
pub struct ModelA4 {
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
    pub ylm_ok: bool,
    pub missing: &'static str,
}

impl From<&ModelCossetFp6> for ModelA4 {
    fn from(g: &ModelCossetFp6) -> Self {
        ModelA4 {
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
            ylm_ok: false,
            missing: "",
        }
    }
}

fn attempt_img(g: &ModelCossetFp6, ctrl: &A4Ctrl) -> ModelA4 {
    let mut m = ModelA4::from(g);
    m.img_attempted = true;
    m.ylm_ok = ctrl.ylm_ok;
    if !g.kernel_ok() || !g.theta2 {
        m.missing = "not-a-kernel-or-theta2-closed";
        return m;
    }
    if ctrl.n_double_hits > 0 {
        m.a4_attempted = true;
        m.a4_ok = false;
        m.missing = "Mumford-to-level-4 theta (A.4) over F_p6 after Example 4.4 double hit";
    } else {
        m.missing = ctrl.missing;
    }
    m
}

pub fn panel_len() -> usize {
    ISO_TARGETS.len() + SYM_CONTROLS.len()
}

pub fn scan_all() -> (Vec<ModelA4>, Vec<ModelA4>) {
    assert_eq!(ISO_TARGETS.len(), 3);
    assert_eq!(SYM_CONTROLS.len(), 2);
    let ctrl = a4_cached();
    let (t, c) = hecdlp_cosset_fp6_20261210::scan_all();
    let targets: Vec<_> = t.iter().map(|g| attempt_img(g, ctrl)).collect();
    let controls: Vec<_> = c
        .iter()
        .map(|g| {
            let mut m = ModelA4::from(g);
            m.img_attempted = false;
            m.ylm_ok = ctrl.ylm_ok;
            m.missing = "symplectic-control";
            m
        })
        .collect();
    (targets, controls)
}

pub fn h_enum(rows: &[ModelA4]) -> bool {
    rows.iter().all(|g| g.jac_enum == g.weil_jac)
}
pub fn h_pos(targets: &[ModelA4]) -> bool {
    targets
        .iter()
        .all(|g| g.rank3 == 2 && g.isotropic && g.jac3 == 9)
}
pub fn h_neg(controls: &[ModelA4]) -> bool {
    controls
        .iter()
        .all(|g| g.rank3 == 2 && !g.isotropic && g.role.contains("symplectic"))
}
pub fn h_theta2(targets: &[ModelA4]) -> bool {
    targets.iter().all(|g| g.theta2 && g.n_split == 15)
}
pub fn h_a4(targets: &[ModelA4]) -> bool {
    let att: Vec<_> = targets.iter().filter(|g| g.a4_attempted).collect();
    !att.is_empty() && att.iter().all(|g| g.a4_ok)
}
pub fn h_img(targets: &[ModelA4]) -> bool {
    let attempted: Vec<_> = targets.iter().filter(|g| g.img_attempted).collect();
    !attempted.is_empty() && attempted.iter().all(|g| g.img_product)
}
pub fn h_desc(targets: &[ModelA4]) -> bool {
    let attempted: Vec<_> = targets.iter().filter(|g| g.img_attempted).collect();
    !attempted.is_empty() && attempted.iter().all(|g| g.img_descended)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seed_pins() {
        assert_eq!(MASTER_SEED_HEX.len(), 64);
        assert_eq!(ARM_A_U64, 5_955_913_157_441_085_839);
        assert_eq!(ISO_TARGETS[1], (11, 3, 4));
        assert_eq!(SYM_CONTROLS[1], (13, 5, 26));
        assert_eq!(panel_len(), 5);
        assert_eq!(EX44_PRIME, 109);
        assert_eq!(dupont_of_mask(FULL_MASK), 14);
    }

    #[test]
    fn example44_identities() {
        assert!(h_ctrl_identities());
        assert!(!lab_double_matches_paper());
        assert!(!h_magma());
    }

    #[test]
    fn t_empty_is_theta14() {
        assert_eq!(dupont_of_mask(FULL_MASK), 14);
        assert_eq!(dupont_of_mask(1), 10);
    }

    #[test]
    fn a4_ylm_or_named_stop() {
        let c = a4_cached();
        assert!(c.n_roots_fp2 == 5 || c.missing.contains("does not split"));
        assert!(c.points_ok || c.missing.contains("Mumford"));
    }
}
