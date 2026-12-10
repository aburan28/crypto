//! Thomae fourth-root theta constants of a Rosenhain model of
//! Cosset–Robert Example 4.4. `[pcc:unverified]`.
//! Formulae: eprint 2011/143 §5.1–5.2, Example 4.4, Dupont Appendix A.1.
//!
//! PR #7666: A.4 `Y_{l,m}` identities hold; `n_p_hits=0` when `f_A` is a
//! pad of the published level-2 null. This crate builds `f_A` from Thomae.

use hecdlp_bad_isogeny_class_20261209::{nonsquare, squares_table};
use hecdlp_cosset_33_20261210::{ISO_TARGETS, SYM_CONTROLS};
use hecdlp_cosset_33_exec_20261210::{
    example44_mumford_order3, ker_f_tuples, lab_affine_double, lambda_times_swapped_double, proj_eq,
    EX44_DOUBLE_P, EX44_IMAGE_NULL, EX44_LAM1_CUBED, EX44_NULL, EX44_PT_P, EX44_PT_PQ, EX44_PT_Q, Th,
};
use hecdlp_cosset_fp6_20261210::ModelCossetFp6;
use hecdlp_cosset_level4_20261210::{even_proj, riemann4_n4_double, Th16, EVEN, ODD};
use hecdlp_fp2_2torsion_20261209::{roots_fp2, Fp2, E};
use std::sync::OnceLock;

pub use hecdlp_cosset_33_exec_20261210::{sample_monomial_paper, EX44_P as EX44_PRIME};

pub const STUDY: &str = "hecdlp_cosset_thomae_20261210";
pub const MASTER_SEED_HEX: &str =
    "a70b5815de3e19636860feaa37767e48174dc67e4c36f7f700d642a3eada9ee1";
pub const ARM_A_U64: u64 = 461_529_510_416_011_364;
pub const ARM_B_U64: u64 = 1_357_237_432_557_758_203;
pub const HOLDOUT_U64: u64 = 16_445_913_371_905_967_183;

const MISSING: &str = "Thomae Rosenhain fourth-roots of Example 4.4 do not match fundamental_squares of published null, or AVIsogenies Magma replay of 2.zP";

const EX44_POLY: [u64; 6] = [0, 16, 95, 24, 82, 1];
const EX44_U: [u64; 3] = [28, 53, 1];
const EX44_V: [u64; 2] = [0, 29];
const U_MASK: u8 = 0b10101;
const FULL_MASK: u8 = 0b11111;
const ETA: [(u8, u8, u8, u8); 6] = [
    (0, 0, 0, 0),
    (1, 0, 0, 0),
    (1, 0, 1, 0),
    (0, 1, 1, 0),
    (0, 1, 1, 1),
    (0, 0, 1, 1),
];
const VARIANTS: [u8; 3] = [0, 1, 2];

fn mul_p(p: u64, a: u64, b: u64) -> u64 {
    (a * b) % p
}
fn add_p(p: u64, a: u64, b: u64) -> u64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}
fn sub_p(p: u64, a: u64, b: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + p - b
    }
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

pub fn dupont_of_mask(mask: u8) -> usize {
    let (a1, a2, b1, b2) = char_of(mask ^ U_MASK);
    (8 * a2 + 4 * a1 + 2 * b2 + b1) as usize
}

fn mumford_points(f: Fp2) -> Option<((E, E), (E, E))> {
    let ur: Vec<E> = roots_fp2(
        f,
        &[f.embed(EX44_U[0]), f.embed(EX44_U[1]), f.embed(EX44_U[2])],
    );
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

/// Dupont `fundamental_squares` of a level-2 4-tuple (index `b1+2 b2+4 a1+8 a2`).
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
                    let t = mul_p(p, n[ci], n[cai]);
                    s = if (b1 * c1 + b2 * c2) % 2 == 1 {
                        sub_p(p, s, t)
                    } else {
                        add_p(p, s, t)
                    };
                }
            }
            out[b1 + 2 * b2 + 4 * a1 + 8 * a2] = s;
        }
    }
    out
}

fn fourth_roots(f: Fp2, a: E) -> Vec<E> {
    let Some(s) = f.sqrt(a) else {
        return Vec::new();
    };
    let mut out = Vec::new();
    for t in [s, f.neg(s)] {
        if let Some(r) = f.sqrt(t) {
            out.push(r);
            let n = f.neg(r);
            if n != r {
                out.push(n);
            }
        }
    }
    out.sort_by_key(|e| (e.0, e.1));
    out.dedup();
    out
}

fn r4(f: Fp2, lam: E, mu: E, nu: E) -> Option<E> {
    let den = f.mul(lam, nu);
    if f.is_zero(den) {
        return None;
    }
    Some(f.div(mu, den))
}

fn r1(f: Fp2, lam: E, mu: E, nu: E) -> Option<E> {
    let num = f.mul(mu, f.mul(f.sub(nu, f.one()), f.sub(lam, f.one())));
    let den = f.mul(f.mul(lam, nu), f.sub(mu, f.one()));
    if f.is_zero(den) {
        return None;
    }
    Some(f.div(num, den))
}

fn r2(f: Fp2, lam: E, mu: E, nu: E) -> Option<E> {
    let num = f.mul(mu, f.mul(f.sub(lam, f.one()), f.sub(nu, mu)));
    let den = f.mul(lam, f.mul(f.sub(mu, f.one()), f.sub(nu, lam)));
    if f.is_zero(den) {
        return None;
    }
    Some(f.div(num, den))
}

fn r8(f: Fp2, lam: E, mu: E, nu: E, var: u8) -> Option<E> {
    let nbase = f.mul(mu, f.mul(f.sub(nu, f.one()), f.sub(lam, mu)));
    let den_lv = f.mul(
        f.mul(lam, nu),
        f.mul(f.sub(mu, f.one()), f.sub(lam, nu)),
    );
    let den_v = f.mul(nu, f.mul(f.sub(mu, f.one()), f.sub(lam, nu)));
    match var {
        0 => {
            if f.is_zero(den_lv) {
                None
            } else {
                Some(f.div(nbase, den_lv))
            }
        }
        1 => {
            if f.is_zero(den_v) {
                None
            } else {
                Some(f.div(nbase, den_v))
            }
        }
        2 => {
            if f.is_zero(den_v) {
                None
            } else {
                Some(f.div(f.mul(mu, nbase), den_v))
            }
        }
        _ => None,
    }
}

fn reconstruct_squares(f: Fp2, th: [E; 16], lam: E, mu: E, nu: E) -> Option<[E; 16]> {
    if f.is_zero(th[0]) || f.is_zero(th[1]) || f.is_zero(lam) || f.is_zero(nu) {
        return None;
    }
    let mut sq = [f.zero(); 16];
    for i in EVEN {
        sq[i] = f.sq(th[i]);
    }
    if f.is_zero(sq[4]) {
        return None;
    }
    sq[6] = f.div(f.mul(sq[0], sq[2]), f.mul(nu, sq[4]));
    sq[12] = f.div(f.mul(sq[0], sq[8]), f.mul(lam, sq[4]));
    if f.is_zero(sq[1]) {
        return None;
    }
    sq[3] = f.div(
        f.mul(f.sub(nu, f.one()), f.mul(sq[4], sq[6])),
        sq[1],
    );
    sq[9] = f.div(
        f.mul(f.sub(lam, f.one()), f.mul(sq[4], sq[12])),
        sq[1],
    );
    if f.is_zero(sq[12]) {
        return None;
    }
    let num15 = f.sub(f.mul(sq[0], sq[3]), f.mul(sq[1], sq[2]));
    sq[15] = f.div(num15, sq[12]);
    let _ = mu;
    Some(sq)
}

fn inverse_rosenhain(f: Fp2, sq: &[E; 16]) -> Option<(E, E, E)> {
    let den_l = f.mul(sq[4], sq[12]);
    let den_m = f.mul(sq[12], sq[6]);
    let den_n = f.mul(sq[6], sq[4]);
    if f.is_zero(den_l) || f.is_zero(den_m) || f.is_zero(den_n) {
        return None;
    }
    let lam = f.div(f.mul(sq[0], sq[8]), den_l);
    let mu = f.div(f.mul(sq[8], sq[2]), den_m);
    let nu = f.div(f.mul(sq[2], sq[0]), den_n);
    Some((lam, mu, nu))
}

fn squares_proj_eq(f: Fp2, a: &[E; 16], b: &[u64; 16]) -> bool {
    let mut ratio: Option<E> = None;
    for &i in &EVEN {
        let ai = a[i];
        let bi = f.embed(b[i]);
        if f.is_zero(ai) {
            if !f.is_zero(bi) {
                return false;
            }
            continue;
        }
        if f.is_zero(bi) {
            return false;
        }
        let r = f.div(ai, bi);
        match ratio {
            None => ratio = Some(r),
            Some(old) if old != r => return false,
            _ => {}
        }
    }
    for &i in &ODD {
        if !f.is_zero(a[i]) || b[i] != 0 {
            return false;
        }
    }
    ratio.is_some()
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
    u_poly: &[E; 3],
) -> Option<[E; 16]> {
    let mut tk = [f.zero(); 6];
    for k in 1..=5 {
        let uak = f.add(
            u_poly[0],
            f.add(f.mul(u_poly[1], roots[k - 1]), f.mul(u_poly[2], f.sq(roots[k - 1]))),
        );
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
        let y = hecdlp_cosset_a4_20261210::y_lm(f, p1, p2, al, am)?;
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

fn th16_to_fp(x: [E; 16]) -> Option<Th16> {
    let mut o = [0u64; 16];
    for i in 0..16 {
        o[i] = to_fp(x[i])?;
    }
    Some(o)
}

fn affine_phi(f: Fp2, x: E, a0: E, alpha: E) -> E {
    f.mul(alpha, f.sub(x, a0))
}

fn map_point_affine(f: Fp2, pt: (E, E), a0: E, alpha: E) -> (E, E) {
    (affine_phi(f, pt.0, a0, alpha), pt.1)
}

fn rosenhain_poly(f: Fp2, lam: E, mu: E, nu: E) -> [E; 6] {
    let roots = [f.zero(), f.one(), lam, mu, nu];
    let mut acc = vec![f.one()];
    for r in roots {
        let mut nxt = vec![f.zero(); acc.len() + 1];
        for (i, &c) in acc.iter().enumerate() {
            nxt[i] = f.add(nxt[i], f.neg(f.mul(c, r)));
            nxt[i + 1] = f.add(nxt[i + 1], c);
        }
        acc = nxt;
    }
    let mut poly = [f.zero(); 6];
    for (i, &c) in acc.iter().enumerate() {
        if i < 6 {
            poly[i] = c;
        }
    }
    poly
}

fn twist_k(f: Fp2, p1: (E, E), p2: (E, E), poly: &[E; 6]) -> Option<E> {
    let fx1 = eval_poly_e(f, poly, p1.0);
    let fx2 = eval_poly_e(f, poly, p2.0);
    if f.is_zero(fx1) || f.is_zero(fx2) {
        return None;
    }
    let k1 = f.div(f.sq(p1.1), fx1);
    let k2 = f.div(f.sq(p2.1), fx2);
    if k1 != k2 {
        return None;
    }
    Some(k1)
}

fn eval_poly_e(f: Fp2, poly: &[E], x: E) -> E {
    let mut acc = f.zero();
    let mut xp = f.one();
    for &c in poly {
        acc = f.add(acc, f.mul(c, xp));
        xp = f.mul(xp, x);
    }
    acc
}

fn both_sqrts(f: Fp2, a: E) -> Vec<E> {
    match f.sqrt(a) {
        None => Vec::new(),
        Some(s) if f.is_zero(s) => vec![s],
        Some(s) => {
            let n = f.neg(s);
            if s.0 < n.0 || (s.0 == n.0 && s.1 <= n.1) {
                vec![s, n]
            } else {
                vec![n, s]
            }
        }
    }
}

fn apply_remaining_signs(f: Fp2, mut th: [E; 16], sq: &[E; 16], signs: u8) -> Option<[E; 16]> {
    const REST: [usize; 5] = [3, 6, 9, 12, 15];
    for (k, &i) in REST.iter().enumerate() {
        let roots = both_sqrts(f, sq[i]);
        if roots.is_empty() {
            return None;
        }
        let idx = if (signs >> k) & 1 == 1 && roots.len() > 1 {
            1
        } else {
            0
        };
        th[i] = roots[idx];
    }
    Some(th)
}

#[derive(Clone, Debug, Default)]
pub struct ThomaeCtrl {
    pub n_roots_fp2: usize,
    pub n_roots_fp: usize,
    pub points_ok: bool,
    pub ylm_ok: bool,
    pub n_models: usize,
    pub n_numberings: usize,
    pub n_twist_fail: usize,
    pub n_qr: usize,
    pub n_need_fp4: usize,
    pub n_rosenhain: usize,
    pub n_null_hits: usize,
    pub n_p_hits: usize,
    pub n_double_hits: usize,
    pub variant_hit: Option<u8>,
    pub p_hit: Option<String>,
    pub double_hit: Option<String>,
    pub missing: &'static str,
}

/// Exhaustive Thomae/Rosenhain search on Example 4.4 (frozen bounds).
pub fn thomae_example44() -> ThomaeCtrl {
    let p = EX44_PRIME;
    let is_sq = squares_table(p);
    let nr = nonsquare(p, &is_sq);
    let f = Fp2::new(p, nr);
    let curve_e: Vec<E> = EX44_POLY.iter().map(|&c| f.embed(c)).collect();
    let roots_all = roots_fp2(f, &curve_e);
    let mut ctrl = ThomaeCtrl {
        n_roots_fp2: roots_all.len(),
        n_roots_fp: roots_all.iter().filter(|r| in_fp(**r)).count(),
        n_models: 120,
        missing: MISSING,
        ..ThomaeCtrl::default()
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
    ctrl.ylm_ok = hecdlp_cosset_a4_20261210::v_identities(f, &base, pt1, pt2);
    let mut n_distinct = 0usize;
    for i in 0..5 {
        if (0..i).all(|j| base[j] != base[i]) {
            n_distinct += 1;
        }
    }
    if n_distinct != 5 {
        ctrl.missing = "Example 4.4 quintic roots are not five distinct F_p2 elements";
        return ctrl;
    }
    let target_sq = fundamental_squares(p, EX44_NULL);
    let idx = [0usize, 1, 2, 3, 4];
    'models: for &i0 in &idx {
        for &i1 in &idx {
            if i1 == i0 {
                continue;
            }
            {
                let mut rest = Vec::new();
                for &j in &idx {
                    if j != i0 && j != i1 {
                        rest.push(j);
                    }
                }
                if rest.len() != 3 {
                    continue;
                }
                let a0 = base[i0];
                let a1 = base[i1];
                let den_a = f.sub(a1, a0);
                if f.is_zero(den_a) {
                    continue;
                }
                let alpha = f.inv(den_a);
                if f.is_zero(alpha) {
                    continue;
                }
                let q1 = map_point_affine(f, pt1, a0, alpha);
                let q2 = map_point_affine(f, pt2, a0, alpha);
                let mut perm = [0usize, 1, 2];
                loop {
                    let lam = affine_phi(f, base[rest[perm[0]]], a0, alpha);
                    let mu = affine_phi(f, base[rest[perm[1]]], a0, alpha);
                    let nu = affine_phi(f, base[rest[perm[2]]], a0, alpha);
                    if f.is_zero(lam)
                        || f.is_zero(mu)
                        || f.is_zero(nu)
                        || lam == f.one()
                        || mu == f.one()
                        || nu == f.one()
                        || lam == mu
                        || lam == nu
                        || mu == nu
                    {
                        if !next_perm3(&mut perm) {
                            break;
                        }
                        continue;
                    }
                    ctrl.n_numberings += 1;
                    let mut ros1 = None;
                    let mut ros2 = None;
                    let mut u_poly = [f.zero(), f.zero(), f.one()];
                    let rpoly = rosenhain_poly(f, lam, mu, nu);
                    if let Some(k) = twist_k(f, q1, q2, &rpoly) {
                        if let Some(sk) = f.sqrt(k) {
                            let r1p = (q1.0, f.div(q1.1, sk));
                            let r2p = (q2.0, f.div(q2.1, sk));
                            u_poly = [
                                f.mul(r1p.0, r2p.0),
                                f.neg(f.add(r1p.0, r2p.0)),
                                f.one(),
                            ];
                            ros1 = Some(r1p);
                            ros2 = Some(r2p);
                        } else {
                            ctrl.n_twist_fail += 1;
                        }
                    } else {
                        ctrl.n_twist_fail += 1;
                    }
                    let roots = [f.zero(), f.one(), lam, mu, nu];
                    for var in VARIANTS {
                        let Some(p4) = r4(f, lam, mu, nu) else {
                            continue;
                        };
                        let Some(p1v) = r1(f, lam, mu, nu) else {
                            continue;
                        };
                        let Some(p2v) = r2(f, lam, mu, nu) else {
                            continue;
                        };
                        let Some(p8) = r8(f, lam, mu, nu, var) else {
                            continue;
                        };
                        let fr4 = fourth_roots(f, p4);
                        let fr1 = fourth_roots(f, p1v);
                        let fr2 = fourth_roots(f, p2v);
                        let fr8 = fourth_roots(f, p8);
                        if fr4.is_empty() || fr1.is_empty() || fr2.is_empty() || fr8.is_empty() {
                            ctrl.n_need_fp4 += 1;
                            continue;
                        }
                        ctrl.n_qr += 1;
                        for &t4 in &fr4 {
                            for &t1 in &fr1 {
                                for &t2 in &fr2 {
                                    for &t8 in &fr8 {
                                        let mut th = [f.zero(); 16];
                                        th[0] = f.one();
                                        th[1] = t1;
                                        th[2] = t2;
                                        th[4] = t4;
                                        th[8] = t8;
                                        let Some(sq) = reconstruct_squares(f, th, lam, mu, nu)
                                        else {
                                            continue;
                                        };
                                        let Some((il, im, inn)) = inverse_rosenhain(f, &sq) else {
                                            continue;
                                        };
                                        if il != lam || im != mu || inn != nu {
                                            continue;
                                        }
                                        ctrl.n_rosenhain += 1;
                                        if squares_proj_eq(f, &sq, &target_sq) {
                                            ctrl.n_null_hits += 1;
                                            if ctrl.variant_hit.is_none() {
                                                ctrl.variant_hit = Some(var);
                                            }
                                            if ctrl.n_null_hits > 32 || ctrl.n_double_hits > 0 {
                                                continue;
                                            }
                                            let (Some(r1p), Some(r2p)) = (ros1, ros2) else {
                                                continue;
                                            };
                                            for signs in 0..32u8 {
                                                let Some(null) =
                                                    apply_remaining_signs(f, th, &sq, signs)
                                                else {
                                                    continue;
                                                };
                                                for tsign in 0..32u8 {
                                                    for csign in [f.one(), f.neg(f.one())] {
                                                        let Some(pt) = fill_point(
                                                            f, &roots, r1p, r2p, null, tsign,
                                                            csign, f.one(), &u_poly,
                                                        ) else {
                                                            continue;
                                                        };
                                                        let Some(pt_fp) = th16_to_fp(pt) else {
                                                            continue;
                                                        };
                                                        let ep = even_proj(pt_fp);
                                                        if hits_p(p, ep) {
                                                            ctrl.n_p_hits += 1;
                                                            if ctrl.p_hit.is_none() {
                                                                ctrl.p_hit = Some(format!(
                                                                    "var{var}-s{signs}-t{tsign}-P:{ep:?}"
                                                                ));
                                                            }
                                                            if ctrl.n_p_hits <= 32 {
                                                                if let Some(nl) = th16_to_fp(null) {
                                                                    if let Some(dbl) =
                                                                        riemann4_n4_double(p, nl, pt_fp)
                                                                    {
                                                                        let de = even_proj(dbl);
                                                                        if hits_double(p, de) {
                                                                            ctrl.n_double_hits += 1;
                                                                            ctrl.double_hit = Some(format!(
                                                                                "var{var}-s{signs}-t{tsign}-2P:{de:?}"
                                                                            ));
                                                                            break 'models;
                                                                        }
                                                                    }
                                                                }
                                                            }
                                                        }
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                    if !next_perm3(&mut perm) {
                        break;
                    }
                }
            }
        }
    }
    if ctrl.n_double_hits > 0 {
        ctrl.missing = "Thomae A.4 recovered 2.zP; kernel 9-tuple DiffAdd of Q, P+Q still missing";
    } else if ctrl.n_p_hits > 0 {
        ctrl.missing = "Thomae A.4 16-tuple even-projects to published P; Riemann (4) double misses 2.zP";
    } else if ctrl.n_null_hits > 0 {
        ctrl.missing = "Thomae null matches fundamental_squares; A.4 from that null misses published P";
    } else if ctrl.n_rosenhain > 0 {
        ctrl.missing = "Thomae Rosenhain inverse holds; no 16-tuple squares match fundamental_squares of published null";
    } else if ctrl.n_qr > 0 {
        ctrl.missing = "Thomae fourth-roots exist in F_p2; inverse Rosenhain never recovered (lambda, mu, nu)";
    } else if ctrl.n_need_fp4 > 0 {
        ctrl.missing = "Thomae fourth-powers of Example 4.4 Rosenhain models are not QR in F_p2 (need F_p4)";
    } else if ctrl.n_numberings > 0 {
        ctrl.missing = "Rosenhain numberings exist but Thomae fourth-powers were never QR in F_p2";
    } else {
        ctrl.missing = "no Rosenhain numbering of Example 4.4 roots with distinct (0,1,lambda,mu,nu)";
    }
    ctrl
}

fn next_perm3(a: &mut [usize; 3]) -> bool {
    let mut i = 2usize;
    while i > 0 && a[i - 1] >= a[i] {
        i -= 1;
    }
    if i == 0 {
        return false;
    }
    let mut j = 2;
    while a[j] <= a[i - 1] {
        j -= 1;
    }
    a.swap(i - 1, j);
    a[i..].reverse();
    true
}

pub fn thomae_cached() -> &'static ThomaeCtrl {
    static C: OnceLock<ThomaeCtrl> = OnceLock::new();
    C.get_or_init(thomae_example44)
}

pub fn h_ylm() -> bool {
    thomae_cached().ylm_ok || hecdlp_cosset_a4_20261210::h_ylm()
}

pub fn h_thomae() -> bool {
    thomae_cached().n_null_hits > 0
}

pub fn h_rosenhain() -> bool {
    thomae_cached().n_rosenhain > 0
}

pub fn h_ctrl_double() -> bool {
    thomae_cached().n_double_hits > 0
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
        && example44_alg43_image().is_some_and(|img| proj_eq(EX44_PRIME, img, EX44_IMAGE_NULL))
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
    let _ = (EX44_PT_Q, EX44_PT_PQ, EX44_IMAGE_NULL, EVEN, ODD);
    None
}

pub fn missing_step() -> &'static str {
    thomae_cached().missing
}

#[derive(Clone, Debug)]
pub struct ModelThomae {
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

impl From<&ModelCossetFp6> for ModelThomae {
    fn from(g: &ModelCossetFp6) -> Self {
        ModelThomae {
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

fn attempt_img(g: &ModelCossetFp6, ctrl: &ThomaeCtrl) -> ModelThomae {
    let mut m = ModelThomae::from(g);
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

pub fn scan_all() -> (Vec<ModelThomae>, Vec<ModelThomae>) {
    assert_eq!(ISO_TARGETS.len(), 3);
    assert_eq!(SYM_CONTROLS.len(), 2);
    let ctrl = thomae_cached();
    let (t, c) = hecdlp_cosset_fp6_20261210::scan_all();
    let targets: Vec<_> = t.iter().map(|g| attempt_img(g, ctrl)).collect();
    let controls: Vec<_> = c
        .iter()
        .map(|g| {
            let mut m = ModelThomae::from(g);
            m.img_attempted = false;
            m.ylm_ok = ctrl.ylm_ok;
            m.missing = "symplectic-control";
            m
        })
        .collect();
    (targets, controls)
}

pub fn h_enum(rows: &[ModelThomae]) -> bool {
    rows.iter().all(|g| g.jac_enum == g.weil_jac)
}
pub fn h_pos(targets: &[ModelThomae]) -> bool {
    targets
        .iter()
        .all(|g| g.rank3 == 2 && g.isotropic && g.jac3 == 9)
}
pub fn h_neg(controls: &[ModelThomae]) -> bool {
    controls
        .iter()
        .all(|g| g.rank3 == 2 && !g.isotropic && g.role.contains("symplectic"))
}
pub fn h_theta2(targets: &[ModelThomae]) -> bool {
    targets.iter().all(|g| g.theta2 && g.n_split == 15)
}
pub fn h_a4(targets: &[ModelThomae]) -> bool {
    let att: Vec<_> = targets.iter().filter(|g| g.a4_attempted).collect();
    !att.is_empty() && att.iter().all(|g| g.a4_ok)
}
pub fn h_img(targets: &[ModelThomae]) -> bool {
    let attempted: Vec<_> = targets.iter().filter(|g| g.img_attempted).collect();
    !attempted.is_empty() && attempted.iter().all(|g| g.img_product)
}
pub fn h_desc(targets: &[ModelThomae]) -> bool {
    let attempted: Vec<_> = targets.iter().filter(|g| g.img_attempted).collect();
    !attempted.is_empty() && attempted.iter().all(|g| g.img_descended)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seed_pins() {
        assert_eq!(MASTER_SEED_HEX.len(), 64);
        assert_eq!(ARM_A_U64, 461_529_510_416_011_364);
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
    fn published_null_even_squares_nonzero() {
        let sq = fundamental_squares(EX44_PRIME, EX44_NULL);
        for &i in &EVEN {
            assert_ne!(sq[i], 0, "even square {i} vanished");
        }
        for &i in &ODD {
            assert_eq!(sq[i], 0, "odd square {i} nonzero");
        }
    }

    #[test]
    fn thomae_or_named_stop() {
        let c = thomae_cached();
        assert!(c.n_roots_fp2 == 5 || c.missing.contains("does not split"));
        assert!(c.points_ok || c.missing.contains("Mumford"));
    }

    #[test]
    fn one_mobius_is_nondegenerate() {
        let p = EX44_PRIME;
        let is_sq = squares_table(p);
        let nr = nonsquare(p, &is_sq);
        let f = Fp2::new(p, nr);
        let curve_e: Vec<E> = EX44_POLY.iter().map(|&c| f.embed(c)).collect();
        let roots = roots_fp2(f, &curve_e);
        assert_eq!(roots.len(), 5);
        let a0 = roots[0];
        let a1 = roots[1];
        let ainf = roots[2];
        let den = f.sub(a1, a0);
        assert!(!f.is_zero(den), "a0={a0:?} a1={a1:?} ainf={ainf:?}");
        let alpha = f.inv(den);
        let r = roots[3];
        let s = roots[4];
        let lam = affine_phi(f, r, a0, alpha);
        let mu = affine_phi(f, s, a0, alpha);
        assert!(!f.is_zero(lam), "roots={roots:?} alpha={alpha:?} lam={lam:?}");
        assert!(!f.is_zero(mu));
        assert_ne!(lam, mu);
        assert_ne!(lam, f.one());
    }
}
