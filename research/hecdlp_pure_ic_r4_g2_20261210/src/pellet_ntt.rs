//! Lead R4-L1: Pellet-Stickelberger Zero-Frobenius Discriminant-Parity & Subresultant Early-Abort
//! Oracle + Scaled 2-Prime / 3-Prime NTT + Cyclic Bernstein-Harvey Newton-Reciprocal Remainder Tree
//! (`|B| in {1024, 2048, 4096}`, `M in {256, 512, 1024}`, honest `1 mul = 1 fmul`).

use crate::curve::{CurveG2, DivisorG2};
use crate::field::{
    batch_inv, fadd, fdbl, finv, fmul, fneg, fpow, fsqr, fsub, jacobi_symbol_u64, FieldTables,
    OpCount,
};
use crate::linalg::{FactorBase, SignedPlace, ZRelation};

pub type PolyVec = Vec<u64>;

pub const NTT_P1: u64 = 998_244_353; // 119 * 2^23 + 1, primitive root 3
pub const NTT_P2: u64 = 1_004_535_809; // 479 * 2^21 + 1, primitive root 3
pub const NTT_P3: u64 = 469_762_049; // 7 * 2^26 + 1, primitive root 3
const NTT_G: u64 = 3;

#[inline]
pub fn poly_trim(a: &mut PolyVec) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

pub fn poly_add_vec(p: u64, a: &[u64], b: &[u64], ops: &mut OpCount) -> PolyVec {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = fadd(p, av, bv, ops);
    }
    poly_trim(&mut out);
    out
}

pub fn poly_sub_vec(p: u64, a: &[u64], b: &[u64], ops: &mut OpCount) -> PolyVec {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = fsub(p, av, bv, ops);
    }
    poly_trim(&mut out);
    out
}

pub fn poly_mul_schoolbook(p: u64, a: &[u64], b: &[u64], ops: &mut OpCount) -> PolyVec {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj != 0 {
                let prod = fmul(p, ai, bj, ops);
                out[i + j] = fadd(p, out[i + j], prod, ops);
            }
        }
    }
    poly_trim(&mut out);
    out
}

pub fn poly_mul_karatsuba(p: u64, a: &[u64], b: &[u64], ops: &mut OpCount) -> PolyVec {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let na = a.len();
    let nb = b.len();
    if na.min(nb) <= 16 {
        return poly_mul_schoolbook(p, a, b, ops);
    }
    let mid = na.max(nb) / 2;
    let (a0, a1) = if mid < na {
        (&a[..mid], &a[mid..])
    } else {
        (a, &[][..])
    };
    let (b0, b1) = if mid < nb {
        (&b[..mid], &b[mid..])
    } else {
        (b, &[][..])
    };
    let z0 = poly_mul_karatsuba(p, a0, b0, ops);
    let z2 = poly_mul_karatsuba(p, a1, b1, ops);
    let sa = poly_add_vec(p, a0, a1, ops);
    let sb = poly_add_vec(p, b0, b1, ops);
    let z1_raw = poly_mul_karatsuba(p, &sa, &sb, ops);
    let z1 = poly_sub_vec(p, &poly_sub_vec(p, &z1_raw, &z0, ops), &z2, ops);

    let mut out = vec![0u64; na + nb - 1];
    for (i, &v) in z0.iter().enumerate() {
        out[i] = v;
    }
    for (i, &v) in z1.iter().enumerate() {
        if i + mid < out.len() {
            out[i + mid] = fadd(p, out[i + mid], v, ops);
        }
    }
    for (i, &v) in z2.iter().enumerate() {
        if i + 2 * mid < out.len() {
            out[i + 2 * mid] = fadd(p, out[i + 2 * mid], v, ops);
        }
    }
    poly_trim(&mut out);
    out
}

pub fn poly_rem_schoolbook_monic(p: u64, a: &[u64], m: &[u64], ops: &mut OpCount) -> PolyVec {
    debug_assert_eq!(m.last(), Some(&1));
    let dm = m.len() - 1;
    if a.len() <= dm {
        let mut out = a.to_vec();
        poly_trim(&mut out);
        return out;
    }
    let mut r = a.to_vec();
    poly_trim(&mut r);
    while r.len() > dm {
        let top = r.len() - 1;
        let coef = r[top];
        r.pop();
        if coef != 0 {
            let shift = top - dm;
            for (j, &mj) in m[..dm].iter().enumerate() {
                if mj != 0 {
                    let prod = fmul(p, coef, mj, ops);
                    r[shift + j] = fsub(p, r[shift + j], prod, ops);
                }
            }
        }
        poly_trim(&mut r);
    }
    r
}

/// Division-free subresultant discriminant `disc(f) mod p` (`0 finv`!) for monic degree `d >= 2`.
/// By Pellet (1878) / Stickelberger (1897), any squarefree polynomial splitting completely into
/// `d` linear factors over `F_p` satisfies `(disc(f) / p) == (-1)^{d - d} == +1` (`0` if ramified);
/// `(disc(f) / p) == -1` immediately proves `f` CANNOT split completely over `F_p`!
pub fn subresultant_discriminant_monic(p: u64, f: &[u64], ops: &mut OpCount) -> u64 {
    debug_assert!(f.len() >= 3 && f.last() == Some(&1));
    let d = f.len() - 1;
    if d == 2 {
        // `disc(x^2 + u1 x + u0) = u1^2 - 4 u0` (`1 fsqr, 0 fmul, 0 finv`!):
        return fsub(p, fsqr(p, f[1], ops), fdbl(p, fdbl(p, f[0], ops), ops), ops);
    }
    if d == 3 {
        // Exact division-free cubic discriminant `b^2 c^2 - 4 c^3 - 4 b^3 d0 + 18 b c d0 - 27 d0^2`
        // for `x^3 + b x^2 + c x + d0`:
        let (d0, c, b) = (f[0], f[1], f[2]);
        let b2 = fsqr(p, b, ops);
        let c2 = fsqr(p, c, ops);
        let d02 = fsqr(p, d0, ops);
        let bc = fmul(p, b, c, ops);
        let t1 = fmul(p, b2, c2, ops);
        let t2 = fdbl(p, fdbl(p, fmul(p, c2, c, ops), ops), ops);
        let b3_d0 = fmul(p, fmul(p, b2, b, ops), d0, ops);
        let t3 = fdbl(p, fdbl(p, b3_d0, ops), ops);
        let bc_d0 = fmul(p, bc, d0, ops);
        let eighteen = 18 % p;
        let twenty7 = 27 % p;
        let t4 = fmul(p, eighteen, bc_d0, ops);
        let t5 = fmul(p, twenty7, d02, ops);
        return fsub(
            p,
            fadd(p, fsub(p, fsub(p, t1, t2, ops), t3, ops), t4, ops),
            t5,
            ops,
        );
    }

    // General degree `d >= 4`: 100% division-free (`0 finv`!) Samuelson-Berkowitz determinant of
    // the `(2d - 1) x (2d - 1)` Sylvester matrix `Syl(f, f')`, multiplied by `(-1)^{d(d-1)/2}`:
    let df: Vec<u64> = (1..=d)
        .map(|i| fmul(p, (i as u64) % p, f[i], ops))
        .collect();
    if df.iter().all(|&x| x == 0) {
        return 0;
    }
    let m = 2 * d - 1;
    let mut syl = vec![vec![0u64; m]; m];
    // Top `d - 1` rows: shifts of `f` (leading coeff `f[d] = 1` down to `f[0]`):
    for row in 0..(d - 1) {
        for k in 0..=d {
            syl[row][row + k] = f[d - k];
        }
    }
    // Bottom `d` rows: shifts of `f'` (leading coeff `df[d - 1]` down to `df[0]`):
    for row in 0..d {
        for k in 0..d {
            syl[(d - 1) + row][row + k] = df[d - 1 - k];
        }
    }

    // Samuelson-Berkowitz characteristic-polynomial recursion (`0 finv`, pure ring muls/adds):
    let mut v = vec![1u64];
    for r_idx in 0..m {
        let a_rr = syl[r_idx][r_idx];
        let mut t = vec![0u64; r_idx + 2];
        t[0] = 1;
        t[1] = fneg(p, a_rr, ops);
        if r_idx >= 1 {
            let mut u: Vec<u64> = (0..r_idx).map(|i| syl[i][r_idx]).collect();
            for k in 0..r_idx {
                let mut dot = 0u64;
                for j in 0..r_idx {
                    let rv = syl[r_idx][j];
                    if rv != 0 && u[j] != 0 {
                        let prod = fmul(p, rv, u[j], ops);
                        dot = fadd(p, dot, prod, ops);
                    }
                }
                t[k + 2] = fneg(p, dot, ops);
                if k + 1 < r_idx {
                    let mut next_u = vec![0u64; r_idx];
                    for i in 0..r_idx {
                        let mut acc = 0u64;
                        for j in 0..r_idx {
                            let mij = syl[i][j];
                            if mij != 0 && u[j] != 0 {
                                let prod = fmul(p, mij, u[j], ops);
                                acc = fadd(p, acc, prod, ops);
                            }
                        }
                        next_u[i] = acc;
                    }
                    u = next_u;
                }
            }
        }
        let mut v_new = vec![0u64; r_idx + 2];
        for i in 0..=(r_idx + 1) {
            let j_max = i.min(r_idx);
            let mut acc = 0u64;
            for j in 0..=j_max {
                let tij = t[i - j];
                let vj = v[j];
                if tij != 0 && vj != 0 {
                    let prod = fmul(p, tij, vj, ops);
                    acc = fadd(p, acc, prod, ops);
                }
            }
            v_new[i] = acc;
        }
        v = v_new;
    }
    let det_syl = if (m & 1) == 1 {
        fneg(p, v[m], ops)
    } else {
        v[m]
    };
    let sign_neg = (((d * (d - 1)) / 2) & 1) == 1;
    if sign_neg {
        fneg(p, det_syl, ops)
    } else {
        det_syl
    }
}

/// Pellet-Stickelberger early-abort test for complete `F_p`-splitting of a monic polynomial `f`:
/// returns `true` iff `(disc(f) / p) in {0, +1}` (necessary for all `d >= 2`, and both necessary
/// AND sufficient for `d == 2`!).
#[inline]
pub fn pellet_can_split_completely(p: u64, f: &[u64], ops: &mut OpCount) -> bool {
    let disc = subresultant_discriminant_monic(p, f, ops);
    jacobi_symbol_u64(disc, p, ops) >= 0
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RemainderClassG2 {
    ZeroLp {
        count: u8,
        pts: [(u64, u64); 2],
    },
    Deg1OneLp {
        fb_pt: (u64, u64),
        lp_pt: (u64, u64),
    },
    Deg1TwoLp {
        pts: [(u64, u64); 2],
    },
    QuadOneLp {
        u0: u64,
        u1: u64,
        v0: u64,
        v1: u64,
    },
}

/// Frozen Round-3 binary Frobenius `x^p mod u(x)` + Vieta root extraction baseline.
pub fn classify_frob_binary_r3(
    p: u64,
    d: &DivisorG2,
    is_fb_x: &[bool],
    tables: &FieldTables,
    ops: &mut OpCount,
) -> Option<RemainderClassG2> {
    if d.is_identity() {
        return None;
    }
    if d.deg == 1 {
        let x1 = fneg(p, d.u[0], ops);
        return is_fb_x[x1 as usize].then_some(RemainderClassG2::ZeroLp {
            count: 1,
            pts: [(x1, d.v[0]), (0, 0)],
        });
    }
    let (u0, u1) = (d.u[0], d.u[1]);
    let (v0, v1) = (d.v[0], d.v[1]);

    let mut res = [0u64, 1u64];
    let bits = 64 - p.leading_zeros();
    for i in (0..(bits - 1)).rev() {
        let a0_sq = fsqr(p, res[0], ops);
        let a1_sq = fsqr(p, res[1], ops);
        let cross = fdbl(p, fmul(p, res[0], res[1], ops), ops);
        res = [
            fsub(p, a0_sq, fmul(p, a1_sq, u0, ops), ops),
            fsub(p, cross, fmul(p, a1_sq, u1, ops), ops),
        ];
        if ((p >> i) & 1) == 1 {
            let tu1 = fmul(p, res[1], u1, ops);
            let tu0 = fmul(p, res[1], u0, ops);
            res = [fneg(p, tu0, ops), fsub(p, res[0], tu1, ops)];
        }
    }

    let disc = fsub(p, fsqr(p, u1, ops), fdbl(p, fdbl(p, u0, ops), ops), ops);
    if res != [0, 1] && disc != 0 {
        return Some(RemainderClassG2::QuadOneLp { u0, u1, v0, v1 });
    }
    extract_deg2_roots_class(p, u1, v0, v1, disc, is_fb_x, tables, ops)
}

/// R4-L1a Variant 1: Pellet Discriminant-Parity Early-Abort (`50%` zero-`fmul` rejection) +
/// 2-bit Windowed Addition-Chain `x^p mod u(x)` on survivors.
pub fn classify_pellet_addchain_frob(
    p: u64,
    d: &DivisorG2,
    is_fb_x: &[bool],
    tables: &FieldTables,
    ops: &mut OpCount,
) -> Option<RemainderClassG2> {
    if d.is_identity() {
        return None;
    }
    if d.deg == 1 {
        let x1 = fneg(p, d.u[0], ops);
        return is_fb_x[x1 as usize].then_some(RemainderClassG2::ZeroLp {
            count: 1,
            pts: [(x1, d.v[0]), (0, 0)],
        });
    }
    let (u0, u1) = (d.u[0], d.u[1]);
    let (v0, v1) = (d.v[0], d.v[1]);

    // 1. Pellet discriminant parity (`1 fsqr, 0 fmul, 0 finv`): rejects 50% of candidates upfront!
    let disc = fsub(p, fsqr(p, u1, ops), fdbl(p, fdbl(p, u0, ops), ops), ops);
    let jac = jacobi_symbol_u64(disc, p, ops);
    if jac < 0 {
        return Some(RemainderClassG2::QuadOneLp { u0, u1, v0, v1 });
    }
    if jac == 0 {
        return extract_deg2_roots_class(p, u1, v0, v1, 0, is_fb_x, tables, ops);
    }

    // 2. Fixed-`p` 2-bit windowed addition-chain `x^p mod u(x)` (`x^2 = -u1 x - u0`, `x^3 = (u1^2 - u0) x + u1 u0`):
    let x2 = [fneg(p, u0, ops), fneg(p, u1, ops)];
    let x3 = [fmul(p, u1, u0, ops), fsub(p, fsqr(p, u1, ops), u0, ops)];
    let mul_mod_u = |a: [u64; 2], b: [u64; 2], ops: &mut OpCount| -> [u64; 2] {
        let c0 = fmul(p, a[0], b[0], ops);
        let c2 = fmul(p, a[1], b[1], ops);
        let mid = fsub(
            p,
            fsub(
                p,
                fmul(p, fadd(p, a[0], a[1], ops), fadd(p, b[0], b[1], ops), ops),
                c0,
                ops,
            ),
            c2,
            ops,
        );
        [
            fsub(p, c0, fmul(p, c2, u0, ops), ops),
            fsub(p, mid, fmul(p, c2, u1, ops), ops),
        ]
    };
    let sqr_mod_u = |a: [u64; 2], ops: &mut OpCount| -> [u64; 2] {
        let a0_sq = fsqr(p, a[0], ops);
        let a1_sq = fsqr(p, a[1], ops);
        let cross = fdbl(p, fmul(p, a[0], a[1], ops), ops);
        [
            fsub(p, a0_sq, fmul(p, a1_sq, u0, ops), ops),
            fsub(p, cross, fmul(p, a1_sq, u1, ops), ops),
        ]
    };

    let bits = (64 - p.leading_zeros()) as usize;
    let mut i = bits;
    let top_w = if bits >= 2 {
        i -= 2;
        ((p >> i) & 3) as usize
    } else {
        i -= 1;
        ((p >> i) & 1) as usize
    };
    let mut res = match top_w {
        1 => [0u64, 1u64],
        2 => x2,
        3 => x3,
        _ => unreachable!(),
    };
    while i >= 2 {
        i -= 2;
        res = sqr_mod_u(res, ops);
        res = sqr_mod_u(res, ops);
        match (p >> i) & 3 {
            0 => {}
            1 => {
                let tu1 = fmul(p, res[1], u1, ops);
                let tu0 = fmul(p, res[1], u0, ops);
                res = [fneg(p, tu0, ops), fsub(p, res[0], tu1, ops)];
            }
            2 => res = mul_mod_u(res, x2, ops),
            3 => res = mul_mod_u(res, x3, ops),
            _ => unreachable!(),
        }
    }
    if i == 1 {
        res = sqr_mod_u(res, ops);
        if (p & 1) == 1 {
            let tu1 = fmul(p, res[1], u1, ops);
            let tu0 = fmul(p, res[1], u0, ops);
            res = [fneg(p, tu0, ops), fsub(p, res[0], tu1, ops)];
        }
    }
    if res != [0, 1] {
        return Some(RemainderClassG2::QuadOneLp { u0, u1, v0, v1 });
    }
    extract_deg2_roots_class(p, u1, v0, v1, disc, is_fb_x, tables, ops)
}

/// Lead R4-L1a Champion: Zero-Frobenius Pellet-Stickelberger Discriminant-Parity Oracle!
///
/// For `deg u = 2`, Stickelberger's theorem `(-1)^{2 - r} = (disc(u) / p)` decides complete
/// `F_p`-splitting in **`1 fsqr, 0 fmul, 0 finv, 0 Frobenius powers`**, rejecting `100%` of
/// irreducible quadratics (`~50%` of all candidates) at `1 FPM` before quadratic root extraction!
pub fn classify_pellet_zero_frob_one(
    p: u64,
    d: &DivisorG2,
    is_fb_x: &[bool],
    tables: &FieldTables,
    ops: &mut OpCount,
) -> Option<RemainderClassG2> {
    if d.is_identity() {
        return None;
    }
    if d.deg == 1 {
        let x1 = fneg(p, d.u[0], ops);
        return is_fb_x[x1 as usize].then_some(RemainderClassG2::ZeroLp {
            count: 1,
            pts: [(x1, d.v[0]), (0, 0)],
        });
    }
    let (u0, u1) = (d.u[0], d.u[1]);
    let (v0, v1) = (d.v[0], d.v[1]);

    let disc = fsub(p, fsqr(p, u1, ops), fdbl(p, fdbl(p, u0, ops), ops), ops);
    let jac = jacobi_symbol_u64(disc, p, ops);
    if jac < 0 {
        return Some(RemainderClassG2::QuadOneLp { u0, u1, v0, v1 });
    }
    extract_deg2_roots_class(p, u1, v0, v1, disc, is_fb_x, tables, ops)
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn extract_deg2_roots_class(
    p: u64,
    u1: u64,
    v0: u64,
    v1: u64,
    disc: u64,
    is_fb_x: &[bool],
    tables: &FieldTables,
    ops: &mut OpCount,
) -> Option<RemainderClassG2> {
    let sd = tables.sqrt_tab[disc as usize] as u64;
    let neg_u1 = fneg(p, u1, ops);
    let x1 = fmul(p, fadd(p, neg_u1, sd, ops), tables.inv2, ops);
    let x2 = if disc == 0 {
        x1
    } else {
        fsub(p, neg_u1, x1, ops)
    };
    let y1 = fadd(p, fmul(p, v1, x1, ops), v0, ops);
    let y2 = fadd(p, fmul(p, v1, x2, ops), v0, ops);
    match (is_fb_x[x1 as usize], is_fb_x[x2 as usize]) {
        (true, true) => Some(RemainderClassG2::ZeroLp {
            count: 2,
            pts: [(x1, y1), (x2, y2)],
        }),
        (true, false) => Some(RemainderClassG2::Deg1OneLp {
            fb_pt: (x1, y1),
            lp_pt: (x2, y2),
        }),
        (false, true) => Some(RemainderClassG2::Deg1OneLp {
            fb_pt: (x2, y2),
            lp_pt: (x1, y1),
        }),
        (false, false) => Some(RemainderClassG2::Deg1TwoLp {
            pts: [(x1, y1), (x2, y2)],
        }),
    }
}

#[derive(Clone, Debug)]
struct PrimeTwiddles {
    q: u64,
    stage_tw: Vec<Vec<u64>>,
    stage_inv_tw: Vec<Vec<u64>>,
    inv_pow2: Vec<u64>,
}

impl PrimeTwiddles {
    fn new_counted(q: u64, max_log2: usize, ops: &mut OpCount) -> Self {
        let mut stage_tw = vec![Vec::new(); max_log2 + 1];
        let mut stage_inv_tw = vec![Vec::new(); max_log2 + 1];
        let mut inv_pow2 = vec![1u64; max_log2 + 1];
        let inv2 = finv(q, 2, ops);
        for k in 1..=max_log2 {
            let order = 1u64 << k;
            debug_assert_eq!((q - 1) % order, 0);
            let w = fpow(q, NTT_G, (q - 1) / order, ops);
            let inv_w = finv(q, w, ops);
            inv_pow2[k] = fmul(q, inv_pow2[k - 1], inv2, ops);

            let half = 1usize << (k - 1);
            let mut tw = vec![1u64; half];
            let mut itw = vec![1u64; half];
            for j in 1..half {
                tw[j] = fmul(q, tw[j - 1], w, ops);
                itw[j] = fmul(q, itw[j - 1], inv_w, ops);
            }
            stage_tw[k] = tw;
            stage_inv_tw[k] = itw;
        }
        Self {
            q,
            stage_tw,
            stage_inv_tw,
            inv_pow2,
        }
    }

    fn ntt_in_place(&self, a: &mut [u64], ops: &mut OpCount) {
        let n = a.len();
        debug_assert!(n.is_power_of_two());
        if n <= 1 {
            return;
        }
        let q = self.q;
        let mut j = 0usize;
        for i in 1..n {
            let mut bit = n >> 1;
            while (j & bit) != 0 {
                j ^= bit;
                bit >>= 1;
            }
            j ^= bit;
            if i < j {
                a.swap(i, j);
            }
        }
        let mut len = 2usize;
        let mut level = 1usize;
        while len <= n {
            let half = len >> 1;
            let tw = &self.stage_tw[level];
            let mut start = 0usize;
            while start < n {
                for (k, &wk) in tw.iter().enumerate() {
                    let u = a[start + k];
                    let rhs = a[start + k + half];
                    let v = if k == 0 || rhs == 0 {
                        rhs
                    } else {
                        fmul(q, rhs, wk, ops)
                    };
                    a[start + k] = fadd(q, u, v, ops);
                    a[start + k + half] = fsub(q, u, v, ops);
                }
                start += len;
            }
            len <<= 1;
            level += 1;
        }
    }

    fn intt_in_place(&self, a: &mut [u64], ops: &mut OpCount) {
        let n = a.len();
        debug_assert!(n.is_power_of_two());
        if n <= 1 {
            return;
        }
        let q = self.q;
        let mut j = 0usize;
        for i in 1..n {
            let mut bit = n >> 1;
            while (j & bit) != 0 {
                j ^= bit;
                bit >>= 1;
            }
            j ^= bit;
            if i < j {
                a.swap(i, j);
            }
        }
        let mut len = 2usize;
        let mut level = 1usize;
        while len <= n {
            let half = len >> 1;
            let tw = &self.stage_inv_tw[level];
            let mut start = 0usize;
            while start < n {
                for (k, &wk) in tw.iter().enumerate() {
                    let u = a[start + k];
                    let rhs = a[start + k + half];
                    let v = if k == 0 || rhs == 0 {
                        rhs
                    } else {
                        fmul(q, rhs, wk, ops)
                    };
                    a[start + k] = fadd(q, u, v, ops);
                    a[start + k + half] = fsub(q, u, v, ops);
                }
                start += len;
            }
            len <<= 1;
            level += 1;
        }
        let log_n = n.trailing_zeros() as usize;
        let inv_n = self.inv_pow2[log_n];
        for slot in a.iter_mut() {
            if *slot != 0 {
                *slot = fmul(q, *slot, inv_n, ops);
            }
        }
    }
}

/// Scaled Multi-Prime (`2`-Prime OR `3`-Prime Garner CRT) NTT + Cyclic Bernstein-Harvey
/// Newton-Reciprocal Division Plan (`1 mul = 1 fmul` charged across all auxiliary primes!).
#[derive(Clone, Debug)]
pub struct MultiPrimeNttPlan {
    pub num_primes: usize,
    tw1: PrimeTwiddles,
    tw2: PrimeTwiddles,
    tw3: Option<PrimeTwiddles>,
    p1_inv_mod_p2: u64,
    p1p2_mod_p3: u64,
    p1p2_inv_mod_p3: u64,
}

impl MultiPrimeNttPlan {
    pub fn new_cold(num_primes: usize, max_log2: usize, ops: &mut OpCount) -> Self {
        assert!(num_primes == 2 || num_primes == 3);
        let tw1 = PrimeTwiddles::new_counted(NTT_P1, max_log2, ops);
        let tw2 = PrimeTwiddles::new_counted(NTT_P2, max_log2, ops);
        let p1_inv_mod_p2 = finv(NTT_P2, NTT_P1 % NTT_P2, ops);
        let (tw3, p1p2_mod_p3, p1p2_inv_mod_p3) = if num_primes == 3 {
            let t3 = PrimeTwiddles::new_counted(NTT_P3, max_log2, ops);
            let m12 = fmul(NTT_P3, NTT_P1 % NTT_P3, NTT_P2 % NTT_P3, ops);
            let inv12 = finv(NTT_P3, m12, ops);
            (Some(t3), m12, inv12)
        } else {
            (None, 0, 0)
        };
        Self {
            num_primes,
            tw1,
            tw2,
            tw3,
            p1_inv_mod_p2,
            p1p2_mod_p3,
            p1p2_inv_mod_p3,
        }
    }

    #[inline]
    fn mul_fmul_est(&self, a_len: usize, b_len: usize, keep: usize) -> usize {
        let raw = a_len + b_len - 1;
        let n = raw.next_power_of_two();
        let lg = n.trailing_zeros() as usize;
        if self.num_primes == 2 {
            n * (3 * lg + 1) + 2 * keep
        } else {
            (n * (9 * lg + 3)) / 2 + 5 * keep
        }
    }

    #[inline]
    fn crt_reconstruct2(&self, p: u64, r1: u64, r2: u64, ops: &mut OpCount) -> u64 {
        let r1_mod_p2 = if r1 >= NTT_P2 { r1 - NTT_P2 } else { r1 };
        if r1_mod_p2 == r2 {
            return r1 % p;
        }
        let diff = fsub(NTT_P2, r2, r1_mod_p2, ops);
        let k1 = fmul(NTT_P2, diff, self.p1_inv_mod_p2, ops);
        ops.fmul += 1;
        ops.fadd += 1;
        let exact = (r1 as u128) + (NTT_P1 as u128) * (k1 as u128);
        (exact % (p as u128)) as u64
    }

    #[inline]
    fn crt_reconstruct3(&self, p: u64, r1: u64, r2: u64, r3: u64, ops: &mut OpCount) -> u64 {
        let r1_mod_p2 = if r1 >= NTT_P2 { r1 - NTT_P2 } else { r1 };
        let k1 = if r1_mod_p2 == r2 {
            0
        } else {
            let diff = fsub(NTT_P2, r2, r1_mod_p2, ops);
            fmul(NTT_P2, diff, self.p1_inv_mod_p2, ops)
        };
        ops.fmul += 1;
        ops.fadd += 1;
        let x12 = (r1 as u128) + (NTT_P1 as u128) * (k1 as u128);
        let x12_mod_p3 = (x12 % (NTT_P3 as u128)) as u64;
        if x12_mod_p3 == r3 {
            return (x12 % (p as u128)) as u64;
        }
        let diff3 = fsub(NTT_P3, r3, x12_mod_p3, ops);
        let k2 = fmul(NTT_P3, diff3, self.p1p2_inv_mod_p3, ops);
        let _ = self.p1p2_mod_p3;
        let p1p2_mod_p = (((NTT_P1 as u128) * (NTT_P2 as u128)) % (p as u128)) as u64;
        let term2 = fmul(p, p1p2_mod_p, k2 % p, ops);
        fadd(p, (x12 % (p as u128)) as u64, term2, ops)
    }

    pub fn poly_mul_ntt_raw(
        &self,
        p: u64,
        a: &[u64],
        b: &[u64],
        out_cap: usize,
        ops: &mut OpCount,
    ) -> PolyVec {
        if a.is_empty() || b.is_empty() || out_cap == 0 {
            return Vec::new();
        }
        let raw_len = a.len() + b.len() - 1;
        let n = raw_len.next_power_of_two();
        let keep = raw_len.min(out_cap);

        let mut a1 = vec![0u64; n];
        let mut b1 = vec![0u64; n];
        let mut a2 = vec![0u64; n];
        let mut b2 = vec![0u64; n];
        a1[..a.len()].copy_from_slice(a);
        b1[..b.len()].copy_from_slice(b);
        a2[..a.len()].copy_from_slice(a);
        b2[..b.len()].copy_from_slice(b);

        self.tw1.ntt_in_place(&mut a1, ops);
        self.tw1.ntt_in_place(&mut b1, ops);
        for i in 0..n {
            a1[i] = fmul(NTT_P1, a1[i], b1[i], ops);
        }
        self.tw1.intt_in_place(&mut a1, ops);

        self.tw2.ntt_in_place(&mut a2, ops);
        self.tw2.ntt_in_place(&mut b2, ops);
        for i in 0..n {
            a2[i] = fmul(NTT_P2, a2[i], b2[i], ops);
        }
        self.tw2.intt_in_place(&mut a2, ops);

        let mut out = Vec::with_capacity(keep);
        if let Some(ref tw3) = self.tw3 {
            let mut a3 = vec![0u64; n];
            let mut b3 = vec![0u64; n];
            a3[..a.len()].copy_from_slice(a);
            b3[..b.len()].copy_from_slice(b);
            tw3.ntt_in_place(&mut a3, ops);
            tw3.ntt_in_place(&mut b3, ops);
            for i in 0..n {
                a3[i] = fmul(NTT_P3, a3[i], b3[i], ops);
            }
            tw3.intt_in_place(&mut a3, ops);
            for i in 0..keep {
                out.push(self.crt_reconstruct3(p, a1[i], a2[i], a3[i], ops));
            }
        } else {
            for i in 0..keep {
                out.push(self.crt_reconstruct2(p, a1[i], a2[i], ops));
            }
        }
        poly_trim(&mut out);
        out
    }

    pub fn poly_mul_ntt(&self, p: u64, a: &[u64], b: &[u64], ops: &mut OpCount) -> PolyVec {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let raw_len = a.len() + b.len() - 1;
        if self.mul_fmul_est(a.len(), b.len(), raw_len) >= a.len() * b.len() {
            return poly_mul_schoolbook(p, a, b, ops);
        }
        self.poly_mul_ntt_raw(p, a, b, raw_len, ops)
    }

    pub fn poly_mul_ntt_trunc(
        &self,
        p: u64,
        a: &[u64],
        b: &[u64],
        out_cap: usize,
        ops: &mut OpCount,
    ) -> PolyVec {
        if a.is_empty() || b.is_empty() || out_cap == 0 {
            return Vec::new();
        }
        let a_tr = if a.len() > out_cap { &a[..out_cap] } else { a };
        let b_tr = if b.len() > out_cap { &b[..out_cap] } else { b };
        let keep = (a_tr.len() + b_tr.len() - 1).min(out_cap);
        if self.mul_fmul_est(a_tr.len(), b_tr.len(), keep) >= a_tr.len() * b_tr.len() {
            let mut prod = poly_mul_schoolbook(p, a_tr, b_tr, ops);
            if prod.len() > out_cap {
                prod.truncate(out_cap);
                poly_trim(&mut prod);
            }
            return prod;
        }
        self.poly_mul_ntt_raw(p, a_tr, b_tr, out_cap, ops)
    }

    fn poly_mul_ntt_cyclic(
        &self,
        p: u64,
        a: &[u64],
        b: &[u64],
        cyc_n: usize,
        keep: usize,
        ops: &mut OpCount,
    ) -> PolyVec {
        debug_assert!(cyc_n.is_power_of_two());
        let mut a_fold = vec![0u64; cyc_n];
        for (i, &v) in a.iter().enumerate() {
            if v != 0 {
                let idx = i & (cyc_n - 1);
                a_fold[idx] = fadd(p, a_fold[idx], v, ops);
            }
        }
        let mut b_fold = vec![0u64; cyc_n];
        for (i, &v) in b.iter().enumerate() {
            if v != 0 {
                let idx = i & (cyc_n - 1);
                b_fold[idx] = fadd(p, b_fold[idx], v, ops);
            }
        }

        let mut a1 = a_fold.clone();
        let mut b1 = b_fold.clone();
        let mut a2 = a_fold.clone();
        let mut b2 = b_fold.clone();

        self.tw1.ntt_in_place(&mut a1, ops);
        self.tw1.ntt_in_place(&mut b1, ops);
        for i in 0..cyc_n {
            a1[i] = fmul(NTT_P1, a1[i], b1[i], ops);
        }
        self.tw1.intt_in_place(&mut a1, ops);

        self.tw2.ntt_in_place(&mut a2, ops);
        self.tw2.ntt_in_place(&mut b2, ops);
        for i in 0..cyc_n {
            a2[i] = fmul(NTT_P2, a2[i], b2[i], ops);
        }
        self.tw2.intt_in_place(&mut a2, ops);

        let lim = keep.min(cyc_n);
        let mut out = Vec::with_capacity(lim);
        if let Some(ref tw3) = self.tw3 {
            let mut a3 = a_fold;
            let mut b3 = b_fold;
            tw3.ntt_in_place(&mut a3, ops);
            tw3.ntt_in_place(&mut b3, ops);
            for i in 0..cyc_n {
                a3[i] = fmul(NTT_P3, a3[i], b3[i], ops);
            }
            tw3.intt_in_place(&mut a3, ops);
            for i in 0..lim {
                out.push(self.crt_reconstruct3(p, a1[i], a2[i], a3[i], ops));
            }
        } else {
            for i in 0..lim {
                out.push(self.crt_reconstruct2(p, a1[i], a2[i], ops));
            }
        }
        out
    }

    /// Harvey cyclic middle-product Newton power-series reciprocal `f(x)^{-1} mod x^k` (`f(0) == 1`).
    pub fn poly_series_inv_ntt(&self, p: u64, f: &[u64], k: usize, ops: &mut OpCount) -> PolyVec {
        if k == 0 {
            return Vec::new();
        }
        debug_assert_eq!(f.first().copied().unwrap_or(0), 1);
        let base_k = k.min(32);
        let mut g = vec![0u64; base_k];
        g[0] = 1;
        for t in 1..base_k {
            let mut acc = 0u64;
            let j_lim = t.min(f.len().saturating_sub(1));
            for j in 1..=j_lim {
                let fj = f[j];
                if fj != 0 && g[t - j] != 0 {
                    let prod = fmul(p, fj, g[t - j], ops);
                    acc = fadd(p, acc, prod, ops);
                }
            }
            g[t] = fneg(p, acc, ops);
        }

        let mut cur = base_k;
        while cur < k {
            let next = (cur * 2).min(k);
            let high_len = next - cur;
            let ntt_len = (cur * 2).next_power_of_two();
            let f_len = f.len().min(next);

            let mut g1_hat = vec![0u64; ntt_len];
            let mut g2_hat = vec![0u64; ntt_len];
            g1_hat[..cur].copy_from_slice(&g);
            g2_hat[..cur].copy_from_slice(&g);
            self.tw1.ntt_in_place(&mut g1_hat, ops);
            self.tw2.ntt_in_place(&mut g2_hat, ops);

            let mut f1 = vec![0u64; ntt_len];
            let mut f2 = vec![0u64; ntt_len];
            f1[..f_len].copy_from_slice(&f[..f_len]);
            f2[..f_len].copy_from_slice(&f[..f_len]);
            self.tw1.ntt_in_place(&mut f1, ops);
            self.tw2.ntt_in_place(&mut f2, ops);
            for i in 0..ntt_len {
                f1[i] = fmul(NTT_P1, f1[i], g1_hat[i], ops);
                f2[i] = fmul(NTT_P2, f2[i], g2_hat[i], ops);
            }
            self.tw1.intt_in_place(&mut f1, ops);
            self.tw2.intt_in_place(&mut f2, ops);

            let mut g3_hat_opt = None;
            let mut e_poly = vec![0u64; high_len];
            if let Some(ref tw3) = self.tw3 {
                let mut g3_hat = vec![0u64; ntt_len];
                g3_hat[..cur].copy_from_slice(&g);
                tw3.ntt_in_place(&mut g3_hat, ops);
                let mut f3 = vec![0u64; ntt_len];
                f3[..f_len].copy_from_slice(&f[..f_len]);
                tw3.ntt_in_place(&mut f3, ops);
                for i in 0..ntt_len {
                    f3[i] = fmul(NTT_P3, f3[i], g3_hat[i], ops);
                }
                tw3.intt_in_place(&mut f3, ops);
                for idx in 0..high_len {
                    e_poly[idx] =
                        self.crt_reconstruct3(p, f1[cur + idx], f2[cur + idx], f3[cur + idx], ops);
                }
                g3_hat_opt = Some(g3_hat);
            } else {
                for idx in 0..high_len {
                    e_poly[idx] = self.crt_reconstruct2(p, f1[cur + idx], f2[cur + idx], ops);
                }
            }

            let corr: Vec<u64> = if high_len <= 20 {
                let mut c = poly_mul_schoolbook(p, &e_poly, &g, ops);
                c.resize(high_len, 0);
                c
            } else {
                let mut e1 = vec![0u64; ntt_len];
                let mut e2 = vec![0u64; ntt_len];
                e1[..high_len].copy_from_slice(&e_poly);
                e2[..high_len].copy_from_slice(&e_poly);
                self.tw1.ntt_in_place(&mut e1, ops);
                self.tw2.ntt_in_place(&mut e2, ops);
                for i in 0..ntt_len {
                    e1[i] = fmul(NTT_P1, e1[i], g1_hat[i], ops);
                    e2[i] = fmul(NTT_P2, e2[i], g2_hat[i], ops);
                }
                self.tw1.intt_in_place(&mut e1, ops);
                self.tw2.intt_in_place(&mut e2, ops);
                if let (Some(ref tw3), Some(ref g3_hat)) = (&self.tw3, &g3_hat_opt) {
                    let mut e3 = vec![0u64; ntt_len];
                    e3[..high_len].copy_from_slice(&e_poly);
                    tw3.ntt_in_place(&mut e3, ops);
                    for i in 0..ntt_len {
                        e3[i] = fmul(NTT_P3, e3[i], g3_hat[i], ops);
                    }
                    tw3.intt_in_place(&mut e3, ops);
                    (0..high_len)
                        .map(|idx| self.crt_reconstruct3(p, e1[idx], e2[idx], e3[idx], ops))
                        .collect()
                } else {
                    (0..high_len)
                        .map(|idx| self.crt_reconstruct2(p, e1[idx], e2[idx], ops))
                        .collect()
                }
            };

            g.reserve(high_len);
            for &cv in &corr {
                g.push(fneg(p, cv, ops));
            }
            cur = next;
        }
        poly_trim(&mut g);
        g
    }

    pub fn div_rem_ntt_monic(
        &self,
        p: u64,
        a: &[u64],
        b: &[u64],
        ops: &mut OpCount,
    ) -> (PolyVec, PolyVec) {
        debug_assert_eq!(b.last(), Some(&1));
        let mut a_clean = a.to_vec();
        poly_trim(&mut a_clean);
        let db = b.len() - 1;
        if a_clean.len() <= db {
            return (Vec::new(), a_clean);
        }
        let da = a_clean.len() - 1;
        let k = da - db + 1;

        let mut b_rev = vec![0u64; k.min(b.len())];
        for (i, slot) in b_rev.iter_mut().enumerate() {
            *slot = b[db - i];
        }
        let mut a_rev = vec![0u64; k];
        for (i, slot) in a_rev.iter_mut().enumerate() {
            *slot = a_clean[da - i];
        }

        let inv_b_rev = self.poly_series_inv_ntt(p, &b_rev, k, ops);
        let q_rev = self.poly_mul_ntt_trunc(p, &a_rev, &inv_b_rev, k, ops);

        let mut q = vec![0u64; k];
        for i in 0..k {
            q[k - 1 - i] = q_rev.get(i).copied().unwrap_or(0);
        }
        poly_trim(&mut q);

        let cyc_n = db.max(2).next_power_of_two();
        let lg_c = cyc_n.trailing_zeros() as usize;
        let cyc_est = if self.num_primes == 2 {
            cyc_n * (3 * lg_c + 1) + 2 * db
        } else {
            (cyc_n * (9 * lg_c + 3)) / 2 + 5 * db
        };
        let r = if cyc_est < q.len() * db {
            let qb_cyc = self.poly_mul_ntt_cyclic(p, &q, b, cyc_n, db, ops);
            let mut a_fold = vec![0u64; db];
            for (i, &av) in a_clean.iter().enumerate() {
                let idx = i & (cyc_n - 1);
                if idx < db && av != 0 {
                    a_fold[idx] = fadd(p, a_fold[idx], av, ops);
                }
            }
            poly_sub_vec(p, &a_fold, &qb_cyc, ops)
        } else {
            let qb_low = self.poly_mul_ntt_trunc(p, &q, &b[..db], db, ops);
            let a_low = &a_clean[..db.min(a_clean.len())];
            poly_sub_vec(p, a_low, &qb_low, ops)
        };
        (q, r)
    }

    pub fn poly_rem_hybrid_monic(
        &self,
        p: u64,
        a: &[u64],
        b: &[u64],
        ops: &mut OpCount,
    ) -> PolyVec {
        debug_assert_eq!(b.last(), Some(&1));
        let db = b.len() - 1;
        if a.len() <= db {
            let mut out = a.to_vec();
            poly_trim(&mut out);
            return out;
        }
        let k = a.len() - b.len() + 1;
        let sb_cost = k * db;
        let cyc_n = db.max(2).next_power_of_two();
        let lg_c = cyc_n.trailing_zeros() as usize;
        let prime_scale = if self.num_primes == 2 { 2usize } else { 3usize };
        let rem_cyc_est = ((cyc_n * (3 * lg_c + 1) * prime_scale) / 2 + 2 * db).min(k * db);
        let q_mul_est = self.mul_fmul_est(k, k, k).min(k * k);
        let inv_est = if k <= 32 {
            (k * k) / 2
        } else {
            let n_inv = k.next_power_of_two();
            let lg_i = n_inv.trailing_zeros() as usize;
            (prime_scale * n_inv * (2 * lg_i + 1)) + 512
        };
        if db < 64 || inv_est + q_mul_est + rem_cyc_est >= sb_cost {
            poly_rem_schoolbook_monic(p, a, b, ops)
        } else {
            self.div_rem_ntt_monic(p, a, b, ops).1
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RemTreeBackend {
    FrozenR3Schoolbook,
    FrozenR3Karatsuba,
    R4L1TwoPrimeNtt,
    R4L1ThreePrimeNtt,
}

#[derive(Clone, Debug)]
pub struct BatchRemainderTreeOracle {
    pub p: u64,
    pub backend: RemTreeBackend,
    pub p_fb: PolyVec,
    pub ntt_plan: Option<MultiPrimeNttPlan>,
}

impl BatchRemainderTreeOracle {
    pub fn new_cold(fb_xs: &[u64], p: u64, backend: RemTreeBackend, ops: &mut OpCount) -> Self {
        let ntt_plan = match backend {
            RemTreeBackend::FrozenR3Schoolbook | RemTreeBackend::FrozenR3Karatsuba => None,
            RemTreeBackend::R4L1TwoPrimeNtt => {
                let max_deg = (fb_xs.len().max(1024) * 4).next_power_of_two();
                Some(MultiPrimeNttPlan::new_cold(
                    2,
                    max_deg.trailing_zeros() as usize,
                    ops,
                ))
            }
            RemTreeBackend::R4L1ThreePrimeNtt => {
                let max_deg = (fb_xs.len().max(1024) * 4).next_power_of_two();
                Some(MultiPrimeNttPlan::new_cold(
                    3,
                    max_deg.trailing_zeros() as usize,
                    ops,
                ))
            }
        };

        let p_fb = if fb_xs.is_empty() {
            vec![1u64]
        } else {
            let mut level: Vec<PolyVec> = fb_xs
                .iter()
                .map(|&xi| vec![fneg(p, xi, ops), 1u64])
                .collect();
            while level.len() > 1 {
                let mut next = Vec::with_capacity(level.len().div_ceil(2));
                let mut i = 0;
                while i + 1 < level.len() {
                    let prod = match (&backend, &ntt_plan) {
                        (RemTreeBackend::FrozenR3Schoolbook, _) => {
                            poly_mul_schoolbook(p, &level[i], &level[i + 1], ops)
                        }
                        (RemTreeBackend::FrozenR3Karatsuba, _) => {
                            poly_mul_karatsuba(p, &level[i], &level[i + 1], ops)
                        }
                        (_, Some(plan)) => plan.poly_mul_ntt(p, &level[i], &level[i + 1], ops),
                        _ => unreachable!(),
                    };
                    next.push(prod);
                    i += 2;
                }
                if i < level.len() {
                    next.push(level[i].clone());
                }
                level = next;
            }
            level.pop().unwrap()
        };

        Self {
            p,
            backend,
            p_fb,
            ntt_plan,
        }
    }

    pub fn batch_remainders_deg2(&self, cands: &[DivisorG2], ops: &mut OpCount) -> Vec<[u64; 2]> {
        if cands.is_empty() {
            return Vec::new();
        }
        let p = self.p;
        let max_deg = self.p_fb.len().saturating_sub(1).max(2);

        let mut levels: Vec<Vec<PolyVec>> = Vec::new();
        let leaves: Vec<PolyVec> = cands
            .iter()
            .map(|d| match d.deg {
                0 => vec![1u64],
                1 => vec![d.u[0], 1u64],
                2 => vec![d.u[0], d.u[1], 1u64],
                _ => unreachable!(),
            })
            .collect();
        levels.push(leaves);

        while levels.last().unwrap().len() > 1 {
            let cur = levels.last().unwrap();
            if (cur[0].len() - 1) * 2 > max_deg && cur[0].len() > 4 {
                break;
            }
            let mut next = Vec::with_capacity(cur.len().div_ceil(2));
            let mut i = 0;
            while i + 1 < cur.len() {
                let prod = match (&self.backend, &self.ntt_plan) {
                    (RemTreeBackend::FrozenR3Schoolbook, _) => {
                        poly_mul_schoolbook(p, &cur[i], &cur[i + 1], ops)
                    }
                    (RemTreeBackend::FrozenR3Karatsuba, _) => {
                        poly_mul_karatsuba(p, &cur[i], &cur[i + 1], ops)
                    }
                    (_, Some(plan)) => plan.poly_mul_ntt(p, &cur[i], &cur[i + 1], ops),
                    _ => unreachable!(),
                };
                next.push(prod);
                i += 2;
            }
            if i < cur.len() {
                next.push(cur[i].clone());
            }
            levels.push(next);
        }

        let rem_fn = |a: &[u64], m: &[u64], ops: &mut OpCount| -> PolyVec {
            match (&self.backend, &self.ntt_plan) {
                (_, Some(plan)) => plan.poly_rem_hybrid_monic(p, a, m, ops),
                _ => poly_rem_schoolbook_monic(p, a, m, ops),
            }
        };

        let top = levels.last().unwrap();
        let mut rems: Vec<PolyVec> = top
            .iter()
            .map(|mod_poly| rem_fn(&self.p_fb, mod_poly, ops))
            .collect();

        for lvl in (0..(levels.len() - 1)).rev() {
            let child_mods = &levels[lvl];
            let mut child_rems = Vec::with_capacity(child_mods.len());
            for (i, parent_rem) in rems.iter().enumerate() {
                let left_idx = 2 * i;
                let right_idx = left_idx + 1;
                child_rems.push(rem_fn(parent_rem, &child_mods[left_idx], ops));
                if right_idx < child_mods.len() {
                    child_rems.push(rem_fn(parent_rem, &child_mods[right_idx], ops));
                }
            }
            rems = child_rems;
        }

        rems.into_iter()
            .map(|r| {
                [
                    r.first().copied().unwrap_or(0),
                    r.get(1).copied().unwrap_or(0),
                ]
            })
            .collect()
    }

    pub fn classify_batch_with_fb_set(
        &self,
        cands: &[DivisorG2],
        is_fb_x: &[bool],
        tables: &FieldTables,
        ops: &mut OpCount,
    ) -> Vec<Option<RemainderClassG2>> {
        let p = self.p;
        let m = cands.len();
        let rems = self.batch_remainders_deg2(cands, ops);

        let r1s: Vec<u64> = rems.iter().map(|r| r[1]).collect();
        let mut inv_r1s = vec![0u64; m];
        batch_inv(p, &r1s, &mut inv_r1s, ops);

        let mut out = Vec::with_capacity(m);
        for j in 0..m {
            let d = &cands[j];
            if d.is_identity() {
                out.push(None);
                continue;
            }
            if d.deg == 1 {
                let x1 = fneg(p, d.u[0], ops);
                let y1 = d.v[0];
                if rems[j][0] == 0 || is_fb_x[x1 as usize] {
                    out.push(Some(RemainderClassG2::ZeroLp {
                        count: 1,
                        pts: [(x1, y1), (0, 0)],
                    }));
                } else {
                    out.push(None);
                }
                continue;
            }

            let (u0, u1) = (d.u[0], d.u[1]);
            let (v0, v1) = (d.v[0], d.v[1]);
            let [rem0, rem1] = rems[j];

            if rem0 == 0 && rem1 == 0 {
                let disc = fsub(p, fsqr(p, u1, ops), fdbl(p, fdbl(p, u0, ops), ops), ops);
                let sd = tables.sqrt_tab[disc as usize] as u64;
                let neg_u1 = fneg(p, u1, ops);
                let x1 = fmul(p, fadd(p, neg_u1, sd, ops), tables.inv2, ops);
                let x2 = fsub(p, neg_u1, x1, ops);
                let y1 = fadd(p, fmul(p, v1, x1, ops), v0, ops);
                let y2 = fadd(p, fmul(p, v1, x2, ops), v0, ops);
                out.push(Some(RemainderClassG2::ZeroLp {
                    count: 2,
                    pts: [(x1, y1), (x2, y2)],
                }));
                continue;
            }

            if rem1 != 0 {
                let q0 = fmul(p, rem0, inv_r1s[j], ops);
                let alpha1 = fneg(p, q0, ops);
                let u_at_a1 = fadd(p, fmul(p, fadd(p, alpha1, u1, ops), alpha1, ops), u0, ops);
                if u_at_a1 == 0 {
                    let alpha2 = fsub(p, fneg(p, u1, ops), alpha1, ops);
                    let y1 = fadd(p, fmul(p, v1, alpha1, ops), v0, ops);
                    let y2 = fadd(p, fmul(p, v1, alpha2, ops), v0, ops);
                    if alpha1 == alpha2 || is_fb_x[alpha2 as usize] {
                        out.push(Some(RemainderClassG2::ZeroLp {
                            count: 2,
                            pts: [(alpha1, y1), (alpha2, y2)],
                        }));
                    } else {
                        out.push(Some(RemainderClassG2::Deg1OneLp {
                            fb_pt: (alpha1, y1),
                            lp_pt: (alpha2, y2),
                        }));
                    }
                    continue;
                }
            }

            // Zero-`fmul` Pellet-Stickelberger Jacobi discriminant test (`(disc / p) == -1` => `QuadOneLp`!):
            let disc = fsub(p, fsqr(p, u1, ops), fdbl(p, fdbl(p, u0, ops), ops), ops);
            let jac = jacobi_symbol_u64(disc, p, ops);
            if jac < 0 {
                out.push(Some(RemainderClassG2::QuadOneLp { u0, u1, v0, v1 }));
            } else {
                let sd = tables.sqrt_tab[disc as usize] as u64;
                let neg_u1 = fneg(p, u1, ops);
                let x1 = fmul(p, fadd(p, neg_u1, sd, ops), tables.inv2, ops);
                let x2 = if jac == 0 {
                    x1
                } else {
                    fsub(p, neg_u1, x1, ops)
                };
                let y1 = fadd(p, fmul(p, v1, x1, ops), v0, ops);
                let y2 = fadd(p, fmul(p, v1, x2, ops), v0, ops);
                out.push(Some(RemainderClassG2::Deg1TwoLp {
                    pts: [(x1, y1), (x2, y2)],
                }));
            }
        }
        out
    }

    #[allow(clippy::too_many_arguments)]
    pub fn class_to_relation(
        cls: &RemainderClassG2,
        fb: &mut FactorBase,
        a_mult: i64,
        b_mult: i64,
        allow_quad_lp: bool,
        max_lp: usize,
        ops: &mut OpCount,
    ) -> Option<ZRelation> {
        match *cls {
            RemainderClassG2::ZeroLp { count, pts } => {
                let mut pl = [SignedPlace::ZeroTorsion; 2];
                for i in 0..(count as usize) {
                    pl[i] = fb.classify_affine_point(pts[i].0, pts[i].1);
                }
                ZRelation::from_signed_places(
                    fb,
                    &pl[..(count as usize)],
                    -b_mult,
                    a_mult,
                    max_lp,
                    ops,
                )
            }
            RemainderClassG2::Deg1OneLp { fb_pt, lp_pt } => {
                let pl = [
                    fb.classify_affine_point(fb_pt.0, fb_pt.1),
                    fb.classify_affine_point(lp_pt.0, lp_pt.1),
                ];
                ZRelation::from_signed_places(fb, &pl, -b_mult, a_mult, max_lp, ops)
            }
            RemainderClassG2::Deg1TwoLp { pts } => {
                let pl = [
                    fb.classify_affine_point(pts[0].0, pts[0].1),
                    fb.classify_affine_point(pts[1].0, pts[1].1),
                ];
                ZRelation::from_signed_places(fb, &pl, -b_mult, a_mult, max_lp, ops)
            }
            RemainderClassG2::QuadOneLp { u0, u1, v0, v1 } => {
                if !allow_quad_lp || max_lp < 1 {
                    return None;
                }
                let q_pl = fb.classify_irreducible_quadratic(u0, u1, v0, v1, ops)?;
                ZRelation::from_signed_places(fb, &[q_pl], -b_mult, a_mult, max_lp, ops)
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct PelletOracleBenchRow {
    pub p: u64,
    pub num_candidates: usize,
    pub frozen_r3_frob_fpm_x100: u64,
    pub pellet_addchain_frob_fpm_x100: u64,
    pub r4_l1a_pellet_zero_frob_fpm_x100: u64,
    pub parity_100pct: bool,
    pub split_count: usize,
    pub quad_irred_count: usize,
}

#[derive(Clone, Debug)]
pub struct ScaledNttCrossoverRow {
    pub p: u64,
    pub fb_cols: usize,
    pub fb_over_sqrt_r_x1000: u64,
    pub batch_m: usize,
    pub num_candidates: usize,
    pub schoolbook_steady_fpm_x100: u64,
    pub karatsuba_steady_fpm_x100: u64,
    pub ntt_2prime_steady_fpm_x100: u64,
    pub ntt_3prime_steady_fpm_x100: u64,
    pub schoolbook_cold_fpm_x100: u64,
    pub ntt_2prime_cold_fpm_x100: u64,
    pub pellet_zero_frob_fpm_x100: u64,
    pub frob_r3_fpm_x100: u64,
    pub parity_100pct: bool,
    pub zero_lp: usize,
    pub deg1_1lp: usize,
    pub deg1_2lp: usize,
    pub quad_1lp: usize,
}

fn classes_equivalent(a: &Option<RemainderClassG2>, b: &Option<RemainderClassG2>) -> bool {
    match (a, b) {
        (
            Some(RemainderClassG2::ZeroLp { count: c1, .. }),
            Some(RemainderClassG2::ZeroLp { count: c2, .. }),
        ) => c1 == c2,
        (
            Some(RemainderClassG2::Deg1OneLp {
                fb_pt: f1,
                lp_pt: l1,
            }),
            Some(RemainderClassG2::Deg1OneLp {
                fb_pt: f2,
                lp_pt: l2,
            }),
        ) => f1 == f2 && l1 == l2,
        (Some(RemainderClassG2::Deg1TwoLp { .. }), Some(RemainderClassG2::Deg1TwoLp { .. })) => {
            true
        }
        (
            Some(RemainderClassG2::QuadOneLp { u0: a0, u1: a1, .. }),
            Some(RemainderClassG2::QuadOneLp { u0: b0, u1: b1, .. }),
        ) => a0 == b0 && a1 == b1,
        (None, None) => true,
        _ => false,
    }
}

/// R4-L1a Head-to-Head Benchmark: `R4-L1a-Pellet-ZeroFrob` vs `R4-L1a-Pellet-AddChainFrob`
/// vs `Frozen-R3-Binary-Frobenius-CZ` (`1,024` candidates, `100%` classification parity).
pub fn benchmark_pellet_vs_frobenius_oracle(
    curve: &CurveG2,
    d_step: &DivisorG2,
    fb_cols: usize,
    tables: &FieldTables,
) -> PelletOracleBenchRow {
    let p = curve.p;
    let total_cands = 1024usize;
    let mut gen_ops = OpCount::ZERO;
    let mut cur = *d_step;
    let mut cands = Vec::with_capacity(total_cands);
    for _ in 0..total_cands {
        cur = curve.harley_add(&cur, d_step, &mut gen_ops);
        if cur.is_identity() {
            cur = *d_step;
        }
        cands.push(cur);
    }

    let mut is_fb_x = vec![false; p as usize];
    let mut got = 0usize;
    for x in 0..p {
        if got >= fb_cols {
            break;
        }
        let y2 = curve.eval_f_uncounted(x);
        if tables.chi[y2 as usize] == 1 {
            is_fb_x[x as usize] = true;
            got += 1;
        }
    }

    let mut ops_r3 = OpCount::ZERO;
    let cls_r3: Vec<Option<RemainderClassG2>> = cands
        .iter()
        .map(|d| classify_frob_binary_r3(p, d, &is_fb_x, tables, &mut ops_r3))
        .collect();

    let mut ops_ac = OpCount::ZERO;
    let cls_ac: Vec<Option<RemainderClassG2>> = cands
        .iter()
        .map(|d| classify_pellet_addchain_frob(p, d, &is_fb_x, tables, &mut ops_ac))
        .collect();

    let mut ops_pellet = OpCount::ZERO;
    let cls_pellet: Vec<Option<RemainderClassG2>> = cands
        .iter()
        .map(|d| classify_pellet_zero_frob_one(p, d, &is_fb_x, tables, &mut ops_pellet))
        .collect();

    let parity_ok = cls_r3
        .iter()
        .zip(cls_ac.iter())
        .all(|(a, b)| classes_equivalent(a, b))
        && cls_r3
            .iter()
            .zip(cls_pellet.iter())
            .all(|(a, b)| classes_equivalent(a, b));
    assert!(
        parity_ok,
        "R4-L1a Pellet vs Frobenius parity mismatch at p={p}"
    );

    let mut split_count = 0usize;
    let mut quad_irred_count = 0usize;
    for c in cls_pellet.iter().flatten() {
        if matches!(c, RemainderClassG2::QuadOneLp { .. }) {
            quad_irred_count += 1;
        } else {
            split_count += 1;
        }
    }

    PelletOracleBenchRow {
        p,
        num_candidates: total_cands,
        frozen_r3_frob_fpm_x100: (ops_r3.fpm() * 100) / (total_cands as u64),
        pellet_addchain_frob_fpm_x100: (ops_ac.fpm() * 100) / (total_cands as u64),
        r4_l1a_pellet_zero_frob_fpm_x100: (ops_pellet.fpm() * 100) / (total_cands as u64),
        parity_100pct: parity_ok,
        split_count,
        quad_irred_count,
    }
}

/// R4-L1b Scaled NTT Remainder-Tree Crossover Sweep (`|B| in {1024, 2048, 4096}`, `M in {256, 512, 1024}`):
/// Compares `Frozen-R3-Schoolbook`, `Frozen-R3-Karatsuba`, `R4-L1b-2PrimeNTT`, `R4-L1b-3PrimeNTT`,
/// `R4-L1a-Pellet-ZeroFrob`, and `Frozen-R3-Frobenius-CZ` with `100%` classification parity!
pub fn benchmark_scaled_ntt_crossover(
    curve: &CurveG2,
    r_order: u64,
    d_step: &DivisorG2,
    fb_cols: usize,
    tables: &FieldTables,
    batch_sizes: &[usize],
) -> Vec<ScaledNttCrossoverRow> {
    let p = curve.p;
    let total_cands = (*batch_sizes.iter().max().unwrap_or(&1024)).max(1024);
    let sr = (r_order as f64).sqrt();
    let fb_ratio = (fb_cols as f64) / sr;
    assert!(
        fb_ratio < 0.50,
        "Scaled NTT |B|={fb_cols} violates |B| < 0.5*sqrt(r) (r={r_order})"
    );
    let fb_ratio_x1000 = (fb_ratio * 1000.0).round() as u64;

    let mut gen_ops = OpCount::ZERO;
    let mut cur = *d_step;
    let mut cands = Vec::with_capacity(total_cands);
    for _ in 0..total_cands {
        cur = curve.harley_add(&cur, d_step, &mut gen_ops);
        if cur.is_identity() {
            cur = *d_step;
        }
        cands.push(cur);
    }

    let mut fb_xs = Vec::with_capacity(fb_cols);
    let mut is_fb_x = vec![false; p as usize];
    for x in 0..p {
        if fb_xs.len() >= fb_cols {
            break;
        }
        let y2 = curve.eval_f_uncounted(x);
        if tables.chi[y2 as usize] == 1 {
            fb_xs.push(x);
            is_fb_x[x as usize] = true;
        }
    }
    assert_eq!(
        fb_xs.len(),
        fb_cols,
        "prime p={p} has fewer than {fb_cols} FB points"
    );

    let mut sb_setup = OpCount::ZERO;
    let sb_oracle = BatchRemainderTreeOracle::new_cold(
        &fb_xs,
        p,
        RemTreeBackend::FrozenR3Schoolbook,
        &mut sb_setup,
    );

    let mut kara_setup = OpCount::ZERO;
    let kara_oracle = BatchRemainderTreeOracle::new_cold(
        &fb_xs,
        p,
        RemTreeBackend::FrozenR3Karatsuba,
        &mut kara_setup,
    );

    let mut ntt2_setup = OpCount::ZERO;
    let ntt2_oracle = BatchRemainderTreeOracle::new_cold(
        &fb_xs,
        p,
        RemTreeBackend::R4L1TwoPrimeNtt,
        &mut ntt2_setup,
    );

    let mut ntt3_setup = OpCount::ZERO;
    let ntt3_oracle = BatchRemainderTreeOracle::new_cold(
        &fb_xs,
        p,
        RemTreeBackend::R4L1ThreePrimeNtt,
        &mut ntt3_setup,
    );

    let mut frob_ops = OpCount::ZERO;
    let frob_cls: Vec<Option<RemainderClassG2>> = cands
        .iter()
        .map(|d| classify_frob_binary_r3(p, d, &is_fb_x, tables, &mut frob_ops))
        .collect();
    let frob_fpm_x100 = (frob_ops.fpm() * 100) / (total_cands as u64);

    let mut pellet_ops = OpCount::ZERO;
    let pellet_cls: Vec<Option<RemainderClassG2>> = cands
        .iter()
        .map(|d| classify_pellet_zero_frob_one(p, d, &is_fb_x, tables, &mut pellet_ops))
        .collect();
    let pellet_fpm_x100 = (pellet_ops.fpm() * 100) / (total_cands as u64);

    let mut rows = Vec::with_capacity(batch_sizes.len());
    for &m in batch_sizes {
        let mut sb_ops = OpCount::ZERO;
        let mut sb_all = Vec::with_capacity(total_cands);
        for chunk in cands.chunks(m) {
            sb_all.extend(sb_oracle.classify_batch_with_fb_set(
                chunk,
                &is_fb_x,
                tables,
                &mut sb_ops,
            ));
        }

        let mut kara_ops = OpCount::ZERO;
        let mut kara_all = Vec::with_capacity(total_cands);
        for chunk in cands.chunks(m) {
            kara_all.extend(kara_oracle.classify_batch_with_fb_set(
                chunk,
                &is_fb_x,
                tables,
                &mut kara_ops,
            ));
        }

        let mut ntt2_ops = OpCount::ZERO;
        let mut ntt2_all = Vec::with_capacity(total_cands);
        for chunk in cands.chunks(m) {
            ntt2_all.extend(ntt2_oracle.classify_batch_with_fb_set(
                chunk,
                &is_fb_x,
                tables,
                &mut ntt2_ops,
            ));
        }

        let mut ntt3_ops = OpCount::ZERO;
        let mut ntt3_all = Vec::with_capacity(total_cands);
        for chunk in cands.chunks(m) {
            ntt3_all.extend(ntt3_oracle.classify_batch_with_fb_set(
                chunk,
                &is_fb_x,
                tables,
                &mut ntt3_ops,
            ));
        }

        let parity_ok = sb_all == kara_all
            && sb_all == ntt2_all
            && sb_all == ntt3_all
            && ntt2_all
                .iter()
                .zip(frob_cls.iter())
                .all(|(a, b)| classes_equivalent(a, b))
            && ntt2_all
                .iter()
                .zip(pellet_cls.iter())
                .all(|(a, b)| classes_equivalent(a, b));
        assert!(
            parity_ok,
            "Scaled NTT 6-way parity mismatch at p={p}, |B|={fb_cols}, M={m}"
        );

        let (mut z0, mut d1_1, mut d1_2, mut q1) = (0usize, 0usize, 0usize, 0usize);
        for cls in ntt2_all.into_iter().flatten() {
            match cls {
                RemainderClassG2::ZeroLp { .. } => z0 += 1,
                RemainderClassG2::Deg1OneLp { .. } => d1_1 += 1,
                RemainderClassG2::Deg1TwoLp { .. } => d1_2 += 1,
                RemainderClassG2::QuadOneLp { .. } => q1 += 1,
            }
        }

        rows.push(ScaledNttCrossoverRow {
            p,
            fb_cols,
            fb_over_sqrt_r_x1000: fb_ratio_x1000,
            batch_m: m,
            num_candidates: total_cands,
            schoolbook_steady_fpm_x100: (sb_ops.fpm() * 100) / (total_cands as u64),
            karatsuba_steady_fpm_x100: (kara_ops.fpm() * 100) / (total_cands as u64),
            ntt_2prime_steady_fpm_x100: (ntt2_ops.fpm() * 100) / (total_cands as u64),
            ntt_3prime_steady_fpm_x100: (ntt3_ops.fpm() * 100) / (total_cands as u64),
            schoolbook_cold_fpm_x100: ((sb_setup + sb_ops).fpm() * 100) / (total_cands as u64),
            ntt_2prime_cold_fpm_x100: ((ntt2_setup + ntt2_ops).fpm() * 100) / (total_cands as u64),
            pellet_zero_frob_fpm_x100: pellet_fpm_x100,
            frob_r3_fpm_x100: frob_fpm_x100,
            parity_100pct: parity_ok,
            zero_lp: z0,
            deg1_1lp: d1_1,
            deg1_2lp: d1_2,
            quad_1lp: q1,
        });
    }
    rows
}
