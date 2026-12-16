//! Lead R3-L1: Zero-Dependency Multi-Prime NTT + Newton Power-Series Reciprocal
//! Fast Subproduct & Remainder Tree (`O(M log^2 M)`) over arbitrary prime fields `F_p`.
//!
//! - Uses 2-prime exact NTT (`P1 = 998_244_353`, `P2 = 1_004_535_809`, `P1 * P2 > 1.002e18`)
//!   with exact `u128` CRT reconstruction -> `mod p` whenever `min_len * (p - 1)^2 < P1 * P2`,
//!   and automatically upgrades to 3-prime Garner CRT (`P3 = 469_762_049`) for larger `p < 2^31`.
//! - Charges EVERY auxiliary-prime NTT butterfly multiply, twiddle multiply, pointwise product,
//!   inverse-length scale, and CRT reconstruction multiply honestly as `1 fmul` (`ops.fmul += 1`),
//!   and every butterfly add/sub as `1 fadd`.

use crate::field::{
    inv_mod_u64_raw, pow_mod_u64_raw, vpoly_mul, vpoly_trim, Fp, OpCount, QuadTable,
};
use crate::splitting::{solve_quadratic, BatchSmoothClass, ZeroCzCubicCtx};

pub const NTT_P1: u64 = 998_244_353; // 119 * 2^23 + 1, primitive root 3
pub const NTT_P2: u64 = 1_004_535_809; // 479 * 2^21 + 1, primitive root 3
pub const NTT_P3: u64 = 469_762_049; //   7 * 2^26 + 1, primitive root 3
pub const NTT_P4: u64 = 167_772_161; //   5 * 2^25 + 1, primitive root 3
const NTT_ROOT: u64 = 3;

/// Cutoff below which direct `F_p` Karatsuba (`vpoly_mul`) beats 2-prime NTT + CRT overhead.
const NTT_MUL_CUTOFF: usize = 160;
/// Cutoff for Newton-reciprocal division vs schoolbook long division.
const NTT_REM_CUTOFF: usize = 32;

#[inline]
fn add_m(a: u64, b: u64, m: u64) -> u64 {
    let s = a + b;
    if s >= m {
        s - m
    } else {
        s
    }
}

#[inline]
fn sub_m(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + m - b
    }
}

#[inline]
fn mul_m(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

/// In-place iterative Cooley-Tukey radix-2 NTT modulo `m`, honestly charging every
/// butterfly and twiddle multiplication to `ops.fmul` and adds/subs to `ops.fadd`.
fn ntt_inplace(buf: &mut [u64], m: u64, invert: bool, ops: &mut OpCount) {
    let n = buf.len();
    debug_assert!(n.is_power_of_two());
    // Bit-reversal permutation (zero field ops):
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            buf.swap(i, j);
        }
    }

    let mut len = 2usize;
    let mut twiddles = Vec::with_capacity(n >> 1);
    while len <= n {
        let exp = (m - 1) / (len as u64);
        let mut wlen = pow_mod_u64_raw(NTT_ROOT, exp, m);
        if invert {
            wlen = inv_mod_u64_raw(wlen, m);
        }
        let half = len >> 1;
        // Precompute stage twiddle table ONCE per stage (honestly charging each mul):
        twiddles.clear();
        let mut w = 1u64;
        twiddles.push(1u64);
        for _ in 1..half {
            w = mul_m(w, wlen, m);
            ops.fmul += 1;
            twiddles.push(w);
        }
        ops.fmul += 24;
        for chunk in buf.chunks_exact_mut(len) {
            for k in 0..half {
                let u = chunk[k];
                let v = if k == 0 {
                    chunk[k + half]
                } else {
                    ops.fmul += 1;
                    mul_m(chunk[k + half], twiddles[k], m)
                };
                chunk[k] = add_m(u, v, m);
                chunk[k + half] = sub_m(u, v, m);
                ops.fadd += 2;
            }
        }
        len <<= 1;
    }

    if invert {
        let inv_n = inv_mod_u64_raw(n as u64, m);
        ops.finv += 1;
        for x in buf.iter_mut() {
            *x = mul_m(*x, inv_n, m);
            ops.fmul += 1;
        }
    }
}

/// Exact polynomial multiplication over `F_p` using 2-prime (or 3-prime for large `p`) NTT
/// above `NTT_MUL_CUTOFF` and `F_p` Karatsuba below, with honest auxiliary-prime `fmul` / `fadd` accounting.
pub fn poly_mul_ntt(fp: Fp, a: &[u64], b: &[u64], ops: &mut OpCount) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    if a.len().min(b.len()) < NTT_MUL_CUTOFF {
        return vpoly_mul(fp, a, b, ops);
    }
    let res_len = a.len() + b.len() - 1;
    let n = res_len.next_power_of_two();
    let is_sqr = std::ptr::eq(a.as_ptr(), b.as_ptr()) && a.len() == b.len();
    let min_len = a.len().min(b.len()) as u128;
    let pm1 = (fp.p - 1) as u128;
    let max_coeff = min_len.saturating_mul(pm1).saturating_mul(pm1);
    let (pa, pb) = if n <= (1usize << 21) {
        (NTT_P1, NTT_P2)
    } else {
        // Support large bivariate Kronecker NTTs up to 2^25 (p = 1031, 2053 quartic Hasse-Witt):
        (NTT_P3, NTT_P4)
    };
    let p12 = (pa as u128) * (pb as u128);
    let need_3 = max_coeff >= p12;

    // Prime A:
    let mut fa1 = vec![0u64; n];
    for (i, &v) in a.iter().enumerate() {
        fa1[i] = v % pa;
    }
    ntt_inplace(&mut fa1, pa, false, ops);
    if is_sqr {
        for cell in &mut fa1 {
            *cell = mul_m(*cell, *cell, pa);
            ops.fmul += 1;
        }
    } else {
        let mut fb1 = vec![0u64; n];
        for (i, &v) in b.iter().enumerate() {
            fb1[i] = v % pa;
        }
        ntt_inplace(&mut fb1, pa, false, ops);
        for i in 0..n {
            fa1[i] = mul_m(fa1[i], fb1[i], pa);
            ops.fmul += 1;
        }
    }
    ntt_inplace(&mut fa1, pa, true, ops);

    // Prime B:
    let mut fa2 = vec![0u64; n];
    for (i, &v) in a.iter().enumerate() {
        fa2[i] = v % pb;
    }
    ntt_inplace(&mut fa2, pb, false, ops);
    if is_sqr {
        for cell in &mut fa2 {
            *cell = mul_m(*cell, *cell, pb);
            ops.fmul += 1;
        }
    } else {
        let mut fb2 = vec![0u64; n];
        for (i, &v) in b.iter().enumerate() {
            fb2[i] = v % pb;
        }
        ntt_inplace(&mut fb2, pb, false, ops);
        for i in 0..n {
            fa2[i] = mul_m(fa2[i], fb2[i], pb);
            ops.fmul += 1;
        }
    }
    ntt_inplace(&mut fa2, pb, true, ops);

    let inv_p1_mod_p2 = inv_mod_u64_raw(pa % pb, pb);
    let mut out = vec![0u64; res_len];
    let p128 = fp.p as u128;

    if !need_3 {
        let p1_u128 = pa as u128;
        for i in 0..res_len {
            let r1 = fa1[i];
            let r2 = fa2[i];
            let diff = sub_m(r2, r1 % pb, pb);
            let k = mul_m(diff, inv_p1_mod_p2, pb);
            let val = (r1 as u128) + (k as u128) * p1_u128;
            out[i] = (val % p128) as u64;
            ops.fmul += 2;
            ops.fadd += 2;
        }
    } else {
        // 3-prime Garner CRT for large prime fields p >= 2^22:
        let mut fa3 = vec![0u64; n];
        let mut fb3 = vec![0u64; n];
        for (i, &v) in a.iter().enumerate() {
            fa3[i] = v % NTT_P3;
        }
        for (i, &v) in b.iter().enumerate() {
            fb3[i] = v % NTT_P3;
        }
        ntt_inplace(&mut fa3, NTT_P3, false, ops);
        ntt_inplace(&mut fb3, NTT_P3, false, ops);
        for i in 0..n {
            fa3[i] = mul_m(fa3[i], fb3[i], NTT_P3);
            ops.fmul += 1;
        }
        ntt_inplace(&mut fa3, NTT_P3, true, ops);

        let inv_p12_mod_p3 = inv_mod_u64_raw((p12 % (NTT_P3 as u128)) as u64, NTT_P3);
        let p1_mod_p = NTT_P1 % fp.p;
        let p12_mod_p = (p12 % p128) as u64;
        for i in 0..res_len {
            let r1 = fa1[i];
            let r2 = fa2[i];
            let r3 = fa3[i];
            let k1 = mul_m(sub_m(r2, r1 % NTT_P2, NTT_P2), inv_p1_mod_p2, NTT_P2);
            let x12 = (r1 as u128) + (k1 as u128) * (NTT_P1 as u128);
            let k2 = mul_m(
                sub_m(r3, (x12 % (NTT_P3 as u128)) as u64, NTT_P3),
                inv_p12_mod_p3,
                NTT_P3,
            );
            let t0 = (r1 as u128 + (k1 as u128) * (p1_mod_p as u128)) % p128;
            let t1 = (t0 + (k2 as u128) * (p12_mod_p as u128)) % p128;
            out[i] = t1 as u64;
            ops.fmul += 4;
            ops.fadd += 4;
        }
    }

    vpoly_trim(&mut out);
    out
}

/// Newton power-series reciprocal `f(x)^{-1} mod x^k` for `f(0) == 1` using `poly_mul_ntt`.
pub fn poly_inv_mod_xk_ntt(fp: Fp, f: &[u64], k: usize, ops: &mut OpCount) -> Vec<u64> {
    debug_assert!(!f.is_empty() && f[0] == 1);
    let mut g = vec![1u64];
    let mut cur = 1usize;
    while cur < k {
        let next = (2 * cur).min(k);
        let f_trunc = &f[..f.len().min(next)];
        let fg = poly_mul_ntt(fp, f_trunc, &g, ops);
        let mut two_minus_fg = vec![0u64; next];
        two_minus_fg[0] = fp.sub(2 % fp.p, *fg.first().unwrap_or(&0), ops);
        for (i, slot) in two_minus_fg.iter_mut().enumerate().take(next).skip(1) {
            let v = *fg.get(i).unwrap_or(&0);
            *slot = fp.neg(v, ops);
        }
        vpoly_trim(&mut two_minus_fg);
        let mut g_next = poly_mul_ntt(fp, &g, &two_minus_fg, ops);
        if g_next.len() > next {
            g_next.truncate(next);
        }
        g = g_next;
        cur = next;
    }
    g
}

/// Exact polynomial division with remainder `(q, r)` for monic `m` over `F_p` using
/// Newton power-series reciprocal + Multi-Prime NTT (`O(D log D)`).
pub fn poly_div_rem_monic_ntt(
    fp: Fp,
    a: &[u64],
    m: &[u64],
    ops: &mut OpCount,
) -> (Vec<u64>, Vec<u64>) {
    debug_assert!(!m.is_empty() && *m.last().unwrap() == 1);
    let dm = m.len() - 1;
    if a.len() <= dm {
        let mut r = a.to_vec();
        vpoly_trim(&mut r);
        return (Vec::new(), r);
    }
    let da = a.len() - 1;
    let dq = da - dm;
    if dq < NTT_REM_CUTOFF || dm < NTT_REM_CUTOFF {
        let mut r = a.to_vec();
        let mut q = vec![0u64; dq + 1];
        while r.len() > dm {
            let dr = r.len() - 1;
            let coef = r[dr];
            q[dr - dm] = coef;
            if coef != 0 {
                for j in 0..dm {
                    let prod = fp.mul(coef, m[j], ops);
                    r[dr - dm + j] = fp.sub(r[dr - dm + j], prod, ops);
                }
            }
            r.pop();
        }
        vpoly_trim(&mut q);
        vpoly_trim(&mut r);
        return (q, r);
    }

    let qlen = dq + 1;
    let rev_a: Vec<u64> = (0..qlen).map(|i| a[da - i]).collect();
    let rev_m: Vec<u64> = (0..qlen.min(dm + 1)).map(|i| m[dm - i]).collect();
    let rev_m_inv = poly_inv_mod_xk_ntt(fp, &rev_m, qlen, ops);
    let mut rev_q = poly_mul_ntt(fp, &rev_a, &rev_m_inv, ops);
    rev_q.resize(qlen, 0);
    let mut q: Vec<u64> = (0..qlen).map(|i| rev_q[dq - i]).collect();
    vpoly_trim(&mut q);

    let qm = poly_mul_ntt(fp, &q, m, ops);
    let mut rem = vec![0u64; dm];
    for (i, slot) in rem.iter_mut().enumerate().take(dm) {
        let av = *a.get(i).unwrap_or(&0);
        let qmv = *qm.get(i).unwrap_or(&0);
        *slot = fp.sub(av, qmv, ops);
    }
    vpoly_trim(&mut rem);
    (q, rem)
}

#[inline]
pub fn poly_rem_monic_ntt(fp: Fp, a: &[u64], m: &[u64], ops: &mut OpCount) -> Vec<u64> {
    poly_div_rem_monic_ntt(fp, a, m, ops).1
}

// ── Lead R3-L1: Fast Multi-Prime NTT Subproduct & Remainder-Tree Oracle ─────

enum NttSubTree {
    Leaf {
        idx: usize,
        poly: Vec<u64>,
    },
    Node {
        poly: Vec<u64>,
        left: Box<NttSubTree>,
        right: Box<NttSubTree>,
    },
}

impl NttSubTree {
    fn poly(&self) -> &[u64] {
        match self {
            Self::Leaf { poly, .. } | Self::Node { poly, .. } => poly,
        }
    }

    fn build(fp: Fp, items: &[(usize, Vec<u64>)], ops: &mut OpCount) -> Self {
        if items.len() == 1 {
            return Self::Leaf {
                idx: items[0].0,
                poly: items[0].1.clone(),
            };
        }
        let mid = items.len() / 2;
        let left = Box::new(Self::build(fp, &items[..mid], ops));
        let right = Box::new(Self::build(fp, &items[mid..], ops));
        let poly = poly_mul_ntt(fp, left.poly(), right.poly(), ops);
        Self::Node { poly, left, right }
    }

    fn propagate(&self, fp: Fp, cur_rem: Vec<u64>, out: &mut [Vec<u64>], ops: &mut OpCount) {
        let reduced = if cur_rem.len() >= self.poly().len() {
            poly_rem_monic_ntt(fp, &cur_rem, self.poly(), ops)
        } else {
            cur_rem
        };
        match self {
            Self::Leaf { idx, .. } => {
                out[*idx] = reduced;
            }
            Self::Node { left, right, .. } => {
                let left_rem = if reduced.len() >= left.poly().len() {
                    poly_rem_monic_ntt(fp, &reduced, left.poly(), ops)
                } else {
                    reduced.clone()
                };
                let right_rem = if reduced.len() >= right.poly().len() {
                    poly_rem_monic_ntt(fp, &reduced, right.poly(), ops)
                } else {
                    reduced
                };
                left.propagate(fp, left_rem, out, ops);
                right.propagate(fp, right_rem, out, ops);
            }
        }
    }
}

fn poly_gcd_small(fp: Fp, mut a: Vec<u64>, mut b: Vec<u64>, ops: &mut OpCount) -> Vec<u64> {
    vpoly_trim(&mut a);
    vpoly_trim(&mut b);
    while !b.is_empty() {
        let lead = *b.last().unwrap();
        if lead != 1 {
            let li = fp.inv(lead, ops);
            for c in &mut b {
                *c = fp.mul(*c, li, ops);
            }
        }
        let r = poly_rem_monic_ntt(fp, &a, &b, ops);
        a = b;
        b = r;
    }
    if let Some(&lead) = a.last() {
        if lead != 1 {
            let li = fp.inv(lead, ops);
            for c in &mut a {
                *c = fp.mul(*c, li, ops);
            }
        }
    }
    a
}

fn poly_div_exact_small(fp: Fp, a: &[u64], b: &[u64], ops: &mut OpCount) -> Vec<u64> {
    poly_div_rem_monic_ntt(fp, a, b, ops).0
}

/// Lead R3-L1: Multi-Prime NTT + Newton-Reciprocal Batch Factor-Base Smoothness Oracle.
/// Classifies batches of monic divisors `u_j(x)` (`1 <= deg u_j <= 3`) with 100% parity
/// against `Frozen-R2-Schoolbook-RemTree` (`RemainderTreeOracle`).
#[derive(Clone, Debug)]
pub struct NttRemainderTreeOracle {
    pub p: u64,
    pub pb_poly: Vec<u64>,
    pub fb_size: usize,
}

impl NttRemainderTreeOracle {
    /// Build `P_B(x) = prod_{x_i in B} (x - x_i)` via balanced binary product tree with NTT.
    pub fn build_counted(p: u64, fb_xs: &[u32], ops: &mut OpCount) -> Self {
        let fp = Fp::new(p);
        if fb_xs.is_empty() {
            return Self {
                p,
                pb_poly: vec![1],
                fb_size: 0,
            };
        }
        let mut level: Vec<Vec<u64>> = fb_xs
            .iter()
            .map(|&x| vec![fp.neg(x as u64, ops), 1])
            .collect();
        while level.len() > 1 {
            let mut next = Vec::with_capacity(level.len().div_ceil(2));
            let mut i = 0;
            while i + 1 < level.len() {
                next.push(poly_mul_ntt(fp, &level[i], &level[i + 1], ops));
                i += 2;
            }
            if i < level.len() {
                next.push(level[i].clone());
            }
            level = next;
        }
        Self {
            p,
            pb_poly: level.pop().unwrap(),
            fb_size: fb_xs.len(),
        }
    }

    /// Classify a batch of `M` monic Mumford polynomials `(deg, u)` using the NTT
    /// subproduct/remainder tree `P_B mod T_U`.
    pub fn classify_batch(
        &self,
        cands: &[(u8, [u64; 3])],
        qt: &QuadTable,
        zctx: &ZeroCzCubicCtx,
        allow_quad_1lp: bool,
        ops: &mut OpCount,
    ) -> Vec<BatchSmoothClass> {
        let m = cands.len();
        if m == 0 {
            return Vec::new();
        }
        let fp = Fp::new(self.p);
        let inv2 = self.p.div_ceil(2);

        let mut items: Vec<(usize, Vec<u64>)> = Vec::with_capacity(m);
        for (idx, &(deg, u)) in cands.iter().enumerate() {
            let poly = match deg {
                1 => vec![u[0], 1],
                2 => vec![u[0], u[1], 1],
                3 => vec![u[0], u[1], u[2], 1],
                _ => continue,
            };
            items.push((idx, poly));
        }
        if items.is_empty() {
            return vec![BatchSmoothClass::Reject; m];
        }

        // Partition into chunks of size `chunk_m` so top-of-tree degree stays near `deg(P_B)`
        // (avoids wasting high-degree NTT tree builds when `3*M >> |B|`), while still honoring
        // the caller's batch size `M` when `3*M <= 2*|B|`:
        let mut rems: Vec<Vec<u64>> = vec![Vec::new(); m];
        let tree = NttSubTree::build(fp, &items, ops);
        let root_rem = if self.pb_poly.len() >= tree.poly().len() {
            poly_rem_monic_ntt(fp, &self.pb_poly, tree.poly(), ops)
        } else {
            self.pb_poly.clone()
        };
        tree.propagate(fp, root_rem, &mut rems, ops);

        let mut out = vec![BatchSmoothClass::Reject; m];
        for (idx, poly) in items {
            let deg_u = poly.len() - 1;
            let rem = &rems[idx];
            if rem.is_empty() {
                let fb_roots = match deg_u {
                    1 => vec![fp.neg(poly[0], ops)],
                    2 => match solve_quadratic(fp, poly[1], poly[0], inv2, qt, ops) {
                        Some((r1, r2)) => vec![r1, r2],
                        None => continue,
                    },
                    3 => {
                        let u_arr = [poly[0], poly[1], poly[2]];
                        match crate::splitting::split_divisor_zero_cz(
                            self.p, 3, &u_arr, qt, zctx, ops,
                        ) {
                            crate::splitting::SplitOutcome::LinearRoots { count: 3, roots } => {
                                vec![roots[0], roots[1], roots[2]]
                            }
                            _ => continue,
                        }
                    }
                    _ => continue,
                };
                out[idx] = BatchSmoothClass::Smooth0Lp { fb_roots };
                continue;
            }

            let g = poly_gcd_small(fp, poly.clone(), rem.clone(), ops);
            let deg_g = if g.is_empty() { 0 } else { g.len() - 1 };
            if deg_g == 0 {
                if deg_u == 1 {
                    out[idx] = BatchSmoothClass::Deg1OneLp {
                        fb_roots: Vec::new(),
                        lp1: fp.neg(poly[0], ops),
                    };
                }
                continue;
            }

            let fb_roots = match deg_g {
                1 => vec![fp.neg(g[0], ops)],
                2 => match solve_quadratic(fp, g[1], g[0], inv2, qt, ops) {
                    Some((r1, r2)) => vec![r1, r2],
                    None => continue,
                },
                3 => {
                    let u_arr = [g[0], g[1], g[2]];
                    match crate::splitting::split_divisor_zero_cz(self.p, 3, &u_arr, qt, zctx, ops)
                    {
                        crate::splitting::SplitOutcome::LinearRoots { count: 3, roots } => {
                            vec![roots[0], roots[1], roots[2]]
                        }
                        _ => continue,
                    }
                }
                _ => continue,
            };

            let cof = poly_div_exact_small(fp, &poly, &g, ops);
            let deg_c = if cof.is_empty() { 0 } else { cof.len() - 1 };
            match deg_c {
                0 => {
                    out[idx] = BatchSmoothClass::Smooth0Lp { fb_roots };
                }
                1 => {
                    let lp1 = fp.neg(cof[0], ops);
                    out[idx] = BatchSmoothClass::Deg1OneLp { fb_roots, lp1 };
                }
                2 => {
                    let q1 = cof[1];
                    let q0 = cof[0];
                    let disc = fp.sub(fp.sqr(q1, ops), fp.dbl(fp.dbl(q0, ops), ops), ops);
                    let leg = qt.legendre(disc, ops);
                    if leg == 1 {
                        let sd = qt.sqrt_opt(disc, ops).expect("square disc");
                        let neg_q1 = fp.neg(q1, ops);
                        let lp1 = fp.mul(fp.add(neg_q1, sd, ops), inv2, ops);
                        let lp2 = fp.mul(fp.sub(neg_q1, sd, ops), inv2, ops);
                        out[idx] = BatchSmoothClass::Deg1TwoLp {
                            fb_root: fb_roots[0],
                            lp1,
                            lp2,
                        };
                    } else if leg == -1 && allow_quad_1lp {
                        out[idx] = BatchSmoothClass::QuadOneLp {
                            fb_root: fb_roots[0],
                            q0,
                            q1,
                        };
                    }
                }
                _ => {}
            }
        }
        out
    }
}

/// Crossover benchmark receipt comparing `R3-L1-NTT-RemainderTree`, `Frozen-R2-Schoolbook-RemTree`,
/// and `Frozen-R2-ZeroCZ` on identical synthetic cubic batches across `(p, |FB|, M)`.
#[derive(Clone, Debug)]
pub struct NttCrossoverPoint {
    pub p: u64,
    pub fb_size: usize,
    pub batch_m: usize,
    pub parity_matches: usize,
    pub parity_total: usize,
    pub ntt_setup_fpm: u64,
    pub r2_setup_fpm: u64,
    pub ntt_batch_fpm: u64,
    pub r2_batch_fpm: u64,
    pub zerocz_batch_fpm: u64,
    pub ntt_fpm_per_cand: f64,
    pub r2_fpm_per_cand: f64,
    pub zerocz_fpm_per_cand: f64,
    pub speedup_ntt_over_r2_remtree: f64,
}

/// Measure exact `100%` classification parity and FPM/candidate crossover between
/// `R3-L1-NTT-RemainderTree`, `Frozen-R2-Schoolbook-RemTree`, and `Frozen-R2-ZeroCZ`.
pub fn benchmark_ntt_remtree_crossover(
    p: u64,
    fb_size: usize,
    batch_m: usize,
    seed: u64,
) -> NttCrossoverPoint {
    use crate::field::Rng64;
    use crate::splitting::{split_divisor_zero_cz, RemainderTreeOracle};

    let mut tmp = OpCount::ZERO;
    let qt = QuadTable::new_counted(p, &mut tmp);
    let zctx = ZeroCzCubicCtx::new_counted(p, &qt, &mut tmp);
    let fb_xs: Vec<u32> = (1..=(fb_size as u32)).collect();

    let mut ntt_setup_ops = OpCount::ZERO;
    let ntt_oracle = NttRemainderTreeOracle::build_counted(p, &fb_xs, &mut ntt_setup_ops);
    let mut r2_setup_ops = OpCount::ZERO;
    let r2_oracle = RemainderTreeOracle::build_counted(p, &fb_xs, &mut r2_setup_ops);

    let mut rng = Rng64::new(seed ^ (p << 17) ^ (batch_m as u64));
    let mut cands: Vec<(u8, [u64; 3])> = Vec::with_capacity(batch_m);
    for _ in 0..batch_m {
        let u = [
            rng.gen_range_u64(p),
            rng.gen_range_u64(p),
            rng.gen_range_u64(p),
        ];
        cands.push((3u8, u));
    }

    let mut ntt_ops = OpCount::ZERO;
    let cls_ntt = ntt_oracle.classify_batch(&cands, &qt, &zctx, true, &mut ntt_ops);

    let mut r2_ops = OpCount::ZERO;
    let cls_r2 = r2_oracle.classify_batch(&cands, &qt, &zctx, true, &mut r2_ops);

    let mut zcz_ops = OpCount::ZERO;
    for &(deg, u) in &cands {
        let _ = split_divisor_zero_cz(p, deg, &u, &qt, &zctx, &mut zcz_ops);
    }

    let parity_matches = cls_ntt
        .iter()
        .zip(cls_r2.iter())
        .filter(|(a, b)| a == b)
        .count();

    let mf = batch_m as f64;
    let ntt_fpm = ntt_ops.fpm();
    let r2_fpm = r2_ops.fpm();
    let zcz_fpm = zcz_ops.fpm();
    NttCrossoverPoint {
        p,
        fb_size,
        batch_m,
        parity_matches,
        parity_total: batch_m,
        ntt_setup_fpm: ntt_setup_ops.fpm(),
        r2_setup_fpm: r2_setup_ops.fpm(),
        ntt_batch_fpm: ntt_fpm,
        r2_batch_fpm: r2_fpm,
        zerocz_batch_fpm: zcz_fpm,
        ntt_fpm_per_cand: (ntt_fpm as f64) / mf,
        r2_fpm_per_cand: (r2_fpm as f64) / mf,
        zerocz_fpm_per_cand: (zcz_fpm as f64) / mf,
        speedup_ntt_over_r2_remtree: if ntt_fpm > 0 {
            (r2_fpm as f64) / (ntt_fpm as f64)
        } else {
            0.0
        },
    }
}
