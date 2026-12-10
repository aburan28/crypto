//! R3-L1: Multi-Prime NTT + Newton-Reciprocal Fast Subproduct & Remainder Tree (`O(M log^2 M)`).
//!
//! Zero-dependency pure-Rust 2-prime NTT engine (`P1 = 998244353`, `P2 = 1004535809`, primitive root `g = 3`)
//! with Garner CRT reconstruction in `u128` -> `mod p` and Newton power-series reciprocal division
//! (`div_rem_ntt`: `rev(B)^{-1} mod x^{deg A - deg B + 1}`).
//!
//! **Honest Op Accounting**: Every NTT butterfly multiplication, twiddle step, inverse-N scaling,
//! CRT reconstruction multiplication, and Newton-reciprocal multiplication is charged to `OpCounter`
//! at `1 mul = 1 fmul`!

use crate::curve::Divisor7;
use crate::field::{fp_inv, fp_mul, fp_sub, FieldTables, OpCounter, Rng64};
use crate::poly::{Poly, VecPoly};
use crate::splitting::{try_split_divisor, FactorBase7, SplitDecomposition, SplitMode};

/// NTT Prime 1: `P1 = 119 * 2^23 + 1 = 998_244_353`, primitive root `3`.
pub const NTT_P1: u64 = 998_244_353;
/// NTT Prime 2: `P2 = 479 * 2^21 + 1 = 1_004_535_809`, primitive root `3`.
pub const NTT_P2: u64 = 1_004_535_809;
const NTT_G: u64 = 3;

/// Threshold below which schoolbook `VecPoly::mul` / `div_rem` is cheaper than 2-prime NTT.
const NTT_MUL_THRESHOLD: usize = 32;

#[inline]
fn mod_pow_ntt(mut base: u64, mut exp: u64, m: u64, ops: &mut OpCounter) -> u64 {
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            ops.fmul += 1;
            res = ((res as u128 * base as u128) % (m as u128)) as u64;
        }
        exp >>= 1;
        if exp > 0 {
            ops.fsqr += 1;
            base = ((base as u128 * base as u128) % (m as u128)) as u64;
        }
    }
    res
}

/// In-place iterative Cooley-Tukey radix-2 NTT modulo `m` (charging every butterfly mul to `ops`).
pub fn ntt_inplace(a: &mut [u64], invert: bool, m: u64, ops: &mut OpCounter) {
    let n = a.len();
    debug_assert!(n.is_power_of_two());
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            a.swap(i, j);
        }
    }

    let mut len = 2usize;
    while len <= n {
        let mut wlen = mod_pow_ntt(NTT_G, (m - 1) / (len as u64), m, ops);
        if invert {
            wlen = mod_pow_ntt(wlen, m - 2, m, ops);
        }
        let half = len >> 1;
        for chunk in a.chunks_exact_mut(len) {
            let mut w = 1u64;
            for k in 0..half {
                let u = chunk[k];
                ops.fmul += 1;
                let v = ((chunk[k + half] as u128 * w as u128) % (m as u128)) as u64;
                ops.fadd += 2;
                let s = u + v;
                chunk[k] = if s >= m { s - m } else { s };
                chunk[k + half] = if u >= v { u - v } else { u + m - v };
                ops.fmul += 1;
                w = ((w as u128 * wlen as u128) % (m as u128)) as u64;
            }
        }
        len <<= 1;
    }

    if invert {
        let inv_n = mod_pow_ntt(n as u64, m - 2, m, ops);
        for x in a.iter_mut() {
            ops.fmul += 1;
            *x = ((*x as u128 * inv_n as u128) % (m as u128)) as u64;
        }
    }
}

/// Exact polynomial multiplication over `F_p` via 2-prime NTT + Garner CRT in `u128`.
/// Falls back to schoolbook below `NTT_MUL_THRESHOLD` so small subtrees stay optimal.
pub fn ntt_mul(a: &VecPoly, b: &VecPoly, p: u64, ops: &mut OpCounter) -> VecPoly {
    if a.c.is_empty() || b.c.is_empty() {
        return VecPoly::zero();
    }
    if a.c.len().min(b.c.len()) < NTT_MUL_THRESHOLD {
        return a.mul(b, p, ops);
    }
    let out_len = a.c.len() + b.c.len() - 1;
    let n = out_len.next_power_of_two();

    let mut fa1 = vec![0u64; n];
    let mut fb1 = vec![0u64; n];
    let mut fa2 = vec![0u64; n];
    let mut fb2 = vec![0u64; n];
    for (i, &v) in a.c.iter().enumerate() {
        fa1[i] = v % NTT_P1;
        fa2[i] = v % NTT_P2;
    }
    for (i, &v) in b.c.iter().enumerate() {
        fb1[i] = v % NTT_P1;
        fb2[i] = v % NTT_P2;
    }

    ntt_inplace(&mut fa1, false, NTT_P1, ops);
    ntt_inplace(&mut fb1, false, NTT_P1, ops);
    for i in 0..n {
        ops.fmul += 1;
        fa1[i] = ((fa1[i] as u128 * fb1[i] as u128) % (NTT_P1 as u128)) as u64;
    }
    ntt_inplace(&mut fa1, true, NTT_P1, ops);

    ntt_inplace(&mut fa2, false, NTT_P2, ops);
    ntt_inplace(&mut fb2, false, NTT_P2, ops);
    for i in 0..n {
        ops.fmul += 1;
        fa2[i] = ((fa2[i] as u128 * fb2[i] as u128) % (NTT_P2 as u128)) as u64;
    }
    ntt_inplace(&mut fa2, true, NTT_P2, ops);

    // Garner CRT: `inv_p1_mod_p2 = P1^{-1} mod P2`
    let inv_p1_mod_p2 = mod_pow_ntt(NTT_P1 % NTT_P2, NTT_P2 - 2, NTT_P2, ops);
    let p_u128 = p as u128;
    let p1_u128 = NTT_P1 as u128;
    let p2_u128 = NTT_P2 as u128;
    let mut out = vec![0u64; out_len];
    for i in 0..out_len {
        let r1 = fa1[i] as u128;
        let r2 = fa2[i] as u128;
        let diff = if r2 >= (r1 % p2_u128) {
            r2 - (r1 % p2_u128)
        } else {
            r2 + p2_u128 - (r1 % p2_u128)
        };
        ops.fmul += 2;
        ops.fadd += 2;
        let k = (diff * (inv_p1_mod_p2 as u128)) % p2_u128;
        let val = r1 + k * p1_u128;
        out[i] = (val % p_u128) as u64;
    }
    let mut res = VecPoly { c: out };
    res.normalize();
    res
}

/// Computes `f(x)^{-1} mod x^m` via quadratic Newton iteration (`g_{2k} = g_k * (2 - f * g_k) mod x^{2k}`).
pub fn poly_inv_mod_xk_ntt(f: &VecPoly, m: usize, p: u64, ops: &mut OpCounter) -> VecPoly {
    debug_assert!(!f.c.is_empty() && f.c[0] != 0);
    let inv0 = fp_inv(p, f.c[0], ops);
    let mut g = VecPoly { c: vec![inv0] };
    let mut k = 1usize;
    while k < m {
        let next_k = (k * 2).min(m);
        let f_trunc = VecPoly {
            c: f.c[..f.c.len().min(next_k)].to_vec(),
        };
        let fg = ntt_mul(&f_trunc, &g, p, ops);
        let mut two_minus_fg = vec![0u64; next_k];
        for (i, slot) in two_minus_fg.iter_mut().enumerate().take(next_k) {
            let v = fg.c.get(i).copied().unwrap_or(0);
            *slot = if i == 0 {
                fp_sub(p, 2 % p, v, ops)
            } else if v == 0 {
                0
            } else {
                p - v
            };
        }
        let mut t_poly = VecPoly { c: two_minus_fg };
        t_poly.normalize();
        let mut g_next = ntt_mul(&g, &t_poly, p, ops);
        if g_next.c.len() > next_k {
            g_next.c.truncate(next_k);
        }
        g_next.normalize();
        g = g_next;
        k = next_k;
    }
    g
}

fn poly_rev(a: &VecPoly, len: usize) -> VecPoly {
    let mut c = vec![0u64; len];
    for (i, slot) in c.iter_mut().enumerate().take(len) {
        let idx = len - 1 - i;
        *slot = a.c.get(idx).copied().unwrap_or(0);
    }
    let mut res = VecPoly { c };
    res.normalize();
    res
}

/// Fast `O(D log D)` polynomial division with remainder over `F_p` using Newton reciprocal + 2-prime NTT.
pub fn div_rem_ntt(a: &VecPoly, b: &VecPoly, p: u64, ops: &mut OpCounter) -> (VecPoly, VecPoly) {
    debug_assert!(!b.c.is_empty());
    if a.c.len() < b.c.len() {
        return (VecPoly::zero(), a.clone());
    }
    let deg_a = a.c.len() - 1;
    let deg_b = b.c.len() - 1;
    let deg_q = deg_a - deg_b;
    if deg_b < NTT_MUL_THRESHOLD || deg_q < NTT_MUL_THRESHOLD {
        return a.div_rem(b, p, ops);
    }

    let rev_a = poly_rev(a, deg_a + 1);
    let rev_b = poly_rev(b, deg_b + 1);
    let inv_rev_b = poly_inv_mod_xk_ntt(&rev_b, deg_q + 1, p, ops);
    let rev_a_trunc = VecPoly {
        c: rev_a.c[..rev_a.c.len().min(deg_q + 1)].to_vec(),
    };
    let mut rev_q = ntt_mul(&rev_a_trunc, &inv_rev_b, p, ops);
    if rev_q.c.len() > deg_q + 1 {
        rev_q.c.truncate(deg_q + 1);
    }
    let q = poly_rev(&rev_q, deg_q + 1);
    let qb = ntt_mul(&q, b, p, ops);

    let mut rem_c = vec![0u64; a.c.len().max(qb.c.len())];
    for (i, slot) in rem_c.iter_mut().enumerate() {
        let av = a.c.get(i).copied().unwrap_or(0);
        let qbv = qb.c.get(i).copied().unwrap_or(0);
        *slot = fp_sub(p, av, qbv, ops);
    }
    let mut rem = VecPoly { c: rem_c };
    rem.normalize();
    (q, rem)
}

/// Fast `O(|B| log^2 |B|)` product of linear factors `prod (x - r_i)` via balanced 2-prime NTT tree.
pub fn product_of_linears_ntt(roots: &[u64], p: u64, ops: &mut OpCounter) -> VecPoly {
    if roots.is_empty() {
        return VecPoly::one();
    }
    let mut layer: Vec<VecPoly> = roots
        .iter()
        .map(|&r| VecPoly {
            c: vec![if r == 0 { 0 } else { p - (r % p) }, 1],
        })
        .collect();
    while layer.len() > 1 {
        let mut next = Vec::with_capacity(layer.len().div_ceil(2));
        let mut i = 0;
        while i + 1 < layer.len() {
            next.push(ntt_mul(&layer[i], &layer[i + 1], p, ops));
            i += 2;
        }
        if i < layer.len() {
            next.push(layer[i].clone());
        }
        layer = next;
    }
    layer.pop().unwrap()
}

/// R3-L1: Multi-Prime NTT + Newton-Reciprocal Subproduct & Remainder-Tree Batch Smoothness Oracle.
#[derive(Clone, Debug)]
pub struct NttRemainderOracle {
    pub p: u64,
    pub pb: VecPoly,
}

impl NttRemainderOracle {
    pub fn build(fb: &FactorBase7, ops: &mut OpCounter) -> Self {
        let xs: Vec<u64> = fb.points.iter().map(|&(x, _)| x).collect();
        let pb = product_of_linears_ntt(&xs, fb.p, ops);
        Self { p: fb.p, pb }
    }

    pub fn build_from_roots(roots: &[u64], p: u64, ops: &mut OpCounter) -> Self {
        let pb = product_of_linears_ntt(roots, p, ops);
        Self { p, pb }
    }

    /// Evaluates `P_B(x) mod u_i(x)` for a batch of `M` polynomials via NTT subproduct + remainder tree.
    pub fn batch_remainders(&self, us: &[Poly], ops: &mut OpCounter) -> Vec<Poly> {
        let m = us.len();
        if m == 0 {
            return Vec::new();
        }
        if m == 1 {
            let u_vp = VecPoly::from_poly(&us[0]);
            let (_, rem) = div_rem_ntt(&self.pb, &u_vp, self.p, ops);
            return vec![rem.to_poly()];
        }
        let mut tree: Vec<Vec<VecPoly>> = Vec::new();
        let leaves: Vec<VecPoly> = us.iter().map(VecPoly::from_poly).collect();
        tree.push(leaves);
        while tree.last().unwrap().len() > 1 {
            let prev = tree.last().unwrap();
            let mut next = Vec::with_capacity(prev.len().div_ceil(2));
            let mut i = 0;
            while i + 1 < prev.len() {
                next.push(ntt_mul(&prev[i], &prev[i + 1], self.p, ops));
                i += 2;
            }
            if i < prev.len() {
                next.push(prev[i].clone());
            }
            tree.push(next);
        }
        let root_prod = &tree.last().unwrap()[0];
        let (_, root_rem) = div_rem_ntt(&self.pb, root_prod, self.p, ops);
        let mut rems = vec![root_rem];
        for level in (0..tree.len() - 1).rev() {
            let nodes = &tree[level];
            let mut next_rems = Vec::with_capacity(nodes.len());
            for (idx, node) in nodes.iter().enumerate() {
                let parent_rem = &rems[idx / 2];
                let (_, r_child) = div_rem_ntt(parent_rem, node, self.p, ops);
                next_rems.push(r_child);
            }
            rems = next_rems;
        }
        rems.into_iter().map(|vp| vp.to_poly()).collect()
    }

    /// Classifies a batch of `M` divisors with 100% parity against `Frozen-R2-Frobenius-Quad2LP`.
    pub fn classify_batch(
        &self,
        divs: &[Divisor7],
        fb: &FactorBase7,
        tables: &FieldTables,
        rng: &mut Rng64,
        ops: &mut OpCounter,
    ) -> Vec<Option<SplitDecomposition>> {
        let us: Vec<Poly> = divs.iter().map(|d| d.u).collect();
        let rems = self.batch_remainders(&us, ops);
        let mut out = Vec::with_capacity(divs.len());
        for (div, rem) in divs.iter().zip(rems.iter()) {
            let g1 = div.u.gcd(rem, self.p, ops);
            let deg_u = div.u.deg();
            let deg_g1 = g1.deg();
            if deg_g1 == deg_u || deg_g1 == deg_u - 2 || deg_g1 == deg_u - 4 {
                out.push(try_split_divisor(
                    div,
                    SplitMode::Quad2Lp,
                    fb,
                    tables,
                    rng,
                    ops,
                ));
            } else {
                out.push(None);
            }
        }
        out
    }
}

/// Also expose `fp_mul` helper check for NTT parity tests.
pub fn ntt_eval_poly_at(poly: &VecPoly, x: u64, p: u64, ops: &mut OpCounter) -> u64 {
    let mut acc = 0u64;
    for &c in poly.c.iter().rev() {
        acc = fp_mul(p, acc, x, ops);
        ops.fadd += 1;
        acc += c;
        if acc >= p {
            acc -= p;
        }
    }
    acc
}
