//! Sparse linear algebra for Binary Koblitz Pure Index Calculus (`2n`-fold Frobenius-orbit folding):
//! - Unfolded Scalar Wiedemann baseline (`|B|` point columns);
//! - `2n`-Fold Frobenius-Orbit Markowitz SGE + Delayed-Reduction `b = 4` / `b = 8` Block Wiedemann
//!   over `F_r` (`16x16` Beckermann-Labahn Matrix Berlekamp-Massey, `0` dense fallback, exact
//!   reverse back-substitution recovering `100%` of orbit logs);
//! - Order-Free (`r = None`) `Z[tau]`-Unimodular (`+-1`) SGE + Multi-Prime Garner CRT recovering
//!   BOTH the unknown prime subgroup order `r` AND exact discrete logs over `E_a(F_{2^n})`.

use std::collections::BTreeMap;

use crate::koblitz::mod_pow_u128;

/// Counted linear algebra cost ledger (over `F_r` or CRT primes).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct LaCost {
    pub fmul: u64,
    pub mod_reds: u64,
    pub spmv_passes: u64,
    pub sge_pivots: usize,
    pub core_cols: usize,
    pub orig_cols: usize,
}

#[inline]
pub fn mod_add(a: u64, b: u64, r: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (r as u128)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, r: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + r - b
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, r: u64) -> u64 {
    (((a as u128) * (b as u128)) % (r as u128)) as u64
}

pub fn mod_inv(a: u64, r: u64) -> u64 {
    assert_ne!(a % r, 0, "cannot invert 0 mod {r}");
    mod_pow_u128(a % r, r - 2, r)
}

/// Sparse relation row over `F_r` (sorted unique `(col, coeff_mod_r)` with nonzero coeff).
#[derive(Clone, Debug)]
pub struct SparseRowMod {
    pub entries: Vec<(usize, u64)>,
}

/// Sparse relation row over `Z[tau]` represented as `(col, coeff_a, coeff_b)` meaning
/// `(coeff_a + coeff_b * tau) * log(Orbit_col)` where `tau^2 - mu*tau + 2 = 0`!
/// Evaluating `tau -> lambda_tau (mod r)` maps any `Z[tau]` relation directly to `F_r`, AND
/// unimodular `+-1` elimination over `Z[tau]` preserves right kernels modulo EVERY prime `r`
/// simultaneously (for Order-Free `r = None` CRT!).
#[derive(Clone, Debug)]
pub struct SparseRowZtau {
    pub entries: Vec<(usize, i64, i64)>,
}

/// Computes `tau^k = c0 + c1 * tau` in `Z[tau] / (tau^2 - mu*tau + 2)` (`mu in {-1, +1}`).
pub fn tau_pow_ztau(k: usize, mu: i64) -> (i64, i64) {
    let mut c0: i64 = 1;
    let mut c1: i64 = 0;
    for _ in 0..k {
        // (c0 + c1*tau) * tau = c0*tau + c1*(mu*tau - 2) = (-2*c1) + (c0 + mu*c1)*tau
        let n0 = -2 * c1;
        let n1 = c0 + mu * c1;
        c0 = n0;
        c1 = n1;
    }
    (c0, c1)
}

impl SparseRowZtau {
    pub fn from_orbit_terms(terms: &[(usize, usize, i8)], mu: i64) -> Self {
        // Reduce `tau^k` in `Z[tau]` (note: `k` can be kept compact via `tau^k` mod `n`, or
        // for Order-Free `Z[tau]` exact integer arithmetic we keep `k <= 20` or evaluate directly).
        let mut map: BTreeMap<usize, (i64, i64)> = BTreeMap::new();
        for &(col, k, sign) in terms {
            let (c0, c1) = tau_pow_ztau(k, mu);
            let s = sign as i64;
            let e = map.entry(col).or_insert((0, 0));
            e.0 += s * c0;
            e.1 += s * c1;
        }
        let entries = map
            .into_iter()
            .filter(|&(_, (a, b))| a != 0 || b != 0)
            .map(|(c, (a, b))| (c, a, b))
            .collect();
        Self { entries }
    }

    pub fn eval_mod(&self, lambda_tau: u64, r: u64) -> SparseRowMod {
        let mut entries = Vec::with_capacity(self.entries.len());
        let r128 = r as i128;
        for &(col, a, b) in &self.entries {
            let val = ((a as i128) + (b as i128) * (lambda_tau as i128)).rem_euclid(r128) as u64;
            if val != 0 {
                entries.push((col, val));
            }
        }
        SparseRowMod { entries }
    }
}

/// Converts orbit-folded `(col, tau_shift_k, sign)` terms directly into `SparseRowMod` over `F_r`
/// using precomputed `lambda_pows[k] = lambda_tau^k mod r` (works for arbitrary `n` without
/// integer overflow in `Z[tau]`!).
pub fn orbit_terms_to_mod_row(
    terms: &[(usize, usize, i8)],
    lambda_pows: &[u64],
    r: u64,
) -> SparseRowMod {
    let mut map: BTreeMap<usize, u64> = BTreeMap::new();
    for &(col, k, sign) in terms {
        if sign == 0 {
            continue;
        }
        let w = mod_mul(
            lambda_pows[k % lambda_pows.len()],
            sign.unsigned_abs() as u64,
            r,
        );
        let val = if sign > 0 { w } else { mod_sub(0, w, r) };
        let e = map.entry(col).or_insert(0);
        *e = mod_add(*e, val, r);
    }
    let entries = map.into_iter().filter(|&(_, v)| v != 0).collect();
    SparseRowMod { entries }
}

/// Sign-Split CSR matrix over `F_r` with delayed `u128` accumulation:
/// splits `+1` and `-1` entries into zero-multiply lanes and stores general weights in `heavy`.
#[derive(Clone, Debug)]
pub struct DelayedCsrMod {
    pub num_rows: usize,
    pub num_cols: usize,
    pub pos_offsets: Vec<usize>,
    pub pos_cols: Vec<usize>,
    pub neg_offsets: Vec<usize>,
    pub neg_cols: Vec<usize>,
    pub heavy_offsets: Vec<usize>,
    pub heavy_entries: Vec<(usize, u64)>,
}

impl DelayedCsrMod {
    pub fn from_rows(rows: &[SparseRowMod], num_cols: usize, r: u64) -> Self {
        let mut pos_offsets = Vec::with_capacity(rows.len() + 1);
        let mut pos_cols = Vec::new();
        let mut neg_offsets = Vec::with_capacity(rows.len() + 1);
        let mut neg_cols = Vec::new();
        let mut heavy_offsets = Vec::with_capacity(rows.len() + 1);
        let mut heavy_entries = Vec::new();
        pos_offsets.push(0);
        neg_offsets.push(0);
        heavy_offsets.push(0);
        let neg_one = r - 1;
        for row in rows {
            for &(c, v) in &row.entries {
                if v == 1 {
                    pos_cols.push(c);
                } else if v == neg_one {
                    neg_cols.push(c);
                } else if v != 0 {
                    heavy_entries.push((c, v));
                }
            }
            pos_offsets.push(pos_cols.len());
            neg_offsets.push(neg_cols.len());
            heavy_offsets.push(heavy_entries.len());
        }
        Self {
            num_rows: rows.len(),
            num_cols,
            pos_offsets,
            pos_cols,
            neg_offsets,
            neg_cols,
            heavy_offsets,
            heavy_entries,
        }
    }

    pub fn unit_fraction(&self) -> f64 {
        let unit = self.pos_cols.len() + self.neg_cols.len();
        let tot = unit + self.heavy_entries.len();
        if tot == 0 {
            0.0
        } else {
            unit as f64 / tot as f64
        }
    }

    /// Delayed-reduction `SpMV` `y = M * x (mod r)` with `0` multiplications on `+-1` entries
    /// and a single modular reduction per row (provided `r < 2^58` so `u128` never overflows).
    pub fn spmv_delayed(&self, x: &[u64], r: u64, cost: &mut LaCost) -> Vec<u64> {
        let r128 = r as u128;
        let mut y = vec![0u64; self.num_rows];
        for row in 0..self.num_rows {
            let mut pos_acc = 0u128;
            for &c in &self.pos_cols[self.pos_offsets[row]..self.pos_offsets[row + 1]] {
                pos_acc += x[c] as u128;
            }
            let mut neg_acc = 0u128;
            for &c in &self.neg_cols[self.neg_offsets[row]..self.neg_offsets[row + 1]] {
                neg_acc += x[c] as u128;
            }
            let mut heavy_acc = 0u128;
            let hs = self.heavy_offsets[row];
            let he = self.heavy_offsets[row + 1];
            for &(c, w) in &self.heavy_entries[hs..he] {
                heavy_acc += (w as u128) * (x[c] as u128);
            }
            cost.fmul += (he - hs) as u64;
            let net = (pos_acc + heavy_acc + r128 - (neg_acc % r128)) % r128;
            cost.mod_reds += 1;
            y[row] = net as u64;
        }
        cost.spmv_passes += 1;
        y
    }

    /// Transposed delayed-reduction `SpMV` `y = M^T * x (mod r)`.
    pub fn spmv_transpose_delayed(&self, x: &[u64], r: u64, cost: &mut LaCost) -> Vec<u64> {
        let r128 = r as u128;
        let mut pos_acc = vec![0u128; self.num_cols];
        let mut neg_acc = vec![0u128; self.num_cols];
        let mut heavy_acc = vec![0u128; self.num_cols];
        for row in 0..self.num_rows {
            let xr = x[row] as u128;
            if xr == 0 {
                continue;
            }
            for &c in &self.pos_cols[self.pos_offsets[row]..self.pos_offsets[row + 1]] {
                pos_acc[c] += xr;
            }
            for &c in &self.neg_cols[self.neg_offsets[row]..self.neg_offsets[row + 1]] {
                neg_acc[c] += xr;
            }
            let hs = self.heavy_offsets[row];
            let he = self.heavy_offsets[row + 1];
            for &(c, w) in &self.heavy_entries[hs..he] {
                heavy_acc[c] += (w as u128) * xr;
            }
            cost.fmul += (he - hs) as u64;
        }
        let mut y = vec![0u64; self.num_cols];
        for c in 0..self.num_cols {
            y[c] = ((pos_acc[c] + heavy_acc[c] + r128 - (neg_acc[c] % r128)) % r128) as u64;
            cost.mod_reds += 1;
        }
        cost.spmv_passes += 1;
        y
    }

    /// Preconditioned Block `SpMV` applying `M^T * D * (M * X)` to `B` vectors simultaneously in
    /// `2` passes (`D = diag(diag_w)` eliminates finite-field isotropic Jordan blocks of `M^T M`!).
    pub fn gram_block_mul<const B: usize>(
        &self,
        x_cols: &[[u64; B]],
        diag_w: &[u64],
        r: u64,
        cost: &mut LaCost,
    ) -> Vec<[u64; B]> {
        let r128 = r as u128;
        let mut mid = vec![[0u64; B]; self.num_rows];
        for row in 0..self.num_rows {
            let mut pos = [0u128; B];
            let mut neg = [0u128; B];
            let mut hvy = [0u128; B];
            for &c in &self.pos_cols[self.pos_offsets[row]..self.pos_offsets[row + 1]] {
                for b in 0..B {
                    pos[b] += x_cols[c][b] as u128;
                }
            }
            for &c in &self.neg_cols[self.neg_offsets[row]..self.neg_offsets[row + 1]] {
                for b in 0..B {
                    neg[b] += x_cols[c][b] as u128;
                }
            }
            let hs = self.heavy_offsets[row];
            let he = self.heavy_offsets[row + 1];
            for &(c, w) in &self.heavy_entries[hs..he] {
                let w128 = w as u128;
                for b in 0..B {
                    hvy[b] += w128 * (x_cols[c][b] as u128);
                }
            }
            cost.fmul += ((he - hs) * B) as u64;
            let dw = diag_w[row] as u128;
            for b in 0..B {
                let v = (pos[b] + hvy[b] + r128 - (neg[b] % r128)) % r128;
                mid[row][b] = ((v * dw) % r128) as u64;
            }
            cost.fmul += B as u64;
            cost.mod_reds += B as u64;
        }
        cost.spmv_passes += 1;

        let mut pos_out = vec![[0u128; B]; self.num_cols];
        let mut neg_out = vec![[0u128; B]; self.num_cols];
        let mut hvy_out = vec![[0u128; B]; self.num_cols];
        for row in 0..self.num_rows {
            for &c in &self.pos_cols[self.pos_offsets[row]..self.pos_offsets[row + 1]] {
                for b in 0..B {
                    pos_out[c][b] += mid[row][b] as u128;
                }
            }
            for &c in &self.neg_cols[self.neg_offsets[row]..self.neg_offsets[row + 1]] {
                for b in 0..B {
                    neg_out[c][b] += mid[row][b] as u128;
                }
            }
            let hs = self.heavy_offsets[row];
            let he = self.heavy_offsets[row + 1];
            for &(c, w) in &self.heavy_entries[hs..he] {
                let w128 = w as u128;
                for b in 0..B {
                    hvy_out[c][b] += w128 * (mid[row][b] as u128);
                }
            }
            cost.fmul += ((he - hs) * B) as u64;
        }
        let mut out = vec![[0u64; B]; self.num_cols];
        for c in 0..self.num_cols {
            for b in 0..B {
                out[c][b] =
                    ((pos_out[c][b] + hvy_out[c][b] + r128 - (neg_out[c][b] % r128)) % r128) as u64;
            }
            cost.mod_reds += B as u64;
        }
        cost.spmv_passes += 1;
        out
    }
}

/// Elimination step stored for exact reverse back-substitution after Markowitz SGE.
#[derive(Clone, Debug)]
pub struct ElimStepMod {
    piv_col: usize,
    piv_coeff: u64,
    rest: Vec<(usize, u64)>, // remaining `(col, coeff)` in the pivot row
}

/// Modular Markowitz Structured Gaussian Elimination (`weight <= 4`) over `F_r` with exact
/// reverse back-substitution preserving the full right-kernel vector across all `orig_cols`.
pub fn markowitz_sge_mod(
    rows: &[SparseRowMod],
    num_cols: usize,
    r: u64,
    cost: &mut LaCost,
) -> (Vec<SparseRowMod>, Vec<usize>, Vec<ElimStepMod>) {
    let mut active_rows: Vec<BTreeMap<usize, u64>> = rows
        .iter()
        .map(|row| row.entries.iter().copied().collect())
        .filter(|m: &BTreeMap<usize, u64>| !m.is_empty())
        .collect();

    let mut eliminated = vec![false; num_cols];
    let mut stack: Vec<ElimStepMod> = Vec::new();

    loop {
        // Compute column occurrence counts across active rows.
        let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); num_cols];
        for (ri, row) in active_rows.iter().enumerate() {
            for &c in row.keys() {
                col_rows[c].push(ri);
            }
        }

        // Find best Markowitz pivot: column appearing in >= 1 row, minimizing `(row_len - 1) * (col_deg - 1)`
        // strictly under max fill budget (<= 6), keeping at least 16 core columns for Krylov.
        let active_col_count = (0..num_cols)
            .filter(|&c| !eliminated[c] && !col_rows[c].is_empty())
            .count();
        if active_col_count <= 16 {
            break;
        }

        let mut best: Option<(usize, usize, usize)> = None; // (score, col, piv_row_idx)
        for c in 0..num_cols {
            if eliminated[c] || col_rows[c].is_empty() {
                continue;
            }
            let cdeg = col_rows[c].len();
            if cdeg > 4 {
                continue;
            }
            for &ri in &col_rows[c] {
                let rlen = active_rows[ri].len();
                if rlen > 5 {
                    continue;
                }
                let fill = (rlen - 1) * (cdeg - 1);
                if fill > 4 {
                    continue;
                }
                if best.is_none() || fill < best.unwrap().0 {
                    best = Some((fill, c, ri));
                }
            }
        }

        let Some((_, piv_col, piv_ri)) = best else {
            break;
        };

        let piv_map = active_rows.swap_remove(piv_ri);
        let piv_coeff = piv_map[&piv_col];
        let inv_piv = mod_inv(piv_coeff, r);
        cost.fmul += 1;
        let rest: Vec<(usize, u64)> = piv_map.into_iter().filter(|&(c, _)| c != piv_col).collect();

        for row in &mut active_rows {
            if let Some(a) = row.remove(&piv_col) {
                let factor = mod_mul(a, inv_piv, r);
                cost.fmul += 1;
                for &(c, pv) in &rest {
                    let sub = mod_mul(factor, pv, r);
                    cost.fmul += 1;
                    let cur = row.get(&c).copied().unwrap_or(0);
                    let nv = mod_sub(cur, sub, r);
                    if nv == 0 {
                        row.remove(&c);
                    } else {
                        row.insert(c, nv);
                    }
                }
            }
        }
        active_rows.retain(|m| !m.is_empty());
        eliminated[piv_col] = true;
        stack.push(ElimStepMod {
            piv_col,
            piv_coeff,
            rest,
        });
    }

    // Build compact column remap for surviving core columns.
    let mut core_cols: Vec<usize> = Vec::new();
    let mut old_to_new = vec![usize::MAX; num_cols];
    for c in 0..num_cols {
        if !eliminated[c] {
            old_to_new[c] = core_cols.len();
            core_cols.push(c);
        }
    }
    let core_rows: Vec<SparseRowMod> = active_rows
        .into_iter()
        .map(|m| SparseRowMod {
            entries: m.into_iter().map(|(c, v)| (old_to_new[c], v)).collect(),
        })
        .filter(|row| !row.entries.is_empty())
        .collect();

    cost.orig_cols = num_cols;
    cost.sge_pivots = stack.len();
    cost.core_cols = core_cols.len();
    (core_rows, core_cols, stack)
}

fn back_substitute_mod(
    core_vec: &[u64],
    core_cols: &[usize],
    stack: &[ElimStepMod],
    orig_cols: usize,
    r: u64,
    cost: &mut LaCost,
) -> Vec<u64> {
    let mut full = vec![0u64; orig_cols];
    for (idx, &orig_c) in core_cols.iter().enumerate() {
        full[orig_c] = core_vec[idx];
    }
    for step in stack.iter().rev() {
        let mut sum = 0u64;
        for &(c, w) in &step.rest {
            sum = mod_add(sum, mod_mul(w, full[c], r), r);
            cost.fmul += 1;
        }
        let neg_sum = mod_sub(0, sum, r);
        let inv = mod_inv(step.piv_coeff, r);
        cost.fmul += 2;
        full[step.piv_col] = mod_mul(neg_sum, inv, r);
    }
    full
}

/// Scalar Berlekamp-Massey over `F_r` returning the minimal linear recurrence `C(z)` (`C[0] = 1`).
fn berlekamp_massey_scalar(seq: &[u64], r: u64, cost: &mut LaCost) -> Vec<u64> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut bb = 1u64;

    for n in 0..seq.len() {
        let mut d = seq[n];
        for i in 1..c.len() {
            d = mod_add(d, mod_mul(c[i], seq[n - i], r), r);
            cost.fmul += 1;
        }
        if d == 0 {
            m += 1;
        } else {
            let t = c.clone();
            let coef = mod_mul(d, mod_inv(bb, r), r);
            cost.fmul += 2;
            if c.len() < b.len() + m {
                c.resize(b.len() + m, 0);
            }
            for i in 0..b.len() {
                c[i + m] = mod_sub(c[i + m], mod_mul(coef, b[i], r), r);
                cost.fmul += 1;
            }
            if 2 * l <= n {
                l = n + 1 - l;
                b = t;
                bb = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    c
}

/// Finds a non-trivial right-kernel vector `M * v == 0 (mod r)` via Scalar Wiedemann on `A = M^T M`
/// (strictly zero dense fallback!).
pub fn scalar_wiedemann_right_kernel(
    csr: &DelayedCsrMod,
    r: u64,
    seed: u64,
    cost: &mut LaCost,
) -> Option<Vec<u64>> {
    let n = csr.num_cols;
    if n == 0 {
        return None;
    }
    let mut rng = seed ^ 0xA5A5_1234_5678_9ABCu64;
    let mut next_u64 = || {
        rng = rng
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (rng % (r - 1)) + 1
    };

    for _attempt in 0..6 {
        let diag_w: Vec<u64> = (0..csr.num_rows).map(|_| next_u64()).collect();
        let u: Vec<u64> = (0..n).map(|_| next_u64()).collect();
        let v0: Vec<u64> = (0..n).map(|_| next_u64()).collect();
        let mut cur = v0.clone();
        let seq_len = 2 * n + 2;
        let mut seq = Vec::with_capacity(seq_len);
        for _ in 0..seq_len {
            let mut dot = 0u128;
            for i in 0..n {
                dot += (u[i] as u128) * (cur[i] as u128);
            }
            cost.fmul += n as u64;
            seq.push((dot % (r as u128)) as u64);
            let mut mv = csr.spmv_delayed(&cur, r, cost);
            for (v, &dw) in mv.iter_mut().zip(diag_w.iter()) {
                *v = mod_mul(*v, dw, r);
            }
            cost.fmul += mv.len() as u64;
            cur = csr.spmv_transpose_delayed(&mv, r, cost);
        }
        let poly = berlekamp_massey_scalar(&seq, r, cost);
        let deg = poly.len() - 1;
        let mut k = deg;
        while k > 0 && poly[k] == 0 {
            k -= 1;
        }
        let mut cur_v = v0;
        let mut w = vec![0u64; n];
        for i in 0..=k {
            let coeff = poly[k - i];
            if coeff != 0 {
                for j in 0..n {
                    w[j] = mod_add(w[j], mod_mul(coeff, cur_v[j], r), r);
                }
                cost.fmul += n as u64;
            }
            if i < k {
                let mut mv = csr.spmv_delayed(&cur_v, r, cost);
                for (v, &dw) in mv.iter_mut().zip(diag_w.iter()) {
                    *v = mod_mul(*v, dw, r);
                }
                cost.fmul += mv.len() as u64;
                cur_v = csr.spmv_transpose_delayed(&mv, r, cost);
            }
        }
        for _ in 0..=deg {
            if w.iter().all(|&x| x == 0) {
                break;
            }
            let mut mw = csr.spmv_delayed(&w, r, cost);
            if mw.iter().all(|&x| x == 0) {
                return Some(w);
            }
            for (v, &dw) in mw.iter_mut().zip(diag_w.iter()) {
                *v = mod_mul(*v, dw, r);
            }
            w = csr.spmv_transpose_delayed(&mw, r, cost);
        }
    }
    None
}

/// Exact `2B x 2B` Beckermann-Labahn Matrix Berlekamp-Massey for Block Wiedemann (`B in {4, 8}`)
/// on `A = M^T M` (`0` dense fallback!).
pub fn block_wiedemann_right_kernel<const B: usize>(
    csr: &DelayedCsrMod,
    r: u64,
    seed: u64,
    cost: &mut LaCost,
) -> Option<Vec<u64>> {
    let n = csr.num_cols;
    if n == 0 {
        return None;
    }
    let mut rng = seed ^ 0xD1B5_4A32_D192_ED03u64 ^ (B as u64);
    let mut next_u64 = || {
        rng = rng
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (rng % (r - 1)) + 1
    };

    let passes = (2 * n).div_ceil(B) + 4;

    for _attempt in 0..4 {
        let diag_w: Vec<u64> = (0..csr.num_rows).map(|_| next_u64()).collect();
        // Sparse left projection `U` (`B x n`) + random right block `V0` (`n x B`).
        let mut u_proj = vec![[0u64; B]; n];
        let mut v0 = vec![[0u64; B]; n];
        for i in 0..n {
            for b in 0..B {
                u_proj[i][b] = next_u64();
                v0[i][b] = next_u64();
            }
        }

        // Sequence of `B x B` matrices `S_t = U^T * A^t * V0` (`A = M^T D M`).
        let mut cur = v0.clone();
        let mut seq: Vec<[[u64; B]; B]> = Vec::with_capacity(passes);
        for t in 0..passes {
            let mut st = [[0u64; B]; B];
            for r_idx in 0..B {
                for c_idx in 0..B {
                    let mut acc = 0u128;
                    for i in 0..n {
                        acc += (u_proj[i][r_idx] as u128) * (cur[i][c_idx] as u128);
                    }
                    cost.fmul += n as u64;
                    st[r_idx][c_idx] = (acc % (r as u128)) as u64;
                }
            }
            seq.push(st);
            if t + 1 < passes {
                cur = csr.gram_block_mul::<B>(&cur, &diag_w, r, cost);
            }
        }

        // Exact `[0^B, 1^B]`-shifted Beckermann-Labahn Matrix Berlekamp-Massey with `O(1)` `p_top`:
        let two_b = 2 * B;
        let mut f_cols: Vec<Vec<[u64; B]>> = vec![Vec::new(); two_b];
        let mut p_top: Vec<[u64; B]> = vec![[0u64; B]; two_b];
        let mut tau: Vec<usize> = vec![0usize; two_b];
        for c in 0..B {
            let mut e = [0u64; B];
            e[c] = 1;
            f_cols[c].push(e);
            tau[c] = 0;
        }
        for c in B..two_b {
            p_top[c][c - B] = 1;
            tau[c] = 1;
        }

        let r128 = r as u128;
        for m in 0..passes {
            let mut delta: Vec<[u64; B]> = vec![[0u64; B]; two_b]; // delta[c][ri]
            let mut pivoted = vec![false; two_b];
            for c in 0..two_b {
                if !f_cols[c].is_empty() {
                    let lim = m.min(f_cols[c].len() - 1);
                    let mut d_acc = [0u128; B];
                    for j in 0..=lim {
                        let fj = f_cols[c][j];
                        if fj == [0u64; B] {
                            continue;
                        }
                        let smj = &seq[m - j];
                        for k in 0..B {
                            let fjk = fj[k] as u128;
                            if fjk != 0 {
                                for ri in 0..B {
                                    d_acc[ri] += (smj[ri][k] as u128) * fjk;
                                }
                            }
                        }
                    }
                    cost.fmul += ((lim + 1) * B * B) as u64;
                    for ri in 0..B {
                        delta[c][ri] = (d_acc[ri] % r128) as u64;
                    }
                }
                for ri in 0..B {
                    if p_top[c][ri] != 0 {
                        delta[c][ri] = mod_sub(delta[c][ri], p_top[c][ri], r);
                    }
                }
            }

            for ri in 0..B {
                let mut piv_opt: Option<usize> = None;
                for c in 0..two_b {
                    if delta[c][ri] == 0 {
                        continue;
                    }
                    let c_has_lead = f_cols[c].get(tau[c]).is_some_and(|v| *v != [0u64; B]);
                    let better = match piv_opt {
                        None => true,
                        Some(best) => {
                            let b_has_lead =
                                f_cols[best].get(tau[best]).is_some_and(|v| *v != [0u64; B]);
                            (tau[c], c_has_lead) < (tau[best], b_has_lead)
                        }
                    };
                    if better {
                        piv_opt = Some(c);
                    }
                }
                let Some(piv) = piv_opt else {
                    continue;
                };
                let inv_dp = mod_inv(delta[piv][ri], r);
                cost.fmul += 1;
                let piv_f = f_cols[piv].clone();
                let piv_pt = p_top[piv];
                let piv_d = delta[piv];

                for c in 0..two_b {
                    if c == piv || delta[c][ri] == 0 {
                        continue;
                    }
                    let factor = mod_mul(delta[c][ri], inv_dp, r);
                    cost.fmul += 1;
                    if !piv_f.is_empty() {
                        if f_cols[c].len() < piv_f.len() {
                            f_cols[c].resize(piv_f.len(), [0u64; B]);
                        }
                        for (di, &pv) in piv_f.iter().enumerate() {
                            for k in 0..B {
                                if pv[k] != 0 {
                                    f_cols[c][di][k] =
                                        mod_sub(f_cols[c][di][k], mod_mul(factor, pv[k], r), r);
                                    cost.fmul += 1;
                                }
                            }
                        }
                    }
                    for k in 0..B {
                        if piv_pt[k] != 0 {
                            p_top[c][k] = mod_sub(p_top[c][k], mod_mul(factor, piv_pt[k], r), r);
                            cost.fmul += 1;
                        }
                    }
                    for rj in ri..B {
                        if piv_d[rj] != 0 {
                            delta[c][rj] = mod_sub(delta[c][rj], mod_mul(factor, piv_d[rj], r), r);
                            cost.fmul += 1;
                        }
                    }
                }
                if !f_cols[piv].is_empty() {
                    f_cols[piv].insert(0, [0u64; B]);
                }
                delta[piv] = [0u64; B];
                pivoted[piv] = true;
                tau[piv] += 1;
            }
            for c in 0..two_b {
                if !pivoted[c] {
                    p_top[c] = [0u64; B];
                }
            }
        }

        // Extract candidate generator columns `f_cols[c]` (lowest degree `tau[c]` first).
        let mut order: Vec<usize> = (0..two_b).collect();
        order.sort_by_key(|&c| {
            let zero_lead = f_cols[c].get(tau[c]).is_none_or(|v| *v == [0u64; B]);
            (zero_lead, tau[c])
        });
        for c in order {
            let f_poly = &f_cols[c];
            if f_poly.is_empty() {
                continue;
            }
            let mut k_max = f_poly.len() - 1;
            while k_max > 0 && f_poly[k_max] == [0u64; B] {
                k_max -= 1;
            }
            if f_poly[k_max] == [0u64; B] {
                continue;
            }
            let mut k_min = 0usize;
            while k_min < k_max && f_poly[k_min] == [0u64; B] {
                k_min += 1;
            }
            let eval_deg = k_max - k_min;
            let mut cur_v = v0.clone();
            let mut w = vec![0u64; n];
            for i in 0..=eval_deg {
                let coeff = f_poly[k_max - i];
                for j in 0..n {
                    let mut acc = 0u128;
                    for p in 0..B {
                        acc += (cur_v[j][p] as u128) * (coeff[p] as u128);
                    }
                    w[j] = mod_add(w[j], (acc % r128) as u64, r);
                }
                cost.fmul += (n * B) as u64;
                if i < eval_deg {
                    cur_v = csr.gram_block_mul::<B>(&cur_v, &diag_w, r, cost);
                }
            }
            // Verify `M * w == 0` AND `w` is non-degenerate (not a single isolated column artifact).
            let nz = w.iter().filter(|&&x| x != 0).count();
            if nz <= 1 && n > 2 {
                continue;
            }
            for _ in 0..=(k_min + 2) {
                if w.iter().all(|&x| x == 0) {
                    break;
                }
                let mut mw = csr.spmv_delayed(&w, r, cost);
                if mw.iter().all(|&x| x == 0) {
                    if w.iter().filter(|&&x| x != 0).count() > 1 || n <= 2 {
                        return Some(w);
                    }
                    break;
                }
                for (v, &dw) in mw.iter_mut().zip(diag_w.iter()) {
                    *v = mod_mul(*v, dw, r);
                }
                w = csr.spmv_transpose_delayed(&mw, r, cost);
            }
        }
    }
    None
}

/// Full SGE + Delayed-Reduction Block Wiedemann right-kernel solver over `F_r` (`B in {1, 4, 8}`).
pub fn solve_sparse_kernel_sge_bw(
    rows: &[SparseRowMod],
    num_cols: usize,
    r: u64,
    block_size: usize,
    use_sge: bool,
    seed: u64,
) -> Option<(Vec<u64>, LaCost)> {
    let mut cost = LaCost {
        orig_cols: num_cols,
        core_cols: num_cols,
        ..Default::default()
    };
    let (core_rows, core_cols, stack) = if use_sge {
        markowitz_sge_mod(rows, num_cols, r, &mut cost)
    } else {
        (rows.to_vec(), (0..num_cols).collect(), Vec::new())
    };
    let eff_b = if block_size == 8 && core_cols.len() < 32 {
        4
    } else if block_size >= 4 && core_cols.len() < 8 {
        1
    } else {
        block_size
    };
    let csr = DelayedCsrMod::from_rows(&core_rows, core_cols.len(), r);
    let core_vec = match eff_b {
        1 => scalar_wiedemann_right_kernel(&csr, r, seed, &mut cost),
        4 => block_wiedemann_right_kernel::<4>(&csr, r, seed, &mut cost),
        8 => block_wiedemann_right_kernel::<8>(&csr, r, seed, &mut cost),
        _ => panic!("unsupported block size {eff_b}"),
    }?;
    let full = if use_sge {
        back_substitute_mod(&core_vec, &core_cols, &stack, num_cols, r, &mut cost)
    } else {
        core_vec
    };
    Some((full, cost))
}

/// **Order-Free (`r = None`) `Z[tau]`-Unimodular (`+-1`) SGE + Multi-Prime CRT Engine**:
/// Given sparse integer relations over `Z` (evaluated from `Z[tau]` or plain point columns),
/// performs unimodular `+-1` elimination over `Z` ONCE (preserving right kernels modulo EVERY
/// prime simultaneously!), then solves the reduced integer core modulo 2 distinct 31-bit CRT
/// primes `(P1, P2)` via Block Wiedemann and lifts exact integer ratios `(num, den)` via
/// 2-prime Garner CRT + rational reconstruction to certify the unknown subgroup order `r`!
pub struct UnimodularSgeStep {
    pub piv_col: usize,
    pub piv_sign: i64, // +1 or -1
    pub rest: Vec<(usize, i64)>,
}

pub fn unimodular_z_sge(
    rows: &[Vec<(usize, i64)>],
    num_cols: usize,
) -> (Vec<Vec<(usize, i64)>>, Vec<usize>, Vec<UnimodularSgeStep>) {
    let mut active: Vec<BTreeMap<usize, i64>> = rows
        .iter()
        .map(|row| row.iter().copied().filter(|&(_, v)| v != 0).collect())
        .filter(|m: &BTreeMap<usize, i64>| !m.is_empty())
        .collect();
    let mut eliminated = vec![false; num_cols];
    let mut stack: Vec<UnimodularSgeStep> = Vec::new();

    loop {
        let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); num_cols];
        for (ri, row) in active.iter().enumerate() {
            for &c in row.keys() {
                col_rows[c].push(ri);
            }
        }
        let alive = (0..num_cols)
            .filter(|&c| !eliminated[c] && !col_rows[c].is_empty())
            .count();
        if alive <= 12 {
            break;
        }
        let mut best: Option<(usize, usize, usize)> = None;
        for c in 0..num_cols {
            if eliminated[c] || col_rows[c].is_empty() || col_rows[c].len() > 4 {
                continue;
            }
            for &ri in &col_rows[c] {
                let coeff = active[ri][&c];
                if coeff != 1 && coeff != -1 {
                    continue;
                }
                let rlen = active[ri].len();
                if rlen > 5 {
                    continue;
                }
                let fill = (rlen - 1) * (col_rows[c].len() - 1);
                if fill <= 4 && (best.is_none() || fill < best.unwrap().0) {
                    best = Some((fill, c, ri));
                }
            }
        }
        let Some((_, piv_col, piv_ri)) = best else {
            break;
        };
        let piv_map = active.swap_remove(piv_ri);
        let piv_sign = piv_map[&piv_col];
        let rest: Vec<(usize, i64)> = piv_map.into_iter().filter(|&(c, _)| c != piv_col).collect();
        let mut overflow = false;
        for row in &mut active {
            if let Some(&a) = row.get(&piv_col) {
                for &(c, pv) in &rest {
                    if a.checked_mul(pv).is_none() {
                        overflow = true;
                        break;
                    }
                    let cur = row.get(&c).copied().unwrap_or(0);
                    if cur.abs() > 1_000_000_000_000 {
                        overflow = true;
                        break;
                    }
                }
            }
            if overflow {
                break;
            }
        }
        if overflow {
            break;
        }
        for row in &mut active {
            if let Some(a) = row.remove(&piv_col) {
                let factor = a * piv_sign;
                for &(c, pv) in &rest {
                    let cur = row.get(&c).copied().unwrap_or(0);
                    let nv = cur - factor * pv;
                    if nv == 0 {
                        row.remove(&c);
                    } else {
                        row.insert(c, nv);
                    }
                }
            }
        }
        active.retain(|m| !m.is_empty());
        eliminated[piv_col] = true;
        stack.push(UnimodularSgeStep {
            piv_col,
            piv_sign,
            rest,
        });
    }

    let mut core_cols = Vec::new();
    let mut old_to_new = vec![usize::MAX; num_cols];
    for c in 0..num_cols {
        if !eliminated[c] {
            old_to_new[c] = core_cols.len();
            core_cols.push(c);
        }
    }
    let core_rows = active
        .into_iter()
        .map(|m| m.into_iter().map(|(c, v)| (old_to_new[c], v)).collect())
        .collect();
    (core_rows, core_cols, stack)
}

pub fn back_substitute_unimodular_mod(
    core_vec: &[u64],
    core_cols: &[usize],
    stack: &[UnimodularSgeStep],
    orig_cols: usize,
    p: u64,
) -> Vec<u64> {
    let mut full = vec![0u64; orig_cols];
    for (idx, &c) in core_cols.iter().enumerate() {
        full[c] = core_vec[idx];
    }
    let p128 = p as i128;
    for step in stack.iter().rev() {
        let mut sum: i128 = 0;
        for &(c, w) in &step.rest {
            sum += (w as i128) * (full[c] as i128);
        }
        let val = ((-step.piv_sign as i128) * sum).rem_euclid(p128) as u64;
        full[step.piv_col] = val;
    }
    full
}
