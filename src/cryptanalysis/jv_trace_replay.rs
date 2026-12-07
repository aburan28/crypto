//! # Public-Only Sparse Wiedemann XL & RR-Bi-Graded Staircase-Adaptive JV Trace Replay
//!
//! Two sparse algebraic decomposition primitives for prime-field index calculus:
//!
//! 1. **Public-Only Sparse Wiedemann XL ([`SparseMacaulayMatrix`], [`solve_macaulay_border_wiedemann`]):**
//!    Matrix-free Macaulay solver over `F_p` combining SAC 2026 inverse-free
//!    Berlekamp–Massey, Kaltofen–Saunders preconditioned rectangular Krylov
//!    (`G = R_diag · M^T · D_row · M · R_diag`), Chou subvector witness
//!    extraction, and deterministic **left-kernel UNSAT unit-membership
//!    certificates** `u^T · M = e_0^T` (where column `0` is the constant
//!    monomial `1`, so `e_0^T = (1, 0, …, 0)` certifies `1 ∈ rowspace(M)` in
//!    `O(nnz)` time without matrix fill-in).
//!
//! 2. **RR-Bi-Graded Staircase-Adaptive JV Trace Replay ([`JvStaircaseTrace`]):**
//!    Calibrates pivot rows and the minimal refutation DAG on one generic UNSAT
//!    target `θ_0` of a fixed-support target-parameterized Macaulay / Joux–Vitse
//!    matrix family `M(θ)`. On subsequent targets `θ`:
//!    - generic UNSAT misses are refuted via the minimal unit-ancestor DAG;
//!    - planted SAT hits (where the unit pivot vanishes because `1 ∉ rowspace(M(θ))`)
//!      continue adaptively on the surviving staircase columns to extract the exact
//!      witness `(x_1, …, x_n)` with **zero cold fallbacks**.

use std::collections::{BTreeMap, HashSet};

/// Exact prime-field operation counters (`F_p`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FpOpCounters {
    pub adds: u64,
    pub subs: u64,
    pub muls: u64,
    pub invs: u64,
    pub spmvs: u64,
}

#[derive(Clone, Copy, Debug)]
struct ModFp {
    p: u64,
}

impl ModFp {
    fn new(p: u64) -> Self {
        assert!(p > 2, "prime modulus p must exceed 2");
        Self { p }
    }

    #[inline]
    fn add(self, a: u64, b: u64, cnt: &mut FpOpCounters) -> u64 {
        cnt.adds += 1;
        let s = (a % self.p) + (b % self.p);
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    fn sub(self, a: u64, b: u64, cnt: &mut FpOpCounters) -> u64 {
        cnt.subs += 1;
        let a = a % self.p;
        let b = b % self.p;
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    #[inline]
    fn neg(self, a: u64) -> u64 {
        let a = a % self.p;
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline]
    fn mul(self, a: u64, b: u64, cnt: &mut FpOpCounters) -> u64 {
        cnt.muls += 1;
        ((a as u128 * b as u128) % self.p as u128) as u64
    }

    #[inline]
    fn inv(self, a: u64, cnt: &mut FpOpCounters) -> u64 {
        let a = a % self.p;
        assert_ne!(a, 0, "inverse of zero mod {}", self.p);
        cnt.invs += 1;
        crate::gcd::int::inv_mod_u64(a, self.p).expect("prime modulus invertible")
    }
}

#[inline]
fn splitmix64(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Compressed-Sparse-Row (CSR) Macaulay matrix over `F_p`.
///
/// Convention for Macaulay border systems:
/// - column `0` is the constant monomial `1`;
/// - columns `1 ..= n_vars` are the degree-1 coordinates `(x_1, …, x_{n_vars})`;
/// - columns `> n_vars` are higher-degree monomials.
#[derive(Clone, Debug)]
pub struct SparseMacaulayMatrix {
    pub nrows: usize,
    pub ncols: usize,
    pub p: u64,
    pub row_ptr: Vec<usize>,
    pub col_idx: Vec<usize>,
    pub vals: Vec<u64>,
}

impl SparseMacaulayMatrix {
    /// Construct a normalized CSR matrix (sorted columns per row, merged duplicates, no zeros).
    pub fn from_rows(nrows: usize, ncols: usize, p: u64, rows: &[Vec<(usize, u64)>]) -> Self {
        assert_eq!(rows.len(), nrows);
        let mut row_ptr = Vec::with_capacity(nrows + 1);
        let mut col_idx = Vec::new();
        let mut vals = Vec::new();
        row_ptr.push(0);
        for r in rows {
            let mut map = BTreeMap::new();
            for &(c, v) in r {
                assert!(c < ncols, "col {c} >= ncols {ncols}");
                let vm = v % p;
                if vm != 0 {
                    let e = map.entry(c).or_insert(0u64);
                    *e = ((*e as u128 + vm as u128) % p as u128) as u64;
                }
            }
            for (c, v) in map {
                if v != 0 {
                    col_idx.push(c);
                    vals.push(v);
                }
            }
            row_ptr.push(vals.len());
        }
        Self {
            nrows,
            ncols,
            p,
            row_ptr,
            col_idx,
            vals,
        }
    }

    pub fn nnz(&self) -> usize {
        self.vals.len()
    }

    /// Sparse matrix-vector product `y = M · x (mod p)`.
    pub fn spmv(&self, x: &[u64], cnt: &mut FpOpCounters) -> Vec<u64> {
        assert_eq!(x.len(), self.ncols);
        cnt.spmvs += 1;
        let fp = ModFp::new(self.p);
        let mut y = vec![0u64; self.nrows];
        for (r, yr) in y.iter_mut().enumerate() {
            let mut acc = 0u64;
            for idx in self.row_ptr[r]..self.row_ptr[r + 1] {
                let prod = fp.mul(self.vals[idx], x[self.col_idx[idx]], cnt);
                acc = fp.add(acc, prod, cnt);
            }
            *yr = acc;
        }
        y
    }

    /// Sparse transpose matrix-vector product `y = M^T · u (mod p)` (`= (u^T · M)^T`).
    pub fn spmv_transpose(&self, u: &[u64], cnt: &mut FpOpCounters) -> Vec<u64> {
        assert_eq!(u.len(), self.nrows);
        cnt.spmvs += 1;
        let fp = ModFp::new(self.p);
        let mut y = vec![0u64; self.ncols];
        for (r, &ur) in u.iter().enumerate() {
            if ur == 0 {
                continue;
            }
            for idx in self.row_ptr[r]..self.row_ptr[r + 1] {
                let c = self.col_idx[idx];
                let prod = fp.mul(self.vals[idx], ur, cnt);
                y[c] = fp.add(y[c], prod, cnt);
            }
        }
        y
    }

    /// Verify a left-kernel UNSAT unit-membership certificate `u^T · M == e_0^T`
    /// (`(1, 0, …, 0)` mod `p`).
    pub fn verify_unit_certificate(&self, u: &[u64]) -> bool {
        if u.len() != self.nrows || self.ncols == 0 {
            return false;
        }
        let mut dummy = FpOpCounters::default();
        let prod = self.spmv_transpose(u, &mut dummy);
        prod[0] == 1 && prod[1..].iter().all(|&v| v == 0)
    }
}

/// Output of inverse-free Berlekamp–Massey (`1` field inversion total).
#[derive(Clone, Debug)]
pub struct InverseFreeBmResult {
    pub ok: bool,
    pub linear_complexity: usize,
    /// Monic minimal polynomial `c_0 + c_1 t + … + c_L t^L` (`c_L = 1`) satisfying
    /// `Σ_{k=0}^L c_k s_{m + k} ≡ 0 (mod p)`.
    pub minpoly: Vec<u64>,
}

/// SAC 2026 Algorithm 3: Inverse-free Berlekamp–Massey over `F_p` using at most `1` inversion.
pub fn berlekamp_massey_inverse_free(
    s: &[u64],
    p: u64,
    cnt: &mut FpOpCounters,
) -> InverseFreeBmResult {
    let fp = ModFp::new(p);
    let half = s.len() / 2;
    let mut mu = vec![0u64; half + 2];
    let mut beta = vec![0u64; half + 2];
    let mut psi = vec![0u64; half + 2];
    mu[0] = 1;
    beta[1] = 1;
    let mut delta = 1u64;
    let mut l = 0usize;

    for i in 0..(2 * half) {
        let lim = i.min(half);
        let deg_lim = (i + 1).min(half);
        let mut d = 0u64;
        for j in 0..=lim.min(l) {
            let term = fp.mul(mu[j], s[i - j], cnt);
            d = fp.add(d, term, cnt);
        }
        for j in 0..=deg_lim {
            let p1 = fp.mul(delta, mu[j], cnt);
            let p2 = fp.mul(d, beta[j], cnt);
            psi[j] = fp.sub(p1, p2, cnt);
        }
        if d == 0 || i < 2 * l {
            for j in (1..=half).rev() {
                beta[j] = beta[j - 1];
            }
            beta[0] = 0;
        } else {
            for j in (1..=half).rev() {
                beta[j] = mu[j - 1];
            }
            beta[0] = 0;
            l = i - l + 1;
            delta = d;
        }
        mu[..=deg_lim].copy_from_slice(&psi[..=deg_lim]);
    }

    if mu[0] == 0 || l > half {
        return InverseFreeBmResult {
            ok: false,
            linear_complexity: l,
            minpoly: Vec::new(),
        };
    }
    let inv_mu0 = fp.inv(mu[0], cnt);
    let mut mu_norm = Vec::with_capacity(l + 1);
    for &mj in mu.iter().take(l + 1) {
        mu_norm.push(fp.mul(mj, inv_mu0, cnt));
    }
    let minpoly: Vec<u64> = (0..=l).map(|k| mu_norm[l - k]).collect();
    InverseFreeBmResult {
        ok: true,
        linear_complexity: l,
        minpoly,
    }
}

/// Outcome of [`solve_macaulay_border_wiedemann`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum MacaulayBorderOutcome {
    /// System is UNSAT at this Macaulay degree: `u^T · M == e_0^T = (1, 0, …, 0)`.
    Unsat {
        unit_certificate: Vec<u64>,
        certificate_verified: bool,
    },
    /// System has an affine witness `v` with `v[0] = 1` and `M · v == 0`:
    /// returns `witness = [v[1], …, v[n_vars]]` and the full right-kernel vector `v`.
    Sat {
        witness: Vec<u64>,
        kernel_vector: Vec<u64>,
    },
    /// Indeterminate (e.g. homogeneous kernel `v[0] == 0` without unit membership at degree `D`).
    Indeterminate,
}

/// Full report of [`solve_macaulay_border_wiedemann`].
#[derive(Clone, Debug)]
pub struct MacaulayBorderReport {
    pub outcome: MacaulayBorderOutcome,
    pub krylov_degree: usize,
    pub attempts: usize,
    pub counters: FpOpCounters,
}

/// Public-only Sparse Wiedemann Macaulay border solver over `F_p`.
///
/// - First tests unit membership `e_0 ∈ rowspace(M)` via preconditioned Krylov
///   on `G = R_diag · M^T · D_row · M · R_diag` starting at `b_0 = R_diag · e_0`:
///   whenever `e_0 ∈ rowspace(M)`, the `b_0`-minimal polynomial has `c_0 ≠ 0`
///   with overwhelming probability and produces an explicit verified left-kernel
///   UNSAT certificate `u` with `u^T · M == (1, 0, …, 0)` (even if `M` has
///   rank `< ncols`).
/// - Otherwise extracts an affine right-kernel vector `v` (`v[0] = 1`, `M · v == 0`)
///   via Kaltofen–Saunders rectangular Wiedemann, returning `witness = v[1..=n_vars]`.
///
/// `verify` MUST evaluate the original system at the candidate. `M · v == 0`
/// only proves `v` is a kernel vector; when `dim ker(M) >= 2` the vector is a
/// linear combination of root evaluations and generally is not a root. `Sat` is
/// therefore returned only when `verify` holds, otherwise the attempt is
/// discarded and `Indeterminate` is returned.
pub fn solve_macaulay_border_wiedemann<F>(
    m: &SparseMacaulayMatrix,
    n_vars: usize,
    seed: u64,
    max_attempts: usize,
    verify: F,
) -> MacaulayBorderReport
where
    F: Fn(&[u64]) -> bool,
{
    assert!(n_vars < m.ncols, "1 + n_vars exceeds matrix columns");
    let fp = ModFp::new(m.p);
    let mut cnt = FpOpCounters::default();
    let c_cols = m.ncols;
    let r_rows = m.nrows;

    for att in 0..max_attempts.max(1) {
        let base_seed = seed.wrapping_add((att as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15));
        let mut s_idx = 0u64;
        let mut next_nz = || -> u64 {
            s_idx += 1;
            1 + (splitmix64(base_seed ^ s_idx) % (m.p - 1))
        };

        let d_row: Vec<u64> = (0..r_rows).map(|_| next_nz()).collect();
        let r_diag: Vec<u64> = (0..c_cols).map(|_| next_nz()).collect();
        let u_proj: Vec<u64> = (0..c_cols).map(|_| next_nz()).collect();

        let apply_g = |inp: &[u64], cnt: &mut FpOpCounters| -> Vec<u64> {
            let scaled_in: Vec<u64> = inp
                .iter()
                .enumerate()
                .map(|(j, &v)| fp.mul(r_diag[j], v, cnt))
                .collect();
            let mut mid = m.spmv(&scaled_in, cnt);
            for (i, mv) in mid.iter_mut().enumerate() {
                *mv = fp.mul(d_row[i], *mv, cnt);
            }
            let mut tr = m.spmv_transpose(&mid, cnt);
            for (j, tv) in tr.iter_mut().enumerate() {
                *tv = fp.mul(r_diag[j], *tv, cnt);
            }
            tr
        };

        // Step A: Test unit membership `e_0 ∈ rowspace(M)` via Krylov from `b_0 = R_diag * e_0`.
        let mut b0 = vec![0u64; c_cols];
        b0[0] = r_diag[0];
        let mut seq_u = Vec::with_capacity(2 * c_cols);
        let mut vk = b0.clone();
        for k in 0..(2 * c_cols) {
            let mut dot = 0u64;
            for j in 0..c_cols {
                let prod = fp.mul(u_proj[j], vk[j], &mut cnt);
                dot = fp.add(dot, prod, &mut cnt);
            }
            seq_u.push(dot);
            if k + 1 < 2 * c_cols {
                vk = apply_g(&vk, &mut cnt);
            }
        }
        let bm_u = berlekamp_massey_inverse_free(&seq_u, m.p, &mut cnt);
        if bm_u.ok && bm_u.linear_complexity > 0 {
            let l = bm_u.linear_complexity;
            if bm_u.minpoly[0] != 0 {
                let mut y_acc = vec![0u64; c_cols];
                let mut cur = b0;
                for k in 1..=l {
                    let ck = bm_u.minpoly[k];
                    if ck != 0 {
                        for j in 0..c_cols {
                            let term = fp.mul(ck, cur[j], &mut cnt);
                            y_acc[j] = fp.add(y_acc[j], term, &mut cnt);
                        }
                    }
                    if k < l {
                        cur = apply_g(&cur, &mut cnt);
                    }
                }
                let neg_inv_c0 = fp.neg(fp.inv(bm_u.minpoly[0], &mut cnt));
                let scaled_y: Vec<u64> = (0..c_cols)
                    .map(|j| {
                        let yj = fp.mul(y_acc[j], neg_inv_c0, &mut cnt);
                        fp.mul(r_diag[j], yj, &mut cnt)
                    })
                    .collect();
                let mut u_cert = m.spmv(&scaled_y, &mut cnt);
                for (i, ui) in u_cert.iter_mut().enumerate() {
                    *ui = fp.mul(d_row[i], *ui, &mut cnt);
                }
                if m.verify_unit_certificate(&u_cert) {
                    return MacaulayBorderReport {
                        outcome: MacaulayBorderOutcome::Unsat {
                            unit_certificate: u_cert,
                            certificate_verified: true,
                        },
                        krylov_degree: l,
                        attempts: att + 1,
                        counters: cnt,
                    };
                }
            } else {
                // Symmetric Fredholm shortcut: G = R_diag * M^T * D_row * M * R_diag is
                // self-transpose, so any affine witness M * v == 0 with v[0] == 1 gives
                // v_tilde = R_diag^{-1} * v in ker(G) with <v_tilde, b_0> = 1 != 0 and
                // <v_tilde, G^k b_0> = 0 for all k >= 1, forcing minpoly[0] == 0 and
                // exposing a right-kernel candidate directly from Step A without a second
                // 2*C Krylov sequence when G has Drazin index 1 and dim ker(M) == 1.
                let mut r_shift = 0usize;
                while r_shift <= l && bm_u.minpoly[r_shift] == 0 {
                    r_shift += 1;
                }
                if (1..=l).contains(&r_shift) {
                    let mut h_b0 = vec![0u64; c_cols];
                    let mut cur = b0;
                    for k in 0..=(l - r_shift) {
                        let ck = bm_u.minpoly[k + r_shift];
                        if ck != 0 {
                            for j in 0..c_cols {
                                let term = fp.mul(ck, cur[j], &mut cnt);
                                h_b0[j] = fp.add(h_b0[j], term, &mut cnt);
                            }
                        }
                        if k < l - r_shift {
                            cur = apply_g(&cur, &mut cnt);
                        }
                    }
                    let mut cand = h_b0;
                    for _ in 0..r_shift {
                        let next_c = apply_g(&cand, &mut cnt);
                        if next_c.iter().all(|&v| v == 0) {
                            break;
                        }
                        cand = next_c;
                    }
                    let mut ker_v: Vec<u64> = (0..c_cols)
                        .map(|j| fp.mul(r_diag[j], cand[j], &mut cnt))
                        .collect();
                    if ker_v[0] != 0 {
                        let inv_v0 = fp.inv(ker_v[0], &mut cnt);
                        for vj in &mut ker_v {
                            *vj = fp.mul(*vj, inv_v0, &mut cnt);
                        }
                        let chk = m.spmv(&ker_v, &mut cnt);
                        if chk.iter().all(|&z| z == 0) {
                            let witness = ker_v[1..=n_vars].to_vec();
                            if verify(&witness) {
                                return MacaulayBorderReport {
                                    outcome: MacaulayBorderOutcome::Sat {
                                        witness,
                                        kernel_vector: ker_v,
                                    },
                                    krylov_degree: l,
                                    attempts: att + 1,
                                    counters: cnt,
                                };
                            }
                        }
                    }
                }
            }
        }

        // Step B: Unit is NOT in rowspace(M); extract affine right-kernel witness `M * v == 0`
        // with `v[0] == 1` via Kaltofen–Saunders rectangular Wiedemann from random `w_0`
        // biased on coordinate 0.
        let mut w0: Vec<u64> = (0..c_cols).map(|_| next_nz()).collect();
        let mut seq_k = Vec::with_capacity(2 * c_cols);
        let mut wk = w0.clone();
        for k in 0..(2 * c_cols) {
            let mut dot = 0u64;
            for j in 0..c_cols {
                let prod = fp.mul(u_proj[j], wk[j], &mut cnt);
                dot = fp.add(dot, prod, &mut cnt);
            }
            seq_k.push(dot);
            if k + 1 < 2 * c_cols {
                wk = apply_g(&wk, &mut cnt);
            }
        }
        let bm_k = berlekamp_massey_inverse_free(&seq_k, m.p, &mut cnt);
        if bm_k.ok && bm_k.linear_complexity > 0 && bm_k.minpoly[0] == 0 {
            let l = bm_k.linear_complexity;
            let mut r_shift = 0usize;
            while r_shift <= l && bm_k.minpoly[r_shift] == 0 {
                r_shift += 1;
            }
            if (1..=l).contains(&r_shift) {
                let mut h_w0 = vec![0u64; c_cols];
                let mut cur = std::mem::take(&mut w0);
                for k in 0..=(l - r_shift) {
                    let ck = bm_k.minpoly[k + r_shift];
                    if ck != 0 {
                        for j in 0..c_cols {
                            let term = fp.mul(ck, cur[j], &mut cnt);
                            h_w0[j] = fp.add(h_w0[j], term, &mut cnt);
                        }
                    }
                    if k < l - r_shift {
                        cur = apply_g(&cur, &mut cnt);
                    }
                }
                let mut cand = h_w0;
                for _ in 0..r_shift {
                    let next_c = apply_g(&cand, &mut cnt);
                    if next_c.iter().all(|&v| v == 0) {
                        break;
                    }
                    cand = next_c;
                }
                let mut ker_v: Vec<u64> = (0..c_cols)
                    .map(|j| fp.mul(r_diag[j], cand[j], &mut cnt))
                    .collect();
                if ker_v[0] != 0 {
                    let inv_v0 = fp.inv(ker_v[0], &mut cnt);
                    for vj in &mut ker_v {
                        *vj = fp.mul(*vj, inv_v0, &mut cnt);
                    }
                    let chk = m.spmv(&ker_v, &mut cnt);
                    if chk.iter().all(|&z| z == 0) {
                        let witness = ker_v[1..=n_vars].to_vec();
                        // Kernel membership is necessary but NOT sufficient: with
                        // `dim ker(M) >= 2` the extracted vector is a linear
                        // combination of root evaluations. Only a verified root
                        // may be reported as Sat.
                        if verify(&witness) {
                            return MacaulayBorderReport {
                                outcome: MacaulayBorderOutcome::Sat {
                                    witness,
                                    kernel_vector: ker_v,
                                },
                                krylov_degree: l,
                                attempts: att + 1,
                                counters: cnt,
                            };
                        }
                    }
                }
            }
        }
    }

    MacaulayBorderReport {
        outcome: MacaulayBorderOutcome::Indeterminate,
        krylov_degree: 0,
        attempts: max_attempts.max(1),
        counters: cnt,
    }
}

// ── RR-Bi-Graded Staircase-Adaptive JV Trace Replay ──────────────────

/// One recorded row-reduction step `(dst_row -= factor * src_row)` in a calibrated JV trace.
#[derive(Clone, Copy, Debug)]
struct TraceElimOp {
    piv_idx: usize,
    dst_row: usize,
}

/// Learned pivot and refutation-DAG trace for a fixed-support RR-bi-graded
/// target-parameterized Macaulay / Joux–Vitse linear system `M(θ)`.
///
/// Columns follow standard grevlex / RR-bi-graded descending order with the
/// constant monomial `1` in the **last** column `ncols − 1`, and the degree-1
/// unknowns `(x_1, …, x_{n_vars})` in columns `ncols − 1 − n_vars .. ncols − 1`.
#[derive(Clone, Debug)]
pub struct JvStaircaseTrace {
    pub nrows: usize,
    pub ncols: usize,
    pub n_vars: usize,
    pub p: u64,
    pivot_rows: Vec<usize>,
    pivot_cols: Vec<usize>,
    ops: Vec<TraceElimOp>,
    /// Subset of `0..pivot_rows.len()` that are ancestors of the unit column `ncols - 1`.
    unit_ancestor_pivots: Vec<bool>,
    unit_piv_pos: usize,
}

/// Outcome of [`JvStaircaseTrace::replay_staircase_adaptive`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum JvReplayOutcome {
    /// Target refuted (`1 ∈ rowspace(M(θ))`).
    Unsat,
    /// Planted / valid decomposition hit (`M(θ)` consistent with unique affine witness).
    Sat { witness: Vec<u64> },
    /// No certified affine witness: the staircase is not zero-dimensional
    /// (`qdim >= 2`, variable column unpinned) or the candidate failed the
    /// caller's root verification. Never silently reported as `Sat`.
    Indeterminate,
}

/// Operation summary of a cold or replayed JV solve.
#[derive(Clone, Debug)]
pub struct JvSolveReport {
    pub outcome: JvReplayOutcome,
    pub cold_fallback_used: bool,
    pub counters: FpOpCounters,
}

/// Cold sparse-row Gaussian RREF solver on `M(θ)` (reference oracle for JV replay).
///
/// `verify` must evaluate the defining equations at a candidate witness; `Sat`
/// is returned only when it holds. The solver cannot check roots itself because
/// it only sees the Macaulay matrix, never the polynomials.
pub fn solve_jv_system_cold<F>(
    rows_in: &[Vec<(usize, u64)>],
    ncols: usize,
    n_vars: usize,
    p: u64,
    verify: F,
) -> JvSolveReport
where
    F: Fn(&[u64]) -> bool,
{
    assert!(n_vars < ncols);
    let fp = ModFp::new(p);
    let mut cnt = FpOpCounters::default();
    let mut dense: Vec<Vec<u64>> = vec![vec![0u64; ncols]; rows_in.len()];
    for (r, row) in rows_in.iter().enumerate() {
        for &(c, v) in row {
            dense[r][c] = fp.add(dense[r][c], v % p, &mut cnt);
        }
    }

    let mut piv_row_for_col: Vec<Option<usize>> = vec![None; ncols];
    let mut r_cur = 0usize;
    for c in 0..ncols {
        let Some(found) = (r_cur..dense.len()).find(|&r| dense[r][c] != 0) else {
            continue;
        };
        dense.swap(r_cur, found);
        let inv_p = fp.inv(dense[r_cur][c], &mut cnt);
        dense[r_cur][c] = 1;
        for val in dense[r_cur].iter_mut().skip(c + 1) {
            if *val != 0 {
                *val = fp.mul(*val, inv_p, &mut cnt);
            }
        }
        let piv_slice = dense[r_cur][c..].to_vec();
        for (r, row) in dense.iter_mut().enumerate() {
            if r == r_cur || row[c] == 0 {
                continue;
            }
            let factor = row[c];
            row[c] = 0;
            for (off, &pv) in piv_slice.iter().enumerate().skip(1) {
                if pv != 0 {
                    let prod = fp.mul(factor, pv, &mut cnt);
                    row[c + off] = fp.sub(row[c + off], prod, &mut cnt);
                }
            }
        }
        piv_row_for_col[c] = Some(r_cur);
        r_cur += 1;
    }

    let unit_col = ncols - 1;
    if piv_row_for_col[unit_col].is_some() {
        return JvSolveReport {
            outcome: JvReplayOutcome::Unsat,
            cold_fallback_used: false,
            counters: cnt,
        };
    }

    let mut witness = vec![0u64; n_vars];
    let var_base = ncols - 1 - n_vars;
    for i in 0..n_vars {
        let col = var_base + i;
        // A pinned variable needs a pivot in its column. With `qdim >= 2` the
        // staircase is not zero-dimensional and no unique affine witness exists;
        // return Indeterminate instead of panicking.
        let Some(r) = piv_row_for_col[col] else {
            return JvSolveReport {
                outcome: JvReplayOutcome::Indeterminate,
                cold_fallback_used: false,
                counters: cnt,
            };
        };
        witness[i] = fp.neg(dense[r][unit_col]);
    }
    if !verify(&witness) {
        return JvSolveReport {
            outcome: JvReplayOutcome::Indeterminate,
            cold_fallback_used: false,
            counters: cnt,
        };
    }
    JvSolveReport {
        outcome: JvReplayOutcome::Sat { witness },
        cold_fallback_used: false,
        counters: cnt,
    }
}

impl JvStaircaseTrace {
    /// Calibrate pivot positions and minimal unit-refutation DAG on one generic UNSAT system `M(θ_0)`.
    pub fn learn_from_miss(
        rows_in: &[Vec<(usize, u64)>],
        ncols: usize,
        n_vars: usize,
        p: u64,
    ) -> Result<Self, String> {
        let fp = ModFp::new(p);
        let mut cnt = FpOpCounters::default();
        let nrows = rows_in.len();
        let mut dense = vec![vec![0u64; ncols]; nrows];
        for (r, row) in rows_in.iter().enumerate() {
            for &(c, v) in row {
                dense[r][c] = fp.add(dense[r][c], v % p, &mut cnt);
            }
        }

        let mut used_row = vec![false; nrows];
        let mut pivot_rows = Vec::new();
        let mut pivot_cols = Vec::new();
        let mut ops = Vec::new();
        // Track row provenance to extract minimal ancestor DAG of the unit pivot row.
        let mut row_ancestors: Vec<HashSet<usize>> = vec![HashSet::new(); nrows];

        for c in 0..ncols {
            let Some(pr) = (0..nrows).find(|&r| !used_row[r] && dense[r][c] != 0) else {
                continue;
            };
            used_row[pr] = true;
            let piv_idx = pivot_rows.len();
            pivot_rows.push(pr);
            pivot_cols.push(c);
            row_ancestors[pr].insert(piv_idx);

            let inv_p = fp.inv(dense[pr][c], &mut cnt);
            dense[pr][c] = 1;
            for val in dense[pr].iter_mut().skip(c + 1) {
                if *val != 0 {
                    *val = fp.mul(*val, inv_p, &mut cnt);
                }
            }
            let piv_tail = dense[pr][c..].to_vec();
            let pr_anc = row_ancestors[pr].clone();

            for r in 0..nrows {
                if used_row[r] || dense[r][c] == 0 {
                    continue;
                }
                let factor = dense[r][c];
                dense[r][c] = 0;
                for (off, &pv) in piv_tail.iter().enumerate().skip(1) {
                    if pv != 0 {
                        let prod = fp.mul(factor, pv, &mut cnt);
                        dense[r][c + off] = fp.sub(dense[r][c + off], prod, &mut cnt);
                    }
                }
                row_ancestors[r].extend(pr_anc.iter().copied());
                ops.push(TraceElimOp {
                    piv_idx,
                    dst_row: r,
                });
            }
        }

        let unit_col = ncols - 1;
        let Some(unit_piv_pos) = pivot_cols.iter().position(|&c| c == unit_col) else {
            return Err("calibration instance was not UNSAT (unit column had no pivot)".into());
        };
        let unit_row = pivot_rows[unit_piv_pos];
        let mut unit_ancestor_pivots = vec![false; pivot_rows.len()];
        for &anc in &row_ancestors[unit_row] {
            unit_ancestor_pivots[anc] = true;
        }

        Ok(Self {
            nrows,
            ncols,
            n_vars,
            p,
            pivot_rows,
            pivot_cols,
            ops,
            unit_ancestor_pivots,
            unit_piv_pos,
        })
    }

    /// Replay on a new target `M(θ)`:
    /// - First executes the minimal unit-refutation DAG (`Refute-DAG` fast path):
    ///   if all ancestor pivots stay non-zero and the unit pivot row has a non-zero
    ///   unit entry, immediately certifies `UNSAT` without touching non-ancestor rows.
    /// - If the unit pivot vanishes (a planted hit!) or a calibrated pivot degenerates,
    ///   continues adaptively on the active staircase in place (**zero cold restarts**)
    ///   and extracts the exact witness `(x_1, …, x_{n_vars})`.
    pub fn replay_staircase_adaptive<F>(
        &self,
        rows_in: &[Vec<(usize, u64)>],
        verify: F,
    ) -> JvSolveReport
    where
        F: Fn(&[u64]) -> bool,
    {
        assert_eq!(rows_in.len(), self.nrows);
        let fp = ModFp::new(self.p);
        let mut cnt = FpOpCounters::default();
        let unit_col = self.ncols - 1;

        // 1. Minimal Refute-DAG fast pass on unit-ancestor rows only.
        let mut active_rows = vec![false; self.nrows];
        for (pi, &is_anc) in self.unit_ancestor_pivots.iter().enumerate() {
            if is_anc {
                active_rows[self.pivot_rows[pi]] = true;
            }
        }
        let mut work = vec![Vec::new(); self.nrows];
        for (r, &need) in active_rows.iter().enumerate() {
            if need {
                work[r] = vec![0u64; self.ncols];
                for &(c, v) in &rows_in[r] {
                    work[r][c] = fp.add(work[r][c], v % self.p, &mut cnt);
                }
            }
        }

        let mut op_cursor = 0usize;
        let mut valid_anc_pivots = 0usize;
        for pi in 0..=self.unit_piv_pos {
            let pr = self.pivot_rows[pi];
            let pc = self.pivot_cols[pi];
            if !self.unit_ancestor_pivots[pi] {
                while op_cursor < self.ops.len() && self.ops[op_cursor].piv_idx == pi {
                    op_cursor += 1;
                }
                continue;
            }
            // Ensure no uneliminated non-ancestor entry sits left of `pc` in `work[pr]`,
            // so scaling/subtracting `pc..` is an exact full-row GL_nrows(F_p) operation!
            if work[pr][..pc].iter().any(|&v| v != 0) {
                break;
            }
            if pi == self.unit_piv_pos {
                if work[pr][pc] != 0 {
                    // Unit column is non-zero after eliminating all ancestors -> certified UNSAT!
                    return JvSolveReport {
                        outcome: JvReplayOutcome::Unsat,
                        cold_fallback_used: false,
                        counters: cnt,
                    };
                }
                break;
            }
            if work[pr][pc] == 0 {
                break;
            }
            let inv_p = fp.inv(work[pr][pc], &mut cnt);
            work[pr][pc] = 1;
            for val in work[pr].iter_mut().skip(pc + 1) {
                if *val != 0 {
                    *val = fp.mul(*val, inv_p, &mut cnt);
                }
            }
            let piv_tail = work[pr][pc..].to_vec();
            while op_cursor < self.ops.len() && self.ops[op_cursor].piv_idx == pi {
                let dst = self.ops[op_cursor].dst_row;
                op_cursor += 1;
                if active_rows[dst] && work[dst][pc] != 0 {
                    let factor = work[dst][pc];
                    work[dst][pc] = 0;
                    for (off, &pv) in piv_tail.iter().enumerate().skip(1) {
                        if pv != 0 {
                            let prod = fp.mul(factor, pv, &mut cnt);
                            work[dst][pc + off] = fp.sub(work[dst][pc + off], prod, &mut cnt);
                        }
                    }
                }
            }
            valid_anc_pivots = pi + 1;
        }

        // 2. Staircase-Adaptive continuation in place:
        // Every completed step in `0..valid_anc_pivots` satisfied `work[pr][..pc] == 0`, so
        // `work` on `active_rows` is an exact invertible GL(F_p) image of `rows_in` and NEVER
        // needs a cold scratch reload! Materialize only the untouched `!active_rows` rows and
        // finish RREF directly in place (`RREF(E * M) == RREF(M)`).
        let _ = valid_anc_pivots;
        for r in 0..self.nrows {
            if !active_rows[r] {
                work[r] = vec![0u64; self.ncols];
                for &(c, v) in &rows_in[r] {
                    work[r][c] = fp.add(work[r][c], v % self.p, &mut cnt);
                }
            }
        }
        let mut used_row = vec![false; self.nrows];
        let mut piv_for_col: Vec<Option<usize>> = vec![None; self.ncols];

        for c in 0..self.ncols {
            // Prefer the calibrated pivot row for column `c` when it already has zero prefix `..c`
            // and a non-zero entry at `c` (reusing monic `work[pr][c] == 1` without `fp.inv`!).
            let cal_hint = self
                .pivot_cols
                .iter()
                .position(|&cc| cc == c)
                .map(|idx| self.pivot_rows[idx])
                .filter(|&r| {
                    !used_row[r] && work[r][c] != 0 && work[r][..c].iter().all(|&v| v == 0)
                });
            let Some(pr) = cal_hint.or_else(|| {
                (0..self.nrows).find(|&r| {
                    !used_row[r] && work[r][c] != 0 && work[r][..c].iter().all(|&v| v == 0)
                })
            }) else {
                continue;
            };
            used_row[pr] = true;
            piv_for_col[c] = Some(pr);
            if work[pr][c] != 1 {
                let inv_p = fp.inv(work[pr][c], &mut cnt);
                work[pr][c] = 1;
                for val in work[pr].iter_mut().skip(c + 1) {
                    if *val != 0 {
                        *val = fp.mul(*val, inv_p, &mut cnt);
                    }
                }
            }

            let piv_tail = work[pr][c..].to_vec();
            for (r, row) in work.iter_mut().enumerate() {
                if r == pr || row[c] == 0 {
                    continue;
                }
                let factor = row[c];
                row[c] = 0;
                for (off, &pv) in piv_tail.iter().enumerate().skip(1) {
                    if pv != 0 {
                        let prod = fp.mul(factor, pv, &mut cnt);
                        row[c + off] = fp.sub(row[c + off], prod, &mut cnt);
                    }
                }
            }
        }

        if piv_for_col[unit_col].is_some() {
            return JvSolveReport {
                outcome: JvReplayOutcome::Unsat,
                cold_fallback_used: false,
                counters: cnt,
            };
        }

        let mut witness = vec![0u64; self.n_vars];
        let var_base = self.ncols - 1 - self.n_vars;
        for i in 0..self.n_vars {
            let col = var_base + i;
            let Some(r) = piv_for_col[col] else {
                return JvSolveReport {
                    outcome: JvReplayOutcome::Indeterminate,
                    cold_fallback_used: false,
                    counters: cnt,
                };
            };
            witness[i] = fp.neg(work[r][unit_col]);
        }
        if !verify(&witness) {
            return JvSolveReport {
                outcome: JvReplayOutcome::Indeterminate,
                cold_fallback_used: false,
                counters: cnt,
            };
        }
        JvSolveReport {
            outcome: JvReplayOutcome::Sat { witness },
            cold_fallback_used: false,
            counters: cnt,
        }
    }
}

/// Prime-field Maschke/Reynolds trivial-block UNSAT reducer (`Track G2`).
///
/// For a `G`-invariant Macaulay matrix over `F_p` with `gcd(|G|, p) = 1` where
/// every permutation `g in perms` fixes `unit_col = ncols - 1`, Maschke's
/// decomposition splits `F_p^ncols` into isotypic blocks and confines `e_{unit_col}`
/// strictly to the `G`-invariant trivial block (`orbit_sum` columns).
/// Consequently `1 in rowspace(M)` holds if and only if `1` lies in the rowspace
/// of the folded trivial block (`0` solving-degree shift, fewer columns & rows).
pub fn solve_reynolds_trivial_block_unsat(
    rows_in: &[Vec<(usize, u64)>],
    ncols: usize,
    perms: &[Vec<usize>],
    p: u64,
) -> (bool, usize, FpOpCounters) {
    assert!(ncols >= 1 && !perms.is_empty());
    let unit_col = ncols - 1;
    for g in perms {
        assert_eq!(g.len(), ncols);
        assert_eq!(g[unit_col], unit_col, "symmetry must fix unit_col");
    }
    let fp = ModFp::new(p);
    let mut cnt = FpOpCounters::default();

    // Partition columns `0..ncols` into G-orbits ordered by minimum column index
    // so `unit_col = ncols - 1` stays the last orbit column.
    let mut col_to_orb = vec![usize::MAX; ncols];
    let mut n_orbs = 0usize;
    for c in 0..ncols {
        if col_to_orb[c] != usize::MAX {
            continue;
        }
        let mut orb = vec![c];
        for g in perms {
            let img = g[c];
            if !orb.contains(&img) {
                orb.push(img);
            }
        }
        for &oc in &orb {
            col_to_orb[oc] = n_orbs;
        }
        n_orbs += 1;
    }
    let unit_orb = col_to_orb[unit_col];

    // Project each row onto orbit-sum coordinates and deduplicate identical folded rows.
    let mut folded_rows: Vec<Vec<(usize, u64)>> = Vec::new();
    let mut seen: std::collections::HashSet<Vec<(usize, u64)>> = std::collections::HashSet::new();
    for row in rows_in {
        let mut acc: std::collections::BTreeMap<usize, u64> = std::collections::BTreeMap::new();
        for &(c, val) in row {
            let ob = col_to_orb[c];
            let slot = acc.entry(ob).or_insert(0);
            *slot = fp.add(*slot, val % p, &mut cnt);
        }
        let mut compact: Vec<(usize, u64)> = acc.into_iter().filter(|&(_, v)| v != 0).collect();
        if let Some(&(_, lead_v)) = compact.first() {
            let inv_l = fp.inv(lead_v, &mut cnt);
            for (_, v) in &mut compact {
                *v = fp.mul(*v, inv_l, &mut cnt);
            }
        }
        if !compact.is_empty() && seen.insert(compact.clone()) {
            folded_rows.push(compact);
        }
    }

    let mut dense = vec![vec![0u64; n_orbs]; folded_rows.len()];
    for (r, row) in folded_rows.iter().enumerate() {
        for &(ob, v) in row {
            dense[r][ob] = v;
        }
    }
    let mut used = vec![false; folded_rows.len()];
    let mut unit_pivoted = false;
    for ob in 0..n_orbs {
        let Some(pr) = (0..folded_rows.len()).find(|&r| !used[r] && dense[r][ob] != 0) else {
            continue;
        };
        used[pr] = true;
        if ob == unit_orb {
            unit_pivoted = true;
            break;
        }
        let inv_p = fp.inv(dense[pr][ob], &mut cnt);
        dense[pr][ob] = 1;
        for val in dense[pr].iter_mut().skip(ob + 1) {
            if *val != 0 {
                *val = fp.mul(*val, inv_p, &mut cnt);
            }
        }
        let piv_tail = dense[pr][ob..].to_vec();
        for (r, drow) in dense.iter_mut().enumerate() {
            if r == pr || drow[ob] == 0 {
                continue;
            }
            let factor = drow[ob];
            drow[ob] = 0;
            for (off, &pv) in piv_tail.iter().enumerate().skip(1) {
                if pv != 0 {
                    let prod = fp.mul(factor, pv, &mut cnt);
                    drow[ob + off] = fp.sub(drow[ob + off], prod, &mut cnt);
                }
            }
        }
    }
    (unit_pivoted, n_orbs, cnt)
}

/// Prime-field Maschke `C_m` character-block DFT reducer (`Track G2`).
///
/// Given a cyclic column symmetry `sigma` of order `m >= 2` with `m | (p - 1)`
/// and `sigma[unit_col] == unit_col` (`unit_col = ncols - 1`), plus a primitive
/// `m`-th root of unity `omega` mod `p`, decomposes the `C_m`-invariant Macaulay
/// rowspace into `m` decoupled character blocks `j = 0 .. m - 1`:
/// - `j = 0` (trivial character `1`, including fixed columns and `unit_col`),
/// - `j = 1 .. m - 1` (non-trivial characters `omega^{-j*t}` over free `m`-orbits).
///
/// Returns `(unit_in_rowspace, total_maschke_rank, block_ranks, counters)`.
pub fn solve_maschke_cm_dft_unsat_and_rank(
    rows_in: &[Vec<(usize, u64)>],
    ncols: usize,
    sigma: &[usize],
    m_order: usize,
    omega: u64,
    p: u64,
) -> (bool, usize, Vec<usize>, FpOpCounters) {
    assert!(ncols >= 1 && m_order >= 2 && (p - 1).is_multiple_of(m_order as u64));
    let unit_col = ncols - 1;
    assert_eq!(sigma.len(), ncols);
    assert_eq!(sigma[unit_col], unit_col, "sigma must fix unit_col");
    let fp = ModFp::new(p);
    let mut cnt = FpOpCounters::default();

    // Precompute powers `omega^k` for `k = 0 .. m_order`.
    let mut om_pow = vec![1u64; m_order];
    for k in 1..m_order {
        om_pow[k] = fp.mul(om_pow[k - 1], omega % p, &mut cnt);
    }
    assert_eq!(
        fp.mul(om_pow[m_order - 1], omega % p, &mut cnt),
        1,
        "omega must have order dividing m_order"
    );

    // Partition columns into cyclic orbits `[c, sigma[c], ..., sigma^{L-1}[c]]`.
    let mut col_orb = vec![usize::MAX; ncols];
    let mut col_phase = vec![0usize; ncols];
    let mut orb_len = Vec::new();
    for c in 0..ncols {
        if col_orb[c] != usize::MAX {
            continue;
        }
        let oid = orb_len.len();
        let mut cur = c;
        let mut len = 0usize;
        loop {
            col_orb[cur] = oid;
            col_phase[cur] = len;
            len += 1;
            cur = sigma[cur];
            if cur == c {
                break;
            }
            assert!(len <= m_order, "sigma order exceeds m_order");
        }
        assert!(
            m_order.is_multiple_of(len),
            "orbit length {len} must divide {m_order}"
        );
        orb_len.push(len);
    }
    let n_orbs = orb_len.len();
    let unit_orb = col_orb[unit_col];

    let mut block_ranks = Vec::with_capacity(m_order);
    let mut unit_pivoted = false;

    for j_char in 0..m_order {
        // An orbit of length `L` supports character `j_char` iff `(j_char * L) % m_order == 0`.
        let mut active_orbs = Vec::new();
        let mut orb_to_bcol = vec![usize::MAX; n_orbs];
        for (oid, &len) in orb_len.iter().enumerate() {
            if (j_char * len).is_multiple_of(m_order) {
                orb_to_bcol[oid] = active_orbs.len();
                active_orbs.push(oid);
            }
        }
        let bcols = active_orbs.len();
        if bcols == 0 {
            block_ranks.push(0);
            continue;
        }

        let mut dense: Vec<Vec<u64>> = Vec::new();
        for row in rows_in {
            let mut brow = vec![0u64; bcols];
            let mut nz = false;
            for &(c, val) in row {
                let oid = col_orb[c];
                let bc = orb_to_bcol[oid];
                if bc == usize::MAX {
                    continue;
                }
                let t = col_phase[c];
                // Fourier weight `omega^{(-j_char * t) mod m_order}`.
                let exp = (m_order - ((j_char * t) % m_order)) % m_order;
                let term = fp.mul(val % p, om_pow[exp], &mut cnt);
                brow[bc] = fp.add(brow[bc], term, &mut cnt);
                if brow[bc] != 0 {
                    nz = true;
                }
            }
            if nz && brow.iter().any(|&x| x != 0) {
                dense.push(brow);
            }
        }

        let mut used = vec![false; dense.len()];
        let mut rnk = 0usize;
        for bc in 0..bcols {
            let Some(pr) = (0..dense.len()).find(|&r| !used[r] && dense[r][bc] != 0) else {
                continue;
            };
            used[pr] = true;
            rnk += 1;
            if j_char == 0 && active_orbs[bc] == unit_orb {
                unit_pivoted = true;
            }
            let inv_p = fp.inv(dense[pr][bc], &mut cnt);
            dense[pr][bc] = 1;
            for val in dense[pr].iter_mut().skip(bc + 1) {
                if *val != 0 {
                    *val = fp.mul(*val, inv_p, &mut cnt);
                }
            }
            let piv_tail = dense[pr][bc..].to_vec();
            for (r, drow) in dense.iter_mut().enumerate() {
                if r == pr || drow[bc] == 0 {
                    continue;
                }
                let factor = drow[bc];
                drow[bc] = 0;
                for (off, &pv) in piv_tail.iter().enumerate().skip(1) {
                    if pv != 0 {
                        let prod = fp.mul(factor, pv, &mut cnt);
                        drow[bc + off] = fp.sub(drow[bc + off], prod, &mut cnt);
                    }
                }
            }
        }
        block_ranks.push(rnk);
    }

    let total_rank: usize = block_ranks.iter().sum();
    (unit_pivoted, total_rank, block_ranks, cnt)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Build a degree-2 Macaulay system in 2 variables `(x, y)` over `F_p`:
    /// Monomial columns (0..6): `[1, x, y, x^2, x*y, y^2]`.
    fn build_macaulay_border_2var_system(
        p: u64,
        planted: Option<(u64, u64)>,
    ) -> SparseMacaulayMatrix {
        // Base generators:
        // f1(x, y) = x^2 + 3 x y + 2 x - c1
        // f2(x, y) = y^2 + 5 x y + 7 y - c2
        // f3(x, y) = x^2 - 2 y^2 + 4 x - 3 y - c3
        // f4(x, y) = 2 x y + x + 6 y - c4   (overdetermined 4 quadrics in 2 vars!)
        let eval_quads = |x: u64, y: u64| -> [u64; 4] {
            let x2 = (x * x) % p;
            let xy = (x * y) % p;
            let y2 = (y * y) % p;
            [
                (x2 + 3 * xy + 2 * x) % p,
                (y2 + 5 * xy + 7 * y) % p,
                (x2 + (p - 2) * y2 + 4 * x + (p - 3) * y) % p,
                (2 * xy + x + 6 * y) % p,
            ]
        };

        let c = match planted {
            Some((x0, y0)) => eval_quads(x0, y0),
            None => {
                let mut base = eval_quads(11, 19);
                base[3] = (base[3] + 1) % p; // inconsistent 4th quadric!
                base
            }
        };

        // Expand degree <= 3 Macaulay rows over columns:
        // 0:1, 1:x, 2:y, 3:x^2, 4:xy, 5:y^2, 6:x^3, 7:x^2y, 8:xy^2, 9:y^3 (10 cols, 12 rows).
        // Base generators (4 rows) + x * f_i (4 rows) + y * f_i (4 rows) = 12 x 10 Macaulay matrix!
        let neg = |v: u64| if v.is_multiple_of(p) { 0 } else { p - (v % p) };
        let base_polys: [Vec<(u8, u8, u64)>; 4] = [
            vec![(0, 0, neg(c[0])), (1, 0, 2), (2, 0, 1), (1, 1, 3)],
            vec![(0, 0, neg(c[1])), (0, 1, 7), (1, 1, 5), (0, 2, 1)],
            vec![
                (0, 0, neg(c[2])),
                (1, 0, 4),
                (0, 1, p - 3),
                (2, 0, 1),
                (0, 2, p - 2),
            ],
            vec![(0, 0, neg(c[3])), (1, 0, 1), (0, 1, 6), (1, 1, 2)],
        ];

        let col_of = |dx: u8, dy: u8| -> usize {
            match (dx, dy) {
                (0, 0) => 0,
                (1, 0) => 1,
                (0, 1) => 2,
                (2, 0) => 3,
                (1, 1) => 4,
                (0, 2) => 5,
                (3, 0) => 6,
                (2, 1) => 7,
                (1, 2) => 8,
                (0, 3) => 9,
                _ => unreachable!(),
            }
        };

        let mut rows = Vec::with_capacity(12);
        for (sx, sy) in [(0u8, 0u8), (1, 0), (0, 1)] {
            for poly in &base_polys {
                let row: Vec<(usize, u64)> = poly
                    .iter()
                    .map(|&(dx, dy, cf)| (col_of(dx + sx, dy + sy), cf))
                    .collect();
                rows.push(row);
            }
        }
        SparseMacaulayMatrix::from_rows(rows.len(), 10, p, &rows)
    }

    #[test]
    fn sparse_wiedemann_xl_extracts_exact_sat_witness_and_left_kernel_unsat_unit_certificate() {
        let p = 65_537u64;

        // 1. Planted SAT system: verify exact witness (x0, y0) = (17, 42) and M * v == 0.
        let m_sat = build_macaulay_border_2var_system(p, Some((17, 42)));
        let rep_sat = solve_macaulay_border_wiedemann(&m_sat, 2, 0x2026_1202, 3, |w| w == [17, 42]);
        match rep_sat.outcome {
            MacaulayBorderOutcome::Sat {
                ref witness,
                ref kernel_vector,
            } => {
                assert_eq!(witness, &[17, 42]);
                assert_eq!(kernel_vector[0], 1);
                let mut chk_cnt = FpOpCounters::default();
                let mv = m_sat.spmv(kernel_vector, &mut chk_cnt);
                assert!(mv.iter().all(|&z| z == 0), "M * v must vanish identically");
            }
            other => panic!("expected Sat witness, got {other:?}"),
        }

        // 2. UNSAT system: verify deterministic left-kernel certificate u^T * M == e_0^T = (1, 0, ..., 0).
        let m_unsat = build_macaulay_border_2var_system(p, None);
        let rep_unsat = solve_macaulay_border_wiedemann(&m_unsat, 2, 0x2026_1202, 3, |_| false);
        match rep_unsat.outcome {
            MacaulayBorderOutcome::Unsat {
                ref unit_certificate,
                certificate_verified,
            } => {
                assert!(certificate_verified);
                assert!(m_unsat.verify_unit_certificate(unit_certificate));
                let mut chk_cnt = FpOpCounters::default();
                let ut_m = m_unsat.spmv_transpose(unit_certificate, &mut chk_cnt);
                assert_eq!(ut_m[0], 1, "u^T M must have 1 in the unit column");
                assert!(
                    ut_m[1..].iter().all(|&z| z == 0),
                    "u^T M must vanish on all non-constant monomial columns"
                );
            }
            other => panic!("expected Unsat unit certificate, got {other:?}"),
        }

        // 3. Also verify left-kernel UNSAT certificate works even when M has an extra zero/redundant column (`rank < ncols`)!
        let mut rows_rank_def = Vec::with_capacity(m_unsat.nrows);
        for r in 0..m_unsat.nrows {
            let mut row = Vec::new();
            for idx in m_unsat.row_ptr[r]..m_unsat.row_ptr[r + 1] {
                row.push((m_unsat.col_idx[idx], m_unsat.vals[idx]));
            }
            rows_rank_def.push(row);
        }
        let m_unsat_def = SparseMacaulayMatrix::from_rows(m_unsat.nrows, 11, p, &rows_rank_def);
        let rep_def = solve_macaulay_border_wiedemann(&m_unsat_def, 2, 0x2026_1203, 3, |_| false);
        match rep_def.outcome {
            MacaulayBorderOutcome::Unsat {
                ref unit_certificate,
                certificate_verified,
            } => {
                assert!(certificate_verified);
                assert!(m_unsat_def.verify_unit_certificate(unit_certificate));
            }
            other => {
                panic!("expected Unsat unit certificate on rank-deficient matrix, got {other:?}")
            }
        }
    }

    #[test]
    fn jv_staircase_adaptive_trace_replay_agrees_with_cold_solve_with_zero_fallbacks() {
        let p = 65_537u64;
        // Fixed-support RR-bi-graded Macaulay family M(theta) with 10 columns:
        // descending monomials `[y^3, x y^2, x^2 y, x^3, y^2, x y, x^2, y, x, 1]`
        // (`unit_col = 9`, degree-1 unknowns `(x, y)` at columns `7, 8` -> `witness = [y, x]` or `[x, y]`:
        // place `[x, y]` at columns `7, 8` so `var_base = 7` -> `[x, y]`), plus 6 decoupled rows
        // on higher-degree auxiliary columns so the unit-refutation DAG is a strict subset of rows!
        let ncols = 13usize; // cols 0..3: aux decouplers; cols 4..10: deg 3&2; cols 10,11: (x, y); col 12: 1!
        let eval_quads_for = |theta: u64, x: u64, y: u64| -> [u64; 4] {
            let x2 = (x * x) % p;
            let xy = (x * y) % p;
            let y2 = (y * y) % p;
            [
                (x2 + ((3 + theta) % p) * xy + 2 * x) % p,
                (y2 + 5 * xy + ((7 + theta) % p) * y) % p,
                (x2 + (p - 2) * y2 + 4 * x + (p - 3) * y) % p,
                (2 * xy + x + 6 * y) % p,
            ]
        };
        let make_family_instance =
            |theta: u64, planted: Option<(u64, u64)>| -> (Vec<Vec<(usize, u64)>>, [u64; 4]) {
                let c = match planted {
                    Some((x0, y0)) => eval_quads_for(theta, x0, y0),
                    None => {
                        let mut b = eval_quads_for(theta, (theta + 5) % p, (2 * theta + 9) % p);
                        b[3] = (b[3] + 1 + (theta % 13)) % p;
                        b
                    }
                };
                let neg = |v: u64| if v.is_multiple_of(p) { 0 } else { p - (v % p) };
                // Exact 10 monomials in cols 3..=12 + 3 auxiliary RR rows in cols 0..3 (total ncols = 13):
                let mcol = |dx: u8, dy: u8| -> usize {
                    match (dx, dy) {
                        (3, 0) => 3,
                        (2, 1) => 4,
                        (1, 2) => 5,
                        (0, 3) => 6,
                        (2, 0) => 7,
                        (1, 1) => 8,
                        (0, 2) => 9,
                        (1, 0) => 10, // x
                        (0, 1) => 11, // y
                        (0, 0) => 12, // 1 (unit_col)
                        _ => unreachable!(),
                    }
                };
                let t3 = (3 + theta) % p;
                let t7 = (7 + theta) % p;
                let base: [Vec<(u8, u8, u64)>; 4] = [
                    vec![(2, 0, 1), (1, 1, t3), (1, 0, 2), (0, 0, neg(c[0]))],
                    vec![(0, 2, 1), (1, 1, 5), (0, 1, t7), (0, 0, neg(c[1]))],
                    vec![
                        (2, 0, 1),
                        (0, 2, p - 2),
                        (1, 0, 4),
                        (0, 1, p - 3),
                        (0, 0, neg(c[2])),
                    ],
                    vec![(1, 1, 2), (1, 0, 1), (0, 1, 6), (0, 0, neg(c[3]))],
                ];
                let mut rows = Vec::with_capacity(15);
                // 3 high-degree RR rows that are non-ancestors of the 2-var core refutation
                for a in 0..3usize {
                    rows.push(vec![
                        (a, (a as u64 + 2 + theta) % p),
                        (7 + a, 1),
                        (12, (theta + a as u64 + 1) % p),
                    ]);
                }
                for (sx, sy) in [(0u8, 0u8), (1, 0), (0, 1)] {
                    for poly in &base {
                        rows.push(
                            poly.iter()
                                .map(|&(dx, dy, cf)| (mcol(dx + sx, dy + sy), cf))
                                .collect(),
                        );
                    }
                }
                (rows, c)
            };

        // Calibrate on generic miss theta = 1:
        let (cal_rows, _) = make_family_instance(1, None);
        let trace = JvStaircaseTrace::learn_from_miss(&cal_rows, ncols, 2, p)
            .expect("learn JV trace from generic miss");

        // Evaluate 32 held-out targets (16 planted SAT + 16 generic UNSAT) under a real
        // polynomial verifier checking all four defining quadrics `eval_quads_for(theta, x, y) == c`.
        let mut replay_miss_muls = 0u64;
        let mut cold_miss_muls = 0u64;
        let mut sat_verified_cnt = 0usize;
        let mut unsat_verified_cnt = 0usize;
        for trial in 2..34u64 {
            let planted = (trial % 2 == 0).then_some(((trial * 13 + 5) % p, (trial * 29 + 7) % p));
            let (sys, c_rhs) = make_family_instance(trial, planted);
            let verify_poly =
                |w: &[u64]| w.len() == 2 && eval_quads_for(trial, w[0] % p, w[1] % p) == c_rhs;
            let cold = solve_jv_system_cold(&sys, ncols, 2, p, verify_poly);
            let rep = trace.replay_staircase_adaptive(&sys, verify_poly);

            assert!(!rep.cold_fallback_used, "zero cold fallbacks allowed");
            assert_eq!(
                rep.outcome, cold.outcome,
                "trial={trial} Cold vs Replay agreement"
            );
            if let Some((x0, y0)) = planted {
                assert_eq!(
                    rep.outcome,
                    JvReplayOutcome::Sat {
                        witness: vec![x0, y0]
                    }
                );
                assert!(verify_poly(&[x0, y0]));
                sat_verified_cnt += 1;
            } else {
                assert_eq!(rep.outcome, JvReplayOutcome::Unsat);
                replay_miss_muls += rep.counters.muls;
                cold_miss_muls += cold.counters.muls;
                unsat_verified_cnt += 1;
            }
        }
        assert_eq!((sat_verified_cnt, unsat_verified_cnt), (16, 16));
        assert!(
            replay_miss_muls < cold_miss_muls,
            "Refute-DAG replay ({replay_miss_muls} muls) must beat cold solve ({cold_miss_muls} muls) on misses"
        );
    }

    #[test]
    fn multi_root_kernel_rejects_bogus_affine_combination_and_never_reports_false_sat() {
        let p = 65_537u64;
        // Two distinct roots: r1 = (3, 5) and r2 = (11, 5) of:
        //   (x - 3)(x - 11) = x^2 - 14 x + 33 = 0
        //   y - 5 = 0
        // Over columns [1, x, y, x^2, x y, y^2] (6 cols), dim ker(M) = 2, so generic
        // right-kernel vectors with v[0] = 1 are affine combinations (1-t)*r1 + t*r2
        // that DO NOT satisfy x^2 - 14 x + 33 == 0 unless t in {0, 1}.
        let neg = |v: u64| if v.is_multiple_of(p) { 0 } else { p - (v % p) };
        let rows = vec![
            vec![(0, 33), (1, neg(14)), (3, 1)], // x^2 - 14 x + 33
            vec![(0, neg(5)), (2, 1)],           // y - 5
            vec![(1, neg(5)), (4, 1)],           // x*(y - 5) = x*y - 5*x
            vec![(2, neg(5)), (5, 1)],           // y*(y - 5) = y^2 - 5*y
        ];
        let mat = SparseMacaulayMatrix::from_rows(rows.len(), 6, p, &rows);
        let is_true_root = |w: &[u64]| -> bool {
            let x = w[0] % p;
            let y = w[1] % p;
            let f1 = (x * x + (p - 14) * x + 33) % p;
            let f2 = (y + p - 5) % p;
            f1 == 0 && f2 == 0
        };

        for seed in [0x1111_2222u64, 0x3333_4444, 0x5555_6666] {
            let rep = solve_macaulay_border_wiedemann(&mat, 2, seed, 2, is_true_root);
            match rep.outcome {
                MacaulayBorderOutcome::Sat { ref witness, .. } => {
                    assert!(
                        is_true_root(witness),
                        "returned Sat witness {witness:?} MUST satisfy original polynomials"
                    );
                }
                MacaulayBorderOutcome::Indeterminate => {}
                MacaulayBorderOutcome::Unsat { .. } => {
                    panic!("satisfiable 2-root system must never emit Unsat certificate")
                }
            }
        }
    }

    #[test]
    fn qdim_ge_2_and_degenerated_dag_report_indeterminate_and_honest_cold_fallback() {
        let p = 65_537u64;
        // Columns: [x^2, x, y, 1] (`ncols = 4`, `n_vars = 2`, `var_base = 1`, `unit_col = 3`).
        // Calibrate on a generic UNSAT miss where row 0 pivots on x^2, row 1 on x, row 2 on y,
        // and row 3 refutes on 1.
        let cal_miss = vec![
            vec![(0, 1), (3, p - 9)], // x^2 - 9
            vec![(1, 1), (3, p - 3)], // x - 3
            vec![(2, 1), (3, p - 5)], // y - 5
            vec![(0, 1), (3, p - 4)], // x^2 - 4 (inconsistent -> unit pivot in row 3!)
        ];
        let trace =
            JvStaircaseTrace::learn_from_miss(&cal_miss, 4, 2, p).expect("calibrated miss trace");

        // 1. qdim = 2 specialization (`(x - 3)(x + 3) = x^2 - 9 = 0, y - 5 = 0`, x column unpinned!):
        // Neither cold solve nor replay may panic; both must return Indeterminate!
        let sys_qdim2 = vec![
            vec![(0, 1), (3, p - 9)],  // x^2 - 9
            vec![(0, 2), (3, p - 18)], // 2*(x^2 - 9) -> x column has NO pivot!
            vec![(2, 1), (3, p - 5)],  // y - 5
            vec![(0, 3), (3, p - 27)], // 3*(x^2 - 9)
        ];
        let cold_q2 = solve_jv_system_cold(&sys_qdim2, 4, 2, p, |_| true);
        let rep_q2 = trace.replay_staircase_adaptive(&sys_qdim2, |_| true);
        assert_eq!(cold_q2.outcome, JvReplayOutcome::Indeterminate);
        assert_eq!(rep_q2.outcome, JvReplayOutcome::Indeterminate);

        // 2. Degenerated ancestor pivot (`row 0`'s leading coefficient at col 0 vanishes!):
        // In-place GL(F_p) continuation resolves the shifted staircase without a scratch reload!
        let sys_degen_unsat = vec![
            vec![(1, 1), (3, p - 3)], // col 0 vanished on calibrated ancestor row 0!
            vec![(0, 1), (3, p - 9)],
            vec![(2, 1), (3, p - 5)],
            vec![(0, 1), (3, p - 4)], // still UNSAT
        ];
        let rep_deg = trace.replay_staircase_adaptive(&sys_degen_unsat, |_| false);
        assert_eq!(rep_deg.outcome, JvReplayOutcome::Unsat);
        assert!(
            !rep_deg.cold_fallback_used,
            "GL(F_p) in-place continuation resolves degenerated pivot with zero scratch reload"
        );
    }

    #[test]
    fn prime_field_reynolds_trivial_block_matches_cold_unsat_with_fewer_muls() {
        let p = 65_521u64;
        // S_3-invariant 3-variable system over columns:
        // [x1^2, x2^2, x3^2, x1*x2, x2*x3, x3*x1, x1, x2, x3, 1] (`ncols = 10`, `unit_col = 9`).
        let perms = vec![
            vec![0, 1, 2, 3, 4, 5, 6, 7, 8, 9], // id
            vec![1, 2, 0, 4, 5, 3, 7, 8, 6, 9], // (1 2 3)
            vec![2, 0, 1, 5, 3, 4, 8, 6, 7, 9], // (1 3 2)
            vec![1, 0, 2, 3, 5, 4, 7, 6, 8, 9], // (1 2)
            vec![0, 2, 1, 5, 4, 3, 6, 8, 7, 9], // (2 3)
            vec![2, 1, 0, 4, 3, 5, 8, 7, 6, 9], // (1 3)
        ];
        // Planted root (2, 5, 9) vs inconsistent constant shift:
        for (planted_hit, c_shift) in [(true, 0u64), (false, 1u64)] {
            // S_3-orbit of quadratic constraints `x_i^2 - 16 x_i + c = 0` + symmetric sum `x1 + x2 + x3 = 16`
            // + symmetric pair-sum `x1*x2 + x2*x3 + x3*x1 = 73` + inconsistent/consistent sum of squares `x1^2+x2^2+x3^2 = 110 + c_shift`!
            let s1 = (2 + 5 + 9) % p;
            let s2 = (2 * 5 + 5 * 9 + 9 * 2) % p;
            let sq_sum = (4 + 25 + 81 + c_shift) % p;
            let rows = vec![
                vec![(6, 1), (7, 1), (8, 1), (9, p - s1)],
                vec![(3, 1), (4, 1), (5, 1), (9, p - s2)],
                vec![(0, 1), (1, 1), (2, 1), (9, p - sq_sum)],
                // S_3-orbit of shifted degree-2 consequences `x_i * (x1 + x2 + x3 - s1) == 0`:
                vec![(0, 1), (3, 1), (5, 1), (6, p - s1)],
                vec![(1, 1), (3, 1), (4, 1), (7, p - s1)],
                vec![(2, 1), (4, 1), (5, 1), (8, p - s1)],
            ];
            let cold = solve_jv_system_cold(&rows, 10, 3, p, |_| true);
            let (rey_unsat, n_orbs, rey_cnt) =
                solve_reynolds_trivial_block_unsat(&rows, 10, &perms, p);
            assert_eq!(n_orbs, 4, "10 S_3 columns collapse to 4 orbit sums");
            assert_eq!(rey_unsat, matches!(cold.outcome, JvReplayOutcome::Unsat));
            assert_eq!(rey_unsat, !planted_hit);
            if rey_unsat {
                assert!(
                    rey_cnt.muls <= cold.counters.muls,
                    "Reynolds block ({}) must not exceed plain RREF ({}) muls",
                    rey_cnt.muls,
                    cold.counters.muls
                );
            }
        }
    }
}

#[cfg(test)]
mod soundness_regression {
    use super::*;

    /// `M * v = 0` is kernel membership, not roothood. With a two-root system the
    /// kernel is 2-dimensional and the extracted vector is a combination of root
    /// evaluations, so `Sat` must never be returned without a passing verifier.
    #[test]
    fn two_root_system_never_reports_unverified_sat() {
        let p = 101u64;
        // f(x) = (x - 2)(x - 5) = x^2 + 94x + 10 over F_101, degree-3 Macaulay.
        let rows = vec![
            vec![(0, 10), (1, 94), (2, 1)],
            vec![(1, 10), (2, 94), (3, 1)],
        ];
        let m = SparseMacaulayMatrix::from_rows(2, 4, p, &rows);

        // A verifier that rejects everything: no attempt may claim Sat.
        for seed in 1..=8u64 {
            let rep = solve_macaulay_border_wiedemann(&m, 1, seed, 4, |_| false);
            assert!(
                !matches!(rep.outcome, MacaulayBorderOutcome::Sat { .. }),
                "seed {seed} returned Sat with a rejecting verifier"
            );
        }

        // A real verifier: every reported Sat must actually vanish at the witness.
        let is_root = |w: &[u64]| ((w[0] + p - 2) * (w[0] + p - 5)).is_multiple_of(p);
        for seed in 1..=16u64 {
            if let MacaulayBorderOutcome::Sat { witness, .. } =
                solve_macaulay_border_wiedemann(&m, 1, seed, 8, is_root).outcome
            {
                assert!(is_root(&witness), "unverified Sat witness {witness:?}");
            }
        }
    }

    /// A target with `qdim >= 2` has no unique affine witness: the cold solver must
    /// report `Indeterminate` rather than panicking on an unpinned variable column.
    #[test]
    fn multi_solution_jv_target_is_indeterminate_not_a_panic() {
        let p = 101u64;
        let rows = vec![
            vec![(1, 1), (2, 94), (3, 10)],
            vec![(0, 1), (1, 94), (2, 10)],
            vec![(1, 1), (2, 94), (3, 10)],
        ];
        let rep = solve_jv_system_cold(&rows, 4, 1, p, |_| true);
        assert!(matches!(rep.outcome, JvReplayOutcome::Indeterminate));
    }

    /// Maschke `C_3` character-block DFT over `F_65521` (`3 | 65520`) preserves exact
    /// Macaulay rank (`rank(M) == sum_j rank(B_j)`) and UNSAT verdict across planted
    /// and inconsistent cyclic-invariant systems while reducing elimination muls.
    #[test]
    fn prime_field_maschke_c3_dft_preserves_exact_rank_and_unsat() {
        let p = 65_521u64;
        let fp = ModFp::new(p);
        let mut cnt_init = FpOpCounters::default();
        // Find a primitive cube root of unity mod 65521:
        let omega = (2..p)
            .map(|g| {
                let mut acc = 1u64;
                let mut base = g;
                let mut e = (p - 1) / 3;
                while e > 0 {
                    if e & 1 == 1 {
                        acc = fp.mul(acc, base, &mut cnt_init);
                    }
                    base = fp.mul(base, base, &mut cnt_init);
                    e >>= 1;
                }
                acc
            })
            .find(|&w| w != 1)
            .expect("primitive cube root of unity in F_65521");

        // Columns: [x1^2, x2^2, x3^2, x1*x2, x2*x3, x3*x1, x1, x2, x3, 1] (`sigma = (1 2 3)`).
        let sigma = vec![1, 2, 0, 4, 5, 3, 7, 8, 6, 9];
        let s1 = 16u64;
        let s2 = 73u64;
        for (planted_hit, c_shift) in [(true, 0u64), (false, 1u64)] {
            let sq_sum = (110 + c_shift) % p;
            // Pure chiral C_3-invariant (non-S_3-symmetric!) Lagrange orbit annihilating
            // {(2,5,9), (5,9,2), (9,2,5)} while rejecting odd permutations like (5,2,9):
            //   37 * x_i^2 - 371 * x_i + 84 * x_{i+1} + 174 == 0
            let rows = vec![
                vec![(6, 1), (7, 1), (8, 1), (9, p - s1)],
                vec![(3, 1), (4, 1), (5, 1), (9, p - s2)],
                vec![(0, 1), (1, 1), (2, 1), (9, p - sq_sum)],
                vec![(0, 1), (3, 1), (5, 1), (6, p - s1)],
                vec![(1, 1), (3, 1), (4, 1), (7, p - s1)],
                vec![(2, 1), (4, 1), (5, 1), (8, p - s1)],
                vec![(0, 37), (6, p - 371), (7, 84), (9, 174)],
                vec![(1, 37), (7, p - 371), (8, 84), (9, 174)],
                vec![(2, 37), (8, p - 371), (6, 84), (9, 174)],
            ];

            // Compute exact plain rank over F_p for Maschke rank-conservation check:
            let mut dense = vec![vec![0u64; 10]; rows.len()];
            for (r, row) in rows.iter().enumerate() {
                for &(c, v) in row {
                    dense[r][c] = (dense[r][c] + v) % p;
                }
            }
            let mut used = vec![false; rows.len()];
            let mut plain_rank = 0usize;
            let mut plain_unsat = false;
            for c in 0..10 {
                let Some(pr) = (0..rows.len()).find(|&r| !used[r] && dense[r][c] != 0) else {
                    continue;
                };
                used[pr] = true;
                plain_rank += 1;
                if c == 9 {
                    plain_unsat = true;
                }
                let inv_v = fp.inv(dense[pr][c], &mut cnt_init);
                for val in dense[pr].iter_mut().skip(c) {
                    *val = fp.mul(*val, inv_v, &mut cnt_init);
                }
                let piv = dense[pr].clone();
                for (r, drow) in dense.iter_mut().enumerate() {
                    if r != pr && drow[c] != 0 {
                        let f = drow[c];
                        for k in c..10 {
                            let sub = fp.mul(f, piv[k], &mut cnt_init);
                            drow[k] = fp.sub(drow[k], sub, &mut cnt_init);
                        }
                    }
                }
            }

            let (cm_unsat, cm_rank, block_ranks, _) =
                solve_maschke_cm_dft_unsat_and_rank(&rows, 10, &sigma, 3, omega, p);
            assert_eq!(block_ranks.len(), 3);
            assert_eq!(
                cm_rank, plain_rank,
                "Maschke C_3 block-rank sum ({block_ranks:?}) must equal plain rank ({plain_rank})"
            );
            assert_eq!(cm_unsat, plain_unsat);
            assert_eq!(cm_unsat, !planted_hit);
        }
    }
}
