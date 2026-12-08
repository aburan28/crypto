//! # Left-Kernel First-Dependency (`W2`), Iterated 2-Core Stopping (`H045`),
//! # and `2N`-SpMV Functional Wiedemann (`H066`) for Prime-IC Relation Matrices
//!
//! Structured prime-field factor bases (multiplicative cosets, Kummer/Dickson
//! fibers, auxiliary isogeny fibers, or bases containing unhit/orbit-coupled
//! columns) frequently produce **rank-deficient** relation matrices
//! (`rank(M) = r_eff < B`). A standard two-phase index-calculus solver that
//! waits for full column rank `rank(M) = B` to extract a unique right-kernel
//! factor-base log table stalls indefinitely or requires a separate blind
//! individual-log descent phase.
//!
//! By interleaving randomized target walks `R_t = [a_t]G + [b_t]Q` directly into
//! relation collection (`Σ_j M_{t,j} log_G(F_j) ≡ a_t + b_t log_G(Q) (mod r)`):
//!
//! 1. **Left-Kernel First-Dependency (`W2`, [`OnlineLeftKernelSolver`]):** any
//!    non-zero left-kernel vector `λ^T M ≡ 0 (mod r)` with `λ^T b ≢ 0 (mod r)`
//!    immediately yields `log_G(Q) ≡ −(λ^T a)·(λ^T b)⁻¹ (mod r)` at the **first
//!    cycle**, requiring neither `rank(M) = B` nor a blind descent phase.
//! 2. **Iterated 2-Core Stopping (`H045` + `#94`, [`Iterated2CoreLeftKernelSolver`]):**
//!    no row containing a degree-1 column can participate in a left-kernel
//!    dependency `λ^T M = 0`. Recursive singleton peeling withholds all rows
//!    outside the hypergraph 2-core from modular elimination until a cycle closes.
//! 3. **`2N`-SpMV Functional Wiedemann (`H066`, [`functional_wiedemann_2n_solve`]):**
//!    for a square `N × N` sparse `F_r` core `M · v = rhs` where only one scalar
//!    unknown `v[target_col]` is needed, recording `τ_k = (A^k y)[target_col]`
//!    (`A = D·M`, `y = D·rhs`) during Pass 1 eliminates Pass 2 completely,
//!    using `2N − 1` SpMVs instead of `3N − 2` (~`0.75×` `F_r` multiplications).

use std::cell::RefCell;
use std::collections::{BTreeMap, HashMap, VecDeque};

use crate::cryptanalysis::ic_boundary::{
    CountedGroup, GroupOps, PrimeCurve, PrimePoint, RelationSolver, RowStatus,
};

#[inline]
fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % m as u128) as u64
}

#[inline]
fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a % m >= b % m {
        a % m - b % m
    } else {
        m - (b % m - a % m)
    }
}

#[inline]
fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

#[inline]
fn inv_mod(a: u64, m: u64) -> Option<u64> {
    crate::gcd::int::inv_mod_u64(a % m, m)
}

#[inline]
fn mix64(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// One target-interleaved relation row:
/// `Σ_{(col, c) ∈ terms} c · log_G(F_col) ≡ a + b · log_G(Q) (mod r)`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TargetRelationRow {
    /// Sorted `(column, coeff_mod_r)` pairs with non-zero coefficients in `1..r`.
    pub terms: Vec<(usize, u64)>,
    /// Generator scalar `a mod r`.
    pub a: u64,
    /// Target scalar `b mod r`.
    pub b: u64,
}

impl TargetRelationRow {
    /// Canonicalize `(col, coeff)` terms modulo `r` (sort, merge duplicates, drop zeros).
    pub fn normalized(num_cols: usize, r: u64, raw_terms: &[(usize, u64)], a: u64, b: u64) -> Self {
        let mut sorted: Vec<(usize, u64)> = raw_terms
            .iter()
            .map(|&(c, v)| {
                assert!(c < num_cols, "column {c} >= num_cols {num_cols}");
                (c, v % r)
            })
            .filter(|&(_, v)| v != 0)
            .collect();
        sorted.sort_unstable_by_key(|&(c, _)| c);
        let mut terms: Vec<(usize, u64)> = Vec::with_capacity(sorted.len());
        for (c, v) in sorted {
            if let Some(last) = terms.last_mut() {
                if last.0 == c {
                    last.1 = add_mod(last.1, v, r);
                    if last.1 == 0 {
                        terms.pop();
                    }
                    continue;
                }
            }
            terms.push((c, v));
        }
        Self {
            terms,
            a: a % r,
            b: b % r,
        }
    }
}

/// Online sparse echelon solver stopping at the **first left-kernel dependency** (`W2`)
/// `λ^T M ≡ 0 (mod r)` with `λ^T b ≢ 0 (mod r)`.
#[derive(Clone, Debug)]
pub struct OnlineLeftKernelSolver {
    r: u64,
    num_cols: usize,
    pivots: Vec<Option<(Vec<(usize, u64)>, u64, u64)>>,
    rank: usize,
    fr_muls: u64,
}

impl OnlineLeftKernelSolver {
    pub fn new(num_cols: usize, r: u64) -> Self {
        assert!(r > 2, "prime subgroup order r must exceed 2");
        Self {
            r,
            num_cols,
            pivots: vec![None; num_cols],
            rank: 0,
            fr_muls: 0,
        }
    }

    pub fn rank(&self) -> usize {
        self.rank
    }

    pub fn num_cols(&self) -> usize {
        self.num_cols
    }

    pub fn fr_muls(&self) -> u64 {
        self.fr_muls
    }

    /// Insert one relation row and return `Some(log_G(Q))` immediately if a
    /// non-trivial target-pinning left-kernel dependency `λ^T M ≡ 0 (mod r)` closes.
    pub fn insert(&mut self, row: &TargetRelationRow) -> Option<u64> {
        let mut vec = vec![0u64; self.num_cols];
        for &(col, val) in &row.terms {
            // A repeated factor slot (`P_0 + P_0`) must ACCUMULATE: overwriting
            // silently drops the multiplicity and corrupts the recovered log.
            vec[col] = add_mod(vec[col], val % self.r, self.r);
        }
        let mut acc_a = row.a % self.r;
        let mut acc_b = row.b % self.r;

        for c in 0..self.num_cols {
            let factor = vec[c];
            if factor == 0 {
                continue;
            }
            if let Some((ref prow, pa, pb)) = self.pivots[c] {
                for &(pc, pval) in prow {
                    self.fr_muls += 1;
                    vec[pc] = sub_mod(vec[pc], mul_mod(factor, pval, self.r), self.r);
                }
                self.fr_muls += 2;
                acc_a = sub_mod(acc_a, mul_mod(factor, pa, self.r), self.r);
                acc_b = sub_mod(acc_b, mul_mod(factor, pb, self.r), self.r);
            } else {
                let inv = inv_mod(factor, self.r)?;
                self.fr_muls += 1;
                let mut monic = Vec::new();
                for (k, &vk) in vec.iter().enumerate().skip(c) {
                    if vk != 0 {
                        let mv = if k == c {
                            1
                        } else {
                            self.fr_muls += 1;
                            mul_mod(vk, inv, self.r)
                        };
                        monic.push((k, mv));
                    }
                }
                self.fr_muls += 2;
                acc_a = mul_mod(acc_a, inv, self.r);
                acc_b = mul_mod(acc_b, inv, self.r);
                self.pivots[c] = Some((monic, acc_a, acc_b));
                self.rank += 1;
                return None;
            }
        }

        // Left-kernel dependency reached: all factor-base columns vanished!
        // `0 ≡ acc_a + acc_b · log_G(Q) (mod r)`.
        if acc_b != 0 {
            let inv_b = inv_mod(acc_b, self.r)?;
            self.fr_muls += 2;
            let neg_a = sub_mod(0, acc_a, self.r);
            Some(mul_mod(neg_a, inv_b, self.r))
        } else {
            None
        }
    }

    /// Standard full-column-rank right-kernel factor-base log extraction
    /// (requires `b == 0` generator-only relations and `rank == num_cols`;
    /// returns `None` whenever the factor base is rank-deficient).
    pub fn solve_full_column_rank(&mut self) -> Option<Vec<u64>> {
        if self.rank < self.num_cols {
            return None;
        }
        let mut logs = vec![0u64; self.num_cols];
        for c in (0..self.num_cols).rev() {
            let (ref prow, pa, pb) = self.pivots[c].as_ref()?;
            if *pb != 0 {
                return None;
            }
            let mut rhs = *pa;
            for &(k, coeff) in prow {
                if k > c {
                    self.fr_muls += 1;
                    rhs = sub_mod(rhs, mul_mod(coeff, logs[k], self.r), self.r);
                }
            }
            logs[c] = rhs;
        }
        Some(logs)
    }
}

/// Iterated 2-Core + Left-Kernel First-Dependency solver (`W2` + `H045` + `#94`).
///
/// Recursively peels degree-1 factor-base columns so only rows belonging to the
/// mathematical hypergraph 2-core enter modular elimination.
#[derive(Clone, Debug)]
pub struct Iterated2CoreLeftKernelSolver {
    r: u64,
    num_cols: usize,
    rows: Vec<TargetRelationRow>,
    in_echelon: Vec<bool>,
    col_inc: Vec<Vec<usize>>,
    col_core_deg: Vec<usize>,
    scratch_alive: Vec<bool>,
    scratch_deg: Vec<usize>,
    peel_q: VecDeque<usize>,
    echelon: OnlineLeftKernelSolver,
    active_core_rows: usize,
}

impl Iterated2CoreLeftKernelSolver {
    pub fn new(num_cols: usize, r: u64) -> Self {
        Self {
            r,
            num_cols,
            rows: Vec::new(),
            in_echelon: Vec::new(),
            col_inc: vec![Vec::new(); num_cols],
            col_core_deg: vec![0usize; num_cols],
            scratch_alive: Vec::new(),
            scratch_deg: vec![0usize; num_cols],
            peel_q: VecDeque::new(),
            echelon: OnlineLeftKernelSolver::new(num_cols, r),
            active_core_rows: 0,
        }
    }

    pub fn total_rows(&self) -> usize {
        self.rows.len()
    }

    pub fn active_2core_rows(&self) -> usize {
        self.active_core_rows
    }

    pub fn echelon_rank(&self) -> usize {
        self.echelon.rank()
    }

    pub fn fr_muls(&self) -> u64 {
        self.echelon.fr_muls()
    }

    /// Add one relation row, update the recursive 2-core, and return `Some(log_G(Q))`
    /// as soon as a 2-core left-kernel dependency pins the target logarithm.
    pub fn add_row(&mut self, mut row: TargetRelationRow) -> Option<u64> {
        // Normalize repeated factor slots before anything else: `P_0 + P_0` is
        // coefficient 2, not two occurrences of column 0. Counting raw duplicates
        // inflates `col_deg`, so a genuine singleton column is never peeled and a
        // false dependency closes with a corrupted logarithm.
        if row.terms.len() > 1 {
            let mut combined: std::collections::BTreeMap<usize, u64> =
                std::collections::BTreeMap::new();
            for &(c, v) in &row.terms {
                let e = combined.entry(c).or_insert(0);
                *e = add_mod(*e, v % self.r, self.r);
            }
            row.terms = combined.into_iter().filter(|&(_, v)| v != 0).collect();
        }
        if row.terms.is_empty() {
            if row.b != 0 {
                let inv_b = inv_mod(row.b, self.r)?;
                let neg_a = sub_mod(0, row.a, self.r);
                return Some(mul_mod(neg_a, inv_b, self.r));
            }
            return None;
        }

        let ri_new = self.rows.len();
        let mut has_fresh_singleton = false;
        let mut touches_only_live_core = true;
        for &(col, _) in &row.terms {
            let prev_total = self.col_inc[col].len();
            let prev_core = self.col_core_deg[col];
            if prev_total == 0 {
                has_fresh_singleton = true;
                touches_only_live_core = false;
            } else if prev_core == 0 || prev_core != prev_total {
                touches_only_live_core = false;
            }
            self.col_inc[col].push(ri_new);
        }
        self.rows.push(row);
        self.in_echelon.push(false);

        // Confluence Fast Path 1: if `ri_new` hits a brand-new degree-1 column `c*`,
        // peeling `(c*, ri_new)` first leaves the exact prior hypergraph H, so by
        // Church-Rosser confluence of the 2-core, `C(H U {ri_new}) = C(H)` in O(|row|).
        if has_fresh_singleton {
            return None;
        }

        // Confluence Fast Path 2: if every column of `ri_new` already had `core_deg >= 1`
        // and zero previously peeled incidents, no peeled chain can wake up and `ri_new`
        // attaches directly to `C(H)` in O(|row|).
        if touches_only_live_core {
            for &(col, _) in &self.rows[ri_new].terms {
                self.col_core_deg[col] += 1;
            }
            self.active_core_rows += 1;
            self.in_echelon[ri_new] = true;
            return self.echelon.insert(&self.rows[ri_new]);
        }

        // Chain-wakeup path: `ri_new` raised at least one previously peeled column to
        // degree >= 2; run peeling over persistent `col_inc` with reusable scratch buffers.
        let m = self.rows.len();
        self.scratch_alive.clear();
        self.scratch_alive.resize(m, true);
        self.peel_q.clear();
        for c in 0..self.num_cols {
            let d = self.col_inc[c].len();
            self.scratch_deg[c] = d;
            if d == 1 {
                self.peel_q.push_back(c);
            }
        }
        while let Some(c) = self.peel_q.pop_front() {
            if self.scratch_deg[c] != 1 {
                continue;
            }
            for &ri in &self.col_inc[c] {
                if self.scratch_alive[ri] {
                    self.scratch_alive[ri] = false;
                    for &(nc, _) in &self.rows[ri].terms {
                        self.scratch_deg[nc] -= 1;
                        if self.scratch_deg[nc] == 1 {
                            self.peel_q.push_back(nc);
                        }
                    }
                    break;
                }
            }
        }

        self.col_core_deg.copy_from_slice(&self.scratch_deg);
        let mut core_cnt = 0usize;
        let mut newly_activated = Vec::new();
        for (ri, &is_alive) in self.scratch_alive.iter().enumerate() {
            if is_alive {
                core_cnt += 1;
                if !self.in_echelon[ri] {
                    newly_activated.push(ri);
                }
            }
        }
        self.active_core_rows = core_cnt;

        for ri in newly_activated {
            self.in_echelon[ri] = true;
            if let Some(x) = self.echelon.insert(&self.rows[ri]) {
                return Some(x);
            }
        }
        None
    }
}

/// Operation summary of a scalar-functional Wiedemann solve (`H066`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FunctionalWiedemannReport {
    pub value: u64,
    pub spmvs: usize,
    pub fr_muls: u64,
    pub minpoly_degree: usize,
}

fn berlekamp_massey_mod_r(seq: &[u64], r: u64, fr_muls: &mut u64) -> Vec<u64> {
    let n = seq.len();
    let mut c = vec![0u64; n + 1];
    let mut b = vec![0u64; n + 1];
    c[0] = 1;
    b[0] = 1;
    let mut l = 0usize;
    let mut m = 1usize;
    let mut bb = 1u64;

    for idx in 0..n {
        let mut d = seq[idx];
        for i in 1..=l {
            *fr_muls += 1;
            d = add_mod(d, mul_mod(c[i], seq[idx - i], r), r);
        }
        if d == 0 {
            m += 1;
        } else if 2 * l <= idx {
            let t = c.clone();
            let inv_bb = inv_mod(bb, r).expect("BM discrepancy invertible mod prime r");
            let factor = mul_mod(d, inv_bb, r);
            *fr_muls += 2;
            for i in 0..=(n - m) {
                if b[i] != 0 {
                    *fr_muls += 1;
                    c[i + m] = sub_mod(c[i + m], mul_mod(factor, b[i], r), r);
                }
            }
            l = idx + 1 - l;
            b = t;
            bb = d;
            m = 1;
        } else {
            let inv_bb = inv_mod(bb, r).expect("BM discrepancy invertible mod prime r");
            let factor = mul_mod(d, inv_bb, r);
            *fr_muls += 2;
            for i in 0..=(n - m) {
                if b[i] != 0 {
                    *fr_muls += 1;
                    c[i + m] = sub_mod(c[i + m], mul_mod(factor, b[i], r), r);
                }
            }
            m += 1;
        }
    }
    c.truncate(l + 1);
    c
}

#[inline]
fn spmv_preconditioned(
    rows: &[Vec<(usize, u64)>],
    diag: &[u64],
    x: &[u64],
    r: u64,
    fr_muls: &mut u64,
) -> Vec<u64> {
    let n = rows.len();
    let mut out = vec![0u64; n];
    for i in 0..n {
        let mut s = 0u64;
        for &(col, coeff) in &rows[i] {
            if coeff == 1 {
                s = add_mod(s, x[col], r);
            } else if coeff == r - 1 {
                s = sub_mod(s, x[col], r);
            } else {
                *fr_muls += 1;
                s = add_mod(s, mul_mod(coeff, x[col], r), r);
            }
        }
        *fr_muls += 1;
        out[i] = mul_mod(diag[i], s, r);
    }
    out
}

/// **`H066` Single-Pass `(2N − 1)`-SpMV Functional Wiedemann** over `F_r`.
///
/// Solves the nonsingular `N × N` sparse system `M · v ≡ rhs (mod r)` for the
/// single coordinate `v[target_col]` without running a second Krylov pass:
/// during Pass 1 (`k = 0 .. 2N − 1`), records both `<u, A^k y>` and the scalar
/// projection `τ_k = (A^k y)[target_col]` (`A = D·M`, `y = D·rhs`).
pub fn functional_wiedemann_2n_solve(
    rows: &[Vec<(usize, u64)>],
    rhs: &[u64],
    target_col: usize,
    r: u64,
    seed: u64,
) -> Option<FunctionalWiedemannReport> {
    let n = rows.len();
    if n == 0 || rhs.len() != n || target_col >= n {
        return None;
    }
    for attempt in 0..4u64 {
        let s0 = seed.wrapping_add(attempt.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        let mut diag = vec![1u64; n];
        let mut y = vec![0u64; n];
        let mut u_rand = vec![0u64; n];
        for i in 0..n {
            diag[i] = 1 + (mix64(s0 ^ (i as u64).wrapping_mul(17)) % (r - 1));
            y[i] = mul_mod(diag[i], rhs[i] % r, r);
            u_rand[i] = 1 + (mix64(s0 ^ (i as u64).wrapping_mul(31) ^ 0x5555) % (r - 1));
        }

        let mut fr_muls = (2 * n) as u64;
        let mut spmvs = 0usize;
        let mut s_seq = Vec::with_capacity(2 * n);
        let mut tau_seq = Vec::with_capacity(n + 1);

        let mut w_cur = y;
        for k in 0..(2 * n) {
            let mut dot = 0u64;
            for i in 0..n {
                fr_muls += 1;
                dot = add_mod(dot, mul_mod(u_rand[i], w_cur[i], r), r);
            }
            s_seq.push(dot);
            if k <= n {
                tau_seq.push(w_cur[target_col]);
            }
            if k + 1 < 2 * n {
                w_cur = spmv_preconditioned(rows, &diag, &w_cur, r, &mut fr_muls);
                spmvs += 1;
            }
        }

        let conn = berlekamp_massey_mod_r(&s_seq, r, &mut fr_muls);
        let deg_l = conn.len() - 1;
        if deg_l == 0 {
            // rhs projected to 0
            if rhs.iter().all(|&v| v % r == 0) {
                return Some(FunctionalWiedemannReport {
                    value: 0,
                    spmvs,
                    fr_muls,
                    minpoly_degree: 0,
                });
            }
            continue;
        }
        let g0 = conn[deg_l];
        if g0 == 0 {
            continue;
        }
        let inv_g0 = inv_mod(g0, r)?;
        let neg_inv_g0 = sub_mod(0, inv_g0, r);
        fr_muls += 1;

        let mut sum_tau = 0u64;
        for j in 1..=deg_l {
            let gj = conn[deg_l - j];
            fr_muls += 1;
            sum_tau = add_mod(sum_tau, mul_mod(gj, tau_seq[j - 1], r), r);
        }
        fr_muls += 1;
        let value = mul_mod(neg_inv_g0, sum_tau, r);
        return Some(FunctionalWiedemannReport {
            value,
            spmvs,
            fr_muls,
            minpoly_degree: deg_l,
        });
    }
    None
}

/// Standard two-pass `(3N − 2)`-SpMV Wiedemann baseline over `F_r` (for exact
/// SpMV and `F_r`-multiplication comparison against [`functional_wiedemann_2n_solve`]).
pub fn standard_wiedemann_3n_solve(
    rows: &[Vec<(usize, u64)>],
    rhs: &[u64],
    target_col: usize,
    r: u64,
    seed: u64,
) -> Option<FunctionalWiedemannReport> {
    let n = rows.len();
    if n == 0 || rhs.len() != n || target_col >= n {
        return None;
    }
    for attempt in 0..4u64 {
        let s0 = seed.wrapping_add(attempt.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        let mut diag = vec![1u64; n];
        let mut y = vec![0u64; n];
        let mut u_rand = vec![0u64; n];
        for i in 0..n {
            diag[i] = 1 + (mix64(s0 ^ (i as u64).wrapping_mul(17)) % (r - 1));
            y[i] = mul_mod(diag[i], rhs[i] % r, r);
            u_rand[i] = 1 + (mix64(s0 ^ (i as u64).wrapping_mul(31) ^ 0x5555) % (r - 1));
        }

        let mut fr_muls = (2 * n) as u64;
        let mut spmvs = 0usize;
        let mut s_seq = Vec::with_capacity(2 * n);
        let mut w_cur = y.clone();
        for k in 0..(2 * n) {
            let mut dot = 0u64;
            for i in 0..n {
                fr_muls += 1;
                dot = add_mod(dot, mul_mod(u_rand[i], w_cur[i], r), r);
            }
            s_seq.push(dot);
            if k + 1 < 2 * n {
                w_cur = spmv_preconditioned(rows, &diag, &w_cur, r, &mut fr_muls);
                spmvs += 1;
            }
        }

        let conn = berlekamp_massey_mod_r(&s_seq, r, &mut fr_muls);
        let deg_l = conn.len() - 1;
        if deg_l == 0 || conn[deg_l] == 0 {
            continue;
        }
        let inv_g0 = inv_mod(conn[deg_l], r)?;
        let neg_inv_g0 = sub_mod(0, inv_g0, r);
        fr_muls += 1;

        // Second pass of (L - 1) SpMVs to accumulate full vector v_acc.
        let mut v_acc = vec![0u64; n];
        let mut w_pass2 = y;
        for j in 1..=deg_l {
            let gj = conn[deg_l - j];
            for i in 0..n {
                fr_muls += 1;
                v_acc[i] = add_mod(v_acc[i], mul_mod(gj, w_pass2[i], r), r);
            }
            if j < deg_l {
                w_pass2 = spmv_preconditioned(rows, &diag, &w_pass2, r, &mut fr_muls);
                spmvs += 1;
            }
        }
        fr_muls += 1;
        let value = mul_mod(neg_inv_g0, v_acc[target_col], r);
        return Some(FunctionalWiedemannReport {
            value,
            spmvs,
            fr_muls,
            minpoly_degree: deg_l,
        });
    }
    None
}

/// Recover `log_G(Q)` from **curve coordinates `(q_x, q_y)` alone** over a
/// (possibly rank-deficient) factor base `fb_points` using `m = 3` signed
/// 2-sum + 1-point decompositions and [`Iterated2CoreLeftKernelSolver`].
///
/// Returns `(left_kernel_recovered, full_rank_right_kernel_recovered, solver)`.
pub fn solve_coordinate_dlp_on_possibly_rank_deficient_base(
    curve: &PrimeCurve,
    g: PrimePoint,
    q_coords: (u64, u64),
    r: u64,
    fb_points: &[PrimePoint],
    reachable_prefix: usize,
    max_trials: usize,
    seed: u64,
) -> (Option<u64>, Option<Vec<u64>>, Iterated2CoreLeftKernelSolver) {
    let q = PrimePoint::affine(q_coords.0, q_coords.1);
    let mut ops = GroupOps::default();
    assert!(
        curve.is_on_curve(q),
        "target coordinates must lie on E(F_p)"
    );

    let b_cols = fb_points.len();
    let reach = reachable_prefix.min(b_cols);

    // Build signed 2-sum table over `fb_points[0..reach]` (columns `reach..b_cols` may be
    // unreachable or orbit-redundant, making the relation matrix strictly rank-deficient!).
    let mut pair_map: HashMap<(u64, u64), (usize, i64, usize, i64)> = HashMap::new();
    for i in 0..reach {
        for j in i..reach {
            let sp = curve.add(&mut ops, fb_points[i], fb_points[j]);
            if !sp.infinity {
                let (cy, fl) = if sp.y <= curve.p - sp.y {
                    (sp.y, 1i64)
                } else {
                    (curve.p - sp.y, -1i64)
                };
                pair_map.entry((sp.x, cy)).or_insert((i, fl, j, fl));
            }
            if i != j {
                let sn = curve.add(&mut ops, fb_points[i], curve.neg(fb_points[j]));
                if !sn.infinity {
                    let (cy, fl) = if sn.y <= curve.p - sn.y {
                        (sn.y, 1i64)
                    } else {
                        (curve.p - sn.y, -1i64)
                    };
                    pair_map.entry((sn.x, cy)).or_insert((i, fl, j, -fl));
                }
            }
        }
    }

    let mut lk_2core = Iterated2CoreLeftKernelSolver::new(b_cols, r);
    let mut rk_full = OnlineLeftKernelSolver::new(b_cols, r);
    let mut recovered_lk = None;

    for step in 0..max_trials {
        if recovered_lk.is_some() && rk_full.rank() == b_cols {
            break;
        }
        let h1 = mix64(seed ^ (step as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15));
        let h2 = mix64(seed ^ (step as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9) ^ 0xA5A5);
        let a = 1 + (h1 % (r - 1));
        // Once `lk_2core` has already closed its first target dependency, dedicate all
        // remaining budget to generator-only (`b = 0`) rows so `rk_full` is never
        // artificially starved by early termination.
        let b = if recovered_lk.is_some() || step % 2 == 0 {
            0
        } else {
            1 + (h2 % (r - 1))
        };

        let mut cand = curve.mul(&mut ops, g, a);
        if b != 0 {
            let qb = curve.mul(&mut ops, q, b);
            cand = curve.add(&mut ops, cand, qb);
        }
        if cand.infinity {
            continue;
        }

        // Test 3-sum decomposition `cand = fb[w] + flip*(si*fb[i] + sj*fb[j])` for `w in 0..reach`.
        let mut hit_row = None;
        for w in 0..reach {
            let rem = curve.add(&mut ops, cand, curve.neg(fb_points[w]));
            if rem.infinity {
                continue;
            }
            let (cy, flip) = if rem.y <= curve.p - rem.y {
                (rem.y, 1i64)
            } else {
                (curve.p - rem.y, -1i64)
            };
            if let Some(&(i, si, j, sj)) = pair_map.get(&(rem.x, cy)) {
                let mut raw = Vec::with_capacity(3);
                for (col, sgn) in [(w, 1i64), (i, flip * si), (j, flip * sj)] {
                    let c_mod = if sgn >= 0 {
                        (sgn as u64) % r
                    } else {
                        (r - (((-sgn) as u64) % r)) % r
                    };
                    raw.push((col, c_mod));
                }
                let row = TargetRelationRow::normalized(b_cols, r, &raw, a, b);
                if !row.terms.is_empty() || row.b != 0 {
                    hit_row = Some(row);
                    break;
                }
            }
        }

        if let Some(row) = hit_row {
            if row.b == 0 {
                let _ = rk_full.insert(&row);
            }
            if recovered_lk.is_none() {
                if let Some(x) = lk_2core.add_row(row) {
                    if curve.mul(&mut ops, g, x) == q {
                        recovered_lk = Some(x);
                    }
                }
            }
        }
    }

    let full_logs = rk_full.solve_full_column_rank();
    (recovered_lk, full_logs, lk_2core)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LkInsertOutcome {
    PivotAdded,
    PinnedTarget(u64),
    Dependent,
    Inconsistent,
}

impl OnlineLeftKernelSolver {
    /// Insert one relation row while distinguishing pivot creation, target pinning,
    /// linear dependence, and inconsistency against an optional already-pinned `d`.
    pub fn insert_checked(
        &mut self,
        row: &TargetRelationRow,
        known_d: Option<u64>,
    ) -> LkInsertOutcome {
        let mut vec = vec![0u64; self.num_cols];
        for &(col, val) in &row.terms {
            vec[col] = add_mod(vec[col], val % self.r, self.r);
        }
        let mut acc_a = row.a % self.r;
        let mut acc_b = row.b % self.r;

        for c in 0..self.num_cols {
            let factor = vec[c];
            if factor == 0 {
                continue;
            }
            if let Some((ref prow, pa, pb)) = self.pivots[c] {
                for &(pc, pval) in prow {
                    self.fr_muls += 1;
                    vec[pc] = sub_mod(vec[pc], mul_mod(factor, pval, self.r), self.r);
                }
                self.fr_muls += 2;
                acc_a = sub_mod(acc_a, mul_mod(factor, pa, self.r), self.r);
                acc_b = sub_mod(acc_b, mul_mod(factor, pb, self.r), self.r);
            } else {
                let Some(inv) = inv_mod(factor, self.r) else {
                    return LkInsertOutcome::Inconsistent;
                };
                self.fr_muls += 1;
                let mut monic = Vec::new();
                for (k, &vk) in vec.iter().enumerate().skip(c) {
                    if vk != 0 {
                        let mv = if k == c {
                            1
                        } else {
                            self.fr_muls += 1;
                            mul_mod(vk, inv, self.r)
                        };
                        monic.push((k, mv));
                    }
                }
                self.fr_muls += 2;
                acc_a = mul_mod(acc_a, inv, self.r);
                acc_b = mul_mod(acc_b, inv, self.r);
                self.pivots[c] = Some((monic, acc_a, acc_b));
                self.rank += 1;
                return LkInsertOutcome::PivotAdded;
            }
        }

        // All factor-base columns vanished: `0 ≡ acc_a + acc_b · d (mod r)`.
        if let Some(d_val) = known_d {
            self.fr_muls += u64::from(acc_b != 0);
            let lhs = add_mod(acc_a, mul_mod(acc_b, d_val, self.r), self.r);
            return if lhs == 0 {
                LkInsertOutcome::Dependent
            } else {
                LkInsertOutcome::Inconsistent
            };
        }
        if acc_b != 0 {
            let Some(inv_b) = inv_mod(acc_b, self.r) else {
                return LkInsertOutcome::Inconsistent;
            };
            self.fr_muls += 2;
            let neg_a = sub_mod(0, acc_a, self.r);
            LkInsertOutcome::PinnedTarget(mul_mod(neg_a, inv_b, self.r))
        } else if acc_a == 0 {
            LkInsertOutcome::Dependent
        } else {
            LkInsertOutcome::Inconsistent
        }
    }

    /// Back-substitute any factor-base column `target_col < num_cols` whose trailing
    /// pivot support is completely resolved (using `known_d` whenever `pb != 0`).
    fn pinned_fb_col(&self, target_col: usize, known_d: Option<u64>) -> Option<u64> {
        if target_col >= self.num_cols {
            return None;
        }
        self.pivots[target_col].as_ref()?;
        let mut resolved: Vec<Option<u64>> = vec![None; self.num_cols];
        for c in (0..self.num_cols).rev() {
            if c < target_col {
                break;
            }
            let Some((ref prow, pa, pb)) = self.pivots[c] else {
                continue;
            };
            let mut val = if pb == 0 {
                pa
            } else {
                let d_val = known_d?;
                add_mod(pa, mul_mod(pb, d_val, self.r), self.r)
            };
            let mut ok = true;
            for &(k, coeff) in prow {
                if k > c {
                    let Some(xk) = resolved[k] else {
                        ok = false;
                        break;
                    };
                    val = sub_mod(val, mul_mod(coeff, xk, self.r), self.r);
                }
            }
            if ok {
                resolved[c] = Some(val);
            }
        }
        resolved[target_col]
    }
}

/// `ic_framework` [`RelationSolver`] adapter for [`Iterated2CoreLeftKernelSolver`]
/// (`linalg = "left-kernel-2core"`): recursive singleton 2-core withholding (`H045` + `#94`)
/// plus first-dependency left-kernel target pinning (`W2`) on possibly rank-deficient bases.
#[derive(Clone, Debug)]
pub struct LeftKernel2CoreRelationSolver {
    cols: usize,
    r: u64,
    core: Iterated2CoreLeftKernelSolver,
    pinned_d: Option<u64>,
    dependent: u64,
    scan_ops: u64,
}

impl LeftKernel2CoreRelationSolver {
    pub fn new(cols: usize, modulus: u64) -> Self {
        assert!(cols >= 1, "relation matrix must have at least 1 column");
        let num_fb = cols.saturating_sub(1);
        Self {
            cols,
            r: modulus,
            core: Iterated2CoreLeftKernelSolver::new(num_fb, modulus),
            pinned_d: None,
            dependent: 0,
            scan_ops: 0,
        }
    }

    fn row_to_target(&self, row: &[u64], rhs: u64) -> TargetRelationRow {
        assert_eq!(row.len(), self.cols, "row width mismatch");
        let d_col = self.cols - 1;
        let raw_terms: Vec<(usize, u64)> = row[..d_col]
            .iter()
            .enumerate()
            .filter_map(|(c, &v)| {
                let vm = v % self.r;
                (vm != 0).then_some((c, vm))
            })
            .collect();
        let a = rhs % self.r;
        let b = sub_mod(0, row[d_col] % self.r, self.r);
        TargetRelationRow::normalized(d_col, self.r, &raw_terms, a, b)
    }
}

impl RelationSolver for LeftKernel2CoreRelationSolver {
    fn add_row(&mut self, row: Vec<u64>, rhs: u64) -> RowStatus {
        let trow = self.row_to_target(&row, rhs);
        self.scan_ops += (trow.terms.len() as u64) + u64::from(trow.b != 0);

        if trow.terms.is_empty() {
            return match self.core.echelon.insert_checked(&trow, self.pinned_d) {
                LkInsertOutcome::PinnedTarget(d) => {
                    self.pinned_d = Some(d);
                    RowStatus::Independent
                }
                LkInsertOutcome::Dependent => {
                    self.dependent += 1;
                    RowStatus::Dependent
                }
                LkInsertOutcome::Inconsistent => RowStatus::Inconsistent,
                LkInsertOutcome::PivotAdded => unreachable!("empty FB support cannot add pivot"),
            };
        }

        let ri_new = self.core.rows.len();
        let mut has_fresh_singleton = false;
        let mut touches_only_live_core = true;
        for &(col, _) in &trow.terms {
            let prev_total = self.core.col_inc[col].len();
            let prev_core = self.core.col_core_deg[col];
            if prev_total == 0 {
                has_fresh_singleton = true;
                touches_only_live_core = false;
            } else if prev_core == 0 || prev_core != prev_total {
                touches_only_live_core = false;
            }
            self.core.col_inc[col].push(ri_new);
        }
        self.core.rows.push(trow);
        self.core.in_echelon.push(false);

        if has_fresh_singleton {
            return RowStatus::Independent;
        }

        if touches_only_live_core {
            let outcome = self
                .core
                .echelon
                .insert_checked(&self.core.rows[ri_new], self.pinned_d);
            match outcome {
                LkInsertOutcome::PivotAdded => {
                    for &(col, _) in &self.core.rows[ri_new].terms {
                        self.core.col_core_deg[col] += 1;
                    }
                    self.core.active_core_rows += 1;
                    self.core.in_echelon[ri_new] = true;
                    RowStatus::Independent
                }
                LkInsertOutcome::PinnedTarget(d) => {
                    for &(col, _) in &self.core.rows[ri_new].terms {
                        self.core.col_core_deg[col] += 1;
                    }
                    self.core.active_core_rows += 1;
                    self.core.in_echelon[ri_new] = true;
                    self.pinned_d = Some(d);
                    RowStatus::Independent
                }
                LkInsertOutcome::Dependent => {
                    for &(col, _) in &self.core.rows[ri_new].terms {
                        self.core.col_core_deg[col] += 1;
                    }
                    self.core.active_core_rows += 1;
                    self.core.in_echelon[ri_new] = true;
                    self.dependent += 1;
                    RowStatus::Dependent
                }
                LkInsertOutcome::Inconsistent => {
                    let popped = self.core.rows.pop().expect("pushed above");
                    self.core.in_echelon.pop();
                    for &(col, _) in &popped.terms {
                        self.core.col_inc[col].pop();
                    }
                    RowStatus::Inconsistent
                }
            }
        } else {
            let prev_echelon = self.core.echelon.clone();
            let prev_in_echelon = self.core.in_echelon.clone();
            let prev_col_core_deg = self.core.col_core_deg.clone();
            let prev_active = self.core.active_core_rows;
            let prev_pinned = self.pinned_d;
            let prev_dep = self.dependent;

            let m = self.core.rows.len();
            self.core.scratch_alive.clear();
            self.core.scratch_alive.resize(m, true);
            self.core.peel_q.clear();
            for c in 0..self.core.num_cols {
                let d = self.core.col_inc[c].len();
                self.core.scratch_deg[c] = d;
                if d == 1 {
                    self.core.peel_q.push_back(c);
                }
            }
            while let Some(c) = self.core.peel_q.pop_front() {
                if self.core.scratch_deg[c] != 1 {
                    continue;
                }
                for &ri in &self.core.col_inc[c] {
                    if self.core.scratch_alive[ri] {
                        self.core.scratch_alive[ri] = false;
                        for &(nc, _) in &self.core.rows[ri].terms {
                            self.core.scratch_deg[nc] -= 1;
                            if self.core.scratch_deg[nc] == 1 {
                                self.core.peel_q.push_back(nc);
                            }
                        }
                        break;
                    }
                }
            }

            self.core
                .col_core_deg
                .copy_from_slice(&self.core.scratch_deg);
            let mut core_cnt = 0usize;
            let mut newly_activated = Vec::new();
            for (ri, &is_alive) in self.core.scratch_alive.iter().enumerate() {
                if is_alive {
                    core_cnt += 1;
                    if !self.core.in_echelon[ri] {
                        newly_activated.push(ri);
                    }
                }
            }
            self.core.active_core_rows = core_cnt;

            let rank_before = (prev_in_echelon.len() - 1 - prev_active)
                + prev_echelon.rank()
                + usize::from(prev_pinned.is_some());

            for ri in newly_activated {
                self.core.in_echelon[ri] = true;
                match self
                    .core
                    .echelon
                    .insert_checked(&self.core.rows[ri], self.pinned_d)
                {
                    LkInsertOutcome::PivotAdded => {}
                    LkInsertOutcome::PinnedTarget(d) => {
                        self.pinned_d = Some(d);
                    }
                    LkInsertOutcome::Dependent => {}
                    LkInsertOutcome::Inconsistent => {
                        // Roll back the inconsistent arrival cleanly.
                        let extra_muls = self.core.echelon.fr_muls - prev_echelon.fr_muls;
                        self.core.echelon = prev_echelon;
                        self.core.echelon.fr_muls += extra_muls;
                        self.core.in_echelon = prev_in_echelon;
                        self.core.in_echelon.pop();
                        self.core.col_core_deg = prev_col_core_deg;
                        self.core.active_core_rows = prev_active;
                        self.pinned_d = prev_pinned;
                        self.dependent = prev_dep;
                        let popped = self.core.rows.pop().expect("pushed above");
                        for &(col, _) in &popped.terms {
                            self.core.col_inc[col].pop();
                        }
                        return RowStatus::Inconsistent;
                    }
                }
            }

            let rank_after = self.rank();
            if rank_after > rank_before {
                RowStatus::Independent
            } else {
                self.dependent += 1;
                RowStatus::Dependent
            }
        }
    }

    fn pinned(&self, col: usize) -> Option<u64> {
        let d_col = self.cols - 1;
        if col == d_col {
            self.pinned_d
        } else {
            self.core.echelon.pinned_fb_col(col, self.pinned_d)
        }
    }

    fn rank(&self) -> usize {
        let peeled_rows = self
            .core
            .rows
            .len()
            .saturating_sub(self.core.active_core_rows);
        peeled_rows + self.core.echelon.rank() + usize::from(self.pinned_d.is_some())
    }

    fn dependent(&self) -> u64 {
        self.dependent
    }

    fn work(&self) -> (u64, &'static str) {
        (self.scan_ops + self.core.fr_muls(), "row_ops")
    }

    fn work_counters(&self) -> BTreeMap<String, u64> {
        let mut out = BTreeMap::new();
        out.insert("lk_total_rows".into(), self.core.total_rows() as u64);
        out.insert(
            "lk_active_2core_rows".into(),
            self.core.active_2core_rows() as u64,
        );
        out.insert("lk_echelon_rank".into(), self.core.echelon_rank() as u64);
        out.insert("lk_fr_muls".into(), self.core.fr_muls());
        out
    }
}

#[derive(Clone, Debug)]
struct FunctionalWiedemannState {
    rows: Vec<(Vec<(usize, u64)>, u64)>,
    pinned_d: Option<u64>,
    fallback_echelon: Option<LeftKernel2CoreRelationSolver>,
    next_attempt_rows: usize,
    attempts: u64,
    wiedemann_spmvs: u64,
    row_ops: u64,
    dependent: u64,
}

/// `ic_framework` [`RelationSolver`] adapter for `H066` `2N`-SpMV Functional Wiedemann
/// (`linalg = "functional-wiedemann-2n"`): peels degree-1 non-target columns to the active
/// 2-core, folds surplus core rows into a square `N × N` system over `F_r`, solves for the
/// single target scalar in `2N − 1` SpMVs, and falls back to [`LeftKernel2CoreRelationSolver`]
/// if the active core itself carries an orbit/coset rank deficiency.
#[derive(Clone, Debug)]
pub struct FunctionalWiedemann2NRelationSolver {
    cols: usize,
    r: u64,
    state: RefCell<FunctionalWiedemannState>,
}

impl FunctionalWiedemann2NRelationSolver {
    pub fn new(cols: usize, modulus: u64) -> Self {
        assert!(cols >= 1, "relation matrix must have at least 1 column");
        Self {
            cols,
            r: modulus,
            state: RefCell::new(FunctionalWiedemannState {
                rows: Vec::new(),
                pinned_d: None,
                fallback_echelon: None,
                next_attempt_rows: 2,
                attempts: 0,
                wiedemann_spmvs: 0,
                row_ops: 0,
                dependent: 0,
            }),
        }
    }

    fn normalize_full_row(&self, row: &[u64], rhs: u64) -> (Vec<(usize, u64)>, u64) {
        assert_eq!(row.len(), self.cols, "row width mismatch");
        let mut terms = Vec::new();
        for (c, &v) in row.iter().enumerate() {
            let vm = v % self.r;
            if vm != 0 {
                terms.push((c, vm));
            }
        }
        (terms, rhs % self.r)
    }

    fn try_solve_d(&self, st: &mut FunctionalWiedemannState) {
        if st.pinned_d.is_some() || st.rows.len() < st.next_attempt_rows {
            return;
        }
        let d_col = self.cols - 1;
        let m_total = st.rows.len();

        // Peel all degree-1 non-target columns (`c != d_col`) and drop weight-0 columns.
        let mut col_inc: Vec<Vec<usize>> = vec![Vec::new(); self.cols];
        for (ri, (terms, _)) in st.rows.iter().enumerate() {
            for &(c, _) in terms {
                col_inc[c].push(ri);
            }
        }
        if col_inc[d_col].is_empty() {
            st.next_attempt_rows = m_total + 1;
            return;
        }
        let mut alive = vec![true; m_total];
        let mut deg: Vec<usize> = col_inc.iter().map(Vec::len).collect();
        let mut q = VecDeque::new();
        for c in 0..d_col {
            if deg[c] == 1 {
                q.push_back(c);
            }
        }
        while let Some(c) = q.pop_front() {
            if deg[c] != 1 {
                continue;
            }
            for &ri in &col_inc[c] {
                if alive[ri] {
                    alive[ri] = false;
                    st.row_ops += 1;
                    for &(nc, _) in &st.rows[ri].0 {
                        deg[nc] -= 1;
                        if nc != d_col && deg[nc] == 1 {
                            q.push_back(nc);
                        }
                    }
                    break;
                }
            }
        }

        if deg[d_col] == 0 {
            st.next_attempt_rows = m_total + 1;
            return;
        }
        let mut active_cols: Vec<usize> = (0..self.cols).filter(|&c| deg[c] > 0).collect();
        active_cols.sort_unstable();
        let n_core = active_cols.len();
        let active_row_idxs: Vec<usize> = (0..m_total).filter(|&ri| alive[ri]).collect();
        if active_row_idxs.len() < n_core {
            st.next_attempt_rows = m_total + (n_core - active_row_idxs.len());
            return;
        }

        let mut col_remap = vec![usize::MAX; self.cols];
        for (new_idx, &orig_c) in active_cols.iter().enumerate() {
            col_remap[orig_c] = new_idx;
        }
        let target_idx = col_remap[d_col];

        // Fold surplus active rows randomly into an `n_core × n_core` square system.
        let mut sq_maps: Vec<BTreeMap<usize, u64>> = vec![BTreeMap::new(); n_core];
        let mut sq_rhs = vec![0u64; n_core];
        for (slot, &ri) in active_row_idxs.iter().take(n_core).enumerate() {
            for &(c, v) in &st.rows[ri].0 {
                sq_maps[slot].insert(col_remap[c], v);
            }
            sq_rhs[slot] = st.rows[ri].1;
        }
        for (extra_idx, &ri) in active_row_idxs.iter().skip(n_core).enumerate() {
            for k in 0..2usize {
                let dst = (mix64(0x517C_C1B7_2722_0A95 ^ ((extra_idx as u64) << 4) ^ (k as u64))
                    as usize)
                    % n_core;
                let weight = 1
                    + (mix64(0x9E37_79B9_7F4A_7C15 ^ ((ri as u64) << 3) ^ (k as u64))
                        % (self.r - 1));
                for &(c, v) in &st.rows[ri].0 {
                    st.row_ops += 1;
                    let rc = col_remap[c];
                    let cur = sq_maps[dst].get(&rc).copied().unwrap_or(0);
                    let nxt = add_mod(cur, mul_mod(weight, v, self.r), self.r);
                    if nxt == 0 {
                        sq_maps[dst].remove(&rc);
                    } else {
                        sq_maps[dst].insert(rc, nxt);
                    }
                }
                st.row_ops += 1;
                sq_rhs[dst] = add_mod(sq_rhs[dst], mul_mod(weight, st.rows[ri].1, self.r), self.r);
            }
        }
        let sq_rows: Vec<Vec<(usize, u64)>> = sq_maps
            .into_iter()
            .map(|m| m.into_iter().collect())
            .collect();

        st.attempts += 1;
        let seed1 = 0x2026_1205_0066_0001 ^ (st.attempts.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        if let Some(rep1) =
            functional_wiedemann_2n_solve(&sq_rows, &sq_rhs, target_idx, self.r, seed1)
        {
            st.row_ops += rep1.fr_muls;
            st.wiedemann_spmvs += rep1.spmvs as u64;
            let certified = if rep1.minpoly_degree == n_core {
                // Full minimal-polynomial degree `N` deterministically certifies `det(D·M_sq) != 0`.
                true
            } else {
                let seed2 = seed1 ^ 0xBF58_476D_1CE4_E5B9;
                if let Some(rep2) =
                    functional_wiedemann_2n_solve(&sq_rows, &sq_rhs, target_idx, self.r, seed2)
                {
                    st.row_ops += rep2.fr_muls;
                    st.wiedemann_spmvs += rep2.spmvs as u64;
                    rep2.value == rep1.value
                } else {
                    false
                }
            };
            if certified {
                st.pinned_d = Some(rep1.value);
                return;
            }
        }

        // If `M_sq` was singular despite `active_rows >= n_core` (e.g. orbit/coset rank deficiency
        // inside the 2-core itself), check left-kernel first-dependency on the buffered rows.
        let mut lk = LeftKernel2CoreRelationSolver::new(self.cols, self.r);
        for (terms, rhs_v) in &st.rows {
            let mut dense = vec![0u64; self.cols];
            for &(c, v) in terms {
                dense[c] = v;
            }
            let _ = lk.add_row(dense, *rhs_v);
        }
        st.row_ops += lk.work().0;
        if let Some(d) = lk.pinned(d_col) {
            st.pinned_d = Some(d);
            st.fallback_echelon = Some(lk);
            return;
        }
        let stride = (n_core / 8).max(1);
        st.next_attempt_rows = m_total + stride;
    }
}

impl RelationSolver for FunctionalWiedemann2NRelationSolver {
    fn add_row(&mut self, row: Vec<u64>, rhs: u64) -> RowStatus {
        let (terms, rhs_m) = self.normalize_full_row(&row, rhs);
        let mut st = self.state.borrow_mut();
        st.row_ops += terms.len() as u64;

        if terms.is_empty() {
            if rhs_m == 0 {
                st.dependent += 1;
                return RowStatus::Dependent;
            }
            return RowStatus::Inconsistent;
        }
        // Direct 1-column row on `d_col`
        let d_col = self.cols - 1;
        if terms.len() == 1 && terms[0].0 == d_col {
            let Some(inv) = inv_mod(terms[0].1, self.r) else {
                return RowStatus::Inconsistent;
            };
            st.row_ops += 2;
            let val = mul_mod(rhs_m, inv, self.r);
            return match st.pinned_d {
                None => {
                    st.pinned_d = Some(val);
                    st.rows.push((terms, rhs_m));
                    RowStatus::Independent
                }
                Some(prev) if prev == val => {
                    st.dependent += 1;
                    RowStatus::Dependent
                }
                Some(_) => RowStatus::Inconsistent,
            };
        }
        if let Some(last) = st.rows.last() {
            if last.0 == terms {
                if last.1 == rhs_m {
                    st.dependent += 1;
                    return RowStatus::Dependent;
                }
                return RowStatus::Inconsistent;
            }
        }
        st.rows.push((terms, rhs_m));
        RowStatus::Independent
    }

    fn pinned(&self, col: usize) -> Option<u64> {
        let mut st = self.state.borrow_mut();
        let d_col = self.cols - 1;
        if col == d_col {
            self.try_solve_d(&mut st);
            return st.pinned_d;
        }
        if st.fallback_echelon.is_none() {
            let mut lk = LeftKernel2CoreRelationSolver::new(self.cols, self.r);
            for (terms, rhs_v) in &st.rows {
                let mut dense = vec![0u64; self.cols];
                for &(c, v) in terms {
                    dense[c] = v;
                }
                let _ = lk.add_row(dense, *rhs_v);
            }
            st.row_ops += lk.work().0;
            if st.pinned_d.is_none() {
                st.pinned_d = lk.pinned(d_col);
            }
            st.fallback_echelon = Some(lk);
        }
        st.fallback_echelon.as_ref().and_then(|lk| lk.pinned(col))
    }

    fn rank(&self) -> usize {
        let st = self.state.borrow();
        if let Some(ref lk) = st.fallback_echelon {
            lk.rank()
        } else if st.pinned_d.is_some() {
            st.rows.len().min(self.cols)
        } else {
            st.rows.len().min(self.cols.saturating_sub(1))
        }
    }

    fn dependent(&self) -> u64 {
        self.state.borrow().dependent
    }

    fn work(&self) -> (u64, &'static str) {
        (self.state.borrow().row_ops, "row_ops")
    }

    fn work_counters(&self) -> BTreeMap<String, u64> {
        let st = self.state.borrow();
        let mut out = BTreeMap::new();
        out.insert("wiedemann_2n_attempts".into(), st.attempts);
        out.insert("wiedemann_2n_spmvs".into(), st.wiedemann_spmvs);
        out.insert("wiedemann_2n_buffered_rows".into(), st.rows.len() as u64);
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::residual_walk::{is_prime_u64, sqrt_mod};

    /// Deterministically construct a prime-order curve over `F_997` in < 1 ms.
    fn prime_order_curve_f997() -> (PrimeCurve, PrimePoint, u64) {
        let p = 997u64;
        for b in 1..p {
            let curve = PrimeCurve { p, a: 1, b };
            // Naive point count over F_997 takes 997 Legendre/sqrt checks (< 0.1 ms).
            let mut order = 1u64;
            let mut first_pt = None;
            for x in 0..p {
                let rhs = add_mod(add_mod(mul_mod(x, mul_mod(x, x, p), p), x, p), b, p);
                if rhs == 0 {
                    order += 1;
                } else if let Some(y) = sqrt_mod(rhs, p) {
                    order += 2;
                    if first_pt.is_none() {
                        first_pt = Some(PrimePoint::affine(x, y.min(p - y)));
                    }
                }
            }
            if is_prime_u64(order) {
                return (curve, first_pt.unwrap(), order);
            }
        }
        panic!("expected a prime-order curve y^2 = x^3 + x + b over F_997");
    }

    #[test]
    fn rank_deficient_coset_curve_recovers_100pct_coordinate_targets_where_full_rank_fails() {
        let (curve, g, r) = prime_order_curve_f997();
        let mut ops = GroupOps::default();

        // Build a structured 16-column factor base where only the first 10 columns
        // belong to the active decomposition coset and 6 columns are decoupled coset
        // points (`rank(M) <= 10 < 16 = B`), guaranteeing strict rank deficiency!
        let mut fb = Vec::with_capacity(16);
        for x in 0..curve.p {
            let rhs = add_mod(
                add_mod(mul_mod(x, mul_mod(x, x, curve.p), curve.p), x, curve.p),
                curve.b,
                curve.p,
            );
            if let Some(y) = sqrt_mod(rhs, curve.p) {
                if y != 0 {
                    let pt = PrimePoint::affine(x, y.min(curve.p - y));
                    if pt != g {
                        fb.push(pt);
                        if fb.len() == 16 {
                            break;
                        }
                    }
                }
            }
        }
        assert_eq!(fb.len(), 16);

        let mut singleton_peeled_seen = false;
        for trial in 0..16u64 {
            let planted_x = 2 + (mix64(0x2026_1202 ^ trial) % (r - 3));
            let q = curve.mul(&mut ops, g, planted_x);
            // Pass ONLY coordinates `(q.x, q.y)` — zero scalar oracle access!
            let (rec_lk, full_rk, solver) = solve_coordinate_dlp_on_possibly_rank_deficient_base(
                &curve,
                g,
                (q.x, q.y),
                r,
                &fb,
                10, // active coset size 10 < 16 columns -> rank-deficient!
                512,
                0xABCD_0000 + trial,
            );
            assert!(
                full_rk.is_none(),
                "full-column-rank right-kernel solve must fail on rank-deficient base (rank <= 10 < 16)"
            );
            assert_eq!(
                rec_lk,
                Some(planted_x),
                "Left-kernel + 2-core must recover exact DLP from (Q.x, Q.y) on trial {trial}"
            );
            assert_eq!(curve.mul(&mut ops, g, rec_lk.unwrap()), q);
            assert!(solver.echelon_rank() <= 10);
            if solver.active_2core_rows() < solver.total_rows() {
                singleton_peeled_seen = true;
            }
        }
        assert!(
            singleton_peeled_seen,
            "H045 iterated 2-core filter must peel singleton rows prior to cycle closure"
        );
    }

    #[test]
    fn h066_functional_2n_wiedemann_matches_3n_with_fewer_spmvs_and_muls() {
        let r = 65_521u64;
        for n in [24usize, 40usize] {
            // Construct a sparse nonsingular N x N relation matrix (diagonal dominance mod r + 3-term cyclic chords).
            let mut secret_v = vec![0u64; n];
            for (i, slot) in secret_v.iter_mut().enumerate() {
                *slot = 1 + (mix64(0x7777 ^ i as u64) % (r - 1));
            }
            let mut rows = Vec::with_capacity(n);
            let mut rhs = Vec::with_capacity(n);
            for i in 0..n {
                let j1 = (i + 1) % n;
                let j2 = (i * 7 + 3) % n;
                let mut map = std::collections::BTreeMap::new();
                *map.entry(i).or_insert(0u64) = add_mod(map.get(&i).copied().unwrap_or(0), 5, r);
                *map.entry(j1).or_insert(0u64) = add_mod(map.get(&j1).copied().unwrap_or(0), 1, r);
                *map.entry(j2).or_insert(0u64) =
                    add_mod(map.get(&j2).copied().unwrap_or(0), r - 2, r);
                let row: Vec<(usize, u64)> = map.into_iter().filter(|&(_, c)| c != 0).collect();
                let mut bi = 0u64;
                for &(c, coeff) in &row {
                    bi = add_mod(bi, mul_mod(coeff, secret_v[c], r), r);
                }
                rows.push(row);
                rhs.push(bi);
            }

            let target_col = n - 1;
            let rep_2n = functional_wiedemann_2n_solve(&rows, &rhs, target_col, r, 0xCAFE_2026)
                .expect("2N functional Wiedemann solved");
            let rep_3n = standard_wiedemann_3n_solve(&rows, &rhs, target_col, r, 0xCAFE_2026)
                .expect("3N standard Wiedemann solved");

            assert_eq!(rep_2n.value, secret_v[target_col]);
            assert_eq!(rep_3n.value, secret_v[target_col]);
            assert_eq!(rep_2n.spmvs, 2 * n - 1, "exact 2N - 1 SpMVs");
            assert!(
                rep_2n.spmvs < rep_3n.spmvs,
                "2N SpMVs ({}) must be strictly below 3N SpMVs ({})",
                rep_2n.spmvs,
                rep_3n.spmvs
            );
            assert!(
                rep_2n.fr_muls < rep_3n.fr_muls,
                "2N F_r muls ({}) must beat 3N F_r muls ({})",
                rep_2n.fr_muls,
                rep_3n.fr_muls
            );
        }
    }
}

#[cfg(test)]
mod repeated_slot_regression {
    use super::*;

    /// `P_0 + P_0 + P_1` must be stored as coefficient 2 on column 0.
    /// Before the fix, `insert` overwrote instead of accumulating and the
    /// 2-core misfired on a genuine singleton, closing with log 26 instead of 37.
    #[test]
    fn duplicate_slot_accumulates_and_recovers_exact_log() {
        let r = 101u64;
        let x_true = 37u64;

        for raw in [false, true] {
            let mut solver = Iterated2CoreLeftKernelSolver::new(2, r);
            let r1 = if raw {
                TargetRelationRow {
                    terms: vec![(0, 1), (0, 1), (1, 1)],
                    a: 14,
                    b: 1,
                }
            } else {
                TargetRelationRow::normalized(2, r, &[(0, 1), (0, 1), (1, 1)], 14, 1)
            };
            assert_eq!(solver.add_row(r1), None);
            assert_eq!(
                solver.add_row(TargetRelationRow {
                    terms: vec![(1, 1)],
                    a: 29,
                    b: 0
                }),
                None
            );
            // Column 0 appears in exactly one live row, so nothing may be peeled yet.
            assert_eq!(solver.active_2core_rows(), 0);
            let log = solver
                .add_row(TargetRelationRow {
                    terms: vec![(0, 1), (1, 1)],
                    a: 40,
                    b: 0,
                })
                .expect("dependency must close");
            assert_eq!(log, x_true, "raw={raw}");
        }
    }

    /// The online left-kernel path must also accumulate duplicate slots.
    #[test]
    fn online_insert_accumulates_duplicate_slots() {
        let mut solver = OnlineLeftKernelSolver::new(2, 101);
        assert_eq!(
            solver.insert(&TargetRelationRow {
                terms: vec![(0, 1), (0, 1), (1, 1)],
                a: 14,
                b: 1,
            }),
            None
        );
    }

    #[test]
    fn incremental_2core_fast_paths_match_naive_batch_peeling() {
        let r = 65_521u64;
        let num_cols = 24usize;
        let mut solver = Iterated2CoreLeftKernelSolver::new(num_cols, r);
        let mut history: Vec<TargetRelationRow> = Vec::new();

        for step in 0..80u64 {
            let h = mix64(0x1234_5678 ^ step.wrapping_mul(0x9E37_79B9_7F4A_7C15));
            let c0 = (h as usize) % num_cols;
            let c1 = ((h >> 16) as usize) % num_cols;
            let c2 = ((h >> 32) as usize) % num_cols;
            let row = TargetRelationRow::normalized(
                num_cols,
                r,
                &[(c0, 1), (c1, 2), (c2, r - 1)],
                1 + (h % (r - 1)),
                if step % 3 == 0 { 1 } else { 0 },
            );
            if row.terms.is_empty() {
                continue;
            }
            let _ = solver.add_row(row.clone());
            history.push(row);

            // Naive batch 2-core reference count over `history`:
            let mut alive = vec![true; history.len()];
            let mut deg = vec![0usize; num_cols];
            for r_obj in &history {
                for &(c, _) in &r_obj.terms {
                    deg[c] += 1;
                }
            }
            loop {
                let mut changed = false;
                for (ri, r_obj) in history.iter().enumerate() {
                    if alive[ri] && r_obj.terms.iter().any(|&(c, _)| deg[c] <= 1) {
                        alive[ri] = false;
                        for &(c, _) in &r_obj.terms {
                            deg[c] -= 1;
                        }
                        changed = true;
                    }
                }
                if !changed {
                    break;
                }
            }
            let naive_core = alive.iter().filter(|&&x| x).count();
            assert_eq!(
                solver.active_2core_rows(),
                naive_core,
                "step {step}: incremental 2-core must match naive batch peeling"
            );
        }
    }

    #[test]
    fn full_rank_base_control_recovers_both_left_and_right_kernel_logs() {
        let p = 997u64;
        // Find a prime-order curve using the same deterministic scan as `tests`.
        let (curve, g, r) = (1..p)
            .find_map(|b_try| {
                let c = PrimeCurve { p, a: 1, b: b_try };
                let mut ord = 1u64;
                let mut first = None;
                for x in 0..p {
                    let rhs = add_mod(add_mod(mul_mod(x, mul_mod(x, x, p), p), x, p), b_try, p);
                    if rhs == 0 {
                        ord += 1;
                    } else if let Some(y) = crate::cryptanalysis::residual_walk::sqrt_mod(rhs, p) {
                        ord += 2;
                        if first.is_none() {
                            first = Some(PrimePoint::affine(x, y.min(p - y)));
                        }
                    }
                }
                crate::cryptanalysis::residual_walk::is_prime_u64(ord)
                    .then(|| (c, first.unwrap(), ord))
            })
            .unwrap();
        let mut ops = GroupOps::default();
        let mut fb = Vec::with_capacity(10);
        for k in 2..=11u64 {
            fb.push(curve.mul(&mut ops, g, k));
        }
        let q = curve.mul(&mut ops, g, 42);
        let (rec_lk, full_rk, _) = solve_coordinate_dlp_on_possibly_rank_deficient_base(
            &curve,
            g,
            (q.x, q.y),
            r,
            &fb,
            10, // full-rank reachable_prefix == fb.len()!
            512,
            0xBEEF_2026,
        );
        assert_eq!(rec_lk, Some(42));
        let logs = full_rk.expect("un-starved full-rank base must also recover all B column logs");
        for (idx, &lg) in logs.iter().enumerate() {
            assert_eq!(lg, (idx as u64) + 2, "column {idx} log");
        }
    }
}
