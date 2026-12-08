//! # Relation matrices, as plug-ins.
//!
//! The relation loop takes any [`RelationSolver`]; this module ships a
//! second one so the linear-algebra stage is a real lever rather than a
//! fixed cost.
//!
//! | name | method | storage | pivot | work unit |
//! |:--|:--|:--|:--|:--|
//! | `incremental-gauss` | dense reduced row echelon, maintained as rows arrive | `rank × |F|` entries | leftmost non-zero | `row_ops` |
//! | `incremental-gauss-full-rank` | same dense matrix, continue after target pin until every column is independent | `rank × |F|` entries | leftmost non-zero | `row_ops` |
//! | `incremental-gauss-full-rank-checked` | same full-rank matrix, then point-check one representative per factor-base column | `rank × |F|` entries | leftmost non-zero | `row_ops` |
//! | `incremental-gauss-echelon` | sparse row echelon (forward elimination only), pivot rows stored as non-zero lists | the non-zeros right of each pivot | leftmost non-zero | `row_ops` |
//! | `structured-gauss` | sparse reduced row echelon, maintained as rows arrive | the non-zeros | lightest column (Markowitz) | `row_ops` |
//! | `sparse-cado` | batch: CADO-style filter (clique purge, Markowitz/spanning-tree merge) then block Wiedemann, re-run as relations arrive | the non-zeros | — | `row_ops` |
//! | `filter+wiedemann` | the same configuration as `sparse-cado`, under the explicit core-solver name | the non-zeros | — | `row_ops` |
//! | `filter+lanczos` | batch: the same CADO-style filter then block Lanczos | the non-zeros | — | `row_ops` |
//! | `wiedemann` | batch: no filter (every row kept, folded to a square system) then block Wiedemann | the non-zeros | — | `row_ops` |
//! | `lanczos` | batch: no filter then block Lanczos | the non-zeros | — | `row_ops` |
//!
//! The five batch rows share one deferred-solve implementation
//! ([`SparseCado`]): rows are buffered as they arrive, the solve runs at
//! full column rank, and `row_ops` is
//! [`SparseSolveReport::row_ops`](crate::cryptanalysis::koblitz_sparse_la::SparseSolveReport::row_ops)
//! summed over every solve tried (the filter's merges, the folding, one
//! per non-zero per lane of each sparse product of every Krylov run that
//! returned, the checks and the reconstruction; the `block × block`
//! arithmetic of the approximant basis or the Lanczos recurrences is not
//! counted, as the dense method does not count its column scans), plus
//! one per non-zero for converting each arriving row.  Each charge
//! is made once, where the operation happens.  The word width follows the
//! modulus, so the pipeline's `u64` moduli run the 64-bit kernels; the
//! solvers of `koblitz_sparse_la` take wider moduli directly.
//!
//! Both count a multiply-subtract on a **non-zero** entry as one
//! `row_op`, so the two `work` figures are directly comparable and
//! differ only through the pivot choice: pivoting on the lightest
//! column limits fill-in, which on the `m`-non-zero rows an
//! index-calculus relation phase produces is worth a few per cent, not
//! a factor (538 against 582 `row_ops` on 63 two-summand rows over 121
//! columns, same rank, same answer).  What the dense matrix pays and
//! does not count is the scan of every column of every pivot row, and
//! `rank × |F|` words of storage against the sparse one's non-zeros;
//! that is the cost a structured elimination exists to avoid, and it
//! shows in `wall_ns` and `peak` before it shows in `row_ops`.
//!
//! ## The contract both obey
//!
//! `add_row` reduces the new row against the pivots held so far, and
//! either adopts it as a new pivot (`Independent`), finds it reduces to
//! `0 = 0` (`Dependent`) or to `0 = c ≠ 0` (`Inconsistent`).  `pinned`
//! answers whether the matrix determines one column on its own.  The
//! relation loop calls them in that order after every relation, so an
//! implementation must answer incrementally; a batch method would have
//! to re-solve on every call and is not what this trait is for.

use std::cell::RefCell;

use num_bigint::BigUint;

use crate::cryptanalysis::koblitz_strong_rho::{NarrowRhoScalar, RhoScalar};
use crate::cryptanalysis::prime_fast::MulModN;

pub use super::left_kernel_wiedemann::{
    functional_wiedemann_2n_solve, solve_coordinate_dlp_on_possibly_rank_deficient_base,
    standard_wiedemann_3n_solve, FunctionalWiedemann2NRelationSolver, FunctionalWiedemannReport,
    Iterated2CoreLeftKernelSolver, LeftKernel2CoreRelationSolver, OnlineLeftKernelSolver,
    TargetRelationRow,
};
use crate::cryptanalysis::ic_boundary::{
    pivot_inversion_steps, IncrementalGauss, RelationSolver, RowStatus,
};
use crate::cryptanalysis::koblitz_sparse_la::{
    FilterOptions, FixedMul, SparseCoreSolver, SparseRows, SparseSolveOptions, SparseSolveOutcome,
    SparseSolveReport,
};

#[cfg(test)]
fn addmod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % m as u128) as u64
}
/// `(a + m − b) mod m` on 128-bit integers, exactly; reduced operands
/// (every stored entry and right-hand side once reduced) take one
/// compare-and-subtract instead of the 128-bit remainder.
#[inline]
fn submod(a: u64, b: u64, m: u64) -> u64 {
    if a < m && b < m {
        // A select, not a branch: on field data the comparison is a coin
        // flip a branch predictor cannot learn.
        let (d, borrow) = a.overflowing_sub(b);
        std::hint::select_unpredictable(borrow, d.wrapping_add(m), d)
    } else {
        ((a as u128 + m as u128 - b as u128) % m as u128) as u64
    }
}
#[cfg(test)]
fn mulmod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}
/// `a⁻¹ mod m` through the shared `crate::gcd` module.  The inverse is
/// unique, so the value equals the old `ic_boundary::invmod` / `i128`
/// Euclid pair's.
fn invmod(a: u64, m: u64) -> Option<u64> {
    crate::gcd::int::inv_mod_u64(a, m)
}
#[allow(dead_code)]
fn invmod_i128(a: u64, m: u64) -> Option<u64> {
    crate::gcd::int::inv_mod_u64(a, m)
}

/// A sparse row: `(column, coefficient)` sorted by column, no zeros.
type Sparse = Vec<(usize, u64)>;

/// `a − f·b`, both sparse and sorted, counting one `row_op` per
/// non-zero touched and, in `steps`, one merge step (a column compare
/// and a push) per entry of either input.  The result is written into
/// `out` (cleared first), so callers reuse one buffer instead of
/// allocating a row per reduction; products go through `mm`
/// ([`MulModN`], the value of the `u128` remainder).
fn sparse_sub_scaled_into(
    a: &[(usize, u64)],
    f: u64,
    b: &[(usize, u64)],
    mm: &MulModN,
    ops: &mut u64,
    steps: &mut u64,
    out: &mut Sparse,
) {
    let m = mm.m;
    out.clear();
    out.reserve(a.len() + b.len());
    let (mut i, mut j) = (0, 0);
    while i < a.len() || j < b.len() {
        *steps += 1;
        match (a.get(i), b.get(j)) {
            (Some(&(ca, va)), Some(&(cb, vb))) if ca == cb => {
                let v = submod(va, mm.mul(f, vb), m);
                *ops += 1;
                if v != 0 {
                    out.push((ca, v));
                }
                i += 1;
                j += 1;
            }
            (Some(&(ca, va)), Some(&(cb, _))) if ca < cb => {
                out.push((ca, va));
                i += 1;
            }
            (Some(&(ca, va)), None) => {
                out.push((ca, va));
                i += 1;
            }
            (_, Some(&(cb, vb))) => {
                let v = submod(0, mm.mul(f, vb), m);
                *ops += 1;
                if v != 0 {
                    out.push((cb, v));
                }
                j += 1;
            }
            (None, None) => break,
        }
    }
}

/// Sparse incremental elimination, pivoting on the lightest column.
///
/// Rows are kept sparse and the pivot of a new row is its non-zero
/// column of least global weight — the Markowitz-style choice that
/// keeps fill-in down.  Every multiply-subtract on a stored non-zero is
/// one `row_op`; nothing is charged for the zeros the dense method
/// walks over.  On relation rows with `m` non-zeros in `|F|` columns
/// that is the difference between `O(|F|)` and `O(m)` per reduction
/// step, which is where a real index-calculus linear algebra spends its
/// time and its memory.
pub struct StructuredGauss {
    modulus: u64,
    cols: usize,
    rows: Vec<Sparse>,
    rhs: Vec<u64>,
    pivot_of_row: Vec<usize>,
    row_of_pivot: Vec<Option<usize>>,
    /// Non-zeros per column across stored rows, for the pivot choice.
    weight: Vec<u32>,
    pub row_ops: u64,
    pub dependent: u64,
    pub inconsistent: u64,
    /// Total non-zeros stored: the method's footprint, which the dense
    /// method cannot report because it has none to speak of.
    pub nonzeros: u64,
    pub peak_nonzeros: u64,
    /// Word steps beside `row_ops`, for `bitop/v1` only: the dense
    /// row's scan into sparse form, the pivot-hit searches, the merge
    /// steps, the row clones (two words an entry), the lightest-column
    /// choice, the binary searches for the pivot column in every stored
    /// row, and the column-weight bookkeeping.
    pub entries_scanned: u64,
    /// Pivot normalisations, one modular inversion each.
    pub pivot_inversions: u64,
    /// `a·b mod modulus` (the value of the `u128` remainder).
    mm: MulModN,
    /// The reduction buffer reused by `add_row` (no counted meaning).
    scratch: Sparse,
}

impl StructuredGauss {
    pub fn new(cols: usize, modulus: u64) -> Self {
        Self {
            modulus,
            cols,
            rows: Vec::new(),
            rhs: Vec::new(),
            pivot_of_row: Vec::new(),
            row_of_pivot: vec![None; cols],
            weight: vec![0; cols],
            row_ops: 0,
            dependent: 0,
            inconsistent: 0,
            nonzeros: 0,
            peak_nonzeros: 0,
            entries_scanned: 0,
            pivot_inversions: 0,
            mm: MulModN::new(modulus),
            scratch: Vec::new(),
        }
    }
}

/// Column-weight bookkeeping of [`StructuredGauss`], on the two fields it
/// touches, so that it can run while a stored row is borrowed.
fn note_weight(weight: &mut [u32], entries_scanned: &mut u64, row: &[(usize, u64)], delta: i32) {
    *entries_scanned += row.len() as u64;
    for &(c, _) in row {
        let w = &mut weight[c];
        *w = (*w as i32 + delta).max(0) as u32;
    }
}

impl RelationSolver for StructuredGauss {
    fn add_row(&mut self, dense: Vec<u64>, mut rhs: u64) -> RowStatus {
        let m = self.modulus;
        let mm = self.mm;
        debug_assert_eq!(dense.len(), self.cols);
        let mut row: Sparse = dense
            .iter()
            .enumerate()
            .filter(|(_, &v)| v != 0)
            .map(|(c, &v)| (c, v % m))
            .collect();
        self.entries_scanned += self.cols as u64;
        // One reusable buffer for every reduction below (assessment
        // 2026-11-10, R2): each `sparse_sub_scaled_into` writes into it
        // and the result is swapped in, so no row is cloned or allocated
        // per step.  The `2 × len` clone charges to `entries_scanned` are
        // kept exactly as before: they are now modelled work, the copy the
        // counted algorithm makes, so `bitop/v1` records do not change.
        let mut scratch = std::mem::take(&mut self.scratch);
        // Reduce against every pivot the new row touches.  A sparse row
        // touches few, and the reduction adds only the pivot row's
        // non-zeros, so this is the step the structure pays for.
        loop {
            let mut looked = 0u64;
            let hit = row.iter().find_map(|&(c, f)| {
                looked += 1;
                self.row_of_pivot[c].map(|i| (i, f))
            });
            self.entries_scanned += looked;
            let Some((i, f)) = hit else { break };
            // Modelled clone of the pivot row (see above).
            self.entries_scanned += 2 * self.rows[i].len() as u64;
            sparse_sub_scaled_into(
                &row,
                f,
                &self.rows[i],
                &mm,
                &mut self.row_ops,
                &mut self.entries_scanned,
                &mut scratch,
            );
            std::mem::swap(&mut row, &mut scratch);
            rhs = submod(rhs, mm.mul(f, self.rhs[i]), m);
            self.row_ops += 1;
        }
        if row.is_empty() {
            self.scratch = scratch;
            if rhs == 0 {
                self.dependent += 1;
                return RowStatus::Dependent;
            }
            self.inconsistent += 1;
            return RowStatus::Inconsistent;
        }
        // Pivot on the lightest column the row touches.
        let (pc, pv) = row
            .iter()
            .copied()
            .min_by_key(|&(c, _)| (self.weight[c], c))
            .expect("non-empty row");
        self.entries_scanned += row.len() as u64;
        self.pivot_inversions += 1;
        let inv = invmod(pv, m).expect("prime modulus");
        for (_, v) in row.iter_mut() {
            *v = mm.mul(*v, inv);
            self.row_ops += 1;
        }
        rhs = mm.mul(rhs, inv);
        self.row_ops += 1;
        // Eliminate the new pivot column from every stored row that
        // holds it; only those rows are touched.
        for i in 0..self.rows.len() {
            // A binary search reads about `⌊log₂ len⌋ + 1` entries.
            self.entries_scanned += u64::from(usize::BITS - self.rows[i].len().leading_zeros());
            let f = match self.rows[i].binary_search_by_key(&pc, |&(c, _)| c) {
                Ok(k) => self.rows[i][k].1,
                Err(_) => continue,
            };
            // Modelled clone of the reduced row (see above).
            self.entries_scanned += 2 * self.rows[i].len() as u64;
            sparse_sub_scaled_into(
                &self.rows[i],
                f,
                &row,
                &mm,
                &mut self.row_ops,
                &mut self.entries_scanned,
                &mut scratch,
            );
            // `scratch` now holds the row after, `rows[i]` the row before;
            // swap so that `rows[i]` is the new row and `scratch` the old.
            std::mem::swap(&mut self.rows[i], &mut scratch);
            let (before, after) = (&scratch, &self.rows[i]);
            self.rhs[i] = submod(self.rhs[i], mm.mul(f, rhs), m);
            self.row_ops += 1;
            self.nonzeros = self.nonzeros - before.len() as u64 + after.len() as u64;
            // Same order as before: the old row's weights out, then the
            // new row's in.
            note_weight(&mut self.weight, &mut self.entries_scanned, before, -1);
            note_weight(&mut self.weight, &mut self.entries_scanned, after, 1);
        }
        self.scratch = scratch;
        self.row_of_pivot[pc] = Some(self.rows.len());
        self.pivot_of_row.push(pc);
        self.nonzeros += row.len() as u64;
        note_weight(&mut self.weight, &mut self.entries_scanned, &row, 1);
        self.peak_nonzeros = self.peak_nonzeros.max(self.nonzeros);
        self.rows.push(row);
        self.rhs.push(rhs);
        RowStatus::Independent
    }

    fn pinned(&self, col: usize) -> Option<u64> {
        let i = self.row_of_pivot[col]?;
        let row = &self.rows[i];
        (row.len() == 1 && row[0].0 == col).then_some(self.rhs[i])
    }

    fn rank(&self) -> usize {
        self.rows.len()
    }

    fn dependent(&self) -> u64 {
        self.dependent
    }

    fn work(&self) -> (u64, &'static str) {
        (self.row_ops, "row_ops")
    }

    /// `gauss_entries_scanned` and `pivot_inversion_steps`, as the dense
    /// matrix reports them.  `pinned` here reads a row length and one
    /// entry, which is not counted.
    fn work_counters(&self) -> std::collections::BTreeMap<String, u64> {
        let mut out = std::collections::BTreeMap::new();
        out.insert(
            "counted:gauss_column_scans_and_pivot_inversions".to_string(),
            1,
        );
        if self.entries_scanned > 0 {
            out.insert("gauss_entries_scanned".to_string(), self.entries_scanned);
        }
        if self.pivot_inversions > 0 {
            out.insert(
                "pivot_inversion_steps".to_string(),
                self.pivot_inversions * pivot_inversion_steps(self.modulus),
            );
        }
        out
    }
}

/// Sparse batch solve by Wiedemann's method, for when the relation
/// matrix is too large to keep in echelon form.
///
/// Both eliminations above keep a reduced echelon form as rows arrive.
/// On index-calculus rows that form fills in: the dense matrix walks
/// `rank × |F|` entries per pivot, and the `k = 4` sessions in
/// characteristic 2 measured its `row_ops` growing as `|F|^{3.0}`
/// (`research/gaudry_k4_char2_crossover_20261015`).  This matrix keeps
/// the rows as they came and solves only when they can determine the
/// target:
///
/// 1. **Filter.** Columns no row touches are dropped. A column one row
///    touches is dropped with that row, repeatedly, since such a row
///    can only determine its own singleton. The target column is never
///    dropped.  What is left is the core: `k` rows on `n` columns.
/// 2. **Wait** until `k ≥ n`; before that, the core cannot have full
///    column rank and the solve is not attempted.
/// 3. **Solve** `A z = b` with `A = Rᵀ D R` (`D` a random non-zero
///    diagonal) and `b = Rᵀ D a`. `A` is symmetric, so the Krylov
///    sequence `s_i = bᵀ A^i b` takes `n` products for `2n` terms
///    (`s_{2j} = w_j·w_j`, `s_{2j+1} = w_j·w_{j+1}`, `w_j = A^j b`).
///    Berlekamp–Massey gives its minimal polynomial `f`; if `f(0) ≠ 0`,
///    `z = −f(0)^{-1} Σ_{j≥1} f_j A^{j−1} b`, `deg f − 1` more products.
/// 4. **Check** `R z = a` on every core row, exactly. A failed check or
///    `f(0) = 0` (a singular core) is a failed attempt; the next one
///    waits for `max(4, n/64)` more rows.
///
/// If `R` has full column rank, `A` is non-singular with probability
/// about `1 − n/r`, and then `z` is the unique solution, so the target
/// is pinned. `f(0) ≠ 0` with a singular `A` needs the random start to
/// miss the generalised kernel, probability about `1/r`; the relation
/// loop's group check (`[d]G = Q`) catches that case.
///
/// Work is counted in the dense matrices' unit: one `row_op` per
/// multiplication modulo `r` (products, dot products, Berlekamp–Massey,
/// the back-substitution and the check), failed attempts included.
/// Storing a row costs nothing. The method needs the core at full
/// column rank, where the echelon matrices pin the target as soon as it
/// lies in the row space, so it can take a few more relations; the
/// sessions report both.
pub struct Wiedemann<S: NarrowRhoScalar = u64> {
    modulus: S,
    cols: usize,
    rows: Vec<Vec<(usize, S)>>,
    rhs: Vec<S>,
    /// Non-zeros per column over all stored rows.
    weight: Vec<u32>,
    active: usize,
    state: std::cell::RefCell<WiedemannState<S>>,
}

struct WiedemannState<S> {
    row_ops: u64,
    attempts: u64,
    failed_attempts: u64,
    next_attempt_rows: usize,
    solution: Option<Vec<(usize, S)>>,
    core_rows: usize,
    core_cols: usize,
    matvecs: u64,
}

impl<S> Default for WiedemannState<S> {
    fn default() -> Self {
        Self {
            row_ops: 0,
            attempts: 0,
            failed_attempts: 0,
            next_attempt_rows: 0,
            solution: None,
            core_rows: 0,
            core_cols: 0,
            matvecs: 0,
        }
    }
}

impl<S: NarrowRhoScalar> Wiedemann<S> {
    pub fn new(cols: usize, modulus: S) -> Self {
        Self {
            modulus,
            cols,
            rows: Vec::new(),
            rhs: Vec::new(),
            weight: vec![0; cols],
            active: 0,
            state: std::cell::RefCell::new(WiedemannState::default()),
        }
    }

    /// `(attempts, failed attempts, core rows, core columns, products)`
    /// of the solve so far.
    pub fn stats(&self) -> (u64, u64, usize, usize, u64) {
        let s = self.state.borrow();
        (
            s.attempts,
            s.failed_attempts,
            s.core_rows,
            s.core_cols,
            s.matvecs,
        )
    }

    /// Store a sparse row (columns increasing, entries reduced and
    /// non-zero).
    pub fn add_sparse(&mut self, row: Vec<(usize, S)>, rhs: S) {
        for &(c, _) in &row {
            if self.weight[c] == 0 {
                self.active += 1;
            }
            self.weight[c] += 1;
        }
        self.rows.push(row);
        self.rhs.push(rhs);
    }

    /// The value of `col`, once the core determines it (see the type's
    /// documentation for when a solve is attempted).
    pub fn pinned_value(&self, col: usize) -> Option<S> {
        let mut st = self.state.borrow_mut();
        if let Some(sol) = &st.solution {
            return sol.iter().find(|&&(c, _)| c == col).map(|&(_, v)| v);
        }
        if self.rows.len() < self.active.max(st.next_attempt_rows) {
            return None;
        }
        let sol = self.attempt(col, &mut st)?;
        let v = sol.iter().find(|&&(c, _)| c == col).map(|&(_, v)| v);
        st.solution = Some(sol);
        v
    }

    pub fn rows_stored(&self) -> usize {
        self.rows.len()
    }

    pub fn solved_rank(&self) -> usize {
        let st = self.state.borrow();
        if st.solution.is_some() {
            st.core_cols
        } else {
            self.rows.len()
        }
    }

    pub fn row_ops(&self) -> u64 {
        self.state.borrow().row_ops
    }

    /// The core after singleton filtering: kept row indices and kept
    /// columns, in increasing order.
    fn core(&self, keep: usize) -> (Vec<usize>, Vec<usize>) {
        let mut row_alive = vec![true; self.rows.len()];
        let mut weight = self.weight.clone();
        let mut rows_of: Vec<Vec<usize>> = vec![Vec::new(); self.cols];
        for (i, row) in self.rows.iter().enumerate() {
            for &(c, _) in row {
                rows_of[c].push(i);
            }
        }
        let mut queue: Vec<usize> = (0..self.cols)
            .filter(|&c| c != keep && weight[c] == 1)
            .collect();
        while let Some(c) = queue.pop() {
            if weight[c] != 1 {
                continue;
            }
            let Some(&i) = rows_of[c].iter().find(|&&i| row_alive[i]) else {
                continue;
            };
            row_alive[i] = false;
            for &(c2, _) in &self.rows[i] {
                weight[c2] -= 1;
                if c2 != keep && weight[c2] == 1 {
                    queue.push(c2);
                }
            }
        }
        let rows = (0..self.rows.len()).filter(|&i| row_alive[i]).collect();
        let cols = (0..self.cols).filter(|&c| weight[c] > 0).collect();
        (rows, cols)
    }

    fn attempt(&self, target: usize, st: &mut WiedemannState<S>) -> Option<Vec<(usize, S)>> {
        let m = self.modulus;
        let ctx = S::mul_ctx(m);
        let mul = |a: S, b: S| S::mul_in(&ctx, a, b);
        let add = |a: S, b: S| S::add_mod(a, b, m);
        let (rows, cols) = self.core(target);
        st.core_rows = rows.len();
        st.core_cols = cols.len();
        let n = cols.len();
        if rows.len() < n || !cols.contains(&target) {
            st.next_attempt_rows = self.rows.len() + (n - rows.len().min(n)).max(1);
            return None;
        }
        st.attempts += 1;
        let mut ops = 0u64;
        let mut index = vec![usize::MAX; self.cols];
        for (j, &c) in cols.iter().enumerate() {
            index[c] = j;
        }
        let r: Vec<Vec<(usize, S)>> = rows
            .iter()
            .map(|&i| self.rows[i].iter().map(|&(c, v)| (index[c], v)).collect())
            .collect();
        let a: Vec<S> = rows.iter().map(|&i| self.rhs[i]).collect();
        // Deterministic randomness: replays must reproduce every count.
        // One 64-bit draw per entry, reduced below the modulus and made
        // non-zero; a modulus past 2^64 takes two words.
        let mut seed = 0x9e37_79b9_7f4a_7c15u64 ^ st.attempts.wrapping_mul(0xbf58_476d_1ce4_e5b9);
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        // This legacy deterministic preconditioner draws at most two words.
        // A wider modulus is unsupported; never truncate a scalar.
        let m128 = m.checked_u128()?;
        let d: Vec<S> = (0..r.len())
            .map(|_| {
                let w = if m128 <= u64::MAX as u128 {
                    u128::from(next())
                } else {
                    u128::from(next()) | (u128::from(next()) << 64)
                };
                S::from_biguint(&num_bigint::BigUint::from(1 + w % (m128 - 1)))
                    .expect("below the modulus")
            })
            .collect();
        // y = Rᵀ D (R x), into a caller-owned buffer: the products of the
        // Krylov run reuse two vectors instead of allocating one per
        // matvec (assessment 2026-11-10, R10).  The loop order, every
        // value and every `ops` charge are as before.
        let apply = |x: &[S], y: &mut Vec<S>, ops: &mut u64| {
            y.clear();
            y.resize(n, S::zero());
            for (row, &di) in r.iter().zip(&d) {
                let mut t = S::zero();
                for &(j, v) in row {
                    t = add(t, mul(v, x[j]));
                }
                *ops += row.len() as u64;
                if t == S::zero() {
                    continue;
                }
                let t = mul(t, di);
                *ops += 1;
                for &(j, v) in row {
                    y[j] = add(y[j], mul(v, t));
                }
                *ops += row.len() as u64;
            }
        };
        let dot = |x: &[S], y: &[S], ops: &mut u64| -> S {
            *ops += n as u64;
            x.iter()
                .zip(y)
                .fold(S::zero(), |acc, (&p, &q)| add(acc, mul(p, q)))
        };
        let mut b = vec![S::zero(); n];
        for ((row, &di), &ai) in r.iter().zip(&d).zip(&a) {
            let t = mul(di, ai);
            for &(j, v) in row {
                b[j] = add(b[j], mul(v, t));
            }
            ops += 1 + row.len() as u64;
        }
        // s_0 .. s_{2n-1} from w_0 .. w_n.
        let mut seq = Vec::with_capacity(2 * n);
        let mut w = b.clone();
        let mut next = Vec::with_capacity(n);
        for _ in 0..n {
            apply(&w, &mut next, &mut ops);
            st.matvecs += 1;
            seq.push(dot(&w, &w, &mut ops));
            seq.push(dot(&w, &next, &mut ops));
            std::mem::swap(&mut w, &mut next);
        }
        let c = berlekamp_massey(&seq, m, &mut ops);
        let l = c.len() - 1;
        let solution = (|| {
            if l == 0 || c[l] == S::zero() {
                return None;
            }
            // f(λ) = Σ_j f_j λ^j with f_j = c_{l−j}; f_0 = c_l.
            let f0_inv = S::inverse_mod(c[l], m)?;
            let mut z = vec![S::zero(); n];
            let mut w = b.clone();
            let mut tmp = next;
            for j in 1..=l {
                let fj = c[l - j];
                if fj != S::zero() {
                    for (zi, &wi) in z.iter_mut().zip(&w) {
                        *zi = add(*zi, mul(fj, wi));
                    }
                    ops += n as u64;
                }
                if j < l {
                    apply(&w, &mut tmp, &mut ops);
                    std::mem::swap(&mut w, &mut tmp);
                    st.matvecs += 1;
                }
            }
            let scale = S::sub_mod(S::zero(), f0_inv, m);
            for zi in z.iter_mut() {
                *zi = mul(*zi, scale);
            }
            ops += n as u64;
            // The exact check, on every core row.
            for (row, &ai) in r.iter().zip(&a) {
                let mut t = S::zero();
                for &(j, v) in row {
                    t = add(t, mul(v, z[j]));
                }
                ops += row.len() as u64;
                if t != ai {
                    return None;
                }
            }
            Some(cols.iter().zip(&z).map(|(&c, &v)| (c, v)).collect())
        })();
        st.row_ops += ops;
        if solution.is_none() {
            st.failed_attempts += 1;
            st.next_attempt_rows = self.rows.len() + (n / 64).max(4);
        }
        solution
    }
}

/// The shortest linear recurrence of `s` modulo `m`, as its connection
/// polynomial `C` (`C[0] = 1`, `Σ_i C[i] s[k−i] = 0`), counting one op
/// per multiplication.
fn berlekamp_massey<S: RhoScalar>(s: &[S], m: S, ops: &mut u64) -> Vec<S> {
    let ctx = S::mul_ctx(m);
    let mul = |a: S, b: S| S::mul_in(&ctx, a, b);
    let mut c = vec![S::one()];
    let mut bpoly = vec![S::one()];
    let mut l = 0usize;
    let mut shift = 1usize;
    let mut bd = S::one();
    for k in 0..s.len() {
        let mut d = s[k];
        for i in 1..=l.min(c.len() - 1) {
            d = S::add_mod(d, mul(c[i], s[k - i]), m);
        }
        *ops += l as u64;
        if d == S::zero() {
            shift += 1;
            continue;
        }
        let coef = mul(d, S::inverse_mod(bd, m).expect("prime modulus"));
        *ops += 2;
        let old = c.clone();
        if c.len() < bpoly.len() + shift {
            c.resize(bpoly.len() + shift, S::zero());
        }
        for (i, &bv) in bpoly.iter().enumerate() {
            c[i + shift] = S::sub_mod(c[i + shift], mul(coef, bv), m);
        }
        *ops += bpoly.len() as u64;
        if 2 * l <= k {
            l = k + 1 - l;
            bpoly = old;
            bd = d;
            shift = 1;
        } else {
            shift += 1;
        }
    }
    c.truncate(l + 1);
    c.resize(l + 1, S::zero());
    c
}

/// The large-matrix pipeline of `koblitz_sparse_la` behind the
/// incremental contract: CADO-NFS-style filtering
/// ([`FilterOptions::cado`]: duplicates, singletons, clique purge,
/// Markowitz merge along spanning trees) and block Wiedemann on the core.
///
/// It is a batch method, so it buffers the rows and re-solves.  A solve
/// is tried once every column occurs in some row and there are at least
/// as many rows as columns, and then again every `max(1, cols / 32)`
/// further rows, so it reads at most about 3 % more relations than the
/// full-rank point needs.  It answers **only at full column rank**: the
/// framework runs it under the full-rank completion rule, and its trial
/// counts compare with `incremental-gauss-full-rank`, not with the
/// target-pinned default, which can stop with fewer relations than
/// columns.
///
/// [`solve_sparse_system`](crate::cryptanalysis::koblitz_sparse_la::solve_sparse_system)
/// verifies a solution against every row but does not certify rank, so
/// a solution is accepted only when a second solve under an independent
/// seed returns the same vector: for a rank-deficient system the two
/// differ by a random kernel element except with probability about
/// `1/r`.  Both solves are charged; the filter, which does not depend
/// on the seed, runs once for the pair.
///
/// That argument needs the two solutions to be independent draws from
/// the solution set, which block Wiedemann's homogenised kernel vectors
/// are; block Lanczos's are not.  Unfiltered, below full rank, both
/// seeds return the same solution, the one in the Krylov space of the
/// right-hand side, so the pair agrees on a system that does not
/// determine its columns (the `lanczos` arm answered wrongly at 204
/// rows where full rank needs 253 on the covered-early planted
/// systems).  The unfiltered `lanczos` arm therefore replaces the
/// second solve by a **kernel probe**: draw `r` uniformly from
/// `F_p^cols`, solve `A·y = A·r` on the same rows under the second
/// seed, and accept the first solution only if `y = r`.  Soundness: write
/// `r = r₀ + k` with `k` the component of `r` in `ker A`, uniform on
/// `ker A` and independent of `A·r = A·r₀`; `y` is a function of the rows,
/// `A·r` and the seed only, so it is independent of `k`, and
/// `Pr[y = r] = 1/|ker A| ≤ 1/p` whenever the columns are not all
/// determined, whatever the Krylov method returns (and `y` is checked
/// against every row, so a full-rank system, whose only solution is
/// `r`, passes whenever the solve returns).  The false-accept bound is
/// the same `1/p` order as the two-seed check's, per attempt.  Its cost
/// replaces the second solve's: one solve, plus one multiply-add per
/// non-zero to form `A·r`, both charged to `row_ops`.
///
/// Until a solution is accepted [`RelationSolver::rank`] reports `min(rows, cols − 1)`, a placeholder rather than a rank (the
/// method tracks none); at acceptance it is `cols` and the rows beyond
/// it are counted as dependent.
///
/// `work` is [`SparseSolveReport::row_ops`](crate::cryptanalysis::koblitz_sparse_la::SparseSolveReport::row_ops)
/// summed over every solve tried, in the unit the incremental methods
/// use, plus one per non-zero for converting each arriving row.
///
/// The retry interval is an [`AttemptSchedule`]; the default,
/// [`AttemptSchedule::Fixed`], is the `max(1, cols / 32)` stride above,
/// and only it carries the 3 % bound.
pub struct SparseCado {
    modulus: u64,
    cols: usize,
    filter: FilterOptions,
    core: SparseCoreSolver,
    schedule: AttemptSchedule,
    /// A schedule was set explicitly (`with_schedule`): only then are
    /// its counters reported, so unparameterised records are unchanged.
    schedule_named: bool,
    /// Confirm with a kernel probe instead of a second seed (the
    /// unfiltered Lanczos arm; see the type's documentation).
    kernel_probe: bool,
    state: RefCell<SparseCadoState>,
}

/// When a deferred sparse solver ([`SparseCado`]) tries its next solve
/// after one that did not answer.  The first attempt is always at the
/// first row count with every column covered and `rows ≥ cols`.
///
/// Spec syntax: `sparse-cado:schedule=fixed` (the default),
/// `…:schedule=geometric,start=S,growth=G`, `…:schedule=predicted,margin=M`;
/// the same parameters apply to every deferred `SparseCado` name.
///
/// The overshoot is the number of rows read beyond the full-rank point
/// (the fewest rows at which the solve can answer).  A failed attempt
/// at `r` rows shows the full-rank point is above `r` (except when a
/// Krylov solve fails at full rank, which is rare), so each schedule's
/// overshoot is at most its last stride:
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum AttemptSchedule {
    /// Every `max(1, cols / 32)` rows: the documented "at most about 3 %
    /// more relations than the full-rank point" (`cols / 32` ≈ 3.1 %).
    Fixed,
    /// Strides `start, ⌈start·growth⌉, …`: fewer attempts when the first
    /// attempt is far below full rank, but the overshoot is bounded only
    /// by the last stride, which can pass 3 % of `cols`.
    Geometric { start: usize, growth: f64 },
    /// After a failed attempt at `r` rows, the next is at
    /// `r + max(1, d + margin)`, where `d` is a lower bound on the rank
    /// deficit read off that attempt's filter report (columns the filter
    /// left in no row, plus core columns in excess of core rows; `0` when
    /// the filter dropped surplus rows, which can lower the rank, or when
    /// there is no filter).  Since the full-rank point is at least
    /// `r + d`, the overshoot is at most `margin` rows (plus a stride
    /// after a full-rank solve failure); with `margin < cols / 32` it is
    /// inside the 3 % bound.  The bound is usually `0`: a system short of
    /// rank but with surplus rows has them purged by the filter, and the
    /// unfiltered arms have none, so in practice this schedule retries
    /// every `margin + 1` rows — less overshoot, more attempts
    /// (`attempt_schedules_keep_answers_and_bound_overshoot`).
    Predicted { margin: usize },
}

impl AttemptSchedule {
    /// Read `schedule`, `start`, `growth` and `margin` from a matrix
    /// spec's parameters; any other key, or a key the schedule does not
    /// take, is refused.
    pub fn from_params(params: &super::stages::Params, cols: usize) -> Result<Self, String> {
        let allowed: &[&str] = match params.get("schedule").unwrap_or("fixed") {
            "fixed" => &["schedule"],
            "geometric" => &["schedule", "start", "growth"],
            "predicted" => &["schedule", "margin"],
            other => {
                return Err(format!(
                    "unknown attempt schedule `{other}`; known: fixed, geometric, predicted"
                ))
            }
        };
        if let Some(k) = params.0.keys().find(|k| !allowed.contains(&k.as_str())) {
            return Err(format!(
                "parameter `{k}` does not apply to this attempt schedule (allowed: {})",
                allowed.join(", ")
            ));
        }
        Ok(match params.get("schedule").unwrap_or("fixed") {
            "fixed" => Self::Fixed,
            "geometric" => {
                let start = params.u64_or("start", 1)?;
                if start == 0 || start > 1 << 32 {
                    return Err(format!("`start` must be 1..=2^32, not {start}"));
                }
                let growth = match params.get("growth") {
                    None => 2.0,
                    Some(raw) => raw
                        .parse::<f64>()
                        .map_err(|_| format!("parameter `growth` is not a number: `{raw}`"))?,
                };
                if !(growth.is_finite() && (1.0..=16.0).contains(&growth)) {
                    return Err(format!("`growth` must be in 1..=16, not {growth}"));
                }
                Self::Geometric {
                    start: start as usize,
                    growth,
                }
            }
            _ => {
                let margin = params.u64_or("margin", 1)?;
                if margin > cols.max(1) as u64 {
                    return Err(format!(
                        "`margin` must be at most cols = {cols}, not {margin}"
                    ));
                }
                Self::Predicted {
                    margin: margin as usize,
                }
            }
        })
    }
}

/// What a deferred sparse solver's schedule did: attempts are counted
/// once per row count tried (one filter, one or two Krylov solves).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ScheduleStats {
    pub attempt_points: u64,
    pub failed_points: u64,
    /// Rows buffered at the last failed attempt.
    pub last_failed_rows: Option<usize>,
    /// Rows buffered when the solve answered.
    pub solved_rows: Option<usize>,
}

impl ScheduleStats {
    /// Rows read at the answer beyond the most the failures exclude:
    /// the full-rank point is above the last failed attempt (and at
    /// least `cols`), so the overshoot is at most this.
    pub fn overshoot_bound(&self, cols: usize) -> Option<usize> {
        let floor = self.last_failed_rows.map_or(cols, |r| (r + 1).max(cols));
        self.solved_rows.map(|s| s.saturating_sub(floor))
    }
}

/// A lower bound on the rank deficit of the rows a failed attempt saw,
/// from its filter report (see [`AttemptSchedule::Predicted`]).
fn deficit_lower_bound(report: &SparseSolveReport) -> usize {
    let f = &report.filter;
    if f.excess_rows_removed > 0 {
        return 0;
    }
    f.uncovered_columns + f.columns_out.saturating_sub(f.rows_out)
}

struct SparseCadoState {
    rows: SparseRows,
    covered: Vec<bool>,
    uncovered: usize,
    next_attempt: usize,
    solution: Option<Vec<u64>>,
    /// Non-zeros of the buffered rows (the cost of forming a probe's
    /// right-hand side).
    nnz: u64,
    /// The last solve found a contradiction; the next row reports it.
    inconsistent: bool,
    row_ops: u64,
    dependent: u64,
    attempts: u64,
    /// `+match` arms: the structural-rank gate (`linalg_mixed::MatchGate`);
    /// a solve is tried only once it reports full structural rank.
    gate: Option<super::linalg_mixed::MatchGate>,
    gate_visits: u64,
    /// The current stride of a geometric schedule.
    stride: usize,
    stats: ScheduleStats,
}

impl SparseCado {
    pub fn new(cols: usize, modulus: u64) -> Self {
        Self::with_core(cols, modulus, SparseCoreSolver::BlockWiedemann, true)
    }

    /// A deferred sparse solver with the given Krylov core, behind the
    /// CADO-style filter (`filtered`) or on the unfiltered rows.
    pub fn with_core(cols: usize, modulus: u64, core: SparseCoreSolver, filtered: bool) -> Self {
        let filter = if filtered {
            FilterOptions::cado()
        } else {
            // Keep every row: no duplicate or singleton removal, no
            // excess removal, no merging; the core solve folds the
            // surplus rows into a square system.
            FilterOptions {
                remove_duplicates: false,
                remove_singletons: false,
                target_excess: usize::MAX,
                merge_max_weight: 0,
                max_row_weight: usize::MAX,
                ..FilterOptions::default()
            }
        };
        Self {
            modulus,
            cols,
            filter,
            core,
            schedule: AttemptSchedule::Fixed,
            schedule_named: false,
            kernel_probe: core == SparseCoreSolver::BlockLanczos && !filtered,
            state: RefCell::new(SparseCadoState {
                rows: SparseRows::for_modulus(&BigUint::from(modulus))
                    .expect("a prime modulus of at most 256 bits"),
                covered: vec![false; cols],
                uncovered: cols,
                next_attempt: cols,
                solution: None,
                nnz: 0,
                inconsistent: false,
                row_ops: 0,
                dependent: 0,
                attempts: 0,
                gate: None,
                gate_visits: 0,
                stride: 1,
                stats: ScheduleStats::default(),
            }),
        }
    }

    /// The same solver under another retry schedule.
    pub fn with_schedule(mut self, schedule: AttemptSchedule) -> Self {
        if let AttemptSchedule::Geometric { start, .. } = schedule {
            self.state.get_mut().stride = start.max(1);
        }
        self.schedule = schedule;
        self.schedule_named = true;
        self
    }

    /// What the retry schedule did so far.
    pub fn schedule_stats(&self) -> ScheduleStats {
        self.state.borrow().stats
    }

    /// The same solver behind the structural-rank gate: no solve is tried
    /// while the maximum row–column matching is below `cols` (such a solve
    /// cannot succeed).  The gate's edge visits are charged in `row_ops`.
    pub fn with_match_gate(mut self) -> Self {
        let cols = self.cols;
        self.state.get_mut().gate = Some(super::linalg_mixed::MatchGate::new(cols));
        self
    }

    /// Solves tried so far.
    pub fn attempts(&self) -> u64 {
        self.state.borrow().attempts
    }

    fn try_solve(&self, st: &mut SparseCadoState) {
        let rows = st.rows.len();
        if st.solution.is_some() || st.uncovered > 0 || rows < st.next_attempt {
            return;
        }
        if st.gate.as_ref().is_some_and(|g| g.size() < self.cols) {
            return;
        }
        let fixed_stride = (self.cols / 32).max(1);
        st.next_attempt = rows + fixed_stride;
        st.stats.attempt_points += 1;
        let opts = SparseSolveOptions {
            filter: self.filter,
            solver: self.core,
            seed: 0x5350_4152_5345_4341,
            ..SparseSolveOptions::default()
        };
        // Both solves see the same rows, and the filter does not depend on
        // the seed: it runs once, and the second solve (only tried when the
        // first returns a solution) reuses its core under its own seed.
        let second_seed = 0x4345_5254_4946_5932 ^ rows as u64;
        let seeds: &[u64] = if self.kernel_probe {
            &[opts.seed]
        } else {
            &[opts.seed, second_seed]
        };
        let solves = st.rows.solve_seeds(self.cols, &opts, seeds);
        st.attempts += solves.len() as u64;
        st.row_ops += solves.iter().map(|(_, r)| r.row_ops).sum::<u64>();
        let deficit = solves.first().map_or(0, |(_, r)| deficit_lower_bound(r));
        let mut outcomes = solves.into_iter().map(|(o, _)| o);
        let first = match outcomes.next() {
            Some(SparseSolveOutcome::Solved(x)) => x,
            Some(SparseSolveOutcome::Inconsistent) => {
                st.inconsistent = true;
                return;
            }
            _ => return self.failed(st, rows, deficit),
        };
        if self.kernel_probe {
            if !self.kernel_probe_passes(st, &opts, second_seed) {
                // A failed probe solve, or `y ≠ r`: a kernel element
                // (deficit ≥ 1) or, rarely, a Krylov failure.
                return self.failed(st, rows, deficit.max(1));
            }
        } else {
            let second = match outcomes.next() {
                Some(SparseSolveOutcome::Solved(x)) => x,
                _ => return self.failed(st, rows, deficit),
            };
            if first != second {
                // Two solutions differ by a kernel element: deficit ≥ 1.
                return self.failed(st, rows, deficit.max(1));
            }
        }
        st.stats.solved_rows = Some(rows);
        let modulus = BigUint::from(self.modulus);
        st.solution = Some(
            first
                .iter()
                .map(|v| (v % &modulus).to_u64_digits().first().copied().unwrap_or(0))
                .collect(),
        );
        st.dependent += (rows - self.cols) as u64;
    }

    /// The kernel probe (see the type's documentation): solve
    /// `A·y = A·r` for a pseudo-random `r` under `seed` and report
    /// whether `y = r`, i.e. whether no kernel element showed.  Forming
    /// `A·r` (one per non-zero) and the solve are charged to `row_ops`,
    /// the solve to `attempts`.
    fn kernel_probe_passes(
        &self,
        st: &mut SparseCadoState,
        opts: &SparseSolveOptions,
        seed: u64,
    ) -> bool {
        use rand::{rngs::StdRng, Rng, SeedableRng};
        let mut rng = StdRng::seed_from_u64(seed ^ 0x4b45_524e_454c_5052);
        let r: Vec<BigUint> = (0..self.cols)
            .map(|_| BigUint::from(rng.gen_range(0..self.modulus)))
            .collect();
        let probe = st.rows.with_rhs_at(&r);
        st.row_ops += st.nnz;
        let solves = probe.solve_seeds(self.cols, &SparseSolveOptions { seed, ..*opts }, &[seed]);
        st.attempts += solves.len() as u64;
        st.row_ops += solves.iter().map(|(_, rep)| rep.row_ops).sum::<u64>();
        matches!(solves.first(), Some((SparseSolveOutcome::Solved(y), _)) if *y == r)
    }

    /// Record an attempt at `rows` that did not answer, whose filter
    /// bounds the rank deficit below by `deficit`, and set the next one.
    fn failed(&self, st: &mut SparseCadoState, rows: usize, deficit: usize) {
        st.stats.failed_points += 1;
        st.stats.last_failed_rows = Some(rows);
        match self.schedule {
            AttemptSchedule::Fixed => {}
            AttemptSchedule::Geometric { growth, .. } => {
                st.next_attempt = rows + st.stride;
                st.stride = ((st.stride as f64 * growth).ceil() as usize).max(st.stride);
            }
            AttemptSchedule::Predicted { margin } => {
                st.next_attempt = rows + (deficit + margin).max(1);
            }
        }
    }
}

impl RelationSolver for SparseCado {
    fn add_row(&mut self, dense: Vec<u64>, rhs: u64) -> RowStatus {
        let m = self.modulus;
        debug_assert_eq!(dense.len(), self.cols);
        let st = self.state.get_mut();
        if std::mem::take(&mut st.inconsistent) {
            return RowStatus::Inconsistent;
        }
        let entries: Vec<(u32, BigUint)> = dense
            .iter()
            .enumerate()
            .filter(|(_, &v)| !v.is_multiple_of(m))
            .map(|(c, &v)| (c as u32, BigUint::from(v % m)))
            .collect();
        st.row_ops += entries.len() as u64;
        if entries.is_empty() {
            if rhs.is_multiple_of(m) {
                st.dependent += 1;
                return RowStatus::Dependent;
            }
            return RowStatus::Inconsistent;
        }
        if let Some(x) = &st.solution {
            // Past full rank every row is a combination of the others:
            // check it against the solution instead of storing it.
            let lhs = entries.iter().fold(0u64, |acc, (c, v)| {
                let v = v.to_u64_digits()[0];
                ((acc as u128 + v as u128 * x[*c as usize] as u128) % m as u128) as u64
            });
            st.row_ops += entries.len() as u64;
            if lhs == rhs % m {
                st.dependent += 1;
                return RowStatus::Dependent;
            }
            return RowStatus::Inconsistent;
        }
        for (c, _) in &entries {
            let c = *c as usize;
            if !st.covered[c] {
                st.covered[c] = true;
                st.uncovered -= 1;
            }
        }
        if let Some(gate) = st.gate.as_mut() {
            let cols: Vec<u32> = entries.iter().map(|(c, _)| *c).collect();
            let before = gate.visits;
            gate.add_row(&cols);
            let v = gate.visits - before;
            st.gate_visits += v;
            st.row_ops += v;
        }
        st.nnz += entries.len() as u64;
        st.rows.push_entries(&entries, &BigUint::from(rhs % m));
        RowStatus::Independent
    }

    fn pinned(&self, col: usize) -> Option<u64> {
        let mut st = self.state.borrow_mut();
        self.try_solve(&mut st);
        st.solution.as_ref().map(|x| x[col])
    }

    fn rank(&self) -> usize {
        let st = self.state.borrow();
        if st.solution.is_some() {
            self.cols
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

    fn work_counters(&self) -> std::collections::BTreeMap<String, u64> {
        let st = self.state.borrow();
        let mut out = std::collections::BTreeMap::new();
        // Only the gated arms emit counters, so every existing arm's
        // records are byte-identical to before.
        if st.gate.is_some() {
            out.insert("sparse_solve_attempts".into(), st.attempts);
            out.insert("sparse_gate_visits".into(), st.gate_visits);
        }
        // Likewise only a named schedule reports what it did.
        if self.schedule_named {
            out.insert("sparse_attempt_points".into(), st.stats.attempt_points);
            out.insert(
                "sparse_failed_attempt_points".into(),
                st.stats.failed_points,
            );
            if let Some(o) = st.stats.overshoot_bound(self.cols) {
                out.insert("sparse_overshoot_rows_bound".into(), o as u64);
            }
        }
        out
    }
}

/// Sentinel for "no pivot at this column" in [`IncrementalEchelon`].
const NO_ROW: u32 = u32::MAX;

/// One pivot row of [`IncrementalEchelon`]: the pivot is 1 and every
/// column left of it is 0, so only the non-zeros to its right are kept.
struct EchelonRow {
    /// `(column, value)` pairs, interleaved so one pass streams one array.
    ents: Box<[(u32, u64)]>,
    rhs: u64,
}

/// **`incremental-gauss-echelon`**: forward elimination only.
///
/// A new row is reduced against the pivots in increasing column order
/// (a pivot's entries lie right of its column, so one left-to-right
/// scan of the new row visits every column a reduction can fill); the
/// first non-zero at a column with no pivot becomes the new pivot, which
/// is the column `IncrementalGauss` picks too (the leftmost non-zero of
/// the fully reduced row: the two reduced rows differ by a row of the
/// span whose leading column is a pivot, hence not the leading column of
/// either).  Nothing is eliminated from existing rows.
///
/// The target column `d` is the last one, so no pivot row has an entry
/// right of `d`.  A pivot at `d` is therefore a row `c·e_d`, and `e_d`
/// is in the row space exactly when `d` is a pivot column (any vector
/// of the span with leading column `d` is `c·e_d`, and the leading
/// columns of the span are the pivot columns whatever echelon form is
/// kept).  So `pinned(d)` is the O(1) test "pivot at `d`" and the
/// logarithm is its right-hand side, the same pins, rank, dependents,
/// inconsistencies and answer as `IncrementalGauss` row for row.
///
/// `x − f·y mod m` uses Shoup's precomputed multiplier (`FixedMul`),
/// set up once per pivot row applied (one division, amortised over its
/// non-zeros).  `row_ops` counts, as `IncrementalGauss` does, one per
/// non-zero entry of each pivot row applied (its pivot entry included,
/// though this kernel cancels it structurally, a conservative
/// over-count of at most one per application), plus one for the
/// right-hand side, and the same for the normalisation of a new pivot.
pub struct IncrementalEchelon {
    modulus: u64,
    cols: usize,
    rows: Vec<EchelonRow>,
    row_of_pivot: Vec<u32>,
    pub row_ops: u64,
    pub dependent: u64,
    pub inconsistent: u64,
    /// Entries of the arriving row read outside a multiply-subtract.
    pub entries_scanned: u64,
    pub pivot_inversions: u64,
}

impl IncrementalEchelon {
    pub fn new(cols: usize, modulus: u64) -> Self {
        assert!(cols < NO_ROW as usize);
        Self {
            modulus,
            cols,
            rows: Vec::new(),
            row_of_pivot: vec![NO_ROW; cols],
            row_ops: 0,
            dependent: 0,
            inconsistent: 0,
            entries_scanned: 0,
            pivot_inversions: 0,
        }
    }
}

impl RelationSolver for IncrementalEchelon {
    fn add_row(&mut self, mut row: Vec<u64>, mut rhs: u64) -> RowStatus {
        let m = self.modulus;
        debug_assert_eq!(row.len(), self.cols);
        let mut new_pivot = None;
        // One scan entry per column visited, zeros included; counted in
        // bulk (`j - from + 1` per non-zero found) instead of per entry.
        let mut j = 0;
        while j < self.cols {
            // Skip zeros; the skipped entries and the one found are scanned.
            let Some(off) = row[j..].iter().position(|&v| v != 0) else {
                self.entries_scanned += (self.cols - j) as u64;
                break;
            };
            let from = j;
            j += off;
            self.entries_scanned += (j - from + 1) as u64;
            let f = row[j];
            let i = self.row_of_pivot[j];
            if i == NO_ROW {
                new_pivot = Some(j);
                break;
            }
            let p = &self.rows[i as usize];
            let fm = FixedMul::new(f, m);
            row[j] = 0;
            for &(c, v) in p.ents.iter() {
                let c = c as usize;
                row[c] = fm.sub_from(row[c], v, m);
            }
            rhs = fm.sub_from(rhs, p.rhs, m);
            self.row_ops += p.ents.len() as u64 + 2;
            j += 1;
        }
        let Some(pc) = new_pivot else {
            if rhs == 0 {
                self.dependent += 1;
                return RowStatus::Dependent;
            }
            self.inconsistent += 1;
            return RowStatus::Inconsistent;
        };
        self.entries_scanned += (self.cols - pc - 1) as u64;
        self.pivot_inversions += 1;
        let inv = FixedMul::new(invmod(row[pc], m).expect("prime modulus"), m);
        let nnz = row[pc + 1..].iter().filter(|&&v| v != 0).count();
        let mut ents = Vec::with_capacity(nnz);
        for (c, &v) in row.iter().enumerate().skip(pc + 1) {
            if v != 0 {
                ents.push((c as u32, inv.mul(v, m)));
            }
        }
        self.row_ops += ents.len() as u64 + 2;
        rhs = inv.mul(rhs, m);
        self.row_of_pivot[pc] = self.rows.len() as u32;
        self.rows.push(EchelonRow {
            ents: ents.into_boxed_slice(),
            rhs,
        });
        RowStatus::Independent
    }

    /// The value of `col` when its pivot row has no entry right of the
    /// pivot (always so for the last column).  Sufficient, not necessary
    /// for other columns: only the target column is asked in a run.
    fn pinned(&self, col: usize) -> Option<u64> {
        let i = self.row_of_pivot[col];
        if i == NO_ROW {
            return None;
        }
        let p = &self.rows[i as usize];
        p.ents.is_empty().then_some(p.rhs)
    }

    fn rank(&self) -> usize {
        self.rows.len()
    }

    fn dependent(&self) -> u64 {
        self.dependent
    }

    fn work(&self) -> (u64, &'static str) {
        (self.row_ops, "row_ops")
    }

    fn work_counters(&self) -> std::collections::BTreeMap<String, u64> {
        let mut out = std::collections::BTreeMap::new();
        out.insert(
            "counted:gauss_column_scans_and_pivot_inversions".to_string(),
            1,
        );
        if self.entries_scanned > 0 {
            out.insert("gauss_entries_scanned".to_string(), self.entries_scanned);
        }
        if self.pivot_inversions > 0 {
            out.insert(
                "pivot_inversion_steps".to_string(),
                self.pivot_inversions * pivot_inversion_steps(self.modulus),
            );
        }
        out
    }
}

/// The matrices the framework knows, by name.
pub const MATRIX_NAMES: &[(&str, &str)] = &[
    (
        "incremental-gauss",
        "dense reduced row echelon maintained as rows arrive, pivot on the leftmost non-zero; one row_op per non-zero multiply-subtract",
    ),
    (
        "incremental-gauss-full-rank",
        "same dense incremental matrix, but collect until every factor-base column and the target column are independent",
    ),
    (
        "incremental-gauss-full-rank-checked",
        "same full-rank matrix, then charge a full-point logarithm check for one representative of every factor-base column",
    ),
    (
        "incremental-gauss-echelon",
        "sparse row echelon, forward elimination only (no back-substitution into stored rows), O(1) target pin by pivot column, Shoup fixed-multiplier inner loop; same pins, rank and log as incremental-gauss, one row_op per non-zero multiply-subtract",
    ),
    (
        "structured-gauss",
        "sparse reduced row echelon maintained as rows arrive, pivot on the lightest column; one row_op per non-zero multiply-subtract, so the two are comparable",
    ),
    (
        "sparse-cado",
        "batch CADO-style filter (clique purge, Markowitz/spanning-tree merge) then block Wiedemann, re-solved as relations arrive; full-rank completion, answer certified by two independently seeded solves; one row_op per entry multiply-subtract",
    ),
    (
        "filter+wiedemann",
        "the sparse-cado configuration under its explicit name: CADO-style filter then block Wiedemann, full-rank completion, two independently seeded solves; one row_op per entry multiply-subtract",
    ),
    (
        "filter+lanczos",
        "CADO-style filter then block Lanczos on the core, re-solved as relations arrive; full-rank completion, answer certified by two independently seeded solves; row_ops as sparse-cado",
    ),
    (
        "wiedemann",
        "no filter (every row kept, surplus rows folded into a square system) then block Wiedemann, re-solved as relations arrive; full-rank completion, answer certified by two independently seeded solves; row_ops as sparse-cado",
    ),
    (
        "lanczos",
        "no filter then block Lanczos, re-solved as relations arrive; full-rank completion, answer certified by two independently seeded solves; row_ops as sparse-cado",
    ),
    (
        "filter+wiedemann+match",
        "filter+wiedemann behind the structural-rank gate: no solve until the incremental maximum row-column matching covers every column; gate edge visits charged in row_ops",
    ),
    (
        "filter+lanczos+match",
        "filter+lanczos behind the structural-rank gate; gate edge visits charged in row_ops",
    ),
    (
        "mixed-peel",
        "structural-rank gate, then the matched square system: two-sided peeling, Markowitz elimination of the 2-core, back-substitution; rank certified by non-zero pivots (one solve), surplus rows checked; full-rank completion; row_ops as sparse-cado plus gate visits and peeling weight updates",
    ),
    (
        "mixed-peel-lazy",
        "mixed-peel with the gate built only after every column is covered, worklist peeling and a bucket-queue Markowitz pivot; every queue, weight and incidence operation charged in row_ops",
    ),
    (
        "mixed-peel+bloom",
        "mixed-peel with a Bloom duplicate screen (10 bits a row, 4 probes) in front of an exact check on arriving rows; hash evaluations and probes charged in row_ops",
    ),
    (
        "left-kernel-2core",
        "iterated hypergraph 2-core singleton peeling (H045 + #94) + online sparse left-kernel first-dependency target pinning (W2); recovers log_G(Q) at the first target-bearing cycle without requiring full factor-base column rank",
    ),
    (
        "functional-wiedemann-2n",
        "2-core non-target singleton peeling + H066 scalar-functional 2N-SpMV Wiedemann on the active square core, with left-kernel fallback when the active core itself is rank-deficient",
    ),
];

/// The deferred sparse solvers answer only at full column rank, so the
/// pipeline runs them under the full-rank completion rule.  A spec's
/// parameters (`sparse-cado:schedule=predicted`) do not change that.
pub fn is_deferred_sparse(name: &str) -> bool {
    let name = name.split_once(':').map_or(name, |(n, _)| n);
    matches!(
        name,
        "sparse-cado"
            | "filter+wiedemann"
            | "filter+lanczos"
            | "wiedemann"
            | "lanczos"
            | "filter+wiedemann+match"
            | "filter+lanczos+match"
            | "mixed-peel"
            | "mixed-peel-lazy"
            | "mixed-peel+bloom"
    )
}

/// Build one by name, for a matrix with `cols` columns over `Z/rZ`.
///
/// The `SparseCado` names (`sparse-cado`, `filter+wiedemann`,
/// `filter+lanczos`, `wiedemann`, `lanczos` and the two `+match` arms)
/// take an [`AttemptSchedule`] as parameters, `name:schedule=…`; no
/// other matrix takes parameters.
pub fn matrix_by_name(
    spec: &str,
    cols: usize,
    modulus: u64,
) -> Result<Box<dyn RelationSolver>, String> {
    if spec.contains(':') {
        let (name, params) = super::stages::Params::parse_spec(spec)?;
        let schedule = AttemptSchedule::from_params(&params, cols)
            .map_err(|e| format!("relation matrix `{spec}`: {e}"))?;
        let core = match name.as_str() {
            "sparse-cado" | "filter+wiedemann" => SparseCado::new(cols, modulus),
            "filter+lanczos" => {
                SparseCado::with_core(cols, modulus, SparseCoreSolver::BlockLanczos, true)
            }
            "wiedemann" => {
                SparseCado::with_core(cols, modulus, SparseCoreSolver::BlockWiedemann, false)
            }
            "lanczos" => {
                SparseCado::with_core(cols, modulus, SparseCoreSolver::BlockLanczos, false)
            }
            "filter+wiedemann+match" => SparseCado::new(cols, modulus).with_match_gate(),
            "filter+lanczos+match" => {
                SparseCado::with_core(cols, modulus, SparseCoreSolver::BlockLanczos, true)
                    .with_match_gate()
            }
            other => {
                return Err(format!(
                    "relation matrix `{other}` takes no parameters (`{spec}`)"
                ))
            }
        };
        return Ok(Box::new(core.with_schedule(schedule)));
    }
    let name = spec;
    match name {
        "incremental-gauss"
        | "incremental-gauss-full-rank"
        | "incremental-gauss-full-rank-checked" => {
            Ok(Box::new(IncrementalGauss::new(cols, modulus)))
        }
        "incremental-gauss-echelon" => Ok(Box::new(IncrementalEchelon::new(cols, modulus))),
        "structured-gauss" => Ok(Box::new(StructuredGauss::new(cols, modulus))),
        "sparse-cado" | "filter+wiedemann" => Ok(Box::new(SparseCado::new(cols, modulus))),
        "filter+lanczos" => Ok(Box::new(SparseCado::with_core(
            cols,
            modulus,
            SparseCoreSolver::BlockLanczos,
            true,
        ))),
        "wiedemann" => Ok(Box::new(SparseCado::with_core(
            cols,
            modulus,
            SparseCoreSolver::BlockWiedemann,
            false,
        ))),
        "lanczos" => Ok(Box::new(SparseCado::with_core(
            cols,
            modulus,
            SparseCoreSolver::BlockLanczos,
            false,
        ))),
        "filter+wiedemann+match" => Ok(Box::new(SparseCado::new(cols, modulus).with_match_gate())),
        "filter+lanczos+match" => Ok(Box::new(
            SparseCado::with_core(cols, modulus, SparseCoreSolver::BlockLanczos, true)
                .with_match_gate(),
        )),
        "mixed-peel" => Ok(Box::new(super::linalg_mixed::MixedPeel::new(cols, modulus))),
        "mixed-peel-lazy" => Ok(Box::new(super::linalg_mixed::MixedPeel::lazy(
            cols, modulus,
        ))),
        "mixed-peel+bloom" => Ok(Box::new(super::linalg_mixed::MixedPeel::with_bloom(
            cols, modulus, 10, 4,
        ))),
        "left-kernel-2core" => Ok(Box::new(LeftKernel2CoreRelationSolver::new(cols, modulus))),
        "functional-wiedemann-2n" => Ok(Box::new(FunctionalWiedemann2NRelationSolver::new(
            cols, modulus,
        ))),
        other => Err(format!(
            "unknown relation matrix `{other}`; known: {}",
            MATRIX_NAMES
                .iter()
                .map(|(n, _)| *n)
                .collect::<Vec<_>>()
                .join(", ")
        )),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::rngs::StdRng;
    use rand::{Rng, SeedableRng};

    /// **Both matrices must pin the same unknown to the same value on
    /// the same rows, at the same moment.**  A second implementation
    /// that agreed on the answer but pinned it a row later would change
    /// every trial count downstream while looking correct.
    #[test]
    fn structured_and_dense_agree_row_by_row() {
        let modulus = 1_000_003u64;
        let cols = 12usize;
        let target = cols - 1;
        let mut rng = StdRng::seed_from_u64(20260922);
        // A planted solution, so every row is consistent and the value
        // pinned can be checked against something.
        let x: Vec<u64> = (0..cols).map(|_| rng.gen_range(0..modulus)).collect();
        let mut dense = IncrementalGauss::new(cols, modulus);
        let mut sparse = StructuredGauss::new(cols, modulus);
        let mut pinned_at = None;
        for row_no in 0..40 {
            // Sparse relation rows: two or three non-zeros plus the target.
            let mut row = vec![0u64; cols];
            for _ in 0..rng.gen_range(2..=3) {
                row[rng.gen_range(0..cols)] = rng.gen_range(1..modulus);
            }
            row[target] = rng.gen_range(1..modulus);
            let rhs = row.iter().zip(&x).fold(0u64, |acc, (&a, &b)| {
                addmod(acc, mulmod(a, b, modulus), modulus)
            });
            let a = dense.add_row(row.clone(), rhs);
            let b = sparse.add_row(row, rhs);
            assert_eq!(
                std::mem::discriminant(&a),
                std::mem::discriminant(&b),
                "row {row_no}: the two matrices classified it differently"
            );
            assert_eq!(
                dense.rank(),
                RelationSolver::rank(&sparse),
                "row {row_no}: rank"
            );
            let pd = dense.pinned(target);
            let ps = sparse.pinned(target);
            assert_eq!(pd, ps, "row {row_no}: pinned value");
            if let Some(v) = ps {
                assert_eq!(v, x[target], "pinned the wrong value");
                pinned_at.get_or_insert(row_no);
            }
        }
        assert!(
            pinned_at.is_some(),
            "forty rows on twelve columns must pin the target"
        );
        // And the structure must have bought something: fewer
        // multiply-subtracts than the dense walk over every column.
        assert!(
            sparse.row_ops < dense.row_ops,
            "structured {} vs dense {} row_ops",
            sparse.row_ops,
            dense.row_ops
        );
    }

    /// An inconsistent row must be reported, not absorbed.
    #[test]
    fn an_inconsistent_row_is_reported() {
        let modulus = 101u64;
        let mut m = StructuredGauss::new(3, modulus);
        assert!(matches!(
            m.add_row(vec![1, 0, 0], 5),
            RowStatus::Independent
        ));
        assert!(matches!(m.add_row(vec![1, 0, 0], 5), RowStatus::Dependent));
        assert!(matches!(
            m.add_row(vec![2, 0, 0], 11),
            RowStatus::Inconsistent
        ));
        assert_eq!(m.pinned(0), Some(5));
    }

    /// The batch solver answers at full rank, with the planted values,
    /// and charges its work in the incremental methods' unit.
    #[test]
    fn sparse_cado_recovers_a_planted_system_at_full_rank() {
        let modulus = 4_611_686_018_427_387_847u64; // a 62-bit prime
        let cols = 300usize;
        let mut rng = StdRng::seed_from_u64(20261015);
        let x: Vec<u64> = (0..cols).map(|_| rng.gen_range(0..modulus)).collect();
        let mut m = SparseCado::new(cols, modulus);
        let mut rows = 0;
        while m.pinned(cols - 1).is_none() {
            assert!(rows < 3 * cols, "no solution after {rows} rows");
            let mut row = vec![0u64; cols];
            for _ in 0..3 {
                row[rng.gen_range(0..cols)] = rng.gen_range(1..modulus);
            }
            let rhs = row.iter().zip(&x).fold(0u64, |acc, (&a, &b)| {
                addmod(acc, mulmod(a, b, modulus), modulus)
            });
            assert!(!matches!(m.add_row(row, rhs), RowStatus::Inconsistent));
            rows += 1;
        }
        assert!(rows >= cols);
        assert_eq!(RelationSolver::rank(&m), cols);
        for (c, &v) in x.iter().enumerate() {
            assert_eq!(m.pinned(c), Some(v), "column {c}");
        }
        assert!(m.attempts() >= 2, "accepted without the second solve");
        let (work, unit) = m.work();
        assert_eq!(unit, "row_ops");
        assert!(work > 0);
        // A wrong row after the answer is reported, a right one is not.
        let mut row = vec![0u64; cols];
        row[0] = 1;
        assert!(matches!(m.add_row(row.clone(), x[0]), RowStatus::Dependent));
        assert!(matches!(
            m.add_row(row, addmod(x[0], 1, modulus)),
            RowStatus::Inconsistent
        ));
    }

    const DEFERRED: &[&str] = &[
        "sparse-cado",
        "filter+wiedemann",
        "filter+lanczos",
        "wiedemann",
        "lanczos",
    ];

    /// Random sparse rows (three non-zeros) of a planted system.
    fn planted_rows(
        rng: &mut StdRng,
        cols: usize,
        count: usize,
        modulus: u64,
        x: &[u64],
    ) -> Vec<(Vec<u64>, u64)> {
        (0..count)
            .map(|_| {
                let mut row = vec![0u64; cols];
                for _ in 0..3 {
                    row[rng.gen_range(0..cols)] = rng.gen_range(1..modulus);
                }
                let rhs = row.iter().zip(x).fold(0u64, |acc, (&a, &b)| {
                    addmod(acc, mulmod(a, b, modulus), modulus)
                });
                (row, rhs)
            })
            .collect()
    }

    /// Every deferred solver, on random sparse systems over several
    /// word-sized primes, returns a solution that satisfies every row
    /// (checked by substitution) and that `structured-gauss`, fed the same
    /// rows, pins to the same values; the work is reported in `row_ops`
    /// and is the same on a rerun (nothing charged twice or at random).
    #[test]
    fn deferred_sparse_solvers_agree_with_structured_gauss() {
        for (k, &modulus) in [1_000_003u64, 4_294_967_291, (1u64 << 61) - 1]
            .iter()
            .enumerate()
        {
            let cols = 90usize;
            let mut rng = StdRng::seed_from_u64(20261018 + k as u64);
            let x: Vec<u64> = (0..cols).map(|_| rng.gen_range(0..modulus)).collect();
            let rows = planted_rows(&mut rng, cols, 3 * cols, modulus, &x);
            let mut reference = StructuredGauss::new(cols, modulus);
            for (row, rhs) in &rows {
                reference.add_row(row.clone(), *rhs);
            }
            assert_eq!(RelationSolver::rank(&reference), cols, "p={modulus}");
            for name in DEFERRED {
                let run = || {
                    let mut m = matrix_by_name(name, cols, modulus).unwrap();
                    let mut fed = 0usize;
                    let mut nnz = 0u64;
                    while m.pinned(cols - 1).is_none() {
                        assert!(fed < rows.len(), "{name} p={modulus}: unsolved");
                        let (row, rhs) = &rows[fed];
                        nnz += row.iter().filter(|&&v| v != 0).count() as u64;
                        assert!(!matches!(
                            m.add_row(row.clone(), *rhs),
                            RowStatus::Inconsistent
                        ));
                        fed += 1;
                    }
                    let sol: Vec<u64> = (0..cols).map(|c| m.pinned(c).unwrap()).collect();
                    (sol, m.work(), nnz, fed)
                };
                let (sol, (work, unit), nnz, fed) = run();
                assert_eq!(unit, "row_ops", "{name}");
                assert!(
                    work > nnz,
                    "{name}: work {work} must exceed the conversion {nnz}"
                );
                for (row, rhs) in &rows[..fed] {
                    let lhs = row.iter().zip(&sol).fold(0u64, |acc, (&a, &b)| {
                        addmod(acc, mulmod(a, b, modulus), modulus)
                    });
                    assert_eq!(lhs, *rhs, "{name} p={modulus}: substitution");
                }
                for c in 0..cols {
                    assert_eq!(
                        reference.pinned(c),
                        Some(sol[c]),
                        "{name} p={modulus} col {c}"
                    );
                }
                assert_eq!(sol, x, "{name} p={modulus}: planted solution");
                let (sol2, (work2, _), _, fed2) = run();
                assert_eq!(
                    (sol2, work2, fed2),
                    (sol, work, fed),
                    "{name}: deterministic"
                );
            }
        }
    }

    /// The paired solve the deferred solvers confirm with filters once:
    /// each outcome is exactly what an independent `solve` under that
    /// seed returns, the first report is identical, and the second
    /// charges the independent solve's work less the filter's.  Checked
    /// on full-rank systems and on rank-deficient ones (rows short of
    /// some columns' worth of information), with each core.
    #[test]
    fn paired_sparse_solve_reuses_the_filter_only() {
        let modulus = 1_000_003u64;
        let cols = 60usize;
        let mut paired_seen = 0;
        for trial in 0..6u64 {
            let mut rng = StdRng::seed_from_u64(0x5EED_0000 + trial);
            let x: Vec<u64> = (0..cols).map(|_| rng.gen_range(0..modulus)).collect();
            // Odd trials leave the system a little short of full rank.
            let count = if trial % 2 == 0 { 2 * cols } else { cols + 2 };
            let rows = planted_rows(&mut rng, cols, count, modulus, &x);
            let mut sparse = SparseRows::for_modulus(&BigUint::from(modulus)).unwrap();
            for (row, rhs) in &rows {
                let entries: Vec<(u32, BigUint)> = row
                    .iter()
                    .enumerate()
                    .filter(|(_, &v)| v != 0)
                    .map(|(c, &v)| (c as u32, BigUint::from(v)))
                    .collect();
                sparse.push_entries(&entries, &BigUint::from(*rhs));
            }
            for core in [
                SparseCoreSolver::BlockWiedemann,
                SparseCoreSolver::BlockLanczos,
            ] {
                for filter in [FilterOptions::cado(), FilterOptions::default()] {
                    let opts = SparseSolveOptions {
                        filter,
                        solver: core,
                        seed: 0x5350_4152_5345_4341,
                        ..SparseSolveOptions::default()
                    };
                    let seeds = [opts.seed, 0x4345_5254_4946_5932 ^ trial];
                    let paired = sparse.solve_seeds(cols, &opts, &seeds);
                    let first = sparse.solve(cols, &opts);
                    assert_eq!(paired[0], first, "trial {trial} {core:?}");
                    let solved = matches!(first.0, SparseSolveOutcome::Solved(_));
                    assert_eq!(paired.len(), if solved { 2 } else { 1 });
                    if !solved {
                        continue;
                    }
                    paired_seen += 1;
                    let second = sparse.solve(
                        cols,
                        &SparseSolveOptions {
                            seed: seeds[1],
                            ..opts
                        },
                    );
                    assert_eq!(paired[1].0, second.0, "trial {trial} {core:?}");
                    assert_eq!(
                        paired[1].1.row_ops + first.1.filter.row_ops,
                        second.1.row_ops,
                        "trial {trial} {core:?}: only the filter is saved"
                    );
                    let mut rest = paired[1].1.clone();
                    rest.row_ops = second.1.row_ops;
                    assert_eq!(rest, second.1, "trial {trial} {core:?}");
                }
            }
        }
        assert!(paired_seen > 0, "no paired solve was exercised");
    }

    /// Above 64 bits the pipeline's `u64` moduli cannot go, but the
    /// solvers the deferred matrices wrap pick their word width from the
    /// modulus: the same four configurations solve a planted system over
    /// 89-, 127- and 255-bit primes, and the solution satisfies every row.
    #[test]
    fn deferred_sparse_configurations_solve_wide_moduli() {
        for bits in [89u32, 127, 255] {
            let modulus = (BigUint::from(1u8) << bits) - 1u8;
            // 2^89-1, 2^127-1 are Mersenne primes; 2^255-1 is composite,
            // so use 2^255-19 for the third.
            let modulus = if bits == 255 {
                (BigUint::from(1u8) << 255usize) - 19u8
            } else {
                modulus
            };
            let cols = 60usize;
            let mut rng = StdRng::seed_from_u64(bits as u64);
            let rand_below = |rng: &mut StdRng| {
                let mut bytes = vec![0u8; (bits as usize) / 8 + 8];
                rng.fill(&mut bytes[..]);
                BigUint::from_bytes_le(&bytes) % &modulus
            };
            let x: Vec<BigUint> = (0..cols).map(|_| rand_below(&mut rng)).collect();
            let mut raw: Vec<(Vec<(u32, BigUint)>, BigUint)> = Vec::new();
            for _ in 0..3 * cols {
                let mut e: Vec<(u32, BigUint)> = Vec::new();
                for _ in 0..3 {
                    let c = rng.gen_range(0..cols) as u32;
                    if e.iter().all(|(d, _)| *d != c) {
                        let mut v = rand_below(&mut rng);
                        if v == BigUint::from(0u8) {
                            v = BigUint::from(1u8);
                        }
                        e.push((c, v));
                    }
                }
                let rhs = e.iter().fold(BigUint::from(0u8), |a, (c, v)| {
                    (a + v * &x[*c as usize]) % &modulus
                });
                raw.push((e, rhs));
            }
            for (core, filtered) in [
                (SparseCoreSolver::BlockWiedemann, true),
                (SparseCoreSolver::BlockLanczos, true),
                (SparseCoreSolver::BlockWiedemann, false),
                (SparseCoreSolver::BlockLanczos, false),
            ] {
                // The options a deferred matrix hands the solver (private
                // fields, read here so the test uses the same ones).
                let probe = SparseCado::with_core(cols, 101, core, filtered);
                let opts = SparseSolveOptions {
                    filter: probe.filter,
                    solver: probe.core,
                    ..SparseSolveOptions::default()
                };
                let mut sr = SparseRows::for_modulus(&modulus).expect("supported width");
                for (e, rhs) in &raw {
                    sr.push_entries(e, rhs);
                }
                let (outcome, report) = sr.solve(cols, &opts);
                let SparseSolveOutcome::Solved(sol) = outcome else {
                    panic!("{bits} bits {core:?} filtered={filtered}: not solved");
                };
                assert!(report.row_ops > 0);
                for (e, rhs) in &raw {
                    let lhs = e.iter().fold(BigUint::from(0u8), |a, (c, v)| {
                        (a + v * &sol[*c as usize]) % &modulus
                    });
                    assert_eq!(&lhs, rhs, "{bits} bits {core:?} filtered={filtered}");
                }
                assert_eq!(sol, x, "{bits} bits {core:?} filtered={filtered}");
            }
        }
    }

    /// `incremental-gauss-echelon` is statuswise identical to
    /// `incremental-gauss`: row by row the same `RowStatus`, the same pin
    /// of the last column (at the same row, with the same value), the
    /// same rank and dependent count, over 1200 random sparse systems
    /// (2-3 non-zeros among the factor-base columns plus a target-column
    /// entry; some with a corrupted right-hand side to force
    /// inconsistencies), several sizes and moduli.
    #[test]
    fn echelon_matches_incremental_gauss_row_for_row() {
        let moduli = [101u64, 1_000_003, 4_294_967_291, (1u64 << 61) - 1];
        let mut systems = 0;
        let mut pinned_systems = 0;
        for seed in 0..1200u64 {
            let mut rng = StdRng::seed_from_u64(0xec4e1011 ^ seed);
            let modulus = moduli[(seed % 4) as usize];
            let fb = [3usize, 6, 12, 25, 40][(seed / 4 % 5) as usize];
            let cols = fb + 1;
            let x: Vec<u64> = (0..cols).map(|_| rng.gen_range(0..modulus)).collect();
            let mut a = IncrementalGauss::new(cols, modulus);
            let mut b = IncrementalEchelon::new(cols, modulus);
            for step in 0..6 * cols {
                let mut row = vec![0u64; cols];
                for _ in 0..rng.gen_range(2..=3) {
                    row[rng.gen_range(0..fb)] = rng.gen_range(1..modulus);
                }
                row[fb] = rng.gen_range(1..modulus);
                let mut rhs = row.iter().zip(&x).fold(0u64, |acc, (&p, &q)| {
                    addmod(acc, mulmod(p, q, modulus), modulus)
                });
                if seed % 7 == 0 && step % 11 == 5 {
                    rhs = addmod(rhs, 1, modulus);
                }
                let sa = RelationSolver::add_row(&mut a, row.clone(), rhs);
                let sb = RelationSolver::add_row(&mut b, row, rhs);
                assert_eq!(sa, sb, "seed {seed} step {step}: status");
                assert_eq!(
                    RelationSolver::pinned(&a, fb),
                    RelationSolver::pinned(&b, fb),
                    "seed {seed} step {step}: pin"
                );
                assert_eq!(RelationSolver::rank(&a), RelationSolver::rank(&b));
                if sa == RowStatus::Inconsistent {
                    break;
                }
            }
            assert_eq!(RelationSolver::dependent(&a), RelationSolver::dependent(&b));
            if let Some(v) = RelationSolver::pinned(&b, fb) {
                pinned_systems += 1;
                if seed % 7 != 0 {
                    assert_eq!(v, x[fb], "seed {seed}: planted log");
                }
            }
            systems += 1;
        }
        assert_eq!(systems, 1200);
        assert!(pinned_systems > 400, "{pinned_systems} pinned");
    }

    /// Reference copy of the pre-optimisation `IncrementalEchelon::add_row`
    /// (per-entry scan counting, split column/value vectors): every native
    /// counter, the status and the pins of the production kernel must equal it.
    struct RefEchelon {
        m: u64,
        cols: usize,
        rows: Vec<(Vec<u32>, Vec<u64>, u64)>,
        pivot: Vec<Option<usize>>,
        row_ops: u64,
        scanned: u64,
        inversions: u64,
    }

    impl RefEchelon {
        fn add(&mut self, mut row: Vec<u64>, mut rhs: u64) -> RowStatus {
            let m = self.m;
            let mut np = None;
            for j in 0..self.cols {
                self.scanned += 1;
                let f = row[j];
                if f == 0 {
                    continue;
                }
                let Some(i) = self.pivot[j] else {
                    np = Some(j);
                    break;
                };
                row[j] = 0;
                let (pc, pv, pr) = self.rows[i].clone();
                for (&c, &v) in pc.iter().zip(&pv) {
                    let c = c as usize;
                    row[c] = submod(row[c], mulmod(f, v, m), m);
                }
                rhs = submod(rhs, mulmod(f, pr, m), m);
                self.row_ops += pc.len() as u64 + 2;
            }
            let Some(pc) = np else {
                return if rhs == 0 {
                    RowStatus::Dependent
                } else {
                    RowStatus::Inconsistent
                };
            };
            self.scanned += (self.cols - pc - 1) as u64;
            self.inversions += 1;
            let inv = invmod(row[pc], m).unwrap();
            let (mut cs, mut vs) = (vec![], vec![]);
            for (c, &v) in row.iter().enumerate().skip(pc + 1) {
                if v != 0 {
                    cs.push(c as u32);
                    vs.push(mulmod(inv, v, m));
                }
            }
            self.row_ops += cs.len() as u64 + 2;
            rhs = mulmod(inv, rhs, m);
            self.pivot[pc] = Some(self.rows.len());
            self.rows.push((cs, vs, rhs));
            RowStatus::Independent
        }
    }

    /// The native counters (`row_ops`, `entries_scanned`, `pivot_inversions`),
    /// statuses and pins of `IncrementalEchelon` equal the reference
    /// implementation's, row for row, so a counting change fails here.
    #[test]
    fn echelon_counters_equal_reference_kernel() {
        for (seed, &modulus) in [101u64, 1_000_003, 4_294_967_291, (1u64 << 61) - 1]
            .iter()
            .enumerate()
        {
            for cols in [5usize, 17, 41, 90] {
                let mut rng = StdRng::seed_from_u64(0xc0de ^ (seed * 1000 + cols) as u64);
                let mut a = IncrementalEchelon::new(cols, modulus);
                let mut r = RefEchelon {
                    m: modulus,
                    cols,
                    rows: vec![],
                    pivot: vec![None; cols],
                    row_ops: 0,
                    scanned: 0,
                    inversions: 0,
                };
                for step in 0..5 * cols {
                    let mut row = vec![0u64; cols];
                    for _ in 0..rng.gen_range(1..=4) {
                        row[rng.gen_range(0..cols)] = rng.gen_range(1..modulus);
                    }
                    let rhs = rng.gen_range(0..modulus);
                    let sa = RelationSolver::add_row(&mut a, row.clone(), rhs);
                    let sr = r.add(row, rhs);
                    assert_eq!(sa, sr, "m {modulus} cols {cols} step {step}");
                    assert_eq!(a.row_ops, r.row_ops);
                    assert_eq!(a.entries_scanned, r.scanned);
                    assert_eq!(a.pivot_inversions, r.inversions);
                    for c in 0..cols {
                        let want =
                            r.pivot[c].and_then(|i| r.rows[i].0.is_empty().then_some(r.rows[i].2));
                        assert_eq!(RelationSolver::pinned(&a, c), want);
                    }
                }
            }
        }
    }

    /// A deferred solver by its registry name, as the concrete type (so
    /// its schedule statistics can be read).
    fn deferred_named(name: &str, cols: usize, modulus: u64) -> SparseCado {
        match name {
            "sparse-cado" | "filter+wiedemann" => SparseCado::new(cols, modulus),
            "filter+lanczos" => {
                SparseCado::with_core(cols, modulus, SparseCoreSolver::BlockLanczos, true)
            }
            "wiedemann" => {
                SparseCado::with_core(cols, modulus, SparseCoreSolver::BlockWiedemann, false)
            }
            "lanczos" => {
                SparseCado::with_core(cols, modulus, SparseCoreSolver::BlockLanczos, false)
            }
            other => panic!("{other}"),
        }
    }

    /// Relation-shaped planted rows: two or three factor-base non-zeros
    /// (small signed coefficients, as a decomposition gives) plus a
    /// random target-column entry.
    fn ic_like_rows(
        rng: &mut StdRng,
        cols: usize,
        count: usize,
        modulus: u64,
        x: &[u64],
        max_terms: usize,
    ) -> Vec<(Vec<u64>, u64)> {
        let fb = cols - 1;
        (0..count)
            .map(|_| {
                let mut row = vec![0u64; cols];
                for _ in 0..rng.gen_range(2..=max_terms) {
                    let c = rng.gen_range(0..fb);
                    let v = [1u64, 2, modulus - 1, modulus - 2][rng.gen_range(0..4)];
                    row[c] = addmod(row[c], v, modulus);
                }
                row[fb] = rng.gen_range(1..modulus);
                let rhs = row.iter().zip(x).fold(0u64, |acc, (&a, &b)| {
                    addmod(acc, mulmod(a, b, modulus), modulus)
                });
                (row, rhs)
            })
            .collect()
    }

    /// Every column covered by `cols / 2` disjoint pairs first, then
    /// `4·cols` uniform three-term rows: coverage comes long before full
    /// rank, so the schedule, not the coverage gate, decides.
    fn covered_early_rows(
        rng: &mut StdRng,
        cols: usize,
        modulus: u64,
        x: &[u64],
    ) -> Vec<(Vec<u64>, u64)> {
        let mut rows: Vec<(Vec<u64>, u64)> = (0..cols / 2)
            .map(|i| {
                let mut row = vec![0u64; cols];
                row[2 * i] = rng.gen_range(1..modulus);
                row[(2 * i + 1) % cols] = rng.gen_range(1..modulus);
                let rhs = row.iter().zip(x).fold(0u64, |acc, (&a, &b)| {
                    addmod(acc, mulmod(a, b, modulus), modulus)
                });
                (row, rhs)
            })
            .collect();
        rows.extend(planted_rows(rng, cols, 4 * cols, modulus, x));
        rows
    }

    /// **Regression: unfiltered `lanczos` below full rank.**  On the
    /// covered-early systems, retried after every row
    /// (`predicted, margin = 0`), the arm never answers before the
    /// full-rank point `structured-gauss` finds, and answers the planted
    /// solution.  The defect it guards against is shown on the same
    /// rows: some row count below full rank where two independently
    /// seeded unfiltered Lanczos solves return the same wrong solution,
    /// which the former two-seed check accepted; the kernel probe
    /// rejects it.
    #[test]
    fn lanczos_waits_for_full_rank_on_covered_early_systems() {
        let modulus = 1_000_003u64;
        let mut fooled = 0;
        for (cols, seed) in [(96usize, 0u64), (96, 1), (192, 0), (192, 1), (192, 2)] {
            let mut rng = StdRng::seed_from_u64(0x5c4e_d000 ^ (seed * 7919 + cols as u64));
            let x: Vec<u64> = (0..cols).map(|_| rng.gen_range(0..modulus)).collect();
            let rows = covered_early_rows(&mut rng, cols, modulus, &x);
            let mut reference = StructuredGauss::new(cols, modulus);
            let full_rank_at = rows
                .iter()
                .position(|(row, rhs)| {
                    reference.add_row(row.clone(), *rhs);
                    RelationSolver::rank(&reference) == cols
                })
                .expect("the stream reaches full rank")
                + 1;
            let mut m = deferred_named("lanczos", cols, modulus)
                .with_schedule(AttemptSchedule::Predicted { margin: 0 });
            let mut fed = 0usize;
            while m.pinned(cols - 1).is_none() {
                assert!(fed < rows.len(), "{cols} {seed}: unsolved");
                let (row, rhs) = &rows[fed];
                assert!(!matches!(
                    m.add_row(row.clone(), *rhs),
                    RowStatus::Inconsistent
                ));
                fed += 1;
            }
            assert!(
                fed >= full_rank_at,
                "{cols} {seed}: answered at {fed} rows, full rank at {full_rank_at}"
            );
            let sol: Vec<u64> = (0..cols).map(|c| m.pinned(c).unwrap()).collect();
            assert_eq!(sol, x, "{cols} {seed}: planted solution");
            assert_eq!(RelationSolver::rank(&m), cols);
            // The former acceptance rule on the same rows, below full rank.
            let probe = SparseCado::with_core(cols, modulus, SparseCoreSolver::BlockLanczos, false);
            let opts = SparseSolveOptions {
                filter: probe.filter,
                solver: probe.core,
                seed: 0x5350_4152_5345_4341,
                ..SparseSolveOptions::default()
            };
            let mut buffered = SparseRows::for_modulus(&BigUint::from(modulus)).unwrap();
            for (n, (row, rhs)) in rows[..full_rank_at - 1].iter().enumerate() {
                let entries: Vec<(u32, BigUint)> = row
                    .iter()
                    .enumerate()
                    .filter(|(_, &v)| v != 0)
                    .map(|(c, &v)| (c as u32, BigUint::from(v)))
                    .collect();
                buffered.push_entries(&entries, &BigUint::from(*rhs));
                if n + 1 < cols {
                    continue;
                }
                let solves = buffered.solve_seeds(
                    cols,
                    &opts,
                    &[opts.seed, 0x4345_5254_4946_5932 ^ (n + 1) as u64],
                );
                if let [(SparseSolveOutcome::Solved(a), _), (SparseSolveOutcome::Solved(b), _)] =
                    &solves[..]
                {
                    if a == b && a.iter().zip(&x).any(|(v, &w)| *v != BigUint::from(w)) {
                        fooled += 1;
                        break;
                    }
                }
            }
        }
        assert!(
            fooled > 0,
            "no system fooled the two-seed check: the regression is not exercised"
        );
    }

    /// **Attempt schedules of the deferred solvers.**  On planted
    /// systems of two shapes and two sizes, every schedule recovers the
    /// planted solution (the same values as `fixed`); the exact
    /// overshoot (rows read past the full-rank point that a reference
    /// `structured-gauss` finds on the same stream) is at most the
    /// schedule's bound: `max(1, cols / 32)` for `fixed`, `margin` for
    /// `predicted`, and never more than the solver's own reported bound.
    /// Totals per schedule are printed (`--nocapture`).
    #[test]
    fn attempt_schedules_keep_answers_and_bound_overshoot() {
        let modulus = 1_000_003u64;
        let schedules: &[(&str, AttemptSchedule)] = &[
            ("fixed", AttemptSchedule::Fixed),
            (
                "geometric(1,2)",
                AttemptSchedule::Geometric {
                    start: 1,
                    growth: 2.0,
                },
            ),
            ("predicted(0)", AttemptSchedule::Predicted { margin: 0 }),
            ("predicted(1)", AttemptSchedule::Predicted { margin: 1 }),
            ("predicted(2)", AttemptSchedule::Predicted { margin: 2 }),
        ];
        // (shape, name, schedule) -> [systems, points, failed, row_ops, overshoot, max overshoot]
        let mut totals: std::collections::BTreeMap<(String, String, String), [u64; 6]> =
            Default::default();
        for shape in ["uniform3", "ic-like", "pairs", "covered-early"] {
            for cols in [96usize, 192] {
                for seed in 0..3u64 {
                    let mut rng = StdRng::seed_from_u64(0x5c4e_d000 ^ (seed * 7919 + cols as u64));
                    let x: Vec<u64> = (0..cols).map(|_| rng.gen_range(0..modulus)).collect();
                    let rows = match shape {
                        "uniform3" => planted_rows(&mut rng, cols, 4 * cols, modulus, &x),
                        "ic-like" => ic_like_rows(&mut rng, cols, 6 * cols, modulus, &x, 3),
                        "pairs" => ic_like_rows(&mut rng, cols, 8 * cols, modulus, &x, 2),
                        _ => covered_early_rows(&mut rng, cols, modulus, &x),
                    };
                    let mut reference = StructuredGauss::new(cols, modulus);
                    let full_rank_at = rows
                        .iter()
                        .position(|(row, rhs)| {
                            reference.add_row(row.clone(), *rhs);
                            RelationSolver::rank(&reference) == cols
                        })
                        .expect("the stream reaches full rank")
                        + 1;
                    for name in DEFERRED {
                        for (label, schedule) in schedules {
                            let mut m =
                                deferred_named(name, cols, modulus).with_schedule(*schedule);
                            let mut fed = 0usize;
                            while m.pinned(cols - 1).is_none() {
                                assert!(fed < rows.len(), "{name} {label}: unsolved");
                                let (row, rhs) = &rows[fed];
                                assert!(!matches!(
                                    m.add_row(row.clone(), *rhs),
                                    RowStatus::Inconsistent
                                ));
                                fed += 1;
                            }
                            let sol: Vec<u64> = (0..cols).map(|c| m.pinned(c).unwrap()).collect();
                            let stats = m.schedule_stats();
                            assert_eq!(stats.solved_rows, Some(fed));
                            assert_eq!(
                                sol, x,
                                "{shape} {cols} {seed} {name} {label}: wrong answer"
                            );
                            let over = fed.checked_sub(full_rank_at).unwrap_or_else(|| {
                                panic!("{name} {label}: answered below full rank")
                            });
                            assert!(
                                over <= stats.overshoot_bound(cols).unwrap(),
                                "{shape} {cols} {seed} {name} {label}: overshoot {over} \
                                 above the reported bound {stats:?}"
                            );
                            let limit = match schedule {
                                AttemptSchedule::Fixed => (cols / 32).max(1),
                                AttemptSchedule::Predicted { margin } => (*margin).max(1),
                                AttemptSchedule::Geometric { .. } => usize::MAX,
                            };
                            assert!(
                                over <= limit,
                                "{shape} {cols} {seed} {name} {label}: overshoot {over} > {limit}"
                            );
                            let t = totals
                                .entry((shape.to_string(), name.to_string(), label.to_string()))
                                .or_default();
                            t[0] += 1;
                            t[1] += stats.attempt_points;
                            t[2] += stats.failed_points;
                            t[3] += m.work().0;
                            t[4] += over as u64;
                            t[5] = t[5].max(over as u64);
                        }
                    }
                }
            }
        }
        println!("| shape | matrix | schedule | correct | attempt points | failed | row_ops | overshoot rows (sum) | max |");
        for ((shape, name, label), t) in &totals {
            println!(
                "| {shape} | {name} | {label} | {} | {} | {} | {} | {} | {} |",
                t[0], t[1], t[2], t[3], t[4], t[5]
            );
        }
    }

    /// Schedule parameters parse through the registry, are refused when
    /// unknown, out of range or given to a matrix without a schedule, and
    /// keep the full-rank completion rule.
    #[test]
    fn attempt_schedule_parameters_are_validated() {
        for spec in [
            "sparse-cado:schedule=fixed",
            "filter+wiedemann:schedule=predicted",
            "filter+lanczos:schedule=predicted,margin=3",
            "wiedemann:schedule=geometric",
            "lanczos:schedule=geometric,start=2,growth=1.5",
            "filter+wiedemann+match:schedule=predicted,margin=0",
            "filter+lanczos+match:schedule=fixed",
        ] {
            assert!(matrix_by_name(spec, 40, 101).is_ok(), "{spec}");
            assert!(is_deferred_sparse(spec), "{spec}");
        }
        for spec in [
            "sparse-cado:schedule=sometimes",
            "sparse-cado:schedule=fixed,margin=1",
            "sparse-cado:schedule=predicted,growth=2",
            "sparse-cado:schedule=predicted,margin=41",
            "sparse-cado:schedule=predicted,margin=x",
            "sparse-cado:schedule=geometric,growth=0.5",
            "sparse-cado:schedule=geometric,growth=nan",
            "sparse-cado:schedule=geometric,start=0",
            "sparse-cado:stride=4",
            "structured-gauss:schedule=fixed",
            "mixed-peel:schedule=predicted",
            "sparse-cado:schedule=fixed,schedule=fixed",
        ] {
            assert!(matrix_by_name(spec, 40, 101).is_err(), "{spec}");
        }
        // The default is the fixed stride, and naming it changes nothing.
        assert_eq!(SparseCado::new(40, 101).schedule, AttemptSchedule::Fixed);
        assert!(matrix_by_name("sparse-cado", 40, 101)
            .unwrap()
            .work_counters()
            .is_empty());
        let named = matrix_by_name("sparse-cado:schedule=fixed", 40, 101).unwrap();
        assert_eq!(named.work_counters().get("sparse_attempt_points"), Some(&0));
    }

    #[test]
    fn the_registry_resolves_every_matrix_it_advertises() {
        for (name, _) in MATRIX_NAMES {
            assert!(matrix_by_name(name, 4, 101).is_ok(), "{name}");
        }
        assert!(matrix_by_name("block-wiedemann", 4, 101).is_err());
        for (name, _) in MATRIX_NAMES {
            assert_eq!(
                is_deferred_sparse(name),
                matches!(
                    *name,
                    "sparse-cado"
                        | "filter+wiedemann"
                        | "filter+lanczos"
                        | "wiedemann"
                        | "lanczos"
                        | "filter+wiedemann+match"
                        | "filter+lanczos+match"
                        | "mixed-peel"
                        | "mixed-peel-lazy"
                        | "mixed-peel+bloom"
                )
            );
        }
    }
}
