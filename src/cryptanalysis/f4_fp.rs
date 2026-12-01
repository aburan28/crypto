//! Degree-bounded F4 over a small prime field `F_p`.
//!
//! The coordinate thread (`research/notes/index-calculus/RESEARCH_EXOTIC_COORDINATES.md` §12.4, §13.5)
//! ended on systems the repo's Buchberger (`groebner_f4::buchberger`, a
//! textbook Buchberger over `BigUint` field elements) could not finish:
//! three or four unknowns over `F₂₉` or `F₃₁`, equations of total degree
//! 4 to 12 with up to 125 terms.  This module is the tool that row of the
//! table asked for.
//!
//! ## What it is
//!
//! Faugère's F4 with the normal (degree-by-degree) selection strategy and
//! a **degree bound** `D`: critical pairs whose lcm has degree above `D`
//! are never formed, so the result is the degree-`D` truncation of the
//! Gröbner basis — enough to decide consistency and, for a zero-
//! dimensional ideal, to solve, whenever the solving degree is at most
//! `D`.  Each step builds one matrix by symbolic preprocessing (the pair
//! multiples plus one reducer per reducible monomial) and keeps the rows
//! of its reduced echelon form whose leading monomial is new.  The
//! reducers already have distinct leading monomials, so the step reduces
//! each (sparse) pair row by them alone and takes the dense reduced
//! echelon form of only what is left, on the columns no reducer leads —
//! the same rows the whole matrix's echelon form would give, from a much
//! smaller dense block.  Rows run in parallel once a step is large enough
//! to repay the dispatch. Gebauer–Möller criteria B, M and F supplement
//! the product criterion when pruning pairs;
//! polynomials whose leading monomial becomes divisible by a new one are
//! dropped.
//!
//! Solving ([`solve`]) is by substitution: after a basis at degree `D`,
//! a univariate element (when the basis has one) is factored by root
//! finding over `F_p`, each root substituted, and the smaller system run
//! again; without a univariate element every value of the first variable
//! is tried (`p` small).  Each run reports the degree at which the
//! system resolved — the number to compare across coordinate systems —
//! and stops cooperatively at a deadline, so a budget never leaves a
//! thread behind.
//! Root extraction uses closed forms through degree two and a scan-versus-
//! Frobenius cost estimate for higher degrees. [`solve_with_root_mode`]
//! retains explicit scan and algebraic controls for matched comparisons.
#![cfg_attr(test, allow(clippy::field_reassign_with_default))]
//! An opt-in diagnostic policy (`F4_FP_LINEAR_ROOTS=1`, default off) first
//! substitutes a pure univariate linear equation analytically. Other root
//! finding and the final exact input check are unchanged.
//!
//! [`interreduce`] and [`autoreduce`] reduce every element of a set by the
//! others over and over; with at most 16 unknowns and every exponent at most
//! 127 they do it on packed monomials (one `u128` each), and hand whatever
//! does not pack to the exponent-vector code, which gives the same answer.
//! A step too small to repay a hand-off to the thread pool builds its sparse
//! rows on the calling thread; `solve`'s recursion runs many such steps.
//!
//! ## Honest scope
//!
//! Small primes (`p < 2³²`), a few unknowns, degrees in the tens: the
//! residual matrices are dense. Gebauer–Möller pruning is enabled by
//! default (`F4_FP_GM=0` retains the product criterion alone). There are
//! no F5 signatures or sugar selection; this module was written so that
//! the descent systems of the coordinate thread can be timed at `m = 3`.

use std::alloc::Layout;
use std::collections::HashSet;
use std::marker::PhantomData;
use std::num::NonZeroU64;
use std::rc::Rc;
use std::sync::atomic::{AtomicU64, AtomicU8, AtomicUsize, Ordering as AtomicOrdering};
use std::thread::ThreadId;
use std::time::{Duration, Instant};

use rayon::prelude::*;

use super::fx_hash::{FxMap, FxSet};
use super::groebner_f4::cmp_monomial;
pub use super::groebner_f4::Ordering;

/// A polynomial over `F_p`: `(exponent vector, coefficient)` terms with
/// non-zero coefficients, sorted with the leading term first.
pub type Poly = Vec<(Vec<u32>, u64)>;

/// Opt-in, bounded trace storage with independent Buchberger checks on replay.
pub mod reuse;
pub use reuse::{TracePool, TraceStats};

/// Opt-in certified relation/quotient basis construction using this module's
/// polynomial representation. It has its own typed result; it does not invent
/// F4 solving-degree or regularity observations or change the default engine.
pub mod certified;

/// Optional, read-only observations of the regular F4/solve path. Degrees
/// describe this run, never a certified degree of regularity.
#[derive(Clone, Debug, serde::Serialize)]
pub struct F4Progress {
    pub event: &'static str,
    pub variables: usize,
    pub step: usize,
    pub degree: u32,
    pub rows: usize,
    pub columns: usize,
    pub productive_degree: u32,
    pub field_multiplications: u64,
    pub elapsed_ms: f64,
}

thread_local! {
    static OBSERVER: std::cell::RefCell<Option<std::sync::mpsc::Sender<F4Progress>>> = const { std::cell::RefCell::new(None) };
}

/// Observe this thread's F4 calls, including substitution-tree calls. The
/// previous observer is restored on return or unwind; arithmetic is unchanged.
pub fn observe_progress<T>(
    sender: std::sync::mpsc::Sender<F4Progress>,
    f: impl FnOnce() -> T,
) -> T {
    struct Restore(Option<std::sync::mpsc::Sender<F4Progress>>);
    impl Drop for Restore {
        fn drop(&mut self) {
            OBSERVER.with(|slot| {
                slot.replace(self.0.take());
            });
        }
    }
    let previous = OBSERVER.with(|slot| slot.replace(Some(sender)));
    let _restore = Restore(previous);
    f()
}

fn notify_progress(progress: F4Progress) {
    OBSERVER.with(|slot| {
        if let Some(sender) = slot.borrow().as_ref() {
            let _ = sender.send(progress);
        }
    });
}

fn progress_observer_active() -> bool {
    OBSERVER.with(|slot| slot.borrow().is_some())
}

// ── Field arithmetic ───────────────────────────────────────────────

/// Process-wide count of `F_p` multiplications spent in row reduction
/// (reducer applications, pivot normalisation and elimination).  Reports
/// carry the difference over their own run, so nested and parallel runs
/// stay additive; one atomic add per row operation keeps it off the hot
/// loops.
static FIELD_OPS: AtomicU64 = AtomicU64::new(0);

/// Process-wide count of native (non-multiplication) operations the F4 driver
/// does outside row reduction and that no field-multiplication counter prices:
/// leading-monomial divisibility tests (symbolic preprocessing and the staircase
/// checks of the stopping rules) and monomial-table probes of symbolic
/// preprocessing.  A diagnostic for AGENTS.md section 5a; incomplete by design (pair
/// selection, matrix assembly and sorting are not counted), so it is a lower bound.
static NATIVE_OPS: AtomicU64 = AtomicU64::new(0);
/// The share of [`native_ops_total`] spent on staircase / Hilbert-function checks.
static NATIVE_STAIR: AtomicU64 = AtomicU64::new(0);

pub fn native_ops_total() -> u64 {
    NATIVE_OPS.load(AtomicOrdering::Relaxed) + NATIVE_STAIR.load(AtomicOrdering::Relaxed)
}

/// Staircase and Hilbert-function checks only (inside [`native_ops_total`]).
pub fn native_stair_ops_total() -> u64 {
    NATIVE_STAIR.load(AtomicOrdering::Relaxed)
}

#[inline]
fn count_native(n: u64) {
    NATIVE_OPS.fetch_add(n, AtomicOrdering::Relaxed);
    visit_account_charge(VisitAccountingCounter::Comparisons, n);
}

#[inline]
fn count_stair(n: u64) {
    NATIVE_STAIR.fetch_add(n, AtomicOrdering::Relaxed);
    visit_account_charge(VisitAccountingCounter::DivisibilityTests, n);
}

thread_local! {
    /// The same count, on the thread that did the work.
    static FIELD_OPS_THREAD: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
}

/// `F4_FP_THREAD_OPS=1`: [`field_ops_total`] and every report read this
/// thread's count instead of the process-wide one.  For a study that runs
/// several solves side by side, each confined to one thread (a one-thread
/// pool per run), so that no run's count takes in another's.
fn thread_ops_mode() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_FP_THREAD_OPS").as_deref() == Ok("1"))
}

/// Per-step diagnostics of the most recent F4 run on this thread (taken with
/// [`take_run_log`]): they cost nothing in the counted multiplications.
#[derive(Clone, Debug, Default)]
pub struct StepStat {
    pub degree: u32,
    pub pairs: usize,
    /// Pair rows, and all rows of the step's matrix (pairs plus reducers).
    pub rows: usize,
    pub all_rows: usize,
    pub ops: u64,
    pub new_polys: usize,
    pub staircase: usize,
}
#[derive(Clone, Debug, Default)]
pub struct RunLog {
    pub steps: Vec<StepStat>,
    pub dropped_pairs: usize,
    pub violated: bool,
}
thread_local! {
    static RUN_LOG: std::cell::RefCell<RunLog> = std::cell::RefCell::new(RunLog::default());
}
pub fn take_run_log() -> RunLog {
    RUN_LOG.with(|l| std::mem::take(&mut *l.borrow_mut()))
}
/// Degree-`d` monomials in `n` variables divisible by no leading monomial.
fn uncovered_in_degree(lms: &[&[u32]], n: usize, d: u32) -> usize {
    fn rec(
        k: usize,
        left: u32,
        mono: &mut Vec<u32>,
        lms: &[&[u32]],
        cnt: &mut usize,
        tests: &mut u64,
    ) {
        if k + 1 == mono.len() {
            mono[k] = left;
            match lms.iter().position(|l| divides(l, mono)) {
                Some(i) => *tests += i as u64 + 1,
                None => {
                    *tests += lms.len() as u64;
                    *cnt += 1;
                }
            }
            return;
        }
        for e in 0..=left {
            mono[k] = e;
            rec(k + 1, left - e, mono, lms, cnt, tests);
        }
    }
    let mut cnt = 0;
    let mut tests = 0u64;
    let mut mono = vec![0u32; n];
    rec(0, d, &mut mono, lms, &mut cnt, &mut tests);
    count_stair(tests);
    cnt
}

/// The uncovered monomials of each degree (those divisible by no leading monomial
/// of the basis so far), kept up to date as basis elements are appended, for the
/// Hilbert stopping rule.  Coverage only grows: an element is killed (`alive`
/// false) only when a newer leading monomial divides its own, so the union over
/// all basis elements is the union over the alive ones.  The counts equal
/// [`uncovered_in_degree`] on the alive leading monomials (asserted in tests).
/// Work is charged to the native staircase counter: one unit per divisibility
/// test and per monomial generated.
struct StairTracker {
    n: usize,
    done: usize,
    /// Leading monomials by total degree: only those of degree `<= k` can divide a
    /// monomial of degree `k`.
    lms_by_deg: Vec<Vec<Vec<u32>>>,
    /// `u[k]`: uncovered monomials of degree `k`, for `k <= u.len() - 1`.
    u: Vec<Vec<Vec<u32>>>,
}

impl StairTracker {
    fn new(n: usize) -> Self {
        Self {
            n,
            done: 0,
            lms_by_deg: Vec::new(),
            u: vec![vec![vec![0u32; n]]],
        }
    }

    /// Take in the basis elements appended since the last call.
    fn absorb(&mut self, basis: &[Poly]) {
        let mut work = 0u64;
        while self.done < basis.len() {
            let l = basis[self.done][0].0.clone();
            let dl = total_degree(&l) as usize;
            for level in self.u.iter_mut().skip(dl) {
                work += level.len() as u64;
                level.retain(|m| !divides(&l, m));
            }
            if self.lms_by_deg.len() <= dl {
                self.lms_by_deg.resize(dl + 1, Vec::new());
            }
            self.lms_by_deg[dl].push(l);
            self.done += 1;
        }
        count_stair(work);
    }

    /// Build the levels up to degree `k`.
    fn ensure(&mut self, k: u32) {
        let mut work = 0u64;
        while self.u.len() <= k as usize {
            let prev = self.u.last().unwrap();
            let mut next: Vec<Vec<u32>> = Vec::new();
            for m in prev {
                let mx = m.iter().rposition(|&e| e > 0).unwrap_or(0);
                for i in mx..self.n {
                    let mut c = m.clone();
                    c[i] += 1;
                    work += 1;
                    let mut covered = false;
                    for bucket in self.lms_by_deg.iter().take(self.u.len() + 1) {
                        for l in bucket {
                            work += 1;
                            if divides(l, &c) {
                                covered = true;
                                break;
                            }
                        }
                        if covered {
                            break;
                        }
                    }
                    if !covered {
                        next.push(c);
                    }
                }
            }
            self.u.push(next);
        }
        count_stair(work);
    }

    #[allow(unused_variables)]
    fn count(&mut self, basis: &[Poly], alive: &[bool], k: u32) -> usize {
        self.absorb(basis);
        self.ensure(k);
        let c = self.u[k as usize].len();
        #[cfg(test)]
        {
            let lms: Vec<&[u32]> = basis
                .iter()
                .zip(alive)
                .filter(|(_, &a)| a)
                .map(|(f, _)| f[0].0.as_slice())
                .collect();
            assert_eq!(c, uncovered_in_degree(&lms, self.n, k), "tracker vs scan");
        }
        c
    }
}

fn stair_scan() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_STAIR").as_deref() == Ok("scan"))
}

fn field_ops_now() -> u64 {
    // Drain every Rayon pool thread's buffer (and this thread's) before
    // reading the process total — otherwise a worker's unflushed share is
    // missing from the report.
    let _ = rayon::broadcast(|_| flush_field_ops_buf());
    flush_field_ops_buf();
    if thread_ops_mode() {
        FIELD_OPS_THREAD.with(|c| c.get())
    } else {
        FIELD_OPS.load(AtomicOrdering::Relaxed)
    }
}

/// The process-wide row-reduction counter, for callers that run several
/// F4 solves concurrently and want the batch's total as one difference
/// (per-report differences interleave under concurrency).
pub fn field_ops_total() -> u64 {
    field_ops_now()
}

/// Opt-in (counted only while `jv_bitops` counting is on): the share of
/// [`count_ops`] row operations that are pivot normalisations (`x · inv`, a
/// product with no addition).  Every other row operation is a
/// multiply-subtract, so F4's emitted `F_p` additions are
/// `count_ops − norm_ops`.  Off by default: one relaxed load per pivot.
static NORM_OPS: AtomicU64 = AtomicU64::new(0);

/// Process-wide pivot-normalisation row operations (see [`NORM_OPS`]).
pub fn norm_ops_total() -> u64 {
    NORM_OPS.load(AtomicOrdering::Relaxed)
}

#[inline]
fn count_norm(n: usize) {
    record_norm_diagnostics(n);
    if let Ok(n) = u64::try_from(n) {
        // `count_ops` conservatively records a multiply-subtract.  Pivot
        // normalization is multiplication-only and reads one rather than two
        // field elements, so correct those two leaves in the same phase.
        visit_account_uncharge(VisitAccountingCounter::FieldAdditions, n);
        visit_account_uncharge(VisitAccountingCounter::RowReads, n);
    } else {
        visit_account_block(
            "counter_overflow",
            Some("row_operations"),
            "normalization length does not fit u64",
        );
    }
}

#[inline]
fn record_norm_diagnostics(n: usize) {
    if super::jv_bitops::enabled() {
        NORM_OPS.fetch_add(n as u64, AtomicOrdering::Relaxed);
    }
}

#[inline]
fn visit_account_row_operations(n: usize) {
    let Ok(n) = u64::try_from(n) else {
        visit_account_block(
            "counter_overflow",
            Some("row_operations"),
            "row-operation count does not fit u64",
        );
        return;
    };
    let Some(reads) = n.checked_mul(2) else {
        visit_account_block(
            "counter_overflow",
            Some("row_reads"),
            "row-operation read count overflowed",
        );
        return;
    };
    visit_account_with(|accounting| {
        accounting.charge(VisitAccountingCounter::RowOperations, n);
        accounting.charge(VisitAccountingCounter::FieldMultiplications, n);
        accounting.charge(VisitAccountingCounter::FieldAdditions, n);
        accounting.charge(VisitAccountingCounter::RowReads, reads);
        accounting.charge(VisitAccountingCounter::RowWrites, n);
    });
}

#[inline]
fn visit_account_row_structure(n: usize) {
    let Ok(n) = u64::try_from(n) else {
        visit_account_block(
            "counter_overflow",
            Some("row_operations"),
            "row-operation count does not fit u64",
        );
        return;
    };
    let Some(reads) = n.checked_mul(2) else {
        visit_account_block(
            "counter_overflow",
            Some("row_reads"),
            "row-operation read count overflowed",
        );
        return;
    };
    visit_account_with(|accounting| {
        accounting.charge(VisitAccountingCounter::RowOperations, n);
        accounting.charge(VisitAccountingCounter::FieldAdditions, n);
        accounting.charge(VisitAccountingCounter::RowReads, reads);
        accounting.charge(VisitAccountingCounter::RowWrites, n);
    });
}

#[inline]
fn count_words(n: u64) {
    super::jv_bitops::words(n);
    visit_account_charge(VisitAccountingCounter::WordOperations, n);
}

#[inline]
fn count_probes(n: u64, key_words: u64) {
    super::jv_bitops::probes(n, key_words);
    match n.checked_mul(key_words) {
        Some(words) => visit_account_with(|accounting| {
            accounting.charge(VisitAccountingCounter::HashProbes, n);
            accounting.charge(VisitAccountingCounter::WordOperations, words);
        }),
        None => visit_account_block(
            "counter_overflow",
            Some("word_operations"),
            format!("checked probe word product {n} * {key_words} failed"),
        ),
    }
}

thread_local! {
    /// Buffered share of [`FIELD_OPS`] not yet flushed.  Flushing every
    /// `add_lazy` contended the same cache line under multi-thread FL /
    /// deferred; batching keeps the process total exact at report time.
    static FIELD_OPS_BUF: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
}

const FIELD_OPS_BUF_FLUSH: u64 = 1 << 20;

#[inline]
fn flush_field_ops_buf() {
    FIELD_OPS_BUF.with(|b| {
        let v = b.replace(0);
        if v != 0 {
            FIELD_OPS.fetch_add(v, AtomicOrdering::Relaxed);
        }
    });
}

#[inline]
fn count_ops(n: usize) {
    record_row_diagnostics(n);
    visit_account_row_operations(n);
}

#[inline]
fn record_row_diagnostics(n: usize) {
    let n = n as u64;
    FIELD_OPS_THREAD.with(|c| c.set(c.get() + n));
    // Batch the process atomic: every `add_lazy` under multi-thread FL /
    // deferred contended one cache line until #5314; the VisitAccount
    // wide-reducer split later flushed every op again.
    if thread_ops_mode() {
        // Reports read the thread-local only; skip the process atomic.
    } else {
        FIELD_OPS_BUF.with(|b| {
            let v = b.get() + n;
            if v >= FIELD_OPS_BUF_FLUSH {
                FIELD_OPS.fetch_add(v, AtomicOrdering::Relaxed);
                b.set(0);
            } else {
                b.set(v);
            }
        });
    }
    // bitop/v1 (`jv_bitops`, off unless a study turns it on): one row
    // operation is a multiply-subtract
    super::jv_bitops::row_ops(n);
}

/// Exclusive accounting route for matrix and polynomial reducer work.
///
/// Legacy helpers keep their existing aggregate TLS observations. The owned
/// route admits the exact net ledger leaves before represented work and only
/// then permits diagnostics or mutation. Accounted execution is deliberately
/// restricted to the wide-field profile, so owned inversions and products can
/// use the raw Barrett core rather than the global TLS arithmetic wrappers.
#[derive(Clone, Copy)]
struct ReducerMeter<'a> {
    account: VisitHelperAccount<'a>,
}

impl<'a> From<VisitHelperAccount<'a>> for ReducerMeter<'a> {
    fn from(account: VisitHelperAccount<'a>) -> Self {
        Self { account }
    }
}

impl ReducerMeter<'_> {
    fn owned(self) -> bool {
        matches!(self.account, VisitHelperAccount::Owned(_))
    }

    fn control(self) -> Result<(), F4Stop> {
        if self.account.control().stopped() {
            Err(F4Stop::Accounting)
        } else {
            Ok(())
        }
    }

    fn checked_count(self, n: usize, counter: &'static str) -> Result<u64, F4Stop> {
        match u64::try_from(n) {
            Ok(n) => Ok(n),
            Err(_) => {
                if self
                    .account
                    .checked_arithmetic_block(
                        "counter_overflow",
                        Some(counter),
                        "reducer observation does not fit u64",
                    )
                    .stopped()
                {
                    Err(F4Stop::Accounting)
                } else {
                    Ok(u64::MAX)
                }
            }
        }
    }

    fn charge(self, counter: VisitAccountingCounter, amount: u64) -> Result<(), F4Stop> {
        if self.account.charge(counter, amount).stopped() {
            Err(F4Stop::Accounting)
        } else {
            Ok(())
        }
    }

    fn admit_matrix_update(self, operations: usize) -> Result<(), F4Stop> {
        if !self.owned() {
            return Ok(());
        }
        self.control()?;
        let operations = self.checked_count(operations, "row_operations")?;
        let reads = match operations.checked_mul(2) {
            Some(reads) => reads,
            None => {
                if self
                    .account
                    .checked_arithmetic_block(
                        "counter_overflow",
                        Some("row_reads"),
                        "checked reducer read count overflowed",
                    )
                    .stopped()
                {
                    return Err(F4Stop::Accounting);
                }
                u64::MAX
            }
        };
        self.charge(VisitAccountingCounter::RowOperations, operations)?;
        self.charge(VisitAccountingCounter::FieldMultiplications, operations)?;
        self.charge(VisitAccountingCounter::FieldAdditions, operations)?;
        self.charge(VisitAccountingCounter::RowReads, reads)?;
        self.charge(VisitAccountingCounter::RowWrites, operations)
    }

    fn finish_matrix_update(self, operations: usize) {
        if self.owned() {
            record_row_diagnostics(operations);
        } else {
            count_ops(operations);
        }
    }

    fn pivot_inverse(
        self,
        coefficient: u64,
        fp: Barrett,
        operations: usize,
    ) -> Result<u64, F4Stop> {
        if !self.owned() {
            return Ok(invmod(coefficient, fp.p));
        }
        self.control()?;
        self.charge(VisitAccountingCounter::FieldInversions, 1)?;
        let inverse = invmod_barrett_raw(coefficient, fp);
        super::jv_bitops::charge(super::jv_bitops::Kind::FieldInv, 1);

        let operations = self.checked_count(operations, "row_operations")?;
        self.charge(VisitAccountingCounter::RowOperations, operations)?;
        self.charge(VisitAccountingCounter::FieldMultiplications, operations)?;
        self.charge(VisitAccountingCounter::RowReads, operations)?;
        self.charge(VisitAccountingCounter::RowWrites, operations)?;
        Ok(inverse)
    }

    fn finish_pivot(self, operations: usize) {
        if self.owned() {
            record_row_diagnostics(operations);
            record_norm_diagnostics(operations);
        } else {
            count_ops(operations);
            count_norm(operations);
        }
    }

    fn observe_word<T>(self, observe: impl FnOnce() -> T) -> Result<T, F4Stop> {
        debug_assert!(self.owned());
        self.control()?;
        self.charge(VisitAccountingCounter::WordOperations, 1)?;
        let value = observe();
        super::jv_bitops::words(1);
        Ok(value)
    }

    fn admit_polynomial_update(self) -> Result<(), F4Stop> {
        if !self.owned() {
            return Ok(());
        }
        self.control()?;
        self.charge(VisitAccountingCounter::RowOperations, 1)?;
        self.charge(VisitAccountingCounter::FieldMultiplications, 1)?;
        self.charge(VisitAccountingCounter::FieldAdditions, 1)?;
        self.charge(VisitAccountingCounter::RowReads, 2)?;
        self.charge(VisitAccountingCounter::RowWrites, 1)?;
        self.charge(VisitAccountingCounter::HashProbes, 1)?;
        self.charge(VisitAccountingCounter::WordOperations, 2)
    }

    fn finish_polynomial_update(self) {
        if self.owned() {
            super::jv_bitops::row_ops(1);
            super::jv_bitops::probes(1, 2);
        }
    }
}

/// Exclusive accounting route for scalar field arithmetic outside the F4
/// reducer.  The admitted visitor is confined to a wide prime and one owner
/// thread, so owned work can charge its exact field-operation prefix and then
/// use raw Barrett arithmetic without re-entering the TLS accounting shadow.
#[derive(Clone, Copy)]
struct ScalarMeter<'a> {
    account: VisitHelperAccount<'a>,
}

impl<'a> From<VisitHelperAccount<'a>> for ScalarMeter<'a> {
    fn from(account: VisitHelperAccount<'a>) -> Self {
        Self { account }
    }
}

impl ScalarMeter<'_> {
    fn control(self) -> Result<(), F4Stop> {
        if self.account.control().stopped() {
            Err(F4Stop::Accounting)
        } else {
            Ok(())
        }
    }

    fn charge(self, counter: VisitAccountingCounter, amount: u64) -> Result<(), F4Stop> {
        if self.account.charge(counter, amount).stopped() {
            Err(F4Stop::Accounting)
        } else {
            Ok(())
        }
    }

    fn checked_add(
        self,
        left: u64,
        right: u64,
        counter: &'static str,
        detail: &'static str,
    ) -> Result<u64, F4Stop> {
        match left.checked_add(right) {
            Some(sum) => Ok(sum),
            None => {
                if self
                    .account
                    .checked_arithmetic_block("counter_overflow", Some(counter), detail)
                    .stopped()
                {
                    Err(F4Stop::Accounting)
                } else {
                    Ok(u64::MAX)
                }
            }
        }
    }

    fn checked_count(
        self,
        value: usize,
        counter: &'static str,
        detail: &'static str,
    ) -> Result<u64, F4Stop> {
        match u64::try_from(value) {
            Ok(value) => Ok(value),
            Err(_) => {
                if self
                    .account
                    .checked_arithmetic_block("counter_overflow", Some(counter), detail)
                    .stopped()
                {
                    Err(F4Stop::Accounting)
                } else {
                    Ok(u64::MAX)
                }
            }
        }
    }

    fn admit_field_work(
        self,
        multiplications: u64,
        additions: u64,
        inversions: u64,
    ) -> Result<(), F4Stop> {
        self.control()?;
        if multiplications != 0 {
            self.charge(
                VisitAccountingCounter::FieldMultiplications,
                multiplications,
            )?;
        }
        if additions != 0 {
            self.charge(VisitAccountingCounter::FieldAdditions, additions)?;
        }
        if inversions != 0 {
            self.charge(VisitAccountingCounter::FieldInversions, inversions)?;
        }
        Ok(())
    }
}

#[inline]
fn mulmod(a: u64, b: u64, p: u64) -> u64 {
    visit_account_charge(VisitAccountingCounter::FieldMultiplications, 1);
    ((a as u128 * b as u128) % p as u128) as u64
}

fn invmod(a: u64, p: u64) -> u64 {
    super::jv_bitops::charge(super::jv_bitops::Kind::FieldInv, 1);
    visit_account_charge(VisitAccountingCounter::FieldInversions, 1);
    // p prime, a != 0
    if (2..1 << 32).contains(&p) {
        let fp = Barrett::new(p);
        return invmod_barrett_raw(a, fp);
    }
    let mut r = 1u64;
    let mut base = a % p;
    let mut e = p - 2;
    while e > 0 {
        if e & 1 == 1 {
            r = mulmod(r, base, p);
        }
        base = mulmod(base, base, p);
        e >>= 1;
    }
    r
}

/// The Barrett arithmetic core of [`invmod`], without either accounting
/// surface. Token-owned normalization uses it after charging its own
/// inversion observation, so the same work cannot also reach the TLS shadow.
fn invmod_barrett_raw(a: u64, fp: Barrett) -> u64 {
    let mut r = 1u64;
    let mut base = a % fp.p;
    let mut e = fp.p - 2;
    while e > 0 {
        if e & 1 == 1 {
            r = barrett_mul_raw(r, base, fp);
        }
        base = barrett_mul_raw(base, base, fp);
        e >>= 1;
    }
    r
}

#[inline]
fn barrett_mul_raw(a: u64, b: u64, fp: Barrett) -> u64 {
    debug_assert!(a < fp.p && b < fp.p);
    // `fp.p < 2^32`, so the product is strictly below 2^64.
    fp.reduce(a * b)
}

#[inline]
fn barrett_add_raw(a: u64, b: u64, fp: Barrett) -> u64 {
    debug_assert!(a < fp.p && b < fp.p);
    fp.reduce(a + b)
}

/// The square-and-multiply loop of [`powmod`] without accounting hooks.
/// Keep the final squaring on the high bit: [`powmod_muls`] models this exact
/// loop and the legacy helper has the same operation sequence.
fn powmod_barrett_raw(mut base: u64, mut exponent: u64, fp: Barrett) -> u64 {
    let mut result = 1u64;
    base = fp.reduce(base);
    while exponent > 0 {
        if exponent & 1 == 1 {
            result = barrett_mul_raw(result, base, fp);
        }
        base = barrett_mul_raw(base, base, fp);
        exponent >>= 1;
    }
    result
}

/// Reduction modulo a fixed `p < 2³²` by Barrett's method: a precomputed
/// `⌊2⁶⁴/p⌋` turns each remainder in the eliminations into a high
/// multiply and at most one subtraction, instead of a hardware division
/// by a `p` known only at run time.
#[derive(Clone, Copy)]
struct Barrett {
    p: u64,
    m: u64,
}

impl Barrett {
    fn new(p: u64) -> Self {
        assert!(
            (2..1 << 32).contains(&p),
            "f4_fp: the prime must be below 2^32"
        );
        Barrett {
            p,
            m: (u128::from(u64::MAX) + 1).div_euclid(u128::from(p)) as u64,
        }
    }
    /// `x mod p` for any `x < 2⁶⁴`: `q = ⌊x·m/2⁶⁴⌋` undershoots `⌊x/p⌋`
    /// by at most one.
    #[inline(always)]
    fn reduce(self, x: u64) -> u64 {
        let q = ((u128::from(x) * u128::from(self.m)) >> 64) as u64;
        let r = x - q * self.p;
        if r >= self.p {
            r - self.p
        } else {
            r
        }
    }
}

/// Narrow reduction for `p <= 2^16`.  Every elimination update is at most
/// `(p - 1) + (p - 1)^2 = p(p - 1) < 2^32`, so both the matrix and the
/// multiply-add accumulator can stay in 32-bit lanes.
#[derive(Clone, Copy)]
struct Barrett32 {
    p: u32,
    m: u32,
}

impl Barrett32 {
    fn new(p: u64) -> Self {
        assert!((2..=1 << 16).contains(&p));
        Self {
            p: p as u32,
            m: ((1u64 << 32) / p) as u32,
        }
    }

    /// `x mod p` for the bounded product-plus-accumulator above.  The
    /// quotient estimate undershoots by at most one; the mask avoids a
    /// data-dependent branch in the row's inner loop.
    #[inline(always)]
    fn reduce(self, x: u32) -> u32 {
        let q = ((x as u64 * self.m as u64) >> 32) as u32;
        let r = x - q * self.p;
        let less = 0u32.wrapping_sub((r < self.p) as u32);
        r.wrapping_sub(self.p).wrapping_add(less & self.p)
    }
}

// ── Polynomial helpers ─────────────────────────────────────────────

fn total_degree(m: &[u32]) -> u32 {
    m.iter().sum()
}

/// Scale `f` (non-empty, coefficients below `p`) to be monic.
fn scale_monic(f: &mut Poly, p: u64) {
    let inv = invmod(f[0].1, p);
    super::jv_bitops::charge(super::jv_bitops::Kind::FieldMul, f.len() as u64);
    visit_account_charge_usize(VisitAccountingCounter::FieldMultiplications, f.len());
    if (2..1 << 32).contains(&p) {
        let fp = Barrett::new(p);
        for (_, c) in f.iter_mut() {
            *c = fp.reduce(*c * inv);
        }
    } else {
        for (_, c) in f.iter_mut() {
            *c = mulmod(*c, inv, p);
        }
    }
}

/// Token-owned counterpart of [`scale_monic`]. Legacy callers retain the
/// original TLS path; admitted accounted calls charge through their borrowed
/// token and use raw Barrett arithmetic underneath it.
fn scale_monic_routed(f: &mut Poly, p: u64, account: VisitHelperAccount<'_>) -> Result<(), F4Stop> {
    if account.control().stopped() {
        return Err(F4Stop::Accounting);
    }
    if matches!(account, VisitHelperAccount::LegacyTls) {
        scale_monic(f, p);
        return Ok(());
    }

    if account
        .charge(VisitAccountingCounter::FieldInversions, 1)
        .stopped()
    {
        return Err(F4Stop::Accounting);
    }
    super::jv_bitops::charge(super::jv_bitops::Kind::FieldInv, 1);
    // Accounted visitor preflight admits only prime 2 <= p < 2^32. Keeping
    // this constructor here makes a violated internal invariant fail loudly;
    // an invalid/wrong token is rejected above before `p` is inspected.
    let fp = Barrett::new(p);
    let inv = invmod_barrett_raw(f[0].1, fp);

    if account
        .charge_usize(VisitAccountingCounter::FieldMultiplications, f.len())
        .stopped()
    {
        return Err(F4Stop::Accounting);
    }
    let terms = u64::try_from(f.len()).expect("successful accounting conversion");
    super::jv_bitops::charge(super::jv_bitops::Kind::FieldMul, terms);
    for (_, c) in f.iter_mut() {
        *c = barrett_mul_raw(*c, inv, fp);
    }
    Ok(())
}

/// Normalise: merge duplicate monomials, drop zeros, sort leading-first,
/// make monic.
pub fn normalise(terms: &[(Vec<u32>, u64)], p: u64, ord: Ordering) -> Poly {
    normalise_owned(
        terms.iter().filter(|(_, c)| c % p != 0).cloned().collect(),
        p,
        ord,
    )
}

fn normalise_routed(
    terms: &[(Vec<u32>, u64)],
    p: u64,
    ord: Ordering,
    account: VisitHelperAccount<'_>,
) -> Result<Poly, F4Stop> {
    if account.control().stopped() {
        return Err(F4Stop::Accounting);
    }
    if matches!(account, VisitHelperAccount::LegacyTls) {
        return Ok(normalise(terms, p, ord));
    }
    normalise_owned_routed(
        terms.iter().filter(|(_, c)| c % p != 0).cloned().collect(),
        p,
        ord,
        account,
    )
}

/// [`normalise`] of terms the caller has no further use for, so that their
/// exponent vectors are moved, not cloned.  Sorting and merging replace the
/// ordered map the merge used to go through; the terms that come out are
/// the same.
fn normalise_owned(mut out: Poly, p: u64, ord: Ordering) -> Poly {
    out.retain_mut(|(_, c)| {
        *c %= p;
        *c != 0
    });
    // The sort need not keep equal monomials in their order: they are
    // adjacent either way, and merged by a sum that has no order.
    out.sort_unstable_by(|(a, _), (b, _)| cmp_monomial(b, a, ord));
    let mut merges = 0u64;
    let scanned = out.len() as u64;
    out.dedup_by(|later, kept| {
        let same = later.0 == kept.0;
        if same {
            kept.1 = (kept.1 + later.1) % p;
            merges += 1;
        }
        same
    });
    let sort = super::jv_bitops::sort_cost(scanned as usize);
    match sort.checked_add(scanned) {
        Some(words) => count_words(words),
        None => visit_account_block(
            "counter_overflow",
            Some("word_operations"),
            "normalization sort plus scan cost overflowed",
        ),
    }
    visit_account_charge(VisitAccountingCounter::SortComparisons, sort);
    super::jv_bitops::charge(super::jv_bitops::Kind::FieldAdd, merges);
    visit_account_charge(VisitAccountingCounter::FieldAdditions, merges);
    // drop the sums that cancelled
    out.retain(|(_, c)| *c != 0);
    if !out.is_empty() {
        scale_monic(&mut out, p);
    }
    out
}

/// Checked modeled cost of sorting and scanning `terms` normalization terms.
/// The legacy route records a blocker and returns saturated diagnostic values;
/// the owned route fail-closes before the sort begins.
fn normalisation_cost(terms: usize, account: VisitHelperAccount<'_>) -> Result<(u64, u64), F4Stop> {
    let scanned = match u64::try_from(terms) {
        Ok(scanned) => scanned,
        Err(_) => {
            if account
                .checked_arithmetic_block(
                    "counter_overflow",
                    Some("word_operations"),
                    "normalization term population does not fit u64",
                )
                .stopped()
            {
                return Err(F4Stop::Accounting);
            }
            return Ok((u64::MAX, u64::MAX));
        }
    };
    let levels = if terms <= 1 {
        0
    } else {
        u64::from(usize::BITS - (terms - 1).leading_zeros())
    };
    let sort = match scanned.checked_mul(levels) {
        Some(sort) => sort,
        None => {
            if account
                .checked_arithmetic_block(
                    "counter_overflow",
                    Some("sort_comparisons"),
                    format!("checked normalization sort product {scanned} * {levels} failed"),
                )
                .stopped()
            {
                return Err(F4Stop::Accounting);
            }
            u64::MAX
        }
    };
    let words = match sort.checked_add(scanned) {
        Some(words) => words,
        None => {
            if account
                .checked_arithmetic_block(
                    "counter_overflow",
                    Some("word_operations"),
                    format!("checked normalization sort plus scan {sort} + {scanned} failed"),
                )
                .stopped()
            {
                return Err(F4Stop::Accounting);
            }
            u64::MAX
        }
    };
    Ok((sort, words))
}

fn normalise_owned_routed(
    mut out: Poly,
    p: u64,
    ord: Ordering,
    account: VisitHelperAccount<'_>,
) -> Result<Poly, F4Stop> {
    if account.control().stopped() {
        return Err(F4Stop::Accounting);
    }
    if matches!(account, VisitHelperAccount::LegacyTls) {
        return Ok(normalise_owned(out, p, ord));
    }

    out.retain_mut(|(_, c)| {
        *c %= p;
        *c != 0
    });
    let (sort, words) = normalisation_cost(out.len(), account)?;
    if account
        .charge(VisitAccountingCounter::WordOperations, words)
        .stopped()
    {
        return Err(F4Stop::Accounting);
    }
    if account
        .charge(VisitAccountingCounter::SortComparisons, sort)
        .stopped()
    {
        return Err(F4Stop::Accounting);
    }
    super::jv_bitops::words(words);
    out.sort_unstable_by(|(a, _), (b, _)| cmp_monomial(b, a, ord));

    // Compact in place. Each duplicate's field addition is admitted before
    // its coefficient is changed, making an accounting stop a strict prefix.
    let mut kept = 0usize;
    for read in 0..out.len() {
        if kept != 0 && out[kept - 1].0 == out[read].0 {
            if account
                .charge(VisitAccountingCounter::FieldAdditions, 1)
                .stopped()
            {
                return Err(F4Stop::Accounting);
            }
            super::jv_bitops::charge(super::jv_bitops::Kind::FieldAdd, 1);
            let later = out[read].1;
            out[kept - 1].1 = (out[kept - 1].1 + later) % p;
        } else {
            if kept != read {
                out.swap(kept, read);
            }
            kept += 1;
        }
    }
    out.truncate(kept);
    out.retain(|(_, c)| *c != 0);
    if !out.is_empty() {
        scale_monic_routed(&mut out, p, account)?;
    }
    Ok(out)
}

fn divides(a: &[u32], b: &[u32]) -> bool {
    a.iter().zip(b).all(|(x, y)| x <= y)
}

/// Render a polynomial with variable names.
pub fn render(f: &Poly, names: &[String], p: u64) -> String {
    if f.is_empty() {
        return "0".to_string();
    }
    f.iter()
        .map(|(e, c)| {
            let mono: Vec<String> = e
                .iter()
                .enumerate()
                .filter(|(_, &k)| k > 0)
                .map(|(i, &k)| {
                    if k == 1 {
                        names[i].clone()
                    } else {
                        format!("{}^{}", names[i], k)
                    }
                })
                .collect();
            let cs = if *c > p / 2 {
                format!("−{}", p - c)
            } else {
                c.to_string()
            };
            if mono.is_empty() {
                cs
            } else if *c == 1 {
                mono.join("·")
            } else {
                format!("{cs}·{}", mono.join("·"))
            }
        })
        .collect::<Vec<_>>()
        .join(" + ")
}

// ── The algorithm ──────────────────────────────────────────────────

#[derive(Clone, Debug)]
pub struct F4Options {
    pub order: Ordering,
    /// Critical pairs with lcm degree above this are never formed.
    pub max_degree: u32,
    /// Cooperative stop: the run returns `timed_out` once past it.
    pub deadline: Option<Instant>,
    /// Opt-in allocation admission. `None` preserves the existing paths.
    /// Bounded runs use exponent-vector symbolic preprocessing and guarded
    /// polynomial interreduction; see [`F4ResourceLimits`].
    pub resource_limits: Option<F4ResourceLimits>,
    /// Stop once the leading monomials of the basis so far leave at most
    /// this many standard monomials.
    ///
    /// The basis generates a subideal of the input ideal whose quotient then
    /// has at most that dimension. Every solution of the input is therefore
    /// among at most that many points, which can be enumerated and checked
    /// against the input directly. The pairs still pending would only
    /// certify the Gröbner basis, and are left unprocessed.
    ///
    /// Zero-dimensionality alone is not a stopping criterion. Field-like
    /// equations (`y² = …` for every variable) make the leading ideal
    /// zero-dimensional from the start, with an exponentially large
    /// staircase. `None` (the default) never stops early; a stopped run
    /// reports the staircase it stopped at in
    /// `F4Report::staircase_at_stop`.
    pub stop_staircase: Option<usize>,
    /// A `Z/3`-weight per variable.  When set, every step whose rows are
    /// all weight-homogeneous (each row's monomials in one class
    /// `Σ wᵢeᵢ (mod 3)`) reduces the three weight blocks of its matrix
    /// separately: the row spaces are direct summands, so the pivots and
    /// the reduced rows are those of the whole matrix.  A step with a
    /// mixed row falls back to the plain reduction.
    pub weights: Option<Vec<u8>>,
    /// Hilbert-driven stop (opt-in, `Some(chunk)`); see [`F4Options::stopping_by_hilbert`].
    pub stop_hilbert: Option<usize>,
    /// Set by the Hilbert guard once the input is certified: the standard
    /// monomials per degree of the leading-term ideal.
    hilbert_expect: Option<Vec<usize>>,
    /// Process at most this many pairs of the lowest degree per step (the
    /// rest wait, in increasing lcm).  `None`: all of them, one matrix per
    /// degree.  With [`F4Options::stop_staircase`] it lets the staircase
    /// check run between batches of one degree.
    pub max_pairs_per_step: Option<usize>,
    /// Collect per-step diagnostics for explicit research runs. Disabled by default.
    pub capture_run_log: bool,
    /// Compare the final leading-monomial staircase with the semi-regular
    /// Hilbert expectation. Off by default and never priced into solver work.
    /// This does not establish first/last fall degree or degree of regularity.
    pub record_hilbert_diagnostics: bool,
    /// Write the run's state to this file (and resume from it if it already
    /// holds a checkpoint of this very run), at the top of a step once the
    /// given time has passed since the last write.  `None` (the default)
    /// leaves the run untouched.  See [`F4Options::checkpointing`].
    pub checkpoint: Option<(std::path::PathBuf, Duration)>,
    /// Test hook for [`F4Options::checkpointing`]: stop (reported as
    /// `timed_out`) right after writing the checkpoint of the first step
    /// whose number is at least this.
    pub checkpoint_stop_after: Option<usize>,
    /// With [`F4Options::checkpointing`]: also snapshot the dense row reduction
    /// of a step every this often, so a long step is not lost with its host.
    /// See [`F4Options::checkpointing_in_step`].
    pub checkpoint_in_step: Option<Duration>,
    /// Test hook for [`F4Options::checkpointing_in_step`]: stop (reported as
    /// `timed_out`) right after this many in-step snapshots.
    pub checkpoint_stop_in_rref: Option<usize>,
    /// How the recursive visitor ([`solve_visit`] and its variants) finds the
    /// roots of a univariate in a variable with a finite domain (a factor-base
    /// coordinate).  Every mode returns the same roots in the same (domain)
    /// order, so the traversal and the visitor's call sequence do not depend
    /// on it; only the work does.  The default is the domain scan, kept as the
    /// control.  See [`DomainRootMode`].
    pub domain_roots: DomainRootMode,
    /// Batched sibling extraction in the recursive visitor: at a node that
    /// branches over a finite domain, the children are the specialisations
    /// of one parent generating set at each domain value.  With this set,
    /// the parent generators are rewritten once with coefficients that are
    /// univariates in the branch variable, each sibling is specialised by
    /// Horner evaluation, and its system is solved without F4 by triangular
    /// back-substitution (univariate gcd, closed-form roots for degree at
    /// most two, the counted Frobenius root finder otherwise, the shared
    /// domain index); a child with no univariate falls back to the F4 path.
    /// Every candidate is still checked against the original input, so the
    /// solution set is the scan's; the order can differ where a child needs
    /// more than one substitution.  Off by default, and never used with a
    /// trace sink or a trace-reuse pool.
    pub sibling_batch: bool,
    /// Measure exclusive wall-time phases of the recursive visitor. Off by
    /// default; no timing field is then serialized in [`VisitReport`]. This
    /// observes the selected plain, traced, or trace-reuse path without
    /// changing its arithmetic, domains, or stopping policy. Clock reads can
    /// consume a small part of an existing cooperative deadline.
    pub visit_timing: bool,
}

/// Conservative, per-native-call allocation admission, not a process-memory
/// limit. Keep an external address-space limit for allocator overhead, input
/// storage, exponent-vector width and caller-owned traces.
///
/// These limits also apply to recorded/replayed calls. Checkpoint, Hilbert,
/// staircase and run-log modes are refused while limits are enabled: those
/// paths do not yet have allocation admission. The recursive visitor refuses
/// trace pools and sibling batching for the same reason.
#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize)]
pub struct F4ResourceLimits {
    /// Pending and above-degree pairs plus the temporary GM candidates,
    /// before product/chain criteria can discard those candidates.
    pub max_pairs: usize,
    /// Each symbolic support, retained basis term population, reduction
    /// work/output population and cumulative trace monomial population.
    /// Repeated terms in different basis polynomials are counted separately.
    pub max_symbolic_monomials: usize,
    /// Conservative numeric workspace entries. Admission reserves eight
    /// rows-by-columns arrays plus row/column scratch. Recording additionally
    /// reserves two arrays, contributor bitsets and contributor index lists.
    /// This deliberately exceeds the size of the eventual pair-row matrix.
    pub max_matrix_entries: usize,
}

/// The first allocation admission that refused a native call. Such a report
/// is incomplete, even when its returned basis is empty. `observed` saturates
/// at `usize::MAX` on arithmetic overflow, which always refuses admission.
#[derive(Clone, Debug, PartialEq, Eq, serde::Serialize)]
pub struct F4ResourceLimit {
    pub stage: &'static str,
    pub resource: &'static str,
    pub observed: usize,
    pub limit: usize,
    pub overflowed: bool,
}

impl std::fmt::Display for F4ResourceLimit {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{}: {} admission {} exceeds {}{}",
            self.stage,
            self.resource,
            self.observed,
            self.limit,
            if self.overflowed {
                " (count overflow)"
            } else {
                ""
            }
        )
    }
}

impl F4ResourceLimits {
    fn check(
        &self,
        stage: &'static str,
        resource: &'static str,
        observed: Option<usize>,
        limit: usize,
    ) -> Result<(), F4ResourceLimit> {
        if observed.is_some_and(|n| n <= limit) {
            Ok(())
        } else {
            Err(F4ResourceLimit {
                stage,
                resource,
                observed: observed.unwrap_or(usize::MAX),
                limit,
                overflowed: observed.is_none(),
            })
        }
    }

    fn symbolic(&self, stage: &'static str, n: usize) -> Result<(), F4ResourceLimit> {
        self.check(
            stage,
            "symbolic_monomials",
            Some(n),
            self.max_symbolic_monomials,
        )
    }

    fn matrix(
        &self,
        stage: &'static str,
        rows: usize,
        cols: usize,
        recording: bool,
    ) -> Result<(), F4ResourceLimit> {
        let entries = (|| {
            let rectangle = rows.checked_mul(cols)?;
            let mut n = rectangle.checked_mul(8)?;
            n = n.checked_add(cols.checked_mul(4)?)?;
            n = n.checked_add(rows.checked_mul(4)?)?;
            if recording {
                let words = rows / 64 + usize::from(!rows.is_multiple_of(64));
                n = n.checked_add(rectangle.checked_mul(2)?)?;
                n = n.checked_add(rows.checked_mul(words)?)?;
                n = n.checked_add(rows.checked_mul(rows.min(cols))?)?;
                n = n.checked_add(words)?;
            }
            Some(n)
        })();
        self.check(stage, "matrix_entries", entries, self.max_matrix_entries)
    }

    fn symbolic_step(
        &self,
        rows: usize,
        cols: usize,
        recording: bool,
    ) -> Result<(), F4ResourceLimit> {
        self.symbolic("symbolic_rows", rows)?;
        self.symbolic("symbolic_support", cols)?;
        self.matrix("symbolic_workspace", rows, cols.max(1), recording)
    }
}

fn unsupported_resource_option(option: &'static str) -> F4ResourceLimit {
    F4ResourceLimit {
        stage: "options",
        resource: option,
        observed: 1,
        limit: 0,
        overflowed: false,
    }
}

/// Root extraction for a univariate whose variable has a finite domain `D`.
///
/// The roots of `g` in `D` are exactly the `F_p`-roots of `g` that lie in
/// `D`, because the visitor requires `D ⊂ F_p`.  The scan evaluates `g` at
/// every element of `D`: about `|D| · terms · log deg` multiplications for
/// each univariate at each node.  [`DomainRootMode::Frobenius`] instead finds
/// the few rational roots with the counted `gcd(g, x^p − x)` / Cantor–Zassenhaus
/// root finder that unrestricted univariates already use (`O(log p · deg²)`
/// multiplications, independent of `|D|`), then keeps those in `D` through a
/// value → position index built once per traversal and shared by every node,
/// and returns them in domain order.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum DomainRootMode {
    /// Evaluate the univariate at every domain element (the legacy control).
    #[default]
    Scan,
    /// Frobenius root extraction filtered through the domain index.
    Frobenius,
    /// Per univariate, whichever of the two has the smaller estimated
    /// multiplication count ([`domain_scan_cost`] against
    /// [`domain_frobenius_cost`]).
    Auto,
}

/// Multiplications the domain scan spends on one univariate: for each domain
/// element and each term, square-and-multiply `x^e` and one coefficient
/// product.  Exact for the scan below.
pub fn domain_scan_cost(exponents: &[u32], domain_len: usize) -> u64 {
    let per_point: u64 = exponents
        .iter()
        .map(|&e| powmod_muls(u64::from(e)) + 1)
        .sum();
    per_point.saturating_mul(domain_len as u64)
}

/// An estimate of the Frobenius root finder's multiplications for a
/// univariate of degree `degree`: square-and-multiply for `x^p mod g`, each
/// step a schoolbook product and a reduction, plus the gcd.  Used only to
/// choose between the modes in [`DomainRootMode::Auto`]; never reported.
pub fn domain_frobenius_cost(degree: u32, p: u64) -> u64 {
    let n = u64::from(degree) + 1;
    let square = n.saturating_mul(n);
    let step = square.saturating_mul(2);
    powmod_muls(p).saturating_mul(step).saturating_add(square)
}

/// Multiplications of the square-and-multiply loop of [`powmod`] for exponent
/// `e`: one squaring a bit and one product a set bit.
fn powmod_muls(e: u64) -> u64 {
    u64::from(64 - e.leading_zeros()) + u64::from(e.count_ones())
}

impl F4Options {
    pub fn new(order: Ordering, max_degree: u32) -> Self {
        F4Options {
            order,
            max_degree,
            deadline: None,
            resource_limits: None,
            stop_staircase: None,
            weights: None,
            stop_hilbert: None,
            hilbert_expect: None,
            max_pairs_per_step: None,
            capture_run_log: false,
            record_hilbert_diagnostics: false,
            checkpoint: None,
            checkpoint_stop_after: None,
            checkpoint_in_step: None,
            checkpoint_stop_in_rref: None,
            domain_roots: DomainRootMode::Scan,
            sibling_batch: false,
            visit_timing: false,
        }
    }

    /// Enable or disable recursive-visitor wall phases ([`VisitTimings`]).
    /// Native F4 calls outside a visitor are unaffected.
    pub fn with_visit_timing(mut self, on: bool) -> Self {
        self.visit_timing = on;
        self
    }

    /// Turn batched sibling extraction on or off ([`F4Options::sibling_batch`]).
    pub fn with_sibling_batch(mut self, on: bool) -> Self {
        self.sibling_batch = on;
        self
    }

    /// Select the visitor's root extraction for finite-domain variables.
    pub fn with_domain_roots(mut self, mode: DomainRootMode) -> Self {
        self.domain_roots = mode;
        self
    }
    /// Checkpoint the run to `path` and resume from it.
    ///
    /// At the top of a step, when `every` has passed since the last write, the
    /// state that survives a step (basis, liveness flags, pending and
    /// over-the-bound pairs, the step counters, the field operations and the
    /// time spent so far) is written atomically to `path`; the previous file
    /// is kept as `path.prev`.  A later call with the same input and options
    /// that finds a valid checkpoint continues from it: the counted field
    /// operations, the steps and the matrix sizes are those of an
    /// uninterrupted run, and the deadline counts the time already spent.  A
    /// checkpoint of another system is refused.  A step in flight when the
    /// process dies is redone.  The `ms` of the report is the run's total.
    /// Not combined with traces, the Hilbert or staircase stops, or the run
    /// log.
    pub fn checkpointing(mut self, path: std::path::PathBuf, every: Duration) -> Self {
        self.checkpoint = Some((path, every));
        self
    }
    /// Snapshot the dense row reduction inside a step.
    ///
    /// A step's long part is the echelon form of its dense matrix. Once `every`
    /// has passed since the last snapshot, at a column boundary of that
    /// reduction, the loop-top state of the step (written with the checkpoint
    /// file if it is not already there) and the partly reduced matrix with its
    /// pivots and position (`path.rref`) are written. A resumed run re-derives
    /// the step's matrix shape deterministically from the loop-top state,
    /// skips the reducer pass and the finished part of the reduction, and
    /// continues; its counted field operations are those of an uninterrupted
    /// run. Only the wide arithmetic (`p > 2^16`) without weights: elsewhere
    /// nothing extra is written. The snapshot is the size of the dense matrix
    /// (tens of GB for the large steps), so `every` should be long.
    pub fn checkpointing_in_step(mut self, every: Duration) -> Self {
        self.checkpoint_in_step = Some(every);
        self
    }
    /// Block-aware reduction by the given `Z/3`-weights.
    pub fn with_weights(mut self, weights: Vec<u8>) -> Self {
        self.weights = Some(weights);
        self
    }
    pub fn with_budget(mut self, budget: Duration) -> Self {
        self.deadline = Some(Instant::now() + budget);
        self
    }
    /// Record the post-hoc degree-fall diagnostic. See
    /// [`F4Options::record_hilbert_diagnostics`].
    pub fn recording_hilbert_diagnostics(mut self) -> Self {
        self.record_hilbert_diagnostics = true;
        self
    }
    /// See [`F4Options::stop_staircase`].
    pub fn stopping_below(mut self, standard_monomials: usize) -> Self {
        self.stop_staircase = Some(standard_monomials);
        self
    }
    /// Hilbert-driven early stop, sound for square systems whose leading
    /// forms are a regular sequence (checked, with a fallback to the plain
    /// run when it fails).
    ///
    /// When `f_1..f_n` in `n` variables have leading forms `h_i` of degrees
    /// `d_i` forming a regular sequence, `LT(I) = LT((h))` has the standard
    /// monomials of the complete intersection `R/(h)`, with Hilbert series
    /// `prod (1-t^d_i)/(1-t)^n`.  The run then (a) takes at most `chunk`
    /// pairs of the lowest degree per step, in increasing lcm, and (b) drops
    /// every pending pair of degree `<= d` once the leading monomials found
    /// leave exactly the Hilbert function's standard monomials in every
    /// degree `<= d`: each such pair reduces to zero (README, Lemma 2).
    /// The regularity check is an F4 run on the leading forms; its
    /// multiplications, and those of a fallback run, are in `field_ops`.
    /// `F4Report::hilbert` says which path ran.  Not combined with traces.
    pub fn stopping_by_hilbert(mut self, chunk: usize) -> Self {
        self.stop_hilbert = Some(chunk.max(1));
        self
    }
    /// Record the next F4 run's per-step research diagnostics.
    pub fn capturing_run_log(mut self) -> Self {
        self.capture_run_log = true;
        self
    }
}

// ── Checkpoint and resume ──────────────────────────────────────────

/// The time a checkpoint at `path` (or its `.prev`) has already spent, or
/// `None` when there is none.  Only the header is read: the run itself
/// verifies the whole file before it resumes, and reports the time it
/// resumed with in `F4Report::resumed_ms`.
pub fn checkpoint_elapsed(path: &std::path::Path) -> Option<Duration> {
    ckpt::header_elapsed(path)
}

/// On-disk state of a run between two steps; see [`F4Options::checkpointing`].
mod ckpt {
    use super::*;
    use std::fs::File;
    use std::io::{self, BufReader, BufWriter, Read, Write};
    use std::path::{Path, PathBuf};

    const MAGIC: &[u8; 8] = b"F4CKPT01";

    #[inline]
    fn mix(h: u64, v: u64) -> u64 {
        (h ^ v)
            .wrapping_mul(0x9E37_79B9_7F4A_7C15)
            .rotate_left(29)
            .wrapping_add(0x6A09_E667_F3BC_C909)
    }

    /// Writer that folds every value into a running hash.
    struct W<T: Write> {
        w: BufWriter<T>,
        h: u64,
    }
    impl<T: Write> W<T> {
        fn u64(&mut self, v: u64) -> io::Result<()> {
            self.h = mix(self.h, v);
            self.w.write_all(&v.to_le_bytes())
        }
        fn u32(&mut self, v: u32) -> io::Result<()> {
            self.h = mix(self.h, v as u64);
            self.w.write_all(&v.to_le_bytes())
        }
        fn poly(&mut self, f: &Poly) -> io::Result<()> {
            self.u64(f.len() as u64)?;
            for (e, c) in f {
                for &x in e {
                    self.u32(x)?;
                }
                self.u64(*c)?;
            }
            Ok(())
        }
        fn pairs(&mut self, ps: &[Pair]) -> io::Result<()> {
            self.u64(ps.len() as u64)?;
            for pr in ps {
                self.u64(pr.i as u64)?;
                self.u64(pr.j as u64)?;
                for &x in &pr.lcm {
                    self.u32(x)?;
                }
                self.u64(pr.lcm_p as u64)?;
                self.u64((pr.lcm_p >> 64) as u64)?;
                self.u32(pr.degree)?;
            }
            Ok(())
        }
    }

    struct R<T: Read> {
        r: BufReader<T>,
        h: u64,
    }
    impl<T: Read> R<T> {
        fn raw8(&mut self) -> io::Result<u64> {
            let mut b = [0u8; 8];
            self.r.read_exact(&mut b)?;
            Ok(u64::from_le_bytes(b))
        }
        fn u64(&mut self) -> io::Result<u64> {
            let v = self.raw8()?;
            self.h = mix(self.h, v);
            Ok(v)
        }
        fn u32(&mut self) -> io::Result<u32> {
            let mut b = [0u8; 4];
            self.r.read_exact(&mut b)?;
            let v = u32::from_le_bytes(b);
            self.h = mix(self.h, v as u64);
            Ok(v)
        }
        /// A length, bounded so a corrupt file cannot ask for absurd memory.
        fn len(&mut self) -> io::Result<usize> {
            let v = self.u64()?;
            if v > 1 << 40 {
                return Err(io::Error::new(io::ErrorKind::InvalidData, "absurd length"));
            }
            Ok(v as usize)
        }
        fn poly(&mut self, n: usize) -> io::Result<Poly> {
            let len = self.len()?;
            let mut f = Poly::with_capacity(len.min(1 << 20));
            for _ in 0..len {
                let mut e = Vec::with_capacity(n);
                for _ in 0..n {
                    e.push(self.u32()?);
                }
                f.push((e, self.u64()?));
            }
            Ok(f)
        }
        fn pairs(&mut self, n: usize) -> io::Result<Vec<Pair>> {
            let len = self.len()?;
            let mut ps = Vec::with_capacity(len.min(1 << 20));
            for _ in 0..len {
                let i = self.u64()? as usize;
                let j = self.u64()? as usize;
                let mut lcm = Vec::with_capacity(n);
                for _ in 0..n {
                    lcm.push(self.u32()?);
                }
                let lo = self.u64()? as u128;
                let hi = self.u64()? as u128;
                ps.push(Pair {
                    i,
                    j,
                    lcm,
                    lcm_p: lo | hi << 64,
                    degree: self.u32()?,
                });
            }
            Ok(ps)
        }
    }

    pub(super) struct Snap<'a> {
        pub fingerprint: u64,
        pub n_vars: usize,
        pub elapsed: Duration,
        pub field_ops: u64,
        pub basis: &'a [Poly],
        pub alive: &'a [bool],
        pub pairs: &'a [Pair],
        pub above: &'a [Pair],
        pub pairs_above_bound: usize,
        pub steps: usize,
        pub max_rows: usize,
        pub max_cols: usize,
        pub degree_reached: u32,
        pub solving_degree: u32,
        pub learned: (u32, usize, usize),
        pub blocked_steps: usize,
    }

    pub(super) struct Loaded {
        pub elapsed: Duration,
        pub field_ops: u64,
        pub basis: Vec<Poly>,
        pub alive: Vec<bool>,
        pub pairs: Vec<Pair>,
        pub above: Vec<Pair>,
        pub pairs_above_bound: usize,
        pub steps: usize,
        pub max_rows: usize,
        pub max_cols: usize,
        pub degree_reached: u32,
        pub solving_degree: u32,
        pub learned: (u32, usize, usize),
        pub blocked_steps: usize,
    }

    pub(super) fn rref_path(path: &Path) -> PathBuf {
        sibling(path, ".rref")
    }

    const RREF_MAGIC: &[u8; 8] = b"F4RREF01";

    /// The dense reduction of one step, partly done.
    pub(super) struct RrefSnap<'a> {
        pub fingerprint: u64,
        /// The loop-top checkpoint this belongs to: its step counter and elapsed time.
        pub top_steps: usize,
        pub top_elapsed: Duration,
        pub ops: u64,
        pub elapsed: Duration,
        pub phase: u32,
        pub c: usize,
        pub pr: usize,
        pub i: usize,
        pub pivots: &'a [usize],
        pub rows: &'a [Vec<u64>],
    }

    pub(super) struct RrefLoaded {
        pub ops: u64,
        pub elapsed: Duration,
        pub phase: u32,
        pub c: usize,
        pub pr: usize,
        pub i: usize,
        pub pivots: Vec<usize>,
        pub rows: Vec<Vec<u64>>,
    }

    pub(super) fn save_rref(path: &Path, s: &RrefSnap) -> io::Result<u64> {
        let tmp = sibling(path, ".tmp");
        let mut w = W {
            w: BufWriter::with_capacity(1 << 20, File::create(&tmp)?),
            h: 0,
        };
        w.w.write_all(RREF_MAGIC)?;
        w.u64(s.fingerprint)?;
        w.u64(s.top_steps as u64)?;
        w.u64(s.top_elapsed.as_nanos() as u64)?;
        w.u64(s.ops)?;
        w.u64(s.elapsed.as_nanos() as u64)?;
        w.u32(s.phase)?;
        w.u64(s.c as u64)?;
        w.u64(s.pr as u64)?;
        w.u64(s.i as u64)?;
        w.u64(s.pivots.len() as u64)?;
        for &x in s.pivots {
            w.u64(x as u64)?;
        }
        let n_cols = s.rows.first().map_or(0, |r| r.len());
        w.u64(s.rows.len() as u64)?;
        w.u64(n_cols as u64)?;
        for row in s.rows {
            debug_assert_eq!(row.len(), n_cols);
            for &x in row {
                w.u64(x)?;
            }
        }
        let h = w.h;
        w.w.write_all(&h.to_le_bytes())?;
        w.w.flush()?;
        let file = w.w.into_inner().map_err(|e| e.into_error())?;
        file.sync_all()?;
        let bytes = file.metadata()?.len();
        drop(file);
        std::fs::rename(&tmp, path)?;
        Ok(bytes)
    }

    /// The snapshot at `path` if it is a valid one of this run for the step
    /// that follows the loop-top checkpoint `(top_steps, top_elapsed)`.
    pub(super) fn load_rref(
        path: &Path,
        fingerprint: u64,
        top_steps: usize,
        top_elapsed: Duration,
    ) -> Option<RrefLoaded> {
        if !path.exists() {
            return None;
        }
        let read = || -> io::Result<RrefLoaded> {
            let bad = |m: &str| io::Error::new(io::ErrorKind::InvalidData, m.to_string());
            let mut r = R {
                r: BufReader::with_capacity(1 << 20, File::open(path)?),
                h: 0,
            };
            let mut magic = [0u8; 8];
            r.r.read_exact(&mut magic)?;
            if &magic != RREF_MAGIC {
                return Err(bad("not an in-step snapshot"));
            }
            if r.u64()? != fingerprint {
                return Err(bad("snapshot of another system or options"));
            }
            if r.u64()? as usize != top_steps || r.u64()? != top_elapsed.as_nanos() as u64 {
                return Err(bad("snapshot of another step than the checkpoint's"));
            }
            let ops = r.u64()?;
            let elapsed = Duration::from_nanos(r.u64()?);
            let phase = r.u32()?;
            let c = r.u64()? as usize;
            let pr = r.u64()? as usize;
            let i = r.u64()? as usize;
            let np = r.len()?;
            let mut pivots = Vec::with_capacity(np.min(1 << 20));
            for _ in 0..np {
                pivots.push(r.u64()? as usize);
            }
            let n_rows = r.len()?;
            let n_cols = r.len()?;
            let mut rows = Vec::with_capacity(n_rows.min(1 << 20));
            for _ in 0..n_rows {
                let mut row = Vec::with_capacity(n_cols);
                for _ in 0..n_cols {
                    row.push(r.u64()?);
                }
                rows.push(row);
            }
            let h = r.h;
            if r.raw8()? != h {
                return Err(bad("checksum mismatch"));
            }
            let mut extra = [0u8; 1];
            if r.r.read(&mut extra)? != 0 {
                return Err(bad("trailing bytes"));
            }
            Ok(RrefLoaded {
                ops,
                elapsed,
                phase,
                c,
                pr,
                i,
                pivots,
                rows,
            })
        };
        match read() {
            Ok(l) => Some(l),
            Err(e) => {
                eprintln!("f4: in-step snapshot {} refused: {e}", path.display());
                None
            }
        }
    }

    fn sibling(path: &Path, ext: &str) -> PathBuf {
        let mut s = path.as_os_str().to_owned();
        s.push(ext);
        PathBuf::from(s)
    }

    /// Identity of a run: the system, the field and every option that
    /// changes the steps.  A checkpoint of another identity is refused.
    pub(super) fn fingerprint(
        input: &[Poly],
        n_vars: usize,
        p: u64,
        opts: &F4Options,
        mode: u8,
        gm: bool,
        packed: bool,
    ) -> u64 {
        let mut h = 0x4634_434B_5054u64;
        for v in [
            n_vars as u64,
            p,
            opts.max_degree as u64,
            mode as u64,
            gm as u64,
            packed as u64,
        ] {
            h = mix(h, v);
        }
        for b in format!(
            "{:?}|{:?}|{:?}",
            opts.order, opts.max_pairs_per_step, opts.weights
        )
        .bytes()
        {
            h = mix(h, b as u64);
        }
        h = mix(h, input.len() as u64);
        for f in input {
            h = mix(h, f.len() as u64);
            for (e, c) in f {
                for &x in e {
                    h = mix(h, x as u64);
                }
                h = mix(h, *c);
            }
        }
        h
    }

    /// Write atomically: a temporary file, synced, then renamed over `path`
    /// (the file it replaces becomes `path.prev`).  Returns the size.
    pub(super) fn save(path: &Path, s: &Snap) -> io::Result<u64> {
        let tmp = sibling(path, ".tmp");
        let mut w = W {
            w: BufWriter::with_capacity(1 << 20, File::create(&tmp)?),
            h: 0,
        };
        w.w.write_all(MAGIC)?;
        w.u64(s.fingerprint)?;
        w.u64(s.n_vars as u64)?;
        w.u64(s.elapsed.as_nanos() as u64)?;
        w.u64(s.field_ops)?;
        w.u64(s.steps as u64)?;
        w.u64(s.max_rows as u64)?;
        w.u64(s.max_cols as u64)?;
        w.u32(s.degree_reached)?;
        w.u32(s.solving_degree)?;
        w.u32(s.learned.0)?;
        w.u64(s.learned.1 as u64)?;
        w.u64(s.learned.2 as u64)?;
        w.u64(s.pairs_above_bound as u64)?;
        w.u64(s.blocked_steps as u64)?;
        w.u64(s.basis.len() as u64)?;
        for (f, &a) in s.basis.iter().zip(s.alive) {
            w.u32(a as u32)?;
            w.poly(f)?;
        }
        w.pairs(s.pairs)?;
        w.pairs(s.above)?;
        let h = w.h;
        w.w.write_all(&h.to_le_bytes())?;
        w.w.flush()?;
        let file = w.w.into_inner().map_err(|e| e.into_error())?;
        file.sync_all()?;
        let bytes = file.metadata()?.len();
        drop(file);
        if path.exists() {
            std::fs::rename(path, sibling(path, ".prev"))?;
        }
        std::fs::rename(&tmp, path)?;
        Ok(bytes)
    }

    fn read_one(path: &Path, want: Option<u64>) -> io::Result<Loaded> {
        let bad = |m: &str| io::Error::new(io::ErrorKind::InvalidData, m.to_string());
        let mut r = R {
            r: BufReader::with_capacity(1 << 20, File::open(path)?),
            h: 0,
        };
        let mut magic = [0u8; 8];
        r.r.read_exact(&mut magic)?;
        if &magic != MAGIC {
            return Err(bad("not a checkpoint"));
        }
        let fp = r.u64()?;
        if want.is_some_and(|w| w != fp) {
            return Err(bad("checkpoint of another system or options"));
        }
        let n = r.u64()? as usize;
        if n == 0 || n > 4096 {
            return Err(bad("absurd variable count"));
        }
        let elapsed = Duration::from_nanos(r.u64()?);
        let field_ops = r.u64()?;
        let steps = r.u64()? as usize;
        let max_rows = r.u64()? as usize;
        let max_cols = r.u64()? as usize;
        let degree_reached = r.u32()?;
        let solving_degree = r.u32()?;
        let l0 = r.u32()?;
        let l1 = r.u64()? as usize;
        let l2 = r.u64()? as usize;
        let pairs_above_bound = r.u64()? as usize;
        let blocked_steps = r.u64()? as usize;
        let nb = r.len()?;
        let mut basis = Vec::with_capacity(nb.min(1 << 20));
        let mut alive = Vec::with_capacity(nb.min(1 << 20));
        for _ in 0..nb {
            alive.push(r.u32()? != 0);
            basis.push(r.poly(n)?);
        }
        let pairs = r.pairs(n)?;
        let above = r.pairs(n)?;
        let h = r.h;
        if r.raw8()? != h {
            return Err(bad("checksum mismatch"));
        }
        let mut extra = [0u8; 1];
        if r.r.read(&mut extra)? != 0 {
            return Err(bad("trailing bytes"));
        }
        Ok(Loaded {
            elapsed,
            field_ops,
            basis,
            alive,
            pairs,
            above,
            pairs_above_bound,
            steps,
            max_rows,
            max_cols,
            degree_reached,
            solving_degree,
            learned: (l0, l1, l2),
            blocked_steps,
        })
    }

    /// The elapsed time in the header of `path`, else of `path.prev`.
    pub(super) fn header_elapsed(path: &Path) -> Option<Duration> {
        for p in [path.to_path_buf(), sibling(path, ".prev")] {
            let Ok(f) = File::open(&p) else { continue };
            let mut r = R {
                r: BufReader::new(f),
                h: 0,
            };
            let mut magic = [0u8; 8];
            if r.r.read_exact(&mut magic).is_err() || &magic != MAGIC {
                continue;
            }
            if let (Ok(_fp), Ok(_n), Ok(ns)) = (r.u64(), r.u64(), r.u64()) {
                return Some(Duration::from_nanos(ns));
            }
        }
        None
    }

    /// The newest valid checkpoint: `path`, else `path.prev`.  A file that
    /// exists but fails to read is reported on stderr, not skipped silently.
    pub(super) fn load_best(path: &Path, want: Option<u64>) -> Option<Loaded> {
        for p in [path.to_path_buf(), sibling(path, ".prev")] {
            if !p.exists() {
                continue;
            }
            match read_one(&p, want) {
                Ok(l) => return Some(l),
                Err(e) => eprintln!("f4: checkpoint {} refused: {e}", p.display()),
            }
        }
        None
    }
}

/// One step of a recorded run: the pair rows that did not reduce to zero
/// by the reducers alone (as `(basis index, multiplier)`), and the leading
/// monomials of the polynomials the step added.
#[derive(Clone, Debug, Default, serde::Serialize)]
pub struct TraceStep {
    pub degree: u32,
    pub rows: Vec<(usize, Vec<u32>)>,
    pub new_lms: Vec<Vec<u32>>,
    /// The step's symbolic preprocessing, frozen by a replay
    /// ([`FrozenStep`]); never serialized.
    #[serde(skip)]
    frozen: FrozenSlot,
    /// Continuations recorded by replays that diverged at this step, keyed
    /// by the leading monomials they found ([`TraceMode::RecordBranch`]);
    /// never serialized.
    #[serde(skip)]
    branches: BranchSlot,
}

/// The branches recorded under one trace step: (the step's new leading
/// monomials as a diverging replay found them, the continuation from the
/// next step).  At most [`MAX_BRANCHES`] per step.
#[derive(Default, Debug)]
struct BranchSlot(std::sync::RwLock<Vec<(Vec<Vec<u32>>, std::sync::Arc<F4Trace>)>>);

impl Clone for BranchSlot {
    fn clone(&self) -> Self {
        BranchSlot(std::sync::RwLock::new(self.0.read().unwrap().clone()))
    }
}

const MAX_BRANCHES: usize = 8;

/// `F4_FP_BRANCH=0` makes a diverged replay finish as a full run without
/// following or recording a branch (the path before 2026-11-24).
fn branch_enabled() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_FP_BRANCH").as_deref() != Ok("0"))
}

static TRACE_GROWTH: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(true);

/// Whether replays may record new branches (default on).  A caller that
/// replays one trace on many threads turns it off after a sequential
/// warm-up, so the trace tree, and with it every run's counted cost, no
/// longer depends on thread scheduling.
pub fn set_trace_growth(on: bool) {
    TRACE_GROWTH.store(on, AtomicOrdering::Relaxed);
}

/// See [`set_trace_growth`].
pub fn trace_growth() -> bool {
    TRACE_GROWTH.load(AtomicOrdering::Relaxed)
}

static BRANCH_FOLLOWS: AtomicU64 = AtomicU64::new(0);
static BRANCH_RECORDS: AtomicU64 = AtomicU64::new(0);

/// Diverged replays that continued on a recorded branch, and branches
/// recorded, process-wide.
pub fn branch_totals() -> (u64, u64) {
    (
        BRANCH_FOLLOWS.load(AtomicOrdering::Relaxed),
        BRANCH_RECORDS.load(AtomicOrdering::Relaxed),
    )
}

/// A step's frozen symbolic preprocessing, shared by the replays of one
/// trace (they run on several threads).
#[derive(Default, Debug)]
struct FrozenSlot(std::sync::RwLock<Option<std::sync::Arc<FrozenStep>>>);

impl Clone for FrozenSlot {
    fn clone(&self) -> Self {
        FrozenSlot(std::sync::RwLock::new(self.0.read().unwrap().clone()))
    }
}

/// One replayed step's symbolic preprocessing, kept to rebuild the step's
/// matrix on later systems without hashing a monomial.
///
/// Symbolic preprocessing on a replayed step depends only on the seed rows
/// (the recorded rows, the same on every replay), the alive leading
/// monomials (the same on every replay that reached the step: each earlier
/// step's new leading monomials were checked) and the terms of the basis
/// elements it reaches.  The frozen copy is taken on a system whose
/// supports contain the current system's (term by term, a subsequence), so
/// every monomial and reducer the current system reaches is in it, with the
/// same column order and the same reducer (the first alive divisor of the
/// monomial, a function of the leading monomials alone).  Walking the frozen
/// columns from the current seed rows' terms through the frozen reducers of
/// the columns reached gives exactly the monomials and reducer rows
/// symbolic preprocessing would find; the columns not reached are dropped.
/// Only the reducer rows' order can differ, and the reductions key reducers
/// by their leading column.
#[derive(Debug)]
struct FrozenStep {
    /// Every basis element the rows use, with its packed terms when frozen.
    support: Vec<(usize, Vec<u128>)>,
    /// The seed rows: basis element and, per frozen term, its column.
    seeds: Vec<(usize, Vec<u32>)>,
    /// The reducer rows: basis element, packed multiplier, column per term.
    reducers: Vec<(usize, u128, Vec<u32>)>,
    /// The columns, packed, in decreasing order.
    cols: Vec<u128>,
    /// Per column, the reducer row with that leading column (`u32::MAX`: none).
    reducer_of: Vec<u32>,
}

/// The positions of `actual` within `frozen` when it is a subsequence of
/// it (both in the polynomial's term order), else `None`.
fn subsequence_positions(frozen: &[u128], actual: &[u128]) -> Option<Vec<u32>> {
    let mut out = Vec::with_capacity(actual.len());
    let mut j = 0;
    for &t in actual {
        while j < frozen.len() && frozen[j] != t {
            j += 1;
        }
        if j == frozen.len() {
            return None;
        }
        out.push(j as u32);
        j += 1;
    }
    Some(out)
}

/// The union of two term lists of one polynomial, both in decreasing term
/// order under `key`.
fn merge_terms(a: &[u128], b: &[u128], key: impl Fn(u128) -> u128) -> Vec<u128> {
    let mut out = Vec::with_capacity(a.len().max(b.len()));
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        let (ka, kb) = (key(a[i]), key(b[j]));
        if ka == kb {
            out.push(a[i]);
            i += 1;
            j += 1;
        } else if ka > kb {
            out.push(a[i]);
            i += 1;
        } else {
            out.push(b[j]);
            j += 1;
        }
    }
    out.extend_from_slice(&a[i..]);
    out.extend_from_slice(&b[j..]);
    out
}

/// One step's symbolic preprocessing: reducer rows, packed columns, and
/// every row as column indices (as [`Packed::symbolic`] returns it).
type Symbolic = (Vec<(usize, u128)>, Vec<u128>, Vec<Vec<u32>>);

impl FrozenStep {
    fn from_symbolic(
        terms: &[Vec<u128>],
        seeds: &[(usize, Vec<u32>)],
        extra: &[(usize, u128)],
        cols: &[u128],
        row_cols: &[Vec<u32>],
    ) -> Self {
        let n = seeds.len();
        let mut reducer_of = vec![u32::MAX; cols.len()];
        for (r, rc) in row_cols[n..].iter().enumerate() {
            reducer_of[rc[0] as usize] = r as u32;
        }
        let mut used: Vec<usize> = seeds
            .iter()
            .map(|(i, _)| *i)
            .chain(extra.iter().map(|&(i, _)| i))
            .collect();
        used.sort_unstable();
        used.dedup();
        FrozenStep {
            support: used.iter().map(|&i| (i, terms[i].clone())).collect(),
            seeds: seeds
                .iter()
                .zip(row_cols)
                .map(|((i, _), rc)| (*i, rc.clone()))
                .collect(),
            reducers: extra
                .iter()
                .zip(&row_cols[n..])
                .map(|(&(i, m), rc)| (i, m, rc.clone()))
                .collect(),
            cols: cols.to_vec(),
            reducer_of,
        }
    }

    /// The step's symbolic preprocessing for the current terms, or `None`
    /// when some element has a term the frozen copy lacks.
    fn rebuild(&self, terms: &[Vec<u128>]) -> Option<Symbolic> {
        let top = self.support.last().map_or(0, |(i, _)| i + 1);
        let mut pos: Vec<Vec<u32>> = vec![Vec::new(); top];
        for (i, frozen) in &self.support {
            pos[*i] = subsequence_positions(frozen, terms.get(*i)?)?;
        }
        let map = |i: usize, fcols: &[u32]| -> Vec<u32> {
            pos[i].iter().map(|&k| fcols[k as usize]).collect()
        };
        let nc = self.cols.len();
        let mut reached = vec![false; nc];
        let mut done = vec![false; nc];
        let mut stack: Vec<u32> = Vec::new();
        let mut rows: Vec<Vec<u32>> = Vec::with_capacity(self.seeds.len() + self.reducers.len());
        for (i, fc) in &self.seeds {
            let rc = map(*i, fc);
            done[rc[0] as usize] = true;
            for &c in &rc {
                if !reached[c as usize] {
                    reached[c as usize] = true;
                    stack.push(c);
                }
            }
            rows.push(rc);
        }
        let mut used: Vec<u32> = Vec::new();
        while let Some(c) = stack.pop() {
            let c = c as usize;
            if done[c] {
                continue;
            }
            done[c] = true;
            let r = self.reducer_of[c];
            if r == u32::MAX {
                continue;
            }
            let (i, _, fc) = &self.reducers[r as usize];
            let rc = map(*i, fc);
            for &x in &rc {
                if !reached[x as usize] {
                    reached[x as usize] = true;
                    stack.push(x);
                }
            }
            used.push(r);
            rows.push(rc);
        }
        let mut new_index = vec![u32::MAX; nc];
        let mut cols = Vec::new();
        for c in 0..nc {
            if reached[c] {
                new_index[c] = cols.len() as u32;
                cols.push(self.cols[c]);
            }
        }
        for row in &mut rows {
            for x in row.iter_mut() {
                *x = new_index[*x as usize];
            }
        }
        let extra = used
            .iter()
            .map(|&r| {
                let (i, m, _) = &self.reducers[r as usize];
                (*i, *m)
            })
            .collect();
        Some((extra, cols, rows))
    }
}

static FROZEN_HITS: AtomicU64 = AtomicU64::new(0);

/// Replayed steps that rebuilt their matrix from frozen preprocessing.
pub fn frozen_steps_total() -> u64 {
    FROZEN_HITS.load(AtomicOrdering::Relaxed)
}

/// `F4_FP_FREEZE=0` makes every replay run its steps' symbolic
/// preprocessing (the path before 2026-11-21), a same-binary control.
fn freeze_enabled() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_FP_FREEZE").as_deref() != Ok("0"))
}

/// The trace of one run (Joux–Vitse's "F4 remake": the useful rows of
/// every step, to be replayed on later systems of the same shape, skipping
/// the pair selection and every row that reduced to zero).  A replay
/// checks at every step that the leading monomials it finds are the
/// recorded ones and gives up otherwise (`F4Report::trace_mismatch`).
#[derive(Clone, Debug, Default, serde::Serialize)]
pub struct F4Trace {
    /// Leading monomials of the normalised input, in order.
    pub input_lms: Vec<Vec<u32>>,
    pub steps: Vec<TraceStep>,
    /// The recorded run stopped at the staircase (`stop_staircase`).
    pub stopped: bool,
}

/// Gauss–Jordan over `F_p` on dense `rows` (over the free columns), tracking
/// for every pivot row which input rows it is a combination of.  Returns
/// `(pivot column, contributing input rows)` per pivot.  Used once per `p`
/// when a trace is recorded; its cost is not part of the replays.
fn tracked_rref_contributors(
    rows: &[Vec<u64>],
    p: u64,
    deadline: Option<Instant>,
) -> Option<Vec<(usize, Vec<usize>)>> {
    let n = rows.len();
    if n == 0 {
        return Some(Vec::new());
    }
    let ncols = rows[0].len();
    let words = n.div_ceil(64);
    let mut m: Vec<Vec<u64>> = rows.to_vec();
    let mut who: Vec<Vec<u64>> = (0..n)
        .map(|i| {
            let mut w = vec![0u64; words];
            w[i / 64] |= 1 << (i % 64);
            w
        })
        .collect();
    let mut piv: Vec<(usize, usize)> = Vec::new(); // (row, col)
    let mut r = 0usize;
    for c in 0..ncols {
        if deadline.is_some_and(|d| Instant::now() > d) {
            return None;
        }
        if r >= n {
            break;
        }
        let Some(pr) = (r..n).find(|&i| {
            super::jv_bitops::words(1);
            m[i][c] != 0
        }) else {
            continue;
        };
        m.swap(r, pr);
        who.swap(r, pr);
        let inv = inv_mod_u64(m[r][c], p);
        if super::jv_bitops::enabled() {
            let e = p - 2;
            let fermat_muls = (64 - e.leading_zeros() as u64) + e.count_ones() as u64;
            super::jv_bitops::charge(super::jv_bitops::Kind::FieldMul, fermat_muls);
        }
        for v in m[r].iter_mut() {
            *v = ((*v as u128 * inv as u128) % p as u128) as u64;
        }
        // Charged to the recording run like any other row operation (since
        // 2026-11-21; before, the tracked elimination a recording adds was
        // not counted at all).
        count_ops(ncols);
        let pivot_row = m[r].clone();
        let pivot_who = who[r].clone();
        super::jv_bitops::words(n as u64);
        for i in 0..n {
            if deadline.is_some_and(|d| Instant::now() > d) {
                return None;
            }
            if i != r && m[i][c] != 0 {
                let f = m[i][c];
                let neg = p - f;
                super::jv_bitops::charge(super::jv_bitops::Kind::FieldAdd, 1);
                for (x, &y) in m[i].iter_mut().zip(&pivot_row) {
                    *x = ((*x as u128 + neg as u128 * y as u128) % p as u128) as u64;
                }
                count_ops(ncols);
                super::jv_bitops::words(words as u64);
                for (a, &b) in who[i].iter_mut().zip(&pivot_who) {
                    *a |= b;
                }
            }
        }
        piv.push((r, c));
        r += 1;
    }
    super::jv_bitops::words((piv.len() * n) as u64);
    Some(
        piv.into_iter()
            .map(|(row, col)| {
                let contributors: Vec<usize> = (0..n)
                    .filter(|&i| who[row][i / 64] >> (i % 64) & 1 == 1)
                    .collect();
                (col, contributors)
            })
            .collect(),
    )
}

fn inv_mod_u64(a: u64, p: u64) -> u64 {
    // Fermat
    let mut base = a % p;
    let mut e = p - 2;
    let mut acc = 1u64;
    while e > 0 {
        if e & 1 == 1 {
            acc = ((acc as u128 * base as u128) % p as u128) as u64;
        }
        base = ((base as u128 * base as u128) % p as u128) as u64;
        e >>= 1;
    }
    acc
}

enum TraceMode<'a> {
    Off,
    Record(&'a mut F4Trace),
    Replay(Cursor<'a>),
    /// A replay that diverged at a step with no branch for what it found,
    /// recording its continuation as one ([`BranchRec`]).
    RecordBranch(Box<BranchRec<'a>>),
}

/// A trace node: the trace a replay started from, or a branch of it.
#[derive(Clone)]
enum Node<'a> {
    Root(&'a F4Trace),
    Branch(std::sync::Arc<F4Trace>),
}

impl Node<'_> {
    fn get(&self) -> &F4Trace {
        match self {
            Node::Root(t) => t,
            Node::Branch(t) => t,
        }
    }
}

/// Where a replay is: the node it follows, whose step `i` is the run's
/// step `base + i`.
#[derive(Clone)]
struct Cursor<'a> {
    node: Node<'a>,
    base: usize,
}

/// A branch being recorded: the continuation from the run's step `base`,
/// to be stored under step `at` of `parent` with the key `key` when the run
/// ends cleanly.
struct BranchRec<'a> {
    trace: F4Trace,
    parent: Node<'a>,
    at: usize,
    key: Vec<Vec<u32>>,
}

impl BranchRec<'_> {
    fn commit(self) {
        let mut w = self.parent.get().steps[self.at].branches.0.write().unwrap();
        if w.len() < MAX_BRANCHES && !w.iter().any(|(k, _)| *k == self.key) {
            w.push((self.key, std::sync::Arc::new(self.trace)));
            BRANCH_RECORDS.fetch_add(1, AtomicOrdering::Relaxed);
        }
    }
}

impl TraceMode<'_> {
    /// The same mode for one more run, borrowing the trace again.
    fn reborrow(&mut self) -> TraceMode<'_> {
        match self {
            TraceMode::Off | TraceMode::RecordBranch(_) => TraceMode::Off,
            TraceMode::Record(t) => TraceMode::Record(t),
            TraceMode::Replay(c) => TraceMode::Replay(c.clone()),
        }
    }

    /// The trace being recorded (a whole run or a branch).
    fn rec_mut(&mut self) -> Option<&mut F4Trace> {
        match self {
            TraceMode::Record(t) => Some(t),
            TraceMode::RecordBranch(b) => Some(&mut b.trace),
            _ => None,
        }
    }

    fn recording(&self) -> bool {
        matches!(self, TraceMode::Record(_) | TraceMode::RecordBranch(_))
    }
}

/// One F4 run with the run's stop rule: through [`f4_hilbert_guarded`] when
/// `opts.stop_hilbert` is set, else [`f4_with_arithmetic`].  Recording and
/// replaying go through here, so a traced run keeps the Hilbert rule (before
/// 2026-11-21 they called the engine directly and silently ran without it).
fn f4_dispatch(
    input: &[Poly],
    n_vars: usize,
    p: u64,
    opts: &F4Options,
    account: VisitAccount<'_>,
    trace: TraceMode,
) -> F4Report {
    if matches!(account, VisitAccount::Off) && visit_accounting_unsuspended_active() {
        visit_account_block(
            "accounting_token_missing",
            None,
            "native F4 dispatch entered an active solver ledger without its borrowed token",
        );
        return f4_accounting_stopped_report();
    }
    if account.control().stopped() {
        return f4_accounting_stopped_report();
    }
    let report = if opts.resource_limits.is_some() {
        f4_with_arithmetic(input, n_vars, p, opts, arithmetic_mode(), account, trace)
    } else {
        match opts.stop_hilbert {
            Some(chunk) => f4_hilbert_guarded(input, n_vars, p, opts, chunk, account, trace),
            None => f4_with_arithmetic(input, n_vars, p, opts, arithmetic_mode(), account, trace),
        }
    };
    if account.control().stopped() {
        f4_accounting_stopped_report()
    } else {
        report
    }
}

/// [`f4`] recording the trace of the run.
pub fn f4_record(input: &[Poly], n_vars: usize, p: u64, opts: &F4Options) -> (F4Report, F4Trace) {
    let mut trace = F4Trace::default();
    let r = f4_dispatch(
        input,
        n_vars,
        p,
        opts,
        VisitAccount::Off,
        TraceMode::Record(&mut trace),
    );
    (r, trace)
}

/// [`f4`] replaying a recorded trace on a system of the same shape; the
/// report's `trace_mismatch` is set (and its basis is then not a basis of
/// anything) when the shapes diverge.
pub fn f4_replay(
    input: &[Poly],
    n_vars: usize,
    p: u64,
    opts: &F4Options,
    trace: &F4Trace,
) -> F4Report {
    f4_dispatch(
        input,
        n_vars,
        p,
        opts,
        VisitAccount::Off,
        TraceMode::Replay(Cursor {
            node: Node::Root(trace),
            base: 0,
        }),
    )
}

fn arithmetic_mode() -> u8 {
    static MODE: std::sync::OnceLock<u8> = std::sync::OnceLock::new();
    *MODE.get_or_init(|| {
        std::env::var("F4_FP_NARROW")
            .ok()
            .and_then(|v| v.parse().ok())
            .filter(|&mode| mode <= 2)
            .unwrap_or(2)
    })
}

/// The number of monomials divisible by none of `lms` (the staircase of a
/// zero-dimensional leading ideal), or `None` when it exceeds `bound` or is
/// infinite.
///
/// The search is depth first over the variables. A monomial that is
/// already divisible with the remaining exponents at zero stays divisible
/// however they grow, so such branches are pruned. The search stops at
/// `bound + 1` leaves, so a huge staircase costs as little as a small one.
fn staircase_at_most(lms: &[&[u32]], n_vars: usize, bound: usize) -> Option<usize> {
    // the exponent of the smallest pure power of each variable among the LMs
    let mut cap = vec![0u32; n_vars];
    for (k, c) in cap.iter_mut().enumerate() {
        *c = lms
            .iter()
            .filter(|m| m.iter().enumerate().all(|(i, &e)| (i == k) == (e > 0)))
            .map(|m| m[k])
            .min()?;
    }
    fn walk(
        k: usize,
        mono: &mut Vec<u32>,
        cap: &[u32],
        lms: &[(u32, &[u32])],
        count: &mut usize,
        bound: usize,
        tests: &mut u64,
    ) -> bool {
        // only a leading monomial of degree <= deg(mono) can divide it
        let dm: u32 = mono.iter().sum();
        for (dl, l) in lms {
            if *dl > dm {
                break;
            }
            *tests += 1;
            if divides(l, mono) {
                return true;
            }
        }
        if k == cap.len() {
            *count += 1;
            return *count <= bound;
        }
        for e in 0..cap[k] {
            mono[k] = e;
            if !walk(k + 1, mono, cap, lms, count, bound, tests) {
                mono[k] = 0;
                return false;
            }
        }
        mono[k] = 0;
        true
    }
    let mut sorted: Vec<(u32, &[u32])> = lms.iter().map(|l| (total_degree(l), *l)).collect();
    sorted.sort_by_key(|x| x.0);
    let mut count = 0usize;
    let mut tests = 0u64;
    let mut mono = vec![0u32; n_vars];
    let ok = walk(0, &mut mono, &cap, &sorted, &mut count, bound, &mut tests);
    count_stair(tests);
    ok.then_some(count)
}

#[derive(Clone, Debug, serde::Serialize)]
pub struct F4Report {
    /// The (interreduced) degree-bounded basis, `[1]` when inconsistent.
    pub basis: Vec<Poly>,
    pub inconsistent: bool,
    /// Highest pair degree processed.
    pub degree_reached: u32,
    /// Degree of the step at which `1` appeared, or at which the last
    /// new basis element was found.
    pub solving_degree: u32,
    /// The highest step degree at which the run learned something new (a
    /// new basis element, or `1`).  This is the framework's solving degree
    /// (`docs/ic/FRAMEWORK.md` §3).  It differs from `solving_degree` when
    /// step degrees fall: on tower and chain systems the normal strategy
    /// climbs, learns low-degree elements and descends again, so the last
    /// productive step need not be the highest one.
    pub solving_degree_max: u32,
    /// The widest matrix up to and including the last productive step.
    /// This is what reaching the basis costs, without the trailing steps
    /// whose pairs all reduce to zero.
    pub max_cols_to_solution: usize,
    /// Steps up to and including the last productive one.
    pub steps_to_solution: usize,
    pub steps: usize,
    pub max_rows: usize,
    pub max_cols: usize,
    pub ms: f64,
    pub timed_out: bool,
    /// Allocation admission stopped this call. The basis is intentionally
    /// empty on this path; it is not an emptiness or consistency certificate.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub resource_limit: Option<F4ResourceLimit>,
    /// Pairs dropped because their lcm degree exceeded the bound: `> 0`
    /// means the basis may be a strict truncation.
    pub pairs_above_bound: usize,
    /// When the run stopped early (`F4Options::stop_staircase`), the number
    /// of standard monomials it stopped at, with pairs still pending: the
    /// basis is then not certified complete.
    pub staircase_at_stop: Option<usize>,
    /// `F_p` multiplications spent in row reduction over this run.
    pub field_ops: u64,
    /// Steps reduced block by block under `F4Options::weights`.
    pub blocked_steps: usize,
    /// A replay found leading monomials other than the recorded ones.
    pub trace_mismatch: bool,
    /// Outcome of [`F4Options::stopping_by_hilbert`].
    pub hilbert: HilbertStop,
    /// Multiplications of the regularity check (inside `field_ops`).
    pub hilbert_check_ops: u64,
    /// Milliseconds of the run (inside `ms`) that a resumed checkpoint had
    /// already spent; 0 when the run did not resume.
    pub resumed_ms: f64,
    /// Post-hoc Hilbert diagnostics, present only when requested. These scan
    /// the final computed leading ideal, including a degree-truncated basis.
    /// Deviations and staircase extinction are not formal fall-degree or
    /// regularity measurements. Empty/None when not requested or interrupted.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub first_hilbert_deviation_degree: Option<u32>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub last_hilbert_deviation_degree: Option<u32>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub staircase_extinction_degree: Option<u32>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub hilbert_deviations: Vec<HilbertDeviation>,
}

/// One degree of the final leading-monomial staircase against the semi-regular
/// expectation. A deviation does not certify a degree fall in the input system.
#[derive(Clone, Debug, Default, PartialEq, Eq, serde::Serialize)]
pub struct HilbertDeviation {
    pub degree: u32,
    pub hilbert_expected: usize,
    pub hilbert_realized: usize,
    pub is_below_expectation: bool,
}

/// What [`F4Options::stopping_by_hilbert`] did.
#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize)]
pub enum HilbertStop {
    /// Not requested.
    Off,
    /// The leading forms were certified regular and the Hilbert rule ran.
    Applied,
    /// The certification failed (or the input is not square): plain run.
    CheckFailed,
    /// The Hilbert rule saw fewer standard monomials than the Hilbert
    /// function allows (impossible after certification): plain run.
    Violated,
}

fn z3_weight(e: &[u32], w: &[u8]) -> u8 {
    (e.iter().zip(w).map(|(&a, &b)| a * b as u32).sum::<u32>() % 3) as u8
}

/// Reduce `rows` (over the free columns, whose weight classes are
/// `col_class`) block by block: every row lies in one class, so each
/// class is reduced on its own by `reduce`, and the pivots and reduced
/// rows are re-assembled in column order.  A `None` from `reduce` (the
/// deadline) is passed through.
fn rref_blocked<T: Copy + Default + PartialEq + Send>(
    rows: &mut Vec<Vec<T>>,
    col_class: &[u8],
    reduce: impl Fn(&mut Vec<Vec<T>>) -> Option<Vec<usize>>,
) -> Option<Vec<usize>> {
    let width = col_class.len();
    let mut out: Vec<(usize, Vec<T>)> = Vec::new();
    for class in 0..3u8 {
        let bcols: Vec<usize> = (0..width).filter(|&c| col_class[c] == class).collect();
        if bcols.is_empty() {
            continue;
        }
        let mut block: Vec<Vec<T>> = rows
            .iter()
            .filter(|r| {
                r.iter()
                    .position(|v| *v != T::default())
                    .is_some_and(|c| col_class[c] == class)
            })
            .map(|r| bcols.iter().map(|&c| r[c]).collect())
            .collect();
        if block.is_empty() {
            continue;
        }
        let piv = reduce(&mut block)?;
        for (row, &lc) in block.iter().zip(&piv) {
            let mut full = vec![T::default(); width];
            for (j, &v) in row.iter().enumerate() {
                full[bcols[j]] = v;
            }
            out.push((bcols[lc], full));
        }
    }
    out.sort_by_key(|(c, _)| *c);
    let pivots = out.iter().map(|(c, _)| *c).collect();
    *rows = out.into_iter().map(|(_, r)| r).collect();
    Some(pivots)
}

/// Pack an exponent vector into 8-bit fields of a `u128` (variable `i` in
/// bits `8i..8i + 7`).  With every exponent below 128 the product of two
/// monomials whose degree stays below 128 is the sum of their packings,
/// and the top bit of every field is free to guard divisibility tests.
fn pack(e: &[u32]) -> u128 {
    // byte per field (exponents are below 128 on the packed path, so the
    // truncation is exact); one load instead of a shift-or per field
    let mut b = [0u8; 16];
    for (d, &x) in b.iter_mut().zip(e) {
        *d = x as u8;
    }
    u128::from_le_bytes(b)
}

fn unpack(x: u128, n: usize) -> Vec<u32> {
    x.to_le_bytes()[..n].iter().map(|&b| b as u32).collect()
}

/// The position of the first of `lms` (packed leading monomials, in basis
/// order) that divides `m`, as `lms.iter().position(|&a| divides(a, m))`
/// under the guard `guard`.  With at most 8 variables every field lies in
/// the low word, so the test runs on `u64`: exponents below 128 cannot
/// borrow across fields, and the high words are zero.  Same position, so the
/// same reducer, rows and probe count.
#[inline]
fn first_alive_divisor(lms: &[u128], guard: u128, m: u128) -> Option<usize> {
    if guard >> 64 == 0 {
        let (g, mg) = (guard as u64, (m | guard) as u64);
        lms.iter().position(|&a| mg.wrapping_sub(a as u64) & g == g)
    } else {
        lms.iter().position(|&a| ((m | guard) - a) & guard == guard)
    }
}

/// The columns of one F4 matrix, in decreasing monomial order: packed when
/// the run packs its monomials (unpacked only for the terms a step emits),
/// else one exponent vector each.
enum Cols {
    Packed(Vec<u128>, usize),
    Plain(Vec<Vec<u32>>),
}

impl Cols {
    fn len(&self) -> usize {
        match self {
            Cols::Packed(c, _) => c.len(),
            Cols::Plain(c) => c.len(),
        }
    }

    /// Column `j`'s monomial as an exponent vector.
    fn get(&self, j: usize) -> Vec<u32> {
        match self {
            Cols::Packed(c, n) => unpack(c[j], *n),
            Cols::Plain(c) => c[j].clone(),
        }
    }
}

/// Whether large steps run symbolic preprocessing on several threads
/// ([`Packed::symbolic_par`]); `F4_FP_SYMBOLIC_PAR=0` keeps it sequential.
fn symbolic_parallel() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_FP_SYMBOLIC_PAR").as_deref() != Ok("0"))
}

/// Whether symbolic preprocessing and the matrix build use packed
/// monomials ([`Packed`]); `F4_FP_PACKED=0` keeps the `Vec<u32>` path as a
/// same-binary control.  The rows, columns and reducers are the same.
fn packed_enabled() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_FP_PACKED").as_deref() != Ok("0"))
}

/// The hasher of maps keyed by packed monomials.  [`FxHasher`]'s generic
/// path copies a `u128` byte by byte, and its final multiply leaves the low
/// bits (which pick the bucket) as poorly mixed as the key's own: packed
/// monomials, small values in a few bytes, then crowd into a few buckets.
/// Folding both words and finishing with splitmix64 spreads every key bit
/// over every hash bit.
#[derive(Default, Clone, Copy)]
struct PackedHasher(u64);

impl PackedHasher {
    #[inline]
    fn mix(mut z: u64) -> u64 {
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
}

impl std::hash::Hasher for PackedHasher {
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 = Self::mix(self.0 ^ u64::from(b));
        }
    }
    #[inline]
    fn write_u64(&mut self, x: u64) {
        self.0 = Self::mix(self.0 ^ x);
    }
    #[inline]
    fn write_usize(&mut self, x: usize) {
        self.write_u64(x as u64);
    }
    #[inline]
    fn write_u128(&mut self, x: u128) {
        let (lo, hi) = (x as u64, (x >> 64) as u64);
        self.0 = Self::mix(self.0 ^ lo ^ hi.wrapping_mul(0x9e37_79b9_7f4a_7c15));
    }
    #[inline]
    fn finish(&self) -> u64 {
        self.0
    }
}

type PkBuild = std::hash::BuildHasherDefault<PackedHasher>;
type PkMap<K, V> = std::collections::HashMap<K, V, PkBuild>;
type PkSet<K> = std::collections::HashSet<K, PkBuild>;

/// Packed monomial -> id, open addressing with linear probing, for the
/// interning of [`Packed::symbolic`]: the tables are small (a step's
/// columns) and probed once per row term, so one multiply-shift hash and an
/// inline probe replace a general map's entry API.  `u128::MAX` marks an
/// empty slot: it has every guard bit set, which no packed monomial has.
/// Ids are whatever the caller assigns, so the table does not change them.
struct MonoTable {
    keys: Vec<u128>,
    vals: Vec<u32>,
    len: usize,
    shift: u32,
}

impl MonoTable {
    const EMPTY: u128 = u128::MAX;

    fn with_capacity(n: usize) -> Self {
        // at most half full
        let cap = (2 * n.max(8)).next_power_of_two();
        Self {
            keys: vec![Self::EMPTY; cap],
            vals: vec![0; cap],
            len: 0,
            shift: 64 - cap.trailing_zeros(),
        }
    }

    #[inline]
    fn slot(&self, x: u128) -> usize {
        let h = (x as u64) ^ ((x >> 64) as u64).rotate_left(29);
        (h.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> self.shift) as usize
    }

    /// The id stored for `x`, or `next` after storing it.
    #[inline]
    fn get_or_insert(&mut self, x: u128, next: u32) -> u32 {
        let mask = self.keys.len() - 1;
        let mut i = self.slot(x);
        loop {
            let k = self.keys[i];
            if k == x {
                return self.vals[i];
            }
            if k == Self::EMPTY {
                break;
            }
            i = (i + 1) & mask;
        }
        if 2 * (self.len + 1) > self.keys.len() {
            self.grow();
            return self.get_or_insert(x, next);
        }
        self.keys[i] = x;
        self.vals[i] = next;
        self.len += 1;
        next
    }

    fn grow(&mut self) {
        let mut t = Self::with_capacity(self.keys.len());
        for (&k, &v) in self.keys.iter().zip(&self.vals) {
            if k != Self::EMPTY {
                t.get_or_insert(k, v);
            }
        }
        *self = t;
    }
}

/// Packed monomials of the basis for grevlex runs with at most 15
/// variables and every degree below 128: products are additions, a
/// divisibility test is one guarded subtraction, and hashing and sorting
/// work on one machine word pair instead of a heap vector.
struct Packed {
    n: usize,
    /// The top bit of every used field.
    guard: u128,
    /// Every basis element's terms, packed, in the element's order.
    terms: Vec<Vec<u128>>,
    lms: Vec<u128>,
}

impl Packed {
    fn new(n: usize) -> Self {
        let guard = (0..n).fold(0u128, |g, i| g | 0x80u128 << (8 * i));
        Self {
            n,
            guard,
            terms: Vec::new(),
            lms: Vec::new(),
        }
    }

    /// Pack one more basis element.
    fn push(&mut self, f: &Poly) {
        let t: Vec<u128> = f.iter().map(|(e, _)| pack(e)).collect();
        self.lms.push(t[0]);
        self.terms.push(t);
    }

    /// Pack the basis elements added since the last call.
    fn extend(&mut self, basis: &[Poly]) {
        while self.terms.len() < basis.len() {
            let t: Vec<u128> = basis[self.terms.len()]
                .iter()
                .map(|(e, _)| pack(e))
                .collect();
            self.lms.push(t[0]);
            self.terms.push(t);
        }
    }

    /// A key ordered as `cmp_monomial(·, ·, Grevlex)`: the degree above
    /// `127 − e_i` with the last variable most significant (a smaller last
    /// exponent is the larger monomial).
    fn grevlex_key(&self, x: u128) -> u128 {
        let mut deg = 0u128;
        let mut key = 0u128;
        for i in 0..self.n {
            let e = (x >> (8 * i)) & 0xff;
            deg += e;
            key |= (127 - e) << (8 * i);
        }
        deg << (8 * self.n) | key
    }

    /// [`Packed::symbolic`] spread over threads, for large steps: the
    /// reducer rows are found round by round (the rows of one round
    /// introduce the monomials whose reducers form the next).  Within a
    /// round every row's terms are looked up in the monomial table in
    /// parallel, read-only; the few monomials not yet in it are inserted
    /// afterwards in sorted order, and their reducers (the same first alive
    /// divisor) are found in parallel.  The rows are the same set as the
    /// sequential pass produces, possibly in another order (reducers by
    /// round), which the reduction does not depend on: it orders reducers
    /// by leading column.  Columns and their order are the same.
    fn symbolic_par(
        &self,
        seeds: &[(usize, Vec<u32>)],
        alive: &[bool],
    ) -> (Vec<(usize, u128)>, Vec<u128>, Vec<Vec<u32>>) {
        const UNKNOWN: u32 = u32::MAX;
        let alive_idx: Vec<usize> = (0..self.lms.len()).filter(|&i| alive[i]).collect();
        let alive_lms: Vec<u128> = alive_idx.iter().map(|&i| self.lms[i]).collect();
        let mut ids: PkMap<u128, u32> = PkMap::default();
        let mut monos: Vec<u128> = Vec::new();
        let mut is_lead: Vec<bool> = Vec::new();
        let mut rows: Vec<Vec<u32>> = Vec::new();
        let mut extra: Vec<(usize, u128)> = Vec::new();
        let mut frontier: Vec<(usize, u128)> = seeds.iter().map(|(i, m)| (*i, pack(m))).collect();
        while !frontier.is_empty() {
            // the frontier rows' terms against the monomials known so far
            count_native(
                frontier
                    .iter()
                    .map(|&(i, _)| self.terms[i].len() as u64)
                    .sum(),
            );
            // a small round runs on this thread (unless `F4_FP_PAR_OLD=1`):
            // the same lookups, the same new monomials, the same order
            let spread = par_old() || frontier.len() >= sym_par_min_frontier();
            pp_add(PP_SYM_ROUNDS, 1);
            pp_add(PP_SYM_FRONTIER, frontier.len() as u64);
            if !spread {
                pp_add(PP_SYM_ROUNDS_SEQ, 1);
            }
            let known = &ids;
            let lookup = |&(idx, m): &(usize, u128)| -> Vec<u32> {
                self.terms[idx]
                    .iter()
                    .map(|&e| known.get(&(e + m)).copied().unwrap_or(UNKNOWN))
                    .collect()
            };
            let mut frows: Vec<Vec<u32>> = if spread {
                frontier.par_iter().map(lookup).collect()
            } else {
                frontier.iter().map(lookup).collect()
            };
            // the monomials not met before, deduplicated per thread first
            // (in the first round every term is new)
            let mut new: Vec<u128> = if !spread {
                let mut set = PkSet::<u128>::default();
                for (&(idx, m), row) in frontier.iter().zip(&frows) {
                    for (&e, &id) in self.terms[idx].iter().zip(row) {
                        if id == UNKNOWN {
                            set.insert(e + m);
                        }
                    }
                }
                set.into_iter().collect()
            } else {
                frontier
                    .par_iter()
                    .zip(&frows)
                    .fold(PkSet::<u128>::default, |mut set, (&(idx, m), row)| {
                        for (&e, &id) in self.terms[idx].iter().zip(row) {
                            if id == UNKNOWN {
                                set.insert(e + m);
                            }
                        }
                        set
                    })
                    .reduce(PkSet::<u128>::default, |mut a, b| {
                        if a.len() < b.len() {
                            return b.into_iter().fold(a, |mut b2, x| {
                                b2.insert(x);
                                b2
                            });
                        }
                        a.extend(b);
                        a
                    })
                    .into_iter()
                    .collect()
            };
            new.sort_unstable();
            let first_new = monos.len();
            for &x in &new {
                ids.insert(x, monos.len() as u32);
                monos.push(x);
                is_lead.push(false);
            }
            let known = &ids;
            let fix = |(row, &(idx, m)): (&mut Vec<u32>, &(usize, u128))| {
                for (id, &e) in row.iter_mut().zip(&self.terms[idx]) {
                    if *id == UNKNOWN {
                        *id = known[&(e + m)];
                    }
                }
            };
            if spread {
                frows.par_iter_mut().zip(&frontier).for_each(fix);
            } else {
                frows.iter_mut().zip(&frontier).for_each(fix);
            }
            for row in &frows {
                is_lead[row[0] as usize] = true;
            }
            rows.extend(frows);
            // the reducers of this round's new monomials: the next round
            let lead = &is_lead;
            let reducer_of = |id: usize| -> Option<(usize, u128)> {
                if lead[id] {
                    return None;
                }
                let mono = monos[id];
                let k = first_alive_divisor(&alive_lms, self.guard, mono);
                count_native(k.map_or(alive_idx.len(), |k| k + 1) as u64);
                k.map(|k| (alive_idx[k], mono - self.lms[alive_idx[k]]))
            };
            let spread_next =
                par_old() || (monos.len() - first_new) * alive_idx.len().max(1) >= PAR_WORK;
            let next: Vec<(usize, u128)> = if spread_next {
                (first_new..monos.len())
                    .into_par_iter()
                    .filter_map(reducer_of)
                    .collect()
            } else {
                (first_new..monos.len()).filter_map(reducer_of).collect()
            };
            extra.extend(next.iter().copied());
            frontier = next;
        }
        let mut order: Vec<(u128, u32)> = monos
            .iter()
            .enumerate()
            .map(|(id, &m)| (self.grevlex_key(m), id as u32))
            .collect();
        order.par_sort_unstable_by(|a, b| b.0.cmp(&a.0));
        let mut col_of_id = vec![0u32; order.len()];
        for (col, &(_, id)) in order.iter().enumerate() {
            col_of_id[id as usize] = col as u32;
        }
        rows.par_iter_mut().for_each(|row| {
            for x in row.iter_mut() {
                *x = col_of_id[*x as usize];
            }
        });
        let cols = order
            .into_iter()
            .map(|(_, id)| monos[id as usize])
            .collect();
        (extra, cols, rows)
    }

    /// Symbolic preprocessing over packed monomials, exactly as the
    /// unpacked loop does it (same queue order, same first alive divisor as
    /// reducer).  Returns the reducer rows `(element, multiplier)` it adds,
    /// the matrix's monomials in decreasing order, and every row's terms
    /// (the seeds', then the reducers') as column indices: each monomial is
    /// hashed once, when it is first met, and its column is read off the
    /// sort instead of a second lookup.
    fn symbolic(
        &self,
        seeds: &[(usize, Vec<u32>)],
        alive: &[bool],
        count: bool,
    ) -> (Vec<(usize, u128)>, Vec<u128>, Vec<Vec<u32>>) {
        struct Interned {
            ids: MonoTable,
            monos: Vec<u128>,
            done: Vec<bool>,
            queue: Vec<u32>,
        }
        impl Interned {
            #[inline]
            fn id(&mut self, x: u128) -> u32 {
                let next = self.monos.len() as u32;
                let id = self.ids.get_or_insert(x, next);
                if id == next {
                    self.monos.push(x);
                    self.done.push(false);
                    self.queue.push(id);
                }
                id
            }
        }
        let seeds: Vec<(usize, u128)> = seeds.iter().map(|(i, m)| (*i, pack(m))).collect();
        let mut seen: PkSet<(usize, u128)> = seeds.iter().copied().collect();
        // The table starts at a typical step's column count and doubles as
        // it fills.  (Sizing it from the seed rows' total terms, an upper
        // bound, cost more in clearing than the probes saved: the rows share
        // most of their monomials.)  The columns and rows are the same.
        let hint = if mono_hint_on() {
            SYMBOLIC_COLS_HINT.with(|h| h.get()).max(256)
        } else {
            256
        };
        let mut t = Interned {
            ids: MonoTable::with_capacity(hint),
            monos: Vec::with_capacity(hint),
            done: Vec::with_capacity(hint),
            queue: Vec::with_capacity(hint),
        };
        // `count`: charge the probes to the native-operation counter (the F4
        // steps do; the final interreduction never did and still does not)
        let count_native = |n: u64| {
            if count {
                count_native(n)
            }
        };
        let mut rows: Vec<Vec<u32>> = Vec::with_capacity(seeds.len());
        for &(idx, m) in &seeds {
            let row: Vec<u32> = self.terms[idx].iter().map(|&e| t.id(e + m)).collect();
            t.done[row[0] as usize] = true;
            count_native(row.len() as u64);
            rows.push(row);
        }
        let alive_idx: Vec<usize> = (0..self.lms.len()).filter(|&i| alive[i]).collect();
        // the alive leading monomials contiguous, for the reducer scan
        let alive_lms: Vec<u128> = alive_idx.iter().map(|&i| self.lms[i]).collect();
        let mut extra: Vec<(usize, u128)> = Vec::new();
        while let Some(id) = t.queue.pop() {
            if t.done[id as usize] {
                continue;
            }
            t.done[id as usize] = true;
            let mono = t.monos[id as usize];
            let found = first_alive_divisor(&alive_lms, self.guard, mono);
            count_native(found.map_or(alive_idx.len(), |k| k + 1) as u64);
            if let Some(idx) = found.map(|k| alive_idx[k]) {
                let m = mono - self.lms[idx];
                if seen.insert((idx, m)) {
                    let row: Vec<u32> = self.terms[idx].iter().map(|&e| t.id(e + m)).collect();
                    count_native(row.len() as u64);
                    rows.push(row);
                    extra.push((idx, m));
                }
            }
        }
        let mut order: Vec<(u128, u32)> = t
            .monos
            .iter()
            .enumerate()
            .map(|(id, &m)| (self.grevlex_key(m), id as u32))
            .collect();
        order.sort_unstable_by_key(|a| std::cmp::Reverse(a.0));
        let mut col_of_id = vec![0u32; order.len()];
        for (col, &(_, id)) in order.iter().enumerate() {
            col_of_id[id as usize] = col as u32;
        }
        for row in &mut rows {
            for x in row.iter_mut() {
                *x = col_of_id[*x as usize];
            }
        }
        if mono_hint_on() {
            SYMBOLIC_COLS_HINT.with(|h| h.set(t.monos.len()));
        }
        let cols = order
            .into_iter()
            .map(|(_, id)| t.monos[id as usize])
            .collect();
        (extra, cols, rows)
    }
}

thread_local! {
    /// The column count of this thread's last [`Packed::symbolic`] step: consecutive F4 steps have
    /// similar widths, so the next step's interning table starts at this size instead of growing
    /// (and rehashing) from 256.  Capacity never changes the ids, so the matrix is unchanged.
    static SYMBOLIC_COLS_HINT: std::cell::Cell<usize> = const { std::cell::Cell::new(256) };
}

/// `F4_FP_LAZY_POLY=0` builds every new basis element as a full `Poly` again.
fn lazy_poly_on() -> bool {
    lazy_poly_resolved() && !visit_accounting_active()
}

/// The environment-resolved value behind [`lazy_poly_on`].
fn lazy_poly_resolved() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_FP_LAZY_POLY").as_deref() != Ok("0"))
}

/// `F4_FP_MONO_HINT=0` restores the fixed 256-slot starting table.
fn mono_hint_on() -> bool {
    mono_hint_resolved() && !visit_accounting_active()
}

/// The environment-resolved value behind [`mono_hint_on`].
fn mono_hint_resolved() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_FP_MONO_HINT").as_deref() != Ok("0"))
}

/// The state a step starts from, kept while the step runs so an in-step
/// snapshot can write the checkpoint of its top.
struct StepTop {
    pairs: Vec<Pair>,
    steps: usize,
    max_rows: usize,
    max_cols: usize,
    degree_reached: u32,
    solving_degree: u32,
    learned: (u32, usize, usize),
    blocked_steps: usize,
    elapsed: Duration,
    ops: u64,
}

#[derive(Clone)]
struct Pair {
    i: usize,
    j: usize,
    lcm: Vec<u32>,
    /// `lcm` packed, when the run packs its monomials (else 0).
    lcm_p: u128,
    degree: u32,
}

/// The top bit of every 8-bit field of a packed monomial.
const PACKED_GUARD: u128 = 0x8080_8080_8080_8080_8080_8080_8080_8080;
/// The low bit of every field.
const PACKED_ONES: u128 = 0x0101_0101_0101_0101_0101_0101_0101_0101;

#[inline]
fn packed_divides(a: u128, b: u128) -> bool {
    ((b | PACKED_GUARD) - a) & PACKED_GUARD == PACKED_GUARD
}

/// Per field `max(a, b)`: the guard bit survives `(a | G) − b` exactly where
/// `a ≥ b`, and spreading it over its field selects `a` there.
#[inline]
fn packed_lcm(a: u128, b: u128) -> u128 {
    let ge = ((a | PACKED_GUARD) - b) & PACKED_GUARD;
    let sel = (ge >> 7) * 0xff;
    (a & sel) | (b & !sel)
}

/// No variable in both: the nonzero fields of `a` and `b` are disjoint.
#[inline]
fn packed_coprime(a: u128, b: u128) -> bool {
    let nz = |x: u128| ((x | PACKED_GUARD) - PACKED_ONES) & PACKED_GUARD;
    nz(a) & nz(b) == 0
}

/// Sum of the `n` 8-bit exponent fields of a packed monomial.
#[inline]
fn packed_degree(x: u128, n: usize) -> u32 {
    let mut d = 0u32;
    for i in 0..n {
        d += ((x >> (8 * i)) & 0xff) as u32;
    }
    d
}

/// Packed Gebauer–Möller UPDATE with no visit-accounting traffic.  Used by
/// the default (accounting-off) F4 path where each F4 step can add hundreds
/// of basis elements and the generic `gm_update` spent most of the basis-
/// update phase on criterion B / M / F.  Criterion F among equal lcms keeps
/// the last candidate (same as the sequential generic path).
fn gm_update_packed(
    h: u128,
    lms: &[u128],
    pairs: &mut Vec<Pair>,
    above: &mut Vec<Pair>,
    alive: &mut [bool],
    k: usize,
    gm: bool,
    limits: Option<&F4ResourceLimits>,
    deadline: Option<Instant>,
) -> Result<Vec<(usize, u128)>, F4Stop> {
    let keep = |pr: &Pair| {
        let l = pr.lcm_p;
        !packed_divides(h, l) || packed_lcm(lms[pr.i], h) == l || packed_lcm(lms[pr.j], h) == l
    };
    if gm {
        pairs.retain(keep);
        above.retain(keep);
    }
    if let Some(limits) = limits {
        limits.check(
            "critical_pairs",
            "pairs",
            pairs
                .len()
                .checked_add(above.len())
                .and_then(|n| n.checked_add(alive.iter().take(k).filter(|&&a| a).count())),
            limits.max_pairs,
        )?;
    }
    let alive_idx: Vec<usize> = (0..k).filter(|&i| alive[i]).collect();
    if deadline.is_some_and(|d| Instant::now() > d) {
        return Err(F4Stop::Deadline);
    }
    // (basis index, lcm(h, lm_i), coprime, dies)
    let cand: Vec<(usize, u128, bool, bool)> = if alive_idx.len() >= 256 {
        alive_idx
            .par_iter()
            .map(|&i| {
                let lmi = lms[i];
                (
                    i,
                    packed_lcm(h, lmi),
                    packed_coprime(h, lmi),
                    packed_divides(h, lmi),
                )
            })
            .collect()
    } else {
        alive_idx
            .iter()
            .map(|&i| {
                let lmi = lms[i];
                (
                    i,
                    packed_lcm(h, lmi),
                    packed_coprime(h, lmi),
                    packed_divides(h, lmi),
                )
            })
            .collect()
    };
    for &(i, _, _, dies) in &cand {
        if dies {
            alive[i] = false;
        }
    }
    let mut kept = vec![true; cand.len()];
    if gm {
        // Parallel-safe M/F: among equal lcms keep the last index (matches
        // the sequential generic UPDATE).  A snapshot of `kept` is wrong for
        // equals — both would drop — so equal-lcm ties use index order.
        if cand.len() >= 256 {
            let dominated: Vec<bool> = (0..cand.len())
                .into_par_iter()
                .map(|a| {
                    if cand[a].2 {
                        return false;
                    }
                    let a_lcm = cand[a].1;
                    for b in 0..cand.len() {
                        if b == a {
                            continue;
                        }
                        let b_lcm = cand[b].1;
                        if !packed_divides(b_lcm, a_lcm) {
                            continue;
                        }
                        if b_lcm != a_lcm || b > a {
                            return true;
                        }
                    }
                    false
                })
                .collect();
            for (k, d) in kept.iter_mut().zip(dominated) {
                if d {
                    *k = false;
                }
            }
        } else {
            for a in 0..cand.len() {
                if deadline.is_some_and(|d| Instant::now() > d) {
                    return Err(F4Stop::Deadline);
                }
                if cand[a].2 {
                    continue;
                }
                let mut dominated = false;
                for b in 0..cand.len() {
                    if b == a || !kept[b] {
                        continue;
                    }
                    if packed_divides(cand[b].1, cand[a].1) {
                        dominated = true;
                        break;
                    }
                }
                if dominated {
                    kept[a] = false;
                }
            }
        }
    }
    Ok(cand
        .into_iter()
        .zip(kept)
        .filter(|((_, _, cp, _), keep)| !cp && *keep)
        .map(|((i, l, _, _), _)| (i, l))
        .collect())
}

/// The Gebauer–Möller update for a new leading monomial `h` (Becker and
/// Weispfenning's UPDATE), over any monomial representation: criterion B
/// on the pending pairs (and those held above the degree bound), the
/// `alive` flags of elements `h` makes redundant, and the new pairs
/// `(g, lcm)` that survive criteria M and F and the product criterion
/// (all of them, bar the coprime ones, when `gm` is off).
#[allow(clippy::too_many_arguments)]
fn gm_update<K: PartialEq>(
    h: &K,
    lm: impl Fn(usize) -> K,
    pairs: &mut Vec<Pair>,
    above: &mut Vec<Pair>,
    pair_lcm: impl Fn(&Pair) -> K,
    alive: &mut [bool],
    k: usize,
    gm: bool,
    div: impl Fn(&K, &K) -> bool,
    lcmf: impl Fn(&K, &K) -> K,
    coprime: impl Fn(&K, &K) -> bool,
    limits: Option<&F4ResourceLimits>,
    deadline: Option<Instant>,
    account: VisitHelperAccount<'_>,
) -> Result<Vec<(usize, K)>, F4Stop> {
    macro_rules! account_or_stop {
        ($control:expr) => {
            if $control.stopped() {
                return Err(F4Stop::Accounting);
            }
        };
    }
    // bitop/v1: criterion B tests every held pair (a divisibility and two
    // lcm compares, a packed monomial being two words each), every alive
    // element gets a divisibility, coprimality and lcm, and criteria M/F
    // compare candidate pairs (charged at the quadratic bound)
    let held = pairs.len().checked_add(above.len());
    let legacy_words = if gm {
        held.unwrap_or(usize::MAX).saturating_mul(6)
    } else {
        0
    }
    .saturating_add(k.saturating_mul(6));
    let checked_words = held
        .and_then(|held| if gm { held.checked_mul(6) } else { Some(0) })
        .and_then(|held_words| {
            k.checked_mul(6)
                .and_then(|alive_words| held_words.checked_add(alive_words))
        });
    if checked_words.is_none() {
        account_or_stop!(account.checked_arithmetic_block(
            "counter_overflow",
            Some("word_operations"),
            "checked GM held/alive word estimate overflowed usize",
        ));
    }
    let charged_words = checked_words.unwrap_or(legacy_words);
    account_or_stop!(account.charge_usize(VisitAccountingCounter::WordOperations, charged_words));
    super::jv_bitops::words(u64::try_from(charged_words).unwrap_or(u64::MAX));
    if held.is_none() {
        account_or_stop!(account.checked_arithmetic_block(
            "counter_overflow",
            Some("word_operations"),
            "held-pair population overflowed usize",
        ));
    }
    if gm {
        if let Some(held) = held {
            account_or_stop!(account.charge_usize(VisitAccountingCounter::DivisibilityTests, held));
            account_or_stop!(account.charge_product(VisitAccountingCounter::Comparisons, held, 2));
        }
        // Criterion B: an old pair (g1, g2) whose lcm `h` divides is covered
        // by (g1, h) and (h, g2) unless one of those has the same lcm.  Pairs
        // held above the degree bound are tested too: a pair the criterion
        // retires was never needed.
        let keep = |pr: &Pair| {
            let l = pair_lcm(pr);
            !div(h, &l) || lcmf(&lm(pr.i), h) == l || lcmf(&lm(pr.j), h) == l
        };
        pairs.retain(|pr| keep(pr));
        above.retain(|pr| keep(pr));
    }
    if let Some(limits) = limits {
        limits.check(
            "critical_pairs",
            "pairs",
            pairs
                .len()
                .checked_add(above.len())
                .and_then(|n| n.checked_add(alive.iter().take(k).filter(|&&a| a).count())),
            limits.max_pairs,
        )?;
    }
    // the new pairs (h, g) with every alive g
    let mut cand: Vec<(usize, K, bool)> = Vec::new();
    for i in 0..k {
        if deadline.is_some_and(|d| Instant::now() > d) {
            return Err(F4Stop::Deadline);
        }
        if !alive[i] {
            continue;
        }
        account_or_stop!(account.charge(VisitAccountingCounter::CriticalPairCandidates, 1));
        account_or_stop!(account.charge(VisitAccountingCounter::DivisibilityTests, 1));
        let lmi = lm(i);
        if div(h, &lmi) {
            // `basis[i]` is redundant in the final basis, but its pair with
            // the new element must still be processed (Buchberger's
            // criterion is about the generating set, not the reduced one);
            // only its role as an output element ends here.
            alive[i] = false;
        }
        let cp = coprime(h, &lmi);
        cand.push((i, lcmf(h, &lmi), cp));
    }
    let mut kept = vec![true; cand.len()];
    if gm {
        match cand
            .len()
            .checked_mul(cand.len())
            .and_then(|n| n.checked_mul(2))
            .and_then(|n| u64::try_from(n).ok())
        {
            Some(words) => {
                account_or_stop!(account.charge(VisitAccountingCounter::WordOperations, words));
                super::jv_bitops::words(words);
            }
            None => account_or_stop!(account.checked_arithmetic_block(
                "counter_overflow",
                Some("word_operations"),
                "quadratic critical-pair comparison bound overflowed",
            )),
        }
        // Criteria M and F: drop (h, g1) when another pair (h, g2) still
        // standing has an lcm dividing its own; of several with equal lcms
        // the last one stays.  A coprime pair is never dropped here (it may
        // drop others) and never kept below.
        for a in 0..cand.len() {
            if deadline.is_some_and(|d| Instant::now() > d) {
                return Err(F4Stop::Deadline);
            }
            if cand[a].2 {
                continue;
            }
            let mut dominated = false;
            for b in 0..cand.len() {
                if b == a || !kept[b] {
                    continue;
                }
                account_or_stop!(account.charge(VisitAccountingCounter::DivisibilityTests, 1));
                if div(&cand[b].1, &cand[a].1) {
                    dominated = true;
                    break;
                }
            }
            if dominated {
                kept[a] = false;
            }
        }
    }
    let selected: Vec<_> = cand
        .into_iter()
        .zip(kept)
        .filter(|((_, _, cp), keep)| !cp && *keep)
        .map(|((i, l, _), _)| (i, l))
        .collect();
    Ok(selected)
}

fn lcm(a: &[u32], b: &[u32]) -> Vec<u32> {
    a.iter().zip(b).map(|(x, y)| *x.max(y)).collect()
}

/// Whether new pairs pass the Gebauer–Möller criteria (Buchberger's chain
/// criterion as criteria B, M and F) on top of the product criterion.  On
/// `quad_n9_p65521` the basis is complete at degree 10 and every later step
/// only reduces redundant pairs to zero.  `F4_FP_GM=0` keeps the product
/// criterion alone, as a same-binary control; the reduced basis is the same.
fn gebauer_moeller() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_FP_GM").as_deref() != Ok("0"))
}

/// Rows × columns of remaining elimination work below which a pivot's
/// elimination runs on one thread: under it, rayon's dispatch costs more
/// than the arithmetic it spreads.
const PAR_WORK: usize = 1 << 15;

/// `F4_FP_PAR_OLD=1` restores the thread dispatch as it was before the
/// f4-parallel lead: `B'` in 64-row blocks gated by their width, with the
/// in-block finish on one thread; 64-row pair blocks behind the rows ×
/// columns gate; round-parallel symbolic preprocessing from 64 seed rows
/// with every round spread.  A same-binary control; results and counted
/// row operations are the same either way.
fn par_old() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_FP_PAR_OLD").as_deref() == Ok("1"))
}

/// A tunable threshold read once from the environment.
fn par_env(cell: &'static std::sync::OnceLock<usize>, name: &str, default: usize) -> usize {
    *cell.get_or_init(|| {
        std::env::var(name)
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(default)
    })
}

/// Seed rows a step needs before symbolic preprocessing is spread over
/// threads (`F4_FP_PAR_SYM_SEEDS`).
fn sym_par_min_seeds() -> usize {
    static C: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    par_env(&C, "F4_FP_PAR_SYM_SEEDS", 1024)
}

/// Frontier rows a round of [`Packed::symbolic_par`] needs before it is
/// spread over threads (`F4_FP_PAR_SYM_FRONTIER`); a smaller round runs
/// the same computation on the calling thread.
fn sym_par_min_frontier() -> usize {
    static C: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    par_env(&C, "F4_FP_PAR_SYM_FRONTIER", 256)
}

/// Multiply-adds the `B'` build needs before it is split into column
/// tiles over threads (`F4_FP_PAR_FL_WORK`).
fn fl_par_min_work() -> usize {
    static C: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    // Default 256 Ki: on NTT m=3 t=5 @4t matched A/B preferred 1<<18 over
    // the prior 1<<17 (~50–150 ms with FL_TILES=6).
    par_env(&C, "F4_FP_PAR_FL_WORK", 1 << 18)
}

/// Column tiles per thread of the `B'` build (`F4_FP_PAR_FL_TILES`).
/// Default 8: on NTT m=3 t=5 @4t with inblock=32Ki matched A/B preferred
/// 8 over 6 (~30–50 ms; cool med ~3550 / gap ~36 ms to ≥5×); override
/// with the env.
fn fl_tiles_per_thread() -> usize {
    static C: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    par_env(&C, "F4_FP_PAR_FL_TILES", 8).max(1)
}

/// How `B'` is built: by column tiles ([`bprime_tiled`]) or by row blocks
/// with a column-tiled in-block finish.  `F4_FP_PAR_FL_MODE=tiles` or
/// `=rows` forces one; by default the tiles are used with more than one
/// thread while `B'` has at most [`FL_TILES_MAX_ENTRIES`] entries (they hold
/// a second copy of `B'` until it is assembled into rows).  On one thread
/// the row blocks run: the old serial build, without per-tile overhead.
fn fl_mode_tiles(entries: usize) -> bool {
    static MODE: std::sync::OnceLock<u8> = std::sync::OnceLock::new();
    match *MODE.get_or_init(|| match std::env::var("F4_FP_PAR_FL_MODE").as_deref() {
        Ok("tiles") => 1,
        Ok("rows") => 2,
        _ => 0,
    }) {
        1 => true,
        2 => false,
        _ => rayon::current_num_threads() > 1 && entries <= FL_TILES_MAX_ENTRIES,
    }
}

/// Most entries of `B'` (4 bytes each) built by column tiles by default.
const FL_TILES_MAX_ENTRIES: usize = 1 << 26;

/// In-block multiply-adds a `B'` row block needs before its finish is
/// split into column tiles over threads (`F4_FP_PAR_FL_INBLOCK`).
fn fl_inblock_par_work() -> usize {
    static C: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    // Default 16 Ki: on NTT m=3 t=5 @4t matched A/B preferred 1<<14 over
    // 1<<15 (~4.98× cool med / gap ~14 ms to ≥5×; best ~5.15×).
    par_env(&C, "F4_FP_PAR_FL_INBLOCK", 1 << 14)
}

/// `F4_FP_PAR_PROF=1`: count the row operations of every reduction section
/// by how it ran (spread over threads or on one thread) and print the
/// tallies of each F4 run to stderr.  A diagnostic: it changes no result.
fn par_prof() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_FP_PAR_PROF").as_deref() == Ok("1"))
}

const PP_N: usize = 40;
static PAR_PROF: [AtomicU64; PP_N] = [const { AtomicU64::new(0) }; PP_N];
const PP_NAMES: [&str; PP_N] = [
    "sym_seq_steps",     // 0
    "sym_par_steps",     // 1
    "sym_rounds",        // 2
    "sym_rounds_seq",    // 3
    "sym_frontier_sum",  // 4
    "sym_seeds_sum",     // 5
    "flb_old_par_ops",   // 6  against_finished, spread
    "flb_old_ser_ops",   // 7  against_finished, one thread (small block)
    "flb_old_inblock",   // 8  in-block finish, one thread
    "flb_tile_par_ops",  // 9
    "flb_tile_ser_ops",  // 10
    "pairs_par_ops",     // 11
    "pairs_ser_ops",     // 12
    "casc_par_ops",      // 13
    "casc_ser_ops",      // 14
    "def_chunk_par_ops", // 15
    "def_chunk_ser_ops", // 16
    "def_store_ops",     // 17 one thread
    "def_back_par_ops",  // 18
    "def_back_ser_ops",  // 19
    "def_chunks",        // 20
    "fl_steps",          // 21
    "casc_steps",        // 22
    "flb_tiles",         // 23
    "flb_ns",            // 24
    "pairs_ns",          // 25
    "casc_ns",           // 26
    "def_ns",            // 27
    "def_store_ns",      // 28
    "sym_ns",            // 29
    "ir_sym_ns",         // 30
    "ir_red_ns",         // 31
    "def_store_checks",  // 32 coefficient reductions in the store pass
    "flb_par_dispatch",  // 33
    "def_rows",          // 34
    "def_rank",          // 35
    "fl_reducers",       // 36
    "fl_free_cols_sum",  // 37
    "pair_rows_sum",     // 38
    "flb_inblock_par",   // 39 in-block finish, column tiles
];
const PP_SYM_SEQ: usize = 0;
const PP_SYM_PAR: usize = 1;
const PP_SYM_ROUNDS: usize = 2;
const PP_SYM_ROUNDS_SEQ: usize = 3;
const PP_SYM_FRONTIER: usize = 4;
const PP_SYM_SEEDS: usize = 5;
const PP_FLB_OLD_PAR: usize = 6;
const PP_FLB_OLD_SER: usize = 7;
const PP_FLB_OLD_INBLOCK: usize = 8;
const PP_FLB_TILE_PAR: usize = 9;
const PP_FLB_TILE_SER: usize = 10;
const PP_PAIRS_PAR: usize = 11;
const PP_PAIRS_SER: usize = 12;
const PP_CASC_PAR: usize = 13;
const PP_CASC_SER: usize = 14;
const PP_DEF_CHUNK_PAR: usize = 15;
const PP_DEF_CHUNK_SER: usize = 16;
const PP_DEF_STORE: usize = 17;
const PP_DEF_BACK_PAR: usize = 18;
const PP_DEF_BACK_SER: usize = 19;
const PP_DEF_CHUNKS: usize = 20;
const PP_FL_STEPS: usize = 21;
const PP_CASC_STEPS: usize = 22;
const PP_FLB_TILES: usize = 23;
const PP_FLB_NS: usize = 24;
const PP_PAIRS_NS: usize = 25;
const PP_CASC_NS: usize = 26;
const PP_DEF_NS: usize = 27;
const PP_DEF_STORE_NS: usize = 28;
const PP_SYM_NS: usize = 29;
const PP_IR_SYM_NS: usize = 30;
const PP_IR_RED_NS: usize = 31;
const PP_DEF_STORE_CHECKS: usize = 32;
const PP_FLB_DISPATCH: usize = 33;
const PP_DEF_ROWS: usize = 34;
const PP_DEF_RANK: usize = 35;
const PP_FL_REDUCERS: usize = 36;
const PP_FL_FREE: usize = 37;
const PP_PAIR_ROWS: usize = 38;
const PP_FLB_INBLOCK_PAR: usize = 39;

#[inline]
fn pp_add(i: usize, n: u64) {
    if par_prof() {
        PAR_PROF[i].fetch_add(n, AtomicOrdering::Relaxed);
    }
}

/// The process-wide row-operation counter, for the profile's deltas.
#[inline]
fn pp_ops() -> u64 {
    // Profile deltas call this often; only flush this thread.  Full-pool
    // drain happens in [`field_ops_now`] for the report total.
    flush_field_ops_buf();
    FIELD_OPS.load(AtomicOrdering::Relaxed)
}

#[inline]
fn pp_ns(t: Instant) -> u64 {
    if !par_prof() {
        return 0;
    }
    t.elapsed().as_nanos() as u64
}

/// Print and clear the profile tallies (only under `F4_FP_PAR_PROF=1`).
fn pp_dump(label: &str) {
    if !par_prof() {
        return;
    }
    let mut s = format!("f4par {label} threads={}", rayon::current_num_threads());
    for (i, name) in PP_NAMES.iter().enumerate() {
        let v = PAR_PROF[i].swap(0, AtomicOrdering::Relaxed);
        if v != 0 {
            s.push_str(&format!(" {name}={v}"));
        }
    }
    eprintln!("{s}");
}

/// Prints the profile of an F4 run however it returns.
struct PpGuard;
impl Drop for PpGuard {
    fn drop(&mut self) {
        pp_dump("final");
    }
}

/// Subtract `f · pivot` from `row` over the columns `from..`, with
/// `f = row[col]`.  `p < 2³²`, so `x + (p − f)·y < 2⁶⁴` fits a `u64`
/// and one Barrett reduction replaces the `u128` remainder of [`mulmod`].
/// Returns the multiply-subtracts done; [`eliminate_rows`] counts them.
#[inline]
fn eliminate(row: &mut [u64], pivot: &[u64], col: usize, fp: Barrett) -> usize {
    let f = row[col];
    if f == 0 {
        return 0;
    }
    let neg = fp.p - f;
    let mut ops = 0usize;
    for (x, &y) in row[col..].iter_mut().zip(&pivot[col..]) {
        if y != 0 {
            *x = fp.reduce(*x + neg * y);
            ops += 1;
        }
    }
    ops
}

/// A pivot row's non-zero entries from `col` on, as `(column, value)`, when
/// they are at most a quarter of the tail; `None` for a denser tail, which
/// [`eliminate`] scans as it is.  Computed once for the pivot, it saves
/// every row below (or above) it the test of each zero entry.
fn sparse_tail(pivot: &[u64], col: usize) -> Option<Vec<(u32, u64)>> {
    let tail = &pivot[col..];
    if tail.len() < 32 || pivot.len() > u32::MAX as usize {
        return None;
    }
    let nnz = tail.iter().filter(|&&y| y != 0).count();
    if nnz > tail.len() / 4 {
        return None;
    }
    Some(
        tail.iter()
            .enumerate()
            .filter(|&(_, &y)| y != 0)
            .map(|(j, &y)| ((col + j) as u32, y))
            .collect(),
    )
}

/// [`eliminate`] by a pivot given as its non-zero entries
/// ([`sparse_tail`]): the same entries are updated, in the same order, and
/// the same row operations are returned.
#[inline]
fn eliminate_sparse(row: &mut [u64], nz: &[(u32, u64)], col: usize, fp: Barrett) -> usize {
    let f = row[col];
    if f == 0 {
        return 0;
    }
    let neg = fp.p - f;
    for &(j, y) in nz {
        let x = &mut row[j as usize];
        *x = fp.reduce(*x + neg * y);
    }
    nz.len()
}

/// [`sparse_tail`] for 32-bit deferred pivots: pack `(column, value)` when
/// the nonzero density of the tail is at most 1/4.  Used by the deferred
/// RREF so each sparse pivot is walked once per row instead of as a dense
/// SIMD update of mostly zeros.
fn sparse_tail_u32(pivot: &[u32], col: usize) -> Option<Box<[(u32, u32)]>> {
    // Default dens ≤ 1/4; override numerator/denominator with
    // `F4_FP_SPARSE_DEF_NUM` / `F4_FP_SPARSE_DEF_DEN` for matched A/B.
    sparse_tail_u32_thresh(pivot, col, sparse_def_num(), sparse_def_den())
}

fn sparse_def_num() -> usize {
    static C: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *C.get_or_init(|| {
        std::env::var("F4_FP_SPARSE_DEF_NUM")
            .ok()
            .and_then(|v| v.parse().ok())
            .filter(|&n| (1..=8).contains(&n))
            .unwrap_or(1)
    })
}

fn sparse_def_den() -> usize {
    static C: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *C.get_or_init(|| {
        std::env::var("F4_FP_SPARSE_DEF_DEN")
            .ok()
            .and_then(|v| v.parse().ok())
            .filter(|&n| (1..=16).contains(&n))
            .unwrap_or(4)
    })
}

/// Pack `(column, value)` when nnz/tail ≤ `num/den`.
fn sparse_tail_u32_thresh(
    pivot: &[u32],
    col: usize,
    num: usize,
    den: usize,
) -> Option<Box<[(u32, u32)]>> {
    let tail = &pivot[col..];
    if tail.len() < 32 || pivot.len() > u32::MAX as usize || den == 0 {
        return None;
    }
    let nnz = tail.iter().filter(|&&y| y != 0).count();
    if nnz.saturating_mul(den) > tail.len().saturating_mul(num) {
        return None;
    }
    Some(
        tail.iter()
            .enumerate()
            .filter(|&(_, &y)| y != 0)
            .map(|(j, &y)| ((col + j) as u32, y))
            .collect::<Vec<_>>()
            .into_boxed_slice(),
    )
}

/// Lazy accumulator update by a sparse pivot: same products as dense
/// [`add_lazy`] on the nonzero entries only (zeros contribute nothing).
#[inline]
fn add_lazy_sparse(acc: &mut [u64], nz: &[(u32, u32)], factor: u64) {
    let mut i = 0;
    while i + 4 <= nz.len() {
        let (j0, y0) = nz[i];
        let (j1, y1) = nz[i + 1];
        let (j2, y2) = nz[i + 2];
        let (j3, y3) = nz[i + 3];
        acc[j0 as usize] += factor * u64::from(y0);
        acc[j1 as usize] += factor * u64::from(y1);
        acc[j2 as usize] += factor * u64::from(y2);
        acc[j3 as usize] += factor * u64::from(y3);
        i += 4;
    }
    while i < nz.len() {
        let (j, y) = nz[i];
        acc[j as usize] += factor * u64::from(y);
        i += 1;
    }
    count_ops(nz.len());
}

fn sparse_deferred_enabled() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_FP_SPARSE_DEFERRED").as_deref() != Ok("0"))
}

fn sparse_bprime_enabled() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_FP_SPARSE_BPRIME").as_deref() != Ok("0"))
}

fn sparse_bp_num() -> usize {
    static C: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    // Default dens ≤ 1/2.  #5595 briefly set 2/5; post-merge interleaved
    // recheck preferred 1/2 (~70 ms).  Override with F4_FP_SPARSE_BP_*.
    *C.get_or_init(|| {
        std::env::var("F4_FP_SPARSE_BP_NUM")
            .ok()
            .and_then(|v| v.parse().ok())
            .filter(|&n| (1..=8).contains(&n))
            .unwrap_or(1)
    })
}

fn sparse_bp_den() -> usize {
    static C: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *C.get_or_init(|| {
        std::env::var("F4_FP_SPARSE_BP_DEN")
            .ok()
            .and_then(|v| v.parse().ok())
            .filter(|&n| (1..=16).contains(&n))
            .unwrap_or(2)
    })
}

/// Bottom-up sequential deferred back-substitution: each later pivot is
/// already fully reduced (and often sparser) before it is applied.  Default
/// off — parallel back-sub wins when later pivots stay dense; opt in with
/// `F4_FP_BACK_BOTTOM=1`.
fn deferred_back_bottom_up() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_FP_BACK_BOTTOM").as_deref() == Ok("1"))
}

/// As [`eliminate`], on narrow rows; returns the row operations.
#[inline]
fn eliminate32(row: &mut [u32], pivot: &[u32], col: usize, fp: Barrett32) -> usize {
    let f = row[col];
    if f == 0 {
        return 0;
    }
    let neg = fp.p - f;
    for (x, &y) in row[col..].iter_mut().zip(&pivot[col..]) {
        *x = fp.reduce(*x + neg * y);
    }
    row.len() - col
}

/// Run `elim` on every row, in parallel when `parallel`, and add the row
/// operations it returns to the counters once per task instead of once
/// per row (assessment 2026-11-10, R3).  A rayon `fold` hands each split's
/// sum to `count_ops` on the thread that reduced those rows, so the
/// process total ([`FIELD_OPS`]), every thread's total
/// (`F4_FP_THREAD_OPS=1`) and the `jv_bitops` tally (a row with no work
/// adds nothing either way) are exactly what the per-row calls gave.
#[inline]
fn eliminate_rows<R: Send>(
    rows: &mut [R],
    parallel: bool,
    elim: impl Fn(&mut R) -> usize + Sync + Send,
) {
    if parallel {
        rows.par_iter_mut()
            .fold(|| 0usize, |ops, row| ops + elim(row))
            .for_each(count_ops);
    } else {
        count_ops(rows.iter_mut().map(elim).sum());
    }
}

fn rref32(
    rows: &mut Vec<Vec<u32>>,
    fp: Barrett32,
    deadline: Option<Instant>,
) -> Option<Vec<usize>> {
    let n_cols = rows.first().map_or(0, |r| r.len());
    let mut pivots = Vec::new();
    let mut pr = 0usize;
    for c in 0..n_cols {
        if pr >= rows.len() {
            break;
        }
        if c % 32 == 0 && deadline.is_some_and(|d| Instant::now() > d) {
            return None;
        }
        let found = (pr..rows.len()).find(|&r| rows[r][c] != 0);
        count_words(found.map_or(rows.len(), |r| r + 1) as u64 - pr as u64);
        let Some(r) = found else {
            continue;
        };
        rows.swap(pr, r);
        let inv = invmod(rows[pr][c] as u64, fp.p as u64) as u32;
        for x in &mut rows[pr][c..] {
            *x = fp.reduce(*x * inv);
        }
        count_ops(n_cols - c);
        count_norm(n_cols - c);
        let (head, tail) = rows.split_at_mut(pr + 1);
        let prow = &head[pr];
        let parallel = tail.len() * (n_cols - c) > PAR_WORK;
        eliminate_rows(tail, parallel, |row| eliminate32(row, prow, c, fp));
        pivots.push(c);
        pr += 1;
    }
    rows.truncate(pr);
    for i in (1..pr).rev() {
        if deadline.is_some_and(|d| Instant::now() > d) {
            return None;
        }
        let c = pivots[i];
        let (head, tail) = rows.split_at_mut(i);
        let prow = &tail[0];
        let parallel = head.len() * (n_cols - c) > PAR_WORK;
        eliminate_rows(head, parallel, |row| eliminate32(row, prow, c, fp));
    }
    Some(pivots)
}

#[inline(always)]
fn add_lazy_scalar(acc: &mut [u64], pivot: &[u32], from: usize, factor: u64) {
    for (x, &y) in acc[from..].iter_mut().zip(&pivot[from..]) {
        *x += factor * u64::from(y);
    }
}

/// Four bounded 32-bit products accumulated in 64-bit lanes. The caller's
/// existing normalization interval proves these additions cannot overflow.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn add_lazy_avx2(acc: &mut [u64], pivot: &[u32], from: usize, factor: u64) {
    use std::arch::x86_64::{
        __m128i, __m256i, _mm256_add_epi64, _mm256_cvtepu32_epi64, _mm256_loadu_si256,
        _mm256_mul_epu32, _mm256_set1_epi64x, _mm256_storeu_si256, _mm_loadu_si128,
    };
    let (acc, pivot) = (&mut acc[from..], &pivot[from..]);
    let multiplier = _mm256_set1_epi64x(factor as i64);
    let mut i = 0;
    while i + 4 <= acc.len() {
        // SAFETY: the loop bounds cover four u32 pivot entries and four
        // u64 accumulator entries; both intrinsics accept unaligned data.
        let values = unsafe { _mm_loadu_si128(pivot.as_ptr().add(i) as *const __m128i) };
        let wide = _mm256_cvtepu32_epi64(values);
        let products = _mm256_mul_epu32(wide, multiplier);
        let current = unsafe { _mm256_loadu_si256(acc.as_ptr().add(i) as *const __m256i) };
        let updated = _mm256_add_epi64(current, products);
        unsafe { _mm256_storeu_si256(acc.as_mut_ptr().add(i) as *mut __m256i, updated) };
        i += 4;
    }
    for (x, &y) in acc[i..].iter_mut().zip(&pivot[i..]) {
        *x += factor * u64::from(y);
    }
}

/// Eight bounded 32-bit products accumulated in 64-bit lanes. The same
/// 256-update normalization interval used by the scalar and AVX2 paths
/// bounds every lane before it is reduced.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f")]
unsafe fn add_lazy_avx512(acc: &mut [u64], pivot: &[u32], from: usize, factor: u64) {
    use std::arch::x86_64::{
        __m256i, __m512i, _mm256_loadu_si256, _mm512_add_epi64, _mm512_cvtepu32_epi64,
        _mm512_loadu_si512, _mm512_mul_epu32, _mm512_set1_epi64, _mm512_storeu_si512,
    };
    let (acc, pivot) = (&mut acc[from..], &pivot[from..]);
    let multiplier = _mm512_set1_epi64(factor as i64);
    let mut i = 0;
    while i + 8 <= acc.len() {
        // SAFETY: the loop bounds cover eight pivot and accumulator entries;
        // both loads and the store accept unaligned pointers.
        let values = unsafe { _mm256_loadu_si256(pivot.as_ptr().add(i) as *const __m256i) };
        let wide = _mm512_cvtepu32_epi64(values);
        let products = _mm512_mul_epu32(wide, multiplier);
        let current = unsafe { _mm512_loadu_si512(acc.as_ptr().add(i) as *const __m512i) };
        let updated = _mm512_add_epi64(current, products);
        unsafe { _mm512_storeu_si512(acc.as_mut_ptr().add(i) as *mut __m512i, updated) };
        i += 8;
    }
    for (x, &y) in acc[i..].iter_mut().zip(&pivot[i..]) {
        *x += factor * u64::from(y);
    }
}

/// Zero selects scalar accumulation, one AVX2, two AVX-512F.  The widest
/// vector path the CPU has is the default, since the Faugère–Lachartre
/// step runs its dense updates through this kernel (`f4_fp_bench 2 large`
/// on an AVX-512 host: quad_n9 6.7 s with AVX-512, 7.2 s with AVX2, 8.5 s
/// scalar); `F4_FP_LAZY_SIMD=0` forces scalar, `F4_FP_LAZY_AVX2=1` forces
/// AVX2 and `F4_FP_LAZY_AVX512=1` AVX-512, as before.
fn lazy_simd_kind() -> u8 {
    #[cfg(target_arch = "x86_64")]
    {
        static KIND: std::sync::OnceLock<u8> = std::sync::OnceLock::new();
        *KIND.get_or_init(|| {
            let avx2 = std::arch::is_x86_feature_detected!("avx2");
            let avx512 = avx2 && std::arch::is_x86_feature_detected!("avx512f");
            if std::env::var("F4_FP_LAZY_SIMD").as_deref() == Ok("0") {
                0
            } else if std::env::var("F4_FP_LAZY_AVX512").as_deref() == Ok("1") && avx512 {
                2
            } else if std::env::var("F4_FP_LAZY_AVX2").as_deref() == Ok("1") && avx2 {
                1
            } else if avx512 {
                2
            } else if avx2 {
                1
            } else {
                0
            }
        })
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        0
    }
}

#[inline]
fn add_lazy(acc: &mut [u64], pivot: &[u32], from: usize, factor: u64, simd: u8) {
    debug_assert_eq!(acc.len(), pivot.len());
    #[cfg(target_arch = "x86_64")]
    if simd == 0 {
        add_lazy_scalar(acc, pivot, from, factor);
    } else if simd == 2 {
        // SAFETY: `lazy_simd_kind` verified AVX-512F and AVX2.
        unsafe { add_lazy_avx512(acc, pivot, from, factor) };
    } else {
        // SAFETY: `lazy_simd_kind` verified AVX2 before this call.
        unsafe { add_lazy_avx2(acc, pivot, from, factor) };
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        let _ = simd;
        add_lazy_scalar(acc, pivot, from, factor);
    }
    count_ops(acc.len() - from);
}

#[inline]
fn normalize_lazy(acc: &mut [u64], fp: Barrett) {
    normalize_lazy_from(acc, 0, fp);
}

/// Barrett-reduce `acc[from..]` only.  Deferred pivots walk left-to-right, so
/// once columns left of `from` are finished they stay untouched — skipping
/// them cuts normalize cost on wide NTT rows (~10k cols).
#[inline]
fn normalize_lazy_from(acc: &mut [u64], from: usize, fp: Barrett) {
    reduce_u64_slice_barrett(&mut acc[from..], fp);
}

/// Barrett-reduce a `u64` slice.  Unrolled by 8 so independent
/// multiplies overlap on wide NTT store/normalize paths.
#[inline]
fn barrett_skip_reduced() -> bool {
    // Default on: skip Barrett when `x < p`.  `F4_FP_BARRETT_SKIP=0` restores
    // the always-multiply path for matched A/B.
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_FP_BARRETT_SKIP").as_deref() != Ok("0"))
}

fn reduce_u64_slice_barrett(xs: &mut [u64], fp: Barrett) {
    // Manual software pipelining: compute q's, then r's, to hide mul latency.
    // Exact zeros and already-reduced residues (`x < p`) skip the u128 mul —
    // common on sparse dirty tails after a prior normalize.
    #[inline(always)]
    fn barrett_one(x: u64, m: u64, p: u64, skip: bool) -> u64 {
        if skip && x < p {
            return x;
        }
        let q = ((u128::from(x) * u128::from(m)) >> 64) as u64;
        let mut r = x - q * p;
        if r >= p {
            r -= p;
        }
        r
    }
    let mut i = 0;
    let m = fp.m;
    let p = fp.p;
    let skip = barrett_skip_reduced();
    while i + 8 <= xs.len() {
        let x0 = xs[i];
        let x1 = xs[i + 1];
        let x2 = xs[i + 2];
        let x3 = xs[i + 3];
        let x4 = xs[i + 4];
        let x5 = xs[i + 5];
        let x6 = xs[i + 6];
        let x7 = xs[i + 7];
        // Fast lane: all eight already reduced → nothing to do.
        if skip && (x0 | x1 | x2 | x3 | x4 | x5 | x6 | x7) < p {
            i += 8;
            continue;
        }
        let r0 = barrett_one(x0, m, p, skip);
        let r1 = barrett_one(x1, m, p, skip);
        let r2 = barrett_one(x2, m, p, skip);
        let r3 = barrett_one(x3, m, p, skip);
        let r4 = barrett_one(x4, m, p, skip);
        let r5 = barrett_one(x5, m, p, skip);
        let r6 = barrett_one(x6, m, p, skip);
        let r7 = barrett_one(x7, m, p, skip);
        xs[i] = r0;
        xs[i + 1] = r1;
        xs[i + 2] = r2;
        xs[i + 3] = r3;
        xs[i + 4] = r4;
        xs[i + 5] = r5;
        xs[i + 6] = r6;
        xs[i + 7] = r7;
        i += 8;
    }
    while i < xs.len() {
        xs[i] = barrett_one(xs[i], m, p, skip);
        i += 1;
    }
}

/// Rows of a step reduced together against the pivots known so far.  A
/// chunk's rows are independent of each other until they are stored, so
/// their reductions run in parallel; a smaller chunk finds pivots sooner
/// for the rows after it, a larger one spreads better.
/// Rows reduced together against the pivots known before the chunk.
/// Default 128 amortises the deferred schedule on wide NTT free-column
/// matrices (m=3 t=5 is ~28k rows; matched A/B with pair-tile 1024
/// preferred 128 over 96/64); override with `F4_FP_DEFERRED_CHUNK`.
fn deferred_chunk_rows() -> usize {
    static C: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *C.get_or_init(|| {
        std::env::var("F4_FP_DEFERRED_CHUNK")
            .ok()
            .and_then(|v| v.parse().ok())
            .filter(|&n| (1..=4096).contains(&n))
            .unwrap_or(128)
    })
}

/// `F4_FP_DEFERRED_PAR=0` runs the deferred elimination row by row on one
/// thread, as it did before the chunks; a same-binary control.
fn deferred_parallel() -> bool {
    static PAR: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *PAR.get_or_init(|| std::env::var("F4_FP_DEFERRED_PAR").as_deref() != Ok("0"))
}

/// Exact `f64` SpMM/GEMM trailing updates in deferred RREF
/// (`p` with [`fp_gemm::supports_f64_gemm`]).  Opt-in (`F4_FP_GEMM=1`):
/// on NTT free-column cells packing still loses to parallel AVX `add_lazy`
/// even without strip-splitting; default off.  Same-binary control: `=1`.
fn f4_fp_gemm_env_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_FP_GEMM").as_deref() == Ok("1"))
}

/// Wide-prime deferred RREF (default on when the prime admits exact `f64`
/// arithmetic).  `F4_FP_WIDE_DEFERRED=0` forces classical [`rref`].
fn wide_deferred_enabled() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_FP_WIDE_DEFERRED").as_deref() != Ok("0"))
}

/// Whether a deferred chunk should use blocked exact-`f64` GEMM against
/// `known`: enough pivots and trailing width that packing beats rank-1
/// `add_lazy`, and the prime admits exact `f64` accumulation.
fn deferred_gemm_worthwhile(p: u64, n_rows: usize, n_cols: usize, n_pivots: usize) -> bool {
    // Prefer SpMM/GEMM only when the panel is large enough that packing
    // beats parallel AVX `add_lazy` (smaller panels regress on NTT cells).
    f4_fp_gemm_env_on()
        && super::fp_gemm::supports_f64_gemm(p)
        && n_pivots >= 32
        && n_cols >= 256
        && n_rows >= 16
        && n_rows.saturating_mul(n_pivots).saturating_mul(n_cols) >= (1 << 20)
}

/// Reduce every row of `sources` by the pivots `known` with blocked exact
/// `f64` SpMM/GEMM trailing updates.  Panels of at most `min(64, k_safe_f64(p))`
/// pivots: multipliers are formed by the same left-looking triangular rule
/// as [`reduce_lazy_by`], then adaptive [`fp_gemm::spmm_or_gemm_f64`] writes
/// the trailing submatrix (sparse `A` avoids zero-factor flops).  Returns
/// fully-reduced accumulators (`pending = 0`); counted ops match the
/// nonzero-factor `add_lazy` total (`n − c` per factor).
fn reduce_chunk_by_known_gemm(
    sources: &[Vec<u32>],
    known: &[(usize, Vec<u32>)],
    fp: Barrett,
) -> Vec<(Vec<u64>, usize)> {
    use super::fp_gemm::{detect_gemm_simd, k_safe_f64, reduce_f64_slice_mod_p, spmm_or_gemm_f64};
    let m = sources.len();
    let n = sources[0].len();
    let p = fp.p;
    let bm = ((1u128 << 64) / u128::from(p)) as u64;
    let simd = detect_gemm_simd();
    let k_cap = k_safe_f64(p).clamp(1, 64);
    let mut accs: Vec<Vec<u64>> = sources
        .iter()
        .map(|s| s.iter().copied().map(u64::from).collect())
        .collect();
    let mut a_dense_buf = Vec::new();
    let mut b_pack_buf = Vec::new();
    let mut panel_start = 0usize;
    while panel_start < known.len() {
        let k = (known.len() - panel_start).min(k_cap);
        let panel = &known[panel_start..panel_start + k];
        let c_min = panel[0].0;
        let w = n - c_min;
        if w == 0 {
            panel_start += k;
            continue;
        }
        let mut a_rows: Vec<Vec<(u32, f64)>> = vec![Vec::new(); m];
        let mut ops = 0usize;
        for (i, acc) in accs.iter().enumerate() {
            let mut ell = vec![0u64; k];
            for j in 0..k {
                let cj = panel[j].0;
                let mut v = u128::from(acc[cj]);
                for jprev in 0..j {
                    let f = ell[jprev];
                    if f != 0 {
                        v += u128::from(p - f) * u128::from(panel[jprev].1[cj]);
                    }
                }
                let f = (v % u128::from(p)) as u64;
                ell[j] = f;
                if f != 0 {
                    a_rows[i].push((j as u32, (p - f) as f64));
                    ops += n - cj;
                }
            }
        }
        count_ops(ops);
        let mut b = vec![0f64; k * w];
        for j in 0..k {
            let prow = &panel[j].1;
            for t in 0..w {
                b[j * w + t] = f64::from(prow[c_min + t]);
            }
        }
        let mut c = vec![0f64; m * w];
        for (i, acc) in accs.iter().enumerate() {
            for t in 0..w {
                c[i * w + t] = acc[c_min + t] as f64;
            }
        }
        spmm_or_gemm_f64(
            simd,
            m,
            w,
            k,
            &a_rows,
            &b,
            w,
            &mut c,
            w,
            &mut a_dense_buf,
            &mut b_pack_buf,
        );
        for i in 0..m {
            reduce_f64_slice_mod_p(&mut c[i * w..(i + 1) * w], p, bm);
        }
        for (i, acc) in accs.iter_mut().enumerate() {
            for t in 0..w {
                acc[c_min + t] = c[i * w + t] as u64;
            }
        }
        panel_start += k;
    }
    accs.into_iter().map(|a| (a, 0usize)).collect()
}

/// GEMM on the full chunk (do not strip-parallelize): B-panel packing is the
/// dominant cost, so one pack over `m = chunk` rows beats many small packs.
fn reduce_chunk_by_known_gemm_par(
    sources: &[Vec<u32>],
    known: &[(usize, Vec<u32>)],
    fp: Barrett,
    _spread: bool,
) -> Vec<(Vec<u64>, usize)> {
    reduce_chunk_by_known_gemm(sources, known, fp)
}

/// How many unnormalised `add_lazy` updates may land on one accumulator
/// before a full [`normalize_lazy`].  Bounded by the exact `u64` product
/// limit for `p`, clamped to `[256, 32768]` (NTT primes have ~3×10⁷
/// headroom).  On m=3 t=5 @4t, raising the prior 16384 cap to 32768 cut
/// ~200–250 ms of dirty-tail Barrett; 65536 did not improve further.
/// Override with `F4_FP_NORMALIZE_AFTER`.
#[inline]
fn normalize_after_for(p: u64) -> usize {
    static OVERRIDE: std::sync::OnceLock<Option<usize>> = std::sync::OnceLock::new();
    if let Some(n) = *OVERRIDE.get_or_init(|| {
        std::env::var("F4_FP_NORMALIZE_AFTER")
            .ok()
            .and_then(|v| v.parse().ok())
            .filter(|&n| (1..=(1 << 24)).contains(&n))
    }) {
        return n;
    }
    let lim = ((u64::MAX - p) / (p - 1).saturating_mul(p - 1).max(1)) as usize;
    // Wide NTT rows (~10k cols) repay a longer lazy window: 16384 still
    // Barrett-swept the dirty tail too often on m=3 t=5 @4t.
    lim.clamp(256, 32768)
}

/// Reduce `acc` (64-bit lazy accumulators of one row) by `known`, in
/// increasing pivot column, with the bounded normalisation that keeps the
/// accumulators far below `u64` overflow; `pending` carries the count of
/// unnormalised updates in and out.
#[inline]
fn reduce_lazy_by(
    acc: &mut [u64],
    known: &[(usize, Vec<u32>)],
    fp: Barrett,
    simd: u8,
    pending: &mut usize,
) {
    reduce_lazy_by_sp(acc, known, &[], fp, simd, pending);
}

fn reduce_lazy_by_sp(
    acc: &mut [u64],
    known: &[(usize, Vec<u32>)],
    sparse: &[Option<Box<[(u32, u32)]>>],
    fp: Barrett,
    simd: u8,
    pending: &mut usize,
) {
    if mem_site(0) {
        return reduce_lazy_by_fused(acc, known, sparse, fp, simd, pending);
    }
    let normalize_after = normalize_after_for(fp.p);
    let use_sparse = sparse_deferred_enabled() && sparse.len() == known.len();
    for (i, (c, pivot)) in known.iter().enumerate() {
        let f = fp.reduce(acc[*c]);
        if f != 0 {
            let factor = fp.p - f;
            if use_sparse {
                if let Some(nz) = sparse[i].as_deref() {
                    add_lazy_sparse(acc, nz, factor);
                    *pending += 1;
                    if *pending == normalize_after {
                        normalize_lazy(acc, fp);
                        *pending = 0;
                    }
                    continue;
                }
            }
            add_lazy(acc, pivot, *c, factor, simd);
            *pending += 1;
            if *pending == normalize_after {
                normalize_lazy(acc, fp);
                *pending = 0;
            }
        }
    }
}

/// Rows per pivot-outer panel in deferred chunk reduce.  Default **off**
/// (`0`): on NTT m=3 t=5 with MEM fused, per-row rayon + fused beats
/// panels.  Opt in with `F4_FP_DEFERRED_PANEL=8` (or 2..64) for hosts
/// where pivot reuse wins without MEM.
fn deferred_panel_rows() -> usize {
    static C: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *C.get_or_init(|| {
        std::env::var("F4_FP_DEFERRED_PANEL")
            .ok()
            .and_then(|v| if v == "0" { Some(0) } else { v.parse().ok() })
            .filter(|&n| n == 0 || (2..=64).contains(&n))
            .unwrap_or(0)
    })
}

/// Pivot-outer reduction of a small panel of source rows by `known`: each
/// pivot stays hot while every residual in the panel is updated (exact
/// same products and counted ops as per-row [`reduce_lazy_by`]).
fn reduce_panel_by_known(
    sources: &[Vec<u32>],
    known: &[(usize, Vec<u32>)],
    fp: Barrett,
    simd: u8,
) -> Vec<(Vec<u64>, usize)> {
    let normalize_after = normalize_after_for(fp.p);
    let mut accs: Vec<Vec<u64>> = sources
        .iter()
        .map(|s| s.iter().copied().map(u64::from).collect())
        .collect();
    let mut pendings = vec![0usize; sources.len()];
    // Prefer fused multi-pivot when MEM site A is on: each row keeps its
    // own MemGroup, flushed when full — pivots are still re-read per row
    // inside a flush, but the outer walk shares the pivot pointer.
    if mem_site(0) {
        for (acc, pending) in accs.iter_mut().zip(pendings.iter_mut()) {
            reduce_lazy_by_fused(acc, known, &[], fp, simd, pending);
        }
        return accs.into_iter().zip(pendings).collect();
    }
    for (c, pivot) in known {
        let c = *c;
        for (acc, pending) in accs.iter_mut().zip(pendings.iter_mut()) {
            let v = acc[c];
            let f = if v == 0 {
                0
            } else if v < fp.p {
                v
            } else {
                fp.reduce(v)
            };
            if f != 0 {
                add_lazy(acc, pivot, c, fp.p - f, simd);
                *pending += 1;
                if *pending >= normalize_after {
                    normalize_lazy(acc, fp);
                    *pending = 0;
                }
            }
        }
    }
    accs.into_iter().zip(pendings).collect()
}

/// Reduce every row of `chunk` by `known`, optionally as pivot-outer panels
/// in parallel (`deferred_panel_rows`), else per-row fused/lazy.
fn reduce_chunk_by_known(
    chunk: &[Vec<u32>],
    known: &[(usize, Vec<u32>)],
    fp: Barrett,
    simd: u8,
    spread: bool,
) -> Vec<(Vec<u64>, usize)> {
    reduce_chunk_by_known_sp(chunk, known, &[], fp, simd, spread)
}

fn reduce_chunk_by_known_sp(
    chunk: &[Vec<u32>],
    known: &[(usize, Vec<u32>)],
    sparse: &[Option<Box<[(u32, u32)]>>],
    fp: Barrett,
    simd: u8,
    spread: bool,
) -> Vec<(Vec<u64>, usize)> {
    let panel = deferred_panel_rows();
    // Panels ignore the sparse cache (rare opt-in path); per-row is the
    // NTT default and carries packed sparse pivots.
    if panel >= 2 && chunk.len() >= panel && !mem_site(0) {
        let reduce_panel = |rows: &[Vec<u32>]| reduce_panel_by_known(rows, known, fp, simd);
        if spread {
            chunk
                .par_chunks(panel)
                .flat_map_iter(reduce_panel)
                .collect()
        } else {
            chunk.chunks(panel).flat_map(reduce_panel).collect()
        }
    } else if panel >= 2 && chunk.len() >= 2 && mem_site(0) {
        let reduce_panel = |rows: &[Vec<u32>]| reduce_panel_by_known(rows, known, fp, simd);
        if spread {
            chunk
                .par_chunks(panel)
                .flat_map_iter(reduce_panel)
                .collect()
        } else {
            chunk.chunks(panel).flat_map(reduce_panel).collect()
        }
    } else {
        let reduce_one = |source: &Vec<u32>| -> (Vec<u64>, usize) {
            let mut acc: Vec<u64> = source.iter().copied().map(u64::from).collect();
            let mut pending = 0usize;
            reduce_lazy_by_sp(&mut acc, known, sparse, fp, simd, &mut pending);
            (acc, pending)
        };
        if spread {
            chunk.par_iter().map(reduce_one).collect()
        } else {
            chunk.iter().map(reduce_one).collect()
        }
    }
}

/// Row-oriented RREF.  Each row keeps a 64-bit scratch accumulator while
/// it meets the existing 32-bit pivots, reducing only the next pivot
/// coefficient and the row when it is stored.  A bounded normalization
/// keeps even the largest supported prime far below `u64` overflow.
///
/// Rows are taken in chunks of [`deferred_chunk_rows`]: every row of a chunk is
/// reduced in parallel against the pivots known before the chunk, then the
/// rows are stored one at a time, each first reduced again against the
/// whole pivot list so the pivots its chunk-mates contributed (and any
/// earlier pivot column those re-dirtied) are cleared — a pass that costs
/// one coefficient reduction per pivot already clear.  The result is the
/// unique reduced echelon form either way.  Back-substitution reduces every
/// pivot row by the *unreduced* later pivots in increasing column order,
/// which clears each later pivot column for good and so gives the same
/// fully reduced rows as the sequential pass did, with the rows now
/// independent and in parallel.
fn rref32_deferred(
    rows: &mut Vec<Vec<u32>>,
    fp32: Barrett32,
    fp: Barrett,
    deadline: Option<Instant>,
) -> Option<Vec<usize>> {
    if let Some(every) = narrow_acc_interval(fp.p) {
        return rref32_deferred_n32(rows, fp32, fp, deadline, every);
    }
    let _timer = MemTimer::new(1);
    let simd = lazy_simd_kind();
    let parallel = deferred_parallel();
    let mut known: Vec<(usize, Vec<u32>)> = Vec::new();
    let sources = std::mem::take(rows);
    let chunk_rows = if parallel { deferred_chunk_rows() } else { 1 };
    let _def_ns = PpNs(PP_DEF_NS, Instant::now());
    pp_add(PP_DEF_ROWS, sources.len() as u64);
    for chunk in sources.chunks(chunk_rows) {
        pp_add(PP_DEF_CHUNKS, 1);
        if deadline.is_some_and(|d| Instant::now() > d) {
            return None;
        }
        let n_cols = chunk[0].len();
        let o0 = pp_ops();
        let spread = chunk.len() > 1 && chunk.len() * known.len().max(1) * n_cols > PAR_WORK;
        let mut reduced: Vec<(Vec<u64>, usize)> =
            if deferred_gemm_worthwhile(fp.p, chunk.len(), n_cols, known.len()) {
                reduce_chunk_by_known_gemm_par(chunk, &known, fp, spread)
            } else {
                reduce_chunk_by_known(chunk, &known, fp, simd, spread)
            };
        let o1 = pp_ops();
        pp_add(
            if spread {
                PP_DEF_CHUNK_PAR
            } else {
                PP_DEF_CHUNK_SER
            },
            o1 - o0,
        );
        let t_store = Instant::now();
        // Same as `rref_u32_barrett_deferred`: only re-reduce by this
        // chunk's new pivots (pre-chunk columns are already clear).
        let mut chunk_pivots: Vec<(usize, Vec<u32>)> = Vec::new();
        for (acc, pending) in reduced.iter_mut() {
            if !chunk_pivots.is_empty() {
                pp_add(PP_DEF_STORE_CHECKS, chunk_pivots.len() as u64);
                reduce_lazy_by(acc, &chunk_pivots, fp, simd, pending);
            }
            let mut row: Vec<u32> = acc.iter().map(|&v| fp.reduce(v) as u32).collect();
            let Some(c) = row.iter().position(|&v| v != 0) else {
                continue;
            };
            let inv = invmod(u64::from(row[c]), fp.p) as u32;
            for x in &mut row[c..] {
                *x = fp32.reduce(*x * inv);
            }
            count_ops(row.len() - c);
            count_norm(row.len() - c);
            let at_chunk = chunk_pivots.partition_point(|(pc, _)| *pc < c);
            chunk_pivots.insert(at_chunk, (c, row));
        }
        if !chunk_pivots.is_empty() {
            let cap = known.len() + chunk_pivots.len();
            let mut old = std::mem::take(&mut known).into_iter().peekable();
            let mut add = chunk_pivots.into_iter().peekable();
            let mut merged = Vec::with_capacity(cap);
            loop {
                match (old.peek(), add.peek()) {
                    (Some(a), Some(b)) if a.0 <= b.0 => {
                        merged.push(old.next().unwrap());
                    }
                    (Some(_), Some(_)) => merged.push(add.next().unwrap()),
                    (Some(_), None) => {
                        merged.extend(old);
                        break;
                    }
                    (None, Some(_)) => {
                        merged.extend(add);
                        break;
                    }
                    (None, None) => break,
                }
            }
            known = merged;
        }
        pp_add(PP_DEF_STORE, pp_ops() - o1);
        pp_add(PP_DEF_STORE_NS, pp_ns(t_store));
    }
    pp_add(PP_DEF_RANK, known.len() as u64);
    if deadline.is_some_and(|d| Instant::now() > d) {
        return None;
    }
    let n_cols = known.first().map_or(0, |(_, r)| r.len());
    let back = |i: usize| -> Vec<u32> {
        let (_, row) = &known[i];
        let mut acc: Vec<u64> = row.iter().copied().map(u64::from).collect();
        let mut pending = 0usize;
        reduce_lazy_by(&mut acc, &known[i + 1..], fp, simd, &mut pending);
        // Same residues as `fp.reduce` per entry; skip exact zeros and
        // already-reduced leading columns (Barrett-skip, #5591).
        reduce_u64_slice_barrett(&mut acc, fp);
        acc.into_iter().map(|v| v as u32).collect()
    };
    let o0 = pp_ops();
    let spread = parallel && known.len() * n_cols > PAR_WORK;
    let reduced: Vec<Vec<u32>> = if spread {
        (0..known.len()).into_par_iter().map(back).collect()
    } else {
        (0..known.len()).map(back).collect()
    };
    pp_add(
        if spread {
            PP_DEF_BACK_PAR
        } else {
            PP_DEF_BACK_SER
        },
        pp_ops() - o0,
    );
    let pivots = known.iter().map(|(c, _)| *c).collect();
    *rows = reduced;
    Some(pivots)
}

/// Deferred RREF for residues stored as `u32` with a general [`Barrett`]
/// prime (`p < 2^32`, including NTT primes above `2^16` where
/// [`Barrett32`] refuses).  Same schedule as [`rref32_deferred`]'s 64-bit
/// accumulator path, including exact-`f64` GEMM trailing updates.
fn rref_u32_barrett_deferred(
    rows: &mut Vec<Vec<u32>>,
    fp: Barrett,
    deadline: Option<Instant>,
) -> Option<Vec<usize>> {
    debug_assert!(fp.p < (1 << 32));
    let _timer = MemTimer::new(1);
    let simd = lazy_simd_kind();
    let parallel = deferred_parallel();
    let mut known: Vec<(usize, Vec<u32>)> = Vec::new();
    let mut known_sp: Vec<Option<Box<[(u32, u32)]>>> = Vec::new();
    let sources = std::mem::take(rows);
    let chunk_rows = if parallel { deferred_chunk_rows() } else { 1 };
    let _def_ns = PpNs(PP_DEF_NS, Instant::now());
    pp_add(PP_DEF_ROWS, sources.len() as u64);
    for chunk in sources.chunks(chunk_rows) {
        pp_add(PP_DEF_CHUNKS, 1);
        if deadline.is_some_and(|d| Instant::now() > d) {
            return None;
        }
        let n_cols = chunk[0].len();
        let o0 = pp_ops();
        let spread = chunk.len() > 1 && chunk.len() * known.len().max(1) * n_cols > PAR_WORK;
        let mut reduced: Vec<(Vec<u64>, usize)> =
            if deferred_gemm_worthwhile(fp.p, chunk.len(), n_cols, known.len()) {
                reduce_chunk_by_known_gemm_par(chunk, &known, fp, spread)
            } else {
                reduce_chunk_by_known_sp(chunk, &known, &known_sp, fp, simd, spread)
            };
        let o1 = pp_ops();
        pp_add(
            if spread {
                PP_DEF_CHUNK_PAR
            } else {
                PP_DEF_CHUNK_SER
            },
            o1 - o0,
        );
        let t_store = Instant::now();
        // Residuals are already cleared against pre-chunk `known`, and each
        // new pivot inherits that (zeros on those columns).  Re-walking the
        // whole pivot list on every store only re-checks zeros — keep a
        // column-ordered list of *this chunk's* new pivots and reduce by
        // those alone, then merge into `known` once.
        let mut chunk_pivots: Vec<(usize, Vec<u32>)> = Vec::new();
        let mut chunk_sp: Vec<Option<Box<[(u32, u32)]>>> = Vec::new();
        for (acc, pending) in reduced.iter_mut() {
            if !chunk_pivots.is_empty() {
                pp_add(PP_DEF_STORE_CHECKS, chunk_pivots.len() as u64);
                reduce_lazy_by_sp(acc, &chunk_pivots, &chunk_sp, fp, simd, pending);
            }
            // After reduce-by-known, leading cleared columns are often
            // exact `0` in the lazy accumulator — skip Barrett there.
            // Reduce only from the first nonzero residue on.
            let mut c_opt = None;
            let mut i = 0usize;
            while i < acc.len() {
                let v = acc[i];
                if v != 0 {
                    let r = fp.reduce(v);
                    acc[i] = r;
                    if r != 0 {
                        c_opt = Some(i);
                        break;
                    }
                }
                i += 1;
            }
            let Some(c) = c_opt else {
                continue;
            };
            // Pivot residue already reduced into acc[c]. Fuse remaining
            // Barrett + monic scale into one pass (exact same residues);
            // columns before c stay zero.  Exact-zero after the first
            // Barrett skips the inv multiply (common on sparse tails).
            let inv = invmod(acc[c], fp.p);
            let mut row = vec![0u32; acc.len()];
            let mut j = c;
            while j + 8 <= acc.len() {
                let r0 = fp.reduce(acc[j]);
                let r1 = fp.reduce(acc[j + 1]);
                let r2 = fp.reduce(acc[j + 2]);
                let r3 = fp.reduce(acc[j + 3]);
                let r4 = fp.reduce(acc[j + 4]);
                let r5 = fp.reduce(acc[j + 5]);
                let r6 = fp.reduce(acc[j + 6]);
                let r7 = fp.reduce(acc[j + 7]);
                row[j] = if r0 == 0 {
                    0
                } else {
                    fp.reduce(r0 * inv) as u32
                };
                row[j + 1] = if r1 == 0 {
                    0
                } else {
                    fp.reduce(r1 * inv) as u32
                };
                row[j + 2] = if r2 == 0 {
                    0
                } else {
                    fp.reduce(r2 * inv) as u32
                };
                row[j + 3] = if r3 == 0 {
                    0
                } else {
                    fp.reduce(r3 * inv) as u32
                };
                row[j + 4] = if r4 == 0 {
                    0
                } else {
                    fp.reduce(r4 * inv) as u32
                };
                row[j + 5] = if r5 == 0 {
                    0
                } else {
                    fp.reduce(r5 * inv) as u32
                };
                row[j + 6] = if r6 == 0 {
                    0
                } else {
                    fp.reduce(r6 * inv) as u32
                };
                row[j + 7] = if r7 == 0 {
                    0
                } else {
                    fp.reduce(r7 * inv) as u32
                };
                j += 8;
            }
            while j < acc.len() {
                let r = fp.reduce(acc[j]);
                row[j] = if r == 0 { 0 } else { fp.reduce(r * inv) as u32 };
                j += 1;
            }
            debug_assert_eq!(row[c], 1);
            count_ops(row.len() - c);
            count_norm(row.len() - c);
            let sp = sparse_tail_u32(&row, c);
            let at_chunk = chunk_pivots.partition_point(|(pc, _)| *pc < c);
            chunk_pivots.insert(at_chunk, (c, row));
            chunk_sp.insert(at_chunk, sp);
        }
        if !chunk_pivots.is_empty() {
            // Both sides column-ordered: linear merge beats k·n inserts.
            let cap = known.len() + chunk_pivots.len();
            let mut old = std::mem::take(&mut known).into_iter().peekable();
            let mut old_sp = std::mem::take(&mut known_sp).into_iter().peekable();
            let mut add = chunk_pivots.into_iter().peekable();
            let mut add_sp = chunk_sp.into_iter().peekable();
            let mut merged = Vec::with_capacity(cap);
            let mut merged_sp = Vec::with_capacity(cap);
            loop {
                match (old.peek(), add.peek()) {
                    (Some(a), Some(b)) if a.0 <= b.0 => {
                        merged.push(old.next().unwrap());
                        merged_sp.push(old_sp.next().unwrap());
                    }
                    (Some(_), Some(_)) => {
                        merged.push(add.next().unwrap());
                        merged_sp.push(add_sp.next().unwrap());
                    }
                    (Some(_), None) => {
                        merged.extend(old);
                        merged_sp.extend(old_sp);
                        break;
                    }
                    (None, Some(_)) => {
                        merged.extend(add);
                        merged_sp.extend(add_sp);
                        break;
                    }
                    (None, None) => break,
                }
            }
            known = merged;
            known_sp = merged_sp;
        }
        pp_add(PP_DEF_STORE, pp_ops() - o1);
        pp_add(PP_DEF_STORE_NS, pp_ns(t_store));
    }
    pp_add(PP_DEF_RANK, known.len() as u64);
    if deadline.is_some_and(|d| Instant::now() > d) {
        return None;
    }
    let n_cols = known.first().map_or(0, |(_, r)| r.len());
    let o0 = pp_ops();
    if deferred_back_bottom_up() {
        // Bottom-up: replace each pivot with its fully reduced form before
        // earlier rows see it, and re-pack sparse tails (often much sparser
        // after clearing later pivot columns).
        for i in (0..known.len()).rev() {
            let mut acc: Vec<u64> = known[i].1.iter().copied().map(u64::from).collect();
            let mut pending = 0usize;
            reduce_lazy_by_sp(
                &mut acc,
                &known[i + 1..],
                &known_sp[i + 1..],
                fp,
                simd,
                &mut pending,
            );
            reduce_u64_slice_barrett(&mut acc, fp);
            let row: Vec<u32> = acc.iter().map(|&v| v as u32).collect();
            let c = known[i].0;
            known_sp[i] = sparse_tail_u32(&row, c);
            known[i].1 = row;
        }
        pp_add(PP_DEF_BACK_SER, pp_ops() - o0);
        let pivots: Vec<usize> = known.iter().map(|(c, _)| *c).collect();
        *rows = known.into_iter().map(|(_, r)| r).collect();
        Some(pivots)
    } else {
        let back = |i: usize| -> Vec<u32> {
            let (_, row) = &known[i];
            let mut acc: Vec<u64> = row.iter().copied().map(u64::from).collect();
            let mut pending = 0usize;
            reduce_lazy_by_sp(
                &mut acc,
                &known[i + 1..],
                &known_sp[i + 1..],
                fp,
                simd,
                &mut pending,
            );
            // Match the bottom-up path: slice Barrett with skip-if-reduced
            // instead of an unconditional `fp.reduce` per column.
            reduce_u64_slice_barrett(&mut acc, fp);
            acc.into_iter().map(|v| v as u32).collect()
        };
        // Prefer GEMM panels for back-substitution when the trailing width and
        // pivot count amortise packing; otherwise the parallel lazy path.
        let out = if deferred_gemm_worthwhile(fp.p, known.len(), n_cols, known.len())
            && known.len() >= 2
        {
            (0..known.len())
                .into_par_iter()
                .map(|i| {
                    let src = known[i].1.clone();
                    let suffix = &known[i + 1..];
                    if deferred_gemm_worthwhile(fp.p, 1, n_cols, suffix.len()) {
                        let mut out = reduce_chunk_by_known_gemm(&[src], suffix, fp);
                        let (acc, _) = out.pop().unwrap();
                        acc.into_iter().map(|v| fp.reduce(v) as u32).collect()
                    } else {
                        back(i)
                    }
                })
                .collect()
        } else {
            let spread = parallel && known.len() * n_cols > PAR_WORK;
            if spread {
                (0..known.len()).into_par_iter().map(back).collect()
            } else {
                (0..known.len()).map(back).collect()
            }
        };
        pp_add(PP_DEF_BACK_PAR, pp_ops() - o0);
        let pivots = known.iter().map(|(c, _)| *c).collect();
        *rows = out;
        Some(pivots)
    }
}

/// For small primes the deferred elimination keeps its accumulators in
/// 32-bit lanes: `Some(k)` when `(p - 1) + k (p - 1)^2 < 2^32` with
/// `k >= 256`, i.e. `p <= 4097`, normalising every `k` updates (none at all
/// on rows shorter than that).  Each value stays exact over the integers,
/// so the reduced echelon form, and every counted operation, is the one the
/// 64-bit accumulators give.  `F4_FP_NARROW_ACC=0` keeps the 64-bit path
/// (also kept under `F4_FP_MEM=1`, whose fused kernel is 64-bit).
fn narrow_acc_enabled() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_FP_NARROW_ACC").as_deref() != Ok("0"))
}

fn narrow_acc_interval(p: u64) -> Option<usize> {
    if !narrow_acc_enabled() || mem_site(0) {
        return None;
    }
    narrow_acc_interval_for(p)
}

/// The interval of [`narrow_acc_interval`] for `p`, ignoring the toggles.
fn narrow_acc_interval_for(p: u64) -> Option<usize> {
    if !(2..=1 << 16).contains(&p) {
        return None;
    }
    let q = (p - 1) * (p - 1);
    let k = (u64::from(u32::MAX) - (p - 1)) / q.max(1);
    (k >= 256).then_some(k as usize)
}

#[inline(always)]
fn add_lazy32_scalar(acc: &mut [u32], pivot: &[u32], from: usize, factor: u32) {
    for (x, &y) in acc[from..].iter_mut().zip(&pivot[from..]) {
        *x += factor * y;
    }
}

/// Eight 32-bit products accumulated in 32-bit lanes; the caller's
/// normalisation interval keeps every lane below 2^32.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn add_lazy32_avx2(acc: &mut [u32], pivot: &[u32], from: usize, factor: u32) {
    use std::arch::x86_64::{
        __m256i, _mm256_add_epi32, _mm256_loadu_si256, _mm256_mullo_epi32, _mm256_set1_epi32,
        _mm256_storeu_si256,
    };
    let (acc, pivot) = (&mut acc[from..], &pivot[from..]);
    let multiplier = _mm256_set1_epi32(factor as i32);
    let mut i = 0;
    while i + 8 <= acc.len() {
        // SAFETY: the bounds cover eight entries of both slices; the loads
        // and the store accept unaligned pointers.
        let values = unsafe { _mm256_loadu_si256(pivot.as_ptr().add(i) as *const __m256i) };
        let current = unsafe { _mm256_loadu_si256(acc.as_ptr().add(i) as *const __m256i) };
        let updated = _mm256_add_epi32(current, _mm256_mullo_epi32(values, multiplier));
        unsafe { _mm256_storeu_si256(acc.as_mut_ptr().add(i) as *mut __m256i, updated) };
        i += 8;
    }
    for (x, &y) in acc[i..].iter_mut().zip(&pivot[i..]) {
        *x += factor * y;
    }
}

/// Sixteen 32-bit products accumulated in 32-bit lanes.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f")]
unsafe fn add_lazy32_avx512(acc: &mut [u32], pivot: &[u32], from: usize, factor: u32) {
    use std::arch::x86_64::{
        __m512i, _mm512_add_epi32, _mm512_loadu_si512, _mm512_mullo_epi32, _mm512_set1_epi32,
        _mm512_storeu_si512,
    };
    let (acc, pivot) = (&mut acc[from..], &pivot[from..]);
    let multiplier = _mm512_set1_epi32(factor as i32);
    let mut i = 0;
    while i + 16 <= acc.len() {
        // SAFETY: as in `add_lazy32_avx2`, for sixteen entries.
        let values = unsafe { _mm512_loadu_si512(pivot.as_ptr().add(i) as *const __m512i) };
        let current = unsafe { _mm512_loadu_si512(acc.as_ptr().add(i) as *const __m512i) };
        let updated = _mm512_add_epi32(current, _mm512_mullo_epi32(values, multiplier));
        unsafe { _mm512_storeu_si512(acc.as_mut_ptr().add(i) as *mut __m512i, updated) };
        i += 16;
    }
    for (x, &y) in acc[i..].iter_mut().zip(&pivot[i..]) {
        *x += factor * y;
    }
}

/// [`add_lazy`] in 32-bit lanes, counted the same way.
#[inline]
fn add_lazy32(acc: &mut [u32], pivot: &[u32], from: usize, factor: u32, simd: u8) {
    debug_assert_eq!(acc.len(), pivot.len());
    #[cfg(target_arch = "x86_64")]
    if simd == 0 {
        add_lazy32_scalar(acc, pivot, from, factor);
    } else if simd == 2 {
        // SAFETY: `lazy_simd_kind` verified AVX-512F and AVX2.
        unsafe { add_lazy32_avx512(acc, pivot, from, factor) };
    } else {
        // SAFETY: `lazy_simd_kind` verified AVX2 before this call.
        unsafe { add_lazy32_avx2(acc, pivot, from, factor) };
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        let _ = simd;
        add_lazy32_scalar(acc, pivot, from, factor);
    }
    count_ops(acc.len() - from);
}

/// [`reduce_lazy_by`] in 32-bit lanes, normalising every `every` updates.
#[inline]
fn reduce_lazy_by32(
    acc: &mut [u32],
    known: &[(usize, Vec<u32>)],
    fp32: Barrett32,
    simd: u8,
    pending: &mut usize,
    every: usize,
) {
    for (c, pivot) in known {
        let f = fp32.reduce(acc[*c]);
        if f != 0 {
            add_lazy32(acc, pivot, *c, fp32.p - f, simd);
            *pending += 1;
            if *pending == every {
                for x in acc.iter_mut() {
                    *x = fp32.reduce(*x);
                }
                *pending = 0;
            }
        }
    }
}

/// [`rref32_deferred`] with 32-bit accumulators ([`narrow_acc_interval`]):
/// the same chunks, order, pivots and counted operations; no widening of
/// the rows and no 64-bit reduction when they are stored.
fn rref32_deferred_n32(
    rows: &mut Vec<Vec<u32>>,
    fp32: Barrett32,
    fp: Barrett,
    deadline: Option<Instant>,
    every: usize,
) -> Option<Vec<usize>> {
    let _timer = MemTimer::new(1);
    let simd = lazy_simd_kind();
    let parallel = deferred_parallel();
    let mut known: Vec<(usize, Vec<u32>)> = Vec::new();
    let sources = std::mem::take(rows);
    let chunk_rows = if parallel { deferred_chunk_rows() } else { 1 };
    let _def_ns = PpNs(PP_DEF_NS, Instant::now());
    pp_add(PP_DEF_ROWS, sources.len() as u64);
    for chunk in sources.chunks(chunk_rows) {
        pp_add(PP_DEF_CHUNKS, 1);
        if deadline.is_some_and(|d| Instant::now() > d) {
            return None;
        }
        let n_cols = chunk[0].len();
        let reduce_one = |source: &Vec<u32>| -> (Vec<u32>, usize) {
            let mut acc = source.clone();
            let mut pending = 0usize;
            reduce_lazy_by32(&mut acc, &known, fp32, simd, &mut pending, every);
            (acc, pending)
        };
        let o0 = pp_ops();
        let spread = chunk.len() > 1 && chunk.len() * known.len().max(1) * n_cols > PAR_WORK;
        let mut reduced: Vec<(Vec<u32>, usize)> = if spread {
            chunk.par_iter().map(reduce_one).collect()
        } else {
            chunk.iter().map(reduce_one).collect()
        };
        let o1 = pp_ops();
        pp_add(
            if spread {
                PP_DEF_CHUNK_PAR
            } else {
                PP_DEF_CHUNK_SER
            },
            o1 - o0,
        );
        let t_store = Instant::now();
        let known_before = known.len();
        for (acc, pending) in reduced.iter_mut() {
            if known.len() > known_before {
                pp_add(PP_DEF_STORE_CHECKS, known.len() as u64);
                reduce_lazy_by32(acc, &known, fp32, simd, pending, every);
            }
            let mut row = std::mem::take(acc);
            for x in row.iter_mut() {
                *x = fp32.reduce(*x);
            }
            let Some(c) = row.iter().position(|&v| v != 0) else {
                continue;
            };
            let inv = invmod(u64::from(row[c]), fp.p) as u32;
            for x in &mut row[c..] {
                *x = fp32.reduce(*x * inv);
            }
            count_ops(row.len() - c);
            count_norm(row.len() - c);
            let at = known.partition_point(|(pc, _)| *pc < c);
            known.insert(at, (c, row));
        }
        pp_add(PP_DEF_STORE, pp_ops() - o1);
        pp_add(PP_DEF_STORE_NS, pp_ns(t_store));
    }
    pp_add(PP_DEF_RANK, known.len() as u64);
    if deadline.is_some_and(|d| Instant::now() > d) {
        return None;
    }
    let n_cols = known.first().map_or(0, |(_, r)| r.len());
    let back = |i: usize| -> Vec<u32> {
        let (_, row) = &known[i];
        let mut acc = row.clone();
        let mut pending = 0usize;
        reduce_lazy_by32(&mut acc, &known[i + 1..], fp32, simd, &mut pending, every);
        for x in acc.iter_mut() {
            *x = fp32.reduce(*x);
        }
        acc
    };
    let o0 = pp_ops();
    let spread = parallel && known.len() * n_cols > PAR_WORK;
    let reduced: Vec<Vec<u32>> = if spread {
        (0..known.len()).into_par_iter().map(back).collect()
    } else {
        (0..known.len()).map(back).collect()
    };
    pp_add(
        if spread {
            PP_DEF_BACK_PAR
        } else {
            PP_DEF_BACK_SER
        },
        pp_ops() - o0,
    );
    let pivots = known.iter().map(|(c, _)| *c).collect();
    *rows = reduced;
    Some(pivots)
}

/// Most entries of `B'` (reducers × free columns, 4 bytes each) the
/// Faugère–Lachartre form is allowed; above it the step falls back to
/// reducing each pair row through the reducer cascade.
const FL_MAX_ENTRIES: usize = 1 << 28;

/// Reducers finished together in [`reduce_pairs_fl`].
const FL_BLOCK: usize = 64;

/// Columns a step needs before the Faugère–Lachartre form is used.
const FL_MIN_COLS: usize = 256;

/// [`FL_MIN_COLS`], or `F4_FP_FL_MIN_COLS` when set: a measurement knob for
/// the size at which the Faugère–Lachartre form replaces the cascade.
fn fl_min_cols() -> usize {
    static C: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *C.get_or_init(|| {
        std::env::var("F4_FP_FL_MIN_COLS")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(FL_MIN_COLS)
    })
}

/// `F4_FP_FL=0` keeps the per-pair-row reducer cascade; a same-binary
/// control for the Faugère–Lachartre form.
fn fl_enabled() -> bool {
    static FL: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *FL.get_or_init(|| std::env::var("F4_FP_FL").as_deref() != Ok("0"))
}

thread_local! {
    /// All-zero `u64` accumulators reused by [`reduce_pairs_fl`]'s reducer rows.
    static ACC_POOL: std::cell::RefCell<Vec<Vec<u64>>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// `F4_FP_ACC_POOL=0` turns the accumulator pool off (every reducer row allocates a zeroed buffer).
fn acc_pool_on() -> bool {
    acc_pool_resolved() && !visit_accounting_active()
}

/// The environment-resolved value behind [`acc_pool_on`]; an accounted call runs
/// the frozen allocation path whatever it is.
fn acc_pool_resolved() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_FP_ACC_POOL").as_deref() != Ok("0"))
}

/// A zeroed accumulator of length `n`, from this thread's pool when one is there.  Pooled buffers
/// are all zero (see [`acc_give`]), so shrinking or growing keeps them zero.
fn acc_take(n: usize) -> Vec<u64> {
    if !acc_pool_on() {
        return vec![0u64; n];
    }
    let mut v = ACC_POOL.with(|p| p.borrow_mut().pop()).unwrap_or_default();
    if v.len() > n {
        v.truncate(n);
    } else {
        v.resize(n, 0);
    }
    debug_assert!(v.iter().all(|&x| x == 0));
    v
}

/// Return a reducer accumulator to the pool.  Every nonzero entry lies at or right of `from`
/// (the reducer's first free column past its lead), so clearing `[from..]` restores an all-zero
/// buffer without touching the prefix.
fn acc_give(mut v: Vec<u64>, from: usize) {
    if !acc_pool_on() {
        return;
    }
    let from = from.min(v.len());
    debug_assert!(
        v[..from].iter().all(|&x| x == 0),
        "accumulator written left of its start"
    );
    v[from..].fill(0);
    ACC_POOL.with(|p| {
        let mut p = p.borrow_mut();
        if p.len() < 64 {
            p.push(v);
        }
    });
}

/// The pair rows reduced by the reducers, over the free columns, in the
/// Faugère–Lachartre form (see the call site).  `reducer_at[c]` is the
/// reducer led by column `c` or `u32::MAX`; `free_cols` is ascending.
/// Entries are `< p`; `None` when the deadline passed.
#[allow(clippy::too_many_arguments)]
fn reduce_pairs_fl(
    pair_rows: &[Vec<(u32, u64)>],
    reducers: &[Vec<(u32, u64)>],
    reducer_at: &[u32],
    free_cols: &[usize],
    n_cols: usize,
    fp: Barrett,
    deadline: Option<Instant>,
) -> Option<Vec<Vec<u32>>> {
    let _timer = MemTimer::new(0);
    // Integration of the f4-memory and f4-parallel leads: under
    // `F4_FP_PAR_OLD=1` the fused `B'` build runs with the old thread
    // dispatch exactly as the f4-memory lead wrote it; otherwise the new
    // dispatch below applies the fused updates (`fuse`) at the same places.
    // The fused updates are opt-in (`F4_FP_MEM=1`, see [`mem_site`]).
    if mem_site(1) && par_old() {
        return reduce_pairs_fl_mem(
            pair_rows, reducers, reducer_at, free_cols, n_cols, fp, deadline,
        );
    }
    let fuse = mem_site(1);
    const NONE: u32 = u32::MAX;
    let normalize_after = normalize_after_for(fp.p);
    let simd = lazy_simd_kind();
    let n_free = free_cols.len();
    if fuse && mem_stats() {
        MEM_STATS[9].fetch_max(n_free as u64, AtomicOrdering::Relaxed);
        MEM_STATS[10].fetch_max(reducers.len() as u64, AtomicOrdering::Relaxed);
        MEM_STATS[11].fetch_max(pair_rows.len() as u64, AtomicOrdering::Relaxed);
    }
    let mut free_index = vec![NONE; n_cols];
    for (i, &c) in free_cols.iter().enumerate() {
        free_index[c] = i as u32;
    }
    // A row of `B'` is zero on the free columns left of its reducer's lead
    // (every term of a reducer, and of everything it is reduced by, lies
    // right of that lead), so its updates start at the first free column
    // past the lead.
    let bstart: Vec<usize> = reducers
        .iter()
        .map(|r| free_cols.partition_point(|&c| c <= r[0].0 as usize))
        .collect();
    // reducers by leading column, rightmost first: a reducer's entry at
    // another reducer's column lies right of its own lead, so that
    // reducer is finished before this one is reached
    let mut order: Vec<usize> = (0..reducers.len()).collect();
    order.sort_unstable_by_key(|&k| std::cmp::Reverse(reducers[k][0].0));
    let mut position = vec![0usize; reducers.len()];
    for (pos, &k) in order.iter().enumerate() {
        position[k] = pos;
    }
    pp_add(PP_FL_STEPS, 1);
    pp_add(PP_FL_REDUCERS, reducers.len() as u64);
    pp_add(PP_FL_FREE, n_free as u64);
    pp_add(PP_PAIR_ROWS, pair_rows.len() as u64);
    let t_flb = Instant::now();
    // `B'` by column tiles, or (large `B'`, `F4_FP_PAR_FL_MODE=rows`) by
    // the row blocks with the new gates and a column-tiled in-block finish
    let tiles_mode = !par_old() && fl_mode_tiles(reducers.len().saturating_mul(n_free));
    let mut bprime: Vec<Vec<u32>> = if !tiles_mode {
        vec![Vec::new(); reducers.len()]
    } else {
        bprime_tiled(
            reducers,
            reducer_at,
            &free_index,
            &bstart,
            &order,
            &position,
            n_free,
            fp,
            deadline,
            0,
        )?
    };
    // fused path (f4-memory site B): flush a group into `acc`, normalising
    // first when the group would take the unnormalised updates past the
    // bound
    let flush = |g: &mut MemGroup, acc: &mut [u64], pending: &mut usize, st: &mut (u64, u64)| {
        if *pending + g.n > normalize_after {
            normalize_lazy(acc, fp);
            *pending = 0;
        }
        *pending += g.n;
        st.0 += g.flush(acc, 0, n_free, simd);
        st.1 += 1;
    };
    // `(acc, pending, in-block dependencies)` of one reducer against the
    // finished blocks
    let against_finished = |k: usize, block_start: usize, bprime: &Vec<Vec<u32>>| {
        let mut acc = acc_take(n_free);
        let mut pending = 0usize;
        let mut later: Vec<(usize, u64)> = Vec::new();
        if fuse {
            let mut g = MemGroup::new();
            let (mut ops, mut st) = (0usize, (0u64, 0u64));
            for &(c, v) in &reducers[k][1..] {
                let fi = free_index[c as usize];
                if fi != NONE {
                    acc[fi as usize] += v;
                } else {
                    let j = reducer_at[c as usize] as usize;
                    if position[j] < block_start {
                        g.push(&bprime[j], bstart[j], fp.p - v);
                        ops += n_free - bstart[j];
                        if g.n == MEM_K {
                            flush(&mut g, &mut acc, &mut pending, &mut st);
                        }
                    } else {
                        later.push((j, v));
                    }
                }
            }
            if g.n > 0 {
                flush(&mut g, &mut acc, &mut pending, &mut st);
            }
            count_ops(ops);
            mem_stat(1, ops as u64, st.0, st.1);
            return (acc, pending, later);
        }
        for &(c, v) in &reducers[k][1..] {
            let fi = free_index[c as usize];
            if fi != NONE {
                acc[fi as usize] += v;
            } else {
                let j = reducer_at[c as usize] as usize;
                if position[j] < block_start {
                    add_lazy(&mut acc, &bprime[j], bstart[j], fp.p - v, simd);
                    pending += 1;
                    if pending == normalize_after {
                        normalize_lazy(&mut acc, fp);
                        pending = 0;
                    }
                } else {
                    later.push((j, v));
                }
            }
        }
        (acc, pending, later)
    };
    let row_blocks: &[usize] = if tiles_mode { &[] } else { &order };
    let threads = rayon::current_num_threads();
    for block in row_blocks.chunks(FL_BLOCK) {
        if deadline.is_some_and(|d| Instant::now() > d) {
            return None;
        }
        let block_start = position[block[0]];
        let bp = &bprime;
        let o0 = pp_ops();
        // unless `F4_FP_PAR_OLD=1`: spread by the block's update work
        // (about half a row of `B'` per reducer entry), not its width
        let spread = if par_old() {
            block.len() * n_free > PAR_WORK
        } else {
            threads > 1
                && block.len() > 1
                && block.iter().map(|&k| reducers[k].len()).sum::<usize>() * n_free / 2 > PAR_WORK
        };
        let mut partial: Vec<(Vec<u64>, usize, Vec<(usize, u64)>)> = if spread {
            block
                .par_iter()
                .map(|&k| against_finished(k, block_start, bp))
                .collect()
        } else {
            block
                .iter()
                .map(|&k| against_finished(k, block_start, bp))
                .collect()
        };
        let o1 = pp_ops();
        pp_add(
            if spread {
                PP_FLB_OLD_PAR
            } else {
                PP_FLB_OLD_SER
            },
            o1 - o0,
        );
        if spread {
            pp_add(PP_FLB_DISPATCH, 1);
        }
        // The in-block finish ran on one thread.  Unless `F4_FP_PAR_OLD=1`,
        // a block with enough of it finishes by column tiles in parallel
        // instead: the factors are the reducers' own coefficients, so a
        // tile of the block's rows needs only the same tile of the rows
        // before it (see [`bprime_tiled`]).
        let inblock_work: usize = if par_old() || threads == 1 {
            0
        } else {
            partial
                .iter()
                .map(|(_, _, later)| {
                    later
                        .iter()
                        .map(|&(j, _)| n_free - bstart[j])
                        .sum::<usize>()
                })
                .sum()
        };
        if inblock_work > fl_inblock_par_work() {
            let segs = finish_block_tiled(
                &partial,
                &bstart,
                &position,
                block_start,
                n_free,
                fp,
                simd,
                threads,
            );
            for (bi, &k) in block.iter().enumerate() {
                let mut row = Vec::with_capacity(n_free);
                for ((a, b), seg) in &segs {
                    let w = *b - *a;
                    row.extend_from_slice(&seg[bi * w..(bi + 1) * w]);
                }
                bprime[k] = row;
            }
            for (&k, (acc, _, _)) in block.iter().zip(partial.iter_mut()) {
                acc_give(std::mem::take(acc), bstart[k]);
            }
            pp_add(PP_FLB_INBLOCK_PAR, pp_ops() - o1);
            continue;
        }
        for (&k, (acc, pending, later)) in block.iter().zip(partial.iter_mut()) {
            if fuse {
                let mut g = MemGroup::new();
                let (mut ops, mut st) = (0usize, (0u64, 0u64));
                for &(j, v) in later.iter() {
                    debug_assert!(position[j] < position[k]);
                    g.push(&bprime[j], bstart[j], fp.p - v);
                    ops += n_free - bstart[j];
                    if g.n == MEM_K {
                        flush(&mut g, acc, pending, &mut st);
                    }
                }
                if g.n > 0 {
                    flush(&mut g, acc, pending, &mut st);
                }
                count_ops(ops);
                mem_stat(1, ops as u64, st.0, st.1);
                bprime[k] = acc.iter().map(|&x| fp.reduce(x) as u32).collect();
                acc_give(std::mem::take(acc), bstart[k]);
                continue;
            }
            // in-block dependencies are earlier in the block, so finished
            for &(j, v) in later.iter() {
                debug_assert!(position[j] < position[k]);
                add_lazy(acc, &bprime[j], bstart[j], fp.p - v, simd);
                *pending += 1;
                if *pending == normalize_after {
                    normalize_lazy(acc, fp);
                    *pending = 0;
                }
            }
            bprime[k] = acc.iter().map(|&x| fp.reduce(x) as u32).collect();
            acc_give(std::mem::take(acc), bstart[k]);
        }
        pp_add(PP_FLB_OLD_INBLOCK, pp_ops() - o1);
    }
    pp_add(PP_FLB_NS, pp_ns(t_flb));
    let t_pairs = Instant::now();
    let _pairs_ns = PpNs(PP_PAIRS_NS, t_pairs);
    // Exact integer `u64` blocked D−C·B' whenever [`pair_u64_acc_safe`]
    // holds — including the NTT prime 786433 for typical reducer counts.
    // Fused MEM site C stays narrow-only inside [`reduce_pairs_blocked`]
    // (on NTT cells the non-fused AVX `add_lazy_range` path won a matched
    // A/B over both fused-u64 and exact-f64).  Exact-f64 is the fallback
    // when the integer bound would not hold.
    if fl_blocked_pairs() && pair_u64_acc_safe(fp.p, bprime.len()) {
        return reduce_pairs_blocked(
            pair_rows,
            &bprime,
            &bstart,
            reducer_at,
            &free_index,
            n_free,
            fp,
            deadline,
        );
    }
    // Wide primes past the `u64` bound: exact-f64 blocked D−C·B'.
    // Independent of F4_FP_GEMM (that flag is for deferred RREF panels).
    if fl_blocked_pairs() && super::fp_gemm::supports_f64_gemm(fp.p) && fp.p > 1 << 16 {
        return reduce_pairs_blocked_f64(
            pair_rows,
            &bprime,
            &bstart,
            reducer_at,
            &free_index,
            n_free,
            fp,
            deadline,
        );
    }
    let reduce_pair = |r: &Vec<(u32, u64)>| -> Option<Vec<u32>> {
        if deadline.is_some_and(|d| Instant::now() > d) {
            return None;
        }
        let mut acc = vec![0u64; n_free];
        let mut pending = 0usize;
        for &(c, v) in r {
            let fi = free_index[c as usize];
            if fi != NONE {
                acc[fi as usize] += v;
            } else {
                let j = reducer_at[c as usize] as usize;
                add_lazy(&mut acc, &bprime[j], bstart[j], fp.p - v, simd);
                pending += 1;
                if pending == normalize_after {
                    normalize_lazy(&mut acc, fp);
                    pending = 0;
                }
            }
        }
        Some(acc.iter().map(|&x| fp.reduce(x) as u32).collect())
    };
    let o0 = pp_ops();
    let spread = pair_rows.len() * n_free > PAR_WORK;
    let out: Option<Vec<Vec<u32>>> = if spread {
        pair_rows.par_iter().map(reduce_pair).collect()
    } else {
        pair_rows.iter().map(reduce_pair).collect()
    };
    pp_add(
        if spread { PP_PAIRS_PAR } else { PP_PAIRS_SER },
        pp_ops() - o0,
    );
    out
}

/// Cuts of the columns `0..n` into at most `want` ranges of about equal
/// update work, on 16-column boundaries, where `starts_at[c]` updates start
/// at column `c` and run to `n` (so a column's work is the number of
/// updates started at or left of it).
fn equal_work_cuts(starts_at: &[u64], n: usize, want: usize) -> Vec<(usize, usize)> {
    let mut col_work = vec![0u64; n];
    let mut live = 0u64;
    for (c, w) in col_work.iter_mut().enumerate() {
        live += starts_at[c];
        *w = live;
    }
    let total: u64 = col_work.iter().sum();
    let mut cuts: Vec<usize> = vec![0];
    if want > 1 && total > 0 {
        let mut acc = 0u64;
        let mut next = 1usize;
        for (c, &w) in col_work.iter().enumerate() {
            acc += w;
            if next < want && acc * want as u64 >= total * next as u64 {
                let cut = ((c + 1).div_ceil(16) * 16).min(n);
                if cut > *cuts.last().unwrap() && cut < n {
                    cuts.push(cut);
                }
                next += 1;
            }
        }
    }
    cuts.push(n);
    cuts.dedup();
    cuts.windows(2).map(|w| (w[0], w[1])).collect()
}

/// The in-block finish of one `B'` row block ([`reduce_pairs_fl`]) by
/// column tiles in parallel: each tile applies the block's in-block
/// updates to its columns of the block's rows, in block order, reading the
/// same tile of the rows it has finished.  Returns every tile's range and
/// its reduced entries (`block rows × width`, row-major).  The updates,
/// their sums and the counted row operations are those of the row-wise
/// finish.
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn finish_block_tiled(
    partial: &[(Vec<u64>, usize, Vec<(usize, u64)>)],
    bstart: &[usize],
    position: &[usize],
    block_start: usize,
    n_free: usize,
    fp: Barrett,
    simd: u8,
    threads: usize,
) -> Vec<((usize, usize), Vec<u32>)> {
    const NORMALIZE_AFTER: usize = 256;
    let mut starts_at = vec![0u64; n_free + 1];
    for (_, _, later) in partial {
        for &(j, _) in later {
            starts_at[bstart[j].min(n_free)] += 1;
        }
    }
    let tiles = equal_work_cuts(&starts_at, n_free, threads.min(n_free / 32).max(1));
    let rows = partial.len();
    let fuse = mem_site(1);
    let run = |&(a, b): &(usize, usize)| -> ((usize, usize), Vec<u32>) {
        let w = b - a;
        let mut seg = vec![0u32; rows * w];
        let mut ops = 0usize;
        let mut acc = vec![0u64; w];
        for (bi, (row, pending0, later)) in partial.iter().enumerate() {
            acc.copy_from_slice(&row[a..b]);
            let mut pending = *pending0;
            let (done, rest) = seg.split_at_mut(bi * w);
            if fuse {
                // f4-memory site B, fused over this tile
                let mut g = MemGroup::new();
                let (mut touched, mut flushes) = (0u64, 0u64);
                let mut tops = 0usize;
                for &(j, v) in later {
                    let start = bstart[j].max(a);
                    if start >= b {
                        continue;
                    }
                    let jb = position[j] - block_start;
                    debug_assert!(jb < bi);
                    g.push(&done[jb * w..jb * w + w], start - a, fp.p - v);
                    tops += b - start;
                    if g.n == MEM_K {
                        if pending + g.n > NORMALIZE_AFTER {
                            normalize_lazy(&mut acc, fp);
                            pending = 0;
                        }
                        pending += g.n;
                        touched += g.flush(&mut acc, 0, w, simd);
                        flushes += 1;
                    }
                }
                if g.n > 0 {
                    if pending + g.n > NORMALIZE_AFTER {
                        normalize_lazy(&mut acc, fp);
                    }
                    touched += g.flush(&mut acc, 0, w, simd);
                    flushes += 1;
                }
                ops += tops;
                mem_stat(1, tops as u64, touched, flushes);
                for (d, &x) in rest[..w].iter_mut().zip(&acc) {
                    *d = fp.reduce(x) as u32;
                }
                continue;
            }
            for &(j, v) in later {
                let start = bstart[j].max(a);
                if start >= b {
                    continue;
                }
                let jb = position[j] - block_start;
                debug_assert!(jb < bi);
                add_lazy_range(
                    &mut acc,
                    &done[jb * w..jb * w + w],
                    start - a,
                    w,
                    fp.p - v,
                    simd,
                );
                ops += b - start;
                pending += 1;
                if pending == NORMALIZE_AFTER {
                    normalize_lazy(&mut acc, fp);
                    pending = 0;
                }
            }
            for (d, &x) in rest[..w].iter_mut().zip(&acc) {
                *d = fp.reduce(x) as u32;
            }
        }
        count_ops(ops);
        ((a, b), seg)
    };
    pp_add(PP_FLB_DISPATCH, 1);
    tiles.par_iter().map(run).collect()
}

/// `B' = A⁻¹B` of the Faugère–Lachartre form (see [`reduce_pairs_fl`]),
/// split by free *columns* instead of by reducer rows.
///
/// Row `k` of `B'` is `B_k − Σ_j A_kj · B'_j` over the reducers `j` led
/// right of `k`'s lead.  The factors `A_kj` are the reducers' own
/// coefficients, never computed values, so every column of `B'` depends
/// only on the same column of earlier rows: a tile of free columns is
/// built for every reducer, rightmost lead first, without reading any
/// other tile.  The tiles run in parallel with no serial finish (the row
/// blocks needed one for their in-block dependencies), and a tile's rows
/// sit contiguously, `w` entries each.  Each tile sees every update that
/// meets its columns, in the same order as the row build; the sums are
/// exact (bounded lazy accumulation, reduced at the end), so every entry
/// of `B'` is the same, and the row operations counted (the tiles' parts
/// of each update) add up to the same totals.  Tiles are cut where the
/// update work is equal: an update by `B'_j` covers the free columns from
/// `bstart[j]` on, so columns further right carry more of it.
#[allow(clippy::too_many_arguments)]
fn bprime_tiled(
    reducers: &[Vec<(u32, u64)>],
    reducer_at: &[u32],
    free_index: &[u32],
    bstart: &[usize],
    order: &[usize],
    position: &[usize],
    n_free: usize,
    fp: Barrett,
    deadline: Option<Instant>,
    force_tiles: usize,
) -> Option<Vec<Vec<u32>>> {
    const NONE: u32 = u32::MAX;
    const NORMALIZE_AFTER: usize = 256;
    let simd = lazy_simd_kind();
    let n_red = reducers.len();
    // per reducer, in build order: its entries on free columns and its
    // dependencies (position of the reducer, factor)
    let mut free_off: Vec<usize> = Vec::with_capacity(n_red + 1);
    let mut free_ent: Vec<(u32, u64)> = Vec::new();
    let mut dep_off: Vec<usize> = Vec::with_capacity(n_red + 1);
    let mut dep_ent: Vec<(u32, u64)> = Vec::new();
    let mut starts_at = vec![0u64; n_free + 1];
    free_off.push(0);
    dep_off.push(0);
    for &k in order {
        for &(c, v) in &reducers[k][1..] {
            let fi = free_index[c as usize];
            if fi != NONE {
                free_ent.push((fi, v));
            } else {
                let j = reducer_at[c as usize] as usize;
                debug_assert!(position[j] < position[k]);
                dep_ent.push((position[j] as u32, fp.p - v));
                starts_at[bstart[j].min(n_free)] += 1;
            }
        }
        free_off.push(free_ent.len());
        dep_off.push(dep_ent.len());
    }
    let bstart_pos: Vec<usize> = order.iter().map(|&k| bstart[k]).collect();
    // update work in all: an update by `B'_j` covers `bstart[j]..n_free`
    let total: u64 = (0..n_free)
        .map(|c| starts_at[c] * (n_free - c) as u64)
        .sum();
    let threads = rayon::current_num_threads();
    let parallel = threads > 1 && total as usize > fl_par_min_work();
    let want = if force_tiles > 0 {
        force_tiles
    } else if parallel {
        (threads * fl_tiles_per_thread()).min(n_free / 64).max(1)
    } else {
        1
    };
    let tiles = equal_work_cuts(&starts_at, n_free, want);
    pp_add(PP_FLB_TILES, tiles.len() as u64);
    let fuse = mem_site(1);
    let run_tile = |&(a, b): &(usize, usize)| -> Option<Vec<u32>> {
        let w = b - a;
        let mut store = vec![0u32; n_red * w];
        let mut acc = vec![0u64; w];
        let mut ops = 0usize;
        for pos in 0..n_red {
            if pos % 64 == 0 && deadline.is_some_and(|d| Instant::now() > d) {
                return None;
            }
            acc.fill(0);
            for &(fi, v) in &free_ent[free_off[pos]..free_off[pos + 1]] {
                let fi = fi as usize;
                if (a..b).contains(&fi) {
                    acc[fi - a] += v;
                }
            }
            let (done, rest) = store.split_at_mut(pos * w);
            let mut pending = 0usize;
            if fuse {
                // f4-memory site B, fused over this tile
                let mut g = MemGroup::new();
                let (mut touched, mut flushes) = (0u64, 0u64);
                let mut tops = 0usize;
                for &(pj, factor) in &dep_ent[dep_off[pos]..dep_off[pos + 1]] {
                    let pj = pj as usize;
                    let start = bstart_pos[pj].max(a);
                    if start >= b {
                        continue;
                    }
                    g.push(&done[pj * w..pj * w + w], start - a, factor);
                    tops += b - start;
                    if g.n == MEM_K {
                        if pending + g.n > NORMALIZE_AFTER {
                            normalize_lazy(&mut acc, fp);
                            pending = 0;
                        }
                        pending += g.n;
                        touched += g.flush(&mut acc, 0, w, simd);
                        flushes += 1;
                    }
                }
                if g.n > 0 {
                    if pending + g.n > NORMALIZE_AFTER {
                        normalize_lazy(&mut acc, fp);
                    }
                    touched += g.flush(&mut acc, 0, w, simd);
                    flushes += 1;
                }
                ops += tops;
                mem_stat(1, tops as u64, touched, flushes);
                for (d, &x) in rest[..w].iter_mut().zip(&acc) {
                    *d = fp.reduce(x) as u32;
                }
                continue;
            }
            for &(pj, factor) in &dep_ent[dep_off[pos]..dep_off[pos + 1]] {
                let pj = pj as usize;
                let start = bstart_pos[pj].max(a);
                if start >= b {
                    continue;
                }
                add_lazy_range(
                    &mut acc,
                    &done[pj * w..pj * w + w],
                    start - a,
                    w,
                    factor,
                    simd,
                );
                ops += b - start;
                pending += 1;
                if pending == NORMALIZE_AFTER {
                    normalize_lazy(&mut acc, fp);
                    pending = 0;
                }
            }
            for (d, &x) in rest[..w].iter_mut().zip(&acc) {
                *d = fp.reduce(x) as u32;
            }
        }
        count_ops(ops);
        Some(store)
    };
    let o0 = pp_ops();
    let stores: Vec<Option<Vec<u32>>> = if tiles.len() > 1 {
        pp_add(PP_FLB_DISPATCH, 1);
        tiles.par_iter().map(run_tile).collect()
    } else {
        tiles.iter().map(run_tile).collect()
    };
    pp_add(
        if tiles.len() > 1 {
            PP_FLB_TILE_PAR
        } else {
            PP_FLB_TILE_SER
        },
        pp_ops() - o0,
    );
    let mut bprime: Vec<Vec<u32>> = vec![Vec::new(); n_red];
    if tiles.len() == 1 {
        let store = stores.into_iter().next()??;
        for (pos, &k) in order.iter().enumerate() {
            bprime[k] = store[pos * n_free..(pos + 1) * n_free].to_vec();
        }
        return Some(bprime);
    }
    let stores: Vec<Vec<u32>> = stores.into_iter().collect::<Option<_>>()?;
    for (pos, &k) in order.iter().enumerate() {
        let mut row = Vec::with_capacity(n_free);
        for (&(a, b), store) in tiles.iter().zip(&stores) {
            let w = b - a;
            row.extend_from_slice(&store[pos * w..(pos + 1) * w]);
        }
        bprime[k] = row;
    }
    Some(bprime)
}

/// Adds the time since `.1` to profile slot `.0` when dropped.
struct PpNs(usize, Instant);
impl Drop for PpNs {
    fn drop(&mut self) {
        pp_add(self.0, pp_ns(self.1));
    }
}

/// `F4_FP_FL_BLOCKED=0` reduces each pair row on its own against `B'`, as
/// before the blocked product; a same-binary control.
fn fl_blocked_pairs() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_FP_FL_BLOCKED").as_deref() != Ok("0"))
}

/// Pair rows reduced together in [`reduce_pairs_blocked`].
/// Default 112: on NTT m=3 t=5 @4t interleaved cool A/B preferred 112
/// over 96/80/64/128 (~40 ms vs 96 on the same tip); override with
/// `F4_FP_PAIR_BLOCK`.
fn fl_pair_block() -> usize {
    static C: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *C.get_or_init(|| {
        std::env::var("F4_FP_PAIR_BLOCK")
            .ok()
            .and_then(|v| v.parse().ok())
            .filter(|&n| (8..=512).contains(&n))
            .unwrap_or(112)
    })
}

/// Free columns per tile in [`reduce_pairs_blocked`]: a block's
/// accumulators over one tile (64 × 256 × 8 bytes) stay in L2.
/// Free-column tile width for blocked pair updates.  Default 2048: on
/// NTT m=3 t=5 matched A/B preferred 2048 over 1536/1024 (same
/// `field_ops`; cool med ~3560 ms / best ~5.15× @4t); override with
/// `F4_FP_PAIR_TILE`.
fn fl_pair_tile() -> usize {
    static C: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *C.get_or_init(|| {
        std::env::var("F4_FP_PAIR_TILE")
            .ok()
            .and_then(|v| v.parse().ok())
            .filter(|&n| (32..=4096).contains(&n))
            .unwrap_or(2048)
    })
}

/// Exact integer `u64` accumulators for blocked D−C·B' stay below overflow
/// when every free entry receives at most one update per reducer and the
/// product bound `(p−1)² · n_reducers` fits in half of `u64` (headroom for
/// fused multi-adds).  Narrow primes (`p ≤ 2¹⁶`) always qualify; the NTT
/// prime 786433 qualifies for the reducer counts seen in PKM GB.
#[inline]
fn pair_u64_acc_safe(p: u64, n_reducers: usize) -> bool {
    if p <= 1 << 16 {
        return true;
    }
    if p >= 1 << 32 || n_reducers >= 1 << 31 {
        return false;
    }
    let max_prod = (p - 1).saturating_mul(p - 1);
    let max_sum = max_prod.saturating_mul(n_reducers as u64);
    max_sum < (u64::MAX / 2)
}

/// Whether [`reduce_pairs_blocked`] (and its fused form) runs its row
/// blocks in parallel, and how many pair rows a block holds.  Shared by
/// both forms so the f4-parallel dispatch applies to either kernel.
fn pairs_blocked_dispatch(pair_rows: &[Vec<(u32, u64)>], n_free: usize) -> (bool, usize) {
    let block = fl_pair_block();
    if par_old() {
        (pair_rows.len() * n_free > PAR_WORK, block)
    } else {
        // the update work (about half a row of `B'` per entry), and
        // blocks small enough to give every thread a few of them
        let entries: usize = pair_rows.iter().map(|r| r.len()).sum();
        let threads = rayon::current_num_threads();
        let spread = threads > 1 && pair_rows.len() > 1 && entries * n_free / 2 > PAR_WORK;
        let per = if spread {
            pair_rows.len().div_ceil(2 * threads).clamp(8, block)
        } else {
            block
        };
        (spread, per)
    }
}

/// `D − C·B'` for the pair rows `C | D`, a block of rows and a tile of
/// free columns at a time.
///
/// Each pair row is one dense update per entry at a reducer column, by
/// that reducer's row of `B'`.  Row by row, every update streams its `B'`
/// row from memory; here the block's updates are grouped by reducer, so a
/// tile of a `B'` row is read once and added into every row of the block
/// that needs it, while the block's accumulators over the tile stay in
/// cache.  The updates and their sum are unchanged; only their order is,
/// and the sum is exact (below): every reduced row is the same.
///
/// Under [`pair_u64_acc_safe`] every product is at most `(p−1)²` and an
/// entry receives at most one update per reducer, so the 64-bit
/// accumulators stay below overflow for the admitted `(p, n_reducers)`;
/// they are reduced once, at the end.
#[allow(clippy::too_many_arguments)]
fn reduce_pairs_blocked(
    pair_rows: &[Vec<(u32, u64)>],
    bprime: &[Vec<u32>],
    bstart: &[usize],
    reducer_at: &[u32],
    free_index: &[u32],
    n_free: usize,
    fp: Barrett,
    deadline: Option<Instant>,
) -> Option<Vec<Vec<u32>>> {
    let pair_tile = fl_pair_tile();
    // Fused site C wins on narrow primes; on wider primes (NTT) the
    // non-fused `add_lazy_range` path below is faster matched wall.
    if mem_site(2) && fp.p <= 1 << 16 {
        return reduce_pairs_blocked_mem(
            pair_rows, bprime, bstart, reducer_at, free_index, n_free, fp, deadline,
        );
    }
    const NONE: u32 = u32::MAX;
    assert!(
        pair_u64_acc_safe(fp.p, bprime.len()) && bprime.len() < 1 << 31,
        "accumulator bound"
    );
    let simd = lazy_simd_kind();
    // Pack sparse B' rows once for the whole call: dens ≤ num/den (default
    // 1/2; override with `F4_FP_SPARSE_BP_NUM` / `F4_FP_SPARSE_BP_DEN`) so
    // each hit walks nnz entries instead of a dense SIMD tile of zeros.
    let bp_num = sparse_bp_num();
    let bp_den = sparse_bp_den();
    let bprime_sp: Vec<Option<Box<[(u32, u32)]>>> = if sparse_bprime_enabled() {
        bprime
            .iter()
            .enumerate()
            .map(|(j, row)| sparse_tail_u32_thresh(row, bstart[j], bp_num, bp_den))
            .collect()
    } else {
        Vec::new()
    };
    let use_sp = !bprime_sp.is_empty();
    let block = |rows: &[Vec<(u32, u64)>]| -> Option<Vec<Vec<u32>>> {
        if deadline.is_some_and(|d| Instant::now() > d) {
            return None;
        }
        let mut acc: Vec<Vec<u64>> = vec![vec![0u64; n_free]; rows.len()];
        // (reducer, row of the block, factor), grouped by reducer
        let mut hits: Vec<(u32, u32, u64)> = Vec::new();
        for (i, r) in rows.iter().enumerate() {
            for &(c, v) in r {
                let fi = free_index[c as usize];
                if fi != NONE {
                    acc[i][fi as usize] += v;
                } else {
                    hits.push((reducer_at[c as usize], i as u32, fp.p - v));
                }
            }
        }
        hits.sort_unstable_by_key(|&(j, i, _)| (j, i));
        let mut ops = 0usize;
        if use_sp {
            // Sparse hits: unrolled scatter. Dense hits: pivot-outer then
            // column tiles so each B' row stays hot across its hit rows.
            let mut dense_hits: Vec<(u32, u32, u64)> = Vec::new();
            for &(j, i, factor) in &hits {
                let j = j as usize;
                if let Some(nz) = bprime_sp[j].as_deref() {
                    let row = &mut acc[i as usize];
                    let mut k = 0;
                    while k + 4 <= nz.len() {
                        let (c0, y0) = nz[k];
                        let (c1, y1) = nz[k + 1];
                        let (c2, y2) = nz[k + 2];
                        let (c3, y3) = nz[k + 3];
                        row[c0 as usize] += factor * u64::from(y0);
                        row[c1 as usize] += factor * u64::from(y1);
                        row[c2 as usize] += factor * u64::from(y2);
                        row[c3 as usize] += factor * u64::from(y3);
                        k += 4;
                    }
                    while k < nz.len() {
                        let (c, y) = nz[k];
                        row[c as usize] += factor * u64::from(y);
                        k += 1;
                    }
                    ops += nz.len();
                } else {
                    dense_hits.push((j as u32, i, factor));
                    ops += n_free - bstart[j];
                }
            }
            // hits were sorted by (j,i); dense_hits preserves that.
            let mut r = 0usize;
            while r < dense_hits.len() {
                let j = dense_hits[r].0 as usize;
                let mut s = r + 1;
                while s < dense_hits.len() && dense_hits[s].0 as usize == j {
                    s += 1;
                }
                let piv = &bprime[j];
                let mut from = bstart[j];
                while from < n_free {
                    let to = (from + pair_tile).min(n_free);
                    for &(_, i, factor) in &dense_hits[r..s] {
                        add_lazy_range(&mut acc[i as usize], piv, from, to, factor, simd);
                    }
                    from = to;
                }
                r = s;
            }
        } else {
            let mut from = 0;
            while from < n_free {
                let to = (from + pair_tile).min(n_free);
                for &(j, i, factor) in &hits {
                    let j = j as usize;
                    let start = bstart[j].max(from);
                    if start >= to {
                        continue;
                    }
                    add_lazy_range(&mut acc[i as usize], &bprime[j], start, to, factor, simd);
                }
                from = to;
            }
            ops = hits
                .iter()
                .map(|&(j, _, _)| n_free - bstart[j as usize])
                .sum();
        }
        count_ops(ops);
        // Same residues as `fp.reduce` per entry; skip exact zeros and
        // already-reduced free columns (Barrett-skip), matching deferred
        // back-sub / store (#5591).
        Some(
            acc.into_iter()
                .map(|mut a| {
                    reduce_u64_slice_barrett(&mut a, fp);
                    a.into_iter().map(|x| x as u32).collect()
                })
                .collect(),
        )
    };
    let o0 = pp_ops();
    let (spread, rows_per_block) = pairs_blocked_dispatch(pair_rows, n_free);
    let blocks: Vec<Option<Vec<Vec<u32>>>> = if spread {
        pair_rows.par_chunks(rows_per_block).map(block).collect()
    } else {
        pair_rows.chunks(rows_per_block).map(block).collect()
    };
    pp_add(
        if spread { PP_PAIRS_PAR } else { PP_PAIRS_SER },
        pp_ops() - o0,
    );
    let mut out = Vec::with_capacity(pair_rows.len());
    for b in blocks {
        out.extend(b?);
    }
    Some(out)
}

/// [`reduce_pairs_blocked`] for primes with exact `f64` GEMM when the
/// integer `u64` accumulator bound does not hold: same hit grouping and
/// column tiles, with `f64` accumulators reduced every `k_safe_f64(p)`
/// updates so every partial sum stays strictly ≤ 2⁵³.
#[allow(clippy::too_many_arguments)]
fn reduce_pairs_blocked_f64(
    pair_rows: &[Vec<(u32, u64)>],
    bprime: &[Vec<u32>],
    bstart: &[usize],
    reducer_at: &[u32],
    free_index: &[u32],
    n_free: usize,
    fp: Barrett,
    deadline: Option<Instant>,
) -> Option<Vec<Vec<u32>>> {
    use super::fp_gemm::{
        axpy_f64, cvt_u32_to_f64, detect_gemm_simd, k_safe_f64, reduce_f64_slice_mod_p,
    };
    const NONE: u32 = u32::MAX;
    assert!(bprime.len() < 1 << 31, "reducer index fits u32");
    let pair_tile = fl_pair_tile();
    let simd = detect_gemm_simd();
    let k_safe = k_safe_f64(fp.p).max(1);
    let bm = ((1u128 << 64) / u128::from(fp.p)) as u64;
    // B' as f64 once: every block reuses the same panels.
    let bprime_f64: Vec<Vec<f64>> = bprime
        .iter()
        .map(|row| {
            let mut out = vec![0f64; row.len()];
            cvt_u32_to_f64(simd, row, &mut out);
            out
        })
        .collect();
    let block = |rows: &[Vec<(u32, u64)>]| -> Option<Vec<Vec<u32>>> {
        if deadline.is_some_and(|d| Instant::now() > d) {
            return None;
        }
        let mut acc: Vec<Vec<f64>> = vec![vec![0f64; n_free]; rows.len()];
        let mut hits: Vec<(u32, u32, f64)> = Vec::new();
        for (i, r) in rows.iter().enumerate() {
            for &(c, v) in r {
                let fi = free_index[c as usize];
                if fi != NONE {
                    acc[i][fi as usize] += v as f64;
                } else {
                    hits.push((reducer_at[c as usize], i as u32, (fp.p - v) as f64));
                }
            }
        }
        hits.sort_unstable_by_key(|&(j, i, _)| (j, i));
        let mut pending = vec![0usize; rows.len()];
        let mut from = 0usize;
        while from < n_free {
            let to = (from + pair_tile).min(n_free);
            for &(j, i, factor) in &hits {
                let j = j as usize;
                let i = i as usize;
                let start = bstart[j].max(from);
                if start >= to {
                    continue;
                }
                axpy_f64(
                    simd,
                    &mut acc[i][start..to],
                    &bprime_f64[j][start..to],
                    factor,
                );
                pending[i] += 1;
                if pending[i] >= k_safe {
                    reduce_f64_slice_mod_p(&mut acc[i], fp.p, bm);
                    pending[i] = 0;
                }
            }
            from = to;
        }
        for (i, a) in acc.iter_mut().enumerate() {
            if pending[i] > 0 {
                reduce_f64_slice_mod_p(a, fp.p, bm);
            }
        }
        count_ops(
            hits.iter()
                .map(|&(j, _, _)| n_free - bstart[j as usize])
                .sum(),
        );
        Some(
            acc.into_iter()
                .map(|a| {
                    a.into_iter()
                        .map(|x| {
                            debug_assert!(x >= 0.0 && x < fp.p as f64);
                            x as u32
                        })
                        .collect()
                })
                .collect(),
        )
    };
    let o0 = pp_ops();
    let (spread, rows_per_block) = pairs_blocked_dispatch(pair_rows, n_free);
    let blocks: Vec<Option<Vec<Vec<u32>>>> = if spread {
        pair_rows.par_chunks(rows_per_block).map(block).collect()
    } else {
        pair_rows.chunks(rows_per_block).map(block).collect()
    };
    pp_add(
        if spread { PP_PAIRS_PAR } else { PP_PAIRS_SER },
        pp_ops() - o0,
    );
    let mut out = Vec::with_capacity(pair_rows.len());
    for b in blocks {
        out.extend(b?);
    }
    Some(out)
}

/// [`add_lazy`] over the columns `from..to` only, uncounted (the caller
/// counts the whole update once).
#[inline]
fn add_lazy_range(acc: &mut [u64], pivot: &[u32], from: usize, to: usize, factor: u64, simd: u8) {
    let (acc, pivot) = (&mut acc[..to], &pivot[..to]);
    #[cfg(target_arch = "x86_64")]
    if simd == 0 {
        add_lazy_scalar(acc, pivot, from, factor);
    } else if simd == 2 {
        // SAFETY: `lazy_simd_kind` verified AVX-512F and AVX2.
        unsafe { add_lazy_avx512(acc, pivot, from, factor) };
    } else {
        // SAFETY: `lazy_simd_kind` verified AVX2 before this call.
        unsafe { add_lazy_avx2(acc, pivot, from, factor) };
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        let _ = simd;
        add_lazy_scalar(acc, pivot, from, factor);
    }
}

// ── Fused lazy updates (lead f4-memory) ─────────────────────────────
//
// Every dense update of the deferred path is `acc[from..] += f·pivot[from..]`
// with 64-bit accumulators and 32-bit pivot entries: 20 bytes moved per
// field operation (accumulator load and store, pivot load), the
// accumulator row re-streamed once per pivot.  The fused form gathers up
// to [`MEM_K`] updates of one accumulator and applies them in one pass,
// the partial sum held in a register: the same products and the same
// exact integer sums, one accumulator pass per group instead of one per
// update.
//
// Default on: fused multi-pivot updates for deferred reduction, `B'` build,
// and blocked pair rows.  On NTT `pkm_symmetric_tower` m=3 t=5 the fused
// path cut wall another ~1.2× on top of wide FL + deferred lazy (three
// matched repeats).  `F4_FP_MEM=0` or `F4_FP_MEM_OLD=1` restores the
// one-update path; `F4_FP_MEM_A=0` / `B=0` / `C=0` turn off one site each.

/// Updates of one accumulator applied together.  Capped at 16: the AVX
/// fused kernels are instantiated for `n ≤ 16` ([`fused_apply`]).  On NTT
/// m=3 t=5 @4t, site-A fusion was already ~7.9/8 saturated at the prior
/// cap of 8 (MEM_STATS ops/acc≈7.9); raising to 16 cuts accumulator
/// re-streams roughly in half on the dense deferred tail.
const MEM_K: usize = 16;

/// Whether fused site `site` (0 deferred reduction, 1 `B'` build, 2
/// blocked pair rows) is on for this call.  Default on; `F4_FP_MEM=0` disables.
/// An accounted visitor call ([`solve_visit_accounted_v1`]) always runs the
/// one-update path: `VisitAccountingV1` was frozen on it and has not reviewed
/// the fused passes' memory and operation charges, so its preflight requires
/// the resolved default ([`mem_site_resolved`]) and the call itself turns the
/// fused sites off on its thread.
fn mem_site(site: usize) -> bool {
    mem_site_resolved(site) && !visit_accounting_active()
}

/// The process-wide, environment-resolved value behind [`mem_site`].
fn mem_site_resolved(site: usize) -> bool {
    static ON: std::sync::OnceLock<[bool; 3]> = std::sync::OnceLock::new();
    ON.get_or_init(|| {
        let on = std::env::var("F4_FP_MEM").as_deref() != Ok("0")
            && std::env::var("F4_FP_MEM_OLD").as_deref() != Ok("1");
        let off = |v: &str| std::env::var(v).as_deref() == Ok("0");
        [
            on && !off("F4_FP_MEM_A"),
            on && !off("F4_FP_MEM_B"),
            on && !off("F4_FP_MEM_C"),
        ]
    })[site]
}

/// `F4_FP_MEM_STATS=1`: per site, field operations, accumulator words
/// loaded and stored by the fused passes, and flushes; printed to stderr
/// after every [`f4`] call and reset.  The one-update path touches one
/// accumulator word per field operation, so its traffic is the ops.
fn mem_stats() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_FP_MEM_STATS").as_deref() == Ok("1"))
}

/// `[site * 3 + {0 ops, 1 acc words, 2 flushes}]`, then the largest
/// free-column count, reducer count and pair-row count seen, then the
/// wall-clock nanoseconds and calls of [`reduce_pairs_fl`] (12, 14) and
/// [`rref32_deferred`] (13, 15), old path or new (indicative only).
static MEM_STATS: [AtomicU64; 16] = [const { AtomicU64::new(0) }; 16];

/// Under `F4_FP_MEM_STATS=1`, adds the wall-clock time from its creation
/// to its drop to `MEM_STATS[12 + slot]` and one call to `[14 + slot]`.
struct MemTimer(usize, Option<Instant>);

impl MemTimer {
    fn new(slot: usize) -> Self {
        MemTimer(slot, mem_stats().then(Instant::now))
    }
}

impl Drop for MemTimer {
    fn drop(&mut self) {
        if let Some(t) = self.1 {
            MEM_STATS[12 + self.0]
                .fetch_add(t.elapsed().as_nanos() as u64, AtomicOrdering::Relaxed);
            MEM_STATS[14 + self.0].fetch_add(1, AtomicOrdering::Relaxed);
        }
    }
}

fn mem_stat(site: usize, ops: u64, acc: u64, flushes: u64) {
    if mem_stats() {
        MEM_STATS[site * 3].fetch_add(ops, AtomicOrdering::Relaxed);
        MEM_STATS[site * 3 + 1].fetch_add(acc, AtomicOrdering::Relaxed);
        MEM_STATS[site * 3 + 2].fetch_add(flushes, AtomicOrdering::Relaxed);
    }
}

fn mem_stats_report(ms: f64) {
    if !mem_stats() {
        return;
    }
    let v: Vec<u64> = MEM_STATS
        .iter()
        .map(|a| a.swap(0, AtomicOrdering::Relaxed))
        .collect();
    eprintln!(
        "{{\"mem_stats\":1,\"deferred\":[{},{},{}],\"bprime\":[{},{},{}],\"pairs\":[{},{},{}],\"max_free\":{},\"max_reducers\":{},\"max_pair_rows\":{},\"fl_ns\":{},\"deferred_ns\":{},\"fl_calls\":{},\"deferred_calls\":{},\"f4_ms\":{}}}",
        v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11],
        v[12], v[13], v[14], v[15], ms
    );
}

/// Pending updates of one accumulator: pivot rows, start columns and
/// factors, at most [`MEM_K`].
struct MemGroup<'a> {
    n: usize,
    piv: [&'a [u32]; MEM_K],
    from: [usize; MEM_K],
    f: [u64; MEM_K],
}

impl<'a> MemGroup<'a> {
    fn new() -> Self {
        MemGroup {
            n: 0,
            piv: [&[]; MEM_K],
            from: [0; MEM_K],
            f: [0; MEM_K],
        }
    }

    #[inline]
    fn push(&mut self, piv: &'a [u32], from: usize, f: u64) {
        self.piv[self.n] = piv;
        self.from[self.n] = from;
        self.f[self.n] = f;
        self.n += 1;
    }

    /// Apply the group to `acc[lo..hi]` (every start clipped to `lo`) and
    /// empty it; returns the accumulator words touched.  Starts are put in
    /// ascending order, then the columns between consecutive starts take
    /// the updates begun so far, so no pivot is read left of its start.
    ///
    /// Deferred site A pushes pivots in increasing column order, so the
    /// starts are already sorted — skip the insertion sort on that path.
    fn flush(&mut self, acc: &mut [u64], lo: usize, hi: usize, simd: u8) -> u64 {
        self.flush_sorted(acc, lo, hi, simd, /*assume_sorted=*/ false)
    }

    fn flush_sorted(
        &mut self,
        acc: &mut [u64],
        lo: usize,
        hi: usize,
        simd: u8,
        assume_sorted: bool,
    ) -> u64 {
        let n = self.n;
        self.n = 0;
        if n == 0 {
            return 0;
        }
        if !assume_sorted {
            // insertion sort by start (n <= MEM_K)
            for a in 1..n {
                let mut b = a;
                while b > 0 && self.from[b - 1] > self.from[b] {
                    self.from.swap(b - 1, b);
                    self.piv.swap(b - 1, b);
                    self.f.swap(b - 1, b);
                    b -= 1;
                }
            }
        }
        let first = self.from[0].max(lo);
        if first >= hi {
            return 0;
        }
        for s in 0..n {
            let a = self.from[s].max(lo);
            let b = if s + 1 < n {
                self.from[s + 1].max(lo).min(hi)
            } else {
                hi
            };
            if a < b {
                fused_apply(acc, &self.piv[..=s], &self.f[..=s], a, b, simd);
            }
        }
        (hi - first) as u64
    }
}

/// `acc[lo..hi] += Σ f[t]·piv[t][lo..hi]`, one accumulator pass.
#[inline]
fn fused_apply(acc: &mut [u64], piv: &[&[u32]], f: &[u64], lo: usize, hi: usize, simd: u8) {
    assert!(hi <= acc.len() && piv.iter().all(|p| p.len() >= hi) && f.len() == piv.len());
    #[cfg(target_arch = "x86_64")]
    if simd == 2 {
        macro_rules! go {
            ($($n:literal),*) => {
                match piv.len() {
                    // SAFETY: `lazy_simd_kind` verified AVX-512F; bounds asserted above.
                    $($n => unsafe { fused_avx512::<$n>(acc, piv, f, lo, hi) },)*
                    _ => unreachable!(),
                }
            };
        }
        go!(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16);
        return;
    }
    #[cfg(target_arch = "x86_64")]
    if simd == 1 {
        macro_rules! go {
            ($($n:literal),*) => {
                match piv.len() {
                    // SAFETY: `lazy_simd_kind` verified AVX2; bounds asserted above.
                    $($n => unsafe { fused_avx2::<$n>(acc, piv, f, lo, hi) },)*
                    _ => unreachable!(),
                }
            };
        }
        go!(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16);
        return;
    }
    let _ = simd;
    fused_scalar(acc, piv, f, lo, hi);
}

#[inline]
fn fused_scalar(acc: &mut [u64], piv: &[&[u32]], f: &[u64], lo: usize, hi: usize) {
    for i in lo..hi {
        let mut x = acc[i];
        for t in 0..piv.len() {
            x += f[t] * u64::from(piv[t][i]);
        }
        acc[i] = x;
    }
}

/// [`fused_apply`] with `N` updates in AVX2: per four columns one
/// accumulator load and store and `N` pivot loads.  Same schedule as
/// [`fused_avx512`]; used when AVX-512F is unavailable (the previous
/// fallback was scalar and left a large gap on AVX2-only hosts).
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn fused_avx2<const N: usize>(
    acc: &mut [u64],
    piv: &[&[u32]],
    f: &[u64],
    lo: usize,
    hi: usize,
) {
    use std::arch::x86_64::{
        __m128i, __m256i, _mm256_add_epi64, _mm256_cvtepu32_epi64, _mm256_loadu_si256,
        _mm256_mul_epu32, _mm256_set1_epi64x, _mm256_storeu_si256, _mm_loadu_si128,
    };
    let mut m = [_mm256_set1_epi64x(0); N];
    let mut ptr = [std::ptr::null::<u32>(); N];
    for t in 0..N {
        m[t] = _mm256_set1_epi64x(f[t] as i64);
        ptr[t] = piv[t].as_ptr();
    }
    let a = acc.as_mut_ptr();
    let mut i = lo;
    while i + 4 <= hi {
        // SAFETY: caller asserted `hi` within the accumulator and every
        // pivot row; loads and stores accept unaligned pointers.
        let mut cur = unsafe { _mm256_loadu_si256(a.add(i) as *const __m256i) };
        for t in 0..N {
            let v = unsafe { _mm_loadu_si128(ptr[t].add(i) as *const __m128i) };
            cur = _mm256_add_epi64(cur, _mm256_mul_epu32(_mm256_cvtepu32_epi64(v), m[t]));
        }
        unsafe { _mm256_storeu_si256(a.add(i) as *mut __m256i, cur) };
        i += 4;
    }
    while i < hi {
        let mut x = acc[i];
        for t in 0..N {
            x += f[t] * u64::from(piv[t][i]);
        }
        acc[i] = x;
        i += 1;
    }
}

/// [`fused_apply`] with `N` updates in AVX-512F: per eight columns one
/// accumulator load and store and `N` pivot loads.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f")]
unsafe fn fused_avx512<const N: usize>(
    acc: &mut [u64],
    piv: &[&[u32]],
    f: &[u64],
    lo: usize,
    hi: usize,
) {
    use std::arch::x86_64::{
        __m256i, __m512i, _mm256_loadu_si256, _mm512_add_epi64, _mm512_cvtepu32_epi64,
        _mm512_loadu_si512, _mm512_mul_epu32, _mm512_set1_epi64, _mm512_storeu_si512, _mm_prefetch,
        _MM_HINT_T0,
    };
    let mut m = [_mm512_set1_epi64(0); N];
    let mut ptr = [std::ptr::null::<u32>(); N];
    for t in 0..N {
        m[t] = _mm512_set1_epi64(f[t] as i64);
        ptr[t] = piv[t].as_ptr();
    }
    let a = acc.as_mut_ptr();
    let mut i = lo;
    while i + 8 <= hi {
        // Prefetch the next cache line of each pivot and the accumulator so
        // the mul/add pipeline is not stalled on L2 misses (NTT rows ~10k).
        // Matched A/B @4t: ~120 ms wall cut vs tip, same field_ops; dual
        // (+128 T1) prefetch regressed.
        if i + 64 <= hi {
            unsafe {
                _mm_prefetch(a.add(i + 64) as *const i8, _MM_HINT_T0);
                for t in 0..N {
                    _mm_prefetch(ptr[t].add(i + 64) as *const i8, _MM_HINT_T0);
                }
            }
        }
        // SAFETY: the caller asserted `hi` within the accumulator and every
        // pivot row; loads and stores accept unaligned pointers.
        let mut cur = unsafe { _mm512_loadu_si512(a.add(i) as *const __m512i) };
        for t in 0..N {
            let v = unsafe { _mm256_loadu_si256(ptr[t].add(i) as *const __m256i) };
            cur = _mm512_add_epi64(cur, _mm512_mul_epu32(_mm512_cvtepu32_epi64(v), m[t]));
        }
        unsafe { _mm512_storeu_si512(a.add(i) as *mut __m512i, cur) };
        i += 8;
    }
    while i < hi {
        let mut x = acc[i];
        for t in 0..N {
            x += f[t] * u64::from(piv[t][i]);
        }
        acc[i] = x;
        i += 1;
    }
}

/// Site A: [`reduce_lazy_by`] with up to [`MEM_K`] nonzero updates
/// applied per accumulator pass.  The factor of each pivot is taken from
/// `acc[c]` plus the group's pending contributions at `c`, which is the
/// value the one-update path sees there (exactly, as integers, up to its
/// normalisations, so the same residue).  The count of unnormalised
/// updates stays at most 256, as before.
fn reduce_lazy_by_fused(
    acc: &mut [u64],
    known: &[(usize, Vec<u32>)],
    sparse: &[Option<Box<[(u32, u32)]>>],
    fp: Barrett,
    simd: u8,
    pending: &mut usize,
) {
    let normalize_after = normalize_after_for(fp.p);
    let len = acc.len();
    let use_sparse = sparse_deferred_enabled() && sparse.len() == known.len();
    let mut g = MemGroup::new();
    let (mut ops, mut touched, mut flushes) = (0usize, 0u64, 0u64);
    // Leftmost column dirtied since the last normalize; columns before it
    // are already reduced residues and never written again (pivots ascend).
    let mut dirty_from = len;
    // Site A walks `known` in increasing pivot column, so MemGroup starts
    // are already sorted — `flush_sorted(..., true)` skips insertion sort.
    let mut flush =
        |g: &mut MemGroup, acc: &mut [u64], pending: &mut usize, dirty_from: &mut usize| {
            if g.n > 0 {
                *dirty_from =
                    (*dirty_from).min(g.from[0..g.n].iter().copied().min().unwrap_or(len));
            }
            if *pending + g.n > normalize_after {
                if *dirty_from < len {
                    normalize_lazy_from(acc, *dirty_from, fp);
                }
                *pending = 0;
                *dirty_from = len;
            }
            *pending += g.n;
            touched += g.flush_sorted(acc, 0, len, simd, true);
            flushes += 1;
        };
    for (i, (c, pivot)) in known.iter().enumerate() {
        let c = *c;
        let f = if g.n == 0 {
            // Hot miss path: no pending group — skip Barrett when the
            // coefficient is already a reduced residue (common after a
            // flush/normalise).
            let v = acc[c];
            if v == 0 {
                continue;
            }
            if v < fp.p {
                v
            } else {
                fp.reduce(v)
            }
        } else {
            let mut v = acc[c];
            for t in 0..g.n {
                v += g.f[t] * u64::from(g.piv[t][c]);
            }
            // Pending contribs are often zero at column `c` (sparse /
            // already-cleared); skip Barrett when the sum is already a
            // reduced residue — same value as `fp.reduce`.
            if v < fp.p {
                v
            } else {
                fp.reduce(v)
            }
        };
        if f != 0 {
            let factor = fp.p - f;
            if use_sparse {
                if let Some(nz) = sparse[i].as_deref() {
                    // Sparse pivot: update only nonzeros directly on `acc`.
                    // Do **not** flush the dense MemGroup — later factor
                    // reads already add pending group contributions at
                    // column `c`, and lazy adds commute — so dense
                    // fusion survives across interleaved sparse pivots.
                    if *pending + g.n + 1 > normalize_after {
                        if g.n > 0 {
                            flush(&mut g, acc, pending, &mut dirty_from);
                        }
                        if *pending >= normalize_after {
                            if dirty_from < len {
                                normalize_lazy_from(acc, dirty_from, fp);
                            }
                            *pending = 0;
                            dirty_from = len;
                        }
                    }
                    add_lazy_sparse(acc, nz, factor);
                    dirty_from = dirty_from.min(c);
                    *pending += 1;
                    if *pending >= normalize_after {
                        if g.n > 0 {
                            flush(&mut g, acc, pending, &mut dirty_from);
                        }
                        if dirty_from < len {
                            normalize_lazy_from(acc, dirty_from, fp);
                        }
                        *pending = 0;
                        dirty_from = len;
                    }
                    continue;
                }
            }
            g.push(pivot, c, factor);
            ops += len - c;
            #[cfg(target_arch = "x86_64")]
            if i + 1 < known.len() {
                let next = known[i + 1].1.as_ptr();
                // SAFETY: prefetch is a hint; `known[i+1].1` is a live Vec.
                unsafe {
                    core::arch::x86_64::_mm_prefetch(
                        next as *const i8,
                        core::arch::x86_64::_MM_HINT_T0,
                    );
                }
            }
            if g.n == MEM_K {
                flush(&mut g, acc, pending, &mut dirty_from);
            }
        }
    }
    if g.n > 0 {
        flush(&mut g, acc, pending, &mut dirty_from);
    }
    count_ops(ops);
    mem_stat(0, ops as u64, touched, flushes);
}

/// Site B: [`reduce_pairs_fl`] with the `B'` build fused (the factors
/// are the reducers' own coefficients, so any [`MEM_K`] updates of one
/// row go together).  The pair stage is the same call.
fn reduce_pairs_fl_mem(
    pair_rows: &[Vec<(u32, u64)>],
    reducers: &[Vec<(u32, u64)>],
    reducer_at: &[u32],
    free_cols: &[usize],
    n_cols: usize,
    fp: Barrett,
    deadline: Option<Instant>,
) -> Option<Vec<Vec<u32>>> {
    const NONE: u32 = u32::MAX;
    const NORMALIZE_AFTER: usize = 256;
    let simd = lazy_simd_kind();
    let n_free = free_cols.len();
    if mem_stats() {
        MEM_STATS[9].fetch_max(n_free as u64, AtomicOrdering::Relaxed);
        MEM_STATS[10].fetch_max(reducers.len() as u64, AtomicOrdering::Relaxed);
        MEM_STATS[11].fetch_max(pair_rows.len() as u64, AtomicOrdering::Relaxed);
    }
    let mut free_index = vec![NONE; n_cols];
    for (i, &c) in free_cols.iter().enumerate() {
        free_index[c] = i as u32;
    }
    let bstart: Vec<usize> = reducers
        .iter()
        .map(|r| free_cols.partition_point(|&c| c <= r[0].0 as usize))
        .collect();
    let mut order: Vec<usize> = (0..reducers.len()).collect();
    order.sort_unstable_by_key(|&k| std::cmp::Reverse(reducers[k][0].0));
    let mut position = vec![0usize; reducers.len()];
    for (pos, &k) in order.iter().enumerate() {
        position[k] = pos;
    }
    let mut bprime: Vec<Vec<u32>> = vec![Vec::new(); reducers.len()];
    // flush a group into `acc`, normalising first when the group would
    // take the unnormalised updates past the bound
    let flush = |g: &mut MemGroup, acc: &mut [u64], pending: &mut usize, st: &mut (u64, u64)| {
        if *pending + g.n > NORMALIZE_AFTER {
            normalize_lazy(acc, fp);
            *pending = 0;
        }
        *pending += g.n;
        st.0 += g.flush(acc, 0, n_free, simd);
        st.1 += 1;
    };
    let against_finished = |k: usize, block_start: usize, bprime: &Vec<Vec<u32>>| {
        let mut acc = vec![0u64; n_free];
        let mut pending = 0usize;
        let mut later: Vec<(usize, u64)> = Vec::new();
        let mut g = MemGroup::new();
        let (mut ops, mut st) = (0usize, (0u64, 0u64));
        for &(c, v) in &reducers[k][1..] {
            let fi = free_index[c as usize];
            if fi != NONE {
                acc[fi as usize] += v;
            } else {
                let j = reducer_at[c as usize] as usize;
                if position[j] < block_start {
                    g.push(&bprime[j], bstart[j], fp.p - v);
                    ops += n_free - bstart[j];
                    if g.n == MEM_K {
                        flush(&mut g, &mut acc, &mut pending, &mut st);
                    }
                } else {
                    later.push((j, v));
                }
            }
        }
        if g.n > 0 {
            flush(&mut g, &mut acc, &mut pending, &mut st);
        }
        count_ops(ops);
        mem_stat(1, ops as u64, st.0, st.1);
        (acc, pending, later)
    };
    for block in order.chunks(FL_BLOCK) {
        if deadline.is_some_and(|d| Instant::now() > d) {
            return None;
        }
        let block_start = position[block[0]];
        let bp = &bprime;
        let mut partial: Vec<(Vec<u64>, usize, Vec<(usize, u64)>)> =
            if block.len() * n_free > PAR_WORK {
                block
                    .par_iter()
                    .map(|&k| against_finished(k, block_start, bp))
                    .collect()
            } else {
                block
                    .iter()
                    .map(|&k| against_finished(k, block_start, bp))
                    .collect()
            };
        for (&k, (acc, pending, later)) in block.iter().zip(partial.iter_mut()) {
            let mut g = MemGroup::new();
            let (mut ops, mut st) = (0usize, (0u64, 0u64));
            for &(j, v) in later.iter() {
                debug_assert!(position[j] < position[k]);
                g.push(&bprime[j], bstart[j], fp.p - v);
                ops += n_free - bstart[j];
                if g.n == MEM_K {
                    flush(&mut g, acc, pending, &mut st);
                }
            }
            if g.n > 0 {
                flush(&mut g, acc, pending, &mut st);
            }
            count_ops(ops);
            mem_stat(1, ops as u64, st.0, st.1);
            bprime[k] = acc.iter().map(|&x| fp.reduce(x) as u32).collect();
        }
    }
    if fl_blocked_pairs() {
        return reduce_pairs_blocked(
            pair_rows,
            &bprime,
            &bstart,
            reducer_at,
            &free_index,
            n_free,
            fp,
            deadline,
        );
    }
    let reduce_pair = |r: &Vec<(u32, u64)>| -> Option<Vec<u32>> {
        if deadline.is_some_and(|d| Instant::now() > d) {
            return None;
        }
        let mut acc = vec![0u64; n_free];
        let mut pending = 0usize;
        for &(c, v) in r {
            let fi = free_index[c as usize];
            if fi != NONE {
                acc[fi as usize] += v;
            } else {
                let j = reducer_at[c as usize] as usize;
                add_lazy(&mut acc, &bprime[j], bstart[j], fp.p - v, simd);
                pending += 1;
                if pending == NORMALIZE_AFTER {
                    normalize_lazy(&mut acc, fp);
                    pending = 0;
                }
            }
        }
        Some(acc.iter().map(|&x| fp.reduce(x) as u32).collect())
    };
    if pair_rows.len() * n_free > PAR_WORK {
        pair_rows.par_iter().map(reduce_pair).collect()
    } else {
        pair_rows.iter().map(reduce_pair).collect()
    }
}

/// Site C: [`reduce_pairs_blocked`] with each row's updates over a column
/// tile fused [`MEM_K`] at a time: the hits are taken row by row (by
/// reducer within a row), so a row's tile of accumulators stays in L1
/// across its updates and the block's `B'` tiles are read from L2.  The
/// sum is the same exact integer sum, in another order.
fn reduce_pairs_blocked_mem(
    pair_rows: &[Vec<(u32, u64)>],
    bprime: &[Vec<u32>],
    bstart: &[usize],
    reducer_at: &[u32],
    free_index: &[u32],
    n_free: usize,
    fp: Barrett,
    deadline: Option<Instant>,
) -> Option<Vec<Vec<u32>>> {
    const NONE: u32 = u32::MAX;
    assert!(
        pair_u64_acc_safe(fp.p, bprime.len()) && bprime.len() < 1 << 31,
        "accumulator bound"
    );
    let pair_tile = fl_pair_tile();
    let simd = lazy_simd_kind();
    let block = |rows: &[Vec<(u32, u64)>]| -> Option<Vec<Vec<u32>>> {
        if deadline.is_some_and(|d| Instant::now() > d) {
            return None;
        }
        let mut acc: Vec<Vec<u64>> = vec![vec![0u64; n_free]; rows.len()];
        // (row of the block, reducer, factor), grouped by row
        let mut hits: Vec<(u32, u32, u64)> = Vec::new();
        for (i, r) in rows.iter().enumerate() {
            for &(c, v) in r {
                let fi = free_index[c as usize];
                if fi != NONE {
                    acc[i][fi as usize] += v;
                } else {
                    hits.push((i as u32, reducer_at[c as usize], fp.p - v));
                }
            }
        }
        hits.sort_unstable_by_key(|&(i, j, _)| (i, j));
        let (mut touched, mut flushes) = (0u64, 0u64);
        let mut from = 0;
        while from < n_free {
            let to = (from + pair_tile).min(n_free);
            let mut h = 0;
            while h < hits.len() {
                let i = hits[h].0;
                let row = &mut acc[i as usize];
                let mut g = MemGroup::new();
                while h < hits.len() && hits[h].0 == i {
                    let (_, j, factor) = hits[h];
                    let j = j as usize;
                    h += 1;
                    if bstart[j].max(from) >= to {
                        continue;
                    }
                    g.push(&bprime[j], bstart[j], factor);
                    if g.n == MEM_K {
                        touched += g.flush(row, from, to, simd);
                        flushes += 1;
                    }
                }
                if g.n > 0 {
                    touched += g.flush(row, from, to, simd);
                    flushes += 1;
                }
            }
            from = to;
        }
        let ops: usize = hits
            .iter()
            .map(|&(_, j, _)| n_free - bstart[j as usize])
            .sum();
        count_ops(ops);
        mem_stat(2, ops as u64, touched, flushes);
        Some(
            acc.into_iter()
                .map(|a| a.into_iter().map(|x| fp.reduce(x) as u32).collect())
                .collect(),
        )
    };
    // the f4-parallel dispatch (or, under `F4_FP_PAR_OLD=1`, the old one)
    let o0 = pp_ops();
    let (spread, rows_per_block) = pairs_blocked_dispatch(pair_rows, n_free);
    let blocks: Vec<Option<Vec<Vec<u32>>>> = if spread {
        pair_rows.par_chunks(rows_per_block).map(block).collect()
    } else {
        pair_rows.chunks(rows_per_block).map(block).collect()
    };
    pp_add(
        if spread { PP_PAIRS_PAR } else { PP_PAIRS_SER },
        pp_ops() - o0,
    );
    let mut out = Vec::with_capacity(pair_rows.len());
    for b in blocks {
        out.extend(b?);
    }
    Some(out)
}

/// Where a dense reduction stands, shown to the in-step snapshot hook at a
/// column boundary (`phase` 0, forward, `c` the next column) or before a
/// back-substitution row (`phase` 1, `i` the row about to be cleared).
struct RrefView<'a> {
    phase: u32,
    c: usize,
    pr: usize,
    i: usize,
    pivots: &'a [usize],
    rows: &'a [Vec<u64>],
}

/// Row-reduce `rows` (dense, entries in `[0, p)`) to reduced echelon form
/// in place: zero rows are dropped, the rest sorted by pivot column, whose
/// list is returned.  `None` when the deadline passed first.
fn rref(rows: &mut Vec<Vec<u64>>, fp: Barrett, deadline: Option<Instant>) -> Option<Vec<usize>> {
    rref_ckpt(rows, fp, deadline, None, None)
}

/// [`rref`] that can start from a snapshot `(phase, c, pr, i, pivots)` of its
/// own partly reduced `rows`, and that shows its position to `hook` at column
/// boundaries; a hook returning `true` stops the reduction (`None`).
fn rref_ckpt(
    rows: &mut Vec<Vec<u64>>,
    fp: Barrett,
    deadline: Option<Instant>,
    resume: Option<(u32, usize, usize, usize, Vec<usize>)>,
    mut hook: Option<&mut dyn FnMut(&RrefView) -> bool>,
) -> Option<Vec<usize>> {
    let p = fp.p;
    let n_cols = rows.first().map_or(0, |r| r.len());
    let (phase0, c0, mut pr, i0, mut pivots) = match resume {
        Some((ph, c, pr, i, pv)) => (ph, c, pr, i, pv),
        None => (0, 0, 0, 0, Vec::new()),
    };
    // backward phase: rows `1..i_excl` are still to be cleared, from the top down
    let mut i_excl = i0 + 1;
    if phase0 == 0 {
        // forward: echelon form
        for c in c0..n_cols {
            if pr >= rows.len() {
                break;
            }
            if c % 32 == 0 && deadline.is_some_and(|d| Instant::now() > d) {
                return None;
            }
            if let Some(h) = hook.as_mut() {
                let view = RrefView {
                    phase: 0,
                    c,
                    pr,
                    i: 0,
                    pivots: &pivots,
                    rows,
                };
                if h(&view) {
                    return None;
                }
            }
            let found = (pr..rows.len()).find(|&r| rows[r][c] != 0);
            count_words(found.map_or(rows.len(), |r| r + 1) as u64 - pr as u64);
            let Some(r) = found else {
                continue;
            };
            rows.swap(pr, r);
            let inv = invmod(rows[pr][c], p);
            let mut ops = 0usize;
            for x in rows[pr][c..].iter_mut() {
                if *x != 0 {
                    *x = fp.reduce(*x * inv);
                    ops += 1;
                }
            }
            count_ops(ops);
            count_norm(ops);
            let (head, tail) = rows.split_at_mut(pr + 1);
            let prow = &head[pr];
            let parallel = tail.len() * (n_cols - c) > PAR_WORK;
            match sparse_tail(prow, c) {
                Some(nz) => eliminate_rows(tail, parallel, |row| eliminate_sparse(row, &nz, c, fp)),
                None => eliminate_rows(tail, parallel, |row| eliminate(row, prow, c, fp)),
            }
            pivots.push(c);
            pr += 1;
        }
        rows.truncate(pr);
        i_excl = pr;
    }
    // backward: clear each pivot column above its pivot
    for i in (1..i_excl).rev() {
        if deadline.is_some_and(|d| Instant::now() > d) {
            return None;
        }
        if let Some(h) = hook.as_mut() {
            let view = RrefView {
                phase: 1,
                c: 0,
                pr,
                i,
                pivots: &pivots,
                rows,
            };
            if h(&view) {
                return None;
            }
        }
        let c = pivots[i];
        let (head, tail) = rows.split_at_mut(i);
        let prow = &tail[0];
        let parallel = head.len() * (n_cols - c) > PAR_WORK;
        match sparse_tail(prow, c) {
            Some(nz) => eliminate_rows(head, parallel, |row| eliminate_sparse(row, &nz, c, fp)),
            None => eliminate_rows(head, parallel, |row| eliminate(row, prow, c, fp)),
        }
    }
    Some(pivots)
}

/// Token-routed wide-field RREF for the checkpoint-free accounted profile.
///
/// The legacy route remains the aggregate/Rayon implementation above. The
/// owned route is deliberately serial: accounted entry admits exactly one
/// Rayon worker, and keeping each mutation on the token owner makes an
/// accounting refusal a typed prefix rather than work that can outlive it.
fn rref_routed(
    rows: &mut Vec<Vec<u64>>,
    fp: Barrett,
    deadline: Option<Instant>,
    account: VisitHelperAccount<'_>,
) -> Result<Option<Vec<usize>>, F4Stop> {
    if matches!(account, VisitHelperAccount::LegacyTls) {
        return Ok(rref(rows, fp, deadline));
    }
    rref_owned(rows, fp, deadline, account)
}

fn eliminate_rows_owned(
    rows: &mut [Vec<u64>],
    pivot: &[u64],
    col: usize,
    fp: Barrett,
    meter: ReducerMeter<'_>,
) -> Result<(), F4Stop> {
    meter.control()?;
    let sparse = sparse_tail(pivot, col);
    let dense_operations = sparse.is_none().then(|| {
        pivot[col..]
            .iter()
            .filter(|&&coefficient| coefficient != 0)
            .count()
    });
    for row in rows {
        meter.control()?;
        if row[col] == 0 {
            continue;
        }
        let operations = sparse
            .as_ref()
            .map_or_else(|| dense_operations.unwrap_or(0), Vec::len);
        meter.admit_matrix_update(operations)?;
        let observed = match sparse.as_deref() {
            Some(nonzero) => eliminate_sparse(row, nonzero, col, fp),
            None => eliminate(row, pivot, col, fp),
        };
        debug_assert_eq!(observed, operations);
        meter.finish_matrix_update(operations);
    }
    Ok(())
}

fn rref_owned(
    rows: &mut Vec<Vec<u64>>,
    fp: Barrett,
    deadline: Option<Instant>,
    account: VisitHelperAccount<'_>,
) -> Result<Option<Vec<usize>>, F4Stop> {
    let meter = ReducerMeter::from(account);
    meter.control()?;
    let n_cols = rows.first().map_or(0, Vec::len);
    let mut pivots = Vec::new();
    let mut pivot_row = 0usize;
    for col in 0..n_cols {
        if pivot_row >= rows.len() {
            break;
        }
        if col % 32 == 0 && deadline.is_some_and(|limit| Instant::now() > limit) {
            return Ok(None);
        }
        let mut found = None;
        for candidate in pivot_row..rows.len() {
            if meter.observe_word(|| rows[candidate][col] != 0)? {
                found = Some(candidate);
                break;
            }
        }
        let Some(found) = found else {
            continue;
        };
        rows.swap(pivot_row, found);
        let operations = rows[pivot_row][col..]
            .iter()
            .filter(|&&coefficient| coefficient != 0)
            .count();
        let inverse = meter.pivot_inverse(rows[pivot_row][col], fp, operations)?;
        for coefficient in &mut rows[pivot_row][col..] {
            if *coefficient != 0 {
                *coefficient = barrett_mul_raw(*coefficient, inverse, fp);
            }
        }
        meter.finish_pivot(operations);

        let (head, tail) = rows.split_at_mut(pivot_row + 1);
        eliminate_rows_owned(tail, &head[pivot_row], col, fp, meter)?;
        pivots.push(col);
        pivot_row += 1;
    }
    rows.truncate(pivot_row);
    for i in (1..pivot_row).rev() {
        if deadline.is_some_and(|limit| Instant::now() > limit) {
            return Ok(None);
        }
        let col = pivots[i];
        let (head, tail) = rows.split_at_mut(i);
        eliminate_rows_owned(head, &tail[0], col, fp, meter)?;
    }
    Ok(Some(pivots))
}

#[allow(clippy::too_many_arguments)]
fn reduce_pair_row_wide_owned(
    row: &[(u32, u64)],
    reducers: &[Vec<(u32, u64)>],
    reducer_at: &[u32],
    free_columns: &[usize],
    column_count: usize,
    p: u64,
    fp: Barrett,
    lazy_limit: usize,
    deadline: Option<Instant>,
    account: VisitHelperAccount<'_>,
) -> Result<Option<Vec<u64>>, F4Stop> {
    let meter = ReducerMeter::from(account);
    meter.control()?;
    if deadline.is_some_and(|limit| Instant::now() > limit) {
        return Ok(None);
    }
    let mut accumulator = vec![0u64; column_count];
    for &(column, value) in row {
        accumulator[column as usize] = value;
    }
    let first_column = row
        .first()
        .map_or(column_count, |&(column, _)| column as usize);
    if lazy_limit >= 64 {
        let mut pending = 0usize;
        for column in first_column..column_count {
            let reducer_index = reducer_at[column];
            if reducer_index == u32::MAX || accumulator[column] == 0 {
                continue;
            }
            let factor = fp.reduce(accumulator[column]);
            if factor == 0 {
                continue;
            }
            let reducer = &reducers[reducer_index as usize][1..];
            meter.admit_matrix_update(reducer.len())?;
            accumulator[column] = 0;
            let negative = p - factor;
            for &(target, value) in reducer {
                accumulator[target as usize] += negative * value;
            }
            meter.finish_matrix_update(reducer.len());
            pending += 1;
            if pending == lazy_limit {
                normalize_lazy(&mut accumulator, fp);
                pending = 0;
            }
        }
        return Ok(Some(
            free_columns
                .iter()
                .map(|&column| fp.reduce(accumulator[column]))
                .collect(),
        ));
    }

    for column in first_column..column_count {
        let factor = accumulator[column];
        let reducer_index = reducer_at[column];
        if factor == 0 || reducer_index == u32::MAX {
            continue;
        }
        let reducer = &reducers[reducer_index as usize][1..];
        meter.admit_matrix_update(reducer.len())?;
        accumulator[column] = 0;
        let negative = p - factor;
        for &(target, value) in reducer {
            let entry = &mut accumulator[target as usize];
            *entry = fp.reduce(*entry + negative * value);
        }
        meter.finish_matrix_update(reducer.len());
    }
    Ok(Some(
        free_columns
            .iter()
            .map(|&column| accumulator[column])
            .collect(),
    ))
}

/// Degree-bounded F4.
pub fn f4(input: &[Poly], n_vars: usize, p: u64, opts: &F4Options) -> F4Report {
    f4_with_visit_account(input, n_vars, p, opts, VisitAccount::Off)
}

fn f4_accounting_stopped_report() -> F4Report {
    F4Report {
        basis: Vec::new(),
        inconsistent: false,
        degree_reached: 0,
        solving_degree: 0,
        solving_degree_max: 0,
        max_cols_to_solution: 0,
        steps_to_solution: 0,
        steps: 0,
        max_rows: 0,
        max_cols: 0,
        ms: 0.0,
        timed_out: false,
        resource_limit: None,
        pairs_above_bound: 0,
        staircase_at_stop: None,
        field_ops: 0,
        blocked_steps: 0,
        trace_mismatch: false,
        hilbert: HilbertStop::Off,
        hilbert_check_ops: 0,
        resumed_ms: 0.0,
        first_hilbert_deviation_degree: None,
        last_hilbert_deviation_degree: None,
        staircase_extinction_degree: None,
        hilbert_deviations: Vec::new(),
    }
}

fn f4_with_visit_account(
    input: &[Poly],
    n_vars: usize,
    p: u64,
    opts: &F4Options,
    account: VisitAccount<'_>,
) -> F4Report {
    if matches!(account, VisitAccount::Off) && visit_accounting_unsuspended_active() {
        visit_account_block(
            "accounting_token_missing",
            None,
            "native F4 entered an active solver ledger without its borrowed token",
        );
        return f4_accounting_stopped_report();
    }
    if account.control().stopped() {
        return f4_accounting_stopped_report();
    }
    notify_progress(F4Progress {
        event: "begin",
        variables: n_vars,
        step: 0,
        degree: 0,
        rows: input.len(),
        columns: 0,
        productive_degree: 0,
        field_multiplications: 0,
        elapsed_ms: 0.0,
    });
    let report = f4_dispatch(input, n_vars, p, opts, account, TraceMode::Off);
    if account.control().stopped() {
        return f4_accounting_stopped_report();
    }
    mem_stats_report(report.ms);
    notify_progress(F4Progress {
        event: "complete",
        variables: n_vars,
        step: report.steps,
        degree: report.degree_reached,
        rows: report.max_rows,
        columns: report.max_cols,
        productive_degree: report.solving_degree_max,
        field_multiplications: report.field_ops,
        elapsed_ms: report.ms,
    });
    report
}

/// The Hilbert function `prod_i (1 + t + ... + t^(d_i - 1))` of a complete
/// intersection of forms of degrees `d_i`, as coefficients `h[0..=sum(d_i-1)]`.
pub fn complete_intersection_hilbert(degrees: &[u32]) -> Vec<usize> {
    let mut h = vec![1usize];
    for &d in degrees {
        let mut next = vec![0usize; h.len() + d as usize - 1];
        for (i, &c) in h.iter().enumerate() {
            for e in 0..d as usize {
                next[i + e] += c;
            }
        }
        h = next;
    }
    h
}

/// The semi-regular (Bardet) Hilbert function of `m` forms of the given
/// `degrees` in `n_vars` variables: the coefficients of
/// `prod_i (1 - t^{d_i}) / (1 - t)^{n_vars}` up to the first non-positive one,
/// which is the degree of regularity. This is the generic expectation a
/// first-fall degree is measured against; for a square system (`m == n_vars`)
/// it agrees with [`complete_intersection_hilbert`], and for an over-determined
/// one it uses the right `(1 - t)^{n_vars}` denominator and truncates, where
/// the complete-intersection form would not.
pub fn semi_regular_hilbert(degrees: &[u32], n_vars: usize) -> Option<Vec<usize>> {
    semi_regular_hilbert_before(degrees, n_vars, None)
}

fn semi_regular_hilbert_before(
    degrees: &[u32],
    n_vars: usize,
    deadline: Option<Instant>,
) -> Option<Vec<usize>> {
    let sum_d = degrees
        .iter()
        .try_fold(0usize, |sum, &d| sum.checked_add(d as usize))?;
    let max_deg = sum_d.checked_add(n_vars)?.checked_add(2)?;
    // 1 / (1 - t)^{n_vars} up to max_deg: n_vars prefix-sum passes from [1,0,0,…].
    let count = max_deg.checked_add(1)?;
    let mut s = Vec::<i128>::new();
    s.try_reserve_exact(count).ok()?;
    s.resize(count, 0);
    s[0] = 1;
    for _ in 0..n_vars {
        if deadline.is_some_and(|d| Instant::now() >= d) {
            return None;
        }
        for k in 1..=max_deg {
            s[k] = s[k].checked_add(s[k - 1])?;
        }
    }
    // multiply by prod_i (1 - t^{d_i}).
    for &d in degrees {
        if deadline.is_some_and(|d| Instant::now() >= d) {
            return None;
        }
        let d = d as usize;
        if d == 0 || d > max_deg {
            continue;
        }
        for k in (d..=max_deg).rev() {
            s[k] = s[k].checked_sub(s[k - d])?;
        }
    }
    // Coefficients up to (not including) the first non-positive one.
    let mut out = Vec::new();
    for &c in &s {
        if c <= 0 {
            break;
        }
        out.push(usize::try_from(c).ok()?);
    }
    Some(out)
}

/// Compare the computed basis's leading-monomial staircase with the generic
/// semi-regular expectation. This is not a closure-space computation or a
/// top-form syzygy calculation, so it cannot establish first/last fall degree.
/// Extinction refers only to this computed leading ideal, not regularity of
/// the homogeneous top-form system. A degree bound may leave a partial basis.
/// The scan is diagnostic only and does not affect solving or charged work.
// Diagnostic-only counting must not mutate the native staircase counter.
// Return no value if the caller's original deadline or integer range is exhausted.
fn diagnostic_staircase_count(
    lms: &[&[u32]],
    n_vars: usize,
    degree: u32,
    deadline: Option<Instant>,
) -> Option<usize> {
    fn count(
        k: usize,
        left: u32,
        mono: &mut [u32],
        lms: &[&[u32]],
        deadline: Option<Instant>,
    ) -> Option<usize> {
        if deadline.is_some_and(|d| Instant::now() >= d) {
            return None;
        }
        if k + 1 == mono.len() {
            mono[k] = left;
            for lm in lms {
                if deadline.is_some_and(|d| Instant::now() >= d) {
                    return None;
                }
                if divides(lm, mono) {
                    return Some(0);
                }
            }
            return Some(1);
        }
        let mut result = 0usize;
        for exponent in 0..=left {
            mono[k] = exponent;
            result = result.checked_add(count(k + 1, left - exponent, mono, lms, deadline)?)?;
        }
        Some(result)
    }
    if deadline.is_some_and(|d| Instant::now() >= d) {
        return None;
    }
    if n_vars == 0 {
        return Some(usize::from(degree == 0 && lms.is_empty()));
    }
    let mut mono = vec![0; n_vars];
    count(0, degree, &mut mono, lms, deadline)
}

fn hilbert_diagnostic(
    input: &[Poly],
    basis: &[Poly],
    n_vars: usize,
    deadline: Option<Instant>,
) -> (Option<u32>, Option<u32>, Option<u32>, Vec<HilbertDeviation>) {
    let degs: Vec<u32> = input
        .iter()
        .filter_map(|f| f.iter().map(|(e, _)| total_degree(e)).max())
        .filter(|&d| d > 0)
        .collect();
    if degs.is_empty() {
        return (None, None, None, Vec::new());
    }
    let Some(expected) = semi_regular_hilbert_before(&degs, n_vars, deadline) else {
        return (None, None, None, Vec::new());
    };
    let lms: Vec<&[u32]> = basis
        .iter()
        .filter(|f| !f.is_empty())
        .map(|f| f[0].0.as_slice())
        .collect();
    // Scan the degrees the expectation covers, then on until the quotient
    // vanishes (the computed staircase extinction), with a hard
    // cap so a positive-dimensional ideal still terminates.
    let scan_max = expected.len() as u32 + n_vars as u32 + 1;
    let mut first_fall = None;
    let mut last_fall = None;
    let mut dreg = None;
    let mut falls = Vec::with_capacity(expected.len() + 1);
    for d in 0..=scan_max {
        let exp = expected.get(d as usize).copied().unwrap_or(0);
        let Some(real) = diagnostic_staircase_count(&lms, n_vars, d, deadline) else {
            return (None, None, None, Vec::new());
        };
        let is_below_expectation = real < exp;
        if is_below_expectation {
            if first_fall.is_none() {
                first_fall = Some(d);
            }
            last_fall = Some(d);
        }
        falls.push(HilbertDeviation {
            degree: d,
            hilbert_expected: exp,
            hilbert_realized: real,
            is_below_expectation,
        });
        // No standard monomial remains in this degree of the computed staircase.
        if d > 0 && real == 0 {
            dreg = Some(d);
            break;
        }
    }
    (first_fall, last_fall, dreg, falls)
}

/// [`F4Options::stopping_by_hilbert`]: certify that the leading forms are a
/// regular sequence, run the Hilbert rule, and fall back to the plain run
/// when the certificate fails.
fn f4_hilbert_guarded(
    input: &[Poly],
    n_vars: usize,
    p: u64,
    opts: &F4Options,
    chunk: usize,
    account: VisitAccount<'_>,
    mut trace: TraceMode,
) -> F4Report {
    let ops0 = field_ops_now();
    let t0 = Instant::now();
    let degs: Vec<u32> = input
        .iter()
        .map(|f| f.iter().map(|(e, _)| total_degree(e)).max().unwrap_or(0))
        .collect();
    let mut plain = opts.clone();
    plain.stop_hilbert = None;
    let mut check_ops = 0u64;
    let mut status = HilbertStop::CheckFailed;
    if input.len() == n_vars
        && degs.iter().all(|&d| d >= 1)
        && matches!(opts.order, Ordering::Grevlex)
    {
        // F4 on the leading forms.  A finite staircase of any subset of the
        // ideal `(h)` makes `R/(h)` finite-dimensional, so the `n` forms in
        // `n` variables are a regular sequence (Lemma 1); the Macaulay
        // degree `sum(d_i - 1) + 1` bounds the degrees that matter.
        let mut lead = Vec::with_capacity(input.len());
        for (f, &d) in input.iter().zip(&degs) {
            let t: Vec<(Vec<u32>, u64)> = f
                .iter()
                .filter(|(e, _)| total_degree(e) == d)
                .cloned()
                .collect();
            let normalized = match normalise_routed(&t, p, opts.order, account.into()) {
                Ok(normalized) => normalized,
                Err(F4Stop::Accounting) => return f4_accounting_stopped_report(),
                Err(_) => unreachable!("normalization has no non-accounting stop"),
            };
            lead.push(normalized);
            if account.control().stopped() {
                return f4_accounting_stopped_report();
            }
        }
        let bound: usize = degs.iter().map(|&d| d as usize).product();
        let dreg: u32 = degs.iter().map(|d| d - 1).sum::<u32>() + 1;
        let mut co = F4Options::new(opts.order, dreg.min(opts.max_degree));
        co.deadline = opts.deadline;
        co.stop_staircase = Some(bound);
        // Which pairs the check skips does not matter for its soundness, only
        // that the staircase it ends with is finite; skipping by the Hilbert
        // function is a heuristic here that makes the check cheap.
        co.hilbert_expect = Some(complete_intersection_hilbert(&degs));
        co.max_pairs_per_step = Some(chunk);
        let r = f4_with_arithmetic(
            &lead,
            n_vars,
            p,
            &co,
            arithmetic_mode(),
            account,
            TraceMode::Off,
        );
        if account.control().stopped() {
            return f4_accounting_stopped_report();
        }
        check_ops = r.field_ops;
        let lms: Vec<&[u32]> = r.basis.iter().map(|g| g[0].0.as_slice()).collect();
        if !r.timed_out && !r.inconsistent && lead.iter().all(|f| !f.is_empty()) {
            let finite_staircase = staircase_at_most(&lms, n_vars, bound).is_some();
            if account.control().stopped() {
                return f4_accounting_stopped_report();
            }
            if finite_staircase {
                status = HilbertStop::Applied;
            }
        }
    }
    if status == HilbertStop::Applied {
        let mut o = plain.clone();
        o.hilbert_expect = Some(complete_intersection_hilbert(&degs));
        o.max_pairs_per_step = Some(chunk);
        // the main run is the one a trace records or replays (the check
        // on the leading forms is never traced)
        let r = f4_with_arithmetic(
            input,
            n_vars,
            p,
            &o,
            arithmetic_mode(),
            account,
            trace.reborrow(),
        );
        if account.control().stopped() {
            return f4_accounting_stopped_report();
        }
        if r.hilbert == HilbertStop::Applied {
            return F4Report {
                field_ops: field_ops_now() - ops0,
                ms: t0.elapsed().as_secs_f64() * 1e3,
                hilbert_check_ops: check_ops,
                ..r
            };
        }
        status = HilbertStop::Violated;
    }
    // The fallback full run.  A recording keeps only this run's steps; a
    // replay does not apply to it (the recorded run stopped by the Hilbert
    // rule) and reports the divergence.
    let replayed = matches!(trace, TraceMode::Replay(_));
    let fallback = match &mut trace {
        TraceMode::Record(t) => {
            **t = F4Trace::default();
            TraceMode::Record(t)
        }
        _ => TraceMode::Off,
    };
    let r = f4_with_arithmetic(
        input,
        n_vars,
        p,
        &plain,
        arithmetic_mode(),
        account,
        fallback,
    );
    if account.control().stopped() {
        return f4_accounting_stopped_report();
    }
    F4Report {
        field_ops: field_ops_now() - ops0,
        ms: t0.elapsed().as_secs_f64() * 1e3,
        hilbert: status,
        hilbert_check_ops: check_ops,
        trace_mismatch: r.trace_mismatch || replayed,
        ..r
    }
}

fn f4_with_arithmetic(
    input: &[Poly],
    n_vars: usize,
    p: u64,
    opts: &F4Options,
    mode: u8,
    account: VisitAccount<'_>,
    mut trace: TraceMode<'_>,
) -> F4Report {
    let t0 = Instant::now();
    let ops0 = field_ops_now();
    // Time and field operations spent before a resumed checkpoint.
    let carried = std::cell::Cell::new(Duration::ZERO);
    let ops_carry = std::cell::Cell::new(0u64);
    let mut blocked_steps = 0usize;
    let debug = std::env::var("F4_DEBUG").is_ok();
    let _pp_guard = par_prof().then_some(PpGuard);
    if debug {
        eprintln!(
            "f4: {} polys in {n_vars} vars over F_{p}, degrees {:?}",
            input.len(),
            input
                .iter()
                .map(|f| f.iter().map(|(e, _)| total_degree(e)).max().unwrap_or(0))
                .collect::<Vec<_>>()
        );
    }
    let fp = Barrett::new(p);
    let narrow = mode != 0 && p <= 1 << 16;
    let deferred = mode == 2 && narrow;
    let fp32 = narrow.then(|| Barrett32::new(p));
    let ord = opts.order;
    let mut basis: Vec<Poly> = Vec::new();
    let mut alive: Vec<bool> = Vec::new();
    let mut pairs: Vec<Pair> = Vec::new();
    let mut pairs_above_bound = 0usize;
    // Pairs over the degree bound, kept so Gebauer–Möller can retire them:
    // `pairs_above_bound` counts the ones still standing.
    let mut above: Vec<Pair> = Vec::new();
    let mut basis_terms = 0usize;
    let mut trace_monomials = 0usize;
    let mut steps = 0usize;
    let mut max_rows = 0usize;
    let mut max_cols = 0usize;
    let mut degree_reached = 0u32;
    let mut solving_degree = 0u32;
    let mut learned = (0u32, 0usize, 0usize);
    let gm = gebauer_moeller();
    let mut packed = (matches!(ord, Ordering::Grevlex)
        && opts.resource_limits.is_none()
        && n_vars <= 15
        && opts.max_degree < 128
        && input.iter().flatten().all(|(e, _)| total_degree(e) < 128)
        && packed_enabled())
    .then(|| Packed::new(n_vars));
    let mut lm_packed: Option<Vec<u128>> = packed.as_ref().map(|_| Vec::new());
    // New basis elements of a plain packed run stay packed (`F4_FP_LAZY_POLY=0` opts out):
    // `basis` holds a one-term stub (the leading term), and the packed terms and coefficients
    // live here and in `packed`.  During a packed run only the leading term of a basis element is
    // read (pairs, criteria, divisibility); its matrix rows take the coefficients from this map,
    // and `report` expands the alive elements.  Elements that die are never expanded.
    let lazy_polys: std::cell::RefCell<FxMap<usize, (Vec<u128>, Vec<u64>)>> =
        std::cell::RefCell::new(FxMap::default());
    // `learned` is (solving_degree_max, max_cols_to_solution, steps_to_solution).
    let report = |basis: &[Poly],
                  alive: &[bool],
                  inconsistent,
                  dr,
                  sd,
                  steps,
                  mr,
                  mc,
                  to: bool,
                  pab,
                  learned: (u32, usize, usize),
                  bs: usize| {
        let b: Vec<Poly> = if inconsistent {
            vec![vec![(vec![0; n_vars], 1)]]
        } else {
            let lazy = lazy_polys.borrow();
            basis
                .iter()
                .enumerate()
                .zip(alive)
                .filter(|(_, &a)| a)
                .map(|((k, f), _)| match lazy.get(&k) {
                    Some((t, c)) => t
                        .iter()
                        .zip(c)
                        .map(|(&m, &v)| (unpack(m, n_vars), v))
                        .collect(),
                    None => f.clone(),
                })
                .collect()
        };
        let (dff, dlf, ddreg, dfalls) = if opts.record_hilbert_diagnostics
            && opts.resource_limits.is_none()
            && !inconsistent
            && !to
        {
            hilbert_diagnostic(input, &b, n_vars, opts.deadline)
        } else {
            (None, None, None, Vec::new())
        };
        F4Report {
            basis: b,
            inconsistent,
            degree_reached: dr,
            solving_degree: sd,
            solving_degree_max: learned.0,
            max_cols_to_solution: learned.1,
            steps_to_solution: learned.2,
            steps,
            max_rows: mr,
            max_cols: mc,
            ms: (t0.elapsed() + carried.get()).as_secs_f64() * 1e3,
            timed_out: to,
            resource_limit: None,
            pairs_above_bound: pab,
            staircase_at_stop: None,
            field_ops: ops_carry.get() + (field_ops_now() - ops0),
            blocked_steps: bs,
            trace_mismatch: false,
            hilbert: HilbertStop::Off,
            hilbert_check_ops: 0,
            resumed_ms: carried.get().as_secs_f64() * 1e3,
            first_hilbert_deviation_degree: dff,
            last_hilbert_deviation_degree: dlf,
            staircase_extinction_degree: ddreg,
            hilbert_deviations: dfalls,
        }
    };

    // A refused operation returns diagnostics, but no partial basis which a
    // caller could accidentally interpret as a certificate of an empty ideal.
    macro_rules! abort_call {
        ($stop:expr) => {{
            let stop: F4Stop = $stop.into();
            let mut r = report(
                &[],
                &[],
                false,
                degree_reached,
                solving_degree,
                steps,
                max_rows,
                max_cols,
                matches!(&stop, F4Stop::Deadline),
                pairs_above_bound,
                learned,
                blocked_steps,
            );
            if let F4Stop::Resource(limit) = stop {
                r.resource_limit = Some(limit);
            }
            return r;
        }};
    }
    macro_rules! admit {
        ($check:expr) => {
            if let Err(stop) = $check {
                abort_call!(stop);
            }
        };
    }
    macro_rules! account_or_abort {
        ($control:expr) => {
            if $control.stopped() {
                abort_call!(F4Stop::Accounting);
            }
        };
    }
    macro_rules! bounded_deadline {
        () => {
            if opts.resource_limits.is_some() && opts.deadline.is_some_and(|d| Instant::now() > d) {
                abort_call!(F4Stop::Deadline);
            }
        };
    }
    account_or_abort!(account.control());
    if let Some(limits) = &opts.resource_limits {
        let incompatible = if opts.checkpoint.is_some()
            || opts.checkpoint_stop_after.is_some()
            || opts.checkpoint_in_step.is_some()
            || opts.checkpoint_stop_in_rref.is_some()
        {
            Some("checkpoint")
        } else if opts.stop_hilbert.is_some()
            || opts.hilbert_expect.is_some()
            || opts.record_hilbert_diagnostics
        {
            Some("hilbert")
        } else if opts.stop_staircase.is_some() {
            Some("staircase")
        } else if opts.capture_run_log {
            Some("run_log")
        } else {
            None
        };
        if let Some(option) = incompatible {
            admit!(Err::<(), _>(unsupported_resource_option(option)));
        }
        admit!(limits.check(
            "input",
            "symbolic_monomials",
            input.iter().try_fold(0usize, |n, f| n.checked_add(f.len())),
            limits.max_symbolic_monomials,
        ));
    }
    if opts.checkpoint.is_some() {
        assert!(
            matches!(trace, TraceMode::Off)
                && opts.hilbert_expect.is_none()
                && opts.stop_hilbert.is_none()
                && opts.stop_staircase.is_none()
                && !opts.capture_run_log,
            "checkpointing is not combined with traces, the Hilbert or staircase stops, or the run log"
        );
    }

    // add a polynomial to the basis: pairs under the Gebauer–Möller
    // criteria (or the product criterion alone, `F4_FP_GM=0`) and the
    // degree bound; drop basis elements it makes redundant.  With `lmp`
    // (the packed leading monomials, kept in step with `basis`) every test
    // runs on packed monomials.
    #[allow(clippy::too_many_arguments)]
    fn add(
        f: Poly,
        basis: &mut Vec<Poly>,
        alive: &mut Vec<bool>,
        pairs: &mut Vec<Pair>,
        above: &mut Vec<Pair>,
        max_degree: u32,
        pairs_above_bound: &mut usize,
        gm: bool,
        lmp: Option<&mut Vec<u128>>,
        limits: Option<&F4ResourceLimits>,
        deadline: Option<Instant>,
        account: VisitAccount<'_>,
    ) -> Result<(), F4Stop> {
        let (account_phase, control) = account.phase_scope(VisitAccountingPhaseV1::CriticalPairs);
        if control.stopped() {
            return Err(F4Stop::Accounting);
        }
        let k = basis.len();
        let n = f[0].0.len();
        let new: Vec<(usize, Vec<u32>, u128)> = match lmp {
            Some(lmp) => {
                let h = pack(&f[0].0);
                let lms: &[u128] = lmp;
                // Default F4 (visit accounting off) uses the packed fast path:
                // hundreds of UPDATE calls per dense step, no TLS charge traffic.
                let new = if matches!(account, VisitAccount::Off) {
                    gm_update_packed(h, lms, pairs, above, alive, k, gm, limits, deadline)?
                } else {
                    gm_update(
                        &h,
                        |i| lms[i],
                        pairs,
                        above,
                        |pr| pr.lcm_p,
                        alive,
                        k,
                        gm,
                        |a, b| packed_divides(*a, *b),
                        |a, b| packed_lcm(*a, *b),
                        |a, b| packed_coprime(*a, *b),
                        limits,
                        deadline,
                        account.into(),
                    )?
                };
                lmp.push(h);
                // Defer unpack: most pairs are retired by later criterion B
                // before a step selects them; symbolic unpacks `lcm_p` then.
                new.into_iter().map(|(i, l)| (i, Vec::new(), l)).collect()
            }
            None => {
                let h = f[0].0.clone();
                let new = gm_update(
                    &h,
                    |i| basis[i][0].0.clone(),
                    pairs,
                    above,
                    |pr| pr.lcm.clone(),
                    alive,
                    k,
                    gm,
                    |a, b| divides(a, b),
                    |a, b| lcm(a, b),
                    |a, b| a.iter().zip(b).all(|(x, y)| *x == 0 || *y == 0),
                    limits,
                    deadline,
                    account.into(),
                )?;
                new.into_iter().map(|(i, l)| (i, l, 0)).collect()
            }
        };
        if account.control().stopped() {
            return Err(F4Stop::Accounting);
        }
        for (i, l, lp) in new {
            let d = if lp != 0 {
                packed_degree(lp, n)
            } else {
                total_degree(&l)
            };
            let pair = Pair {
                i,
                j: k,
                lcm: l,
                lcm_p: lp,
                degree: d,
            };
            if d > max_degree {
                above.push(pair);
            } else {
                pairs.push(pair);
            }
        }
        *pairs_above_bound = above.len();
        basis.push(f);
        alive.push(true);
        drop(account_phase);
        if account.control().stopped() {
            return Err(F4Stop::Accounting);
        }
        Ok(())
    }

    {
        let (account_phase, control) =
            account.phase_scope(VisitAccountingPhaseV1::InputNormalization);
        account_or_abort!(control);
        for f in input {
            bounded_deadline!();
            let f = match normalise_routed(f, p, ord, account.into()) {
                Ok(f) => f,
                Err(stop) => abort_call!(stop),
            };
            account_or_abort!(account.control());
            if f.is_empty() {
                continue;
            }
            if total_degree(&f[0].0) == 0 {
                return report(&basis, &alive, true, 0, 0, 0, 0, 0, false, 0, (0, 0, 0), 0);
            }
            basis_terms += f.len();
            account_or_abort!(account.charge_usize(VisitAccountingCounter::BasisTerms, f.len()));
            admit!(add(
                f,
                &mut basis,
                &mut alive,
                &mut pairs,
                &mut above,
                opts.max_degree,
                &mut pairs_above_bound,
                gm,
                lm_packed.as_mut(),
                opts.resource_limits.as_ref(),
                opts.resource_limits.and(opts.deadline),
                account,
            ));
        }
        drop(account_phase);
        account_or_abort!(account.control());
    }
    let input_lms_now: Vec<Vec<u32>> = basis.iter().map(|f| f[0].0.clone()).collect();
    let mut input_mismatch = false;
    match &mut trace {
        TraceMode::Record(t) => {
            trace_monomials = input_lms_now.len();
            t.input_lms = input_lms_now;
        }
        TraceMode::Replay(c) => {
            // other input leading monomials: not this trace's shape, a full run
            if c.node.get().input_lms != input_lms_now {
                input_mismatch = true;
            }
        }
        TraceMode::Off | TraceMode::RecordBranch(_) => {}
    }
    let mut replay_step = 0usize;
    let mut mismatch = false;
    if input_mismatch {
        mismatch = true;
        trace = TraceMode::Off;
    }
    // interreduce the input (tails included) so the first matrix is small
    let mut staircase_at_stop: Option<usize> = None;
    let mut hilbert_violated = false;
    let mut stair = StairTracker::new(n_vars);
    RUN_LOG.with(|l| *l.borrow_mut() = RunLog::default());

    let ck_fp = opts
        .checkpoint
        .as_ref()
        .map(|_| ckpt::fingerprint(input, n_vars, p, opts, mode, gm, packed.is_some()));
    let mut resumed_opts: Option<F4Options> = None;
    let mut resume_rref: Option<ckpt::RrefLoaded> = None;
    // (elapsed, field operations) of the loop-top checkpoint just read: the first
    // step of a resumed run starts from exactly what is on disk, so it needs no
    // rewrite of that file, and an in-step snapshot of it binds to these values.
    let mut disk_top: Option<(Duration, u64)> = None;
    if let (Some((path, _)), Some(fp)) = (&opts.checkpoint, ck_fp) {
        let t_read = Instant::now();
        if let Some(l) = ckpt::load_best(path, Some(fp)) {
            eprintln!(
                "f4: resumed {} at step {}, {:.1} s of the budget already spent, {} basis elements, {} pairs (read in {:.1} s)",
                path.display(),
                l.steps,
                l.elapsed.as_secs_f64(),
                l.basis.len(),
                l.pairs.len(),
                t_read.elapsed().as_secs_f64()
            );
            disk_top = Some((l.elapsed, l.field_ops));
            basis = l.basis;
            alive = l.alive;
            pairs = l.pairs;
            above = l.above;
            pairs_above_bound = l.pairs_above_bound;
            steps = l.steps;
            max_rows = l.max_rows;
            max_cols = l.max_cols;
            degree_reached = l.degree_reached;
            solving_degree = l.solving_degree;
            learned = l.learned;
            blocked_steps = l.blocked_steps;
            lm_packed = packed
                .as_ref()
                .map(|_| basis.iter().map(|f| pack(&f[0].0)).collect());
            carried.set(l.elapsed);
            ops_carry.set(l.field_ops);
            let mut spent = l.elapsed;
            // An in-step snapshot of the step that follows this checkpoint: only
            // the wide arithmetic without weights writes one, and only that
            // path reads it. The resumed step skips the reducer pass and the
            // finished part of the reduction, so its counts continue from the
            // snapshot's.
            if !deferred && opts.weights.is_none() {
                let t_rref = Instant::now();
                if let Some(r) = ckpt::load_rref(&ckpt::rref_path(path), fp, l.steps, l.elapsed) {
                    eprintln!(
                        "f4: in-step snapshot found: phase {}, column {}, {} pivots, {:.1} s spent, {} rows (read in {:.1} s)",
                        r.phase,
                        r.c,
                        r.pivots.len(),
                        r.elapsed.as_secs_f64(),
                        r.rows.len(),
                        t_rref.elapsed().as_secs_f64()
                    );
                    carried.set(r.elapsed);
                    ops_carry.set(r.ops);
                    spent = r.elapsed;
                    resume_rref = Some(r);
                }
            }
            // the deadline counts the time already spent
            let mut o = opts.clone();
            o.deadline = opts
                .deadline
                .map(|d| d.checked_sub(spent).unwrap_or_else(Instant::now));
            resumed_opts = Some(o);
        }
    }
    let opts = resumed_opts.as_ref().unwrap_or(opts);
    let mut last_ckpt = Instant::now();

    loop {
        if let (Some(h), false) = (&opts.hilbert_expect, hilbert_violated) {
            while let Some(d) = pairs.iter().map(|pr| pr.degree).min() {
                let lms: Vec<&[u32]> = if stair_scan() {
                    basis
                        .iter()
                        .zip(&alive)
                        .filter(|(_, &a)| a)
                        .map(|(f, _)| f[0].0.as_slice())
                        .collect()
                } else {
                    Vec::new()
                };
                let want = |k: u32| h.get(k as usize).copied().unwrap_or(0);
                let mut met = true;
                for k in 0..=d {
                    let unc = if stair_scan() {
                        uncovered_in_degree(&lms, n_vars, k)
                    } else {
                        stair.count(&basis, &alive, k)
                    };
                    if unc < want(k) {
                        // fewer standard monomials than the complete
                        // intersection allows: the certificate was wrong
                        hilbert_violated = true;
                        RUN_LOG.with(|l| l.borrow_mut().violated = true);
                        met = false;
                        break;
                    }
                    met &= unc == want(k);
                }
                if !met {
                    break;
                }
                let before = pairs.len();
                if (d as usize..h.len()).all(|k| h[k] == 0) {
                    pairs.clear();
                } else {
                    pairs.retain(|pr| pr.degree != d);
                }
                RUN_LOG.with(|l| l.borrow_mut().dropped_pairs += before - pairs.len());
            }
        }
        if let TraceMode::Replay(c) = &trace {
            let t = c.node.get();
            if replay_step - c.base >= t.steps.len() {
                // the recorded run's end: the recorded staircase, or the
                // pairs still pending are processed as a full run
                let lms: Vec<&[u32]> = basis
                    .iter()
                    .zip(&alive)
                    .filter(|(_, &a)| a)
                    .map(|(f, _)| f[0].0.as_slice())
                    .collect();
                match (
                    t.stopped,
                    opts.stop_staircase
                        .and_then(|b| staircase_at_most(&lms, n_vars, b)),
                ) {
                    (true, Some(count)) => {
                        staircase_at_stop = Some(count);
                        break;
                    }
                    _ => {
                        mismatch = t.stopped;
                        trace = TraceMode::Off;
                        if pairs.is_empty() {
                            break;
                        }
                    }
                }
            }
        } else if pairs.is_empty() {
            break;
        }
        if debug {
            eprintln!("f4: {} pairs pending, basis {}", pairs.len(), basis.len());
        }
        // the loop-top values a checkpoint of this step's top records
        let (mut top_el, mut top_ops, mut wrote_top) = match disk_top.take() {
            Some((e, o)) => (e, o, true),
            None => (
                t0.elapsed() + carried.get(),
                ops_carry.get() + (field_ops_now() - ops0),
                false,
            ),
        };
        if let (Some((path, every)), Some(fp)) = (&opts.checkpoint, ck_fp) {
            let stop = opts.checkpoint_stop_after.is_some_and(|k| steps >= k);
            if stop || last_ckpt.elapsed() >= *every {
                let tw = Instant::now();
                if wrote_top {
                    // rewriting the file this step started from: record the values of now
                    top_el = t0.elapsed() + carried.get();
                    top_ops = ops_carry.get() + (field_ops_now() - ops0);
                }
                let snap = ckpt::Snap {
                    fingerprint: fp,
                    n_vars,
                    elapsed: top_el,
                    field_ops: top_ops,
                    basis: &basis,
                    alive: &alive,
                    pairs: &pairs,
                    above: &above,
                    pairs_above_bound,
                    steps,
                    max_rows,
                    max_cols,
                    degree_reached,
                    solving_degree,
                    learned,
                    blocked_steps,
                };
                match ckpt::save(path, &snap) {
                    Ok(bytes) => {
                        wrote_top = true;
                        // a snapshot of an earlier step is stale now
                        std::fs::remove_file(ckpt::rref_path(path)).ok();
                        eprintln!(
                            "f4: checkpoint {} at step {steps}: {bytes} bytes in {:.1} s",
                            path.display(),
                            tw.elapsed().as_secs_f64()
                        )
                    }
                    Err(e) => eprintln!("f4: CHECKPOINT WRITE FAILED {}: {e}", path.display()),
                }
                last_ckpt = Instant::now();
                if stop {
                    return report(
                        &basis,
                        &alive,
                        false,
                        degree_reached,
                        solving_degree,
                        steps,
                        max_rows,
                        max_cols,
                        true,
                        pairs_above_bound,
                        learned,
                        blocked_steps,
                    );
                }
            }
        }
        if let Some(d) = opts.deadline {
            if Instant::now() > d {
                return report(
                    &basis,
                    &alive,
                    false,
                    degree_reached,
                    solving_degree,
                    steps,
                    max_rows,
                    max_cols,
                    true,
                    pairs_above_bound,
                    learned,
                    blocked_steps,
                );
            }
        }
        let ops_step0 = opts.capture_run_log.then(field_ops_now);
        let tp0 = Instant::now();
        // The step-top state an in-step snapshot needs: the pending pairs before
        // this step takes its own out, and the counters before it changes them.
        let top: Option<StepTop> = (opts.checkpoint.is_some()
            && opts.checkpoint_in_step.is_some()
            && opts.max_pairs_per_step.is_none())
        .then(|| StepTop {
            pairs: pairs.clone(),
            steps,
            max_rows,
            max_cols,
            degree_reached,
            solving_degree,
            learned,
            blocked_steps,
            elapsed: top_el,
            ops: top_ops,
        });
        let resume_here = resume_rref.take();
        let mut top_written = wrote_top;
        let mut last_snap = Instant::now();
        let mut snaps = 0usize;
        // symbolic preprocessing
        let (account_symbolic, control) =
            account.phase_scope(VisitAccountingPhaseV1::SymbolicPreprocessing);
        account_or_abort!(control);
        let recording = trace.recording();
        let mut rows_poly: Vec<(usize, Vec<u32>)> = Vec::new(); // (basis index, multiplier)
        let mut seen: FxSet<(usize, Vec<u32>)> = FxSet::default();
        let d;
        let mut selected_len = 0usize;
        if let TraceMode::Replay(c) = &trace {
            // the recorded useful rows of this step stand in for the pairs
            let step = &c.node.get().steps[replay_step - c.base];
            replay_step += 1;
            d = step.degree;
            degree_reached = degree_reached.max(d);
            // the pairs stay as `add` accumulates them: a replay that diverges
            // (or ends off the recorded staircase) finishes as a full run
            // over all of them
            for (idx, m) in &step.rows {
                bounded_deadline!();
                if *idx >= basis.len() {
                    let mut r = report(
                        &basis,
                        &alive,
                        false,
                        degree_reached,
                        solving_degree,
                        steps,
                        max_rows,
                        max_cols,
                        false,
                        pairs_above_bound,
                        learned,
                        blocked_steps,
                    );
                    r.trace_mismatch = true;
                    return r;
                }
                if let Some(limits) = &opts.resource_limits {
                    admit!(limits.symbolic_step(rows_poly.len().saturating_add(1), 0, recording));
                }
                if seen.insert((*idx, m.clone())) {
                    rows_poly.push((*idx, m.clone()));
                }
            }
        } else {
            let selected = {
                let (account_pairs, control) =
                    account.phase_scope(VisitAccountingPhaseV1::CriticalPairs);
                account_or_abort!(control);
                d = pairs.iter().map(|pr| pr.degree).min().unwrap();
                degree_reached = degree_reached.max(d);
                let (selected, rest): (Vec<Pair>, Vec<Pair>) =
                    pairs.drain(..).partition(|pr| pr.degree == d);
                pairs = rest;
                let mut selected = selected;
                if let Some(c) = opts.max_pairs_per_step {
                    if selected.len() > c {
                        if selected.first().is_some_and(|pr| pr.lcm_p != 0) {
                            // Packed grevlex key: same order as `cmp_monomial`
                            // on unpacked exponents (degree then reverse lex).
                            let key = |pr: &Pair| -> u128 {
                                let x = pr.lcm_p;
                                let mut deg = 0u128;
                                let mut k = 0u128;
                                for i in 0..n_vars {
                                    let e = (x >> (8 * i)) & 0xff;
                                    deg += e;
                                    k |= (127 - e) << (8 * i);
                                }
                                deg << (8 * n_vars) | k
                            };
                            selected.sort_by_key(key);
                        } else {
                            selected.sort_by(|a, b| cmp_monomial(&a.lcm, &b.lcm, ord));
                        }
                        pairs.extend(selected.split_off(c));
                    }
                }
                account_or_abort!(account.charge_usize(
                    VisitAccountingCounter::CriticalPairsSelected,
                    selected.len(),
                ));
                drop(account_pairs);
                account_or_abort!(account.control());
                selected
            };
            selected_len = selected.len();
            for pr in &selected {
                bounded_deadline!();
                let lcm_owned: Option<Vec<u32>> = if pr.lcm_p != 0 && pr.lcm.is_empty() {
                    Some(unpack(pr.lcm_p, n_vars))
                } else {
                    None
                };
                let lcm: &[u32] = lcm_owned.as_deref().unwrap_or(&pr.lcm);
                for &idx in &[pr.i, pr.j] {
                    let m: Vec<u32> = lcm
                        .iter()
                        .zip(&basis[idx][0].0)
                        .map(|(a, b)| a - b)
                        .collect();
                    if let Some(limits) = &opts.resource_limits {
                        admit!(limits.symbolic_step(
                            rows_poly.len().saturating_add(1),
                            0,
                            recording
                        ));
                    }
                    if seen.insert((idx, m.clone())) {
                        rows_poly.push((idx, m));
                    }
                }
            }
        }
        let n_pair_rows = rows_poly.len();
        let (cols, sparse, tp1): (Cols, Vec<Vec<(u32, u64)>>, Instant) = if let Some(pk) =
            packed.as_mut()
        {
            if account.enabled() {
                account_or_abort!(account.block(
                    "uninstrumented_branch",
                    None,
                    "packed symbolic preprocessing is not yet allocation-complete",
                ));
            }
            pk.extend(&basis);
            let pk = &*pk;
            // Spread over threads only from `F4_FP_PAR_SYM_SEEDS` seed rows
            // (unless `F4_FP_PAR_OLD=1`): below it the rounds are too small
            // to pay for their dispatches.  Both give the same matrix.
            let min_seeds = if par_old() { 64 } else { sym_par_min_seeds() };
            let t_sym = Instant::now();
            let sym_par = symbolic_parallel()
                && rayon::current_num_threads() > 1
                && rows_poly.len() >= min_seeds;
            pp_add(if sym_par { PP_SYM_PAR } else { PP_SYM_SEQ }, 1);
            pp_add(PP_SYM_SEEDS, rows_poly.len() as u64);
            // A replayed step rebuilds its matrix from frozen preprocessing
            // when the current terms fit the frozen ones ([`FrozenStep`]).
            let slot = match &trace {
                TraceMode::Replay(c) if freeze_enabled() => {
                    Some(&c.node.get().steps[replay_step - 1 - c.base].frozen)
                }
                _ => None,
            };
            let frozen = slot.and_then(|f| f.0.read().unwrap().clone());
            let rebuilt = frozen.as_ref().and_then(|fz| fz.rebuild(&pk.terms));
            let (extra, cols_packed, row_cols) = if let Some(r) = rebuilt {
                FROZEN_HITS.fetch_add(1, AtomicOrdering::Relaxed);
                r
            } else if let (Some(f), Some(old)) = (slot, frozen.as_ref()) {
                // Widen the frozen copy to the union of its supports and the
                // current ones (each element's terms merged in term order),
                // preprocess that once, and rebuild the current step from it.
                // The supports converge to the generic ones in a few systems.
                let mut terms = pk.terms.clone();
                for (i, ft) in &old.support {
                    terms[*i] = merge_terms(ft, &pk.terms[*i], |x| pk.grevlex_key(x));
                }
                let wide = Packed {
                    n: pk.n,
                    guard: pk.guard,
                    terms,
                    lms: pk.lms.clone(),
                };
                let union = wide.symbolic(&rows_poly, &alive, true);
                let new = FrozenStep::from_symbolic(
                    &wide.terms,
                    &rows_poly,
                    &union.0,
                    &union.1,
                    &union.2,
                );
                let r = new
                    .rebuild(&pk.terms)
                    .expect("the union contains the current supports");
                *f.0.write().unwrap() = Some(std::sync::Arc::new(new));
                r
            } else {
                let computed = if sym_par {
                    pk.symbolic_par(&rows_poly, &alive)
                } else {
                    pk.symbolic(&rows_poly, &alive, true)
                };
                if let Some(f) = slot {
                    let new = FrozenStep::from_symbolic(
                        &pk.terms,
                        &rows_poly,
                        &computed.0,
                        &computed.1,
                        &computed.2,
                    );
                    *f.0.write().unwrap() = Some(std::sync::Arc::new(new));
                }
                computed
            };
            pp_add(PP_SYM_NS, pp_ns(t_sym));
            let tp1 = Instant::now();
            let idxs: Vec<usize> = rows_poly
                .iter()
                .map(|(i, _)| *i)
                .chain(extra.iter().map(|&(i, _)| i))
                .collect();
            // the reducer rows' multipliers are read back only by a recording
            // run (its trace); elsewhere they stay packed
            if trace.recording() {
                rows_poly.extend(extra.iter().map(|&(i, m)| (i, unpack(m, n_vars))));
            }
            // Small steps (most of them, and all of `solve`'s specialised
            // runs) are cheaper on one thread than handed to the pool: the
            // hand-off wakes a worker and waits for it, which costs more than
            // building a few short rows.
            let lazy_guard = lazy_polys.borrow();
            let lazy_map: &FxMap<usize, (Vec<u128>, Vec<u64>)> = &lazy_guard;
            let to_sparse = |(rc, &idx): (Vec<u32>, &usize)| -> Vec<(u32, u64)> {
                match lazy_map.get(&idx) {
                    Some((_, coef)) => rc.into_iter().zip(coef).map(|(c, &v)| (c, v)).collect(),
                    None => rc
                        .into_iter()
                        .zip(&basis[idx])
                        .map(|(c, (_, v))| (c, *v))
                        .collect(),
                }
            };
            let sparse: Vec<Vec<(u32, u64)>> = if row_cols.len() * cols_packed.len() > PAR_WORK {
                row_cols.into_par_iter().zip(&idxs).map(to_sparse).collect()
            } else {
                row_cols.into_iter().zip(&idxs).map(to_sparse).collect()
            };
            // columns stay packed: only the terms of new polynomials are unpacked
            (Cols::Packed(cols_packed, n_vars), sparse, tp1)
        } else {
            let mut monomials: FxSet<Vec<u32>> = FxSet::default();
            let mut done: FxSet<Vec<u32>> = FxSet::default();
            let mut queue: Vec<Vec<u32>> = Vec::new();
            // One scratch monomial; a heap copy only for a monomial not seen.
            let mut em: Vec<u32> = vec![0; n_vars];
            for (idx, m) in &rows_poly {
                bounded_deadline!();
                for (e, _) in &basis[*idx] {
                    for (k, x) in em.iter_mut().enumerate() {
                        *x = e[k] + m[k];
                    }
                    if !monomials.contains(em.as_slice()) {
                        if let Some(limits) = &opts.resource_limits {
                            admit!(limits.symbolic_step(
                                rows_poly.len(),
                                monomials.len().saturating_add(1),
                                recording,
                            ));
                        }
                        monomials.insert(em.clone());
                        queue.push(em.clone());
                    }
                }
                let lm: Vec<u32> = basis[*idx][0].0.iter().zip(m).map(|(x, y)| x + y).collect();
                done.insert(lm);
            }
            while let Some(mono) = queue.pop() {
                bounded_deadline!();
                if done.contains(&mono) {
                    continue;
                }
                done.insert(mono.clone());
                // one reducer: the alive basis element with the largest leading
                // monomial dividing it (any would do)
                if let Some(idx) =
                    (0..basis.len()).find(|&i| alive[i] && divides(&basis[i][0].0, &mono))
                {
                    let m: Vec<u32> = mono
                        .iter()
                        .zip(&basis[idx][0].0)
                        .map(|(a, b)| a - b)
                        .collect();
                    if let Some(limits) = &opts.resource_limits {
                        admit!(limits.symbolic_step(
                            rows_poly.len().saturating_add(1),
                            monomials.len(),
                            recording,
                        ));
                    }
                    if seen.insert((idx, m.clone())) {
                        for (e, _) in &basis[idx] {
                            for (k, x) in em.iter_mut().enumerate() {
                                *x = e[k] + m[k];
                            }
                            if !monomials.contains(em.as_slice()) {
                                if let Some(limits) = &opts.resource_limits {
                                    admit!(limits.symbolic_step(
                                        rows_poly.len().saturating_add(1),
                                        monomials.len().saturating_add(1),
                                        recording,
                                    ));
                                }
                                monomials.insert(em.clone());
                                queue.push(em.clone());
                            }
                        }
                        rows_poly.push((idx, m));
                    }
                }
            }
            if let Some(limits) = &opts.resource_limits {
                admit!(limits.matrix("matrix", rows_poly.len(), monomials.len(), recording));
            }
            let tp1 = Instant::now();
            // matrix: columns in decreasing monomial order, rows sparse
            let (account_columns, control) =
                account.phase_scope(VisitAccountingPhaseV1::ColumnOrdering);
            account_or_abort!(control);
            let mut cols: Vec<Vec<u32>> = monomials.into_iter().collect();
            cols.sort_unstable_by(|a, b| cmp_monomial(b, a, ord));
            let col_of: FxMap<&[u32], u32> = cols
                .iter()
                .enumerate()
                .map(|(i, m)| (m.as_slice(), i as u32))
                .collect();
            let n_cols = cols.len();
            drop(account_columns);
            account_or_abort!(account.control());
            // `(column, coefficient)` in increasing column order, so the
            // leading term first; every row is monic
            let (account_matrix, control) =
                account.phase_scope(VisitAccountingPhaseV1::MatrixConstruction);
            account_or_abort!(control);
            let to_sparse = |(idx, m): &(usize, Vec<u32>)| -> Vec<(u32, u64)> {
                let mut em = vec![0u32; n_vars];
                basis[*idx]
                    .iter()
                    .map(|(e, c)| {
                        for (k, x) in em.iter_mut().enumerate() {
                            *x = e[k] + m[k];
                        }
                        (col_of[em.as_slice()], *c)
                    })
                    .collect()
            };
            // small steps (most of them, and all of `solve`'s specialised
            // runs) are cheaper on one thread than dispatched
            let parallel = rows_poly.len() * n_cols > PAR_WORK;
            let sparse: Vec<Vec<(u32, u64)>> = if parallel {
                rows_poly.par_iter().map(to_sparse).collect()
            } else {
                rows_poly.iter().map(to_sparse).collect()
            };
            drop(account_matrix);
            account_or_abort!(account.control());
            (Cols::Plain(cols), sparse, tp1)
        };
        drop(account_symbolic);
        account_or_abort!(account.control());
        let n_cols = cols.len();
        let (account_matrix, control) =
            account.phase_scope(VisitAccountingPhaseV1::MatrixConstruction);
        account_or_abort!(control);
        account_or_abort!(
            account.charge_usize(VisitAccountingCounter::SymbolicRows, rows_poly.len())
        );
        account_or_abort!(account.charge_usize(VisitAccountingCounter::MatrixRows, sparse.len()));
        account_or_abort!(account.charge_usize(VisitAccountingCounter::MatrixColumns, n_cols));
        account_or_abort!(account.charge_product(
            VisitAccountingCounter::MatrixEntries,
            sparse.len(),
            n_cols,
        ));
        let parallel = sparse.len() * n_cols > PAR_WORK;
        let tp2 = Instant::now();
        let mut input_lm = vec![false; n_cols];
        for r in &sparse {
            input_lm[r[0].0 as usize] = true;
        }
        max_rows = max_rows.max(sparse.len());
        max_cols = max_cols.max(n_cols);
        notify_progress(F4Progress {
            event: "matrix",
            variables: n_vars,
            step: steps,
            degree: d,
            rows: sparse.len(),
            columns: n_cols,
            productive_degree: learned.0,
            field_multiplications: field_ops_now() - ops0,
            elapsed_ms: t0.elapsed().as_secs_f64() * 1000.0,
        });
        steps += 1;
        // bitop/v1 (`jv_bitops`, off unless a study turns it on): symbolic
        // preprocessing and the matrix build, charged per entry of this
        // step's matrix (the monomial product, two words; the monomial-set
        // probe and the column-index probe), per column (the done-set probe,
        // the reducer search over the basis at its bound, the column sort),
        // and the pair rows' scans over the reducer columns
        if super::jv_bitops::enabled() || account.enabled() {
            let entries = sparse.iter().try_fold(0u64, |sum, row| {
                sum.checked_add(u64::try_from(row.len()).ok()?)
            });
            let nc = u64::try_from(n_cols).ok();
            if let (Some(entries), Some(nc)) = (entries, nc) {
                if let Some(probes) = entries.checked_mul(2).and_then(|n| n.checked_add(nc)) {
                    super::jv_bitops::probes(probes, 2);
                    if let Some(words) = probes.checked_mul(2) {
                        account_or_abort!(
                            account.charge(VisitAccountingCounter::HashProbes, probes)
                        );
                        account_or_abort!(
                            account.charge(VisitAccountingCounter::WordOperations, words)
                        );
                    } else {
                        account_or_abort!(account.block(
                            "counter_overflow",
                            Some("word_operations"),
                            format!("checked probe word product {probes} * 2 failed"),
                        ));
                    }
                } else {
                    account_or_abort!(account.block(
                        "counter_overflow",
                        Some("hash_probes"),
                        "symbolic probe count overflowed",
                    ));
                }
                let sort = super::jv_bitops::sort_cost(n_cols);
                account_or_abort!(account.charge(VisitAccountingCounter::SortComparisons, sort));
                let basis_words = nc.checked_mul(u64::try_from(basis.len()).unwrap_or(u64::MAX));
                let words = entries
                    .checked_mul(2)
                    .and_then(|n| n.checked_add(sort))
                    .and_then(|n| n.checked_add(basis_words?));
                if let Some(words) = words {
                    super::jv_bitops::words(words);
                    account_or_abort!(account.charge(VisitAccountingCounter::WordOperations, words));
                } else {
                    account_or_abort!(account.block(
                        "counter_overflow",
                        Some("word_operations"),
                        "symbolic matrix-build word count overflowed",
                    ));
                }
                let scans = sparse[..n_pair_rows].iter().try_fold(0u64, |sum, row| {
                    sum.checked_add(row.first().map_or(0, |entry| nc - u64::from(entry.0)))
                });
                if let Some(scans) = scans {
                    super::jv_bitops::words(scans);
                    account_or_abort!(account.charge(VisitAccountingCounter::WordOperations, scans));
                } else {
                    account_or_abort!(account.block(
                        "counter_overflow",
                        Some("word_operations"),
                        "pair-row scan count overflowed",
                    ));
                }
            } else {
                account_or_abort!(account.block(
                    "counter_overflow",
                    Some("matrix_entries"),
                    "matrix shape does not fit u64",
                ));
            }
        }
        drop(account_matrix);
        account_or_abort!(account.control());
        // The reducer rows of symbolic preprocessing have distinct leading
        // columns, none of them an lcm: they are already an echelon form.
        // Reduce each pair row by them alone, column by column, then take
        // the reduced echelon form of what is left, which lives on the
        // other columns only.  Its rows are exactly the rows of the whole
        // matrix's reduced echelon form whose pivot is not a reducer's
        // leading monomial — the only ones that can be new.
        let (account_rows, control) = account.phase_scope(VisitAccountingPhaseV1::RowReduction);
        account_or_abort!(control);
        let (pair_rows, reducers) = sparse.split_at(n_pair_rows);
        const NONE: u32 = u32::MAX;
        let mut reducer_at = vec![NONE; n_cols];
        for (k, r) in reducers.iter().enumerate() {
            reducer_at[r[0].0 as usize] = k as u32;
        }
        let free_cols: Vec<usize> = (0..n_cols).filter(|&c| reducer_at[c] == NONE).collect();
        let deadline = opts.deadline;
        // Block-aware reduction: with every row in one weight class the
        // reduced pair rows split by class over the free columns.
        let block_classes: Option<Vec<u8>> = opts.weights.as_ref().and_then(|w| {
            let col_w: Vec<u8> = (0..n_cols).map(|j| z3_weight(&cols.get(j), w)).collect();
            let homogeneous = sparse.iter().all(|r| {
                let cw = col_w[r[0].0 as usize];
                r.iter().all(|&(c, _)| col_w[c as usize] == cw)
            });
            homogeneous.then(|| free_cols.iter().map(|&c| col_w[c]).collect())
        });
        if block_classes.is_some() {
            blocked_steps += 1;
        }
        // which pair rows survived the reducers, and (when recording) their
        // reduced rows before the echelon form, to find the contributors of
        // every new pivot
        let mut useful: Vec<bool> = Vec::new();
        let recording = trace.recording();
        let mut rec_rows: Vec<Vec<u64>> = Vec::new();
        let pivots: Option<(Vec<Vec<u64>>, Vec<usize>)> = if deferred {
            let fp32 = fp32.expect("deferred mode has narrow arithmetic");
            let reduce_pair_row = |r: &Vec<(u32, u64)>| -> Option<Vec<u32>> {
                if deadline.is_some_and(|d| Instant::now() > d) {
                    return None;
                }
                let mut acc = vec![0u64; n_cols];
                for &(c, v) in r {
                    acc[c as usize] = v;
                }
                // One count a pair row, on the thread that reduced it: the same
                // totals as one a reducer (assessment 2026-11-10, R3).
                let mut row_ops = 0usize;
                let mut pending = 0usize;
                for c in r[0].0 as usize..n_cols {
                    if reducer_at[c] == NONE {
                        continue;
                    }
                    let f = fp.reduce(acc[c]);
                    if f == 0 {
                        continue;
                    }
                    acc[c] = 0;
                    let neg = p - f;
                    let reducer = &reducers[reducer_at[c] as usize][1..];
                    for &(cc, v) in reducer {
                        acc[cc as usize] += neg * v;
                    }
                    row_ops += reducer.len();
                    pending += 1;
                    if pending == 256 {
                        normalize_lazy(&mut acc, fp);
                        pending = 0;
                    }
                }
                count_ops(row_ops);
                Some(
                    free_cols
                        .iter()
                        .map(|&c| fp.reduce(acc[c]) as u32)
                        .collect(),
                )
            };
            // Faugère–Lachartre: reduce the reducer block once instead of
            // re-running its cascade for every pair row.  With the
            // reducers `A | B` (`A` on their own leading columns, `B` on the
            // free columns) brought to `B' = A⁻¹B`, each pair row `C | D`
            // becomes `D − C·B'`: one dense update over the free columns per
            // original entry at a reducer column, and no cascade, because
            // `B'` has no entries on reducer columns.  Rows are monic, so
            // `A` has a unit diagonal.  `B'` is built rightmost lead first
            // in blocks: a block's rows are reduced in parallel against the
            // blocks before it, then finished in order against each other.
            // Tiny steps (most of `solve`'s specialised runs) keep the
            // cascade: building `B'` there costs more than it saves.
            let fl = opts.resource_limits.is_none()
                && fl_enabled()
                && n_cols >= fl_min_cols()
                && reducers.len().saturating_mul(free_cols.len()) <= FL_MAX_ENTRIES;
            let reduced: Option<Vec<Vec<u32>>> = if fl {
                reduce_pairs_fl(
                    pair_rows,
                    reducers,
                    &reducer_at,
                    &free_cols,
                    n_cols,
                    fp,
                    deadline,
                )
            } else {
                let o0 = pp_ops();
                let t_c = Instant::now();
                let out: Option<Vec<Vec<u32>>> = if parallel {
                    pair_rows.par_iter().map(reduce_pair_row).collect()
                } else {
                    pair_rows.iter().map(reduce_pair_row).collect()
                };
                pp_add(
                    if parallel { PP_CASC_PAR } else { PP_CASC_SER },
                    pp_ops() - o0,
                );
                pp_add(PP_CASC_STEPS, 1);
                pp_add(PP_CASC_NS, pp_ns(t_c));
                out
            };
            reduced.and_then(|mut rows| {
                useful = rows.iter().map(|r| r.iter().any(|&v| v != 0)).collect();
                rows.retain(|r| r.iter().any(|&v| v != 0));
                if recording {
                    rec_rows = rows
                        .iter()
                        .map(|r| r.iter().map(|&v| v as u64).collect())
                        .collect();
                }
                let piv = match &block_classes {
                    Some(cls) => {
                        rref_blocked(&mut rows, cls, |b| rref32_deferred(b, fp32, fp, deadline))
                    }
                    None => rref32_deferred(&mut rows, fp32, fp, deadline),
                };
                piv.map(|piv| {
                    let wide = rows
                        .into_iter()
                        .map(|row| row.into_iter().map(u64::from).collect())
                        .collect();
                    (wide, piv)
                })
            })
        } else if let Some(fp32) = fp32 {
            let reduce_pair_row = |r: &Vec<(u32, u64)>| -> Option<Vec<u32>> {
                if deadline.is_some_and(|d| Instant::now() > d) {
                    return None;
                }
                let mut acc = vec![0u32; n_cols];
                for &(c, v) in r {
                    acc[c as usize] = v as u32;
                }
                // One count a pair row, on the thread that reduced it: the same
                // totals as one a reducer (assessment 2026-11-10, R3).
                let mut row_ops = 0usize;
                for c in r[0].0 as usize..n_cols {
                    let f = acc[c];
                    if f == 0 || reducer_at[c] == NONE {
                        continue;
                    }
                    acc[c] = 0;
                    let neg = fp32.p - f;
                    let reducer = &reducers[reducer_at[c] as usize][1..];
                    for &(cc, v) in reducer {
                        let x = &mut acc[cc as usize];
                        *x = fp32.reduce(*x + neg * v as u32);
                    }
                    row_ops += reducer.len();
                }
                count_ops(row_ops);
                Some(free_cols.iter().map(|&c| acc[c]).collect())
            };
            let reduced: Option<Vec<Vec<u32>>> = if parallel {
                pair_rows.par_iter().map(reduce_pair_row).collect()
            } else {
                pair_rows.iter().map(reduce_pair_row).collect()
            };
            reduced.and_then(|mut rows| {
                useful = rows.iter().map(|r| r.iter().any(|&v| v != 0)).collect();
                rows.retain(|r| r.iter().any(|&v| v != 0));
                if recording {
                    rec_rows = rows
                        .iter()
                        .map(|r| r.iter().map(|&v| v as u64).collect())
                        .collect();
                }
                let piv = match &block_classes {
                    Some(cls) => rref_blocked(&mut rows, cls, |b| rref32(b, fp32, deadline)),
                    None => rref32(&mut rows, fp32, deadline),
                };
                piv.map(|piv| {
                    let wide = rows
                        .into_iter()
                        .map(|row| row.into_iter().map(u64::from).collect())
                        .collect();
                    (wide, piv)
                })
            })
        } else {
            // Products an entry below `p` can take without reaching `2⁶⁴`
            // (`p < 2³²`, so `(p - 1)²` fits a `u64`).
            let lazy_limit = ((u64::MAX - p) / ((p - 1) * (p - 1))) as usize;
            if account.enabled() {
                let routed = (|| -> Result<Option<(Vec<Vec<u64>>, Vec<usize>)>, F4Stop> {
                    if block_classes.is_some() || resume_here.is_some() {
                        let _ = account.block(
                            "unsupported_reducer_route",
                            None,
                            "owned wide reducer excludes weighted and checkpoint-resume paths",
                        );
                        return Err(F4Stop::Accounting);
                    }
                    let mut rows = Vec::with_capacity(pair_rows.len());
                    for row in pair_rows {
                        let Some(row) = reduce_pair_row_wide_owned(
                            row,
                            reducers,
                            &reducer_at,
                            &free_cols,
                            n_cols,
                            p,
                            fp,
                            lazy_limit,
                            deadline,
                            account.into(),
                        )?
                        else {
                            return Ok(None);
                        };
                        rows.push(row);
                    }
                    useful = rows
                        .iter()
                        .map(|row| row.iter().any(|&value| value != 0))
                        .collect();
                    rows.retain(|row| row.iter().any(|&value| value != 0));
                    if recording {
                        rec_rows = rows.iter().map(|row| row.to_vec()).collect();
                    }
                    let Some(pivots) = rref_routed(&mut rows, fp, deadline, account.into())? else {
                        return Ok(None);
                    };
                    Ok(Some((rows, pivots)))
                })();
                match routed {
                    Ok(pivots) => pivots,
                    Err(stop) => abort_call!(stop),
                }
            } else {
                // Wide primes (above the narrow/deferred gate at 2¹⁶) still admit
                // Faugère–Lachartre when coefficients fit in `u32` and exact `f64`
                // panels are safe — the NTT prime 786433 is the motivating case.
                // `F4_FP_FL=0` keeps the cascade below as a same-binary control.
                // Restored here after the VisitAccount wide-reducer split dropped
                // this gate (main tip had cascade-only for p > 2¹⁶).
                let fl_wide = resume_here.is_none()
                    && opts.resource_limits.is_none()
                    && fl_enabled()
                    && n_cols >= fl_min_cols()
                    && reducers.len().saturating_mul(free_cols.len()) <= FL_MAX_ENTRIES
                    && super::fp_gemm::supports_f64_gemm(p);
                let reduce_pair_row = |r: &Vec<(u32, u64)>| -> Option<Vec<u64>> {
                    if deadline.is_some_and(|d| Instant::now() > d) {
                        return None;
                    }
                    let mut acc = vec![0u64; n_cols];
                    for &(c, v) in r {
                        acc[c as usize] = v;
                    }
                    // One count a pair row, on the thread that reduced it: the same
                    // totals as one a reducer (assessment 2026-11-10, R3).
                    let mut row_ops = 0usize;
                    if lazy_limit >= 64 {
                        // Unreduced accumulation: a product is below
                        // `(p - 1)²`, so `lazy_limit` of them on an entry below
                        // `p` stay below `2⁶⁴`; the entry at a reducer's column
                        // is read through one reduction and the row is
                        // reduced when read out, so every value is the
                        // remainder the reducing form gave.
                        let mut pending = 0usize;
                        for c in r[0].0 as usize..n_cols {
                            if reducer_at[c] == NONE || acc[c] == 0 {
                                continue;
                            }
                            let f = fp.reduce(acc[c]);
                            if f == 0 {
                                continue;
                            }
                            acc[c] = 0;
                            let neg = p - f;
                            let reducer = &reducers[reducer_at[c] as usize][1..];
                            for &(cc, v) in reducer {
                                acc[cc as usize] += neg * v;
                            }
                            row_ops += reducer.len();
                            pending += 1;
                            if pending == lazy_limit {
                                normalize_lazy(&mut acc, fp);
                                pending = 0;
                            }
                        }
                        count_ops(row_ops);
                        return Some(free_cols.iter().map(|&c| fp.reduce(acc[c])).collect());
                    }
                    for c in r[0].0 as usize..n_cols {
                        let f = acc[c];
                        if f == 0 || reducer_at[c] == NONE {
                            continue;
                        }
                        acc[c] = 0;
                        let neg = p - f;
                        let reducer = &reducers[reducer_at[c] as usize][1..];
                        for &(cc, v) in reducer {
                            let x = &mut acc[cc as usize];
                            *x = fp.reduce(*x + neg * v);
                        }
                        row_ops += reducer.len();
                    }
                    count_ops(row_ops);
                    Some(free_cols.iter().map(|&c| acc[c]).collect())
                };
                // an in-step snapshot stands in for the reducer pass and the finished
                // part of the reduction.
                //
                // `U32` keeps Faugère–Lachartre's native row width so wide deferred
                // RREF does not bounce the free-column matrix through `u64`
                // (u32→u64 after FL, then u64→u32 into deferred, then u32→u64 out).
                enum WideReduced {
                    U64(Vec<Vec<u64>>),
                    U32(Vec<Vec<u32>>),
                }
                let reduced: Option<WideReduced> = if resume_here.is_some() {
                    Some(WideReduced::U64(Vec::new()))
                } else if fl_wide {
                    reduce_pairs_fl(
                        pair_rows,
                        reducers,
                        &reducer_at,
                        &free_cols,
                        n_cols,
                        fp,
                        deadline,
                    )
                    .map(WideReduced::U32)
                } else if parallel {
                    pair_rows
                        .par_iter()
                        .map(reduce_pair_row)
                        .collect::<Option<Vec<_>>>()
                        .map(WideReduced::U64)
                } else {
                    pair_rows
                        .iter()
                        .map(reduce_pair_row)
                        .collect::<Option<Vec<_>>>()
                        .map(WideReduced::U64)
                };
                let mut snapshot_hook = |v: &RrefView| -> bool {
                    let (Some((path, _)), Some(top), Some(every), Some(fp)) =
                        (&opts.checkpoint, &top, opts.checkpoint_in_step, ck_fp)
                    else {
                        return false;
                    };
                    if last_snap.elapsed() < every {
                        return false;
                    }
                    let tw = Instant::now();
                    if !top_written {
                        let snap = ckpt::Snap {
                            fingerprint: fp,
                            n_vars,
                            elapsed: top.elapsed,
                            field_ops: top.ops,
                            basis: &basis,
                            alive: &alive,
                            pairs: &top.pairs,
                            above: &above,
                            pairs_above_bound,
                            steps: top.steps,
                            max_rows: top.max_rows,
                            max_cols: top.max_cols,
                            degree_reached: top.degree_reached,
                            solving_degree: top.solving_degree,
                            learned: top.learned,
                            blocked_steps: top.blocked_steps,
                        };
                        match ckpt::save(path, &snap) {
                            Ok(bytes) => {
                                top_written = true;
                                eprintln!(
                                "f4: checkpoint {} at the top of step {}, written inside it: {bytes} bytes in {:.1} s",
                                path.display(),
                                top.steps,
                                tw.elapsed().as_secs_f64()
                            );
                            }
                            Err(e) => {
                                eprintln!("f4: CHECKPOINT WRITE FAILED {}: {e}", path.display());
                                last_snap = Instant::now();
                                return false;
                            }
                        }
                    }
                    let tr = Instant::now();
                    let rs = ckpt::RrefSnap {
                        fingerprint: fp,
                        top_steps: top.steps,
                        top_elapsed: top.elapsed,
                        ops: ops_carry.get() + (field_ops_now() - ops0),
                        elapsed: t0.elapsed() + carried.get(),
                        phase: v.phase,
                        c: v.c,
                        pr: v.pr,
                        i: v.i,
                        pivots: v.pivots,
                        rows: v.rows,
                    };
                    match ckpt::save_rref(&ckpt::rref_path(path), &rs) {
                    Ok(bytes) => eprintln!(
                        "f4: in-step snapshot of step {} (phase {}, column {}, {} pivots): {bytes} bytes in {:.1} s",
                        top.steps + 1,
                        v.phase,
                        v.c,
                        v.pivots.len(),
                        tr.elapsed().as_secs_f64()
                    ),
                    Err(e) => eprintln!("f4: IN-STEP SNAPSHOT FAILED: {e}"),
                }
                    last_snap = Instant::now();
                    snaps += 1;
                    opts.checkpoint_stop_in_rref.is_some_and(|k| snaps >= k)
                };
                reduced.and_then(|reduced| {
                    let want_hook = top.is_some() && opts.checkpoint.is_some();
                    match reduced {
                        WideReduced::U32(mut rows32) => {
                            useful = rows32.iter().map(|r| r.iter().any(|&v| v != 0)).collect();
                            rows32.retain(|r| r.iter().any(|&v| v != 0));
                            if recording {
                                rec_rows = rows32
                                    .iter()
                                    .map(|r| r.iter().map(|&v| u64::from(v)).collect())
                                    .collect();
                            }
                            // Deferred lazy RREF wants `u32` rows: keep FL's
                            // width (no u32→u64→u32 copy of the free-column
                            // matrix).  `F4_FP_WIDE_DEFERRED=0` falls through
                            // to classical `rref` after one widen.
                            let use_wide_deferred = !want_hook
                                && wide_deferred_enabled()
                                && block_classes.is_none()
                                && rows32.len() >= 8
                                && rows32.first().map(|r| r.len()).unwrap_or(0) >= 64;
                            if use_wide_deferred {
                                let piv = rref_u32_barrett_deferred(&mut rows32, fp, deadline)?;
                                let rows = rows32
                                    .into_iter()
                                    .map(|r| r.into_iter().map(u64::from).collect())
                                    .collect();
                                Some((rows, piv))
                            } else {
                                let mut rows: Vec<Vec<u64>> = rows32
                                    .into_iter()
                                    .map(|r| r.into_iter().map(u64::from).collect())
                                    .collect();
                                let piv = match &block_classes {
                                    Some(cls) => {
                                        rref_blocked(&mut rows, cls, |b| rref(b, fp, deadline))
                                    }
                                    None => {
                                        let hook: Option<&mut dyn FnMut(&RrefView) -> bool> =
                                            if want_hook {
                                                Some(&mut snapshot_hook)
                                            } else {
                                                None
                                            };
                                        rref_ckpt(&mut rows, fp, deadline, None, hook)
                                    }
                                }?;
                                Some((rows, piv))
                            }
                        }
                        WideReduced::U64(mut rows) => {
                            let mut resume_arg = None;
                            if let Some(rs) = resume_here {
                                rows = rs.rows;
                                resume_arg = Some((rs.phase, rs.c, rs.pr, rs.i, rs.pivots));
                            } else {
                                useful = rows.iter().map(|r| r.iter().any(|&v| v != 0)).collect();
                                rows.retain(|r| r.iter().any(|&v| v != 0));
                                if recording {
                                    rec_rows = rows.iter().map(|r| r.to_vec()).collect();
                                }
                            }
                            let piv = match &block_classes {
                                Some(cls) => {
                                    rref_blocked(&mut rows, cls, |b| rref(b, fp, deadline))
                                }
                                None => {
                                    // Deferred lazy/SpMM RREF for free-column
                                    // matrices on exact-f64 primes when rows
                                    // arrived as `u64` (cascade path).
                                    let use_wide_deferred = resume_arg.is_none()
                                        && !want_hook
                                        && wide_deferred_enabled()
                                        && super::fp_gemm::supports_f64_gemm(p)
                                        && rows.len() >= 8
                                        && rows.first().map(|r| r.len()).unwrap_or(0) >= 64;
                                    if use_wide_deferred {
                                        let mut rows32: Vec<Vec<u32>> = rows
                                            .iter()
                                            .map(|r| {
                                                r.iter()
                                                    .map(|&v| {
                                                        debug_assert!(v < p);
                                                        v as u32
                                                    })
                                                    .collect()
                                            })
                                            .collect();
                                        let piv =
                                            rref_u32_barrett_deferred(&mut rows32, fp, deadline)?;
                                        rows = rows32
                                            .into_iter()
                                            .map(|r| r.into_iter().map(u64::from).collect())
                                            .collect();
                                        Some(piv)
                                    } else {
                                        let hook: Option<&mut dyn FnMut(&RrefView) -> bool> =
                                            if want_hook {
                                                Some(&mut snapshot_hook)
                                            } else {
                                                None
                                            };
                                        rref_ckpt(&mut rows, fp, deadline, resume_arg, hook)
                                    }
                                }
                            }?;
                            Some((rows, piv))
                        }
                    }
                })
            }
        };
        drop(account_rows);
        account_or_abort!(account.control());
        if debug {
            eprintln!(
                "f4 step {steps}: degree {d}, {} pairs, {} rows × {n_cols} cols, {} pivots, basis {}",
                selected_len,
                sparse.len(),
                reducers.len() + pivots.as_ref().map_or(0, |(_, pv)| pv.len()),
                basis.len()
            );
        }
        let Some((rows, pivots)) = pivots else {
            return report(
                &basis,
                &alive,
                false,
                degree_reached,
                solving_degree,
                steps,
                max_rows,
                max_cols,
                true,
                pairs_above_bound,
                learned,
                blocked_steps,
            );
        };
        let tp3 = Instant::now();
        // new polynomials: rows whose pivot column is not an input leading monomial
        let (account_basis, control) = account.phase_scope(VisitAccountingPhaseV1::BasisCleanup);
        account_or_abort!(control);
        let lazy_now = lazy_poly_on()
            && matches!(account, VisitAccount::Off)
            && opts.resource_limits.is_none()
            && opts.checkpoint.is_none()
            && opts.checkpoint_stop_after.is_none()
            && opts.checkpoint_in_step.is_none()
            && opts.checkpoint_stop_in_rref.is_none()
            && matches!(trace, TraceMode::Off)
            && matches!(cols, Cols::Packed(..))
            && packed
                .as_ref()
                .is_some_and(|p| p.terms.len() == basis.len());
        let mut new_full: Vec<(Vec<u128>, Vec<u64>)> = Vec::new();
        // Monomials of free columns once: each `cols.get` unpacks/clones.
        let free_mons: Vec<Vec<u32>> = if lazy_now {
            Vec::new()
        } else if free_cols.len() * rows.len() > PAR_WORK {
            free_cols.par_iter().map(|&j| cols.get(j)).collect()
        } else {
            free_cols.iter().map(|&j| cols.get(j)).collect()
        };
        let mut new_polys: Vec<Poly> = Vec::new();
        let mut new_terms = 0usize;
        for (row, &c) in rows.iter().zip(&pivots) {
            if input_lm[free_cols[c]] {
                continue;
            }
            // sized up front: a filtered collect grows by reallocation
            let terms = row.iter().filter(|&&v| v != 0).count();
            if let Some(limits) = &opts.resource_limits {
                admit!(limits.check(
                    "basis_update",
                    "symbolic_monomials",
                    basis_terms
                        .checked_add(new_terms)
                        .and_then(|n| n.checked_add(terms)),
                    limits.max_symbolic_monomials,
                ));
            }
            new_terms += terms;
            let poly: Poly = if lazy_now {
                let Cols::Packed(cp, _) = &cols else {
                    unreachable!("lazy polys need packed columns")
                };
                let mut t: Vec<u128> = Vec::with_capacity(terms);
                let mut cf: Vec<u64> = Vec::with_capacity(terms);
                for (j, &v) in row.iter().enumerate() {
                    if v != 0 {
                        t.push(cp[free_cols[j]]);
                        cf.push(v);
                    }
                }
                let stub = vec![(unpack(t[0], n_vars), cf[0])];
                new_full.push((t, cf));
                stub
            } else {
                let mut poly: Poly = Vec::with_capacity(terms);
                poly.extend(
                    row.iter()
                        .enumerate()
                        .filter(|(_, &v)| v != 0)
                        .map(|(j, &v)| (free_mons[j].clone(), v)),
                );
                poly
            };
            if total_degree(&poly[0].0) == 0 {
                return report(
                    &basis,
                    &alive,
                    true,
                    degree_reached,
                    d,
                    steps,
                    max_rows,
                    max_cols,
                    false,
                    pairs_above_bound,
                    (learned.0.max(d), max_cols, steps),
                    blocked_steps,
                );
            }
            new_polys.push(poly);
        }
        if !new_polys.is_empty() {
            solving_degree = d;
            learned = (learned.0.max(d), max_cols, steps);
        }
        let learned_now = !new_polys.is_empty();
        let learned_new = new_polys.len();
        if let Some(t) = trace.rec_mut() {
            {
                if let Some(limits) = &opts.resource_limits {
                    // Count a step record even when it has no retained rows.
                    // This check precedes both contributor recovery and copies.
                    admit!(limits.check(
                        "trace",
                        "symbolic_monomials",
                        trace_monomials
                            .checked_add(1)
                            .and_then(|n| n.checked_add(n_pair_rows))
                            .and_then(|n| n.checked_add(new_polys.len())),
                        limits.max_symbolic_monomials,
                    ));
                }
                // the pair rows that the new pivots are combinations of
                let retained: Vec<usize> = (0..n_pair_rows).filter(|&i| useful[i]).collect();
                let mut needed = vec![false; retained.len()];
                let contributors = match tracked_rref_contributors(
                    &rec_rows,
                    p,
                    opts.resource_limits.and(opts.deadline),
                ) {
                    Some(c) => c,
                    None => abort_call!(F4Stop::Deadline),
                };
                for (col, contributors) in contributors {
                    if !input_lm[free_cols[col]] {
                        for i in contributors {
                            needed[i] = true;
                        }
                    }
                }
                t.steps.push(TraceStep {
                    frozen: Default::default(),
                    branches: Default::default(),
                    degree: d,
                    rows: retained
                        .iter()
                        .zip(&needed)
                        .filter(|(_, &nd)| nd)
                        .map(|(&i, _)| rows_poly[i].clone())
                        .collect(),
                    new_lms: new_polys.iter().map(|f| f[0].0.clone()).collect(),
                });
                let step = t.steps.last().unwrap();
                trace_monomials += 1 + step.rows.len() + step.new_lms.len();
            }
        } else if let TraceMode::Replay(c) = &trace {
            let at = replay_step - 1 - c.base;
            let expected = &c.node.get().steps[at].new_lms;
            let found: Vec<&Vec<u32>> = new_polys.iter().map(|f| &f[0].0).collect();
            if found.len() != expected.len() || found.iter().zip(expected).any(|(a, b)| *a != b) {
                // The shapes diverged.  What this step found is in the ideal
                // either way.  A branch recorded for these leading monomials
                // is followed from the next step; without one, the run
                // continues over the pairs the basis has accumulated and
                // records that continuation as a new branch.
                let key: Vec<Vec<u32>> = found.iter().map(|m| (*m).clone()).collect();
                let next = if branch_enabled() {
                    let slot = c.node.get().steps[at].branches.0.read().unwrap();
                    match slot.iter().find(|(k, _)| *k == key) {
                        Some((_, b)) => {
                            BRANCH_FOLLOWS.fetch_add(1, AtomicOrdering::Relaxed);
                            TraceMode::Replay(Cursor {
                                node: Node::Branch(b.clone()),
                                base: replay_step,
                            })
                        }
                        None if slot.len() < MAX_BRANCHES && trace_growth() => {
                            mismatch = true;
                            TraceMode::RecordBranch(Box::new(BranchRec {
                                trace: F4Trace::default(),
                                parent: c.node.clone(),
                                at,
                                key,
                            }))
                        }
                        None => {
                            mismatch = true;
                            TraceMode::Off
                        }
                    }
                } else {
                    mismatch = true;
                    TraceMode::Off
                };
                trace = next;
            }
        }
        if matches!(account, VisitAccount::Off)
            && opts.resource_limits.is_none()
            && !new_polys.is_empty()
        {
            if let Some(lmp) = lm_packed.as_mut() {
                // Batch the packed UPDATE calls: one path, no per-poly phase_scope.
                let n = new_polys[0][0].0.len();
                let mut new_full = new_full.into_iter();
                for f in new_polys {
                    let full = if lazy_now { new_full.next() } else { None };
                    basis_terms += full.as_ref().map_or(f.len(), |(t, _)| t.len());
                    let k = basis.len();
                    let h = pack(&f[0].0);
                    let new = match gm_update_packed(
                        h, lmp, &mut pairs, &mut above, &mut alive, k, gm, None, None,
                    ) {
                        Ok(v) => v,
                        Err(stop) => abort_call!(stop),
                    };
                    lmp.push(h);
                    for (i, lp) in new {
                        let d = packed_degree(lp, n);
                        let pair = Pair {
                            i,
                            j: k,
                            lcm: Vec::new(),
                            lcm_p: lp,
                            degree: d,
                        };
                        if d > opts.max_degree {
                            above.push(pair);
                        } else {
                            pairs.push(pair);
                        }
                    }
                    pairs_above_bound = above.len();
                    basis.push(f);
                    alive.push(true);
                    if let Some((t, cf)) = full {
                        let pk = packed.as_mut().expect("lazy polys need the packed basis");
                        pk.lms.push(t[0]);
                        pk.terms.push(t.clone());
                        lazy_polys.borrow_mut().insert(k, (t, cf));
                    }
                }
            } else {
                debug_assert!(!lazy_now, "lazy polys only on the batched packed path");
                for f in new_polys {
                    basis_terms += f.len();
                    account_or_abort!(
                        account.charge_usize(VisitAccountingCounter::BasisTerms, f.len())
                    );
                    admit!(add(
                        f,
                        &mut basis,
                        &mut alive,
                        &mut pairs,
                        &mut above,
                        opts.max_degree,
                        &mut pairs_above_bound,
                        gm,
                        lm_packed.as_mut(),
                        opts.resource_limits.as_ref(),
                        opts.resource_limits.and(opts.deadline),
                        account,
                    ));
                }
            }
        } else {
            for f in new_polys {
                basis_terms += f.len();
                account_or_abort!(account.charge_usize(VisitAccountingCounter::BasisTerms, f.len()));
                admit!(add(
                    f,
                    &mut basis,
                    &mut alive,
                    &mut pairs,
                    &mut above,
                    opts.max_degree,
                    &mut pairs_above_bound,
                    gm,
                    lm_packed.as_mut(),
                    opts.resource_limits.as_ref(),
                    opts.resource_limits.and(opts.deadline),
                    account,
                ));
            }
        }
        drop(account_basis);
        account_or_abort!(account.control());
        if let Some(ops_step0) = ops_step0 {
            let lms: Vec<&[u32]> = basis
                .iter()
                .zip(&alive)
                .filter(|(_, &a)| a)
                .map(|(f, _)| f[0].0.as_slice())
                .collect();
            let sc = staircase_at_most(&lms, n_vars, usize::MAX).unwrap_or(0);
            RUN_LOG.with(|l| {
                l.borrow_mut().steps.push(StepStat {
                    degree: d,
                    pairs: selected_len,
                    rows: n_pair_rows,
                    all_rows: sparse.len(),
                    ops: field_ops_now() - ops_step0,
                    new_polys: learned_new,
                    staircase: sc,
                })
            });
        }
        if debug {
            eprintln!(
                "f4 step {steps} ms: symbolic {:.2} matrix {:.2} reduce {:.2} update {:.2}",
                (tp1 - tp0).as_secs_f64() * 1e3,
                (tp2 - tp1).as_secs_f64() * 1e3,
                (tp3 - tp2).as_secs_f64() * 1e3,
                tp3.elapsed().as_secs_f64() * 1e3
            );
        }
        if let (Some(bound), true) = (opts.stop_staircase, learned_now && !pairs.is_empty()) {
            let lms: Vec<&[u32]> = basis
                .iter()
                .zip(&alive)
                .filter(|(_, &a)| a)
                .map(|(f, _)| f[0].0.as_slice())
                .collect();
            if let Some(count) = staircase_at_most(&lms, n_vars, bound) {
                staircase_at_stop = Some(count);
                if let Some(t) = trace.rec_mut() {
                    t.stopped = true;
                }
                break;
            }
        }
    }
    // final interreduction of the alive basis (tails); the basis is not used
    // again, so its polynomials are moved rather than copied term by term
    let (account_basis, control) = account.phase_scope(VisitAccountingPhaseV1::BasisCleanup);
    account_or_abort!(control);
    let mut lazy = std::mem::take(&mut *lazy_polys.borrow_mut());
    let mut reduced: Vec<Poly> = std::mem::take(&mut basis)
        .into_iter()
        .enumerate()
        .zip(&alive)
        .filter(|(_, &a)| a)
        .map(|((k, f), _)| match lazy.remove(&k) {
            Some((t, c)) => t
                .into_iter()
                .zip(c)
                .map(|(m, v)| (unpack(m, n_vars), v))
                .collect(),
            None => f,
        })
        .collect();
    let ti = Instant::now();
    pp_dump("steps");
    reduced = if let Some(limits) = &opts.resource_limits {
        match interreduce_bounded(reduced, p, ord, limits, opts.deadline, account.into()) {
            Ok(reduced) => reduced,
            Err(stop) => abort_call!(stop),
        }
    } else {
        match interreduce_linear(&reduced, n_vars, p, ord) {
            Some(reduced) => reduced,
            None => match interreduce_with_routed(&reduced, p, ord, true, account.into()) {
                Ok(reduced) => reduced,
                Err(stop) => abort_call!(stop),
            },
        }
    };
    account_or_abort!(account.control());
    if debug {
        eprintln!("f4 interreduce ms: {:.2}", ti.elapsed().as_secs_f64() * 1e3);
    }
    for polynomial in &reduced {
        account_or_abort!(
            account.charge_usize(VisitAccountingCounter::BasisTerms, polynomial.len())
        );
    }
    let (dff, dlf, ddreg, dfalls) = if opts.record_hilbert_diagnostics {
        hilbert_diagnostic(input, &reduced, n_vars, opts.deadline)
    } else {
        (None, None, None, Vec::new())
    };
    // a branch is kept only from a run that ended cleanly under its rule
    if let TraceMode::RecordBranch(b) = trace {
        if pairs_above_bound == 0 && !(opts.hilbert_expect.is_some() && hilbert_violated) {
            b.commit();
        }
    }
    drop(account_basis);
    account_or_abort!(account.control());
    F4Report {
        basis: reduced,
        inconsistent: false,
        degree_reached,
        solving_degree,
        solving_degree_max: learned.0,
        max_cols_to_solution: learned.1,
        steps_to_solution: learned.2,
        steps,
        max_rows,
        max_cols,
        ms: (t0.elapsed() + carried.get()).as_secs_f64() * 1e3,
        timed_out: false,
        resource_limit: None,
        pairs_above_bound,
        staircase_at_stop,
        field_ops: ops_carry.get() + (field_ops_now() - ops0),
        blocked_steps,
        trace_mismatch: mismatch,
        hilbert: if opts.hilbert_expect.is_some() {
            if hilbert_violated {
                HilbertStop::Violated
            } else {
                HilbertStop::Applied
            }
        } else {
            HilbertStop::Off
        },
        hilbert_check_ops: 0,
        resumed_ms: carried.get().as_secs_f64() * 1e3,
        first_hilbert_deviation_degree: dff,
        last_hilbert_deviation_degree: dlf,
        staircase_extinction_degree: ddreg,
        hilbert_deviations: dfalls,
    }
}

/// Whether the final interreduction runs as one matrix step
/// ([`interreduce_linear`]); `F4_FP_LINEAR_INTERREDUCE=0` keeps the
/// polynomial-by-polynomial [`interreduce`] as a same-binary control.
fn linear_interreduce_enabled() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_FP_LINEAR_INTERREDUCE").as_deref() != Ok("0"))
}

/// [`interreduce`] as one F4 step: the minimal basis and, from symbolic
/// preprocessing, a reducer for every non-leading monomial some leading
/// monomial divides are already an echelon form (every row monic, leading
/// columns distinct), so the Faugère–Lachartre reduction of the basis rows
/// by the reducers followed by the reduced echelon form of what remains
/// is the reduced Gröbner basis.  On `quad_n9_p65521` the polynomial
/// interreduction was 43 % of the whole run.  `None` outside the narrow
/// deferred arithmetic (`p ≤ 2¹⁶`), where the caller interreduces as before.
fn interreduce_linear(basis: &[Poly], n_vars: usize, p: u64, ord: Ordering) -> Option<Vec<Poly>> {
    interreduce_linear_with(basis, n_vars, p, ord, packed_enabled())
}

/// [`interreduce_linear`] with the monomial representation chosen by the
/// caller (`packed` is only a request: it needs grevlex, n <= 15 and every
/// degree below 128).
fn interreduce_linear_with(
    basis: &[Poly],
    n_vars: usize,
    p: u64,
    ord: Ordering,
    packed: bool,
) -> Option<Vec<Poly>> {
    if !linear_interreduce_enabled() || p > 1 << 16 || arithmetic_mode() != 2 || basis.is_empty() {
        return None;
    }
    let t_ir = Instant::now();
    // the same minimal subset as `interreduce`
    let keep: Vec<&Poly> = basis
        .iter()
        .enumerate()
        .filter(|&(i, f)| {
            !basis
                .iter()
                .enumerate()
                .any(|(j, g)| j != i && divides(&g[0].0, &f[0].0) && (g[0].0 != f[0].0 || j < i))
        })
        .map(|(_, f)| f)
        .collect();
    // Packed monomials (as the F4 steps use them) when the ordering is
    // grevlex, n <= 15 and every degree is below 128: the same rows, columns
    // and column order as the exponent-vector path below, without a heap
    // vector per monomial.  `F4_FP_PACKED=0` keeps the vector path.
    let packed_ok = matches!(ord, Ordering::Grevlex)
        && n_vars <= 15
        && packed
        && keep
            .iter()
            .all(|f| f.iter().all(|(e, _)| total_degree(e) < 128));
    let (cols, sparse): (Cols, Vec<Vec<(u32, u64)>>) = if packed_ok {
        let mut pk = Packed::new(n_vars);
        for f in &keep {
            pk.push(f);
        }
        let seeds: Vec<(usize, Vec<u32>)> =
            (0..keep.len()).map(|i| (i, vec![0u32; n_vars])).collect();
        let (extra, cols_packed, row_cols) = pk.symbolic(&seeds, &vec![true; keep.len()], false);
        let idxs = (0..keep.len()).chain(extra.iter().map(|&(i, _)| i));
        let sparse = row_cols
            .into_iter()
            .zip(idxs)
            .map(|(rc, idx)| {
                rc.into_iter()
                    .zip(keep[idx].iter())
                    .map(|(c, (_, v))| (c, *v))
                    .collect()
            })
            .collect();
        (Cols::Packed(cols_packed, n_vars), sparse)
    } else {
        let mut rows_poly: Vec<(usize, Vec<u32>)> =
            (0..keep.len()).map(|i| (i, vec![0u32; n_vars])).collect();
        let mut seen: FxSet<(usize, Vec<u32>)> = rows_poly.iter().cloned().collect();
        let mut monomials: FxSet<Vec<u32>> = FxSet::default();
        let mut done: FxSet<Vec<u32>> = keep.iter().map(|f| f[0].0.clone()).collect();
        let mut queue: Vec<Vec<u32>> = Vec::new();
        for f in &keep {
            for (e, _) in f.iter() {
                if monomials.insert(e.clone()) {
                    queue.push(e.clone());
                }
            }
        }
        let mut em: Vec<u32> = vec![0; n_vars];
        while let Some(mono) = queue.pop() {
            if !done.insert(mono.clone()) {
                continue;
            }
            if let Some(idx) = (0..keep.len()).find(|&i| divides(&keep[i][0].0, &mono)) {
                let m: Vec<u32> = mono
                    .iter()
                    .zip(&keep[idx][0].0)
                    .map(|(a, b)| a - b)
                    .collect();
                if seen.insert((idx, m.clone())) {
                    for (e, _) in keep[idx].iter() {
                        for (k, x) in em.iter_mut().enumerate() {
                            *x = e[k] + m[k];
                        }
                        if !monomials.contains(em.as_slice()) {
                            monomials.insert(em.clone());
                            queue.push(em.clone());
                        }
                    }
                    rows_poly.push((idx, m));
                }
            }
        }
        let mut cols: Vec<Vec<u32>> = monomials.into_iter().collect();
        cols.sort_unstable_by(|a, b| cmp_monomial(b, a, ord));
        let col_of: FxMap<&[u32], u32> = cols
            .iter()
            .enumerate()
            .map(|(i, m)| (m.as_slice(), i as u32))
            .collect();
        let sparse: Vec<Vec<(u32, u64)>> = rows_poly
            .iter()
            .map(|(idx, m)| {
                let mut em = vec![0u32; n_vars];
                keep[*idx]
                    .iter()
                    .map(|(e, c)| {
                        for (k, x) in em.iter_mut().enumerate() {
                            *x = e[k] + m[k];
                        }
                        (col_of[em.as_slice()], *c)
                    })
                    .collect()
            })
            .collect();
        (Cols::Plain(cols), sparse)
    };
    let n_cols = cols.len();
    let (pair_rows, reducers) = sparse.split_at(keep.len());
    const NONE: u32 = u32::MAX;
    let mut reducer_at = vec![NONE; n_cols];
    for (k, r) in reducers.iter().enumerate() {
        reducer_at[r[0].0 as usize] = k as u32;
    }
    let free_cols: Vec<usize> = (0..n_cols).filter(|&c| reducer_at[c] == NONE).collect();
    if reducers.len().saturating_mul(free_cols.len()) > FL_MAX_ENTRIES {
        return None;
    }
    let fp = Barrett::new(p);
    pp_add(PP_IR_SYM_NS, pp_ns(t_ir));
    let t_red = Instant::now();
    let mut rows = reduce_pairs_fl(
        pair_rows,
        reducers,
        &reducer_at,
        &free_cols,
        n_cols,
        fp,
        None,
    )?;
    let pivots = rref32_deferred(&mut rows, Barrett32::new(p), fp, None)?;
    pp_add(PP_IR_RED_NS, pp_ns(t_red));
    if pivots.len() != keep.len() {
        return None; // not full rank: cannot happen for a minimal basis
    }
    let mut out: Vec<Poly> = rows
        .iter()
        .map(|row| {
            let mut f: Poly = Vec::with_capacity(row.iter().filter(|&&v| v != 0).count());
            f.extend(
                row.iter()
                    .enumerate()
                    .filter(|(_, &v)| v != 0)
                    .map(|(j, &v)| (cols.get(free_cols[j]), v as u64)),
            );
            f
        })
        .collect();
    out.sort_by(|a, b| cmp_monomial(&a[0].0, &b[0].0, ord));
    Some(out)
}

/// A monomial ordered by `cmp_monomial` under a fixed ordering, for the
/// work heap of [`reduce`].
struct Keyed<'a>(Vec<u32>, &'a Ordering);

impl PartialEq for Keyed<'_> {
    fn eq(&self, other: &Self) -> bool {
        self.0 == other.0
    }
}
impl Eq for Keyed<'_> {}
impl PartialOrd for Keyed<'_> {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Keyed<'_> {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        cmp_monomial(&self.0, &other.0, *self.1)
    }
}

/// Reduce `f` by `basis` (full reduction of every term).
pub fn reduce(f: &Poly, basis: &[Poly], p: u64, ord: Ordering) -> Poly {
    reduce_skipping_vecs(f, basis, usize::MAX, p, ord)
}

/// [`reduce`] by every element of `basis` except `basis[skip]`, on exponent
/// vectors.
fn reduce_skipping_vecs(f: &Poly, basis: &[Poly], skip: usize, p: u64, ord: Ordering) -> Poly {
    // coefficients of the pending terms, and a max-heap of their
    // monomials; a reduction only adds monomials below the one it
    // removes, so each monomial leaves the heap once
    let mut work: FxMap<Vec<u32>, u64> = FxMap::default();
    let mut heap: std::collections::BinaryHeap<Keyed> = std::collections::BinaryHeap::new();
    for (e, c) in f {
        let v = work.entry(e.clone()).or_insert_with(|| {
            heap.push(Keyed(e.clone(), &ord));
            0
        });
        *v = (*v + c % p) % p;
    }
    let mut out: Vec<(Vec<u32>, u64)> = Vec::new();
    while let Some(Keyed(mono, _)) = heap.pop() {
        let Some(c) = work.remove(&mono) else {
            continue;
        };
        if c == 0 {
            continue;
        }
        let g = basis
            .iter()
            .enumerate()
            .find(|&(j, g)| j != skip && divides(&g[0].0, &mono));
        if let Some((_, g)) = g {
            // `g` is monic: `mono − c·m·g` cancels the leading term (already
            // removed from `work`) and adds the shifted tail
            let neg = p - c;
            for (e, gc) in &g[1..] {
                let em: Vec<u32> = e
                    .iter()
                    .zip(&mono)
                    .zip(&g[0].0)
                    .map(|((x, a), b)| x + a - b)
                    .collect();
                let v = work.entry(em).or_insert_with_key(|k| {
                    heap.push(Keyed(k.clone(), &ord));
                    0
                });
                *v = (*v + mulmod(neg, *gc, p)) % p;
                super::jv_bitops::row_ops(1);
                // `mulmod` charges the multiplication; this hook records the
                // remaining multiply-add structure without charging it twice.
                visit_account_row_structure(1);
                count_probes(1, 2);
            }
        } else {
            out.push((mono, c));
        }
    }
    // popped in decreasing order: already leading-first
    out
}

fn reduce_skipping_vecs_owned(
    f: &Poly,
    basis: &[Poly],
    skip: usize,
    p: u64,
    ord: Ordering,
    account: VisitHelperAccount<'_>,
) -> Result<Poly, F4Stop> {
    let meter = ReducerMeter::from(account);
    meter.control()?;
    let fp = Barrett::new(p);
    let mut work: FxMap<Vec<u32>, u64> = FxMap::default();
    let mut heap: std::collections::BinaryHeap<Keyed> = std::collections::BinaryHeap::new();
    for (exponents, coefficient) in f {
        let value = work.entry(exponents.clone()).or_insert_with(|| {
            heap.push(Keyed(exponents.clone(), &ord));
            0
        });
        *value = (*value + coefficient % p) % p;
    }
    let mut out = Vec::new();
    while let Some(Keyed(monomial, _)) = heap.pop() {
        let Some(coefficient) = work.remove(&monomial) else {
            continue;
        };
        if coefficient == 0 {
            continue;
        }
        let reducer = basis
            .iter()
            .enumerate()
            .find(|&(index, polynomial)| index != skip && divides(&polynomial[0].0, &monomial));
        if let Some((_, reducer)) = reducer {
            let negative = p - coefficient;
            for (exponents, reducer_coefficient) in &reducer[1..] {
                let shifted: Vec<u32> = exponents
                    .iter()
                    .zip(&monomial)
                    .zip(&reducer[0].0)
                    .map(|((entry, multiplier), lead)| entry + multiplier - lead)
                    .collect();
                meter.admit_polynomial_update()?;
                let value = work.entry(shifted).or_insert_with_key(|key| {
                    heap.push(Keyed(key.clone(), &ord));
                    0
                });
                let product = barrett_mul_raw(negative, fp.reduce(*reducer_coefficient), fp);
                *value = fp.reduce(*value + product);
                meter.finish_polynomial_update();
            }
        } else {
            out.push((monomial, coefficient));
        }
    }
    Ok(out)
}

fn reduce_skipping_vecs_routed(
    f: &Poly,
    basis: &[Poly],
    skip: usize,
    p: u64,
    ord: Ordering,
    account: VisitHelperAccount<'_>,
) -> Result<Poly, F4Stop> {
    if matches!(account, VisitHelperAccount::LegacyTls) {
        return Ok(reduce_skipping_vecs(f, basis, skip, p, ord));
    }
    reduce_skipping_vecs_owned(f, basis, skip, p, ord, account)
}

// ── Reducing a set on packed monomials ─────────────────────────────
//
// `interreduce` and `autoreduce` reduce every element of a set by the others
// again and again; on exponent vectors each reduction allocates a vector per
// term, hashes it and compares it element by element.  With at most 16
// unknowns and every exponent at most 127 a monomial is one `u128` (a byte
// per exponent, as in `Packed`) and the same walk is a few word operations.
// The terms popped, the divisors chosen and the coefficients that come out
// are those of `reduce_skipping_vecs`; whatever does not pack is handed back
// to it.

/// The most unknowns a monomial of this section holds.
const SET_PACK_VARS: usize = 16;

/// The largest exponent it holds.  The top bit of every byte stays clear,
/// which is what lets `packed_divides` test all the exponents at once and
/// `set_mul` see an exponent leave the range.
const SET_PACK_EXP: u32 = 127;

/// A leading monomial that divides nothing: its byte 0 is 128, which no
/// packed monomial reaches.  It stands for a set element whose *leading*
/// monomial does not pack, which divides no monomial that does.
const SET_NEVER: u128 = 0x80;

fn set_pack(e: &[u32]) -> Option<u128> {
    if e.len() > SET_PACK_VARS {
        return None;
    }
    let mut x = 0u128;
    for (k, &v) in e.iter().enumerate() {
        if v > SET_PACK_EXP {
            return None;
        }
        x |= u128::from(v) << (8 * k);
    }
    Some(x)
}

/// The monomials of `f` packed, if each has `n_vars` exponents and all pack.
fn set_pack_poly(f: &Poly, n_vars: usize) -> Option<Vec<u128>> {
    if f.iter().any(|(e, _)| e.len() != n_vars) {
        return None;
    }
    f.iter().map(|(e, _)| set_pack(e)).collect()
}

/// The packed leading monomial of `f`, or [`SET_NEVER`] when it does not
/// pack (or `f` has no terms).
///
/// It is kept apart from [`set_pack_poly`] on purpose.  A polynomial can
/// have a lead that packs and a tail that does not (under lex a tail can
/// carry a bigger exponent than the lead; any order can run past degree 127
/// in the tail), and then it still divides the monomials its lead divides,
/// as it does for the exponent-vector code.  The caller finds it as the
/// divisor it is and, having no packed terms to multiply, gives the
/// reduction up to the exponent-vector code; passing it by, as if its lead
/// did not pack, would change what is reduced.
fn set_lead_word(f: &Poly, n_vars: usize) -> u128 {
    match f.first() {
        Some((e, _)) if e.len() == n_vars => set_pack(e).unwrap_or(SET_NEVER),
        _ => SET_NEVER,
    }
}

/// `a · b` as monomials, or `None` when an exponent would pass 127.
#[inline(always)]
fn set_mul(a: u128, b: u128) -> Option<u128> {
    // every byte is at most 127 + 127, so no carry leaves its byte
    let s = a + b;
    (s & PACKED_GUARD == 0).then_some(s)
}

/// The total degree: the sum of the 16 bytes.
#[inline(always)]
fn set_degree(x: u128) -> u32 {
    const LO: u64 = 0x00ff_00ff_00ff_00ff;
    // 16-bit lanes of at most 2·127, then of at most 4·127
    let pairs = |w: u64| (w & LO) + ((w >> 8) & LO);
    let t = pairs(x as u64) + pairs((x >> 64) as u64);
    // the top lane of `t · (1 + 2¹⁶ + 2³² + 2⁴⁸)` is the sum of the four,
    // at most 16·127
    (t.wrapping_mul(0x0001_0001_0001_0001) >> 48) as u32
}

/// A key that sorts ascending where [`cmp_monomial`] sorts descending.
/// Graded orders compare the degree first.  Grevlex then compares from the
/// last variable and the smaller exponent wins, which is the numeric order
/// of the packed word (variable 15 is its top byte); lex and grlex compare
/// from the first variable and the larger exponent wins, the numeric order
/// of the byte-reversed word, inverted.
#[inline(always)]
fn set_order_key(ord: Ordering, x: u128) -> (u32, u128) {
    match ord {
        Ordering::Grevlex => (!set_degree(x), x),
        Ordering::Grlex => (!set_degree(x), !x.swap_bytes()),
        Ordering::Lex => (0, !x.swap_bytes()),
    }
}

/// The monomial a [`set_order_key`] came from.
#[inline(always)]
fn set_from_order_key(ord: Ordering, key: (u32, u128)) -> u128 {
    match ord {
        Ordering::Grevlex => key.1,
        _ => (!key.1).swap_bytes(),
    }
}

/// A list of polynomials with their monomials packed, kept beside it for
/// the many reductions of [`interreduce`] and [`autoreduce`].
struct PackedSet {
    n_vars: usize,
    /// Per polynomial, its monomials in its order, or `None` when one does
    /// not pack.
    terms: Vec<Option<Vec<u128>>>,
    /// Their leading monomials ([`set_lead_word`]): [`SET_NEVER`] where the
    /// lead does not pack, but not where only a tail monomial does not.
    lms: Vec<u128>,
}

impl PackedSet {
    /// `None` when the polynomials do not all have the same number of
    /// unknowns (the exponent-vector code compares what the shorter has).
    fn new(polys: &[Poly]) -> Option<Self> {
        // the number of unknowns is read off the first term there is: a
        // lone empty polynomial has no unknowns to count
        let n_vars = polys
            .iter()
            .find_map(|f| f.first())
            .map_or(0, |(e, _)| e.len());
        if polys.iter().flatten().any(|(e, _)| e.len() != n_vars) {
            return None;
        }
        let mut s = PackedSet {
            n_vars,
            terms: Vec::new(),
            lms: Vec::new(),
        };
        for f in polys {
            s.push(f);
        }
        Some(s)
    }

    fn push(&mut self, f: &Poly) {
        self.lms.push(set_lead_word(f, self.n_vars));
        self.terms.push(set_pack_poly(f, self.n_vars));
    }

    fn replace(&mut self, i: usize, f: &Poly) {
        self.lms[i] = set_lead_word(f, self.n_vars);
        self.terms[i] = set_pack_poly(f, self.n_vars);
    }

    fn remove(&mut self, i: usize) {
        self.terms.remove(i);
        self.lms.remove(i);
    }
}

/// The index of the first of `lms`, other than `skip`, that divides `x`.
fn first_divisor(lms: &[u128], skip: usize, x: u128) -> Option<usize> {
    let cut = skip.min(lms.len());
    // [`packed_divides`] on the two halves: every field of a lead is at
    // most 127 (or `SET_NEVER`'s 128, which `x | guard` still covers), so
    // no field of `(x | guard) − l` borrows, nor does either half as a
    // whole, and the halves can be tested together without the 128-bit
    // borrow chain.
    const G: u64 = PACKED_GUARD as u64;
    let (xl, xh) = ((x as u64) | G, ((x >> 64) as u64) | G);
    let find = |part: &[u128]| {
        part.iter().position(|&l| {
            let (ll, lh) = (l as u64, (l >> 64) as u64);
            xl.wrapping_sub(ll) & xh.wrapping_sub(lh) & G == G
        })
    };
    find(&lms[..cut]).or_else(|| {
        let rest = lms.get(cut + 1..)?;
        find(rest).map(|j| cut + 1 + j)
    })
}

/// [`reduce_skipping_vecs`] on packed monomials, the polynomials `set`
/// being packed in `ps`.  Every monomial it forms, in the heap and in the
/// work map, is a packed word: the same terms are popped in the same
/// order, and the same coefficients come out.  `None` when `f` or a product
/// does not pack, or when the divisor chosen for a monomial has a tail that
/// does not (its lead packs, or it would divide nothing here), and the
/// caller reduces on exponent vectors.  A set element whose lead does not
/// pack is passed by, which is exact: it divides no packed monomial.
fn reduce_skipping_packed(
    f: &Poly,
    set: &[Poly],
    ps: &PackedSet,
    skip: usize,
    p: u64,
    ord: Ordering,
) -> Option<Poly> {
    // below 2³² and for reduced coefficients, one Barrett step is the
    // remainder of `v + neg · gc`, which fits a `u64`
    let fp = (2..1 << 32).contains(&p).then(|| Barrett::new(p));
    let mut work: PkMap<u128, u64> = PkMap::default();
    // a min-heap of order keys: the greatest monomial first
    let mut heap: std::collections::BinaryHeap<std::cmp::Reverse<(u32, u128)>> =
        std::collections::BinaryHeap::new();
    for (x, (_, c)) in set_pack_poly(f, ps.n_vars)?.into_iter().zip(f) {
        let v = work.entry(x).or_insert_with(|| {
            heap.push(std::cmp::Reverse(set_order_key(ord, x)));
            0
        });
        *v = (*v + c % p) % p;
    }
    let mut out: Poly = Vec::new();
    while let Some(std::cmp::Reverse(key)) = heap.pop() {
        let x = set_from_order_key(ord, key);
        let Some(c) = work.remove(&x) else {
            continue;
        };
        if c == 0 {
            continue;
        }
        let Some(j) = first_divisor(&ps.lms, skip, x) else {
            out.push((unpack(x, ps.n_vars), c));
            continue;
        };
        // `set[j]` is monic: `x − c·m·set[j]` cancels the leading term
        // (already removed from `work`) and adds the shifted tail
        let g = &set[j];
        // `None` here is the element whose lead packs and whose tail does
        // not, which the vector code reduces by and is not ours to skip
        let tg = ps.terms[j].as_deref()?;
        let m = x - tg[0];
        let neg = p - c;
        for (&e, &(_, gc)) in tg[1..].iter().zip(&g[1..]) {
            let em = set_mul(e, m)?;
            let v = work.entry(em).or_insert_with(|| {
                heap.push(std::cmp::Reverse(set_order_key(ord, em)));
                0
            });
            *v = match fp {
                Some(fp) if gc < p => {
                    visit_account_row_operations(1);
                    fp.reduce(*v + neg * gc)
                }
                _ => {
                    visit_account_row_structure(1);
                    (*v + mulmod(neg, gc, p)) % p
                }
            };
            super::jv_bitops::row_ops(1);
            count_probes(1, 2);
        }
    }
    // popped in decreasing order: already leading-first
    Some(out)
}

fn reduce_skipping_packed_owned(
    f: &Poly,
    set: &[Poly],
    ps: &PackedSet,
    skip: usize,
    p: u64,
    ord: Ordering,
    account: VisitHelperAccount<'_>,
) -> Result<Option<Poly>, F4Stop> {
    let meter = ReducerMeter::from(account);
    meter.control()?;
    let fp = Barrett::new(p);
    let Some(packed_f) = set_pack_poly(f, ps.n_vars) else {
        return Ok(None);
    };
    let mut work: PkMap<u128, u64> = PkMap::default();
    let mut heap: std::collections::BinaryHeap<std::cmp::Reverse<(u32, u128)>> =
        std::collections::BinaryHeap::new();
    for (packed, (_, coefficient)) in packed_f.into_iter().zip(f) {
        let value = work.entry(packed).or_insert_with(|| {
            heap.push(std::cmp::Reverse(set_order_key(ord, packed)));
            0
        });
        *value = (*value + coefficient % p) % p;
    }
    let mut out = Vec::new();
    while let Some(std::cmp::Reverse(key)) = heap.pop() {
        let packed = set_from_order_key(ord, key);
        let Some(coefficient) = work.remove(&packed) else {
            continue;
        };
        if coefficient == 0 {
            continue;
        }
        let Some(index) = first_divisor(&ps.lms, skip, packed) else {
            out.push((unpack(packed, ps.n_vars), coefficient));
            continue;
        };
        let reducer = &set[index];
        let Some(packed_reducer) = ps.terms[index].as_deref() else {
            return Ok(None);
        };
        let multiplier = packed - packed_reducer[0];
        let negative = p - coefficient;
        for (&exponents, &(_, reducer_coefficient)) in packed_reducer[1..].iter().zip(&reducer[1..])
        {
            let Some(shifted) = set_mul(exponents, multiplier) else {
                return Ok(None);
            };
            meter.admit_polynomial_update()?;
            let value = work.entry(shifted).or_insert_with(|| {
                heap.push(std::cmp::Reverse(set_order_key(ord, shifted)));
                0
            });
            let product = barrett_mul_raw(negative, fp.reduce(reducer_coefficient), fp);
            *value = fp.reduce(*value + product);
            meter.finish_polynomial_update();
        }
    }
    Ok(Some(out))
}

fn reduce_skipping_packed_routed(
    f: &Poly,
    set: &[Poly],
    ps: &PackedSet,
    skip: usize,
    p: u64,
    ord: Ordering,
    account: VisitHelperAccount<'_>,
) -> Result<Option<Poly>, F4Stop> {
    if matches!(account, VisitHelperAccount::LegacyTls) {
        return Ok(reduce_skipping_packed(f, set, ps, skip, p, ord));
    }
    reduce_skipping_packed_owned(f, set, ps, skip, p, ord, account)
}

/// [`reduce_skipping_vecs`] of `set[i]` by the rest of `set`, on packed
/// monomials when `ps` (the packed form of `set`) is given and they hold.
fn reduce_skipping(set: &[Poly], ps: Option<&PackedSet>, i: usize, p: u64, ord: Ordering) -> Poly {
    ps.and_then(|ps| reduce_skipping_packed(&set[i], set, ps, i, p, ord))
        .unwrap_or_else(|| reduce_skipping_vecs(&set[i], set, i, p, ord))
}

fn reduce_skipping_routed(
    set: &[Poly],
    ps: Option<&PackedSet>,
    i: usize,
    p: u64,
    ord: Ordering,
    account: VisitHelperAccount<'_>,
) -> Result<Poly, F4Stop> {
    if matches!(account, VisitHelperAccount::LegacyTls) {
        return Ok(reduce_skipping(set, ps, i, p, ord));
    }
    ReducerMeter::from(account).control()?;
    if let Some(ps) = ps {
        if let Some(reduced) = reduce_skipping_packed_routed(&set[i], set, ps, i, p, ord, account)?
        {
            return Ok(reduced);
        }
    }
    reduce_skipping_vecs_routed(&set[i], set, i, p, ord, account)
}

/// Scale a reduction's output to be monic.  [`reduce_skipping`] returns
/// distinct monomials in decreasing order with non-zero coefficients below
/// `p`, which is all of [`normalise`] that remains to be done.
fn make_monic(mut f: Poly, p: u64) -> Poly {
    scale_monic(&mut f, p);
    f
}

fn make_monic_routed(mut f: Poly, p: u64, account: VisitHelperAccount<'_>) -> Result<Poly, F4Stop> {
    if account.control().stopped() {
        return Err(F4Stop::Accounting);
    }
    if matches!(account, VisitHelperAccount::LegacyTls) {
        return Ok(make_monic(f, p));
    }
    scale_monic_routed(&mut f, p, account)?;
    Ok(f)
}

#[derive(Debug)]
enum F4Stop {
    Resource(F4ResourceLimit),
    Deadline,
    Accounting,
}

impl From<F4ResourceLimit> for F4Stop {
    fn from(limit: F4ResourceLimit) -> Self {
        Self::Resource(limit)
    }
}

/// The exponent-vector reduction above, with admission before a new pending
/// monomial is copied into the map/heap. The default reduction is untouched.
fn reduce_skipping_bounded(
    f: &Poly,
    basis: &[Poly],
    skip: usize,
    p: u64,
    ord: Ordering,
    limits: &F4ResourceLimits,
    deadline: Option<Instant>,
) -> Result<Poly, F4Stop> {
    limits.symbolic("interreduce", f.len())?;
    let mut work: FxMap<Vec<u32>, u64> = FxMap::default();
    let mut heap: std::collections::BinaryHeap<Keyed> = std::collections::BinaryHeap::new();
    for (e, c) in f {
        let v = work.entry(e.clone()).or_insert_with(|| {
            heap.push(Keyed(e.clone(), &ord));
            0
        });
        *v = (*v + c % p) % p;
    }
    let mut out = Vec::new();
    let mut scratch = vec![0; f.first().map_or(0, |(e, _)| e.len())];
    while let Some(Keyed(mono, _)) = heap.pop() {
        if deadline.is_some_and(|d| Instant::now() > d) {
            return Err(F4Stop::Deadline);
        }
        let Some(c) = work.remove(&mono) else {
            continue;
        };
        if c == 0 {
            continue;
        }
        let g = basis
            .iter()
            .enumerate()
            .find(|&(j, g)| j != skip && divides(&g[0].0, &mono));
        if let Some((_, g)) = g {
            let neg = p - c;
            for (e, gc) in &g[1..] {
                if deadline.is_some_and(|d| Instant::now() > d) {
                    return Err(F4Stop::Deadline);
                }
                for (k, x) in scratch.iter_mut().enumerate() {
                    *x = e[k] + mono[k] - g[0].0[k];
                }
                if !work.contains_key(scratch.as_slice()) {
                    limits.check(
                        "interreduce",
                        "symbolic_monomials",
                        work.len()
                            .checked_add(out.len())
                            .and_then(|n| n.checked_add(1)),
                        limits.max_symbolic_monomials,
                    )?;
                    heap.push(Keyed(scratch.clone(), &ord));
                    work.insert(scratch.clone(), 0);
                }
                let v = work.get_mut(scratch.as_slice()).unwrap();
                *v = (*v + mulmod(neg, *gc, p)) % p;
                super::jv_bitops::row_ops(1);
                visit_account_row_structure(1);
                count_probes(1, 2);
            }
        } else {
            out.push((mono, c));
        }
    }
    Ok(out)
}

#[allow(clippy::too_many_arguments)]
fn reduce_skipping_bounded_routed(
    f: &Poly,
    basis: &[Poly],
    skip: usize,
    p: u64,
    ord: Ordering,
    limits: &F4ResourceLimits,
    deadline: Option<Instant>,
    account: VisitHelperAccount<'_>,
) -> Result<Poly, F4Stop> {
    if matches!(account, VisitHelperAccount::LegacyTls) {
        return reduce_skipping_bounded(f, basis, skip, p, ord, limits, deadline);
    }
    let meter = ReducerMeter::from(account);
    meter.control()?;
    let fp = Barrett::new(p);
    limits.symbolic("interreduce", f.len())?;
    let mut work: FxMap<Vec<u32>, u64> = FxMap::default();
    let mut heap: std::collections::BinaryHeap<Keyed> = std::collections::BinaryHeap::new();
    for (exponents, coefficient) in f {
        let value = work.entry(exponents.clone()).or_insert_with(|| {
            heap.push(Keyed(exponents.clone(), &ord));
            0
        });
        *value = (*value + coefficient % p) % p;
    }
    let mut out = Vec::new();
    let mut scratch = vec![0; f.first().map_or(0, |(exponents, _)| exponents.len())];
    while let Some(Keyed(monomial, _)) = heap.pop() {
        if deadline.is_some_and(|limit| Instant::now() > limit) {
            return Err(F4Stop::Deadline);
        }
        let Some(coefficient) = work.remove(&monomial) else {
            continue;
        };
        if coefficient == 0 {
            continue;
        }
        let reducer = basis
            .iter()
            .enumerate()
            .find(|&(index, polynomial)| index != skip && divides(&polynomial[0].0, &monomial));
        if let Some((_, reducer)) = reducer {
            let negative = p - coefficient;
            for (exponents, reducer_coefficient) in &reducer[1..] {
                if deadline.is_some_and(|limit| Instant::now() > limit) {
                    return Err(F4Stop::Deadline);
                }
                for (index, entry) in scratch.iter_mut().enumerate() {
                    *entry = exponents[index] + monomial[index] - reducer[0].0[index];
                }
                if !work.contains_key(scratch.as_slice()) {
                    limits.check(
                        "interreduce",
                        "symbolic_monomials",
                        work.len()
                            .checked_add(out.len())
                            .and_then(|count| count.checked_add(1)),
                        limits.max_symbolic_monomials,
                    )?;
                    heap.push(Keyed(scratch.clone(), &ord));
                    work.insert(scratch.clone(), 0);
                }
                meter.admit_polynomial_update()?;
                let value = work.get_mut(scratch.as_slice()).unwrap();
                let product = barrett_mul_raw(negative, fp.reduce(*reducer_coefficient), fp);
                *value = fp.reduce(*value + product);
                meter.finish_polynomial_update();
            }
        } else {
            out.push((monomial, coefficient));
        }
    }
    Ok(out)
}

fn interreduce_bounded(
    basis: Vec<Poly>,
    p: u64,
    ord: Ordering,
    limits: &F4ResourceLimits,
    deadline: Option<Instant>,
    account: VisitHelperAccount<'_>,
) -> Result<Vec<Poly>, F4Stop> {
    if account.control().stopped() {
        return Err(F4Stop::Accounting);
    }
    let mut keep = Vec::new();
    for (i, f) in basis.iter().enumerate() {
        if deadline.is_some_and(|d| Instant::now() > d) {
            return Err(F4Stop::Deadline);
        }
        keep.push(
            !basis
                .iter()
                .enumerate()
                .any(|(j, g)| j != i && divides(&g[0].0, &f[0].0) && (g[0].0 != f[0].0 || j < i)),
        );
    }
    let mut out: Vec<Poly> = basis
        .into_iter()
        .zip(keep)
        .filter_map(|(f, keep)| keep.then_some(f))
        .collect();
    let mut terms: usize = out.iter().map(Vec::len).sum();
    limits.symbolic("interreduce_basis", terms)?;
    for i in 0..out.len() {
        let r =
            reduce_skipping_bounded_routed(&out[i], &out, i, p, ord, limits, deadline, account)?;
        if !r.is_empty() {
            limits.check(
                "interreduce_basis",
                "symbolic_monomials",
                (terms - out[i].len()).checked_add(r.len()),
                limits.max_symbolic_monomials,
            )?;
            terms = terms - out[i].len() + r.len();
            out[i] = make_monic_routed(r, p, account)?;
        }
    }
    out.sort_by(|a, b| cmp_monomial(&a[0].0, &b[0].0, ord));
    Ok(out)
}

/// Interreduce a basis: drop elements whose leading monomial another
/// divides, then reduce every tail by the others.
pub fn interreduce(basis: &[Poly], p: u64, ord: Ordering) -> Vec<Poly> {
    interreduce_with(basis, p, ord, true)
}

/// [`interreduce`], on packed monomials or (`packed` false) exponent vectors
/// only, the control the tests compare the packed path with.
fn interreduce_with(basis: &[Poly], p: u64, ord: Ordering, packed: bool) -> Vec<Poly> {
    match interreduce_with_routed(basis, p, ord, packed, VisitHelperAccount::LegacyTls) {
        Ok(out) => out,
        Err(_) => unreachable!("legacy interreduction cannot accounting-stop"),
    }
}

fn interreduce_with_routed(
    basis: &[Poly],
    p: u64,
    ord: Ordering,
    packed: bool,
    account: VisitHelperAccount<'_>,
) -> Result<Vec<Poly>, F4Stop> {
    if account.control().stopped() {
        return Err(F4Stop::Accounting);
    }
    let mut keep: Vec<Poly> = Vec::new();
    for (i, f) in basis.iter().enumerate() {
        let redundant = basis
            .iter()
            .enumerate()
            .any(|(j, g)| j != i && divides(&g[0].0, &f[0].0) && (g[0].0 != f[0].0 || j < i));
        if !redundant {
            keep.push(f.clone());
        }
    }
    let mut out = keep;
    let mut ps = if packed { PackedSet::new(&out) } else { None };
    for i in 0..out.len() {
        let r = reduce_skipping_routed(&out, ps.as_ref(), i, p, ord, account)?;
        if !r.is_empty() {
            out[i] = make_monic_routed(r, p, account)?;
            if let Some(ps) = ps.as_mut() {
                ps.replace(i, &out[i]);
            }
        }
    }
    out.sort_by(|a, b| cmp_monomial(&a[0].0, &b[0].0, ord));
    Ok(out)
}

/// Autoreduce a *generating set* (not a Gröbner basis): reduce every
/// element by the others until nothing changes, dropping the ones that
/// reduce to zero.  Two generators with the same leading monomial are
/// not redundant — their difference is a new generator with a smaller
/// one — which is what distinguishes this from [`interreduce`].
pub fn autoreduce(polys: &[Poly], p: u64, ord: Ordering) -> Vec<Poly> {
    autoreduce_with(polys, p, ord, true)
}

/// [`autoreduce`], on packed monomials or (`packed` false) exponent vectors
/// only.
fn autoreduce_with(polys: &[Poly], p: u64, ord: Ordering, packed: bool) -> Vec<Poly> {
    let mut set: Vec<Poly> = polys
        .iter()
        .map(|f| normalise(f, p, ord))
        .filter(|f| !f.is_empty())
        .collect();
    let mut ps = if packed { PackedSet::new(&set) } else { None };
    loop {
        let mut changed = false;
        let mut i = 0;
        while i < set.len() {
            let r = reduce_skipping(&set, ps.as_ref(), i, p, ord);
            let r = if r.is_empty() { r } else { make_monic(r, p) };
            if r != set[i] {
                changed = true;
                if r.is_empty() {
                    set.remove(i);
                    if let Some(ps) = ps.as_mut() {
                        ps.remove(i);
                    }
                    continue;
                }
                set[i] = r;
                if let Some(ps) = ps.as_mut() {
                    ps.replace(i, &set[i]);
                }
            }
            i += 1;
        }
        if !changed {
            break;
        }
    }
    set.sort_by(|a, b| cmp_monomial(&b[0].0, &a[0].0, ord));
    set
}

// ── Solving ────────────────────────────────────────────────────────

/// Caller-supplied provenance for one accounted visitor invocation.
///
/// The generic solver cannot derive these bindings reliably: in particular,
/// it cannot know the protocol case, the public-system serialization or the
/// executable that embedded this module.  A source-bound outer record must
/// independently recompute every digest before it admits this ledger.
#[derive(Clone, Debug, PartialEq, Eq, serde::Serialize)]
pub struct VisitAccountingBindingV1 {
    pub attempt_id: String,
    pub protocol_id: String,
    pub case_id: String,
    pub arm_id: String,
    pub case_sha256: String,
    pub system_sha256: String,
    pub f4_source_sha256: String,
    pub executable_sha256: String,
}

/// Request the fail-closed, call-owned accounting path.
///
/// Legacy [`solve_visit`] remains unchanged.  Accounted callers use
/// [`solve_visit_accounted_v1`] (or its traced counterpart) and must execute
/// it from inside a dedicated one-thread Rayon pool.  That makes nested Rayon
/// work stay on the call's owning worker instead of escaping a thread-local
/// meter merely because the global pool happens to contain one worker.
#[derive(Clone, Debug, PartialEq, Eq, serde::Serialize)]
pub struct VisitAccountingRequestV1 {
    pub binding: VisitAccountingBindingV1,
}

const VISIT_ACCOUNTING_CONTEXT_FAULT_NONE: u8 = 0;
const VISIT_ACCOUNTING_CONTEXT_FAULT_FOREIGN_THREAD: u8 = 1;
static VISIT_ACCOUNTING_CONTEXT_IDS: AtomicU64 = AtomicU64::new(1);

/// Per-call ownership identity for the explicit-token migration.
///
/// The authoritative ledger is still worker TLS. The borrowed token gates
/// traversal, native-driver, GM, generic normalization/explicit monic work,
/// the admitted wide-field reducer cluster, candidate evaluation,
/// specialization, admitted root field arithmetic, dense root coefficients,
/// kernel-output storage, finite-domain filter buffers, retained best-root
/// storage and owning root iterators. It cannot enter detached `'static` work.
/// Root-kernel workspace, domain indexes/hash probes, sort/RNG operations,
/// symbolic/matrix
/// construction beyond the current modeled observations, remaining
/// allocations, and separate `jv_bitops` telemetry remain non-authoritative
/// shadows. Narrow reducers, sibling batching and multiworker Rayon are
/// outside the admitted profile.
struct VisitAccountingContext {
    id: NonZeroU64,
    owner_thread: ThreadId,
    fault: AtomicU8,
}

impl VisitAccountingContext {
    fn new() -> Option<Self> {
        let mut observed = VISIT_ACCOUNTING_CONTEXT_IDS.load(AtomicOrdering::Relaxed);
        let id = loop {
            let id = NonZeroU64::new(observed)?;
            let next = observed.checked_add(1)?;
            match VISIT_ACCOUNTING_CONTEXT_IDS.compare_exchange_weak(
                observed,
                next,
                AtomicOrdering::Relaxed,
                AtomicOrdering::Relaxed,
            ) {
                Ok(_) => break id,
                Err(current) => observed = current,
            }
        };
        Some(Self {
            id,
            owner_thread: std::thread::current().id(),
            fault: AtomicU8::new(VISIT_ACCOUNTING_CONTEXT_FAULT_NONE),
        })
    }

    #[cfg(test)]
    fn unbound_test_token(&self) -> VisitAccountingToken<'_> {
        VisitAccountingToken(self)
    }

    fn record_foreign_thread(&self) {
        let _ = self.fault.compare_exchange(
            VISIT_ACCOUNTING_CONTEXT_FAULT_NONE,
            VISIT_ACCOUNTING_CONTEXT_FAULT_FOREIGN_THREAD,
            AtomicOrdering::Release,
            AtomicOrdering::Relaxed,
        );
    }
}

#[derive(Clone, Copy)]
struct VisitAccountingToken<'a>(&'a VisitAccountingContext);

impl VisitAccountingToken<'_> {
    fn id(self) -> NonZeroU64 {
        self.0.id
    }
}

#[derive(Clone, Copy)]
enum VisitAccount<'a> {
    Off,
    On(VisitAccountingToken<'a>),
}

/// Exclusive accounting route for shared helpers during token migration.
///
/// Legacy public calls retain the worker-local shadow. An admitted accounted
/// call selects `Owned` and must never also mutate that shadow for the same
/// observation. Stops are prefix-atomic rather than transactional: each charge
/// precedes the work it represents, while earlier charged mutations are not
/// rolled back when a later charge fails.
#[derive(Clone, Copy)]
enum VisitHelperAccount<'a> {
    LegacyTls,
    Owned(VisitAccountingToken<'a>),
}

impl<'a> From<VisitAccount<'a>> for VisitHelperAccount<'a> {
    fn from(account: VisitAccount<'a>) -> Self {
        match account {
            VisitAccount::Off => Self::LegacyTls,
            VisitAccount::On(token) => Self::Owned(token),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum VisitAccountingControl {
    Continue,
    Stop,
}

impl VisitAccountingControl {
    fn stopped(self) -> bool {
        self == Self::Stop
    }
}

#[derive(Clone, Copy)]
enum VisitAccountingEntryMode {
    CallerPool,
    PrivateFirstExecutor,
}

impl VisitAccountingEntryMode {
    fn ownership_mode(self) -> &'static str {
        match self {
            Self::CallerPool => "caller_one_thread_rayon_tls_unproven",
            Self::PrivateFirstExecutor => "private_one_thread_first_result_tls_shadow",
        }
    }

    fn callback_stop_disposition(self) -> VisitDispositionV1 {
        match self {
            Self::CallerPool => VisitDispositionV1::CallbackStopped,
            Self::PrivateFirstExecutor => VisitDispositionV1::WitnessFound,
        }
    }
}

/// The solver outcome.  This is deliberately independent of whether its work
/// ledger is complete: a fully counted timeout is still not a complete solve,
/// and a reconciliation failure does not rewrite a completed solver outcome.
#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum VisitDispositionV1 {
    CompleteNonempty,
    CompleteEmpty,
    EmptyDomain,
    WitnessFound,
    CallbackStopped,
    TimedOut,
    ResourceStopped,
    TraceError,
    Incomplete,
    InvalidInput,
    Unsupported,
}

/// One sticky reason an accounted invocation cannot be promoted.
#[derive(Clone, Debug, PartialEq, Eq, serde::Serialize)]
pub struct VisitAccountingBlockerV1 {
    pub code: &'static str,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub phase: Option<VisitAccountingPhaseV1>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub counter: Option<&'static str>,
    pub detail: String,
}

/// Exclusive phase buckets of the admitted visitor call.
#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum VisitAccountingPhaseV1 {
    Validation,
    InputNormalization,
    CriticalPairs,
    SymbolicPreprocessing,
    ColumnOrdering,
    MatrixConstruction,
    RowReduction,
    BasisCleanup,
    Traversal,
    Specialization,
    RootExtraction,
    CandidateVerification,
    CallbackDelivery,
    TraceDelivery,
    AccountingOverhead,
}

impl VisitAccountingPhaseV1 {
    const ALL: [Self; 15] = [
        Self::Validation,
        Self::InputNormalization,
        Self::CriticalPairs,
        Self::SymbolicPreprocessing,
        Self::ColumnOrdering,
        Self::MatrixConstruction,
        Self::RowReduction,
        Self::BasisCleanup,
        Self::Traversal,
        Self::Specialization,
        Self::RootExtraction,
        Self::CandidateVerification,
        Self::CallbackDelivery,
        Self::TraceDelivery,
        Self::AccountingOverhead,
    ];

    fn index(self) -> usize {
        self as usize
    }
}

/// Additive leaves of one phase.  Unlike units are never converted or added
/// together.  `wall_ns` and `thread_cpu_ns` are observations, not operation
/// prices; their presence here only lets the fixed phase partition reconcile.
#[derive(Clone, Debug, Default, PartialEq, Eq, serde::Serialize)]
pub struct VisitAccountingWorkV1 {
    pub field_multiplications: u64,
    pub field_additions: u64,
    pub field_inversions: u64,
    pub row_operations: u64,
    pub row_reads: u64,
    pub row_writes: u64,
    pub word_operations: u64,
    pub hash_probes: u64,
    pub comparisons: u64,
    pub divisibility_tests: u64,
    pub sort_comparisons: u64,
    pub critical_pair_candidates: u64,
    pub critical_pairs_selected: u64,
    pub symbolic_rows: u64,
    pub symbolic_monomials: u64,
    pub matrix_rows: u64,
    pub matrix_columns: u64,
    pub matrix_entries: u64,
    pub pivot_candidates: u64,
    pub basis_terms: u64,
    pub specialization_terms: u64,
    pub root_candidates: u64,
    pub candidate_terms_checked: u64,
    pub traversal_nodes: u64,
    pub branch_deliveries: u64,
    pub callback_deliveries: u64,
    pub trace_deliveries: u64,
    pub allocation_requests: u64,
    pub payload_bytes_requested: u64,
    pub payload_bytes_acquired: u64,
    pub payload_bytes_released: u64,
    pub wall_ns: u64,
    pub thread_cpu_ns: u64,
}

impl VisitAccountingWorkV1 {
    fn checked_add_assign(&mut self, other: &Self) -> Option<()> {
        macro_rules! add {
            ($($field:ident),+ $(,)?) => {{
                $(self.$field = self.$field.checked_add(other.$field)?;)+
            }};
        }
        add!(
            field_multiplications,
            field_additions,
            field_inversions,
            row_operations,
            row_reads,
            row_writes,
            word_operations,
            hash_probes,
            comparisons,
            divisibility_tests,
            sort_comparisons,
            critical_pair_candidates,
            critical_pairs_selected,
            symbolic_rows,
            symbolic_monomials,
            matrix_rows,
            matrix_columns,
            matrix_entries,
            pivot_candidates,
            basis_terms,
            specialization_terms,
            root_candidates,
            candidate_terms_checked,
            traversal_nodes,
            branch_deliveries,
            callback_deliveries,
            trace_deliveries,
            allocation_requests,
            payload_bytes_requested,
            payload_bytes_acquired,
            payload_bytes_released,
            wall_ns,
            thread_cpu_ns,
        );
        Some(())
    }
}

/// One named phase and its additive leaves.
#[derive(Clone, Debug, PartialEq, Eq, serde::Serialize)]
pub struct VisitAccountingPhaseRecordV1 {
    pub phase: VisitAccountingPhaseV1,
    pub work: VisitAccountingWorkV1,
}

/// Call-owned logical-payload observations.  These do not purport to include
/// allocator metadata or process RSS; the separate whole-job record must keep
/// those units distinct.
#[derive(Clone, Debug, Default, PartialEq, Eq, serde::Serialize)]
pub struct VisitAccountingMemoryV1 {
    pub pending_allocation_requests_at_finish: u64,
    pub pending_payload_bytes_at_finish: u64,
    pub live_payload_bytes_at_finish: u64,
    pub live_scratch_payload_bytes_at_finish: u64,
    pub peak_live_payload_bytes: u64,
    pub peak_scratch_payload_bytes: u64,
    pub allocator_overhead_included: bool,
}

#[derive(Clone, Debug, PartialEq, Eq, serde::Serialize)]
pub struct VisitAccountingArmV1 {
    pub ordering: &'static str,
    pub selection_strategy: &'static str,
    pub ownership_mode: &'static str,
    pub accounting_token_mode: &'static str,
    pub rayon_threads: usize,
    pub inside_rayon_worker: bool,
    pub max_degree: u32,
    pub deadline_present: bool,
    pub deadline_remaining_ns_at_entry: Option<u64>,
    pub deadline_remaining_ns_overflowed: bool,
    pub domain_root_mode: &'static str,
    pub trace_sink: bool,
    pub resource_max_pairs: Option<usize>,
    pub resource_max_symbolic_monomials: Option<usize>,
    pub resource_max_matrix_entries: Option<usize>,
    pub visit_timing_enabled: bool,
    pub legacy_bitops_enabled: bool,
    pub implementation_environment: &'static str,
    pub arithmetic_mode: u8,
    pub packed_monomials_enabled: bool,
    pub symbolic_parallel_enabled: bool,
    pub gebauer_moeller_enabled: bool,
    pub faugere_lachartre_enabled: bool,
    pub faugere_lachartre_build_mode: &'static str,
    pub faugere_lachartre_min_columns: usize,
    pub blocked_pair_reduction_enabled: bool,
    pub narrow_accumulators_enabled: bool,
    pub linear_interreduce_enabled: bool,
    pub lazy_simd: &'static str,
}

#[derive(Clone, Debug, PartialEq, Eq, serde::Serialize)]
pub struct VisitAccountingReconciliationV1 {
    pub phase_sum_equals_total: bool,
    pub memory_balanced: bool,
    pub operation_tracking_complete: bool,
    pub memory_tracking_complete: bool,
    pub work_ownership_complete: bool,
    pub checked_arithmetic: bool,
}

/// Versioned accounting for one admitted `f4_fp::solve_visit` call only.
///
/// This is not a whole-collector record and never authorizes a
/// `fully_charged` RR9, B31 or ECDLP label by itself.
#[derive(Clone, Debug, PartialEq, Eq, serde::Serialize)]
pub struct VisitAccountingV1 {
    pub schema: &'static str,
    pub scope: &'static str,
    pub binding: VisitAccountingBindingV1,
    pub arm: VisitAccountingArmV1,
    pub solver_disposition: VisitDispositionV1,
    pub accounting_complete: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub blocker: Option<VisitAccountingBlockerV1>,
    pub total: VisitAccountingWorkV1,
    pub phases: Vec<VisitAccountingPhaseRecordV1>,
    pub memory: VisitAccountingMemoryV1,
    pub reconciliation: VisitAccountingReconciliationV1,
    pub whole_collector_accounting_required: bool,
}

/// Validation/unsupported failures from the accounted entry point retain the
/// sealed ledger rather than dropping preflight work behind `Err(String)`.
#[derive(Clone, Debug, PartialEq, Eq, serde::Serialize)]
pub struct VisitAccountedErrorV1 {
    pub message: String,
    pub accounting: VisitAccountingV1,
}

impl std::fmt::Display for VisitAccountedErrorV1 {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for VisitAccountedErrorV1 {}

#[derive(Clone, Copy)]
#[allow(dead_code)] // Reserved leaves remain unreachable while promotion gates are false.
enum VisitAccountingCounter {
    FieldMultiplications,
    FieldAdditions,
    FieldInversions,
    RowOperations,
    RowReads,
    RowWrites,
    WordOperations,
    HashProbes,
    Comparisons,
    DivisibilityTests,
    SortComparisons,
    CriticalPairCandidates,
    CriticalPairsSelected,
    SymbolicRows,
    SymbolicMonomials,
    MatrixRows,
    MatrixColumns,
    MatrixEntries,
    PivotCandidates,
    BasisTerms,
    SpecializationTerms,
    RootCandidates,
    CandidateTermsChecked,
    TraversalNodes,
    BranchDeliveries,
    CallbackDeliveries,
    TraceDeliveries,
    AllocationRequests,
    PayloadBytesRequested,
    PayloadBytesAcquired,
    PayloadBytesReleased,
    WallNs,
    ThreadCpuNs,
}

impl VisitAccountingCounter {
    fn name(self) -> &'static str {
        match self {
            Self::FieldMultiplications => "field_multiplications",
            Self::FieldAdditions => "field_additions",
            Self::FieldInversions => "field_inversions",
            Self::RowOperations => "row_operations",
            Self::RowReads => "row_reads",
            Self::RowWrites => "row_writes",
            Self::WordOperations => "word_operations",
            Self::HashProbes => "hash_probes",
            Self::Comparisons => "comparisons",
            Self::DivisibilityTests => "divisibility_tests",
            Self::SortComparisons => "sort_comparisons",
            Self::CriticalPairCandidates => "critical_pair_candidates",
            Self::CriticalPairsSelected => "critical_pairs_selected",
            Self::SymbolicRows => "symbolic_rows",
            Self::SymbolicMonomials => "symbolic_monomials",
            Self::MatrixRows => "matrix_rows",
            Self::MatrixColumns => "matrix_columns",
            Self::MatrixEntries => "matrix_entries",
            Self::PivotCandidates => "pivot_candidates",
            Self::BasisTerms => "basis_terms",
            Self::SpecializationTerms => "specialization_terms",
            Self::RootCandidates => "root_candidates",
            Self::CandidateTermsChecked => "candidate_terms_checked",
            Self::TraversalNodes => "traversal_nodes",
            Self::BranchDeliveries => "branch_deliveries",
            Self::CallbackDeliveries => "callback_deliveries",
            Self::TraceDeliveries => "trace_deliveries",
            Self::AllocationRequests => "allocation_requests",
            Self::PayloadBytesRequested => "payload_bytes_requested",
            Self::PayloadBytesAcquired => "payload_bytes_acquired",
            Self::PayloadBytesReleased => "payload_bytes_released",
            Self::WallNs => "wall_ns",
            Self::ThreadCpuNs => "thread_cpu_ns",
        }
    }

    fn field(self, work: &mut VisitAccountingWorkV1) -> &mut u64 {
        match self {
            Self::FieldMultiplications => &mut work.field_multiplications,
            Self::FieldAdditions => &mut work.field_additions,
            Self::FieldInversions => &mut work.field_inversions,
            Self::RowOperations => &mut work.row_operations,
            Self::RowReads => &mut work.row_reads,
            Self::RowWrites => &mut work.row_writes,
            Self::WordOperations => &mut work.word_operations,
            Self::HashProbes => &mut work.hash_probes,
            Self::Comparisons => &mut work.comparisons,
            Self::DivisibilityTests => &mut work.divisibility_tests,
            Self::SortComparisons => &mut work.sort_comparisons,
            Self::CriticalPairCandidates => &mut work.critical_pair_candidates,
            Self::CriticalPairsSelected => &mut work.critical_pairs_selected,
            Self::SymbolicRows => &mut work.symbolic_rows,
            Self::SymbolicMonomials => &mut work.symbolic_monomials,
            Self::MatrixRows => &mut work.matrix_rows,
            Self::MatrixColumns => &mut work.matrix_columns,
            Self::MatrixEntries => &mut work.matrix_entries,
            Self::PivotCandidates => &mut work.pivot_candidates,
            Self::BasisTerms => &mut work.basis_terms,
            Self::SpecializationTerms => &mut work.specialization_terms,
            Self::RootCandidates => &mut work.root_candidates,
            Self::CandidateTermsChecked => &mut work.candidate_terms_checked,
            Self::TraversalNodes => &mut work.traversal_nodes,
            Self::BranchDeliveries => &mut work.branch_deliveries,
            Self::CallbackDeliveries => &mut work.callback_deliveries,
            Self::TraceDeliveries => &mut work.trace_deliveries,
            Self::AllocationRequests => &mut work.allocation_requests,
            Self::PayloadBytesRequested => &mut work.payload_bytes_requested,
            Self::PayloadBytesAcquired => &mut work.payload_bytes_acquired,
            Self::PayloadBytesReleased => &mut work.payload_bytes_released,
            Self::WallNs => &mut work.wall_ns,
            Self::ThreadCpuNs => &mut work.thread_cpu_ns,
        }
    }
}

struct VisitAccountingBuilder {
    request: VisitAccountingRequestV1,
    arm: VisitAccountingArmV1,
    token_identity: Option<NonZeroU64>,
    phases: [VisitAccountingWorkV1; 15],
    total: VisitAccountingWorkV1,
    current_phase: VisitAccountingPhaseV1,
    last_wall: Instant,
    last_cpu_ns: Option<u64>,
    blocker: Option<VisitAccountingBlockerV1>,
    checked_arithmetic: bool,
    suspended_depth: usize,
    pending_allocation_requests: u64,
    pending_payload_bytes: u64,
    live_payload_bytes: u64,
    live_scratch_payload_bytes: u64,
    peak_live_payload_bytes: u64,
    peak_scratch_payload_bytes: u64,
    operation_tracking_complete: bool,
    memory_tracking_complete: bool,
    work_ownership_complete: bool,
}

impl VisitAccountingBuilder {
    #[cfg(test)]
    fn new(request: VisitAccountingRequestV1, opts: &F4Options, trace_sink: bool) -> Self {
        Self::new_for_entry(
            request,
            opts,
            trace_sink,
            VisitAccountingEntryMode::CallerPool,
            true,
        )
    }

    fn new_for_entry(
        request: VisitAccountingRequestV1,
        opts: &F4Options,
        trace_sink: bool,
        entry_mode: VisitAccountingEntryMode,
        resolve_profile: bool,
    ) -> Self {
        let last_wall = Instant::now();
        let last_cpu_ns = visit_thread_cpu_ns();
        let forbidden_environment = VISIT_ACCOUNTING_FORBIDDEN_ENV
            .iter()
            .any(|name| std::env::var_os(name).is_some());
        // Do not resolve environment-backed OnceLocks for a call that will
        // be rejected.  Otherwise a forbidden environment could permanently
        // alter later legacy calls even though this invocation did no work.
        let (
            implementation_environment,
            arithmetic,
            packed,
            symbolic,
            gm,
            fl,
            fl_build_mode,
            fl_min_columns,
            fl_blocked,
            narrow_accumulators,
            linear_interreduce,
            legacy_bitops,
            simd,
        ) = if forbidden_environment || !resolve_profile {
            (
                if forbidden_environment {
                    "f4_environment_present_unresolved"
                } else {
                    "f4_profile_not_resolved_during_rejected_preflight"
                },
                0,
                false,
                false,
                false,
                false,
                "unresolved",
                0,
                false,
                false,
                false,
                false,
                "unresolved",
            )
        } else {
            let simd = match lazy_simd_kind() {
                0 => "scalar",
                1 => "avx2",
                2 => "avx512f",
                _ => "invalid",
            };
            (
                "f4_environment_absent",
                arithmetic_mode(),
                packed_enabled(),
                symbolic_parallel(),
                gebauer_moeller(),
                fl_enabled(),
                if fl_mode_tiles(0) {
                    "column_tiles"
                } else {
                    "row_blocks"
                },
                fl_min_cols(),
                fl_blocked_pairs(),
                narrow_acc_enabled(),
                linear_interreduce_enabled(),
                super::jv_bitops::enabled(),
                simd,
            )
        };
        let (deadline_remaining_ns_at_entry, deadline_remaining_ns_overflowed) = match opts.deadline
        {
            None => (None, false),
            Some(deadline) => {
                let nanos = deadline.saturating_duration_since(last_wall).as_nanos();
                match u64::try_from(nanos) {
                    Ok(nanos) => (Some(nanos), false),
                    Err(_) => (None, true),
                }
            }
        };
        let resource = opts.resource_limits;
        Self {
            request,
            arm: VisitAccountingArmV1 {
                ordering: match opts.order {
                    Ordering::Lex => "lex",
                    Ordering::Grlex => "grlex",
                    Ordering::Grevlex => "grevlex",
                },
                selection_strategy: "normal_degree_by_degree",
                ownership_mode: entry_mode.ownership_mode(),
                accounting_token_mode: "not_started_preflight_rejected",
                rayon_threads: rayon::current_num_threads(),
                inside_rayon_worker: rayon::current_thread_index().is_some(),
                max_degree: opts.max_degree,
                deadline_present: opts.deadline.is_some(),
                deadline_remaining_ns_at_entry,
                deadline_remaining_ns_overflowed,
                domain_root_mode: match opts.domain_roots {
                    DomainRootMode::Scan => "scan",
                    DomainRootMode::Frobenius => "frobenius",
                    DomainRootMode::Auto => "auto",
                },
                trace_sink,
                resource_max_pairs: resource.map(|limits| limits.max_pairs),
                resource_max_symbolic_monomials: resource
                    .map(|limits| limits.max_symbolic_monomials),
                resource_max_matrix_entries: resource.map(|limits| limits.max_matrix_entries),
                visit_timing_enabled: opts.visit_timing,
                legacy_bitops_enabled: legacy_bitops,
                implementation_environment,
                arithmetic_mode: arithmetic,
                packed_monomials_enabled: packed,
                symbolic_parallel_enabled: symbolic,
                gebauer_moeller_enabled: gm,
                faugere_lachartre_enabled: fl,
                faugere_lachartre_build_mode: fl_build_mode,
                faugere_lachartre_min_columns: fl_min_columns,
                blocked_pair_reduction_enabled: fl_blocked,
                narrow_accumulators_enabled: narrow_accumulators,
                linear_interreduce_enabled: linear_interreduce,
                lazy_simd: simd,
            },
            token_identity: None,
            phases: std::array::from_fn(|_| VisitAccountingWorkV1::default()),
            total: VisitAccountingWorkV1::default(),
            current_phase: VisitAccountingPhaseV1::Validation,
            last_wall,
            last_cpu_ns,
            blocker: None,
            checked_arithmetic: true,
            suspended_depth: 0,
            pending_allocation_requests: 0,
            pending_payload_bytes: 0,
            live_payload_bytes: 0,
            live_scratch_payload_bytes: 0,
            peak_live_payload_bytes: 0,
            peak_scratch_payload_bytes: 0,
            // Operation, memory and work ownership are independent promotion
            // gates.  The current slice deliberately leaves all three false
            // until every admitted path is source-complete, explicitly
            // token-owned and independently reviewed.
            operation_tracking_complete: false,
            memory_tracking_complete: false,
            work_ownership_complete: false,
        }
    }

    fn bind_token(&mut self, token: VisitAccountingToken<'_>) {
        self.token_identity = Some(token.id());
        self.arm.accounting_token_mode =
            "borrowed_traversal_native_driver_gm_normalization_monic_wide_row_reducer_scalar_root_field_root_coefficients_value_filter_storage_token_tls_remaining_allocation_helpers_shadow_v1";
    }

    fn block(
        &mut self,
        code: &'static str,
        counter: Option<&'static str>,
        detail: impl Into<String>,
    ) {
        if self.blocker.is_none() {
            self.blocker = Some(VisitAccountingBlockerV1 {
                code,
                phase: Some(self.current_phase),
                counter,
                detail: detail.into(),
            });
        }
    }

    fn checked_arithmetic_block(
        &mut self,
        code: &'static str,
        counter: Option<&'static str>,
        detail: impl Into<String>,
    ) {
        self.checked_arithmetic = false;
        self.block(code, counter, detail);
    }

    fn charge(&mut self, counter: VisitAccountingCounter, amount: u64) {
        if amount == 0 {
            return;
        }
        let phase = self.current_phase;
        let phase_slot = counter.field(&mut self.phases[phase.index()]);
        let phase_next = phase_slot.checked_add(amount);
        let total_slot = counter.field(&mut self.total);
        let total_next = total_slot.checked_add(amount);
        match (phase_next, total_next) {
            (Some(p), Some(t)) => {
                *phase_slot = p;
                *total_slot = t;
            }
            _ => {
                self.checked_arithmetic = false;
                self.block(
                    "counter_overflow",
                    Some(counter.name()),
                    format!("checked addition of {amount} failed"),
                );
            }
        }
    }

    fn uncharge(&mut self, counter: VisitAccountingCounter, amount: u64) {
        if amount == 0 {
            return;
        }
        let phase = self.current_phase;
        let phase_slot = counter.field(&mut self.phases[phase.index()]);
        let phase_next = phase_slot.checked_sub(amount);
        let total_slot = counter.field(&mut self.total);
        let total_next = total_slot.checked_sub(amount);
        match (phase_next, total_next) {
            (Some(p), Some(t)) => {
                *phase_slot = p;
                *total_slot = t;
            }
            _ => {
                self.checked_arithmetic = false;
                self.block(
                    "counter_underflow",
                    Some(counter.name()),
                    format!("checked subtraction of {amount} failed"),
                );
            }
        }
    }

    /// Admit one positive-byte allocation request as a single checked bundle.
    /// No member is changed unless both phase/total counters and both pending
    /// observations can be represented.
    fn request_payload(&mut self, requested_bytes: u64) -> bool {
        debug_assert_ne!(requested_bytes, 0);
        let phase = self.current_phase.index();

        let Some(phase_requests) = self.phases[phase].allocation_requests.checked_add(1) else {
            self.checked_arithmetic_block(
                "counter_overflow",
                Some("allocation_requests"),
                "checked allocation-request phase increment failed",
            );
            return false;
        };
        let Some(total_requests) = self.total.allocation_requests.checked_add(1) else {
            self.checked_arithmetic_block(
                "counter_overflow",
                Some("allocation_requests"),
                "checked allocation-request total increment failed",
            );
            return false;
        };
        let Some(phase_requested_bytes) = self.phases[phase]
            .payload_bytes_requested
            .checked_add(requested_bytes)
        else {
            self.checked_arithmetic_block(
                "counter_overflow",
                Some("payload_bytes_requested"),
                format!("checked addition of {requested_bytes} requested phase bytes failed"),
            );
            return false;
        };
        let Some(total_requested_bytes) = self
            .total
            .payload_bytes_requested
            .checked_add(requested_bytes)
        else {
            self.checked_arithmetic_block(
                "counter_overflow",
                Some("payload_bytes_requested"),
                format!("checked addition of {requested_bytes} requested total bytes failed"),
            );
            return false;
        };
        let Some(pending_requests) = self.pending_allocation_requests.checked_add(1) else {
            self.checked_arithmetic_block(
                "counter_overflow",
                Some("pending_allocation_requests"),
                "checked pending allocation-request increment failed",
            );
            return false;
        };
        let Some(pending_bytes) = self.pending_payload_bytes.checked_add(requested_bytes) else {
            self.checked_arithmetic_block(
                "counter_overflow",
                Some("pending_payload_bytes"),
                format!("checked addition of {requested_bytes} pending payload bytes failed"),
            );
            return false;
        };

        self.phases[phase].allocation_requests = phase_requests;
        self.total.allocation_requests = total_requests;
        self.phases[phase].payload_bytes_requested = phase_requested_bytes;
        self.total.payload_bytes_requested = total_requested_bytes;
        self.pending_allocation_requests = pending_requests;
        self.pending_payload_bytes = pending_bytes;
        true
    }

    /// Resolve one admitted request without acquiring payload bytes.
    fn resolve_payload_request(&mut self, requested_bytes: u64) -> bool {
        let Some(pending_requests) = self.pending_allocation_requests.checked_sub(1) else {
            self.checked_arithmetic_block(
                "counter_underflow",
                Some("pending_allocation_requests"),
                "pending allocation-request count was already zero",
            );
            return false;
        };
        let Some(pending_bytes) = self.pending_payload_bytes.checked_sub(requested_bytes) else {
            self.checked_arithmetic_block(
                "counter_underflow",
                Some("pending_payload_bytes"),
                format!("cannot resolve {requested_bytes} pending payload bytes"),
            );
            return false;
        };
        self.pending_allocation_requests = pending_requests;
        self.pending_payload_bytes = pending_bytes;
        true
    }

    /// Convert one pending request into an active payload lease. Pending state
    /// is resolved even when an acquired/live counter cannot be represented;
    /// in that case no lease is published and the caller must drop the actual
    /// allocation.
    fn activate_payload(
        &mut self,
        requested_bytes: u64,
        acquired_bytes: u64,
        class: VisitPayloadClass,
    ) -> (bool, bool) {
        debug_assert_ne!(requested_bytes, 0);
        debug_assert_ne!(acquired_bytes, 0);

        let Some(pending_requests) = self.pending_allocation_requests.checked_sub(1) else {
            self.checked_arithmetic_block(
                "counter_underflow",
                Some("pending_allocation_requests"),
                "activation found no pending allocation request",
            );
            return (false, false);
        };
        let Some(pending_bytes) = self.pending_payload_bytes.checked_sub(requested_bytes) else {
            self.checked_arithmetic_block(
                "counter_underflow",
                Some("pending_payload_bytes"),
                format!("activation cannot resolve {requested_bytes} pending payload bytes"),
            );
            return (false, false);
        };

        if self.blocker.is_some() {
            self.pending_allocation_requests = pending_requests;
            self.pending_payload_bytes = pending_bytes;
            return (true, false);
        }

        macro_rules! activation_value {
            ($value:expr, $counter:expr, $detail:expr) => {
                match $value {
                    Some(value) => value,
                    None => {
                        self.pending_allocation_requests = pending_requests;
                        self.pending_payload_bytes = pending_bytes;
                        self.checked_arithmetic_block("counter_overflow", Some($counter), $detail);
                        return (true, false);
                    }
                }
            };
        }

        let phase = self.current_phase.index();
        let phase_acquired = activation_value!(
            self.phases[phase]
                .payload_bytes_acquired
                .checked_add(acquired_bytes),
            "payload_bytes_acquired",
            format!("checked addition of {acquired_bytes} acquired phase bytes failed")
        );
        let total_acquired = activation_value!(
            self.total
                .payload_bytes_acquired
                .checked_add(acquired_bytes),
            "payload_bytes_acquired",
            format!("checked addition of {acquired_bytes} acquired total bytes failed")
        );
        let live_payload = activation_value!(
            self.live_payload_bytes.checked_add(acquired_bytes),
            "live_payload_bytes",
            format!("checked addition of {acquired_bytes} live payload bytes failed")
        );
        let live_scratch = if class == VisitPayloadClass::Scratch {
            activation_value!(
                self.live_scratch_payload_bytes.checked_add(acquired_bytes),
                "live_scratch_payload_bytes",
                format!("checked addition of {acquired_bytes} live scratch bytes failed")
            )
        } else {
            self.live_scratch_payload_bytes
        };
        if live_scratch > live_payload {
            self.pending_allocation_requests = pending_requests;
            self.pending_payload_bytes = pending_bytes;
            self.checked_arithmetic_block(
                "memory_reconciliation_mismatch",
                Some("live_scratch_payload_bytes"),
                "scratch payload would exceed total live payload during activation",
            );
            return (true, false);
        }

        self.pending_allocation_requests = pending_requests;
        self.pending_payload_bytes = pending_bytes;
        self.phases[phase].payload_bytes_acquired = phase_acquired;
        self.total.payload_bytes_acquired = total_acquired;
        self.live_payload_bytes = live_payload;
        self.live_scratch_payload_bytes = live_scratch;
        self.peak_live_payload_bytes = self.peak_live_payload_bytes.max(live_payload);
        self.peak_scratch_payload_bytes = self.peak_scratch_payload_bytes.max(live_scratch);
        (true, true)
    }

    /// Release one active payload lease as a single checked bundle. If any
    /// counter or live-state update fails, no member is changed, so sealing
    /// retains the unreconciled live bytes and fails closed.
    fn release_payload(&mut self, released_bytes: u64, class: VisitPayloadClass) {
        if released_bytes == 0 {
            return;
        }
        let phase = self.current_phase.index();
        let Some(phase_released) = self.phases[phase]
            .payload_bytes_released
            .checked_add(released_bytes)
        else {
            self.checked_arithmetic_block(
                "counter_overflow",
                Some("payload_bytes_released"),
                format!("checked addition of {released_bytes} released phase bytes failed"),
            );
            return;
        };
        let Some(total_released) = self
            .total
            .payload_bytes_released
            .checked_add(released_bytes)
        else {
            self.checked_arithmetic_block(
                "counter_overflow",
                Some("payload_bytes_released"),
                format!("checked addition of {released_bytes} released total bytes failed"),
            );
            return;
        };
        let Some(live_payload) = self.live_payload_bytes.checked_sub(released_bytes) else {
            self.checked_arithmetic_block(
                "counter_underflow",
                Some("live_payload_bytes"),
                format!("cannot release {released_bytes} from total live payload"),
            );
            return;
        };
        let live_scratch = if class == VisitPayloadClass::Scratch {
            let Some(live_scratch) = self.live_scratch_payload_bytes.checked_sub(released_bytes)
            else {
                self.checked_arithmetic_block(
                    "counter_underflow",
                    Some("live_scratch_payload_bytes"),
                    format!("cannot release {released_bytes} from live scratch payload"),
                );
                return;
            };
            live_scratch
        } else {
            self.live_scratch_payload_bytes
        };
        if live_scratch > live_payload {
            self.checked_arithmetic_block(
                "memory_reconciliation_mismatch",
                Some("live_scratch_payload_bytes"),
                "scratch payload would exceed total live payload after release",
            );
            return;
        }

        self.phases[phase].payload_bytes_released = phase_released;
        self.total.payload_bytes_released = total_released;
        self.live_payload_bytes = live_payload;
        self.live_scratch_payload_bytes = live_scratch;
    }

    fn close_current_interval(&mut self) {
        let now = Instant::now();
        let cpu_now = visit_thread_cpu_ns();
        match u64::try_from(now.duration_since(self.last_wall).as_nanos()) {
            Ok(ns) => self.charge(VisitAccountingCounter::WallNs, ns),
            Err(_) => {
                self.checked_arithmetic = false;
                self.block(
                    "timer_overflow",
                    Some("wall_ns"),
                    "wall-clock interval exceeds u64 nanoseconds",
                );
            }
        }
        self.last_wall = now;
        match (self.last_cpu_ns, cpu_now) {
            (Some(before), Some(after)) => match after.checked_sub(before) {
                Some(ns) => self.charge(VisitAccountingCounter::ThreadCpuNs, ns),
                None => {
                    self.checked_arithmetic = false;
                    self.block(
                        "timer_regression",
                        Some("thread_cpu_ns"),
                        "thread CPU clock moved backwards",
                    );
                }
            },
            _ => self.block(
                "thread_cpu_clock_unavailable",
                Some("thread_cpu_ns"),
                "a call-owned thread CPU observation is required",
            ),
        }
        self.last_cpu_ns = cpu_now;
    }

    fn transition(&mut self, next: VisitAccountingPhaseV1) {
        self.close_current_interval();
        self.current_phase = next;
    }

    fn pause_external_work(&mut self) {
        if self.suspended_depth == 0 {
            self.close_current_interval();
            VISIT_ACCOUNTING_CHARGING_CALLS.fetch_sub(1, AtomicOrdering::Relaxed);
        }
        match self.suspended_depth.checked_add(1) {
            Some(depth) => self.suspended_depth = depth,
            None => {
                self.checked_arithmetic = false;
                self.block(
                    "suspension_overflow",
                    None,
                    "external-work suspension depth overflowed",
                );
            }
        }
    }

    fn resume_external_work(&mut self) {
        match self.suspended_depth.checked_sub(1) {
            Some(depth) => {
                self.suspended_depth = depth;
                if depth == 0 {
                    // Exclude arbitrary callback/sink body time and work from
                    // this solver-owned ledger.
                    self.last_wall = Instant::now();
                    self.last_cpu_ns = visit_thread_cpu_ns();
                    VISIT_ACCOUNTING_CHARGING_CALLS.fetch_add(1, AtomicOrdering::Relaxed);
                    let environment_changed = VISIT_ACCOUNTING_FORBIDDEN_ENV
                        .iter()
                        .any(|name| std::env::var_os(name).is_some());
                    if environment_changed
                        || progress_observer_active()
                        || super::jv_bitops::enabled() != self.arm.legacy_bitops_enabled
                    {
                        self.block(
                            "configuration_changed_during_external_work",
                            None,
                            "callback or trace-sink work changed a frozen solver mode",
                        );
                    }
                }
            }
            None => {
                self.checked_arithmetic = false;
                self.block(
                    "suspension_underflow",
                    None,
                    "external-work suspension depth underflowed",
                );
            }
        }
    }

    fn seal(mut self, disposition: VisitDispositionV1) -> VisitAccountingV1 {
        self.transition(VisitAccountingPhaseV1::AccountingOverhead);
        let final_environment_changed = VISIT_ACCOUNTING_FORBIDDEN_ENV
            .iter()
            .any(|name| std::env::var_os(name).is_some());
        if final_environment_changed
            || super::jv_bitops::enabled() != self.arm.legacy_bitops_enabled
        {
            self.block(
                "configuration_changed_during_call",
                None,
                "a frozen process-global solver mode changed before seal",
            );
        }
        let acquired_balance = match self
            .total
            .payload_bytes_acquired
            .checked_sub(self.total.payload_bytes_released)
        {
            Some(outstanding) => outstanding == self.live_payload_bytes,
            None => {
                self.checked_arithmetic = false;
                false
            }
        };
        let memory_balanced = self.pending_allocation_requests == 0
            && self.pending_payload_bytes == 0
            && self.live_scratch_payload_bytes <= self.live_payload_bytes
            && self.live_payload_bytes <= self.peak_live_payload_bytes
            && self.live_scratch_payload_bytes <= self.peak_scratch_payload_bytes
            && self.peak_scratch_payload_bytes <= self.peak_live_payload_bytes
            && acquired_balance
            && self.live_payload_bytes == 0
            && self.live_scratch_payload_bytes == 0;
        // Charge gate and preliminary reconciliation work to the explicit
        // accounting-overhead phase.  The final clock read is necessarily
        // the boundary of the observable interval.
        self.close_current_interval();
        let mut phase_sum = VisitAccountingWorkV1::default();
        let mut sum_ok = true;
        for work in &self.phases {
            if phase_sum.checked_add_assign(work).is_none() {
                sum_ok = false;
                break;
            }
        }
        let phase_sum_equals_total = sum_ok && phase_sum == self.total;
        if !phase_sum_equals_total {
            self.block(
                "reconciliation_mismatch",
                None,
                "componentwise phase sum differs from the independently accumulated total",
            );
        }
        if !memory_balanced {
            self.block(
                "memory_reconciliation_mismatch",
                Some("payload_bytes_acquired"),
                format!(
                    "memory reconciliation failed: pending_requests={}, pending_bytes={}, acquired={}, released={}, live={}, live_scratch={}, peak_live={}, peak_scratch={}",
                    self.pending_allocation_requests,
                    self.pending_payload_bytes,
                    self.total.payload_bytes_acquired,
                    self.total.payload_bytes_released,
                    self.live_payload_bytes,
                    self.live_scratch_payload_bytes,
                    self.peak_live_payload_bytes,
                    self.peak_scratch_payload_bytes,
                ),
            );
        }
        if !self.memory_tracking_complete {
            self.block(
                "memory_tracking_gap",
                Some("payload_bytes_requested"),
                "logical allocation and scratch coverage is not yet source-complete",
            );
        }
        if !self.operation_tracking_complete {
            self.block(
                "operation_tracking_gap",
                None,
                "operation and branch coverage is not yet source-complete",
            );
        }
        if !self.work_ownership_complete {
            let ownership_mode = self.arm.ownership_mode;
            self.block(
                "work_ownership_gap",
                None,
                format!(
                    "ownership mode {} does not prove exclusive solver work ownership",
                    ownership_mode
                ),
            );
        }
        let phases = VisitAccountingPhaseV1::ALL
            .iter()
            .copied()
            .map(|phase| VisitAccountingPhaseRecordV1 {
                phase,
                work: self.phases[phase.index()].clone(),
            })
            .collect();
        VisitAccountingV1 {
            schema: "crypto.f4-fp.visit-accounting/v1",
            scope: "solve_visit_call_only",
            binding: self.request.binding,
            arm: self.arm,
            solver_disposition: disposition,
            accounting_complete: self.blocker.is_none()
                && phase_sum_equals_total
                && memory_balanced
                && self.operation_tracking_complete
                && self.memory_tracking_complete
                && self.work_ownership_complete
                && self.checked_arithmetic,
            blocker: self.blocker,
            total: self.total,
            phases,
            memory: VisitAccountingMemoryV1 {
                pending_allocation_requests_at_finish: self.pending_allocation_requests,
                pending_payload_bytes_at_finish: self.pending_payload_bytes,
                live_payload_bytes_at_finish: self.live_payload_bytes,
                live_scratch_payload_bytes_at_finish: self.live_scratch_payload_bytes,
                peak_live_payload_bytes: self.peak_live_payload_bytes,
                peak_scratch_payload_bytes: self.peak_scratch_payload_bytes,
                allocator_overhead_included: false,
            },
            reconciliation: VisitAccountingReconciliationV1 {
                phase_sum_equals_total,
                memory_balanced,
                operation_tracking_complete: self.operation_tracking_complete,
                memory_tracking_complete: self.memory_tracking_complete,
                work_ownership_complete: self.work_ownership_complete,
                checked_arithmetic: self.checked_arithmetic,
            },
            whole_collector_accounting_required: true,
        }
    }
}

thread_local! {
    static VISIT_ACCOUNTING_ACTIVE: std::cell::RefCell<Option<VisitAccountingBuilder>> = const { std::cell::RefCell::new(None) };
}
static VISIT_ACCOUNTING_CHARGING_CALLS: AtomicUsize = AtomicUsize::new(0);

#[cfg(unix)]
fn visit_thread_cpu_ns() -> Option<u64> {
    let mut ts = libc::timespec {
        tv_sec: 0,
        tv_nsec: 0,
    };
    // SAFETY: `ts` points to writable storage and CLOCK_THREAD_CPUTIME_ID
    // does not retain the pointer.
    if unsafe { libc::clock_gettime(libc::CLOCK_THREAD_CPUTIME_ID, &mut ts) } != 0 {
        return None;
    }
    let seconds = u64::try_from(ts.tv_sec).ok()?;
    let nanos = u64::try_from(ts.tv_nsec).ok()?;
    seconds.checked_mul(1_000_000_000)?.checked_add(nanos)
}

#[cfg(not(unix))]
fn visit_thread_cpu_ns() -> Option<u64> {
    None
}

fn visit_accounting_active() -> bool {
    VISIT_ACCOUNTING_ACTIVE.with(|slot| slot.borrow().is_some())
}

fn visit_accounting_unsuspended_active() -> bool {
    VISIT_ACCOUNTING_ACTIVE.with(|slot| {
        slot.borrow()
            .as_ref()
            .is_some_and(|accounting| accounting.suspended_depth == 0)
    })
}

fn visit_accounting_merge_context_fault(
    token: VisitAccountingToken<'_>,
    accounting: &mut VisitAccountingBuilder,
) {
    if token.0.fault.load(AtomicOrdering::Acquire) == VISIT_ACCOUNTING_CONTEXT_FAULT_FOREIGN_THREAD
    {
        accounting.block(
            "foreign_thread_work",
            None,
            "borrowed accounting token was used outside its owning thread",
        );
    }
}

fn visit_account_with_token(
    token: VisitAccountingToken<'_>,
    run_when_blocked: bool,
    allow_suspended: bool,
    f: impl FnOnce(&mut VisitAccountingBuilder),
) -> VisitAccountingControl {
    if std::thread::current().id() != token.0.owner_thread {
        token.0.record_foreign_thread();
        return VisitAccountingControl::Stop;
    }
    VISIT_ACCOUNTING_ACTIVE.with(|slot| {
        let mut slot = slot.borrow_mut();
        let Some(accounting) = slot.as_mut() else {
            return VisitAccountingControl::Stop;
        };
        if accounting.token_identity != Some(token.id()) {
            accounting.block(
                "accounting_token_mismatch",
                None,
                "borrowed accounting token does not own the active ledger",
            );
            return VisitAccountingControl::Stop;
        }
        visit_accounting_merge_context_fault(token, accounting);
        if accounting.suspended_depth != 0 && !allow_suspended {
            accounting.block(
                "accounting_token_suspended",
                None,
                "solver-owned token was used while external work was suspended",
            );
            return VisitAccountingControl::Stop;
        }
        if accounting.blocker.is_some() && !run_when_blocked {
            return VisitAccountingControl::Stop;
        }
        f(accounting);
        if accounting.blocker.is_some() {
            VisitAccountingControl::Stop
        } else {
            VisitAccountingControl::Continue
        }
    })
}

impl<'a> VisitAccount<'a> {
    fn enabled(self) -> bool {
        matches!(self, Self::On(_))
    }

    fn control(self) -> VisitAccountingControl {
        match self {
            Self::Off => VisitAccountingControl::Continue,
            Self::On(token) => visit_account_with_token(token, false, false, |_| {}),
        }
    }

    fn charge(self, counter: VisitAccountingCounter, amount: u64) -> VisitAccountingControl {
        match self {
            Self::Off => VisitAccountingControl::Continue,
            Self::On(token) => visit_account_with_token(token, false, false, |accounting| {
                accounting.charge(counter, amount);
            }),
        }
    }

    fn charge_usize(self, counter: VisitAccountingCounter, value: usize) -> VisitAccountingControl {
        match u64::try_from(value) {
            Ok(value) => self.charge(counter, value),
            Err(_) => self.checked_arithmetic_block(
                "counter_overflow",
                Some(counter.name()),
                "usize observation does not fit u64",
            ),
        }
    }

    fn charge_product(
        self,
        counter: VisitAccountingCounter,
        left: usize,
        right: usize,
    ) -> VisitAccountingControl {
        match left.checked_mul(right).and_then(|n| u64::try_from(n).ok()) {
            Some(value) => self.charge(counter, value),
            None => self.checked_arithmetic_block(
                "counter_overflow",
                Some(counter.name()),
                format!("checked product {left} * {right} failed"),
            ),
        }
    }

    /// Admit the accounting side of a future positive-byte allocation. The
    /// caller performs the allocator operation, inspects actual capacity and
    /// then either activates or fails the returned reservation. Legacy calls
    /// and zero-byte/ZST shapes need no accounting guard.
    fn request_payload<T>(
        self,
        requested_capacity: usize,
        class: VisitPayloadClass,
    ) -> Result<Option<VisitPayloadReservation<'a, T>>, VisitAccountingControl> {
        let token = match self {
            Self::Off => return Ok(None),
            Self::On(token) => token,
        };
        if visit_account_with_token(token, false, false, |_| {}).stopped() {
            return Err(VisitAccountingControl::Stop);
        }
        if requested_capacity == 0 || std::mem::size_of::<T>() == 0 {
            return Ok(None);
        }

        let layout = match Layout::array::<T>(requested_capacity) {
            Ok(layout) => layout,
            Err(_) => {
                let _ = visit_account_with_token(token, false, false, |accounting| {
                    accounting.checked_arithmetic_block(
                        "counter_overflow",
                        Some("payload_bytes_requested"),
                        format!(
                            "Layout::array rejected capacity {requested_capacity} for {}",
                            std::any::type_name::<T>()
                        ),
                    );
                });
                return Err(VisitAccountingControl::Stop);
            }
        };
        let requested_bytes = match u64::try_from(layout.size()) {
            Ok(bytes) => bytes,
            Err(_) => {
                let _ = visit_account_with_token(token, false, false, |accounting| {
                    accounting.checked_arithmetic_block(
                        "counter_overflow",
                        Some("payload_bytes_requested"),
                        format!(
                            "requested layout of {} bytes does not fit u64",
                            layout.size()
                        ),
                    );
                });
                return Err(VisitAccountingControl::Stop);
            }
        };
        debug_assert_ne!(requested_bytes, 0);

        let mut admitted = false;
        let control = visit_account_with_token(token, false, false, |accounting| {
            admitted = accounting.request_payload(requested_bytes);
        });
        if control.stopped() || !admitted {
            return Err(VisitAccountingControl::Stop);
        }
        Ok(Some(VisitPayloadReservation {
            token,
            requested_capacity,
            requested_bytes,
            class,
            pending: true,
            _element: PhantomData,
            _not_send: PhantomData,
        }))
    }

    fn block(
        self,
        code: &'static str,
        counter: Option<&'static str>,
        detail: impl Into<String>,
    ) -> VisitAccountingControl {
        match self {
            Self::Off => VisitAccountingControl::Continue,
            Self::On(token) => visit_account_with_token(token, false, false, |accounting| {
                accounting.block(code, counter, detail);
            }),
        }
    }

    fn checked_arithmetic_block(
        self,
        code: &'static str,
        counter: Option<&'static str>,
        detail: impl Into<String>,
    ) -> VisitAccountingControl {
        match self {
            Self::Off => VisitAccountingControl::Continue,
            Self::On(token) => visit_account_with_token(token, false, false, |accounting| {
                accounting.checked_arithmetic_block(code, counter, detail);
            }),
        }
    }

    fn phase_scope(
        self,
        phase: VisitAccountingPhaseV1,
    ) -> (VisitAccountingTokenPhaseScope<'a>, VisitAccountingControl) {
        let mut previous = None;
        let control = match self {
            Self::Off => VisitAccountingControl::Continue,
            Self::On(token) => visit_account_with_token(token, false, false, |accounting| {
                previous = Some(accounting.current_phase);
                accounting.transition(phase);
            }),
        };
        (
            VisitAccountingTokenPhaseScope {
                token: match self {
                    Self::Off => None,
                    Self::On(token) => Some(token),
                },
                previous,
                _not_send: PhantomData,
            },
            control,
        )
    }

    fn pause_external(
        self,
    ) -> Result<VisitAccountingTokenExternalPause<'a>, VisitAccountingControl> {
        let mut active = false;
        let control = match self {
            Self::Off => VisitAccountingControl::Continue,
            Self::On(token) => visit_account_with_token(token, false, false, |accounting| {
                accounting.pause_external_work();
                active = true;
            }),
        };
        let guard = VisitAccountingTokenExternalPause {
            token: match self {
                Self::Off => None,
                Self::On(token) => Some(token),
            },
            active,
            _not_send: PhantomData,
        };
        if control.stopped() {
            drop(guard);
            Err(VisitAccountingControl::Stop)
        } else {
            Ok(guard)
        }
    }
}

impl VisitHelperAccount<'_> {
    fn control(self) -> VisitAccountingControl {
        match self {
            Self::LegacyTls => VisitAccountingControl::Continue,
            Self::Owned(token) => VisitAccount::On(token).control(),
        }
    }

    fn charge(self, counter: VisitAccountingCounter, amount: u64) -> VisitAccountingControl {
        match self {
            Self::LegacyTls => {
                visit_account_charge(counter, amount);
                VisitAccountingControl::Continue
            }
            Self::Owned(token) => VisitAccount::On(token).charge(counter, amount),
        }
    }

    fn charge_usize(self, counter: VisitAccountingCounter, value: usize) -> VisitAccountingControl {
        match self {
            Self::LegacyTls => {
                visit_account_charge_usize(counter, value);
                VisitAccountingControl::Continue
            }
            Self::Owned(token) => VisitAccount::On(token).charge_usize(counter, value),
        }
    }

    fn charge_product(
        self,
        counter: VisitAccountingCounter,
        left: usize,
        right: usize,
    ) -> VisitAccountingControl {
        match self {
            Self::LegacyTls => {
                visit_account_charge_product(counter, left, right);
                VisitAccountingControl::Continue
            }
            Self::Owned(token) => VisitAccount::On(token).charge_product(counter, left, right),
        }
    }

    fn checked_arithmetic_block(
        self,
        code: &'static str,
        counter: Option<&'static str>,
        detail: impl Into<String>,
    ) -> VisitAccountingControl {
        match self {
            Self::LegacyTls => {
                visit_account_checked_arithmetic_block(code, counter, detail);
                VisitAccountingControl::Continue
            }
            Self::Owned(token) => {
                VisitAccount::On(token).checked_arithmetic_block(code, counter, detail)
            }
        }
    }
}

/// Logical ownership class for one call-owned payload capacity. Scratch bytes
/// are a subset of total live payload and therefore contribute to both peaks.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum VisitPayloadClass {
    Persistent,
    Scratch,
}

/// An admitted allocation request which has not yet been paired with the
/// allocator's actual capacity. Forgetting this guard leaves pending state for
/// seal to reject; ordinary drop resolves it and records abandonment.
#[must_use = "payload reservations must be activated or failed explicitly"]
struct VisitPayloadReservation<'a, T> {
    token: VisitAccountingToken<'a>,
    requested_capacity: usize,
    requested_bytes: u64,
    class: VisitPayloadClass,
    pending: bool,
    _element: PhantomData<fn() -> T>,
    _not_send: PhantomData<Rc<()>>,
}

impl<'a, T> VisitPayloadReservation<'a, T> {
    /// Activate the request with the capacity inspected after allocator
    /// success. Excess capacity is valid and charged; only a shortfall is an
    /// allocator-contract failure.
    fn activate(
        mut self,
        actual_capacity: usize,
    ) -> Result<VisitPayloadLease<'a>, VisitAccountingControl> {
        if actual_capacity < self.requested_capacity {
            let mut resolved = false;
            let _ = visit_account_with_token(self.token, true, true, |accounting| {
                resolved = accounting.resolve_payload_request(self.requested_bytes);
                if resolved {
                    accounting.block(
                        "allocator_capacity_shortfall",
                        Some("payload_bytes_acquired"),
                        format!(
                            "allocator returned capacity {actual_capacity} below requested minimum {}",
                            self.requested_capacity
                        ),
                    );
                }
            });
            if resolved {
                self.pending = false;
            }
            return Err(VisitAccountingControl::Stop);
        }

        let layout = match Layout::array::<T>(actual_capacity) {
            Ok(layout) => layout,
            Err(_) => {
                let mut resolved = false;
                let _ = visit_account_with_token(self.token, true, true, |accounting| {
                    resolved = accounting.resolve_payload_request(self.requested_bytes);
                    if resolved {
                        accounting.checked_arithmetic_block(
                            "allocator_capacity_overflow",
                            Some("payload_bytes_acquired"),
                            format!(
                                "Layout::array rejected actual capacity {actual_capacity} for {}",
                                std::any::type_name::<T>()
                            ),
                        );
                    }
                });
                if resolved {
                    self.pending = false;
                }
                return Err(VisitAccountingControl::Stop);
            }
        };
        let acquired_bytes = match u64::try_from(layout.size()) {
            Ok(bytes) => bytes,
            Err(_) => {
                let mut resolved = false;
                let _ = visit_account_with_token(self.token, true, true, |accounting| {
                    resolved = accounting.resolve_payload_request(self.requested_bytes);
                    if resolved {
                        accounting.checked_arithmetic_block(
                            "allocator_capacity_overflow",
                            Some("payload_bytes_acquired"),
                            format!("actual layout of {} bytes does not fit u64", layout.size()),
                        );
                    }
                });
                if resolved {
                    self.pending = false;
                }
                return Err(VisitAccountingControl::Stop);
            }
        };
        debug_assert_ne!(acquired_bytes, 0);

        let mut resolved = false;
        let mut activated = false;
        let _ = visit_account_with_token(self.token, true, true, |accounting| {
            if accounting.suspended_depth != 0 {
                resolved = accounting.resolve_payload_request(self.requested_bytes);
                if resolved {
                    accounting.block(
                        "payload_activation_during_external_work",
                        Some("payload_bytes_acquired"),
                        "payload activation occurred while solver accounting was suspended",
                    );
                }
            } else {
                (resolved, activated) =
                    accounting.activate_payload(self.requested_bytes, acquired_bytes, self.class);
            }
        });
        if resolved {
            self.pending = false;
        }
        if !activated {
            return Err(VisitAccountingControl::Stop);
        }
        Ok(VisitPayloadLease {
            token: self.token,
            bytes: acquired_bytes,
            class: self.class,
            active: true,
            _not_send: PhantomData,
        })
    }

    /// Resolve an admitted request after deterministic or real allocator
    /// refusal. Requested work remains recorded; no bytes become live.
    fn allocation_failed(mut self, detail: impl Into<String>) -> VisitAccountingControl {
        let detail = detail.into();
        let mut resolved = false;
        let control = visit_account_with_token(self.token, true, true, |accounting| {
            resolved = accounting.resolve_payload_request(self.requested_bytes);
            if resolved {
                accounting.block("allocation_failed", Some("payload_bytes_acquired"), detail);
            }
        });
        if resolved {
            self.pending = false;
        }
        control
    }
}

impl<T> Drop for VisitPayloadReservation<'_, T> {
    fn drop(&mut self) {
        if !self.pending {
            return;
        }
        let mut resolved = false;
        let _ = visit_account_with_token(self.token, true, true, |accounting| {
            resolved = accounting.resolve_payload_request(self.requested_bytes);
            if resolved {
                accounting.block(
                    "allocation_request_abandoned",
                    Some("payload_bytes_requested"),
                    format!(
                        "reservation for {} requested payload bytes was dropped before activation",
                        self.requested_bytes
                    ),
                );
            }
        });
        if resolved {
            self.pending = false;
        }
    }
}

/// Active logical ownership of an allocator capacity. The type is neither
/// Send nor Sync; moving it transfers ownership without charging again.
#[must_use = "payload leases must remain live with their allocation"]
struct VisitPayloadLease<'a> {
    token: VisitAccountingToken<'a>,
    bytes: u64,
    class: VisitPayloadClass,
    active: bool,
    _not_send: PhantomData<Rc<()>>,
}

impl Drop for VisitPayloadLease<'_> {
    fn drop(&mut self) {
        if !self.active {
            return;
        }
        let _ = visit_account_with_token(self.token, true, true, |accounting| {
            let suspended = accounting.suspended_depth != 0;
            accounting.release_payload(self.bytes, self.class);
            if suspended {
                accounting.block(
                    "payload_release_during_external_work",
                    Some("payload_bytes_released"),
                    format!(
                        "released {} logical payload bytes while solver accounting was suspended",
                        self.bytes
                    ),
                );
            }
        });
        self.active = false;
    }
}

mod visit_tracked_vec {
    use super::*;

    /// A call-owned vector whose allocator capacity and logical payload lease
    /// cannot be separated. Field order is part of the accounting contract:
    /// the vector (and therefore its allocation) is dropped before the lease
    /// records the release. The representation lives in this child module so
    /// callers cannot reach the raw `Vec` and mutate capacity behind the
    /// ledger.
    struct VisitTrackedAllocation<'a, T> {
        inner: Vec<T>,
        _lease: Option<VisitPayloadLease<'a>>,
    }

    #[must_use = "tracked vectors must remain live with their payload lease"]
    pub(super) struct VisitTrackedVec<'a, T> {
        allocation: VisitTrackedAllocation<'a, T>,
        token: VisitAccountingToken<'a>,
        class: VisitPayloadClass,
        _not_send: PhantomData<Rc<()>>,
    }

    /// Owning iteration transfers the original allocation lease instead of
    /// releasing and reacquiring it. Field order keeps the backing allocation
    /// live until all remaining elements are dropped, then records release.
    #[must_use = "tracked iterators must remain live with their payload lease"]
    pub(super) struct VisitTrackedIntoIter<'a, T> {
        inner: std::vec::IntoIter<T>,
        _lease: Option<VisitPayloadLease<'a>>,
        _not_send: PhantomData<Rc<()>>,
    }

    impl<T> Iterator for VisitTrackedIntoIter<'_, T> {
        type Item = T;

        fn next(&mut self) -> Option<Self::Item> {
            self.inner.next()
        }

        fn size_hint(&self) -> (usize, Option<usize>) {
            self.inner.size_hint()
        }
    }

    impl<T> DoubleEndedIterator for VisitTrackedIntoIter<'_, T> {
        fn next_back(&mut self) -> Option<Self::Item> {
            self.inner.next_back()
        }
    }

    impl<T> ExactSizeIterator for VisitTrackedIntoIter<'_, T> {}

    impl<T> std::iter::FusedIterator for VisitTrackedIntoIter<'_, T> {}

    impl<'a, T> VisitTrackedVec<'a, T> {
        pub(super) fn try_with_capacity(
            token: VisitAccountingToken<'a>,
            requested_capacity: usize,
            class: VisitPayloadClass,
        ) -> Result<Self, VisitAccountingControl> {
            Self::try_with_capacity_inner(token, requested_capacity, class, |inner, capacity| {
                inner.try_reserve_exact(capacity).map_err(|_| ())
            })
        }

        fn try_with_capacity_inner(
            token: VisitAccountingToken<'a>,
            requested_capacity: usize,
            class: VisitPayloadClass,
            reserve: impl FnOnce(&mut Vec<T>, usize) -> Result<(), ()>,
        ) -> Result<Self, VisitAccountingControl> {
            let account = VisitAccount::On(token);
            // The reservation is declared first. If reserving or activation
            // unwinds, any later-created vector is destroyed before this
            // guard records an abandoned request.
            let reservation = account.request_payload::<T>(requested_capacity, class)?;
            let mut inner = Vec::new();
            let Some(reservation) = reservation else {
                // Zero-capacity and zero-sized-element vectors need neither
                // an allocator call nor a logical lease. `Vec::new()` already
                // has the correct zero/ZST capacity representation.
                return Ok(Self {
                    allocation: VisitTrackedAllocation {
                        inner,
                        _lease: None,
                    },
                    token,
                    class,
                    _not_send: PhantomData,
                });
            };
            if reserve(&mut inner, requested_capacity).is_err() {
                let _ = reservation.allocation_failed(format!(
                    "Vec::try_reserve_exact refused requested capacity {requested_capacity} for {}",
                    std::any::type_name::<T>()
                ));
                return Err(VisitAccountingControl::Stop);
            }
            let lease = Some(reservation.activate(inner.capacity())?);
            Ok(Self {
                allocation: VisitTrackedAllocation {
                    inner,
                    _lease: lease,
                },
                token,
                class,
                _not_send: PhantomData,
            })
        }

        #[cfg(test)]
        pub(super) fn try_with_capacity_using(
            token: VisitAccountingToken<'a>,
            requested_capacity: usize,
            class: VisitPayloadClass,
            reserve: fn(&mut Vec<T>, usize) -> Result<(), ()>,
        ) -> Result<Self, VisitAccountingControl> {
            Self::try_with_capacity_inner(token, requested_capacity, class, reserve)
        }

        pub(super) fn len(&self) -> usize {
            self.allocation.inner.len()
        }

        #[cfg(test)]
        pub(super) fn capacity(&self) -> usize {
            self.allocation.inner.capacity()
        }

        pub(super) fn is_empty(&self) -> bool {
            self.allocation.inner.is_empty()
        }

        pub(super) fn as_slice(&self) -> &[T] {
            self.allocation.inner.as_slice()
        }

        pub(super) fn as_mut_slice(&mut self) -> &mut [T] {
            self.allocation.inner.as_mut_slice()
        }

        pub(super) fn try_push(&mut self, value: T) -> Result<(), VisitAccountingControl> {
            if self.allocation.inner.len() == self.allocation.inner.capacity() {
                let len = self.allocation.inner.len();
                let _ = visit_account_with_token(self.token, true, false, |accounting| {
                    accounting.block(
                        "tracked_vector_capacity_exhausted",
                        Some("payload_bytes_requested"),
                        format!(
                            "tracked {} vector exhausted its admitted capacity at length {len}",
                            std::any::type_name::<T>()
                        ),
                    );
                });
                return Err(VisitAccountingControl::Stop);
            }
            self.allocation.inner.push(value);
            Ok(())
        }

        #[cfg(test)]
        pub(super) fn push_within_capacity(&mut self, value: T) -> Result<(), T> {
            if self.allocation.inner.len() == self.allocation.inner.capacity() {
                return Err(value);
            }
            self.allocation.inner.push(value);
            Ok(())
        }

        /// Replace rather than grow the allocation in place. The replacement
        /// lease activates while the old lease remains live, so the measured
        /// peak includes the exact old/new capacity overlap. Request,
        /// allocation, or activation failure leaves `self` untouched; a stop
        /// observed while releasing the old lease occurs after replacement
        /// commits and therefore leaves `self` holding the replacement.
        #[allow(dead_code)]
        pub(super) fn try_grow_replacement(
            &mut self,
            minimum_capacity: usize,
        ) -> Result<(), VisitAccountingControl> {
            self.try_grow_replacement_inner(minimum_capacity, |inner, capacity| {
                inner.try_reserve_exact(capacity).map_err(|_| ())
            })
        }

        fn try_grow_replacement_inner(
            &mut self,
            minimum_capacity: usize,
            reserve: impl FnOnce(&mut Vec<T>, usize) -> Result<(), ()>,
        ) -> Result<(), VisitAccountingControl> {
            if VisitAccount::On(self.token).control().stopped() {
                return Err(VisitAccountingControl::Stop);
            }
            if minimum_capacity <= self.allocation.inner.capacity() {
                return Ok(());
            }
            let mut replacement =
                Self::try_with_capacity_inner(self.token, minimum_capacity, self.class, reserve)?;
            debug_assert!(replacement.allocation.inner.capacity() >= self.allocation.inner.len());
            replacement
                .allocation
                .inner
                .append(&mut self.allocation.inner);
            std::mem::swap(&mut self.allocation, &mut replacement.allocation);
            // `replacement` now owns the old, empty Vec and its old lease. Its
            // declaration-ordered fields deallocate first and release second.
            drop(replacement);
            match VisitAccount::On(self.token).control() {
                VisitAccountingControl::Continue => Ok(()),
                VisitAccountingControl::Stop => Err(VisitAccountingControl::Stop),
            }
        }

        pub(super) fn into_iter(self) -> VisitTrackedIntoIter<'a, T> {
            let VisitTrackedVec {
                allocation: VisitTrackedAllocation { inner, _lease },
                token: _,
                class: _,
                _not_send: _,
            } = self;
            VisitTrackedIntoIter {
                inner: inner.into_iter(),
                _lease,
                _not_send: PhantomData,
            }
        }

        #[cfg(test)]
        pub(super) fn try_grow_replacement_using(
            &mut self,
            minimum_capacity: usize,
            reserve: fn(&mut Vec<T>, usize) -> Result<(), ()>,
        ) -> Result<(), VisitAccountingControl> {
            self.try_grow_replacement_inner(minimum_capacity, reserve)
        }
    }

    impl<'a, T: Clone> VisitTrackedVec<'a, T> {
        pub(super) fn try_with_len(
            token: VisitAccountingToken<'a>,
            len: usize,
            value: T,
            class: VisitPayloadClass,
        ) -> Result<Self, VisitAccountingControl> {
            let mut tracked = Self::try_with_capacity(token, len, class)?;
            // Capacity was admitted and activated above, so resize cannot grow
            // the allocation. A panicking clone drops the Vec before its lease.
            tracked.allocation.inner.resize(len, value);
            Ok(tracked)
        }
    }

    impl super::super::glv_invariant_base::RootOutput<F4Stop> for VisitTrackedVec<'_, u64> {
        fn try_push_root(&mut self, root: u64) -> Result<(), F4Stop> {
            self.try_push(root).map_err(|_| F4Stop::Accounting)
        }

        fn try_store_only_root(&mut self, root: u64) -> Result<(), F4Stop> {
            debug_assert!(self.is_empty());
            self.try_push(root).map_err(|_| F4Stop::Accounting)
        }

        fn sort_unstable_dedup(&mut self) {
            self.allocation.inner.sort_unstable();
            self.allocation.inner.dedup();
        }
    }
}

use visit_tracked_vec::{VisitTrackedIntoIter, VisitTrackedVec};

/// Dense root coefficients with the legacy and admitted storage policies kept
/// explicit. Keeping this owner in the caller's root-selection arm preserves
/// the original allocation lifetime through filtering and diagnostics.
enum VisitRootCoefficients<'a> {
    Plain(Vec<u64>),
    Tracked(VisitTrackedVec<'a, u64>),
}

impl<'a> VisitRootCoefficients<'a> {
    fn try_from_sparse(
        polynomial: &Poly,
        var: usize,
        account: VisitAccount<'a>,
    ) -> Result<Self, F4Stop> {
        let degree = polynomial
            .iter()
            .map(|(exponents, _)| exponents[var])
            .max()
            .unwrap_or(0) as usize;
        match account {
            VisitAccount::Off => {
                let mut coefficients = vec![0; degree + 1];
                for (exponents, coefficient) in polynomial {
                    coefficients[exponents[var] as usize] = *coefficient;
                }
                Ok(Self::Plain(coefficients))
            }
            VisitAccount::On(token) => {
                let mut coefficients =
                    VisitTrackedVec::try_with_len(token, degree + 1, 0, VisitPayloadClass::Scratch)
                        .map_err(|_| F4Stop::Accounting)?;
                for (exponents, coefficient) in polynomial {
                    coefficients.as_mut_slice()[exponents[var] as usize] = *coefficient;
                }
                Ok(Self::Tracked(coefficients))
            }
        }
    }

    fn as_slice(&self) -> &[u64] {
        match self {
            Self::Plain(coefficients) => coefficients,
            Self::Tracked(coefficients) => coefficients.as_slice(),
        }
    }
}

/// Root values retain the allocation policy chosen at their point of origin.
/// In particular, a tracked kernel result is never adopted after allocation,
/// and every tracked owner keeps its own lease across the boundaries it spans.
enum VisitRootValues<'a> {
    Plain(Vec<u64>),
    Tracked(VisitTrackedVec<'a, u64>),
}

impl<'a> VisitRootValues<'a> {
    fn len(&self) -> usize {
        match self {
            Self::Plain(roots) => roots.len(),
            Self::Tracked(roots) => roots.len(),
        }
    }

    fn is_empty(&self) -> bool {
        match self {
            Self::Plain(roots) => roots.is_empty(),
            Self::Tracked(roots) => roots.is_empty(),
        }
    }

    #[cfg(test)]
    fn as_slice(&self) -> &[u64] {
        match self {
            Self::Plain(roots) => roots.as_slice(),
            Self::Tracked(roots) => roots.as_slice(),
        }
    }

    fn try_push(&mut self, root: u64) -> Result<(), F4Stop> {
        match self {
            Self::Plain(roots) => {
                roots.push(root);
                Ok(())
            }
            Self::Tracked(roots) => roots.try_push(root).map_err(|_| F4Stop::Accounting),
        }
    }

    fn into_iter(self) -> VisitRootIntoIter<'a> {
        match self {
            Self::Plain(roots) => VisitRootIntoIter::Plain(roots.into_iter()),
            Self::Tracked(roots) => VisitRootIntoIter::Tracked(roots.into_iter()),
        }
    }
}

/// Branch iteration retains a tracked root allocation until the iterator is
/// dropped, including early returns with unconsumed roots. The enum also
/// removes the former untracked `Box<dyn Iterator>` allocation.
enum VisitRootIntoIter<'a> {
    Plain(std::vec::IntoIter<u64>),
    Tracked(VisitTrackedIntoIter<'a, u64>),
    FullField(std::ops::Range<u64>),
}

impl Iterator for VisitRootIntoIter<'_> {
    type Item = u64;

    fn next(&mut self) -> Option<Self::Item> {
        match self {
            Self::Plain(values) => values.next(),
            Self::Tracked(values) => values.next(),
            Self::FullField(values) => values.next(),
        }
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        match self {
            Self::Plain(values) => values.size_hint(),
            Self::Tracked(values) => values.size_hint(),
            Self::FullField(values) => values.size_hint(),
        }
    }
}

fn retain_shorter_root_values<'a>(
    best: &mut Option<(usize, VisitRootValues<'a>)>,
    var: usize,
    roots: VisitRootValues<'a>,
) {
    if best.as_ref().is_none_or(|(_, old)| roots.len() < old.len()) {
        *best = Some((var, roots));
    }
}

fn domain_filter_root_values<'a>(
    rational: VisitRootValues<'a>,
    index: &FxMap<u64, usize>,
    account: VisitAccount<'a>,
) -> Result<VisitRootValues<'a>, F4Stop> {
    match account {
        VisitAccount::Off => {
            let mut hits: Vec<(usize, u64)> = rational
                .into_iter()
                .filter_map(|root| index.get(&root).map(|&position| (position, root)))
                .collect();
            hits.sort_unstable_by_key(|&(position, _)| position);
            Ok(VisitRootValues::Plain(
                hits.into_iter().map(|(_, root)| root).collect(),
            ))
        }
        VisitAccount::On(token) => {
            let rational_len = rational.len();
            let mut hits =
                VisitTrackedVec::try_with_capacity(token, rational_len, VisitPayloadClass::Scratch)
                    .map_err(|_| F4Stop::Accounting)?;
            let mut rational = rational.into_iter();
            for root in rational.by_ref() {
                if let Some(&position) = index.get(&root) {
                    hits.try_push((position, root))
                        .map_err(|_| F4Stop::Accounting)?;
                }
            }
            // The rational-result allocation is no longer needed. Release it
            // before constructing the ordered persistent result, matching the
            // original collect boundaries while retaining the hits overlap.
            drop(rational);
            hits.as_mut_slice()
                .sort_unstable_by_key(|&(position, _)| position);
            let mut ordered = VisitTrackedVec::try_with_capacity(
                token,
                hits.len(),
                VisitPayloadClass::Persistent,
            )
            .map_err(|_| F4Stop::Accounting)?;
            for &(_, root) in hits.as_slice() {
                ordered.try_push(root).map_err(|_| F4Stop::Accounting)?;
            }
            drop(hits);
            Ok(VisitRootValues::Tracked(ordered))
        }
    }
}

struct VisitAccountingTokenPhaseScope<'a> {
    token: Option<VisitAccountingToken<'a>>,
    previous: Option<VisitAccountingPhaseV1>,
    _not_send: PhantomData<Rc<()>>,
}

impl Drop for VisitAccountingTokenPhaseScope<'_> {
    fn drop(&mut self) {
        if let (Some(token), Some(previous)) = (self.token, self.previous.take()) {
            let _ = visit_account_with_token(token, true, false, |accounting| {
                accounting.transition(previous);
            });
        }
    }
}

struct VisitAccountingTokenExternalPause<'a> {
    token: Option<VisitAccountingToken<'a>>,
    active: bool,
    _not_send: PhantomData<Rc<()>>,
}

impl Drop for VisitAccountingTokenExternalPause<'_> {
    fn drop(&mut self) {
        if self.active {
            if let Some(token) = self.token {
                let _ = visit_account_with_token(token, true, true, |accounting| {
                    accounting.resume_external_work();
                });
            }
        }
    }
}

#[inline]
fn visit_account_with(f: impl FnOnce(&mut VisitAccountingBuilder)) {
    if VISIT_ACCOUNTING_CHARGING_CALLS.load(AtomicOrdering::Relaxed) == 0 {
        return;
    }
    VISIT_ACCOUNTING_ACTIVE.with(|slot| {
        if let Some(accounting) = slot.borrow_mut().as_mut() {
            if accounting.suspended_depth == 0 {
                f(accounting);
            }
        }
    });
}

#[inline]
fn visit_account_charge(counter: VisitAccountingCounter, amount: u64) {
    visit_account_with(|accounting| accounting.charge(counter, amount));
}

#[inline]
fn visit_account_uncharge(counter: VisitAccountingCounter, amount: u64) {
    visit_account_with(|accounting| accounting.uncharge(counter, amount));
}

fn visit_account_block(
    code: &'static str,
    counter: Option<&'static str>,
    detail: impl Into<String>,
) {
    visit_account_with(|accounting| accounting.block(code, counter, detail));
}

fn visit_account_checked_arithmetic_block(
    code: &'static str,
    counter: Option<&'static str>,
    detail: impl Into<String>,
) {
    visit_account_with(|accounting| {
        accounting.checked_arithmetic_block(code, counter, detail);
    });
}

struct VisitAccountingSession<'a> {
    active: bool,
    context: &'a VisitAccountingContext,
    _not_send: PhantomData<Rc<()>>,
}

impl<'a> VisitAccountingSession<'a> {
    #[allow(clippy::result_large_err)]
    fn begin(
        mut builder: VisitAccountingBuilder,
        context: &'a VisitAccountingContext,
    ) -> Result<Self, VisitAccountingBuilder> {
        let token = VisitAccountingToken(context);
        builder.bind_token(token);
        if std::thread::current().id() != token.0.owner_thread {
            token.0.record_foreign_thread();
            visit_accounting_merge_context_fault(token, &mut builder);
            return Err(builder);
        }
        VISIT_ACCOUNTING_ACTIVE.with(|slot| {
            let mut slot = slot.borrow_mut();
            if slot.is_some() {
                Err(builder)
            } else {
                *slot = Some(builder);
                VISIT_ACCOUNTING_CHARGING_CALLS.fetch_add(1, AtomicOrdering::Relaxed);
                Ok(Self {
                    active: true,
                    context,
                    _not_send: PhantomData,
                })
            }
        })
    }

    /// Borrow the per-call token from the live session.  This brands every
    /// production token use with the session lease: Rust will not allow the
    /// session to be sealed while a token-derived account or guard is live.
    fn token<'session>(&'session self) -> VisitAccountingToken<'session> {
        VisitAccountingToken(self.context)
    }

    fn finish(mut self, disposition: VisitDispositionV1) -> VisitAccountingV1 {
        self.active = false;
        let mut builder = VISIT_ACCOUNTING_ACTIVE.with(|slot| {
            slot.borrow_mut()
                .take()
                .expect("accounted visitor session must still own its meter")
        });
        visit_accounting_merge_context_fault(VisitAccountingToken(self.context), &mut builder);
        let unbalanced_suspension = builder.suspended_depth != 0;
        if unbalanced_suspension {
            builder.block(
                "unbalanced_external_work_suspension",
                None,
                "accounting session reached seal while external work remained suspended",
            );
            // The excluded interval has no valid endpoint.  Resume only the
            // local clock state so sealing does not charge arbitrary external
            // work; the global charging count was already decremented by the
            // first pause and therefore must not be decremented again below.
            builder.suspended_depth = 0;
            builder.last_wall = Instant::now();
            builder.last_cpu_ns = visit_thread_cpu_ns();
        } else {
            VISIT_ACCOUNTING_CHARGING_CALLS.fetch_sub(1, AtomicOrdering::Relaxed);
        }
        builder.seal(disposition)
    }
}

impl Drop for VisitAccountingSession<'_> {
    fn drop(&mut self) {
        if self.active {
            let builder = VISIT_ACCOUNTING_ACTIVE.with(|slot| slot.borrow_mut().take());
            if builder.is_some_and(|accounting| accounting.suspended_depth == 0) {
                VISIT_ACCOUNTING_CHARGING_CALLS.fetch_sub(1, AtomicOrdering::Relaxed);
            }
        }
    }
}

const VISIT_ACCOUNTING_FORBIDDEN_ENV: [&str; 48] = [
    "F4_DEBUG",
    "F4_FP_ACC_POOL",
    "F4_FP_BARRETT_SKIP",
    "F4_FP_BRANCH",
    "F4_FP_DEFERRED_CHUNK",
    "F4_FP_DEFERRED_PAR",
    "F4_FP_FL",
    "F4_FP_FL_BLOCKED",
    "F4_FP_FL_MIN_COLS",
    "F4_FP_FREEZE",
    "F4_FP_GEMM",
    "F4_FP_GM",
    "F4_FP_WIDE_DEFERRED",
    "F4_FP_LAZY_AVX2",
    "F4_FP_LAZY_POLY",
    "F4_FP_LAZY_AVX512",
    "F4_FP_LAZY_SIMD",
    "F4_FP_LINEAR_INTERREDUCE",
    "F4_FP_LINEAR_ROOTS",
    "F4_FP_MEM",
    "F4_FP_MEM_A",
    "F4_FP_MEM_B",
    "F4_FP_MEM_C",
    "F4_FP_MEM_OLD",
    "F4_FP_MEM_STATS",
    "F4_FP_MONO_HINT",
    "F4_FP_NARROW",
    "F4_FP_NARROW_ACC",
    "F4_FP_NORMALIZE_AFTER",
    "F4_FP_PACKED",
    "F4_FP_PAIR_BLOCK",
    "F4_FP_PAIR_TILE",
    "F4_FP_PAR_FL_INBLOCK",
    "F4_FP_PAR_FL_MODE",
    "F4_FP_PAR_FL_TILES",
    "F4_FP_PAR_FL_WORK",
    "F4_FP_PAR_OLD",
    "F4_FP_PAR_PROF",
    "F4_FP_PAR_SYM_FRONTIER",
    "F4_FP_PAR_SYM_SEEDS",
    "F4_FP_SPARSE_BPRIME",
    "F4_FP_SPARSE_BP_DEN",
    "F4_FP_SPARSE_BP_NUM",
    "F4_FP_SPARSE_DEF_DEN",
    "F4_FP_SPARSE_DEF_NUM",
    "F4_FP_SYMBOLIC_PAR",
    "F4_FP_THREAD_OPS",
    "F4_STAIR",
];

fn visit_accounting_binding_error(binding: &VisitAccountingBindingV1) -> Option<String> {
    for (name, value) in [
        ("attempt_id", binding.attempt_id.as_str()),
        ("protocol_id", binding.protocol_id.as_str()),
        ("case_id", binding.case_id.as_str()),
        ("arm_id", binding.arm_id.as_str()),
    ] {
        if value.is_empty() || value.len() > 256 || value.chars().any(char::is_control) {
            return Some(format!(
                "{name} must contain 1..=256 non-control characters"
            ));
        }
    }
    for (name, value) in [
        ("case_sha256", binding.case_sha256.as_str()),
        ("system_sha256", binding.system_sha256.as_str()),
        ("f4_source_sha256", binding.f4_source_sha256.as_str()),
        ("executable_sha256", binding.executable_sha256.as_str()),
    ] {
        if value.len() != 64
            || !value
                .bytes()
                .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
        {
            return Some(format!("{name} must be 64 lowercase hexadecimal bytes"));
        }
    }
    None
}

fn visit_accounting_basic_configuration_error(
    p: u64,
    opts: &F4Options,
    trace_pool: bool,
) -> Option<String> {
    if progress_observer_active() {
        return Some("progress observation is outside VisitAccountingV1".into());
    }
    if rayon::current_num_threads() != 1 {
        return Some("accounted visitor requires a one-thread Rayon pool".into());
    }
    if rayon::current_thread_index().is_none() {
        return Some("accounted visitor must run inside the owning one-thread Rayon worker".into());
    }
    if opts.order != Ordering::Grevlex {
        return Some("accounted visitor supports only grevlex ordering".into());
    }
    if p <= 1 << 16 {
        return Some(
            "accounted visitor reducer ownership supports only wide fields (p > 2^16)".into(),
        );
    }
    if trace_pool {
        return Some("trace reuse is outside VisitAccountingV1".into());
    }
    if opts.sibling_batch {
        return Some("sibling batching is outside VisitAccountingV1".into());
    }
    if opts.checkpoint.is_some()
        || opts.checkpoint_stop_after.is_some()
        || opts.checkpoint_in_step.is_some()
        || opts.checkpoint_stop_in_rref.is_some()
    {
        return Some("checkpoint paths are outside VisitAccountingV1".into());
    }
    if opts.weights.is_some() {
        return Some("weighted block reduction is outside VisitAccountingV1".into());
    }
    if opts.stop_hilbert.is_some() || opts.hilbert_expect.is_some() {
        return Some("Hilbert stopping is outside VisitAccountingV1".into());
    }
    if opts.stop_staircase.is_some() {
        return Some("staircase stopping is outside VisitAccountingV1".into());
    }
    if opts.max_pairs_per_step.is_some() {
        return Some("pair batching is outside the normal VisitAccountingV1 strategy".into());
    }
    if opts.capture_run_log {
        return Some("run-log diagnostics are outside VisitAccountingV1".into());
    }
    if opts.record_hilbert_diagnostics {
        return Some("post-hoc Hilbert diagnostics are outside VisitAccountingV1".into());
    }
    let present: Vec<&str> = VISIT_ACCOUNTING_FORBIDDEN_ENV
        .iter()
        .copied()
        .filter(|name| std::env::var_os(name).is_some())
        .collect();
    if !present.is_empty() {
        return Some(format!(
            "accounted visitor requires the frozen F4 environment to be absent; present: {}",
            present.join(",")
        ));
    }
    if opts.deadline.is_some_and(|deadline| {
        u64::try_from(
            deadline
                .saturating_duration_since(Instant::now())
                .as_nanos(),
        )
        .is_err()
    }) {
        return Some("deadline remainder does not fit VisitAccountingV1 nanoseconds".into());
    }
    None
}

fn visit_accounting_resolved_configuration_error() -> Option<String> {
    // Bind the effective values too: an earlier call in this process may have
    // initialized a OnceLock while an environment override was present.
    if arithmetic_mode() != 2
        || !packed_enabled()
        || !symbolic_parallel()
        || !gebauer_moeller()
        || !fl_enabled()
        || !fl_blocked_pairs()
        || !linear_interreduce_enabled()
        || !branch_enabled()
        || !freeze_enabled()
        || par_old()
        || par_prof()
        || mem_stats()
        || !(0..3).all(mem_site_resolved)
        || !acc_pool_resolved()
        || !mono_hint_resolved()
        || !lazy_poly_resolved()
        || !deferred_parallel()
        || stair_scan()
        || thread_ops_mode()
        || !visit_accounting_cached_profile_is_default(
            fl_mode_tiles(0),
            fl_min_cols(),
            narrow_acc_enabled(),
        )
    {
        return Some("resolved F4 implementation profile is not the frozen default".into());
    }
    None
}

fn visit_accounting_cached_profile_is_default(
    fl_tiles: bool,
    fl_min_columns: usize,
    narrow_accumulators: bool,
) -> bool {
    !fl_tiles && fl_min_columns == FL_MIN_COLS && narrow_accumulators
}

fn visit_account_charge_usize(counter: VisitAccountingCounter, value: usize) {
    match u64::try_from(value) {
        Ok(value) => visit_account_charge(counter, value),
        Err(_) => visit_account_checked_arithmetic_block(
            "counter_overflow",
            Some(counter.name()),
            "usize observation does not fit u64",
        ),
    }
}

fn visit_account_charge_product(counter: VisitAccountingCounter, left: usize, right: usize) {
    match left.checked_mul(right).and_then(|n| u64::try_from(n).ok()) {
        Some(value) => visit_account_charge(counter, value),
        None => visit_account_checked_arithmetic_block(
            "counter_overflow",
            Some(counter.name()),
            format!("checked product {left} * {right} failed"),
        ),
    }
}

/// Opt-in, exclusive wall-time phases of one recursive visitor call.
///
/// The four phase buckets partition `total_ns`. They measure elapsed time,
/// not CPU time or a complete arithmetic-operation count. In particular,
/// [`VisitReport::field_ops`] and the root multiplication counters remain
/// their existing partial diagnostics. A trace sink runs in
/// `traversal_other_ns`; `callback_ns` is only the solution visitor.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize)]
pub struct VisitTimings {
    /// Elapsed time from entry into the shared visitor implementation through
    /// traversal and stop classification. Caller setup, final state destruction,
    /// and serialization of the returned report are outside this interval.
    pub total_ns: u64,
    /// The selected native-call path: plain F4, recorded F4, or trace-pool
    /// dispatch including profile/statistics bookkeeping and its
    /// learning/replay/certification work. This is not just row elimination.
    pub native_f4_ns: u64,
    /// Recognized-univariate processing: coefficient preparation, finite-domain
    /// scanning or root factoring/filtering, and the batched path's univariate
    /// gcd/root recovery. General specialization remains traversal work.
    pub root_recovery_ns: u64,
    /// Time inside solution-visitor callbacks, including a callback that asks
    /// to stop. The caller can separately subdivide this bucket.
    pub callback_ns: u64,
    /// Remaining elapsed work: validation, traversal, specialization, candidate
    /// checks, trace-sink callbacks, and timing/dispatch overhead.
    pub traversal_other_ns: u64,
}

/// Observations from the opt-in streaming/domain solver. These are stage
/// diagnostics, not complete operation accounting or a performance claim.
#[derive(Clone, Debug, Default, serde::Serialize)]
pub struct VisitReport {
    /// Every solution in the requested Cartesian domain has been visited.
    pub complete: bool,
    /// The visitor requested termination after an equation-checked witness.
    pub stopped_early: bool,
    pub timed_out: bool,
    /// Native allocation admission stopped traversal before another branch or
    /// callback. Such a traversal is incomplete even with zero visited roots.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub resource_limit: Option<F4ResourceLimit>,
    /// The fallible trace sink rejected an event; no later callback ran.
    pub trace_stopped: bool,
    /// At most 512 UTF-8 bytes of the first sink error.
    pub trace_error: Option<String>,
    pub solutions_visited: usize,
    pub candidates_rejected: usize,
    pub solving_degree: u32,
    /// Measured degree-fall observables, folded over the F4 runs of the
    /// traversal (first fall = min, last fall = max, observed degree of
    /// regularity = max). Diagnostic; `None` unless a run recorded them
    /// (`F4Options::record_degree_falls`). Omitted from serialised reports when
    /// `None`, so transcripts written without the opt-in are unchanged.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub first_fall_degree: Option<u32>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub last_fall_degree: Option<u32>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub degree_of_regularity_observed: Option<u32>,
    /// Post-hoc Hilbert diagnostics folded over recorded F4 calls: min first
    /// deviation, max last deviation and max staircase extinction degree.
    /// These describe computed leading ideals, not formal system invariants.
    pub first_hilbert_deviation_degree: Option<u32>,
    pub last_hilbert_deviation_degree: Option<u32>,
    pub staircase_extinction_degree: Option<u32>,
    pub max_rows: usize,
    pub max_cols: usize,
    pub f4_runs: usize,
    pub field_ops: u64,
    pub domain_evaluations: u64,
    pub factored_univariates: usize,
    /// Counted coefficient multiplications in the reused root finder only.
    pub root_field_multiplications: u64,
    pub full_field_branches: u64,
    /// Finite-domain univariates whose roots came from the Frobenius root
    /// finder and the domain index ([`DomainRootMode`]); zero, and omitted
    /// from serialised reports, under the default scan.
    #[serde(skip_serializing_if = "is_zero_usize")]
    pub domain_frobenius_univariates: usize,
    /// Counted multiplications of those extractions.
    #[serde(skip_serializing_if = "is_zero_u64")]
    pub domain_root_field_multiplications: u64,
    /// Entries inserted into the per-traversal domain indexes.
    #[serde(skip_serializing_if = "is_zero_u64")]
    pub domain_index_entries: u64,
    /// Multiplications of the domain scan (exact: [`domain_scan_cost`] for
    /// each element evaluated), so that the two [`DomainRootMode`]s can be
    /// compared in one unit.  In-process only: never serialised, so existing
    /// transcripts are unchanged.
    #[serde(skip_serializing)]
    pub domain_scan_field_multiplications: u64,
    /// Branching nodes whose children were extracted in one batch
    /// ([`F4Options::sibling_batch`]); zero and omitted by default.
    #[serde(skip_serializing_if = "is_zero_usize")]
    pub batched_nodes: usize,
    /// Children specialised and solved by the batched path.
    #[serde(skip_serializing_if = "is_zero_usize")]
    pub batched_children: usize,
    /// Child systems with no univariate, handed back to the F4 path.
    #[serde(skip_serializing_if = "is_zero_usize")]
    pub batched_fallbacks: usize,
    /// Counted multiplications of the batched path: Horner specialisation,
    /// univariate gcds, square roots, root finding and substitution.
    #[serde(skip_serializing_if = "is_zero_u64")]
    pub batched_field_multiplications: u64,
    /// Wall-time accounting, only when [`F4Options::with_visit_timing`] enabled
    /// it. Omitted when disabled, preserving existing serialized reports.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub timings: Option<VisitTimings>,
    /// Fail-closed, call-owned accounting emitted only by the explicit v1
    /// accounted entry points.  Legacy callers keep their serialized shape.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub accounting_v1: Option<Box<VisitAccountingV1>>,
}

// Interior-mutability keeps the clock independent of VisitState's mutable
// traversal borrow. Scope guards close phases even on early return; none
// spans recursive traversal or another measured phase.
struct VisitClock {
    started: Instant,
    native_f4_ns: std::cell::Cell<u64>,
    root_recovery_ns: std::cell::Cell<u64>,
    callback_ns: std::cell::Cell<u64>,
}

impl VisitClock {
    fn new() -> Self {
        Self {
            started: Instant::now(),
            native_f4_ns: std::cell::Cell::new(0),
            root_recovery_ns: std::cell::Cell::new(0),
            callback_ns: std::cell::Cell::new(0),
        }
    }

    fn finish(&self) -> VisitTimings {
        let total_ns = visit_elapsed_ns(self.started);
        let native_f4_ns = self.native_f4_ns.get();
        let root_recovery_ns = self.root_recovery_ns.get();
        let callback_ns = self.callback_ns.get();
        let accounted = native_f4_ns
            .saturating_add(root_recovery_ns)
            .saturating_add(callback_ns);
        debug_assert!(
            accounted <= total_ns,
            "visitor wall phases must not overlap"
        );
        VisitTimings {
            total_ns,
            native_f4_ns,
            root_recovery_ns,
            callback_ns,
            traversal_other_ns: total_ns.saturating_sub(accounted),
        }
    }
}

fn visit_elapsed_ns(started: Instant) -> u64 {
    u64::try_from(started.elapsed().as_nanos()).unwrap_or(u64::MAX)
}

enum VisitPhase {
    NativeF4,
    RootRecovery,
    Callback,
}

struct VisitPhaseScope<'a> {
    started: Instant,
    elapsed: &'a std::cell::Cell<u64>,
}

impl Drop for VisitPhaseScope<'_> {
    fn drop(&mut self) {
        self.elapsed.set(
            self.elapsed
                .get()
                .saturating_add(visit_elapsed_ns(self.started)),
        );
    }
}

fn visit_phase_scope(clock: Option<&VisitClock>, phase: VisitPhase) -> Option<VisitPhaseScope<'_>> {
    clock.map(|clock| VisitPhaseScope {
        started: Instant::now(),
        elapsed: match phase {
            VisitPhase::NativeF4 => &clock.native_f4_ns,
            VisitPhase::RootRecovery => &clock.root_recovery_ns,
            VisitPhase::Callback => &clock.callback_ns,
        },
    })
}

fn is_zero_u64(v: &u64) -> bool {
    *v == 0
}

fn is_zero_usize(v: &usize) -> bool {
    *v == 0
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum VisitEnd {
    Complete,
    Stopped,
    TimedOut,
    TraceStopped,
    ResourceLimited,
    AccountingStopped,
}

/// Borrowed events for one depth-first traversal. `assignments` contains only
/// fixed original variables; `active_variables` maps local exponent positions
/// to original variables. Node IDs are monotonically assigned within the call.
/// Native traces retain useful rows, not zero rows or private pivots. They are
/// materialized per F4 call, so sink limits do not bound native matrix memory.
#[derive(Debug, serde::Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum VisitEvent<'a> {
    System {
        node_id: usize,
        parent_id: Option<usize>,
        active_variables: &'a [usize],
        assignments: &'a [(usize, u64)],
        polynomials: &'a [Poly],
    },
    NativeResult {
        node_id: usize,
        report: &'a F4Report,
        trace: &'a F4Trace,
        /// Actual generating set used for branch selection and specialization.
        /// Includes missing incoming generators; the raw native report above
        /// remains unchanged and may describe a truncated relaxed system.
        generating_set: &'a [Poly],
    },
    Branch {
        node_id: usize,
        original_variable: usize,
        value: u64,
        source: &'static str,
    },
    Candidate {
        node_id: usize,
        assignment: &'a [u64],
        residual_satisfied: bool,
        original_satisfied: Option<bool>,
    },
}

struct VisitState<'a, 'account, F, S> {
    original: &'a [Poly],
    domains: &'a [Option<Vec<u64>>],
    p: u64,
    opts: &'a F4Options,
    account: VisitAccount<'account>,
    assignment: Vec<u64>,
    visitor: F,
    sink: Option<S>,
    pool: Option<&'a mut TracePool>,
    next_node: usize,
    report: VisitReport,
    timing: Option<&'a VisitClock>,
    /// Lazily built value → position index of each original variable's
    /// finite domain, shared by every node of the traversal.
    domain_index: Vec<Option<FxMap<u64, usize>>>,
}

impl<F, S> VisitState<'_, '_, F, S>
where
    F: FnMut(&[u64]) -> bool,
    S: FnMut(VisitEvent<'_>) -> Result<(), String>,
{
    fn emit(&mut self, event: VisitEvent<'_>) -> Result<(), VisitEnd> {
        if self.report.trace_stopped {
            return Err(VisitEnd::TraceStopped);
        }
        if let Some(sink) = &mut self.sink {
            let (account_phase, control) = self
                .account
                .phase_scope(VisitAccountingPhaseV1::TraceDelivery);
            if control.stopped()
                || self
                    .account
                    .charge(VisitAccountingCounter::TraceDeliveries, 1)
                    .stopped()
            {
                return Err(VisitEnd::AccountingStopped);
            }
            let delivered = {
                let _external = self
                    .account
                    .pause_external()
                    .map_err(|_| VisitEnd::AccountingStopped)?;
                sink(event)
            };
            if self.account.control().stopped() {
                return Err(VisitEnd::AccountingStopped);
            }
            if let Err(mut error) = delivered {
                let mut end = error.len().min(512);
                while !error.is_char_boundary(end) {
                    end -= 1;
                }
                error.truncate(end);
                self.report.trace_stopped = true;
                self.report.trace_error = Some(error);
                drop(account_phase);
                if self.account.control().stopped() {
                    return Err(VisitEnd::AccountingStopped);
                }
                return Err(VisitEnd::TraceStopped);
            }
            drop(account_phase);
            if self.account.control().stopped() {
                return Err(VisitEnd::AccountingStopped);
            }
        }
        Ok(())
    }
    fn expired(&self) -> bool {
        self.opts.deadline.is_some_and(|d| Instant::now() >= d)
    }

    fn walk(&mut self, input: &[Poly], active: &[usize], parent_id: Option<usize>) -> VisitEnd {
        let (_account_phase, control) = self.account.phase_scope(VisitAccountingPhaseV1::Traversal);
        if control.stopped() {
            return VisitEnd::AccountingStopped;
        }
        if self.report.trace_stopped {
            return VisitEnd::TraceStopped;
        }
        if self.expired() {
            return VisitEnd::TimedOut;
        }
        let node_id = self.next_node;
        self.next_node += 1;
        if self
            .account
            .charge(VisitAccountingCounter::TraversalNodes, 1)
            .stopped()
        {
            return VisitEnd::AccountingStopped;
        }
        if self.sink.is_some() {
            let assignments: Vec<_> = self
                .assignment
                .iter()
                .copied()
                .enumerate()
                .filter(|(i, _)| !active.contains(i))
                .collect();
            if let Err(end) = self.emit(VisitEvent::System {
                node_id,
                parent_id,
                active_variables: active,
                assignments: &assignments,
                polynomials: input,
            }) {
                return end;
            }
        }
        // Sink persistence may itself consume the remaining deadline. It is
        // cooperative (not interruptible), but must not admit later work.
        if self.sink.is_some() && self.expired() {
            return VisitEnd::TimedOut;
        }
        if active.is_empty() {
            // A degree-truncated basis can describe a strict superset of
            // the original variety. Never expose those spurious roots.
            let (residual_satisfied, original_satisfied) = {
                let (_phase, control) = self
                    .account
                    .phase_scope(VisitAccountingPhaseV1::CandidateVerification);
                if control.stopped() {
                    return VisitEnd::AccountingStopped;
                }
                for g in input {
                    if self
                        .account
                        .charge_usize(VisitAccountingCounter::CandidateTermsChecked, g.len())
                        .stopped()
                    {
                        return VisitEnd::AccountingStopped;
                    }
                }
                let mut residual_satisfied = true;
                for g in input {
                    match eval_routed(g, &[], self.p, self.account.into()) {
                        Ok(0) => {}
                        Ok(_) => {
                            residual_satisfied = false;
                            break;
                        }
                        Err(F4Stop::Accounting) => return VisitEnd::AccountingStopped,
                        Err(_) => unreachable!("evaluation has no non-accounting stop"),
                    }
                }
                let original_satisfied = if residual_satisfied {
                    for g in self.original {
                        if self
                            .account
                            .charge_usize(VisitAccountingCounter::CandidateTermsChecked, g.len())
                            .stopped()
                        {
                            return VisitEnd::AccountingStopped;
                        }
                    }
                    let mut satisfied = true;
                    for g in self.original {
                        match eval_routed(g, &self.assignment, self.p, self.account.into()) {
                            Ok(0) => {}
                            Ok(_) => {
                                satisfied = false;
                                break;
                            }
                            Err(F4Stop::Accounting) => return VisitEnd::AccountingStopped,
                            Err(_) => unreachable!("evaluation has no non-accounting stop"),
                        }
                    }
                    Some(satisfied)
                } else {
                    None
                };
                (residual_satisfied, original_satisfied)
            };
            if self.account.control().stopped() {
                return VisitEnd::AccountingStopped;
            }
            if self.sink.is_some() {
                let assignment = self.assignment.clone();
                if let Err(end) = self.emit(VisitEvent::Candidate {
                    node_id,
                    assignment: &assignment,
                    residual_satisfied,
                    original_satisfied,
                }) {
                    return end;
                }
            }
            if self.sink.is_some() && self.expired() {
                return VisitEnd::TimedOut;
            }
            if !residual_satisfied {
                return VisitEnd::Complete;
            }
            if original_satisfied == Some(false) {
                self.report.candidates_rejected += 1;
                return VisitEnd::Complete;
            }
            let stop = {
                let _phase = visit_phase_scope(self.timing, VisitPhase::Callback);
                let (_account_phase, control) = self
                    .account
                    .phase_scope(VisitAccountingPhaseV1::CallbackDelivery);
                if control.stopped()
                    || self
                        .account
                        .charge(VisitAccountingCounter::CallbackDeliveries, 1)
                        .stopped()
                {
                    return VisitEnd::AccountingStopped;
                }
                let _external = match self.account.pause_external() {
                    Ok(external) => external,
                    Err(_) => return VisitEnd::AccountingStopped,
                };
                (self.visitor)(&self.assignment)
            };
            self.report.solutions_visited += 1;
            if self.account.control().stopped() {
                return VisitEnd::AccountingStopped;
            }
            return if stop {
                VisitEnd::Stopped
            } else {
                VisitEnd::Complete
            };
        }
        if active
            .iter()
            .any(|&i| self.domains[i].as_ref().is_some_and(Vec::is_empty))
        {
            return VisitEnd::Complete;
        }
        let mut native_calls = 1;
        let (r, trace) = {
            let _phase = visit_phase_scope(self.timing, VisitPhase::NativeF4);
            if let Some(pool) = &mut self.pool {
                let profile: Vec<_> = active
                    .iter()
                    .map(|&i| self.domains[i].as_ref().map(Vec::len))
                    .collect();
                let before = pool.stats();
                let r = pool.run(input, active.len(), self.p, self.opts, &profile);
                let after = pool.stats();
                native_calls = (after.learned - before.learned + after.replay_attempts
                    - before.replay_attempts) as usize;
                (r, None)
            } else if self.sink.is_some() {
                if matches!(self.account, VisitAccount::On(_)) {
                    self.account.block(
                        "uninstrumented_branch",
                        None,
                        "recording-specific contributor recovery is not operation-complete",
                    );
                    return VisitEnd::AccountingStopped;
                }
                let (r, trace) = f4_record(input, active.len(), self.p, self.opts);
                (r, Some(trace))
            } else {
                (
                    f4_with_visit_account(input, active.len(), self.p, self.opts, self.account),
                    None,
                )
            }
        };
        if self.account.control().stopped() {
            return VisitEnd::AccountingStopped;
        }
        if self.report.f4_runs == 0 {
            self.report.solving_degree = r.solving_degree;
        }
        self.report.f4_runs += native_calls;
        self.report.max_rows = self.report.max_rows.max(r.max_rows);
        self.report.max_cols = self.report.max_cols.max(r.max_cols);
        self.report.field_ops += r.field_ops;
        if let Some(d) = r.first_hilbert_deviation_degree {
            self.report.first_hilbert_deviation_degree = Some(
                self.report
                    .first_hilbert_deviation_degree
                    .map_or(d, |c| c.min(d)),
            );
        }
        if let Some(d) = r.last_hilbert_deviation_degree {
            self.report.last_hilbert_deviation_degree = Some(
                self.report
                    .last_hilbert_deviation_degree
                    .map_or(d, |c| c.max(d)),
            );
        }
        if let Some(d) = r.staircase_extinction_degree {
            self.report.staircase_extinction_degree = Some(
                self.report
                    .staircase_extinction_degree
                    .map_or(d, |c| c.max(d)),
            );
        }
        if let Some(limit) = &r.resource_limit {
            self.report.resource_limit = Some(limit.clone());
            // Preserve the diagnostic event without cloning the incoming
            // generators or admitting root recovery from an incomplete call.
            if let Some(trace) = &trace {
                if let Err(end) = self.emit(VisitEvent::NativeResult {
                    node_id,
                    report: &r,
                    trace,
                    generating_set: input,
                }) {
                    return end;
                }
            }
            return VisitEnd::ResourceLimited;
        }
        // An alive-only native basis can retire an input before its deferred
        // pair is processed. Preserve the exact incoming generators in the
        // opt-in traced traversal instead of claiming equality for that subset.
        // This adds no pair processing and does not change any solver limit.
        let preserved = trace.as_ref().map(|_| {
            let mut generators = r.basis.clone();
            for f in input {
                if !f.is_empty() && !generators.contains(f) {
                    generators.push(f.clone());
                }
            }
            generators
        });
        let generating_set = preserved.as_deref().unwrap_or(&r.basis);
        if let Some(trace) = &trace {
            if let Err(end) = self.emit(VisitEvent::NativeResult {
                node_id,
                report: &r,
                trace,
                generating_set,
            }) {
                return end;
            }
        }
        if r.timed_out || self.expired() {
            return VisitEnd::TimedOut;
        }
        if r.inconsistent {
            return VisitEnd::Complete;
        }
        let mut best: Option<(usize, VisitRootValues<'_>)> = None;
        for g in generating_set {
            let mut univariate_var = None;
            let mut multiple_vars = false;
            for (exponents, _) in g {
                for (candidate, _) in exponents.iter().enumerate().filter(|(_, k)| **k != 0) {
                    match univariate_var {
                        None => univariate_var = Some(candidate),
                        Some(var) if var == candidate => {}
                        Some(_) => {
                            multiple_vars = true;
                            break;
                        }
                    }
                }
                if multiple_vars {
                    break;
                }
            }
            let Some(var) = univariate_var.filter(|_| !multiple_vars) else {
                continue;
            };
            let univariate_degree = g
                .iter()
                .map(|(exponents, _)| exponents[var])
                .max()
                .unwrap_or(0);
            let _phase = visit_phase_scope(self.timing, VisitPhase::RootRecovery);
            let (account_phase, control) = self
                .account
                .phase_scope(VisitAccountingPhaseV1::RootExtraction);
            if control.stopped() {
                return VisitEnd::AccountingStopped;
            }
            let frobenius = self.domains[active[var]].as_ref().is_some_and(|domain| {
                match self.opts.domain_roots {
                    DomainRootMode::Scan => false,
                    DomainRootMode::Frobenius => true,
                    DomainRootMode::Auto => {
                        let scan_per_point: u64 = g
                            .iter()
                            .map(|(exponents, _)| {
                                powmod_muls(u64::from(exponents[var])).saturating_add(1)
                            })
                            .sum();
                        domain_frobenius_cost(univariate_degree, self.p)
                            < scan_per_point.saturating_mul(domain.len() as u64)
                    }
                }
            });
            let roots = if frobenius {
                let original = active[var];
                let domain = self.domains[original]
                    .as_ref()
                    .expect("selected only for a finite domain");
                if self.domain_index[original].is_none() {
                    self.report.domain_index_entries += domain.len() as u64;
                    self.domain_index[original] = Some(domain_position_index(domain));
                }
                let coefficients =
                    match VisitRootCoefficients::try_from_sparse(g, var, self.account) {
                        Ok(coefficients) => coefficients,
                        Err(F4Stop::Accounting) => return VisitEnd::AccountingStopped,
                        Err(_) => unreachable!("coefficient allocation has no other stop"),
                    };
                self.report.domain_frobenius_univariates += 1;
                let (roots, multiplications) = roots_fp_routed(
                    coefficients.as_slice(),
                    self.p,
                    VISIT_ROOT_SEED,
                    self.opts.deadline,
                    VisitPayloadClass::Scratch,
                    self.account.into(),
                );
                if add_root_multiplication_diagnostic(
                    &mut self.report.domain_root_field_multiplications,
                    multiplications,
                    "finite-domain root multiplication diagnostic overflowed",
                    self.account.into(),
                )
                .is_err()
                {
                    return VisitEnd::AccountingStopped;
                }
                let rational = match roots {
                    Ok(Some(roots)) => roots,
                    Ok(None) => return VisitEnd::TimedOut,
                    Err(F4Stop::Accounting) => return VisitEnd::AccountingStopped,
                    Err(_) => unreachable!("root arithmetic has no other stop"),
                };
                let index = self.domain_index[original].as_ref().expect("built above");
                let ordered = match domain_filter_root_values(rational, index, self.account) {
                    Ok(ordered) => ordered,
                    Err(F4Stop::Accounting) => return VisitEnd::AccountingStopped,
                    Err(_) => unreachable!("root filtering has no other stop"),
                };
                drop(coefficients);
                ordered
            } else if let Some(domain) = &self.domains[active[var]] {
                let mut roots = match self.account {
                    VisitAccount::Off => VisitRootValues::Plain(Vec::new()),
                    VisitAccount::On(token) => match VisitTrackedVec::try_with_capacity(
                        token,
                        univariate_degree as usize,
                        VisitPayloadClass::Persistent,
                    ) {
                        Ok(roots) => VisitRootValues::Tracked(roots),
                        Err(_) => return VisitEnd::AccountingStopped,
                    },
                };
                for &x in domain {
                    if self.expired() {
                        return VisitEnd::TimedOut;
                    }
                    let (value, multiplications) =
                        match eval_univariate_routed(g, var, x, self.p, self.account.into()) {
                            Ok(result) => result,
                            Err(F4Stop::Accounting) => return VisitEnd::AccountingStopped,
                            Err(_) => unreachable!("root scan has no non-accounting stop"),
                        };
                    let Some(evaluations) = self.report.domain_evaluations.checked_add(1) else {
                        self.account.block(
                            "counter_overflow",
                            None,
                            "finite-domain evaluation diagnostic overflowed",
                        );
                        return VisitEnd::AccountingStopped;
                    };
                    let Some(total_multiplications) = self
                        .report
                        .domain_scan_field_multiplications
                        .checked_add(multiplications)
                    else {
                        self.account.block(
                            "counter_overflow",
                            Some("field_multiplications"),
                            "finite-domain root multiplication diagnostic overflowed",
                        );
                        return VisitEnd::AccountingStopped;
                    };
                    self.report.domain_evaluations = evaluations;
                    self.report.domain_scan_field_multiplications = total_multiplications;
                    if value == 0 {
                        if let Err(F4Stop::Accounting) = roots.try_push(x) {
                            return VisitEnd::AccountingStopped;
                        }
                    }
                }
                roots
            } else {
                let coefficients =
                    match VisitRootCoefficients::try_from_sparse(g, var, self.account) {
                        Ok(coefficients) => coefficients,
                        Err(F4Stop::Accounting) => return VisitEnd::AccountingStopped,
                        Err(_) => unreachable!("coefficient allocation has no other stop"),
                    };
                self.report.factored_univariates += 1;
                let (roots, multiplications) = roots_fp_routed(
                    coefficients.as_slice(),
                    self.p,
                    VISIT_ROOT_SEED,
                    self.opts.deadline,
                    VisitPayloadClass::Persistent,
                    self.account.into(),
                );
                if add_root_multiplication_diagnostic(
                    &mut self.report.root_field_multiplications,
                    multiplications,
                    "unrestricted root multiplication diagnostic overflowed",
                    self.account.into(),
                )
                .is_err()
                {
                    return VisitEnd::AccountingStopped;
                }
                let rational = match roots {
                    Ok(Some(roots)) => roots,
                    Ok(None) => return VisitEnd::TimedOut,
                    Err(F4Stop::Accounting) => return VisitEnd::AccountingStopped,
                    Err(_) => unreachable!("root arithmetic has no other stop"),
                };
                drop(coefficients);
                rational
            };
            if self
                .account
                .charge_usize(VisitAccountingCounter::RootCandidates, roots.len())
                .stopped()
            {
                return VisitEnd::AccountingStopped;
            }
            retain_shorter_root_values(&mut best, var, roots);
            let empty_roots = best.as_ref().is_some_and(|(_, roots)| roots.is_empty());
            drop(account_phase);
            if self.account.control().stopped() {
                return VisitEnd::AccountingStopped;
            }
            if empty_roots {
                return VisitEnd::Complete;
            }
        }
        // Without a univariate, branch on the smallest finite domain when
        // one is known. Full-field fallback is lazy and remains explicit.
        let has_univariate = best.is_some();
        let (var, values) = if let Some((i, roots)) = best {
            (i, roots.into_iter())
        } else if let Some((i, domain)) = active
            .iter()
            .enumerate()
            .filter_map(|(i, &original)| self.domains[original].as_ref().map(|d| (i, d)))
            .min_by_key(|(_, d)| d.len())
        {
            let values = match self.account {
                VisitAccount::Off => VisitRootValues::Plain(domain.clone()),
                VisitAccount::On(token) => {
                    let mut values = match VisitTrackedVec::try_with_capacity(
                        token,
                        domain.len(),
                        VisitPayloadClass::Persistent,
                    ) {
                        Ok(values) => values,
                        Err(_) => return VisitEnd::AccountingStopped,
                    };
                    for &value in domain {
                        if values.try_push(value).is_err() {
                            return VisitEnd::AccountingStopped;
                        }
                    }
                    VisitRootValues::Tracked(values)
                }
            };
            (i, values.into_iter())
        } else {
            (0, VisitRootIntoIter::FullField(0..self.p))
        };
        let full_field = !has_univariate && self.domains[active[var]].is_none();
        let mut remaining = active.to_vec();
        let original = remaining.remove(var);
        if self.opts.sibling_batch
            && !has_univariate
            && !full_field
            && self.sink.is_none()
            && self.pool.is_none()
        {
            return self.batched_siblings(generating_set, var, original, &remaining, node_id);
        }
        for value in values {
            if self.expired() {
                return VisitEnd::TimedOut;
            }
            if full_field {
                self.report.full_field_branches += 1;
            }
            if self
                .account
                .charge(VisitAccountingCounter::BranchDeliveries, 1)
                .stopped()
            {
                return VisitEnd::AccountingStopped;
            }
            if let Err(end) = self.emit(VisitEvent::Branch {
                node_id,
                original_variable: original,
                value,
                source: if has_univariate {
                    "univariate_roots"
                } else if full_field {
                    "full_field"
                } else {
                    "finite_domain"
                },
            }) {
                return end;
            }
            if self.sink.is_some() && self.expired() {
                return VisitEnd::TimedOut;
            }
            self.assignment[original] = value;
            let sub: Vec<_> = {
                let (_phase, control) = self
                    .account
                    .phase_scope(VisitAccountingPhaseV1::Specialization);
                if control.stopped() {
                    return VisitEnd::AccountingStopped;
                }
                for g in generating_set {
                    if self
                        .account
                        .charge_usize(VisitAccountingCounter::SpecializationTerms, g.len())
                        .stopped()
                    {
                        return VisitEnd::AccountingStopped;
                    }
                }
                let mut sub = Vec::with_capacity(generating_set.len());
                for g in generating_set {
                    let specialized =
                        match specialise_routed(g, var, value, self.p, self.account.into()) {
                            Ok(specialized) => specialized,
                            Err(F4Stop::Accounting) => return VisitEnd::AccountingStopped,
                            Err(_) => unreachable!("specialization has no non-accounting stop"),
                        };
                    let normalized = match normalise_owned_routed(
                        specialized,
                        self.p,
                        self.opts.order,
                        self.account.into(),
                    ) {
                        Ok(normalized) => normalized,
                        Err(F4Stop::Accounting) => return VisitEnd::AccountingStopped,
                        Err(_) => unreachable!("normalization has no non-accounting stop"),
                    };
                    if !normalized.is_empty() {
                        sub.push(normalized);
                    }
                }
                sub
            };
            if self.account.control().stopped() {
                return VisitEnd::AccountingStopped;
            }
            let end = self.walk(&sub, &remaining, Some(node_id));
            if end != VisitEnd::Complete {
                return end;
            }
        }
        VisitEnd::Complete
    }

    /// Build the value → position index of an original variable's domain
    /// once per traversal.
    fn ensure_domain_index(&mut self, original: usize) {
        if self.domain_index[original].is_none() {
            if let Some(domain) = &self.domains[original] {
                self.report.domain_index_entries += domain.len() as u64;
                self.domain_index[original] = Some(domain_position_index(domain));
            }
        }
    }

    /// [`F4Options::sibling_batch`]: every child of a finite-domain branching
    /// node, from one sibling family, in domain order.
    fn batched_siblings(
        &mut self,
        generating_set: &[Poly],
        var: usize,
        original: usize,
        remaining: &[usize],
        node_id: usize,
    ) -> VisitEnd {
        let family = sibling_family(generating_set, var);
        let domain = self.domains[original]
            .clone()
            .expect("batched only over a finite domain");
        self.report.batched_nodes += 1;
        for value in domain {
            if self.expired() {
                return VisitEnd::TimedOut;
            }
            self.assignment[original] = value;
            let mut muls = 0u64;
            let polys = specialise_family(&family, value, self.p, &mut muls);
            self.report.batched_field_multiplications += muls;
            self.report.batched_children += 1;
            let end = self.tri_solve(polys, remaining, node_id);
            if end != VisitEnd::Complete {
                return end;
            }
        }
        VisitEnd::Complete
    }

    /// Solve one child system without F4: repeatedly take a variable with a
    /// univariate polynomial, extract the roots of the gcd of all its
    /// univariates (restricted to its domain), substitute each and recurse.
    /// A system with no univariate goes to the F4 path ([`Self::walk`]).
    /// Leaves are checked against the original input as the walk's are.
    fn tri_solve(&mut self, polys: Vec<SparsePoly>, vars: &[usize], node_id: usize) -> VisitEnd {
        if self.expired() {
            return VisitEnd::TimedOut;
        }
        // Constants: a nonzero one is inconsistent, a zero one says nothing.
        let mut live: Vec<SparsePoly> = Vec::with_capacity(polys.len());
        for g in polys {
            if g.iter().all(|(e, _)| e.iter().all(|&k| k == 0)) {
                if g.iter().fold(0u64, |s, (_, c)| (s + c) % self.p) != 0 {
                    return VisitEnd::Complete;
                }
            } else {
                live.push(g);
            }
        }
        if vars.is_empty() {
            let ok = self
                .original
                .iter()
                .all(|g| eval(g, &self.assignment, self.p) == 0);
            if !ok {
                self.report.candidates_rejected += 1;
                return VisitEnd::Complete;
            }
            self.report.solutions_visited += 1;
            let stop = {
                let _phase = visit_phase_scope(self.timing, VisitPhase::Callback);
                (self.visitor)(&self.assignment)
            };
            return if stop {
                VisitEnd::Stopped
            } else {
                VisitEnd::Complete
            };
        }
        if vars
            .iter()
            .any(|&i| self.domains[i].as_ref().is_some_and(Vec::is_empty))
        {
            return VisitEnd::Complete;
        }
        // Univariates by local variable, as dense coefficient vectors.
        let p = self.p;
        let mut univariates: Vec<Vec<Vec<u64>>> = vec![Vec::new(); vars.len()];
        for g in &live {
            let mut support = None;
            let mut single = true;
            for (e, _) in g {
                for (j, &k) in e.iter().enumerate() {
                    if k > 0 {
                        match support {
                            None => support = Some(j),
                            Some(s) if s != j => single = false,
                            _ => {}
                        }
                    }
                }
            }
            if let (true, Some(j)) = (single, support) {
                let _phase = visit_phase_scope(self.timing, VisitPhase::RootRecovery);
                let degree = g.iter().map(|(e, _)| e[j]).max().unwrap_or(0) as usize;
                let mut dense = vec![0u64; degree + 1];
                for (e, c) in g {
                    let k = e[j] as usize;
                    dense[k] = (dense[k] + c) % p;
                }
                univariates[j].push(dense_trim(dense));
            }
        }
        let mut muls = 0u64;
        let mut best: Option<(usize, Vec<u64>)> = None;
        for (j, us) in univariates.iter().enumerate() {
            if us.is_empty() {
                continue;
            }
            let _phase = visit_phase_scope(self.timing, VisitPhase::RootRecovery);
            let h = us
                .iter()
                .skip(1)
                .fold(us[0].clone(), |h, u| dense_gcd(&h, u, p, &mut muls));
            let h = dense_gcd(&h, &[], p, &mut muls);
            if h.len() <= 1 {
                // No common root of this variable's univariates.
                self.report.batched_field_multiplications += muls;
                return VisitEnd::Complete;
            }
            if best.as_ref().is_none_or(|(_, b)| h.len() < b.len()) {
                best = Some((j, h));
            }
        }
        let Some((z, h)) = best else {
            self.report.batched_field_multiplications += muls;
            self.report.batched_fallbacks += 1;
            let mut normalised = Vec::with_capacity(live.len());
            for g in live {
                let normalized =
                    match normalise_owned_routed(g, self.p, self.opts.order, self.account.into()) {
                        Ok(normalized) => normalized,
                        Err(F4Stop::Accounting) => return VisitEnd::AccountingStopped,
                        Err(_) => unreachable!("normalization has no non-accounting stop"),
                    };
                if !normalized.is_empty() {
                    normalised.push(normalized);
                }
            }
            return self.walk(&normalised, vars, Some(node_id));
        };
        let z_original = vars[z];
        let roots = {
            let _phase = visit_phase_scope(self.timing, VisitPhase::RootRecovery);
            let Some(mut roots) = dense_roots_fp(&h, p, &mut muls, self.opts.deadline) else {
                self.report.batched_field_multiplications += muls;
                return VisitEnd::TimedOut;
            };
            if self.domains[z_original].is_some() {
                self.ensure_domain_index(z_original);
                let index = self.domain_index[z_original].as_ref().expect("built above");
                let mut hits: Vec<(usize, u64)> = roots
                    .iter()
                    .filter_map(|r| index.get(r).map(|&pos| (pos, *r)))
                    .collect();
                hits.sort_unstable_by_key(|&(pos, _)| pos);
                roots = hits.into_iter().map(|(_, r)| r).collect();
            }
            self.report.batched_field_multiplications += muls;
            roots
        };
        let mut rest = vars.to_vec();
        rest.remove(z);
        for r in roots {
            let mut muls = 0u64;
            let next = substitute_var(&live, z, r, p, &mut muls);
            self.report.batched_field_multiplications += muls;
            self.assignment[z_original] = r;
            let end = self.tri_solve(next, &rest, node_id);
            if end != VisitEnd::Complete {
                return end;
            }
        }
        VisitEnd::Complete
    }
}

fn visit_disposition(
    report: &VisitReport,
    empty_domain: bool,
    callback_stop_disposition: VisitDispositionV1,
) -> VisitDispositionV1 {
    if report.trace_stopped {
        VisitDispositionV1::TraceError
    } else if report.stopped_early {
        callback_stop_disposition
    } else if report.timed_out {
        VisitDispositionV1::TimedOut
    } else if report.resource_limit.is_some() {
        VisitDispositionV1::ResourceStopped
    } else if !report.complete {
        VisitDispositionV1::Incomplete
    } else if report.complete && empty_domain {
        VisitDispositionV1::EmptyDomain
    } else if report.complete && report.solutions_visited == 0 {
        VisitDispositionV1::CompleteEmpty
    } else {
        VisitDispositionV1::CompleteNonempty
    }
}

#[allow(clippy::too_many_arguments)]
#[allow(clippy::result_large_err)]
fn solve_visit_accounted_impl<F, S>(
    input: &[Poly],
    n_vars: usize,
    p: u64,
    opts: &F4Options,
    domains: &[Option<Vec<u64>>],
    request: VisitAccountingRequestV1,
    entry_mode: VisitAccountingEntryMode,
    visitor: F,
    sink: Option<S>,
) -> Result<VisitReport, VisitAccountedErrorV1>
where
    F: FnMut(&[u64]) -> bool,
    S: FnMut(VisitEvent<'_>) -> Result<(), String>,
{
    let trace_sink = sink.is_some();
    let nested = visit_accounting_active();
    let binding_error = (!nested)
        .then(|| visit_accounting_binding_error(&request.binding))
        .flatten();
    let basic_configuration_error = (!nested && binding_error.is_none())
        .then(|| visit_accounting_basic_configuration_error(p, opts, false))
        .flatten();
    let resolve_profile = !nested && binding_error.is_none() && basic_configuration_error.is_none();
    let mut builder = VisitAccountingBuilder::new_for_entry(
        request,
        opts,
        trace_sink,
        entry_mode,
        resolve_profile,
    );
    if nested {
        builder.block(
            "nested_accounted_call",
            None,
            "an accounted visitor is already active on this worker",
        );
        return Err(VisitAccountedErrorV1 {
            message: "nested accounted visitor calls are unsupported".into(),
            accounting: builder.seal(VisitDispositionV1::Unsupported),
        });
    }
    if let Some(error) = binding_error {
        builder.block("invalid_binding", None, error.clone());
        return Err(VisitAccountedErrorV1 {
            message: error,
            accounting: builder.seal(VisitDispositionV1::InvalidInput),
        });
    }
    if let Some(error) = basic_configuration_error {
        builder.block("unsupported_configuration", None, error.clone());
        return Err(VisitAccountedErrorV1 {
            message: error,
            accounting: builder.seal(VisitDispositionV1::Unsupported),
        });
    }
    if builder.arm.implementation_environment != "f4_environment_absent" {
        let error = "F4 environment changed during accounted preflight".to_string();
        builder.block("unsupported_configuration", None, error.clone());
        return Err(VisitAccountedErrorV1 {
            message: error,
            accounting: builder.seal(VisitDispositionV1::Unsupported),
        });
    }
    if let Some(error) = visit_accounting_basic_configuration_error(p, opts, false) {
        builder.block("unsupported_configuration", None, error.clone());
        return Err(VisitAccountedErrorV1 {
            message: error,
            accounting: builder.seal(VisitDispositionV1::Unsupported),
        });
    }
    if let Some(error) = visit_accounting_resolved_configuration_error() {
        builder.block("unsupported_configuration", None, error.clone());
        return Err(VisitAccountedErrorV1 {
            message: error,
            accounting: builder.seal(VisitDispositionV1::Unsupported),
        });
    }
    let Some(context) = VisitAccountingContext::new() else {
        let error = "accounting context identifier space is exhausted".to_string();
        builder.block("accounting_context_exhausted", None, error.clone());
        return Err(VisitAccountedErrorV1 {
            message: error,
            accounting: builder.seal(VisitDispositionV1::Unsupported),
        });
    };
    let session = VisitAccountingSession::begin(builder, &context).map_err(|mut builder| {
        builder.block(
            "nested_accounted_call",
            None,
            "accounted meter ownership changed during preflight",
        );
        VisitAccountedErrorV1 {
            message: "accounted visitor meter is already active".into(),
            accounting: builder.seal(VisitDispositionV1::Unsupported),
        }
    })?;
    let account = VisitAccount::On(session.token());
    let initial_accounting_stopped = account
        .charge_usize(VisitAccountingCounter::SymbolicRows, input.len())
        .stopped()
        || input.iter().any(|polynomial| {
            account
                .charge_usize(VisitAccountingCounter::SymbolicMonomials, polynomial.len())
                .stopped()
        })
        || account
            .charge_usize(VisitAccountingCounter::Comparisons, domains.len())
            .stopped()
        || domains.iter().flatten().any(|domain| {
            account
                .charge_usize(VisitAccountingCounter::Comparisons, domain.len())
                .stopped()
        });
    if initial_accounting_stopped || account.control().stopped() {
        let report = VisitReport {
            accounting_v1: Some(Box::new(session.finish(VisitDispositionV1::Incomplete))),
            ..VisitReport::default()
        };
        return Ok(report);
    }
    let empty_domain = domains.iter().flatten().any(Vec::is_empty);
    match solve_visit_impl(
        input, n_vars, p, opts, domains, account, visitor, sink, None,
    ) {
        Ok(mut report) => {
            let disposition = visit_disposition(
                &report,
                empty_domain,
                entry_mode.callback_stop_disposition(),
            );
            report.accounting_v1 = Some(Box::new(session.finish(disposition)));
            Ok(report)
        }
        Err(message) => Err(VisitAccountedErrorV1 {
            accounting: session.finish(VisitDispositionV1::InvalidInput),
            message,
        }),
    }
}

/// One equation-checked witness and the accounted report that produced it.
///
/// `first_solution` is `None` when traversal completes without a witness or
/// stops for another reason.  A present witness is also reflected by
/// [`VisitDispositionV1::WitnessFound`] in `report.accounting_v1`.
#[derive(Clone, Debug, serde::Serialize)]
pub struct VisitFirstReportV1 {
    pub report: VisitReport,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub first_solution: Option<Vec<u64>>,
}

/// Private, sequential entry point for the first equation-checked witness.
///
/// The executor owns a one-thread Rayon pool and exposes no caller callback or
/// trace sink, preventing those extension points from submitting unrelated
/// work to that pool. Traversal, delivery, native-driver orchestration, GM,
/// generic normalization/explicit monic work, the wide-field pair/RREF and
/// final polynomial reducers, candidate evaluation, specialization, and the
/// admitted root field operations now borrow a session-branded token. Dense
/// coefficients, caller-owned kernel results, finite-domain filter buffers,
/// retained best roots and owning root iterators keep capacity-matched leases
/// for their actual lifetimes. The accounted profile admits only `p > 2^16`;
/// legacy narrow-field behavior is unchanged. Root-kernel workspace, domain
/// indexes/hash probes, sort/RNG operations, symbolic/matrix construction
/// beyond current modeled observations, remaining allocations, and separate
/// `jv_bitops` telemetry still use shadows. Sibling batching is
/// preflight-excluded.
/// `work_ownership_complete` therefore remains false until every admitted
/// charged path carries explicit call ownership.
pub struct VisitAccountingExecutorV1 {
    pool: rayon::ThreadPool,
}

impl VisitAccountingExecutorV1 {
    /// Build a fresh executor with its own single worker.
    pub fn try_new() -> Result<Self, rayon::ThreadPoolBuildError> {
        rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .map(|pool| Self { pool })
    }

    /// Return the first equation-checked solution, if one is reached.
    ///
    /// Calls require `&mut self`, so one executor cannot admit overlapping
    /// solves through this API.  The report remains call-scoped; construction,
    /// replay, persistence, and whole-collector work need outer accounting.
    #[allow(clippy::too_many_arguments)]
    #[allow(clippy::result_large_err)]
    pub fn solve_first(
        &mut self,
        input: &[Poly],
        n_vars: usize,
        p: u64,
        opts: &F4Options,
        domains: &[Option<Vec<u64>>],
        request: VisitAccountingRequestV1,
    ) -> Result<VisitFirstReportV1, VisitAccountedErrorV1> {
        let (report, first_solution) = self.pool.install(move || {
            let mut first_solution = None;
            let report = solve_visit_accounted_impl(
                input,
                n_vars,
                p,
                opts,
                domains,
                request,
                VisitAccountingEntryMode::PrivateFirstExecutor,
                |solution| {
                    first_solution = Some(solution.to_vec());
                    true
                },
                None::<fn(VisitEvent<'_>) -> Result<(), String>>,
            )?;
            Ok((report, first_solution))
        })?;
        Ok(VisitFirstReportV1 {
            report,
            first_solution,
        })
    }
}

/// Accounted plain visitor for the frozen single-thread, normal-grevlex path.
///
/// This entry point preserves its ledger on validation failure through
/// [`VisitAccountedErrorV1`].  It must be invoked inside a dedicated
/// one-thread Rayon pool and currently admits only wide fields, `p > 2^16`.
/// The returned record covers only this solver call; public-system
/// construction, arbitrary callback work, replay, storage and the enclosing
/// relation collector require their own ledger.
#[allow(clippy::result_large_err)]
pub fn solve_visit_accounted_v1(
    input: &[Poly],
    n_vars: usize,
    p: u64,
    opts: &F4Options,
    domains: &[Option<Vec<u64>>],
    request: VisitAccountingRequestV1,
    visitor: impl FnMut(&[u64]) -> bool,
) -> Result<VisitReport, VisitAccountedErrorV1> {
    solve_visit_accounted_impl(
        input,
        n_vars,
        p,
        opts,
        domains,
        request,
        VisitAccountingEntryMode::CallerPool,
        visitor,
        None::<fn(VisitEvent<'_>) -> Result<(), String>>,
    )
}

/// Traced accounted visitor.  Trace delivery belongs to this call, but the
/// sink's own persistence/storage implementation remains outer work.  Trace
/// reuse is intentionally unsupported by v1.
#[allow(clippy::too_many_arguments)]
#[allow(clippy::result_large_err)]
pub fn solve_visit_traced_accounted_v1(
    input: &[Poly],
    n_vars: usize,
    p: u64,
    opts: &F4Options,
    domains: &[Option<Vec<u64>>],
    request: VisitAccountingRequestV1,
    visitor: impl FnMut(&[u64]) -> bool,
    sink: impl FnMut(VisitEvent<'_>) -> Result<(), String>,
) -> Result<VisitReport, VisitAccountedErrorV1> {
    solve_visit_accounted_impl(
        input,
        n_vars,
        p,
        opts,
        domains,
        request,
        VisitAccountingEntryMode::CallerPool,
        visitor,
        Some(sink),
    )
}

/// Visit exact solutions in the Cartesian product of `domains` (`None`
/// means all of F_p), stopping when the visitor returns true. Domain
/// restrictions define the requested problem; completeness is relative to
/// them. Callers claiming unrestricted completeness must justify their domains.
/// Auxiliary variables must not inherit a coordinate membership domain.
///
/// Unlike [`solve`], this opt-in path uses rational-factor extraction for
/// unrestricted univariates. The legacy exhaustive scan remains a control.
///
/// Returns `Err` before traversal, callbacks or native checkpoint I/O if any
/// of `checkpoint`, `checkpoint_stop_after`, `checkpoint_in_step` or
/// `checkpoint_stop_in_rref` is set, including hooks without a checkpoint
/// path. A native checkpoint describes one polynomial system, not this
/// recursive traversal: specialized systems cannot reuse its path. Direct
/// native F4 checkpoint support is unaffected.
pub fn solve_visit(
    input: &[Poly],
    n_vars: usize,
    p: u64,
    opts: &F4Options,
    domains: &[Option<Vec<u64>>],
    visitor: impl FnMut(&[u64]) -> bool,
) -> Result<VisitReport, String> {
    solve_visit_impl(
        input,
        n_vars,
        p,
        opts,
        domains,
        VisitAccount::Off,
        visitor,
        None::<fn(VisitEvent<'_>) -> Result<(), String>>,
        None,
    )
}

/// Traced variant of [`solve_visit`]. Sink failure is sticky and returns an
/// incomplete report with `trace_stopped`, distinct from positive visitor stop
/// or timeout. Input errors remain `Err`. Events borrow native data only during
/// the callback. Native row traces are materialized once per recursive F4 call;
/// external time/memory limits remain necessary. Hilbert stopping is rejected
/// because the native recording path does not support that strategy.
/// All four checkpoint options are also rejected with `Err` before traversal,
/// either callback or native checkpoint I/O, as in [`solve_visit`]. There is
/// no recursive traversal or trace-sink resume support.
pub fn solve_visit_traced(
    input: &[Poly],
    n_vars: usize,
    p: u64,
    opts: &F4Options,
    domains: &[Option<Vec<u64>>],
    visitor: impl FnMut(&[u64]) -> bool,
    sink: impl FnMut(VisitEvent<'_>) -> Result<(), String>,
) -> Result<VisitReport, String> {
    if opts.stop_hilbert.is_some() {
        return Err("traced visitor does not support Hilbert stopping".into());
    }
    solve_visit_impl(
        input,
        n_vars,
        p,
        opts,
        domains,
        VisitAccount::Off,
        visitor,
        Some(sink),
        None,
    )
}

/// Reuse certified native traces across attempts in one explicitly scoped
/// family. Learning, rejected replay, certification and fallback remain inside
/// the same deadline; the original visitor and traced APIs are unchanged.
#[allow(clippy::too_many_arguments)]
pub fn solve_visit_reusing(
    input: &[Poly],
    n_vars: usize,
    p: u64,
    opts: &F4Options,
    domains: &[Option<Vec<u64>>],
    pool: &mut TracePool,
    visitor: impl FnMut(&[u64]) -> bool,
) -> Result<VisitReport, String> {
    if opts.stop_hilbert.is_some() {
        return Err("trace reuse does not support Hilbert stopping".into());
    }
    solve_visit_impl(
        input,
        n_vars,
        p,
        opts,
        domains,
        VisitAccount::Off,
        visitor,
        None::<fn(VisitEvent<'_>) -> Result<(), String>>,
        Some(pool),
    )
}

#[allow(clippy::too_many_arguments)]
fn solve_visit_impl<'account, F, S>(
    input: &[Poly],
    n_vars: usize,
    p: u64,
    opts: &F4Options,
    domains: &[Option<Vec<u64>>],
    account: VisitAccount<'account>,
    visitor: F,
    sink: Option<S>,
    pool: Option<&mut TracePool>,
) -> Result<VisitReport, String>
where
    F: FnMut(&[u64]) -> bool,
    S: FnMut(VisitEvent<'_>) -> Result<(), String>,
{
    if account.control().stopped() {
        return Ok(VisitReport::default());
    }
    let timing = opts.visit_timing.then(VisitClock::new);
    if opts.resource_limits.is_some() && (pool.is_some() || opts.sibling_batch) {
        return Ok(VisitReport {
            resource_limit: Some(unsupported_resource_option(if pool.is_some() {
                "trace_pool"
            } else {
                "sibling_batch"
            })),
            timings: timing.as_ref().map(VisitClock::finish),
            ..VisitReport::default()
        });
    }
    if opts.checkpoint.is_some()
        || opts.checkpoint_stop_after.is_some()
        || opts.checkpoint_in_step.is_some()
        || opts.checkpoint_stop_in_rref.is_some()
    {
        return Err("recursive visitor does not support checkpoint options".into());
    }
    if p >= 1u64 << 32
        || !super::residual_walk::is_prime_u64(p)
        || domains.len() != n_vars
        || domains
            .iter()
            .flatten()
            .any(|d| d.iter().any(|&x| x >= p) || d.iter().collect::<HashSet<_>>().len() != d.len())
        || input
            .iter()
            .flatten()
            .any(|(e, c)| e.len() != n_vars || *c >= p)
    {
        return Err("invalid prime, domains or polynomial dimensions".into());
    }
    let mut state = VisitState {
        original: input,
        domains,
        p,
        opts,
        account,
        assignment: vec![0; n_vars],
        visitor,
        sink,
        pool,
        next_node: 0,
        report: VisitReport::default(),
        timing: timing.as_ref(),
        domain_index: vec![None; n_vars],
    };
    let mut end = state.walk(input, &(0..n_vars).collect::<Vec<_>>(), None);
    if account.control().stopped() {
        end = VisitEnd::AccountingStopped;
    }
    state.report.complete = end == VisitEnd::Complete;
    state.report.stopped_early = end == VisitEnd::Stopped;
    state.report.timed_out = end == VisitEnd::TimedOut;
    state.report.timings = timing.as_ref().map(VisitClock::finish);
    Ok(state.report)
}

// BEGIN PUBLIC F4 RESOURCE LIMIT CONTROLS
// This public-API-only module can be selected verbatim by an exact-source
// qualifier whose outer module re-exports `cryptanalysis::f4_fp::*`.
#[cfg(test)]
mod resource_limit_tests {
    use super::*;
    use std::time::{Duration, Instant};

    fn options(order: Ordering) -> F4Options {
        let mut opts = F4Options::new(order, 10);
        opts.resource_limits = Some(F4ResourceLimits {
            max_pairs: 128,
            max_symbolic_monomials: 1024,
            max_matrix_entries: 100_000,
        });
        opts
    }

    fn two_roots() -> Vec<Poly> {
        // Independently: x²=1 forces x=±1; xy=1 then forces y=x in F7.
        vec![
            vec![(vec![2, 0], 1), (vec![0, 0], 6)],
            vec![(vec![1, 1], 1), (vec![0, 0], 6)],
        ]
    }

    #[test]
    fn bounded_native_and_traced_positive_control() {
        let input = two_roots();
        let bounded = options(Ordering::Grevlex);
        let plain = F4Options::new(Ordering::Grevlex, 10);
        let reference = f4(&input, 2, 7, &plain);
        let actual = f4(&input, 2, 7, &bounded);
        assert!(actual.resource_limit.is_none() && !actual.timed_out && !actual.inconsistent);
        assert_eq!(actual.basis, reference.basis);
        let mut roots = Vec::new();
        let report = solve_visit_traced(
            &input,
            2,
            7,
            &bounded,
            &[None, None],
            |s| {
                roots.push(s.to_vec());
                false
            },
            |_| Ok(()),
        )
        .unwrap();
        roots.sort();
        assert!(report.complete && report.resource_limit.is_none() && !report.timed_out);
        assert_eq!(roots, vec![vec![1, 1], vec![6, 6]]);
    }

    #[test]
    fn pair_limit_includes_above_degree_pairs_and_stops_traversal() {
        let input = two_roots();
        let mut opts = options(Ordering::Grevlex);
        opts.max_degree = 1;
        opts.resource_limits.as_mut().unwrap().max_pairs = 0;
        let r = f4(&input, 2, 7, &opts);
        let limit = r.resource_limit.unwrap();
        assert_eq!(
            (limit.stage, limit.resource, limit.observed, limit.limit),
            ("critical_pairs", "pairs", 1, 0)
        );
        assert!(!r.inconsistent && !r.timed_out && r.basis.is_empty());
        assert_eq!(r.steps, 0);
        assert_eq!(solve(&input, 2, 7, &opts).verdict, Verdict::Undetermined);
        let mut refused_native = 0;
        let report = solve_visit_traced(
            &input,
            2,
            7,
            &opts,
            &[None, None],
            |_| panic!("a resource stop must not call the solution visitor"),
            |event| {
                match event {
                    VisitEvent::NativeResult {
                        report,
                        generating_set,
                        ..
                    } => {
                        assert!(report.resource_limit.is_some());
                        assert_eq!(generating_set, input.as_slice());
                        refused_native += 1;
                    }
                    VisitEvent::Branch { .. } | VisitEvent::Candidate { .. } => {
                        panic!("a resource stop must not branch or produce a candidate");
                    }
                    _ => {}
                }
                Ok(())
            },
        )
        .unwrap();
        assert_eq!(refused_native, 1);
        assert!(!report.complete && !report.stopped_early && !report.timed_out);
        assert!(report.resource_limit.is_some());
        assert_eq!(report.solutions_visited, 0);
        assert_eq!(report.full_field_branches, 0);
    }

    #[test]
    fn symbolic_closure_refuses_new_support_before_matrix_allocation() {
        // The first two pair rows have five distinct monomials. Reducing
        // xy^6 by the second generator adds y^11 and y^5 z^6: seven total,
        // although the input itself contains only six terms.
        let input = vec![
            vec![(vec![2, 0, 0], 1), (vec![0, 7, 0], 1), (vec![0, 0, 7], 1)],
            vec![(vec![1, 1, 0], 1), (vec![0, 6, 0], 1), (vec![0, 0, 6], 1)],
        ];
        let mut opts = options(Ordering::Lex);
        opts.resource_limits
            .as_mut()
            .unwrap()
            .max_symbolic_monomials = 6;
        let r = f4(&input, 3, 7, &opts);
        let limit = r.resource_limit.unwrap();
        assert_eq!(
            (limit.stage, limit.resource, limit.observed, limit.limit),
            ("symbolic_support", "symbolic_monomials", 7, 6)
        );
        assert_eq!((r.steps, r.max_rows, r.max_cols), (0, 0, 0));
        assert!(!r.inconsistent && !r.timed_out);
    }

    #[test]
    fn recording_reserves_dense_copies_and_contributor_storage() {
        // x²=0 and x²+1=0 contradict each other. The first matrix has two
        // rows and two columns; this budget admits the ordinary workspace
        // while refusing the additional recording workspace in advance.
        let input = vec![vec![(vec![2], 1)], vec![(vec![2], 1), (vec![0], 1)]];
        let mut opts = options(Ordering::Grevlex);
        opts.resource_limits.as_mut().unwrap().max_matrix_entries = 48;
        let plain = f4(&input, 1, 7, &opts);
        assert!(plain.inconsistent && plain.resource_limit.is_none());
        let (recorded, trace) = f4_record(&input, 1, 7, &opts);
        let limit = recorded.resource_limit.unwrap();
        assert_eq!(limit.resource, "matrix_entries");
        assert!(limit.observed > limit.limit);
        assert!(!recorded.inconsistent && !recorded.timed_out);
        assert_eq!(recorded.steps, 0);
        assert!(trace.steps.is_empty());
    }

    #[test]
    fn replay_obeys_the_current_call_limits() {
        let input = two_roots();
        let mut opts = options(Ordering::Grevlex);
        let (recorded, trace) = f4_record(&input, 2, 7, &opts);
        assert!(recorded.resource_limit.is_none() && !recorded.timed_out);
        let replayed = f4_replay(&input, 2, 7, &opts, &trace);
        assert!(replayed.resource_limit.is_none() && !replayed.trace_mismatch);
        assert_eq!(replayed.basis, recorded.basis);
        opts.resource_limits.as_mut().unwrap().max_matrix_entries = 0;
        let refused = f4_replay(&input, 2, 7, &opts, &trace);
        assert_eq!(refused.resource_limit.unwrap().resource, "matrix_entries");
        assert!(!refused.inconsistent && !refused.timed_out && refused.basis.is_empty());
    }

    #[test]
    fn final_interreduce_cannot_expand_past_the_term_budget() {
        // The leading terms x and y are coprime, hence there is no F4 step.
        // Substitution in x-y^4 produces x-(z+w)^4, with six nonzero terms
        // over F7, already more than the entire five-term input budget.
        let input = vec![
            vec![(vec![1, 0, 0, 0], 1), (vec![0, 4, 0, 0], 6)],
            vec![
                (vec![0, 1, 0, 0], 1),
                (vec![0, 0, 1, 0], 6),
                (vec![0, 0, 0, 1], 6),
            ],
        ];
        let mut opts = options(Ordering::Lex);
        opts.resource_limits
            .as_mut()
            .unwrap()
            .max_symbolic_monomials = 5;
        let r = f4(&input, 4, 7, &opts);
        let limit = r.resource_limit.unwrap();
        assert!(limit.stage.starts_with("interreduce"));
        assert_eq!(limit.resource, "symbolic_monomials");
        assert_eq!(r.steps, 0);
        assert!(!r.inconsistent && !r.timed_out);
    }

    #[test]
    fn bounded_calls_refuse_unguarded_optional_modes() {
        let input = two_roots();
        for mode in ["checkpoint", "hilbert", "staircase", "run_log"] {
            let mut opts = options(Ordering::Grevlex);
            match mode {
                "checkpoint" => {
                    opts.checkpoint = Some(("must-not-be-written".into(), Duration::ZERO))
                }
                "hilbert" => opts.stop_hilbert = Some(1),
                "staircase" => opts.stop_staircase = Some(8),
                "run_log" => opts.capture_run_log = true,
                _ => unreachable!(),
            }
            let r = f4(&input, 2, 7, &opts);
            let limit = r.resource_limit.unwrap();
            assert_eq!((limit.stage, limit.resource), ("options", mode));
            assert_eq!(r.steps, 0);
            assert!(!r.inconsistent && !r.timed_out);
        }
        let mut opts = options(Ordering::Grevlex);
        opts.sibling_batch = true;
        let r = solve_visit_traced(
            &input,
            2,
            7,
            &opts,
            &[None, None],
            |_| panic!("unsupported mode reached callback"),
            |_| Ok(()),
        )
        .unwrap();
        assert!(!r.complete && r.resource_limit.is_some());
        opts.sibling_batch = false;
        let mut pool = TracePool::new("resource-cap-refusal", 2, 1024).unwrap();
        let r = solve_visit_reusing(&input, 2, 7, &opts, &[None, None], &mut pool, |_| {
            panic!("unsupported reuse reached callback")
        })
        .unwrap();
        assert!(!r.complete && r.resource_limit.is_some());
        assert_eq!(r.f4_runs, 0);
    }

    #[test]
    fn bounded_deadline_is_incomplete_and_distinct_from_resource_admission() {
        let mut opts = options(Ordering::Grevlex);
        opts.deadline = Some(Instant::now() - Duration::from_millis(1));
        let r = f4(&two_roots(), 2, 7, &opts);
        assert!(r.timed_out && r.resource_limit.is_none() && !r.inconsistent);
        let r = solve_visit_traced(
            &two_roots(),
            2,
            7,
            &opts,
            &[None, None],
            |_| panic!("expired deadline reached callback"),
            |_| Ok(()),
        )
        .unwrap();
        assert!(r.timed_out && !r.complete && r.resource_limit.is_none());
    }
}

// END PUBLIC F4 RESOURCE LIMIT CONTROLS

#[cfg(test)]
mod visit_timing_tests {
    use super::*;

    fn partition(report: &VisitReport) -> VisitTimings {
        let timing = report.timings.expect("opt-in wall accounting is present");
        assert_eq!(
            timing.total_ns,
            timing.native_f4_ns
                + timing.root_recovery_ns
                + timing.callback_ns
                + timing.traversal_other_ns,
            "exclusive wall buckets must partition the total"
        );
        timing
    }

    fn diagnostics(report: &VisitReport) -> serde_json::Value {
        let mut value = serde_json::to_value(report).unwrap();
        let fields = value.as_object_mut().unwrap();
        fields.remove("timings");
        // Native row-operation counts are process-wide unless explicitly
        // configured otherwise. Parallel tests can affect this one field.
        fields.remove("field_ops");
        value
    }

    type Branches = Vec<(usize, usize, u64, &'static str)>;

    fn coupled_fixture(
        timing: bool,
        traced: bool,
        mode: DomainRootMode,
    ) -> (Vec<Vec<u64>>, Branches, VisitReport) {
        // x^2=1, y=x over F7: an unrestricted root followed by a
        // finite-domain variable exercises both kinds of root recovery.
        let input = vec![
            vec![(vec![2, 0], 1), (vec![0, 0], 6)],
            vec![(vec![1, 0], 1), (vec![0, 1], 6)],
        ];
        let opts = F4Options::new(Ordering::Grevlex, 4)
            .with_domain_roots(mode)
            .with_visit_timing(timing);
        let domains = [Some(vec![1, 2, 3, 6]), None];
        let mut solutions = Vec::new();
        let mut branches = Vec::new();
        let visitor = |s: &[u64]| {
            solutions.push(s.to_vec());
            false
        };
        let report = if traced {
            solve_visit_traced(&input, 2, 7, &opts, &domains, visitor, |event| {
                if let VisitEvent::Branch {
                    node_id,
                    original_variable,
                    value,
                    source,
                } = event
                {
                    branches.push((node_id, original_variable, value, source));
                }
                Ok(())
            })
        } else {
            solve_visit(&input, 2, 7, &opts, &domains, visitor)
        }
        .unwrap();
        (solutions, branches, report)
    }

    #[test]
    fn default_off_preserves_serialized_report_shape() {
        let opts = F4Options::new(Ordering::Grevlex, 4);
        assert!(!opts.visit_timing);
        assert!(
            !opts
                .clone()
                .with_visit_timing(true)
                .with_visit_timing(false)
                .visit_timing
        );
        for traced in [false, true] {
            let (_, _, report) = coupled_fixture(false, traced, DomainRootMode::Scan);
            assert!(report.timings.is_none());
            assert!(serde_json::to_value(&report)
                .unwrap()
                .get("timings")
                .is_none());
        }
        assert!(serde_json::to_value(VisitReport::default())
            .unwrap()
            .get("timings")
            .is_none());
    }

    #[test]
    fn opt_in_preserves_each_visitors_solutions_branches_and_diagnostics() {
        for traced in [false, true] {
            for mode in [
                DomainRootMode::Scan,
                DomainRootMode::Frobenius,
                DomainRootMode::Auto,
            ] {
                let (before, before_branches, old) = coupled_fixture(false, traced, mode);
                let (after, after_branches, timed) = coupled_fixture(true, traced, mode);
                assert_eq!(after, before);
                assert_eq!(after_branches, before_branches);
                assert_eq!(diagnostics(&timed), diagnostics(&old));
                let mut expected = after;
                expected.sort();
                assert_eq!(expected, vec![vec![1, 1], vec![6, 6]]);
                assert!(timed.complete && !timed.stopped_early && !timed.timed_out);
                partition(&timed);
            }
        }
    }

    #[test]
    fn callback_stop_retains_callback_time_without_native_work() {
        let opts = F4Options::new(Ordering::Grevlex, 4).with_visit_timing(true);
        let mut callbacks = 0;
        let report = solve_visit(&[], 0, 7, &opts, &[], |_| {
            callbacks += 1;
            // Deliberate callback work distinguishes this bucket from
            // residual traversal without assuming the solver's speed.
            std::thread::sleep(Duration::from_millis(2));
            true
        })
        .unwrap();
        let timing = partition(&report);
        assert_eq!(callbacks, 1);
        assert!(report.stopped_early && !report.complete && !report.timed_out);
        assert_eq!(timing.native_f4_ns, 0);
        assert_eq!(timing.root_recovery_ns, 0);
        assert!(timing.callback_ns >= 1_000_000);
    }

    #[test]
    fn empty_domain_and_expired_deadline_retain_zero_work_partitions() {
        let opts = F4Options::new(Ordering::Grevlex, 4).with_visit_timing(true);
        let empty = solve_visit(&[], 1, 7, &opts, &[Some(vec![])], |_| {
            panic!("empty domain must not visit a solution")
        })
        .unwrap();
        assert!(empty.complete);
        let expired = opts.with_budget(Duration::ZERO);
        let timeout = solve_visit(&[], 0, 7, &expired, &[], |_| {
            panic!("expired deadline must not visit a solution")
        })
        .unwrap();
        assert!(timeout.timed_out && !timeout.complete);
        for report in [&empty, &timeout] {
            let timing = partition(report);
            assert_eq!(timing.native_f4_ns, 0);
            assert_eq!(timing.root_recovery_ns, 0);
            assert_eq!(timing.callback_ns, 0);
            assert_eq!(timing.total_ns, timing.traversal_other_ns);
        }
    }

    #[test]
    fn empty_univariate_root_set_retains_recovery_time() {
        // -1 is not a square in F7. Native F4 leaves a univariate, whose
        // empty field-root set returns directly from the recovery loop.
        let input = vec![vec![(vec![2], 1), (vec![0], 1)]];
        let opts = F4Options::new(Ordering::Grevlex, 4).with_visit_timing(true);
        let report = solve_visit(&input, 1, 7, &opts, &[None], |_| {
            panic!("x^2+1 has no F7 root")
        })
        .unwrap();
        let timing = partition(&report);
        assert!(report.complete && !report.timed_out);
        assert_eq!(report.factored_univariates, 1);
        assert_eq!(report.solutions_visited, 0);
        assert!(timing.native_f4_ns > 0 && timing.root_recovery_ns > 0);
        assert_eq!(timing.callback_ns, 0);
    }

    #[test]
    fn trace_stop_retains_prior_work_and_charges_sink_time_to_other() {
        let input = vec![vec![(vec![2], 1), (vec![0], 6)]];
        let opts = F4Options::new(Ordering::Grevlex, 4).with_visit_timing(true);
        for after_roots in [false, true] {
            let report = solve_visit_traced(
                &input,
                1,
                7,
                &opts,
                &[None],
                |_| panic!("trace sink stops before the first solution"),
                |event| {
                    if !after_roots || matches!(event, VisitEvent::Branch { .. }) {
                        std::thread::sleep(Duration::from_millis(2));
                        Err("timing test sink stop".into())
                    } else {
                        Ok(())
                    }
                },
            )
            .unwrap();
            let timing = partition(&report);
            assert!(report.trace_stopped && !report.complete && !report.timed_out);
            assert_eq!(timing.callback_ns, 0);
            assert!(timing.traversal_other_ns >= 1_000_000);
            if after_roots {
                assert!(timing.native_f4_ns > 0 && timing.root_recovery_ns > 0);
            } else {
                assert_eq!(timing.native_f4_ns, 0);
                assert_eq!(timing.root_recovery_ns, 0);
            }
        }
    }

    #[test]
    fn batched_back_substitution_preserves_results_and_phase_partition() {
        let input = vec![vec![(vec![0, 2], 1), (vec![1, 0], 6)]];
        let domains = [Some(vec![4]), None];
        let mut results = Vec::new();
        for enabled in [false, true] {
            let opts = F4Options::new(Ordering::Grevlex, 4)
                .with_sibling_batch(true)
                .with_visit_timing(enabled);
            let mut solutions = Vec::new();
            let report = solve_visit(&input, 2, 7, &opts, &domains, |s| {
                solutions.push(s.to_vec());
                false
            })
            .unwrap();
            assert!(report.complete && report.batched_nodes > 0);
            if enabled {
                let timing = partition(&report);
                assert!(timing.root_recovery_ns > 0);
            } else {
                assert!(report.timings.is_none());
            }
            results.push((solutions, diagnostics(&report)));
        }
        assert_eq!(results[0], results[1]);
        let mut solutions = results.remove(0).0;
        solutions.sort();
        assert_eq!(solutions, vec![vec![4, 2], vec![4, 5]]);
    }

    #[test]
    fn cold_and_warm_trace_reuse_preserve_results_with_timing_enabled() {
        // The native reuse module's xy=1, x^2=1 fixture exercises both
        // learning and certified replay, with separately initialized pools.
        let input = vec![
            vec![(vec![1, 1], 1), (vec![0, 0], 4)],
            vec![(vec![2, 0], 1), (vec![0, 0], 4)],
        ];
        let domains = [Some((0..5).collect()), Some((0..5).collect())];
        let mut results = Vec::new();
        for enabled in [false, true] {
            let opts = F4Options::new(Ordering::Grevlex, 8).with_visit_timing(enabled);
            let mut pool = TracePool::new("visit-timing-control", 4, 10_000).unwrap();
            let mut runs = Vec::new();
            for _ in 0..2 {
                let mut solutions = Vec::new();
                let report = solve_visit_reusing(&input, 2, 5, &opts, &domains, &mut pool, |s| {
                    solutions.push(s.to_vec());
                    false
                })
                .unwrap();
                assert!(report.complete);
                if enabled {
                    let timing = partition(&report);
                    assert!(timing.native_f4_ns > 0 && timing.root_recovery_ns > 0);
                } else {
                    assert!(report.timings.is_none());
                }
                let mut sorted = solutions.clone();
                sorted.sort();
                assert_eq!(sorted, vec![vec![1, 1], vec![4, 4]]);
                let stats = pool.stats();
                runs.push((
                    solutions,
                    diagnostics(&report),
                    stats.learned,
                    stats.replay_attempts,
                    stats.accepted,
                    stats.certification_reductions,
                ));
            }
            assert!(pool.stats().accepted > 0);
            assert!(pool.stats().certification_reductions > 0);
            results.push(runs);
        }
        assert_eq!(results[0], results[1]);
    }
}

#[cfg(test)]
mod visit_accounting_tests {
    use super::*;

    const ACCOUNTED_TEST_P: u64 = 65_537;

    fn request(id: &str) -> VisitAccountingRequestV1 {
        VisitAccountingRequestV1 {
            binding: VisitAccountingBindingV1 {
                attempt_id: id.into(),
                protocol_id: "test.visit-accounting/v1".into(),
                case_id: format!("case-{id}"),
                arm_id: "normal-grevlex".into(),
                case_sha256: "11".repeat(32),
                system_sha256: "22".repeat(32),
                f4_source_sha256: "33".repeat(32),
                executable_sha256: "44".repeat(32),
            },
        }
    }

    fn in_owner_pool<T: Send>(f: impl FnOnce() -> T + Send) -> T {
        rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap()
            .install(f)
    }

    fn accounting(report: &VisitReport) -> &VisitAccountingV1 {
        report
            .accounting_v1
            .as_ref()
            .expect("accounted entry point returns its ledger")
    }

    fn begin_session<'a>(
        context: &'a VisitAccountingContext,
        id: &str,
    ) -> VisitAccountingSession<'a> {
        let opts = F4Options::new(Ordering::Grevlex, 4);
        VisitAccountingSession::begin(
            VisitAccountingBuilder::new(request(id), &opts, false),
            context,
        )
        .ok()
        .expect("test owns the accounted session")
    }

    fn phase_work(
        record: &VisitAccountingV1,
        phase: VisitAccountingPhaseV1,
    ) -> &VisitAccountingWorkV1 {
        &record
            .phases
            .iter()
            .find(|entry| entry.phase == phase)
            .expect("every accounting phase is serialized")
            .work
    }

    fn assert_single_persistent_root_payload(
        record: &VisitAccountingV1,
        requested_elements: usize,
        phase: VisitAccountingPhaseV1,
    ) {
        let root = phase_work(record, phase);
        let element_bytes = std::mem::size_of::<u64>() as u64;
        let requested_bytes = u64::try_from(requested_elements)
            .unwrap()
            .checked_mul(element_bytes)
            .unwrap();
        assert_eq!(root.allocation_requests, 1);
        assert_eq!(root.payload_bytes_requested, requested_bytes);
        assert!(root.payload_bytes_acquired >= requested_bytes);
        assert_eq!(root.payload_bytes_acquired % element_bytes, 0);
        assert_eq!(root.payload_bytes_released, root.payload_bytes_acquired);
        assert_eq!(record.total.allocation_requests, root.allocation_requests);
        assert_eq!(
            record.total.payload_bytes_requested,
            root.payload_bytes_requested
        );
        assert_eq!(
            record.total.payload_bytes_acquired,
            root.payload_bytes_acquired
        );
        assert_eq!(
            record.total.payload_bytes_released,
            root.payload_bytes_released
        );
        assert_eq!(
            record.memory.peak_live_payload_bytes,
            root.payload_bytes_acquired
        );
        assert_eq!(record.memory.peak_scratch_payload_bytes, 0);
    }

    fn assert_frobenius_root_payload_chain(record: &VisitAccountingV1) {
        let root = phase_work(record, VisitAccountingPhaseV1::RootExtraction);
        let traversal = phase_work(record, VisitAccountingPhaseV1::Traversal);
        // degree-two coefficients (3 u64), a two-root scratch result, two
        // (position, root) hits, and a two-root persistent ordered result.
        let word = u64::try_from(std::mem::size_of::<u64>()).unwrap();
        let hit = u64::try_from(std::mem::size_of::<(usize, u64)>()).unwrap();
        let persistent = 2 * word;
        let requested = 3 * word + 2 * word + 2 * hit + persistent;
        assert_eq!(root.allocation_requests, 4);
        assert_eq!(root.payload_bytes_requested, requested);
        assert_eq!(root.payload_bytes_acquired, requested);
        assert_eq!(root.payload_bytes_released, requested - persistent);
        assert_eq!(traversal.payload_bytes_released, persistent);
        assert_eq!(record.total.allocation_requests, 4);
        assert_eq!(record.total.payload_bytes_requested, requested);
        assert_eq!(record.total.payload_bytes_acquired, requested);
        assert_eq!(record.total.payload_bytes_released, requested);
        // Before filtering the coefficient, rational-result and hit buffers
        // are simultaneously live and all scratch-classified.
        let scratch_peak = 3 * word + 2 * word + 2 * hit;
        assert_eq!(record.memory.peak_live_payload_bytes, scratch_peak);
        assert_eq!(record.memory.peak_scratch_payload_bytes, scratch_peak);
    }

    fn assert_unrestricted_root_payload_chain(record: &VisitAccountingV1) {
        let root = phase_work(record, VisitAccountingPhaseV1::RootExtraction);
        let traversal = phase_work(record, VisitAccountingPhaseV1::Traversal);
        // degree-two coefficients (3 u64) overlap the persistent two-root
        // kernel output. The result remains owned through branch traversal.
        let word = u64::try_from(std::mem::size_of::<u64>()).unwrap();
        assert_eq!(root.allocation_requests, 2);
        assert_eq!(root.payload_bytes_requested, 5 * word);
        assert_eq!(root.payload_bytes_acquired, 5 * word);
        assert_eq!(root.payload_bytes_released, 3 * word);
        assert_eq!(traversal.payload_bytes_released, 2 * word);
        assert_eq!(record.total.allocation_requests, 2);
        assert_eq!(record.total.payload_bytes_requested, 5 * word);
        assert_eq!(record.total.payload_bytes_acquired, 5 * word);
        assert_eq!(record.total.payload_bytes_released, 5 * word);
        assert_eq!(record.memory.peak_live_payload_bytes, 5 * word);
        assert_eq!(record.memory.peak_scratch_payload_bytes, 3 * word);
    }

    fn assert_reconciles_in_modes(
        record: &VisitAccountingV1,
        ownership_mode: &str,
        accounting_token_mode: &str,
    ) {
        let mut sum = VisitAccountingWorkV1::default();
        for phase in &record.phases {
            sum.checked_add_assign(&phase.work).unwrap();
        }
        assert_eq!(sum, record.total);
        assert!(record.reconciliation.phase_sum_equals_total);
        assert!(record.reconciliation.memory_balanced);
        assert!(record.reconciliation.checked_arithmetic);
        assert!(!record.reconciliation.operation_tracking_complete);
        assert!(!record.reconciliation.memory_tracking_complete);
        assert!(!record.reconciliation.work_ownership_complete);
        assert_eq!(record.arm.ownership_mode, ownership_mode);
        assert_eq!(record.arm.accounting_token_mode, accounting_token_mode);
        assert_eq!(record.scope, "solve_visit_call_only");
        assert!(record.whole_collector_accounting_required);
        assert_eq!(record.memory.pending_allocation_requests_at_finish, 0);
        assert_eq!(record.memory.pending_payload_bytes_at_finish, 0);
        assert_eq!(record.memory.live_payload_bytes_at_finish, 0);
        assert_eq!(record.memory.live_scratch_payload_bytes_at_finish, 0);
    }

    fn assert_reconciles_in_mode(record: &VisitAccountingV1, ownership_mode: &str) {
        assert_reconciles_in_modes(
            record,
            ownership_mode,
            "borrowed_traversal_native_driver_gm_normalization_monic_wide_row_reducer_scalar_root_field_root_coefficients_value_filter_storage_token_tls_remaining_allocation_helpers_shadow_v1",
        );
    }

    fn assert_reconciles(record: &VisitAccountingV1) {
        assert_reconciles_in_mode(record, "caller_one_thread_rayon_tls_unproven");
    }

    fn assert_reconciles_rejected(record: &VisitAccountingV1) {
        assert_reconciles_in_modes(
            record,
            "caller_one_thread_rayon_tls_unproven",
            "not_started_preflight_rejected",
        );
    }

    fn begin_counter_overflow_session<'a>(
        context: &'a VisitAccountingContext,
        id: &str,
        opts: &F4Options,
        trace_sink: bool,
        counter: VisitAccountingCounter,
    ) -> VisitAccountingSession<'a> {
        let mut builder = VisitAccountingBuilder::new(request(id), opts, trace_sink);
        *counter.field(&mut builder.total) = u64::MAX;
        *counter.field(&mut builder.phases[VisitAccountingPhaseV1::Validation.index()]) = u64::MAX;
        VisitAccountingSession::begin(builder, context)
            .ok()
            .expect("test owns the accounted session")
    }

    fn assert_empty_accounting_stop(report: &F4Report) {
        assert!(report.basis.is_empty());
        assert!(!report.inconsistent && !report.timed_out);
        assert_eq!(report.degree_reached, 0);
        assert_eq!(report.solving_degree, 0);
        assert_eq!(report.steps, 0);
        assert_eq!(report.max_rows, 0);
        assert_eq!(report.max_cols, 0);
        assert_eq!(report.field_ops, 0);
        assert!(report.resource_limit.is_none());
    }

    fn assert_no_non_time_work(record: &VisitAccountingV1) {
        let mut work = record.total.clone();
        work.wall_ns = 0;
        work.thread_cpu_ns = 0;
        assert_eq!(work, VisitAccountingWorkV1::default());
    }

    fn assert_overflow_reconciles(record: &VisitAccountingV1) {
        let mut sum = VisitAccountingWorkV1::default();
        for phase in &record.phases {
            sum.checked_add_assign(&phase.work).unwrap();
        }
        assert_eq!(sum, record.total);
        assert!(record.reconciliation.phase_sum_equals_total);
        assert!(!record.reconciliation.checked_arithmetic);
        assert!(!record.reconciliation.operation_tracking_complete);
        assert!(!record.reconciliation.memory_tracking_complete);
        assert!(!record.reconciliation.work_ownership_complete);
        assert!(!record.accounting_complete);
        assert_eq!(
            record.arm.accounting_token_mode,
            "borrowed_traversal_native_driver_gm_normalization_monic_wide_row_reducer_scalar_root_field_root_coefficients_value_filter_storage_token_tls_remaining_allocation_helpers_shadow_v1"
        );
    }

    fn non_time_work(mut work: VisitAccountingWorkV1) -> VisitAccountingWorkV1 {
        work.wall_ns = 0;
        work.thread_cpu_ns = 0;
        work
    }

    fn non_time_non_payload_work(mut work: VisitAccountingWorkV1) -> VisitAccountingWorkV1 {
        work.allocation_requests = 0;
        work.payload_bytes_requested = 0;
        work.payload_bytes_acquired = 0;
        work.payload_bytes_released = 0;
        non_time_work(work)
    }

    type PairSnapshot = (usize, usize, Vec<u32>, u128, u32);

    fn pair_snapshots(pairs: &[Pair]) -> Vec<PairSnapshot> {
        pairs
            .iter()
            .map(|pair| (pair.i, pair.j, pair.lcm.clone(), pair.lcm_p, pair.degree))
            .collect()
    }

    fn run_gm_accounting_fixture(
        account: VisitHelperAccount<'_>,
    ) -> (
        Vec<(usize, u128)>,
        Vec<PairSnapshot>,
        Vec<PairSnapshot>,
        Vec<bool>,
    ) {
        let h = 0b0011u128;
        let lms = [0b0101u128, 0b1010, 0b0100, 0b0001];
        let mut pairs = vec![Pair {
            i: 0,
            j: 1,
            lcm: vec![1, 1, 1, 1],
            lcm_p: 0b1111,
            degree: 4,
        }];
        let mut above = Vec::new();
        let mut alive = vec![true; lms.len()];
        let selected = match gm_update(
            &h,
            |i| lms[i],
            &mut pairs,
            &mut above,
            |pair| pair.lcm_p,
            &mut alive,
            lms.len(),
            true,
            |a, b| (*a & *b) == *a,
            |a, b| *a | *b,
            |a, b| (*a & *b) == 0,
            None,
            None,
            account,
        ) {
            Ok(selected) => selected,
            Err(_) => panic!("unblocked GM accounting fixture stopped"),
        };
        (
            selected,
            pair_snapshots(&pairs),
            pair_snapshots(&above),
            alive,
        )
    }

    fn assert_gm_stops_before_closures_or_mutation(account: VisitHelperAccount<'_>) {
        let h = 0b0011u128;
        let lms = [0b0101u128, 0b1010, 0b0100, 0b0001];
        let mut pairs = vec![Pair {
            i: 0,
            j: 1,
            lcm: vec![1, 1, 1, 1],
            lcm_p: 0b1111,
            degree: 4,
        }];
        let mut above = Vec::new();
        let mut alive = vec![true; lms.len()];
        let pairs_before = pair_snapshots(&pairs);
        let alive_before = alive.clone();
        let closure_calls = std::cell::Cell::new(0usize);
        let result = gm_update(
            &h,
            |i| {
                closure_calls.set(closure_calls.get() + 1);
                lms[i]
            },
            &mut pairs,
            &mut above,
            |pair| {
                closure_calls.set(closure_calls.get() + 1);
                pair.lcm_p
            },
            &mut alive,
            lms.len(),
            true,
            |a, b| {
                closure_calls.set(closure_calls.get() + 1);
                (*a & *b) == *a
            },
            |a, b| {
                closure_calls.set(closure_calls.get() + 1);
                *a | *b
            },
            |a, b| {
                closure_calls.set(closure_calls.get() + 1);
                (*a & *b) == 0
            },
            None,
            None,
            account,
        );
        assert!(matches!(result, Err(F4Stop::Accounting)));
        assert_eq!(closure_calls.get(), 0);
        assert_eq!(pair_snapshots(&pairs), pairs_before);
        assert!(above.is_empty());
        assert_eq!(alive, alive_before);
    }

    #[test]
    fn gm_token_route_is_exact_and_does_not_double_charge_tls() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let legacy_context = VisitAccountingContext::new().unwrap();
            let legacy_session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(request("gm-exact-legacy-route"), &opts, false),
                &legacy_context,
            )
            .ok()
            .expect("test owns the accounted session");
            let legacy_account = VisitAccount::On(legacy_session.token());
            let (legacy_phase, control) =
                legacy_account.phase_scope(VisitAccountingPhaseV1::CriticalPairs);
            assert_eq!(control, VisitAccountingControl::Continue);
            let legacy = run_gm_accounting_fixture(VisitHelperAccount::LegacyTls);
            drop(legacy_phase);
            let legacy_record = legacy_session.finish(VisitDispositionV1::Incomplete);

            let owned_context = VisitAccountingContext::new().unwrap();
            let owned_session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(request("gm-exact-token-route"), &opts, false),
                &owned_context,
            )
            .ok()
            .expect("test owns the accounted session");
            let account = VisitAccount::On(owned_session.token());
            let (owned_phase, control) = account.phase_scope(VisitAccountingPhaseV1::CriticalPairs);
            assert_eq!(control, VisitAccountingControl::Continue);
            let owned = run_gm_accounting_fixture(account.into());
            drop(owned_phase);
            let owned_record = owned_session.finish(VisitDispositionV1::Incomplete);

            assert_eq!(owned, legacy);
            assert_eq!(owned.0, vec![(3, 0b0011)]);
            assert!(owned.1.is_empty() && owned.2.is_empty());
            assert_eq!(owned.3, vec![true; 4]);

            let mut expected = VisitAccountingWorkV1::default();
            expected.word_operations = 62;
            expected.comparisons = 2;
            expected.divisibility_tests = 10;
            expected.critical_pair_candidates = 4;
            for record in [&legacy_record, &owned_record] {
                assert_eq!(non_time_work(record.total.clone()), expected);
                let critical_pairs = record
                    .phases
                    .iter()
                    .find(|phase| phase.phase == VisitAccountingPhaseV1::CriticalPairs)
                    .unwrap()
                    .work
                    .clone();
                assert_eq!(non_time_work(critical_pairs), expected);
                assert_reconciles(record);
            }
            assert_eq!(
                non_time_work(legacy_record.total.clone()),
                non_time_work(owned_record.total.clone())
            );
        });
    }

    #[test]
    fn gm_token_route_is_copy_send_sync_and_rejects_wrong_owners_before_work() {
        fn assert_copy_send_sync<T: Copy + Send + Sync>() {}
        assert_copy_send_sync::<VisitAccountingToken<'static>>();
        assert_copy_send_sync::<VisitHelperAccount<'static>>();

        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let owning_context = VisitAccountingContext::new().unwrap();
            let wrong_context = VisitAccountingContext::new().unwrap();
            let mismatch_session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(request("gm-token-mismatch"), &opts, false),
                &owning_context,
            )
            .ok()
            .expect("test owns the accounted session");
            let owner = VisitAccount::On(mismatch_session.token());
            let (mismatch_phase, control) =
                owner.phase_scope(VisitAccountingPhaseV1::CriticalPairs);
            assert_eq!(control, VisitAccountingControl::Continue);
            assert_gm_stops_before_closures_or_mutation(VisitHelperAccount::Owned(
                wrong_context.unbound_test_token(),
            ));
            drop(mismatch_phase);

            let mismatch_record = mismatch_session.finish(VisitDispositionV1::Incomplete);
            let mismatch_blocker = mismatch_record.blocker.as_ref().unwrap();
            assert_eq!(mismatch_blocker.code, "accounting_token_mismatch");
            assert_eq!(
                mismatch_blocker.phase,
                Some(VisitAccountingPhaseV1::CriticalPairs)
            );
            assert_no_non_time_work(&mismatch_record);
            assert_reconciles(&mismatch_record);

            let foreign_context = VisitAccountingContext::new().unwrap();
            let foreign_session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(request("gm-token-foreign-thread"), &opts, false),
                &foreign_context,
            )
            .ok()
            .expect("test owns the accounted session");
            let foreign_account = VisitAccount::On(foreign_session.token());
            let (foreign_phase, control) =
                foreign_account.phase_scope(VisitAccountingPhaseV1::CriticalPairs);
            assert_eq!(control, VisitAccountingControl::Continue);
            let token = foreign_session.token();
            std::thread::scope(|scope| {
                scope
                    .spawn(move || {
                        assert_gm_stops_before_closures_or_mutation(VisitHelperAccount::Owned(
                            token,
                        ));
                    })
                    .join()
                    .unwrap();
            });
            assert_eq!(foreign_account.control(), VisitAccountingControl::Stop);
            drop(foreign_phase);

            let foreign_record = foreign_session.finish(VisitDispositionV1::Incomplete);
            let foreign_blocker = foreign_record.blocker.as_ref().unwrap();
            assert_eq!(foreign_blocker.code, "foreign_thread_work");
            assert_eq!(
                foreign_blocker.phase,
                Some(VisitAccountingPhaseV1::CriticalPairs)
            );
            assert_no_non_time_work(&foreign_record);
            assert_reconciles(&foreign_record);
        });
    }

    #[test]
    fn gm_helper_computed_overflow_clears_checked_arithmetic() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let legacy_context = VisitAccountingContext::new().unwrap();
            let legacy_session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(request("gm-computed-overflow-legacy"), &opts, false),
                &legacy_context,
            )
            .ok()
            .expect("test owns the accounted session");
            let legacy_account = VisitAccount::On(legacy_session.token());
            let (legacy_phase, control) =
                legacy_account.phase_scope(VisitAccountingPhaseV1::CriticalPairs);
            assert_eq!(control, VisitAccountingControl::Continue);
            assert_eq!(
                VisitHelperAccount::LegacyTls.charge_product(
                    VisitAccountingCounter::Comparisons,
                    usize::MAX,
                    2,
                ),
                VisitAccountingControl::Continue
            );
            drop(legacy_phase);
            let legacy_record = legacy_session.finish(VisitDispositionV1::Incomplete);

            let owned_context = VisitAccountingContext::new().unwrap();
            let owned_session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(request("gm-computed-overflow-owned"), &opts, false),
                &owned_context,
            )
            .ok()
            .expect("test owns the accounted session");
            let owned_account = VisitAccount::On(owned_session.token());
            let (owned_phase, control) =
                owned_account.phase_scope(VisitAccountingPhaseV1::CriticalPairs);
            assert_eq!(control, VisitAccountingControl::Continue);
            assert_eq!(
                VisitHelperAccount::from(owned_account).charge_product(
                    VisitAccountingCounter::Comparisons,
                    usize::MAX,
                    2,
                ),
                VisitAccountingControl::Stop
            );
            drop(owned_phase);
            let owned_record = owned_session.finish(VisitDispositionV1::Incomplete);

            for record in [&legacy_record, &owned_record] {
                let blocker = record.blocker.as_ref().unwrap();
                assert_eq!(blocker.code, "counter_overflow");
                assert_eq!(blocker.phase, Some(VisitAccountingPhaseV1::CriticalPairs));
                assert_eq!(blocker.counter, Some("comparisons"));
                assert_no_non_time_work(record);
                assert!(!record.reconciliation.checked_arithmetic);
                assert!(record.reconciliation.phase_sum_equals_total);
                assert!(!record.reconciliation.operation_tracking_complete);
                assert!(!record.reconciliation.memory_tracking_complete);
                assert!(!record.reconciliation.work_ownership_complete);
                assert!(!record.accounting_complete);
            }
        });
    }

    #[test]
    fn gm_late_overflow_stops_before_the_next_uncharged_operation() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let context = VisitAccountingContext::new().unwrap();
            let session = begin_counter_overflow_session(
                &context,
                "gm-late-candidate-overflow",
                &opts,
                false,
                VisitAccountingCounter::CriticalPairCandidates,
            );
            let account = VisitAccount::On(session.token());
            let (phase, control) = account.phase_scope(VisitAccountingPhaseV1::CriticalPairs);
            assert_eq!(control, VisitAccountingControl::Continue);

            let h = 0b0011u128;
            let lms = [0b0101u128, 0b1010, 0b0100, 0b0001];
            let mut pairs = vec![Pair {
                i: 0,
                j: 1,
                lcm: vec![1, 1, 1, 1],
                lcm_p: 0b1111,
                degree: 4,
            }];
            let mut above = Vec::new();
            let mut alive = vec![true; lms.len()];
            let alive_before = alive.clone();
            let lm_calls = std::cell::Cell::new(0usize);
            let pair_lcm_calls = std::cell::Cell::new(0usize);
            let div_calls = std::cell::Cell::new(0usize);
            let lcm_calls = std::cell::Cell::new(0usize);
            let coprime_calls = std::cell::Cell::new(0usize);
            let result = gm_update(
                &h,
                |i| {
                    lm_calls.set(lm_calls.get() + 1);
                    lms[i]
                },
                &mut pairs,
                &mut above,
                |pair| {
                    pair_lcm_calls.set(pair_lcm_calls.get() + 1);
                    pair.lcm_p
                },
                &mut alive,
                lms.len(),
                true,
                |a, b| {
                    div_calls.set(div_calls.get() + 1);
                    (*a & *b) == *a
                },
                |a, b| {
                    lcm_calls.set(lcm_calls.get() + 1);
                    *a | *b
                },
                |a, b| {
                    coprime_calls.set(coprime_calls.get() + 1);
                    (*a & *b) == 0
                },
                None,
                None,
                account.into(),
            );
            assert!(matches!(result, Err(F4Stop::Accounting)));
            // Criterion B was fully charged and may mutate its pair list. The
            // failed candidate charge must stop before the first candidate's
            // lm/divisibility/coprimality/lcm work or any alive mutation.
            assert!(pairs.is_empty() && above.is_empty());
            assert_eq!(alive, alive_before);
            assert_eq!(pair_lcm_calls.get(), 1);
            assert_eq!(lm_calls.get(), 2);
            assert_eq!(div_calls.get(), 1);
            assert_eq!(lcm_calls.get(), 2);
            assert_eq!(coprime_calls.get(), 0);
            drop(phase);

            let record = session.finish(VisitDispositionV1::Incomplete);
            let blocker = record.blocker.as_ref().unwrap();
            assert_eq!(blocker.code, "counter_overflow");
            assert_eq!(blocker.phase, Some(VisitAccountingPhaseV1::CriticalPairs));
            assert_eq!(blocker.counter, Some("critical_pair_candidates"));
            assert_eq!(record.total.word_operations, 30);
            assert_eq!(record.total.comparisons, 2);
            assert_eq!(record.total.divisibility_tests, 1);
            assert_eq!(record.total.critical_pair_candidates, u64::MAX);
            assert!(!record.reconciliation.checked_arithmetic);
            assert!(record.reconciliation.phase_sum_equals_total);
            assert!(!record.accounting_complete);
        });
    }

    #[test]
    fn gm_word_overflow_stops_before_closures_or_mutation() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let context = VisitAccountingContext::new().unwrap();
            let session = begin_counter_overflow_session(
                &context,
                "gm-word-overflow",
                &opts,
                false,
                VisitAccountingCounter::WordOperations,
            );
            let account = VisitAccount::On(session.token());
            let (phase, control) = account.phase_scope(VisitAccountingPhaseV1::CriticalPairs);
            assert_eq!(control, VisitAccountingControl::Continue);
            assert_gm_stops_before_closures_or_mutation(account.into());
            drop(phase);

            let record = session.finish(VisitDispositionV1::Incomplete);
            let blocker = record.blocker.as_ref().unwrap();
            assert_eq!(blocker.code, "counter_overflow");
            assert_eq!(blocker.phase, Some(VisitAccountingPhaseV1::CriticalPairs));
            assert_eq!(blocker.counter, Some("word_operations"));
            assert_eq!(record.total.word_operations, u64::MAX);
            assert_eq!(record.total.comparisons, 0);
            assert_eq!(record.total.divisibility_tests, 0);
            assert_eq!(record.total.critical_pair_candidates, 0);
            assert!(!record.reconciliation.checked_arithmetic);
            assert!(record.reconciliation.phase_sum_equals_total);
            assert!(!record.reconciliation.operation_tracking_complete);
            assert!(!record.reconciliation.memory_tracking_complete);
            assert!(!record.reconciliation.work_ownership_complete);
            assert!(!record.accounting_complete);
            assert_eq!(
                record.arm.accounting_token_mode,
                "borrowed_traversal_native_driver_gm_normalization_monic_wide_row_reducer_scalar_root_field_root_coefficients_value_filter_storage_token_tls_remaining_allocation_helpers_shadow_v1"
            );
        });
    }

    fn normalization_fixture() -> Poly {
        vec![(vec![2], 2), (vec![1], 2), (vec![2], 5), (vec![0], 3)]
    }

    fn run_normalization_accounting_fixture(account: VisitHelperAccount<'_>) -> Poly {
        match normalise_owned_routed(normalization_fixture(), 7, Ordering::Grevlex, account) {
            Ok(normalized) => normalized,
            Err(_) => panic!("unblocked normalization accounting fixture stopped"),
        }
    }

    #[test]
    fn normalization_token_route_is_exact_and_does_not_double_charge_tls() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let legacy_context = VisitAccountingContext::new().unwrap();
            let legacy_session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(
                    request("normalization-exact-legacy-route"),
                    &opts,
                    false,
                ),
                &legacy_context,
            )
            .ok()
            .expect("test owns the accounted session");
            let legacy_account = VisitAccount::On(legacy_session.token());
            let (legacy_phase, control) =
                legacy_account.phase_scope(VisitAccountingPhaseV1::InputNormalization);
            assert_eq!(control, VisitAccountingControl::Continue);
            let legacy = run_normalization_accounting_fixture(VisitHelperAccount::LegacyTls);
            drop(legacy_phase);
            let legacy_record = legacy_session.finish(VisitDispositionV1::Incomplete);

            let owned_context = VisitAccountingContext::new().unwrap();
            let owned_session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(
                    request("normalization-exact-token-route"),
                    &opts,
                    false,
                ),
                &owned_context,
            )
            .ok()
            .expect("test owns the accounted session");
            let owned_account = VisitAccount::On(owned_session.token());
            let (owned_phase, control) =
                owned_account.phase_scope(VisitAccountingPhaseV1::InputNormalization);
            assert_eq!(control, VisitAccountingControl::Continue);
            let owned = run_normalization_accounting_fixture(owned_account.into());
            drop(owned_phase);
            let owned_record = owned_session.finish(VisitDispositionV1::Incomplete);

            let expected_output = vec![(vec![1], 1), (vec![0], 5)];
            assert_eq!(legacy, expected_output);
            assert_eq!(owned, expected_output);
            let mut expected = VisitAccountingWorkV1::default();
            expected.word_operations = 12;
            expected.sort_comparisons = 8;
            expected.field_additions = 1;
            expected.field_inversions = 1;
            expected.field_multiplications = 2;
            for record in [&legacy_record, &owned_record] {
                assert_eq!(non_time_work(record.total.clone()), expected);
                let phase = record
                    .phases
                    .iter()
                    .find(|phase| phase.phase == VisitAccountingPhaseV1::InputNormalization)
                    .unwrap()
                    .work
                    .clone();
                assert_eq!(non_time_work(phase), expected);
                assert_reconciles(record);
            }
            assert_eq!(
                non_time_work(legacy_record.total.clone()),
                non_time_work(owned_record.total.clone())
            );
        });
    }

    #[test]
    fn normalization_token_route_matches_legacy_across_cancellation_patterns() {
        in_owner_pool(|| {
            let mut state = 0x6e6f_726d_5f72_6f75u64;
            let mut cases = Vec::new();
            for case in 0..240usize {
                let p = [2u64, 3, 5, 7, 31][case % 5];
                let ord = [Ordering::Lex, Ordering::Grlex, Ordering::Grevlex][case % 3];
                let len = case % 17;
                let mut terms = Vec::with_capacity(len);
                for _ in 0..len {
                    state = state
                        .wrapping_mul(0x5851_f42d_4c95_7f2d)
                        .wrapping_add(0x1405_7b7e_f767_814f);
                    let e0 = (state & 3) as u32;
                    let e1 = ((state >> 7) & 3) as u32;
                    let coefficient = (state >> 13) % (2 * p + 1);
                    terms.push((vec![e0, e1], coefficient));
                }
                let expected = normalise_owned(terms.clone(), p, ord);
                cases.push((terms, p, ord, expected));
            }

            let opts = F4Options::new(Ordering::Grevlex, 4);
            let context = VisitAccountingContext::new().unwrap();
            let session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(
                    request("normalization-cancellation-parity"),
                    &opts,
                    false,
                ),
                &context,
            )
            .ok()
            .expect("test owns the accounted session");
            let account = VisitAccount::On(session.token());
            let (phase, control) = account.phase_scope(VisitAccountingPhaseV1::InputNormalization);
            assert_eq!(control, VisitAccountingControl::Continue);
            for (terms, p, ord, expected) in cases {
                let actual = match normalise_owned_routed(terms, p, ord, account.into()) {
                    Ok(actual) => actual,
                    Err(_) => panic!("unblocked routed normalization stopped"),
                };
                assert_eq!(actual, expected);
            }
            drop(phase);
            let record = session.finish(VisitDispositionV1::Incomplete);
            assert_reconciles(&record);
        });
    }

    #[test]
    fn monic_token_route_is_exact_and_does_not_double_charge_tls() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let input = vec![(vec![1], 2), (vec![0], 3)];
            let run = |id: &str, route: bool| {
                let context = VisitAccountingContext::new().unwrap();
                let session = VisitAccountingSession::begin(
                    VisitAccountingBuilder::new(request(id), &opts, false),
                    &context,
                )
                .ok()
                .expect("test owns the accounted session");
                let account = VisitAccount::On(session.token());
                let (phase, control) = account.phase_scope(VisitAccountingPhaseV1::BasisCleanup);
                assert_eq!(control, VisitAccountingControl::Continue);
                let helper = if route {
                    VisitHelperAccount::from(account)
                } else {
                    VisitHelperAccount::LegacyTls
                };
                let output = match make_monic_routed(input.clone(), 7, helper) {
                    Ok(output) => output,
                    Err(_) => panic!("unblocked monic accounting fixture stopped"),
                };
                drop(phase);
                let record = session.finish(VisitDispositionV1::Incomplete);
                (output, record)
            };
            let (legacy, legacy_record) = run("monic-exact-legacy-route", false);
            let (owned, owned_record) = run("monic-exact-token-route", true);
            assert_eq!(legacy, vec![(vec![1], 1), (vec![0], 5)]);
            assert_eq!(owned, legacy);
            let mut expected = VisitAccountingWorkV1::default();
            expected.field_inversions = 1;
            expected.field_multiplications = 2;
            for record in [&legacy_record, &owned_record] {
                assert_eq!(non_time_work(record.total.clone()), expected);
                assert_reconciles(record);
            }
        });
    }

    #[test]
    fn normalization_token_route_rejects_wrong_and_foreign_owners_before_work() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let owning_context = VisitAccountingContext::new().unwrap();
            let wrong_context = VisitAccountingContext::new().unwrap();
            let mismatch_session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(request("normalization-token-mismatch"), &opts, false),
                &owning_context,
            )
            .ok()
            .expect("test owns the accounted session");
            let owner = VisitAccount::On(mismatch_session.token());
            let (mismatch_phase, control) =
                owner.phase_scope(VisitAccountingPhaseV1::InputNormalization);
            assert_eq!(control, VisitAccountingControl::Continue);
            let wrong = VisitHelperAccount::Owned(wrong_context.unbound_test_token());
            assert!(matches!(
                normalise_routed(&[], 0, Ordering::Grevlex, wrong),
                Err(F4Stop::Accounting)
            ));
            assert!(matches!(
                normalise_routed(&[(vec![], 1)], 0, Ordering::Grevlex, wrong),
                Err(F4Stop::Accounting)
            ));
            let mut polynomial = vec![(vec![], 1)];
            let before = polynomial.clone();
            assert!(matches!(
                scale_monic_routed(&mut polynomial, 1, wrong),
                Err(F4Stop::Accounting)
            ));
            assert_eq!(polynomial, before);
            drop(mismatch_phase);
            let mismatch_record = mismatch_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(
                mismatch_record.blocker.as_ref().unwrap().code,
                "accounting_token_mismatch"
            );
            assert_no_non_time_work(&mismatch_record);
            assert_reconciles(&mismatch_record);

            let foreign_context = VisitAccountingContext::new().unwrap();
            let foreign_session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(
                    request("normalization-token-foreign-thread"),
                    &opts,
                    false,
                ),
                &foreign_context,
            )
            .ok()
            .expect("test owns the accounted session");
            let foreign_account = VisitAccount::On(foreign_session.token());
            let (foreign_phase, control) =
                foreign_account.phase_scope(VisitAccountingPhaseV1::InputNormalization);
            assert_eq!(control, VisitAccountingControl::Continue);
            let token = foreign_session.token();
            std::thread::scope(|scope| {
                scope
                    .spawn(move || {
                        let helper = VisitHelperAccount::Owned(token);
                        assert!(matches!(
                            normalise_routed(&[], 0, Ordering::Grevlex, helper),
                            Err(F4Stop::Accounting)
                        ));
                        assert!(matches!(
                            normalise_routed(&[(vec![], 1)], 0, Ordering::Grevlex, helper),
                            Err(F4Stop::Accounting)
                        ));
                        let mut polynomial = vec![(vec![], 1)];
                        let before = polynomial.clone();
                        assert!(matches!(
                            scale_monic_routed(&mut polynomial, 1, helper),
                            Err(F4Stop::Accounting)
                        ));
                        assert_eq!(polynomial, before);
                    })
                    .join()
                    .unwrap();
            });
            assert_eq!(foreign_account.control(), VisitAccountingControl::Stop);
            drop(foreign_phase);
            let foreign_record = foreign_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(
                foreign_record.blocker.as_ref().unwrap().code,
                "foreign_thread_work"
            );
            assert_no_non_time_work(&foreign_record);
            assert_reconciles(&foreign_record);
        });
    }

    #[test]
    fn normalization_checked_cost_overflows_fail_closed() {
        if usize::BITS != 64 {
            return;
        }
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let legacy_context = VisitAccountingContext::new().unwrap();
            let legacy_session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(
                    request("normalization-cost-overflow-legacy"),
                    &opts,
                    false,
                ),
                &legacy_context,
            )
            .ok()
            .expect("test owns the accounted session");
            let legacy_cost = match normalisation_cost(usize::MAX, VisitHelperAccount::LegacyTls) {
                Ok(cost) => cost,
                Err(_) => panic!("legacy cost accounting cannot stop"),
            };
            assert_eq!(legacy_cost, (u64::MAX, u64::MAX));
            let legacy_record = legacy_session.finish(VisitDispositionV1::Incomplete);

            let owned_context = VisitAccountingContext::new().unwrap();
            let owned_session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(
                    request("normalization-cost-overflow-owned"),
                    &opts,
                    false,
                ),
                &owned_context,
            )
            .ok()
            .expect("test owns the accounted session");
            let owned_account = VisitAccount::On(owned_session.token());
            assert!(matches!(
                normalisation_cost(usize::MAX, owned_account.into()),
                Err(F4Stop::Accounting)
            ));
            let owned_record = owned_session.finish(VisitDispositionV1::Incomplete);

            for record in [&legacy_record, &owned_record] {
                let blocker = record.blocker.as_ref().unwrap();
                assert_eq!(blocker.code, "counter_overflow");
                assert_eq!(blocker.counter, Some("sort_comparisons"));
                assert_no_non_time_work(record);
                assert!(!record.reconciliation.checked_arithmetic);
                assert!(record.reconciliation.phase_sum_equals_total);
                assert!(!record.accounting_complete);
            }

            let sum_context = VisitAccountingContext::new().unwrap();
            let sum_session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(
                    request("normalization-sum-overflow-owned"),
                    &opts,
                    false,
                ),
                &sum_context,
            )
            .ok()
            .expect("test owns the accounted session");
            let sum_account = VisitAccount::On(sum_session.token());
            let terms = usize::try_from(u64::MAX / 60 + 1).unwrap();
            assert!(matches!(
                normalisation_cost(terms, sum_account.into()),
                Err(F4Stop::Accounting)
            ));
            let sum_record = sum_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(
                sum_record.blocker.as_ref().unwrap().counter,
                Some("word_operations")
            );
            assert_no_non_time_work(&sum_record);
            assert!(!sum_record.reconciliation.checked_arithmetic);
        });
    }

    #[test]
    fn normalization_and_monic_overflows_stop_at_prefix_boundaries() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);

            let word_context = VisitAccountingContext::new().unwrap();
            let word_session = begin_counter_overflow_session(
                &word_context,
                "normalization-word-overflow",
                &opts,
                false,
                VisitAccountingCounter::WordOperations,
            );
            let word_account = VisitAccount::On(word_session.token());
            let (word_phase, control) =
                word_account.phase_scope(VisitAccountingPhaseV1::InputNormalization);
            assert_eq!(control, VisitAccountingControl::Continue);
            assert!(matches!(
                normalise_owned_routed(
                    normalization_fixture(),
                    7,
                    Ordering::Grevlex,
                    word_account.into(),
                ),
                Err(F4Stop::Accounting)
            ));
            drop(word_phase);
            let word_record = word_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(word_record.total.word_operations, u64::MAX);
            assert_eq!(word_record.total.sort_comparisons, 0);
            assert_eq!(word_record.total.field_additions, 0);
            assert_eq!(word_record.total.field_inversions, 0);
            assert_eq!(word_record.total.field_multiplications, 0);
            assert_overflow_reconciles(&word_record);

            let sort_context = VisitAccountingContext::new().unwrap();
            let sort_session = begin_counter_overflow_session(
                &sort_context,
                "normalization-sort-overflow",
                &opts,
                false,
                VisitAccountingCounter::SortComparisons,
            );
            let sort_account = VisitAccount::On(sort_session.token());
            let (sort_phase, control) =
                sort_account.phase_scope(VisitAccountingPhaseV1::InputNormalization);
            assert_eq!(control, VisitAccountingControl::Continue);
            assert!(matches!(
                normalise_owned_routed(
                    normalization_fixture(),
                    7,
                    Ordering::Grevlex,
                    sort_account.into(),
                ),
                Err(F4Stop::Accounting)
            ));
            drop(sort_phase);
            let sort_record = sort_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(sort_record.total.word_operations, 12);
            assert_eq!(sort_record.total.sort_comparisons, u64::MAX);
            assert_eq!(sort_record.total.field_additions, 0);
            assert_eq!(sort_record.total.field_inversions, 0);
            assert_eq!(sort_record.total.field_multiplications, 0);
            assert_overflow_reconciles(&sort_record);

            let add_context = VisitAccountingContext::new().unwrap();
            let add_session = begin_counter_overflow_session(
                &add_context,
                "normalization-add-overflow",
                &opts,
                false,
                VisitAccountingCounter::FieldAdditions,
            );
            let add_account = VisitAccount::On(add_session.token());
            let (add_phase, control) =
                add_account.phase_scope(VisitAccountingPhaseV1::InputNormalization);
            assert_eq!(control, VisitAccountingControl::Continue);
            assert!(matches!(
                normalise_owned_routed(
                    normalization_fixture(),
                    7,
                    Ordering::Grevlex,
                    add_account.into(),
                ),
                Err(F4Stop::Accounting)
            ));
            drop(add_phase);
            let add_record = add_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(add_record.total.word_operations, 12);
            assert_eq!(add_record.total.sort_comparisons, 8);
            assert_eq!(add_record.total.field_additions, u64::MAX);
            assert_eq!(add_record.total.field_inversions, 0);
            assert_eq!(add_record.total.field_multiplications, 0);
            assert_overflow_reconciles(&add_record);

            let inv_context = VisitAccountingContext::new().unwrap();
            let inv_session = begin_counter_overflow_session(
                &inv_context,
                "monic-inversion-overflow",
                &opts,
                false,
                VisitAccountingCounter::FieldInversions,
            );
            let inv_account = VisitAccount::On(inv_session.token());
            let (inv_phase, control) =
                inv_account.phase_scope(VisitAccountingPhaseV1::BasisCleanup);
            assert_eq!(control, VisitAccountingControl::Continue);
            let mut inv_polynomial = vec![(vec![1], 2), (vec![0], 3)];
            let inv_before = inv_polynomial.clone();
            assert!(matches!(
                scale_monic_routed(&mut inv_polynomial, 1, inv_account.into()),
                Err(F4Stop::Accounting)
            ));
            assert_eq!(inv_polynomial, inv_before);
            drop(inv_phase);
            let inv_record = inv_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(inv_record.total.field_inversions, u64::MAX);
            assert_eq!(inv_record.total.field_multiplications, 0);
            assert_overflow_reconciles(&inv_record);

            let mul_context = VisitAccountingContext::new().unwrap();
            let mul_session = begin_counter_overflow_session(
                &mul_context,
                "monic-multiplication-overflow",
                &opts,
                false,
                VisitAccountingCounter::FieldMultiplications,
            );
            let mul_account = VisitAccount::On(mul_session.token());
            let (mul_phase, control) =
                mul_account.phase_scope(VisitAccountingPhaseV1::BasisCleanup);
            assert_eq!(control, VisitAccountingControl::Continue);
            let mut mul_polynomial = vec![(vec![1], 2), (vec![0], 3)];
            let mul_before = mul_polynomial.clone();
            assert!(matches!(
                scale_monic_routed(&mut mul_polynomial, 7, mul_account.into()),
                Err(F4Stop::Accounting)
            ));
            assert_eq!(mul_polynomial, mul_before);
            drop(mul_phase);
            let mul_record = mul_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(mul_record.total.field_inversions, 1);
            assert_eq!(mul_record.total.field_multiplications, u64::MAX);
            assert_overflow_reconciles(&mul_record);
        });
    }

    fn run_wide_rref_accounting_fixture(
        id: &str,
        input: Vec<Vec<u64>>,
        owned: bool,
    ) -> (Vec<Vec<u64>>, Vec<usize>, VisitAccountingV1) {
        let opts = F4Options::new(Ordering::Grevlex, 4);
        let context = VisitAccountingContext::new().unwrap();
        let session = VisitAccountingSession::begin(
            VisitAccountingBuilder::new(request(id), &opts, false),
            &context,
        )
        .ok()
        .expect("test owns the accounted session");
        let account = VisitAccount::On(session.token());
        let (phase, control) = account.phase_scope(VisitAccountingPhaseV1::RowReduction);
        assert_eq!(control, VisitAccountingControl::Continue);
        let helper = if owned {
            VisitHelperAccount::from(account)
        } else {
            VisitHelperAccount::LegacyTls
        };
        let mut rows = input;
        let pivots = rref_routed(&mut rows, Barrett::new(2_147_483_647), None, helper)
            .expect("unblocked RREF accounting fixture")
            .expect("fixture has no deadline");
        drop(phase);
        let record = session.finish(VisitDispositionV1::Incomplete);
        (rows, pivots, record)
    }

    #[test]
    fn wide_rref_token_route_is_exact_and_does_not_double_charge_tls() {
        in_owner_pool(|| {
            let input = vec![vec![2, 3, 0], vec![4, 1, 5]];
            let legacy =
                run_wide_rref_accounting_fixture("wide-rref-exact-legacy", input.clone(), false);
            let owned = run_wide_rref_accounting_fixture("wide-rref-exact-owned", input, true);
            let expected_rows = vec![vec![1, 0, 1_073_741_825], vec![0, 1, 2_147_483_646]];
            assert_eq!(legacy.0, expected_rows);
            assert_eq!(owned.0, expected_rows);
            assert_eq!(legacy.1, vec![0, 1]);
            assert_eq!(owned.1, legacy.1);

            let mut expected = VisitAccountingWorkV1::default();
            expected.word_operations = 2;
            expected.row_operations = 8;
            expected.field_multiplications = 8;
            expected.field_additions = 4;
            expected.field_inversions = 2;
            expected.row_reads = 12;
            expected.row_writes = 8;
            for record in [&legacy.2, &owned.2] {
                assert_eq!(non_time_work(record.total.clone()), expected);
                assert_reconciles(record);
            }
        });
    }

    #[test]
    fn wide_rref_owned_matches_legacy_deterministic_panel() {
        in_owner_pool(|| {
            const P: u64 = 2_147_483_647;
            let mut state = 0x7265_6475_6365_725fu64;
            let mut controls = Vec::new();
            for case in 0..64usize {
                let row_count = case % 7;
                let column_count = (case * 5) % 11;
                let mut rows = vec![vec![0; column_count]; row_count];
                for (row_index, row) in rows.iter_mut().enumerate() {
                    for (column_index, value) in row.iter_mut().enumerate() {
                        state = state
                            .wrapping_mul(6_364_136_223_846_793_005)
                            .wrapping_add(1_442_695_040_888_963_407);
                        *value = if (case + row_index + column_index) % 5 == 0 {
                            0
                        } else {
                            state % P
                        };
                    }
                }
                let mut expected_rows = rows.clone();
                let expected_pivots = rref(&mut expected_rows, Barrett::new(P), None).unwrap();
                controls.push((rows, expected_rows, expected_pivots));
            }

            let opts = F4Options::new(Ordering::Grevlex, 4);
            let context = VisitAccountingContext::new().unwrap();
            let session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(request("wide-rref-panel"), &opts, false),
                &context,
            )
            .ok()
            .expect("test owns the accounted session");
            let account = VisitAccount::On(session.token());
            let (phase, control) = account.phase_scope(VisitAccountingPhaseV1::RowReduction);
            assert_eq!(control, VisitAccountingControl::Continue);
            for (mut rows, expected_rows, expected_pivots) in controls {
                let pivots = rref_routed(
                    &mut rows,
                    Barrett::new(P),
                    None,
                    VisitHelperAccount::from(account),
                )
                .expect("panel accounting remains admitted")
                .expect("panel has no deadline");
                assert_eq!(rows, expected_rows);
                assert_eq!(pivots, expected_pivots);
            }
            drop(phase);
            let record = session.finish(VisitDispositionV1::Incomplete);
            assert!(record.total.row_operations > 0);
            assert_reconciles(&record);
        });
    }

    #[test]
    fn wide_rref_owned_matches_one_worker_legacy_rayon_and_sparse_tail() {
        in_owner_pool(|| {
            let dense = vec![vec![1u64; 33]; 1_026];
            let legacy = run_wide_rref_accounting_fixture(
                "wide-rref-rayon-threshold-legacy",
                dense.clone(),
                false,
            );
            let owned =
                run_wide_rref_accounting_fixture("wide-rref-rayon-threshold-owned", dense, true);
            assert_eq!(legacy.0, vec![vec![1; 33]]);
            assert_eq!(owned.0, legacy.0);
            assert_eq!(legacy.1, vec![0]);
            assert_eq!(owned.1, legacy.1);
            let mut expected = VisitAccountingWorkV1::default();
            expected.word_operations = 32_801;
            expected.row_operations = 33_858;
            expected.field_multiplications = 33_858;
            expected.field_additions = 33_825;
            expected.field_inversions = 1;
            expected.row_reads = 67_683;
            expected.row_writes = 33_858;
            for record in [&legacy.2, &owned.2] {
                assert_eq!(non_time_work(record.total.clone()), expected);
                assert_reconciles(record);
            }

            let mut first = vec![0u64; 40];
            first[0] = 2;
            first[39] = 4;
            let mut second = vec![0u64; 40];
            second[0] = 3;
            second[1] = 5;
            second[39] = 7;
            let sparse_input = vec![first, second];
            let sparse_legacy = run_wide_rref_accounting_fixture(
                "wide-rref-sparse-tail-legacy",
                sparse_input.clone(),
                false,
            );
            let sparse_owned =
                run_wide_rref_accounting_fixture("wide-rref-sparse-tail-owned", sparse_input, true);
            assert_eq!(sparse_owned.0, sparse_legacy.0);
            assert_eq!(sparse_owned.1, sparse_legacy.1);
            assert_eq!(
                non_time_work(sparse_owned.2.total.clone()),
                non_time_work(sparse_legacy.2.total.clone())
            );
            assert_reconciles(&sparse_legacy.2);
            assert_reconciles(&sparse_owned.2);
        });
    }

    #[test]
    fn wide_pair_cascade_owned_route_is_exact() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let context = VisitAccountingContext::new().unwrap();
            let session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(request("wide-pair-cascade"), &opts, false),
                &context,
            )
            .ok()
            .expect("test owns the accounted session");
            let account = VisitAccount::On(session.token());
            let (phase, control) = account.phase_scope(VisitAccountingPhaseV1::RowReduction);
            assert_eq!(control, VisitAccountingControl::Continue);
            let row = vec![(0, 4), (1, 5)];
            let reducers = vec![vec![(0, 1), (1, 2), (2, 3)]];
            let reducer_at = vec![0, u32::MAX, u32::MAX];
            for p in [2_147_483_647u64, ACCOUNTED_TEST_P] {
                let lazy_limit = ((u64::MAX - p) / ((p - 1) * (p - 1))) as usize;
                let output = reduce_pair_row_wide_owned(
                    &row,
                    &reducers,
                    &reducer_at,
                    &[1, 2],
                    3,
                    p,
                    Barrett::new(p),
                    lazy_limit,
                    None,
                    account.into(),
                )
                .expect("cascade accounting remains admitted")
                .expect("fixture has no deadline");
                assert_eq!(output, vec![p - 3, p - 12]);
            }
            drop(phase);
            let record = session.finish(VisitDispositionV1::Incomplete);
            let mut expected = VisitAccountingWorkV1::default();
            expected.row_operations = 4;
            expected.field_multiplications = 4;
            expected.field_additions = 4;
            expected.row_reads = 8;
            expected.row_writes = 4;
            assert_eq!(non_time_work(record.total.clone()), expected);
            assert_reconciles(&record);
        });
    }

    #[test]
    fn wide_reducers_reject_wrong_and_foreign_owners_before_work() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let owner_context = VisitAccountingContext::new().unwrap();
            let wrong_context = VisitAccountingContext::new().unwrap();
            let mismatch_session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(request("wide-reducer-token-mismatch"), &opts, false),
                &owner_context,
            )
            .ok()
            .expect("test owns the accounted session");
            let owner = VisitAccount::On(mismatch_session.token());
            let (phase, control) = owner.phase_scope(VisitAccountingPhaseV1::RowReduction);
            assert_eq!(control, VisitAccountingControl::Continue);
            let wrong = VisitHelperAccount::Owned(wrong_context.unbound_test_token());
            let mut rows = vec![vec![1u64]];
            let before = rows.clone();
            assert!(matches!(
                rref_routed(&mut rows, Barrett { p: 0, m: 0 }, None, wrong),
                Err(F4Stop::Accounting)
            ));
            assert_eq!(rows, before);
            assert!(matches!(
                reduce_skipping_routed(&[], None, usize::MAX, 0, Ordering::Grevlex, wrong),
                Err(F4Stop::Accounting)
            ));
            drop(phase);
            let mismatch_record = mismatch_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(
                mismatch_record.blocker.as_ref().unwrap().code,
                "accounting_token_mismatch"
            );
            assert_no_non_time_work(&mismatch_record);
            assert_reconciles(&mismatch_record);

            let foreign_context = VisitAccountingContext::new().unwrap();
            let foreign_session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(request("wide-reducer-foreign"), &opts, false),
                &foreign_context,
            )
            .ok()
            .expect("test owns the accounted session");
            let foreign_account = VisitAccount::On(foreign_session.token());
            let (foreign_phase, control) =
                foreign_account.phase_scope(VisitAccountingPhaseV1::RowReduction);
            assert_eq!(control, VisitAccountingControl::Continue);
            let token = foreign_session.token();
            let returned = std::thread::scope(|scope| {
                scope
                    .spawn(move || {
                        let mut rows = vec![vec![1u64]];
                        let before = rows.clone();
                        assert!(matches!(
                            rref_routed(
                                &mut rows,
                                Barrett { p: 0, m: 0 },
                                None,
                                VisitHelperAccount::Owned(token),
                            ),
                            Err(F4Stop::Accounting)
                        ));
                        assert_eq!(rows, before);
                        rows
                    })
                    .join()
                    .unwrap()
            });
            assert_eq!(returned, vec![vec![1]]);
            drop(foreign_phase);
            let foreign_record = foreign_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(
                foreign_record.blocker.as_ref().unwrap().code,
                "foreign_thread_work"
            );
            assert_no_non_time_work(&foreign_record);
            assert_reconciles(&foreign_record);
        });
    }

    #[test]
    fn wide_rref_overflows_stop_before_the_blocked_mutation() {
        in_owner_pool(|| {
            const P: u64 = 2_147_483_647;
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let input = vec![vec![2, 3, 0], vec![4, 1, 5]];

            let word_context = VisitAccountingContext::new().unwrap();
            let word_session = begin_counter_overflow_session(
                &word_context,
                "wide-rref-word-overflow",
                &opts,
                false,
                VisitAccountingCounter::WordOperations,
            );
            let word_account = VisitAccount::On(word_session.token());
            let (word_phase, control) =
                word_account.phase_scope(VisitAccountingPhaseV1::RowReduction);
            assert_eq!(control, VisitAccountingControl::Continue);
            let mut word_rows = input.clone();
            assert!(matches!(
                rref_routed(&mut word_rows, Barrett::new(P), None, word_account.into(),),
                Err(F4Stop::Accounting)
            ));
            assert_eq!(word_rows, input);
            drop(word_phase);
            let word_record = word_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(word_record.total.word_operations, u64::MAX);
            assert_eq!(word_record.total.row_operations, 0);
            assert_overflow_reconciles(&word_record);

            let addition_context = VisitAccountingContext::new().unwrap();
            let addition_session = begin_counter_overflow_session(
                &addition_context,
                "wide-rref-addition-overflow",
                &opts,
                false,
                VisitAccountingCounter::FieldAdditions,
            );
            let addition_account = VisitAccount::On(addition_session.token());
            let (addition_phase, control) =
                addition_account.phase_scope(VisitAccountingPhaseV1::RowReduction);
            assert_eq!(control, VisitAccountingControl::Continue);
            let mut addition_rows = input.clone();
            assert!(matches!(
                rref_routed(
                    &mut addition_rows,
                    Barrett::new(P),
                    None,
                    addition_account.into(),
                ),
                Err(F4Stop::Accounting)
            ));
            assert_eq!(
                addition_rows,
                vec![vec![1, 1_073_741_825, 0], vec![4, 1, 5]]
            );
            drop(addition_phase);
            let addition_record = addition_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(addition_record.total.word_operations, 1);
            assert_eq!(addition_record.total.field_inversions, 1);
            assert_eq!(addition_record.total.row_operations, 4);
            assert_eq!(addition_record.total.field_multiplications, 4);
            assert_eq!(addition_record.total.field_additions, u64::MAX);
            assert_eq!(addition_record.total.row_reads, 2);
            assert_eq!(addition_record.total.row_writes, 2);
            assert_overflow_reconciles(&addition_record);

            if usize::BITS == 64 {
                let checked_context = VisitAccountingContext::new().unwrap();
                let checked_session = VisitAccountingSession::begin(
                    VisitAccountingBuilder::new(
                        request("wide-reducer-checked-overflow"),
                        &opts,
                        false,
                    ),
                    &checked_context,
                )
                .ok()
                .expect("test owns the accounted session");
                let checked_account = VisitAccount::On(checked_session.token());
                assert!(matches!(
                    ReducerMeter::from(VisitHelperAccount::from(checked_account))
                        .admit_matrix_update(usize::MAX),
                    Err(F4Stop::Accounting)
                ));
                let checked_record = checked_session.finish(VisitDispositionV1::Incomplete);
                assert_eq!(
                    checked_record.blocker.as_ref().unwrap().counter,
                    Some("row_reads")
                );
                assert_no_non_time_work(&checked_record);
                assert!(!checked_record.reconciliation.checked_arithmetic);
                assert!(checked_record.reconciliation.phase_sum_equals_total);
            }
        });
    }

    #[test]
    fn wide_polynomial_reducer_routes_are_exact() {
        in_owner_pool(|| {
            const P: u64 = 2_147_483_647;
            let basis = vec![vec![(vec![1], 1)], vec![(vec![1], 1), (vec![0], 2)]];
            let packed = PackedSet::new(&basis).unwrap();
            let limits = F4ResourceLimits {
                max_pairs: usize::MAX,
                max_symbolic_monomials: usize::MAX,
                max_matrix_entries: usize::MAX,
            };
            let run = |route: u8, owned: bool, id: &str| {
                let opts = F4Options::new(Ordering::Grevlex, 4);
                let context = VisitAccountingContext::new().unwrap();
                let session = VisitAccountingSession::begin(
                    VisitAccountingBuilder::new(request(id), &opts, false),
                    &context,
                )
                .ok()
                .expect("test owns the accounted session");
                let account = VisitAccount::On(session.token());
                let (phase, control) = account.phase_scope(VisitAccountingPhaseV1::BasisCleanup);
                assert_eq!(control, VisitAccountingControl::Continue);
                let helper = if owned {
                    VisitHelperAccount::from(account)
                } else {
                    VisitHelperAccount::LegacyTls
                };
                let output = match route {
                    0 => reduce_skipping_vecs_routed(
                        &basis[0],
                        &basis,
                        0,
                        P,
                        Ordering::Grevlex,
                        helper,
                    )
                    .unwrap(),
                    1 => reduce_skipping_packed_routed(
                        &basis[0],
                        &basis,
                        &packed,
                        0,
                        P,
                        Ordering::Grevlex,
                        helper,
                    )
                    .unwrap()
                    .unwrap(),
                    2 => reduce_skipping_routed(
                        &basis,
                        Some(&packed),
                        0,
                        P,
                        Ordering::Grevlex,
                        helper,
                    )
                    .unwrap(),
                    3 => reduce_skipping_bounded_routed(
                        &basis[0],
                        &basis,
                        0,
                        P,
                        Ordering::Grevlex,
                        &limits,
                        None,
                        helper,
                    )
                    .unwrap(),
                    _ => unreachable!(),
                };
                drop(phase);
                let record = session.finish(VisitDispositionV1::Incomplete);
                (output, record)
            };

            let mut expected = VisitAccountingWorkV1::default();
            expected.word_operations = 2;
            expected.hash_probes = 1;
            expected.row_operations = 1;
            expected.field_multiplications = 1;
            expected.field_additions = 1;
            expected.row_reads = 2;
            expected.row_writes = 1;
            for route in 0..4u8 {
                let legacy = run(route, false, &format!("polynomial-route-{route}-legacy"));
                let owned = run(route, true, &format!("polynomial-route-{route}-owned"));
                assert_eq!(legacy.0, vec![(vec![0], P - 2)]);
                assert_eq!(owned.0, legacy.0);
                for record in [&legacy.1, &owned.1] {
                    assert_eq!(non_time_work(record.total.clone()), expected);
                    assert_reconciles(record);
                }
            }
        });
    }

    #[test]
    fn scalar_specialization_and_evaluation_routes_are_exact() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let specialized_input = vec![(vec![3, 2], 5), (vec![0, 1], 7), (vec![2, 0], 11)];
            let evaluated_input = vec![(vec![2, 0], 3), (vec![1, 3], 2), (vec![0, 0], 11)];

            let run_specialization = |owned: bool, id: &str| {
                let context = VisitAccountingContext::new().unwrap();
                let session = VisitAccountingSession::begin(
                    VisitAccountingBuilder::new(request(id), &opts, false),
                    &context,
                )
                .ok()
                .expect("test owns the accounted session");
                let account = VisitAccount::On(session.token());
                let helper = if owned {
                    VisitHelperAccount::from(account)
                } else {
                    VisitHelperAccount::LegacyTls
                };
                let output =
                    specialise_routed(&specialized_input, 0, 2, ACCOUNTED_TEST_P, helper).unwrap();
                let record = session.finish(VisitDispositionV1::Incomplete);
                (output, record)
            };
            let legacy_specialization = run_specialization(false, "scalar-specialization-legacy");
            let owned_specialization = run_specialization(true, "scalar-specialization-owned");
            assert_eq!(
                legacy_specialization.0,
                vec![(vec![2], 40), (vec![1], 7), (vec![0], 44)]
            );
            assert_eq!(owned_specialization.0, legacy_specialization.0);
            let mut expected_specialization = VisitAccountingWorkV1::default();
            expected_specialization.field_multiplications = 10;
            for record in [&legacy_specialization.1, &owned_specialization.1] {
                assert_eq!(non_time_work(record.total.clone()), expected_specialization);
                assert_reconciles(record);
            }

            let run_evaluation = |owned: bool, id: &str| {
                let context = VisitAccountingContext::new().unwrap();
                let session = VisitAccountingSession::begin(
                    VisitAccountingBuilder::new(request(id), &opts, false),
                    &context,
                )
                .ok()
                .expect("test owns the accounted session");
                let account = VisitAccount::On(session.token());
                let helper = if owned {
                    VisitHelperAccount::from(account)
                } else {
                    VisitHelperAccount::LegacyTls
                };
                let output =
                    eval_routed(&evaluated_input, &[5, 7], ACCOUNTED_TEST_P, helper).unwrap();
                let record = session.finish(VisitDispositionV1::Incomplete);
                (output, record)
            };
            let legacy_evaluation = run_evaluation(false, "scalar-evaluation-legacy");
            let owned_evaluation = run_evaluation(true, "scalar-evaluation-owned");
            assert_eq!(legacy_evaluation.0, 3516);
            assert_eq!(owned_evaluation.0, legacy_evaluation.0);
            let mut expected_evaluation = VisitAccountingWorkV1::default();
            expected_evaluation.field_multiplications = 12;
            expected_evaluation.field_additions = 3;
            for record in [&legacy_evaluation.1, &owned_evaluation.1] {
                assert_eq!(non_time_work(record.total.clone()), expected_evaluation);
                assert_reconciles(record);
            }
        });
    }

    #[test]
    fn scalar_routes_match_legacy_deterministic_panel() {
        in_owner_pool(|| {
            fn next(state: &mut u64) -> u64 {
                *state = state
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                *state
            }

            let opts = F4Options::new(Ordering::Grevlex, 8);
            for (prime_index, p) in [65_537, 131_071, 2_147_483_647].into_iter().enumerate() {
                let mut state = 0x5343_414c_4152_0000 ^ p;
                let mut cases: Vec<(Poly, Vec<u64>, usize, u64)> = Vec::new();
                for case_index in 0..32usize {
                    let n_vars = 1 + (next(&mut state) % 4) as usize;
                    let term_count = 1 + (next(&mut state) % 6) as usize;
                    let mut polynomial = Vec::with_capacity(term_count);
                    for term_index in 0..term_count {
                        let exponents =
                            (0..n_vars).map(|_| (next(&mut state) % 6) as u32).collect();
                        let sampled = next(&mut state) % p;
                        let coefficient = if (case_index + term_index) % 7 == 0 {
                            0
                        } else {
                            sampled
                        };
                        polynomial.push((exponents, coefficient));
                    }
                    let point = (0..n_vars).map(|_| next(&mut state) % p).collect();
                    let variable = (next(&mut state) % n_vars as u64) as usize;
                    let value = next(&mut state) % p;
                    cases.push((polynomial, point, variable, value));
                }

                let run = |owned: bool, id: &str| {
                    let context = VisitAccountingContext::new().unwrap();
                    let session = VisitAccountingSession::begin(
                        VisitAccountingBuilder::new(request(id), &opts, false),
                        &context,
                    )
                    .ok()
                    .expect("test owns the accounted session");
                    let account = VisitAccount::On(session.token());
                    let helper = if owned {
                        VisitHelperAccount::from(account)
                    } else {
                        VisitHelperAccount::LegacyTls
                    };
                    let mut outputs = Vec::with_capacity(cases.len());
                    for (polynomial, point, variable, value) in &cases {
                        let specialized =
                            specialise_routed(polynomial, *variable, *value, p, helper).unwrap();
                        let evaluated = eval_routed(polynomial, point, p, helper).unwrap();
                        outputs.push((specialized, evaluated));
                    }
                    let record = session.finish(VisitDispositionV1::Incomplete);
                    (outputs, record)
                };

                let legacy = run(false, &format!("scalar-panel-{prime_index}-legacy"));
                let owned = run(true, &format!("scalar-panel-{prime_index}-owned"));
                assert_eq!(owned.0, legacy.0, "output panel for p={p}");
                assert_eq!(
                    non_time_work(owned.1.total.clone()),
                    non_time_work(legacy.1.total.clone()),
                    "ledger panel for p={p}"
                );
                let evaluated_terms = cases
                    .iter()
                    .map(|(polynomial, _, _, _)| polynomial.len() as u64)
                    .sum::<u64>();
                assert_eq!(owned.1.total.field_additions, evaluated_terms);
                assert!(owned.1.total.field_multiplications > evaluated_terms);
                assert_reconciles(&legacy.1);
                assert_reconciles(&owned.1);
            }
        });
    }

    #[test]
    fn root_field_routes_are_exact_and_deadline_is_distinct() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let coefficients = [ACCOUNTED_TEST_P - 1, 1];
            let run = |owned: bool, id: &str| {
                let context = VisitAccountingContext::new().unwrap();
                let session = VisitAccountingSession::begin(
                    VisitAccountingBuilder::new(request(id), &opts, false),
                    &context,
                )
                .ok()
                .expect("test owns the accounted session");
                let account = VisitAccount::On(session.token());
                let helper = if owned {
                    VisitHelperAccount::from(account)
                } else {
                    VisitHelperAccount::LegacyTls
                };
                let (roots, multiplications) = roots_fp_routed(
                    &coefficients,
                    ACCOUNTED_TEST_P,
                    VISIT_ROOT_SEED,
                    None,
                    VisitPayloadClass::Persistent,
                    helper,
                );
                let roots = roots.unwrap().unwrap();
                let root_values = roots.as_slice().to_vec();
                drop(roots);
                let record = session.finish(VisitDispositionV1::Incomplete);
                (root_values, multiplications, record)
            };
            let legacy = run(false, "linear-root-legacy");
            let owned = run(true, "linear-root-owned");
            assert_eq!(legacy.0, vec![1]);
            assert_eq!(owned.0, legacy.0);
            assert_eq!(legacy.1, 1);
            assert_eq!(owned.1, legacy.1);
            let mut expected = VisitAccountingWorkV1::default();
            expected.field_multiplications = 1;
            expected.field_additions = 1;
            expected.field_inversions = 1;
            assert_eq!(non_time_work(legacy.2.total.clone()), expected);
            assert_eq!(non_time_non_payload_work(owned.2.total.clone()), expected);
            assert_eq!(legacy.2.total.allocation_requests, 0);
            assert_single_persistent_root_payload(&owned.2, 1, VisitAccountingPhaseV1::Validation);
            assert_reconciles(&legacy.2);
            assert_reconciles(&owned.2);

            let deadline_context = VisitAccountingContext::new().unwrap();
            let deadline_session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(request("root-deadline"), &opts, false),
                &deadline_context,
            )
            .ok()
            .expect("test owns the accounted session");
            let (deadline, multiplications) = roots_fp_routed(
                &coefficients,
                ACCOUNTED_TEST_P,
                VISIT_ROOT_SEED,
                Some(Instant::now() - Duration::from_secs(1)),
                VisitPayloadClass::Persistent,
                VisitHelperAccount::Owned(deadline_session.token()),
            );
            assert!(matches!(deadline, Ok(None)));
            assert_eq!(multiplications, 0);
            drop(deadline);
            let deadline_record = deadline_session.finish(VisitDispositionV1::TimedOut);
            assert!(deadline_record.blocker.as_ref().is_some_and(|blocker| {
                blocker.code == "memory_tracking_gap"
                    || blocker.code == "operation_tracking_gap"
                    || blocker.code == "work_ownership_gap"
            }));
            assert_no_non_time_work(&deadline_record);
            assert_reconciles(&deadline_record);
        });
    }

    #[test]
    fn tracked_root_output_lease_crosses_kernel_return_and_owning_iteration() {
        in_owner_pool(|| {
            let context = VisitAccountingContext::new().unwrap();
            let session = begin_session(&context, "tracked-root-output-iterator");
            let account = VisitAccount::On(session.token());
            let (root_phase, control) = account.phase_scope(VisitAccountingPhaseV1::RootExtraction);
            assert_eq!(control, VisitAccountingControl::Continue);
            let (roots, multiplications) = roots_fp_routed(
                &[ACCOUNTED_TEST_P - 1, 1],
                ACCOUNTED_TEST_P,
                VISIT_ROOT_SEED,
                None,
                VisitPayloadClass::Persistent,
                account.into(),
            );
            assert_eq!(multiplications, 1);
            let roots = roots.unwrap().unwrap();
            assert_eq!(roots.as_slice(), &[1]);
            VISIT_ACCOUNTING_ACTIVE.with(|slot| {
                assert_eq!(slot.borrow().as_ref().unwrap().live_payload_bytes, 8);
            });
            drop(root_phase);

            let (traversal_phase, control) = account.phase_scope(VisitAccountingPhaseV1::Traversal);
            assert_eq!(control, VisitAccountingControl::Continue);
            let mut roots = roots.into_iter();
            assert_eq!(roots.next(), Some(1));
            assert_eq!(roots.next(), None);
            // Even an exhausted Vec::IntoIter retains its allocation until
            // the iterator itself is dropped.
            VISIT_ACCOUNTING_ACTIVE.with(|slot| {
                assert_eq!(slot.borrow().as_ref().unwrap().live_payload_bytes, 8);
            });
            drop(roots);
            drop(traversal_phase);

            let record = session.finish(VisitDispositionV1::Incomplete);
            let root = phase_work(&record, VisitAccountingPhaseV1::RootExtraction);
            assert_eq!(root.allocation_requests, 1);
            assert_eq!(root.payload_bytes_requested, 8);
            assert_eq!(root.payload_bytes_acquired, 8);
            assert_eq!(root.payload_bytes_released, 0);
            assert_eq!(
                phase_work(&record, VisitAccountingPhaseV1::Traversal).payload_bytes_released,
                8
            );
            assert_eq!(record.memory.peak_live_payload_bytes, 8);
            assert_eq!(record.memory.peak_scratch_payload_bytes, 0);
            assert_reconciles(&record);

            let forgotten_context = VisitAccountingContext::new().unwrap();
            let forgotten_session =
                begin_session(&forgotten_context, "forgotten-tracked-root-iterator");
            let mut roots = VisitTrackedVec::try_with_capacity(
                forgotten_session.token(),
                1,
                VisitPayloadClass::Persistent,
            )
            .unwrap();
            roots.try_push(7u64).unwrap();
            let mut roots = roots.into_iter();
            assert_eq!(roots.next(), Some(7));
            std::mem::forget(roots);
            let forgotten = forgotten_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(
                forgotten.blocker.as_ref().unwrap().code,
                "memory_reconciliation_mismatch"
            );
            assert_eq!(forgotten.total.payload_bytes_acquired, 8);
            assert_eq!(forgotten.total.payload_bytes_released, 0);
            assert_eq!(forgotten.memory.live_payload_bytes_at_finish, 8);
            assert!(!forgotten.reconciliation.memory_balanced);
        });
    }

    #[test]
    fn tracked_root_empty_result_and_allocation_refusal_are_fail_closed() {
        in_owner_pool(|| {
            let context = VisitAccountingContext::new().unwrap();
            let session = begin_session(&context, "tracked-empty-root-result");
            let account = VisitAccount::On(session.token());
            let (roots, _) = roots_fp_routed(
                &[ACCOUNTED_TEST_P - 3, 0, 1],
                ACCOUNTED_TEST_P,
                VISIT_ROOT_SEED,
                None,
                VisitPayloadClass::Persistent,
                account.into(),
            );
            let roots = roots.unwrap().unwrap();
            assert!(roots.is_empty());
            VISIT_ACCOUNTING_ACTIVE.with(|slot| {
                assert_eq!(slot.borrow().as_ref().unwrap().live_payload_bytes, 16);
            });
            drop(roots);
            let record = session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(record.total.allocation_requests, 1);
            assert_eq!(record.total.payload_bytes_requested, 16);
            assert_eq!(record.total.payload_bytes_acquired, 16);
            assert_eq!(record.total.payload_bytes_released, 16);
            assert_eq!(record.memory.peak_live_payload_bytes, 16);
            assert_reconciles(&record);

            let refusal_context = VisitAccountingContext::new().unwrap();
            let refusal_session = begin_counter_overflow_session(
                &refusal_context,
                "tracked-root-allocation-refusal",
                &F4Options::new(Ordering::Grevlex, 4),
                false,
                VisitAccountingCounter::AllocationRequests,
            );
            let (roots, multiplications) = roots_fp_routed(
                &[ACCOUNTED_TEST_P - 1, 1],
                ACCOUNTED_TEST_P,
                VISIT_ROOT_SEED,
                None,
                VisitPayloadClass::Persistent,
                VisitHelperAccount::Owned(refusal_session.token()),
            );
            assert!(matches!(roots, Err(F4Stop::Accounting)));
            assert_eq!(multiplications, 0);
            drop(roots);
            let refusal = refusal_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(
                refusal.blocker.as_ref().unwrap().counter,
                Some("allocation_requests")
            );
            assert_eq!(refusal.total.allocation_requests, u64::MAX);
            assert_eq!(refusal.total.payload_bytes_requested, 0);
            assert_eq!(refusal.total.payload_bytes_acquired, 0);
            assert_eq!(refusal.total.payload_bytes_released, 0);
            assert_eq!(refusal.memory.pending_allocation_requests_at_finish, 0);
            assert_eq!(refusal.memory.live_payload_bytes_at_finish, 0);
            assert!(refusal.reconciliation.memory_balanced);
            assert_overflow_reconciles(&refusal);
        });
    }

    #[test]
    fn tracked_best_roots_preserve_first_ties_and_charge_replacement_overlap() {
        in_owner_pool(|| {
            let context = VisitAccountingContext::new().unwrap();
            let session = begin_session(&context, "tracked-best-root-overlap");
            let account = VisitAccount::On(session.token());
            let (root_phase, control) = account.phase_scope(VisitAccountingPhaseV1::RootExtraction);
            assert_eq!(control, VisitAccountingControl::Continue);

            let mut first = VisitTrackedVec::try_with_capacity(
                session.token(),
                2,
                VisitPayloadClass::Persistent,
            )
            .unwrap();
            first.try_push(1u64).unwrap();
            first.try_push(2u64).unwrap();
            let mut best = None;
            retain_shorter_root_values(&mut best, 3, VisitRootValues::Tracked(first));

            let mut tied = VisitTrackedVec::try_with_capacity(
                session.token(),
                2,
                VisitPayloadClass::Persistent,
            )
            .unwrap();
            tied.try_push(7u64).unwrap();
            tied.try_push(8u64).unwrap();
            retain_shorter_root_values(&mut best, 4, VisitRootValues::Tracked(tied));
            assert_eq!(best.as_ref().unwrap().0, 3);
            assert_eq!(best.as_ref().unwrap().1.as_slice(), &[1, 2]);

            let mut shorter = VisitTrackedVec::try_with_capacity(
                session.token(),
                1,
                VisitPayloadClass::Persistent,
            )
            .unwrap();
            shorter.try_push(9u64).unwrap();
            retain_shorter_root_values(&mut best, 5, VisitRootValues::Tracked(shorter));
            assert_eq!(best.as_ref().unwrap().0, 5);
            assert_eq!(best.as_ref().unwrap().1.as_slice(), &[9]);
            drop(root_phase);

            let (traversal_phase, control) = account.phase_scope(VisitAccountingPhaseV1::Traversal);
            assert_eq!(control, VisitAccountingControl::Continue);
            drop(best);
            drop(traversal_phase);

            let record = session.finish(VisitDispositionV1::Incomplete);
            let root = phase_work(&record, VisitAccountingPhaseV1::RootExtraction);
            let word = u64::try_from(std::mem::size_of::<u64>()).unwrap();
            assert_eq!(root.allocation_requests, 3);
            assert_eq!(root.payload_bytes_requested, 5 * word);
            assert_eq!(root.payload_bytes_acquired, 5 * word);
            assert_eq!(root.payload_bytes_released, 4 * word);
            assert_eq!(
                phase_work(&record, VisitAccountingPhaseV1::Traversal).payload_bytes_released,
                word
            );
            assert_eq!(record.memory.peak_live_payload_bytes, 4 * word);
            assert_eq!(record.memory.peak_scratch_payload_bytes, 0);
            assert_reconciles(&record);
        });
    }

    #[test]
    fn tracked_domain_filter_charges_shrinking_rational_hit_overlap() {
        in_owner_pool(|| {
            let mut index = FxMap::default();
            index.insert(2u64, 0usize);

            let context = VisitAccountingContext::new().unwrap();
            let session = begin_session(&context, "tracked-domain-filter-shrink");
            let account = VisitAccount::On(session.token());
            let (root_phase, control) = account.phase_scope(VisitAccountingPhaseV1::RootExtraction);
            assert_eq!(control, VisitAccountingControl::Continue);
            let mut rational =
                VisitTrackedVec::try_with_capacity(session.token(), 2, VisitPayloadClass::Scratch)
                    .unwrap();
            rational.try_push(1u64).unwrap();
            rational.try_push(2u64).unwrap();
            let filtered =
                domain_filter_root_values(VisitRootValues::Tracked(rational), &index, account)
                    .unwrap();
            assert_eq!(filtered.as_slice(), &[2]);
            drop(root_phase);

            let (traversal_phase, control) = account.phase_scope(VisitAccountingPhaseV1::Traversal);
            assert_eq!(control, VisitAccountingControl::Continue);
            drop(filtered);
            drop(traversal_phase);

            let record = session.finish(VisitDispositionV1::Incomplete);
            let root = phase_work(&record, VisitAccountingPhaseV1::RootExtraction);
            let word = u64::try_from(std::mem::size_of::<u64>()).unwrap();
            let hit = u64::try_from(std::mem::size_of::<(usize, u64)>()).unwrap();
            let requested = 3 * word + 2 * hit;
            let scratch_peak = 2 * word + 2 * hit;
            assert_eq!(root.allocation_requests, 3);
            assert_eq!(root.payload_bytes_requested, requested);
            assert_eq!(root.payload_bytes_acquired, requested);
            assert_eq!(root.payload_bytes_released, scratch_peak);
            assert_eq!(
                phase_work(&record, VisitAccountingPhaseV1::Traversal).payload_bytes_released,
                word
            );
            assert_eq!(record.memory.peak_live_payload_bytes, scratch_peak);
            assert_eq!(record.memory.peak_scratch_payload_bytes, scratch_peak);
            assert_reconciles(&record);
        });
    }

    #[test]
    fn tracked_into_iter_drops_remaining_elements_before_releasing_lease() {
        use std::cell::Cell;

        struct DropProbe<'a> {
            drops_with_live_lease: &'a Cell<usize>,
        }

        impl Drop for DropProbe<'_> {
            fn drop(&mut self) {
                VISIT_ACCOUNTING_ACTIVE.with(|slot| {
                    assert!(slot.borrow().as_ref().unwrap().live_payload_bytes > 0);
                });
                self.drops_with_live_lease
                    .set(self.drops_with_live_lease.get() + 1);
            }
        }

        in_owner_pool(|| {
            let drops = Cell::new(0);
            let context = VisitAccountingContext::new().unwrap();
            let session = begin_session(&context, "tracked-iterator-drop-order");
            let mut values =
                VisitTrackedVec::try_with_capacity(session.token(), 2, VisitPayloadClass::Scratch)
                    .unwrap();
            values
                .try_push(DropProbe {
                    drops_with_live_lease: &drops,
                })
                .unwrap();
            values
                .try_push(DropProbe {
                    drops_with_live_lease: &drops,
                })
                .unwrap();
            let mut values = values.into_iter();
            drop(values.next().unwrap());
            assert_eq!(drops.get(), 1);
            drop(values);
            assert_eq!(drops.get(), 2);

            let record = session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(record.total.allocation_requests, 1);
            assert_eq!(
                record.total.payload_bytes_released,
                record.total.payload_bytes_acquired
            );
            assert_reconciles(&record);
        });
    }

    #[test]
    fn finite_domain_scan_route_is_exact_and_domain_ordered() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let polynomial = vec![(vec![2], 1), (vec![1], ACCOUNTED_TEST_P - 3), (vec![0], 2)];
            let domain = [2, 0, 3, 1];
            let context = VisitAccountingContext::new().unwrap();
            let session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(request("finite-domain-scan-exact"), &opts, false),
                &context,
            )
            .ok()
            .expect("test owns the accounted session");
            let account = VisitAccount::On(session.token());
            let mut roots = Vec::new();
            let mut diagnostic_multiplications = 0u64;
            for x in domain {
                let (value, multiplications) =
                    eval_univariate_routed(&polynomial, 0, x, ACCOUNTED_TEST_P, account.into())
                        .unwrap();
                diagnostic_multiplications += multiplications;
                if value == 0 {
                    roots.push(x);
                }
            }
            assert_eq!(
                account.charge_usize(VisitAccountingCounter::RootCandidates, roots.len()),
                VisitAccountingControl::Continue
            );
            let record = session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(roots, vec![2, 1]);
            assert_eq!(diagnostic_multiplications, 32);
            let mut expected = VisitAccountingWorkV1::default();
            expected.field_multiplications = 32;
            expected.field_additions = 12;
            expected.root_candidates = 2;
            assert_eq!(non_time_work(record.total.clone()), expected);
            assert_reconciles(&record);
        });
    }

    #[test]
    fn observed_root_route_matches_legacy_deterministic_panel() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let p = ACCOUNTED_TEST_P;
            let polynomials = [
                vec![p - 1, 1],
                vec![2, p - 3, 1],
                vec![p - 6, 11, p - 6, 1],
                vec![p - 1, 0, 0, 0, 1],
            ];
            let run = |coefficients: &[u64], owned: bool, id: &str| {
                let context = VisitAccountingContext::new().unwrap();
                let session = VisitAccountingSession::begin(
                    VisitAccountingBuilder::new(request(id), &opts, false),
                    &context,
                )
                .ok()
                .expect("test owns the accounted session");
                let account = VisitAccount::On(session.token());
                let helper = if owned {
                    VisitHelperAccount::from(account)
                } else {
                    VisitHelperAccount::LegacyTls
                };
                let (roots, multiplications) = roots_fp_routed(
                    coefficients,
                    p,
                    VISIT_ROOT_SEED,
                    None,
                    VisitPayloadClass::Persistent,
                    helper,
                );
                let roots = roots.unwrap().unwrap();
                let root_values = roots.as_slice().to_vec();
                drop(roots);
                let record = session.finish(VisitDispositionV1::Incomplete);
                (root_values, multiplications, record)
            };
            for (index, polynomial) in polynomials.iter().enumerate() {
                let legacy = run(polynomial, false, &format!("root-panel-{index}-legacy"));
                let owned = run(polynomial, true, &format!("root-panel-{index}-owned"));
                assert_eq!(owned.0, legacy.0, "root set case {index}");
                assert_eq!(owned.1, legacy.1, "diagnostic case {index}");
                assert_eq!(
                    non_time_non_payload_work(owned.2.total.clone()),
                    non_time_work(legacy.2.total.clone()),
                    "ledger case {index}"
                );
                assert_eq!(legacy.2.total.allocation_requests, 0);
                assert_single_persistent_root_payload(
                    &owned.2,
                    polynomial.len() - 1,
                    VisitAccountingPhaseV1::Validation,
                );
                assert!(owned.2.total.field_multiplications > 0);
                assert_reconciles(&legacy.2);
                assert_reconciles(&owned.2);
            }
        });
    }

    #[test]
    fn scalar_routes_reject_wrong_and_foreign_owners_before_work() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            for route in 0..3u8 {
                let owner_context = VisitAccountingContext::new().unwrap();
                let wrong_context = VisitAccountingContext::new().unwrap();
                let mismatch_session = VisitAccountingSession::begin(
                    VisitAccountingBuilder::new(
                        request(&format!("scalar-token-mismatch-{route}")),
                        &opts,
                        false,
                    ),
                    &owner_context,
                )
                .ok()
                .expect("test owns the accounted session");
                let wrong = VisitHelperAccount::Owned(wrong_context.unbound_test_token());
                let malformed = vec![(vec![1], 1)];
                match route {
                    0 => assert!(matches!(
                        specialise_routed(&malformed, usize::MAX, 1, 0, wrong),
                        Err(F4Stop::Accounting)
                    )),
                    1 => assert!(matches!(
                        eval_routed(&malformed, &[], 0, wrong),
                        Err(F4Stop::Accounting)
                    )),
                    2 => {
                        let (roots, multiplications) = roots_fp_routed(
                            &[1, 1],
                            0,
                            VISIT_ROOT_SEED,
                            None,
                            VisitPayloadClass::Persistent,
                            wrong,
                        );
                        assert!(matches!(roots, Err(F4Stop::Accounting)));
                        assert_eq!(multiplications, 0);
                    }
                    _ => unreachable!(),
                }
                let mismatch_record = mismatch_session.finish(VisitDispositionV1::Incomplete);
                assert_eq!(
                    mismatch_record.blocker.as_ref().unwrap().code,
                    "accounting_token_mismatch"
                );
                assert_no_non_time_work(&mismatch_record);
                assert_reconciles(&mismatch_record);
            }

            for route in 0..3u8 {
                let foreign_context = VisitAccountingContext::new().unwrap();
                let foreign_session = VisitAccountingSession::begin(
                    VisitAccountingBuilder::new(
                        request(&format!("scalar-foreign-owner-{route}")),
                        &opts,
                        false,
                    ),
                    &foreign_context,
                )
                .ok()
                .expect("test owns the accounted session");
                let token = foreign_session.token();
                std::thread::scope(|scope| {
                    scope
                        .spawn(move || {
                            let malformed = vec![(vec![1], 1)];
                            let helper = VisitHelperAccount::Owned(token);
                            match route {
                                0 => assert!(matches!(
                                    specialise_routed(&malformed, usize::MAX, 1, 0, helper),
                                    Err(F4Stop::Accounting)
                                )),
                                1 => assert!(matches!(
                                    eval_routed(&malformed, &[], 0, helper),
                                    Err(F4Stop::Accounting)
                                )),
                                2 => {
                                    let (roots, multiplications) = roots_fp_routed(
                                        &[1, 1],
                                        0,
                                        VISIT_ROOT_SEED,
                                        None,
                                        VisitPayloadClass::Persistent,
                                        helper,
                                    );
                                    assert!(matches!(roots, Err(F4Stop::Accounting)));
                                    assert_eq!(multiplications, 0);
                                }
                                _ => unreachable!(),
                            }
                        })
                        .join()
                        .unwrap();
                });
                let foreign_record = foreign_session.finish(VisitDispositionV1::Incomplete);
                assert_eq!(
                    foreign_record.blocker.as_ref().unwrap().code,
                    "foreign_thread_work"
                );
                assert_no_non_time_work(&foreign_record);
                assert_reconciles(&foreign_record);
            }
        });
    }

    #[test]
    fn scalar_route_overflows_stop_at_term_prefixes() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let input = vec![(vec![2, 0], 3), (vec![1, 3], 2), (vec![0, 0], 11)];

            let multiplication_context = VisitAccountingContext::new().unwrap();
            let multiplication_session = begin_counter_overflow_session(
                &multiplication_context,
                "scalar-multiplication-overflow",
                &opts,
                false,
                VisitAccountingCounter::FieldMultiplications,
            );
            assert!(matches!(
                specialise_routed(
                    &input,
                    0,
                    2,
                    ACCOUNTED_TEST_P,
                    VisitHelperAccount::Owned(multiplication_session.token()),
                ),
                Err(F4Stop::Accounting)
            ));
            let multiplication_record =
                multiplication_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(multiplication_record.total.field_multiplications, u64::MAX);
            assert_eq!(multiplication_record.total.field_additions, 0);
            assert_overflow_reconciles(&multiplication_record);

            let addition_context = VisitAccountingContext::new().unwrap();
            let addition_session = begin_counter_overflow_session(
                &addition_context,
                "scalar-addition-overflow",
                &opts,
                false,
                VisitAccountingCounter::FieldAdditions,
            );
            assert!(matches!(
                eval_routed(
                    &input,
                    &[5, 7],
                    ACCOUNTED_TEST_P,
                    VisitHelperAccount::Owned(addition_session.token()),
                ),
                Err(F4Stop::Accounting)
            ));
            let addition_record = addition_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(addition_record.total.field_multiplications, 4);
            assert_eq!(addition_record.total.field_additions, u64::MAX);
            assert_overflow_reconciles(&addition_record);
        });
    }

    #[test]
    fn observed_root_overflows_stop_at_field_prefixes() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let coefficients = [ACCOUNTED_TEST_P - 1, 1];
            for (counter, expected_multiplications, expected_additions, expected_inversions) in [
                (VisitAccountingCounter::FieldInversions, 0, 0, u64::MAX),
                (VisitAccountingCounter::FieldMultiplications, u64::MAX, 0, 1),
                (VisitAccountingCounter::FieldAdditions, 1, u64::MAX, 1),
            ] {
                let context = VisitAccountingContext::new().unwrap();
                let session =
                    begin_counter_overflow_session(&context, counter.name(), &opts, false, counter);
                let (roots, diagnostic_multiplications) = roots_fp_routed(
                    &coefficients,
                    ACCOUNTED_TEST_P,
                    VISIT_ROOT_SEED,
                    None,
                    VisitPayloadClass::Persistent,
                    VisitHelperAccount::Owned(session.token()),
                );
                assert!(matches!(roots, Err(F4Stop::Accounting)));
                assert_eq!(
                    diagnostic_multiplications,
                    u64::from(matches!(counter, VisitAccountingCounter::FieldAdditions))
                );
                drop(roots);
                let record = session.finish(VisitDispositionV1::Incomplete);
                assert_eq!(record.total.field_multiplications, expected_multiplications);
                assert_eq!(record.total.field_additions, expected_additions);
                assert_eq!(record.total.field_inversions, expected_inversions);
                assert_eq!(record.total.allocation_requests, 1);
                assert_eq!(record.total.payload_bytes_requested, 8);
                assert_eq!(record.total.payload_bytes_acquired, 8);
                assert_eq!(record.total.payload_bytes_released, 8);
                assert_eq!(record.memory.live_payload_bytes_at_finish, 0);
                assert_eq!(record.memory.peak_live_payload_bytes, 8);
                assert_eq!(record.memory.peak_scratch_payload_bytes, 0);
                assert!(record.reconciliation.memory_balanced);
                assert_overflow_reconciles(&record);
            }
        });
    }

    #[test]
    fn accounted_linear_domain_root_phases_are_exact() {
        let input = vec![vec![(vec![1], 1), (vec![0], ACCOUNTED_TEST_P - 1)]];
        let opts = F4Options::new(Ordering::Grevlex, 4);
        let (solutions, record) = in_owner_pool(|| {
            let mut solutions = Vec::new();
            let report = solve_visit_accounted_v1(
                &input,
                1,
                ACCOUNTED_TEST_P,
                &opts,
                &[Some(vec![1])],
                request("linear-domain-root-phases"),
                |solution| {
                    solutions.push(solution.to_vec());
                    false
                },
            )
            .unwrap();
            (solutions, report.accounting_v1.unwrap())
        });
        assert_eq!(solutions, vec![vec![1]]);

        let phase = |wanted| {
            non_time_work(
                record
                    .phases
                    .iter()
                    .find(|phase| phase.phase == wanted)
                    .unwrap()
                    .work
                    .clone(),
            )
        };
        let mut root = VisitAccountingWorkV1::default();
        root.field_multiplications = 4;
        root.field_additions = 2;
        root.root_candidates = 1;
        root.allocation_requests = 1;
        root.payload_bytes_requested = 8;
        root.payload_bytes_acquired = 8;
        assert_eq!(phase(VisitAccountingPhaseV1::RootExtraction), root);
        assert_eq!(record.total.allocation_requests, 1);
        assert_eq!(record.total.payload_bytes_requested, 8);
        assert_eq!(record.total.payload_bytes_acquired, 8);
        assert_eq!(record.total.payload_bytes_released, 8);
        assert_eq!(record.memory.peak_live_payload_bytes, 8);
        assert_eq!(record.memory.peak_scratch_payload_bytes, 0);
        assert_eq!(
            phase(VisitAccountingPhaseV1::Traversal).payload_bytes_released,
            8
        );

        let mut specialization = VisitAccountingWorkV1::default();
        specialization.specialization_terms = 2;
        specialization.field_multiplications = 4;
        specialization.field_additions = 1;
        specialization.word_operations = 4;
        specialization.sort_comparisons = 2;
        assert_eq!(
            phase(VisitAccountingPhaseV1::Specialization),
            specialization
        );

        let mut verification = VisitAccountingWorkV1::default();
        verification.candidate_terms_checked = 2;
        verification.field_multiplications = 3;
        verification.field_additions = 2;
        assert_eq!(
            phase(VisitAccountingPhaseV1::CandidateVerification),
            verification
        );
        assert_reconciles(&record);
    }

    #[test]
    fn accounted_frobenius_and_auto_root_routes_match_without_double_charge() {
        let input = vec![vec![
            (vec![2], 1),
            (vec![1], ACCOUNTED_TEST_P - 3),
            (vec![0], 2),
        ]];
        let mut auto_domain = vec![2, 0, 3, 1];
        auto_domain.extend(4..48);
        assert!(
            domain_frobenius_cost(2, ACCOUNTED_TEST_P)
                < domain_scan_cost(&[2, 1, 0], auto_domain.len())
        );

        let run = |mode: DomainRootMode, domain: Vec<u64>, id: &str| {
            let opts = F4Options::new(Ordering::Grevlex, 4).with_domain_roots(mode);
            let domain_len = domain.len() as u64;
            let (solutions, report) = in_owner_pool(|| {
                let mut solutions = Vec::new();
                let report = solve_visit_accounted_v1(
                    &input,
                    1,
                    ACCOUNTED_TEST_P,
                    &opts,
                    &[Some(domain)],
                    request(id),
                    |solution| {
                        solutions.push(solution.to_vec());
                        false
                    },
                )
                .unwrap();
                (solutions, report)
            });
            (solutions, report, domain_len)
        };

        let frobenius = run(
            DomainRootMode::Frobenius,
            vec![2, 0, 3, 1],
            "accounted-frobenius-root-route",
        );
        let auto = run(
            DomainRootMode::Auto,
            auto_domain,
            "accounted-auto-frobenius-root-route",
        );
        for (solutions, report, domain_len) in [&frobenius, &auto] {
            assert_eq!(solutions, &vec![vec![2], vec![1]]);
            assert!(report.complete && !report.timed_out && report.resource_limit.is_none());
            assert_eq!(report.domain_evaluations, 0);
            assert_eq!(report.domain_frobenius_univariates, 1);
            assert_eq!(report.domain_index_entries, *domain_len);
            assert!(report.domain_root_field_multiplications > 0);
            let root = non_time_work(
                accounting(report)
                    .phases
                    .iter()
                    .find(|phase| phase.phase == VisitAccountingPhaseV1::RootExtraction)
                    .unwrap()
                    .work
                    .clone(),
            );
            assert_eq!(
                root.field_multiplications, report.domain_root_field_multiplications,
                "the observed root core must not also charge TLS"
            );
            assert!(root.field_additions > 0);
            assert!(root.field_inversions > 0);
            assert_eq!(root.root_candidates, 2);
            assert_frobenius_root_payload_chain(accounting(report));
            assert_reconciles(accounting(report));
        }
        assert_eq!(accounting(&frobenius.1).arm.domain_root_mode, "frobenius");
        assert_eq!(accounting(&auto.1).arm.domain_root_mode, "auto");
        let root_work = |report: &VisitReport| {
            non_time_work(
                accounting(report)
                    .phases
                    .iter()
                    .find(|phase| phase.phase == VisitAccountingPhaseV1::RootExtraction)
                    .unwrap()
                    .work
                    .clone(),
            )
        };
        assert_eq!(root_work(&frobenius.1), root_work(&auto.1));
    }

    #[test]
    fn scalar_root_structural_overflows_stop_before_downstream_work() {
        in_owner_pool(|| {
            let input = vec![vec![(vec![1], 1), (vec![0], ACCOUNTED_TEST_P - 1)]];
            let domains = [Some(vec![1])];
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let run = |counter, id: &str| {
                let context = VisitAccountingContext::new().unwrap();
                let session = begin_counter_overflow_session(&context, id, &opts, false, counter);
                let mut callback_entered = false;
                let report = solve_visit_impl(
                    &input,
                    1,
                    ACCOUNTED_TEST_P,
                    &opts,
                    &domains,
                    VisitAccount::On(session.token()),
                    |_| {
                        callback_entered = true;
                        false
                    },
                    None::<fn(VisitEvent<'_>) -> Result<(), String>>,
                    None,
                )
                .unwrap();
                let record = session.finish(VisitDispositionV1::Incomplete);
                assert!(!report.complete);
                assert!(!report.timed_out && report.resource_limit.is_none());
                assert!(!callback_entered);
                assert_eq!(
                    record.blocker.as_ref().unwrap().counter,
                    Some(counter.name())
                );
                assert_overflow_reconciles(&record);
                (report, record)
            };

            let (_, root_record) = run(
                VisitAccountingCounter::RootCandidates,
                "root-candidate-overflow",
            );
            assert_eq!(root_record.total.root_candidates, u64::MAX);
            assert_eq!(root_record.total.branch_deliveries, 0);
            assert_eq!(root_record.total.specialization_terms, 0);
            assert_eq!(root_record.total.callback_deliveries, 0);

            let (_, specialization_record) = run(
                VisitAccountingCounter::SpecializationTerms,
                "specialization-term-overflow",
            );
            assert_eq!(specialization_record.total.branch_deliveries, 1);
            assert_eq!(specialization_record.total.specialization_terms, u64::MAX);
            let specialization_phase = &specialization_record
                .phases
                .iter()
                .find(|phase| phase.phase == VisitAccountingPhaseV1::Specialization)
                .unwrap()
                .work;
            assert_eq!(specialization_phase.field_multiplications, 0);
            assert_eq!(specialization_phase.field_additions, 0);
            assert_eq!(specialization_record.total.callback_deliveries, 0);

            let (_, candidate_record) = run(
                VisitAccountingCounter::CandidateTermsChecked,
                "candidate-term-overflow",
            );
            assert_eq!(candidate_record.total.candidate_terms_checked, u64::MAX);
            let candidate_phase = &candidate_record
                .phases
                .iter()
                .find(|phase| phase.phase == VisitAccountingPhaseV1::CandidateVerification)
                .unwrap()
                .work;
            assert_eq!(candidate_phase.field_multiplications, 0);
            assert_eq!(candidate_phase.field_additions, 0);
            assert_eq!(candidate_record.total.callback_deliveries, 0);
        });
    }

    #[test]
    fn accounted_profile_rejects_narrow_fields_but_legacy_remains_available() {
        let legacy = solve_visit(
            &[],
            0,
            7,
            &F4Options::new(Ordering::Grevlex, 4),
            &[],
            |_| false,
        )
        .unwrap();
        assert!(legacy.complete);

        let rejected = in_owner_pool(|| {
            solve_visit_accounted_v1(
                &[],
                0,
                7,
                &F4Options::new(Ordering::Grevlex, 4),
                &[],
                request("narrow-preflight-rejection"),
                |_| false,
            )
            .unwrap_err()
        });
        assert_eq!(
            rejected.accounting.solver_disposition,
            VisitDispositionV1::Unsupported
        );
        assert_eq!(
            rejected.accounting.blocker.as_ref().unwrap().code,
            "unsupported_configuration"
        );
        assert!(rejected.message.contains("p > 2^16"));
        assert_no_non_time_work(&rejected.accounting);
        assert_reconciles_rejected(&rejected.accounting);
    }

    #[test]
    fn native_preblocked_token_stops_before_engine_entry() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let context = VisitAccountingContext::new().unwrap();
            let mut builder =
                VisitAccountingBuilder::new(request("native-preblocked-token"), &opts, false);
            builder.block(
                "seeded_native_block",
                None,
                "test blocker must stop before the native engine",
            );
            let session = VisitAccountingSession::begin(builder, &context)
                .ok()
                .expect("test owns the accounted session");

            // `p = 1` is an engine-entry tripwire: Barrett construction would
            // panic if the blocked token admitted any native setup.
            let report = f4_with_visit_account(&[], 0, 1, &opts, VisitAccount::On(session.token()));
            assert_empty_accounting_stop(&report);

            let record = session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(record.blocker.as_ref().unwrap().code, "seeded_native_block");
            assert_eq!(
                record.blocker.as_ref().unwrap().phase,
                Some(VisitAccountingPhaseV1::Validation)
            );
            assert_no_non_time_work(&record);
            assert_reconciles(&record);
        });
    }

    #[test]
    fn native_tokenless_entry_stops_before_engine_entry() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            for entry in ["plain", "record", "replay"] {
                let context = VisitAccountingContext::new().unwrap();
                let session = VisitAccountingSession::begin(
                    VisitAccountingBuilder::new(
                        request(&format!("native-token-missing-{entry}")),
                        &opts,
                        false,
                    ),
                    &context,
                )
                .ok()
                .expect("test owns the accounted session");

                // Every public F4 entry deliberately uses `Off`. While an
                // unsuspended ledger is active, that is a missing authority
                // rather than a legacy call. `p = 1` proves dispatch remains
                // untouched for plain, recording and replay entry points.
                let report = match entry {
                    "plain" => f4(&[], 0, 1, &opts),
                    "record" => f4_record(&[], 0, 1, &opts).0,
                    "replay" => f4_replay(&[], 0, 1, &opts, &F4Trace::default()),
                    _ => unreachable!(),
                };
                assert_empty_accounting_stop(&report);

                let record = session.finish(VisitDispositionV1::Incomplete);
                assert_eq!(
                    record.blocker.as_ref().unwrap().code,
                    "accounting_token_missing"
                );
                assert_eq!(
                    record.blocker.as_ref().unwrap().phase,
                    Some(VisitAccountingPhaseV1::Validation)
                );
                assert_no_non_time_work(&record);
                assert_reconciles(&record);
            }
        });
    }

    #[test]
    fn native_same_thread_token_mismatch_stops_before_engine_entry() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let owning_context = VisitAccountingContext::new().unwrap();
            let wrong_context = VisitAccountingContext::new().unwrap();
            let session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(request("native-token-mismatch"), &opts, false),
                &owning_context,
            )
            .ok()
            .expect("test owns the accounted session");

            let report = f4_with_visit_account(
                &[],
                0,
                1,
                &opts,
                VisitAccount::On(wrong_context.unbound_test_token()),
            );
            assert_empty_accounting_stop(&report);

            let record = session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(
                record.blocker.as_ref().unwrap().code,
                "accounting_token_mismatch"
            );
            assert_eq!(
                record.blocker.as_ref().unwrap().phase,
                Some(VisitAccountingPhaseV1::Validation)
            );
            assert_no_non_time_work(&record);
            assert_reconciles(&record);
        });
    }

    #[test]
    fn native_scoped_foreign_thread_stops_before_engine_entry() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let context = VisitAccountingContext::new().unwrap();
            let session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(request("native-foreign-thread-token"), &opts, false),
                &context,
            )
            .ok()
            .expect("test owns the accounted session");

            let token = session.token();
            let report = std::thread::scope(|scope| {
                scope
                    .spawn(move || {
                        let opts = F4Options::new(Ordering::Grevlex, 4);
                        f4_with_visit_account(&[], 0, 1, &opts, VisitAccount::On(token))
                    })
                    .join()
                    .unwrap()
            });
            assert_empty_accounting_stop(&report);

            let record = session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(record.blocker.as_ref().unwrap().code, "foreign_thread_work");
            assert_eq!(
                record.blocker.as_ref().unwrap().phase,
                Some(VisitAccountingPhaseV1::Validation)
            );
            assert_no_non_time_work(&record);
            assert_reconciles(&record);
        });
    }

    #[test]
    fn native_driver_counter_overflow_stops_before_later_phases() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let context = VisitAccountingContext::new().unwrap();
            let session = begin_counter_overflow_session(
                &context,
                "native-basis-overflow",
                &opts,
                false,
                VisitAccountingCounter::BasisTerms,
            );
            let input = vec![vec![(vec![1], 1), (vec![0], 6)]];

            let (sender, receiver) = std::sync::mpsc::channel();
            let report = observe_progress(sender, || {
                f4_with_visit_account(&input, 1, 7, &opts, VisitAccount::On(session.token()))
            });
            assert_empty_accounting_stop(&report);
            let events: Vec<_> = receiver.try_iter().collect();
            assert_eq!(
                events.iter().map(|event| event.event).collect::<Vec<_>>(),
                vec!["begin"]
            );

            let record = session.finish(VisitDispositionV1::Incomplete);
            let blocker = record.blocker.as_ref().unwrap();
            assert_eq!(blocker.code, "counter_overflow");
            assert_eq!(
                blocker.phase,
                Some(VisitAccountingPhaseV1::InputNormalization)
            );
            assert_eq!(blocker.counter, Some("basis_terms"));
            assert_eq!(record.total.field_multiplications, 2);
            assert_eq!(record.total.field_inversions, 1);
            assert_eq!(record.total.basis_terms, u64::MAX);
            assert_eq!(record.total.critical_pair_candidates, 0);
            assert_eq!(record.total.critical_pairs_selected, 0);
            assert_eq!(record.total.matrix_entries, 0);
            assert_eq!(record.total.row_operations, 0);
            assert!(!record.reconciliation.checked_arithmetic);
            assert!(record.reconciliation.phase_sum_equals_total);
            assert!(!record.reconciliation.operation_tracking_complete);
            assert!(!record.reconciliation.memory_tracking_complete);
            assert!(!record.reconciliation.work_ownership_complete);
            assert!(!record.accounting_complete);
            assert_eq!(
                record.arm.accounting_token_mode,
                "borrowed_traversal_native_driver_gm_normalization_monic_wide_row_reducer_scalar_root_field_root_coefficients_value_filter_storage_token_tls_remaining_allocation_helpers_shadow_v1"
            );
        });
    }

    #[test]
    fn two_thread_accounted_native_entry_is_rejected_before_token_creation() {
        rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap()
            .install(|| {
                let error = solve_visit_accounted_v1(
                    &[],
                    0,
                    ACCOUNTED_TEST_P,
                    &F4Options::new(Ordering::Grevlex, 4),
                    &[],
                    request("two-thread-native-rejection"),
                    |_| false,
                )
                .unwrap_err();
                let record = &error.accounting;
                assert_eq!(record.solver_disposition, VisitDispositionV1::Unsupported);
                assert_eq!(
                    record.blocker.as_ref().unwrap().code,
                    "unsupported_configuration"
                );
                assert!(error.message.contains("one-thread Rayon pool"));
                assert_eq!(record.arm.rayon_threads, 2);
                assert!(record.arm.inside_rayon_worker);
                assert_eq!(
                    record.arm.accounting_token_mode,
                    "not_started_preflight_rejected"
                );
                assert_no_non_time_work(record);
                assert_reconciles_rejected(record);
            });
    }

    #[test]
    fn legacy_entry_point_preserves_serialized_shape() {
        let report = solve_visit(
            &[],
            0,
            7,
            &F4Options::new(Ordering::Grevlex, 4),
            &[],
            |_| false,
        )
        .unwrap();
        assert!(report.accounting_v1.is_none());
        assert!(serde_json::to_value(report)
            .unwrap()
            .get("accounting_v1")
            .is_none());
    }

    #[test]
    fn cached_effective_profile_controls_are_bound_and_fail_closed() {
        assert!(visit_accounting_cached_profile_is_default(
            false,
            FL_MIN_COLS,
            true
        ));
        assert!(!visit_accounting_cached_profile_is_default(
            true,
            FL_MIN_COLS,
            true
        ));
        assert!(!visit_accounting_cached_profile_is_default(
            false,
            FL_MIN_COLS + 1,
            true
        ));
        assert!(!visit_accounting_cached_profile_is_default(
            false,
            FL_MIN_COLS,
            false
        ));

        let report = in_owner_pool(|| {
            solve_visit_accounted_v1(
                &[],
                0,
                ACCOUNTED_TEST_P,
                &F4Options::new(Ordering::Grevlex, 4),
                &[],
                request("cached-profile"),
                |_| false,
            )
            .unwrap()
        });
        let arm = &accounting(&report).arm;
        assert_eq!(arm.faugere_lachartre_build_mode, "row_blocks");
        assert_eq!(arm.faugere_lachartre_min_columns, FL_MIN_COLS);
        assert!(arm.narrow_accumulators_enabled);
    }

    #[test]
    fn zero_variable_complete_and_callback_stop_are_distinct_and_reconcile() {
        for stop in [false, true] {
            let report = in_owner_pool(|| {
                solve_visit_accounted_v1(
                    &[],
                    0,
                    ACCOUNTED_TEST_P,
                    &F4Options::new(Ordering::Grevlex, 4),
                    &[],
                    request(if stop { "stop" } else { "complete" }),
                    |_| stop,
                )
                .unwrap()
            });
            let record = accounting(&report);
            assert_eq!(
                record.solver_disposition,
                if stop {
                    VisitDispositionV1::CallbackStopped
                } else {
                    VisitDispositionV1::CompleteNonempty
                }
            );
            assert_eq!(record.total.traversal_nodes, 1);
            assert_eq!(record.total.callback_deliveries, 1);
            assert_eq!(record.total.matrix_entries, 0);
            assert_reconciles(record);
            // The first slice deliberately refuses promotion until the
            // logical-allocation coverage gate is complete.
            assert!(!record.accounting_complete);
            assert_eq!(record.blocker.as_ref().unwrap().code, "memory_tracking_gap");
        }
    }

    #[test]
    fn private_first_executor_matches_legacy_and_is_sequentially_reusable() {
        let input = vec![vec![(vec![2], 1), (vec![0], ACCOUNTED_TEST_P - 1)]];
        let opts = F4Options::new(Ordering::Grevlex, 4);
        let mut legacy_first = None;
        let legacy = solve_visit(&input, 1, ACCOUNTED_TEST_P, &opts, &[None], |solution| {
            legacy_first = Some(solution.to_vec());
            true
        })
        .unwrap();
        assert!(legacy.stopped_early);

        let mut executor = VisitAccountingExecutorV1::try_new().unwrap();
        let first = executor
            .solve_first(
                &input,
                1,
                ACCOUNTED_TEST_P,
                &opts,
                &[None],
                request("private-first"),
            )
            .unwrap();
        assert_eq!(first.first_solution, legacy_first);
        assert_eq!(first.first_solution, Some(vec![1]));
        assert!(first.report.stopped_early);
        let record = accounting(&first.report);
        assert_eq!(record.solver_disposition, VisitDispositionV1::WitnessFound);
        assert_reconciles_in_mode(record, "private_one_thread_first_result_tls_shadow");
        assert!(!record.accounting_complete);

        let empty = executor
            .solve_first(
                &[],
                1,
                ACCOUNTED_TEST_P,
                &opts,
                &[Some(Vec::new())],
                request("private-empty"),
            )
            .unwrap();
        assert!(empty.first_solution.is_none());
        assert!(!empty.report.stopped_early);
        let record = accounting(&empty.report);
        assert_eq!(record.solver_disposition, VisitDispositionV1::EmptyDomain);
        assert_reconciles_in_mode(record, "private_one_thread_first_result_tls_shadow");
    }

    #[test]
    fn empty_domain_and_expired_entry_have_distinct_dispositions() {
        let empty = in_owner_pool(|| {
            solve_visit_accounted_v1(
                &[],
                1,
                ACCOUNTED_TEST_P,
                &F4Options::new(Ordering::Grevlex, 4),
                &[Some(vec![])],
                request("empty-domain"),
                |_| panic!("empty domain reached callback"),
            )
            .unwrap()
        });
        assert_eq!(
            accounting(&empty).solver_disposition,
            VisitDispositionV1::EmptyDomain
        );
        assert_eq!(accounting(&empty).total.traversal_nodes, 1);
        assert_eq!(accounting(&empty).total.callback_deliveries, 0);
        assert_reconciles(accounting(&empty));

        let timeout = in_owner_pool(|| {
            let mut opts = F4Options::new(Ordering::Grevlex, 4);
            opts.deadline = Some(Instant::now() - Duration::from_millis(1));
            solve_visit_accounted_v1(
                &[],
                0,
                ACCOUNTED_TEST_P,
                &opts,
                &[],
                request("timeout"),
                |_| panic!("expired deadline reached callback"),
            )
            .unwrap()
        });
        assert_eq!(
            accounting(&timeout).solver_disposition,
            VisitDispositionV1::TimedOut
        );
        assert_eq!(accounting(&timeout).total.traversal_nodes, 0);
        assert_reconciles(accounting(&timeout));
    }

    #[test]
    fn resource_and_trace_stops_retain_their_solver_dispositions() {
        let input = vec![
            vec![(vec![2, 0], 1), (vec![0, 0], ACCOUNTED_TEST_P - 1)],
            vec![(vec![1, 1], 1), (vec![0, 0], ACCOUNTED_TEST_P - 1)],
        ];
        let resource = in_owner_pool(|| {
            let mut opts = F4Options::new(Ordering::Grevlex, 10);
            opts.resource_limits = Some(F4ResourceLimits {
                max_pairs: 0,
                max_symbolic_monomials: 1024,
                max_matrix_entries: 100_000,
            });
            solve_visit_accounted_v1(
                &input,
                2,
                ACCOUNTED_TEST_P,
                &opts,
                &[None, None],
                request("resource"),
                |_| panic!("resource stop reached callback"),
            )
            .unwrap()
        });
        assert_eq!(
            accounting(&resource).solver_disposition,
            VisitDispositionV1::ResourceStopped
        );
        assert!(!resource.complete && resource.resource_limit.is_some());
        assert_reconciles(accounting(&resource));

        let traced = in_owner_pool(|| {
            solve_visit_traced_accounted_v1(
                &[],
                0,
                ACCOUNTED_TEST_P,
                &F4Options::new(Ordering::Grevlex, 4),
                &[],
                request("trace"),
                |_| panic!("trace error reached solution callback"),
                |_| Err("accounted trace refusal".into()),
            )
            .unwrap()
        });
        assert_eq!(
            accounting(&traced).solver_disposition,
            VisitDispositionV1::TraceError
        );
        assert_eq!(accounting(&traced).total.trace_deliveries, 1);
        assert_reconciles(accounting(&traced));
    }

    #[test]
    fn known_uninstrumented_branches_stop_before_native_or_delivery_work() {
        let input = vec![vec![(vec![2], 1)], vec![(vec![2], 1), (vec![0], 1)]];
        let opts = F4Options::new(Ordering::Grevlex, 4);

        let traced = in_owner_pool(|| {
            let mut system_events = 0usize;
            let mut other_events = 0usize;
            let report = solve_visit_traced_accounted_v1(
                &input,
                1,
                ACCOUNTED_TEST_P,
                &opts,
                &[None],
                request("recording-boundary"),
                |_| panic!("recording blocker reached visitor"),
                |event| {
                    match event {
                        VisitEvent::System { .. } => system_events += 1,
                        _ => other_events += 1,
                    }
                    Ok(())
                },
            )
            .unwrap();
            (report, system_events, other_events)
        });
        assert_eq!((traced.1, traced.2), (1, 0));
        assert!(!traced.0.complete && !traced.0.trace_stopped);
        assert_eq!(traced.0.f4_runs, 0);
        let record = accounting(&traced.0);
        assert_eq!(record.solver_disposition, VisitDispositionV1::Incomplete);
        assert_eq!(
            record.blocker.as_ref().unwrap().code,
            "uninstrumented_branch"
        );
        assert_eq!(
            record.blocker.as_ref().unwrap().phase,
            Some(VisitAccountingPhaseV1::Traversal)
        );
        assert_eq!(record.total.traversal_nodes, 1);
        assert_eq!(record.total.trace_deliveries, 1);
        assert_eq!(record.total.matrix_entries, 0);
        assert_eq!(record.total.root_candidates, 0);
        assert_eq!(record.total.branch_deliveries, 0);
        assert_eq!(record.total.callback_deliveries, 0);
        assert_reconciles(record);

        let packed = in_owner_pool(|| {
            solve_visit_accounted_v1(
                &input,
                1,
                ACCOUNTED_TEST_P,
                &opts,
                &[None],
                request("packed-boundary"),
                |_| panic!("packed blocker reached visitor"),
            )
            .unwrap()
        });
        assert!(!packed.complete && !packed.stopped_early && !packed.timed_out);
        assert_eq!(packed.f4_runs, 0);
        let record = accounting(&packed);
        assert_eq!(record.solver_disposition, VisitDispositionV1::Incomplete);
        assert_eq!(
            record.blocker.as_ref().unwrap().code,
            "uninstrumented_branch"
        );
        assert_eq!(
            record.blocker.as_ref().unwrap().phase,
            Some(VisitAccountingPhaseV1::SymbolicPreprocessing)
        );
        assert_eq!(record.total.matrix_entries, 0);
        assert_eq!(record.total.root_candidates, 0);
        assert_eq!(record.total.branch_deliveries, 0);
        assert_eq!(record.total.callback_deliveries, 0);
        assert_reconciles(record);
    }

    #[test]
    fn delivery_counter_overflow_stops_before_external_bodies() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);

            let callback_context = VisitAccountingContext::new().unwrap();
            let callback_session = begin_counter_overflow_session(
                &callback_context,
                "callback-overflow",
                &opts,
                false,
                VisitAccountingCounter::CallbackDeliveries,
            );
            let mut callback_entered = false;
            let callback_report = solve_visit_impl(
                &[],
                0,
                7,
                &opts,
                &[],
                VisitAccount::On(callback_session.token()),
                |_| {
                    callback_entered = true;
                    false
                },
                None::<fn(VisitEvent<'_>) -> Result<(), String>>,
                None,
            )
            .unwrap();
            assert!(!callback_entered);
            assert_eq!(callback_report.solutions_visited, 0);
            let callback_record = callback_session.finish(visit_disposition(
                &callback_report,
                false,
                VisitDispositionV1::CallbackStopped,
            ));
            assert_eq!(
                callback_record.solver_disposition,
                VisitDispositionV1::Incomplete
            );
            let blocker = callback_record.blocker.as_ref().unwrap();
            assert_eq!(blocker.code, "counter_overflow");
            assert_eq!(
                blocker.phase,
                Some(VisitAccountingPhaseV1::CallbackDelivery)
            );
            assert_eq!(blocker.counter, Some("callback_deliveries"));
            assert!(!callback_record.reconciliation.checked_arithmetic);
            assert!(callback_record.reconciliation.phase_sum_equals_total);
            assert_eq!(
                callback_record.arm.accounting_token_mode,
                "borrowed_traversal_native_driver_gm_normalization_monic_wide_row_reducer_scalar_root_field_root_coefficients_value_filter_storage_token_tls_remaining_allocation_helpers_shadow_v1"
            );

            let trace_context = VisitAccountingContext::new().unwrap();
            let trace_session = begin_counter_overflow_session(
                &trace_context,
                "trace-overflow",
                &opts,
                true,
                VisitAccountingCounter::TraceDeliveries,
            );
            let mut visitor_entered = false;
            let mut sink_entered = false;
            let trace_report = solve_visit_impl(
                &[],
                0,
                7,
                &opts,
                &[],
                VisitAccount::On(trace_session.token()),
                |_| {
                    visitor_entered = true;
                    false
                },
                Some(|_: VisitEvent<'_>| {
                    sink_entered = true;
                    Ok(())
                }),
                None,
            )
            .unwrap();
            assert!(!visitor_entered && !sink_entered);
            assert!(!trace_report.trace_stopped);
            let trace_record = trace_session.finish(visit_disposition(
                &trace_report,
                false,
                VisitDispositionV1::CallbackStopped,
            ));
            assert_eq!(
                trace_record.solver_disposition,
                VisitDispositionV1::Incomplete
            );
            let blocker = trace_record.blocker.as_ref().unwrap();
            assert_eq!(blocker.code, "counter_overflow");
            assert_eq!(blocker.phase, Some(VisitAccountingPhaseV1::TraceDelivery));
            assert_eq!(blocker.counter, Some("trace_deliveries"));
            assert!(!trace_record.reconciliation.checked_arithmetic);
            assert!(trace_record.reconciliation.phase_sum_equals_total);
            assert_eq!(
                trace_record.arm.accounting_token_mode,
                "borrowed_traversal_native_driver_gm_normalization_monic_wide_row_reducer_scalar_root_field_root_coefficients_value_filter_storage_token_tls_remaining_allocation_helpers_shadow_v1"
            );
        });
    }

    #[test]
    fn same_thread_token_mismatch_stops_before_callback_work() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let owning_context = VisitAccountingContext::new().unwrap();
            let wrong_context = VisitAccountingContext::new().unwrap();
            let session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(request("token-mismatch"), &opts, false),
                &owning_context,
            )
            .ok()
            .expect("test owns the accounted session");

            let mut callback_entered = false;
            let report = solve_visit_impl(
                &[],
                0,
                7,
                &opts,
                &[],
                VisitAccount::On(wrong_context.unbound_test_token()),
                |_| {
                    callback_entered = true;
                    false
                },
                None::<fn(VisitEvent<'_>) -> Result<(), String>>,
                None,
            )
            .unwrap();
            assert!(!callback_entered);
            assert!(!report.complete && !report.stopped_early);
            assert_eq!(report.solutions_visited, 0);

            let record = session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(
                record.blocker.as_ref().unwrap().code,
                "accounting_token_mismatch"
            );
            assert_eq!(record.total.traversal_nodes, 0);
            assert_eq!(record.total.callback_deliveries, 0);
            assert!(!record.accounting_complete);
            assert_reconciles(&record);
        });
    }

    #[test]
    fn scoped_foreign_thread_token_use_is_sticky_and_uncharged() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let context = VisitAccountingContext::new().unwrap();
            let session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(request("foreign-thread-token"), &opts, false),
                &context,
            )
            .ok()
            .expect("test owns the accounted session");

            let token = session.token();
            let control = std::thread::scope(|scope| {
                scope
                    .spawn(move || {
                        VisitAccount::On(token).charge(VisitAccountingCounter::TraversalNodes, 1)
                    })
                    .join()
                    .unwrap()
            });
            assert_eq!(control, VisitAccountingControl::Stop);

            let record = session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(record.blocker.as_ref().unwrap().code, "foreign_thread_work");
            assert_eq!(record.total.traversal_nodes, 0);
            assert_eq!(record.total.callback_deliveries, 0);
            assert!(!record.accounting_complete);
            assert_reconciles(&record);
        });
    }

    #[test]
    fn forgotten_external_pause_fails_closed_and_releases_session_slot() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let context = VisitAccountingContext::new().unwrap();
            let session = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(request("forgotten-pause"), &opts, false),
                &context,
            )
            .ok()
            .expect("test owns the accounted session");

            let pause = VisitAccount::On(session.token()).pause_external().unwrap();
            std::mem::forget(pause);
            let record = session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(
                record.blocker.as_ref().unwrap().code,
                "unbalanced_external_work_suspension"
            );
            assert!(!record.accounting_complete);
            assert_reconciles(&record);

            let next_context = VisitAccountingContext::new().unwrap();
            let next = VisitAccountingSession::begin(
                VisitAccountingBuilder::new(request("after-forgotten-pause"), &opts, false),
                &next_context,
            )
            .ok()
            .expect("failed session releases the worker ledger slot");
            let next_record = next.finish(VisitDispositionV1::Incomplete);
            assert_ne!(
                next_record.blocker.as_ref().unwrap().code,
                "unbalanced_external_work_suspension"
            );
            assert_reconciles(&next_record);
        });
    }

    #[test]
    fn tracked_vec_replacement_growth_charges_actual_overlap_and_phases() {
        in_owner_pool(|| {
            let context = VisitAccountingContext::new().unwrap();
            let session = begin_session(&context, "tracked-vec-replacement-growth");
            let account = VisitAccount::On(session.token());

            let (root_phase, control) = account.phase_scope(VisitAccountingPhaseV1::RootExtraction);
            assert_eq!(control, VisitAccountingControl::Continue);
            let mut tracked =
                VisitTrackedVec::try_with_capacity(session.token(), 2, VisitPayloadClass::Scratch)
                    .unwrap();
            assert!(tracked.is_empty());
            assert_eq!(tracked.len(), 0);
            assert_eq!(tracked.capacity(), 2);
            tracked.push_within_capacity(11u64).unwrap();
            tracked.push_within_capacity(22u64).unwrap();
            assert_eq!(tracked.push_within_capacity(33u64), Err(33));
            let first_capacity = tracked.capacity();
            tracked.try_grow_replacement(first_capacity).unwrap();
            assert_eq!(tracked.capacity(), first_capacity);
            assert_eq!(tracked.as_slice(), &[11, 22]);
            drop(root_phase);

            let replacement_minimum = 4;
            let (growth_phase, control) = account.phase_scope(VisitAccountingPhaseV1::Traversal);
            assert_eq!(control, VisitAccountingControl::Continue);
            tracked.try_grow_replacement(replacement_minimum).unwrap();
            let replacement_capacity = tracked.capacity();
            assert_eq!(replacement_capacity, replacement_minimum);
            assert_eq!(tracked.as_slice(), &[11, 22]);
            drop(growth_phase);

            let (release_phase, control) =
                account.phase_scope(VisitAccountingPhaseV1::CandidateVerification);
            assert_eq!(control, VisitAccountingControl::Continue);
            drop(tracked);
            drop(release_phase);

            let record = session.finish(VisitDispositionV1::Incomplete);
            let word_bytes = std::mem::size_of::<u64>() as u64;
            let requested_bytes = u64::try_from(2usize + replacement_minimum)
                .unwrap()
                .checked_mul(word_bytes)
                .unwrap();
            let first_bytes = u64::try_from(first_capacity)
                .unwrap()
                .checked_mul(word_bytes)
                .unwrap();
            let replacement_bytes = u64::try_from(replacement_capacity)
                .unwrap()
                .checked_mul(word_bytes)
                .unwrap();
            let overlap_bytes = first_bytes.checked_add(replacement_bytes).unwrap();
            assert_eq!(record.total.allocation_requests, 2);
            assert_eq!(record.total.payload_bytes_requested, requested_bytes);
            assert_eq!(record.total.payload_bytes_acquired, overlap_bytes);
            assert_eq!(record.total.payload_bytes_released, overlap_bytes);
            assert_eq!(record.memory.peak_live_payload_bytes, overlap_bytes);
            assert_eq!(record.memory.peak_scratch_payload_bytes, overlap_bytes);
            assert_eq!(requested_bytes, 48);
            assert_eq!(overlap_bytes, 48);

            let root = phase_work(&record, VisitAccountingPhaseV1::RootExtraction);
            assert_eq!(root.allocation_requests, 1);
            assert_eq!(root.payload_bytes_requested, 2 * word_bytes);
            assert_eq!(root.payload_bytes_acquired, first_bytes);
            assert_eq!(root.payload_bytes_released, 0);
            let growth = phase_work(&record, VisitAccountingPhaseV1::Traversal);
            assert_eq!(growth.allocation_requests, 1);
            assert_eq!(
                growth.payload_bytes_requested,
                u64::try_from(replacement_minimum).unwrap() * word_bytes
            );
            assert_eq!(growth.payload_bytes_acquired, replacement_bytes);
            assert_eq!(growth.payload_bytes_released, first_bytes);
            let release = phase_work(&record, VisitAccountingPhaseV1::CandidateVerification);
            assert_eq!(release.payload_bytes_released, replacement_bytes);
            assert_reconciles(&record);
        });
    }

    #[test]
    fn tracked_vec_charges_injected_excess_capacity_not_requested_minimum() {
        in_owner_pool(|| {
            let context = VisitAccountingContext::new().unwrap();
            let session = begin_session(&context, "tracked-vec-excess-capacity");
            let tracked = VisitTrackedVec::<u64>::try_with_capacity_using(
                session.token(),
                2,
                VisitPayloadClass::Scratch,
                |inner, _| inner.try_reserve_exact(5).map_err(|_| ()),
            )
            .unwrap();
            let actual_capacity = tracked.capacity();
            assert!(actual_capacity >= 5);
            drop(tracked);

            let record = session.finish(VisitDispositionV1::Incomplete);
            let actual_bytes = u64::try_from(actual_capacity).unwrap() * 8;
            assert_eq!(record.total.allocation_requests, 1);
            assert_eq!(record.total.payload_bytes_requested, 16);
            assert_eq!(record.total.payload_bytes_acquired, actual_bytes);
            assert_eq!(record.total.payload_bytes_released, actual_bytes);
            assert_eq!(record.memory.peak_live_payload_bytes, actual_bytes);
            assert_eq!(record.memory.peak_scratch_payload_bytes, actual_bytes);
            assert_reconciles(&record);
        });
    }

    #[test]
    fn tracked_vec_allocator_and_growth_failures_leave_no_false_lease() {
        in_owner_pool(|| {
            let refused_context = VisitAccountingContext::new().unwrap();
            let refused_session = begin_session(&refused_context, "tracked-vec-refused");
            let refused: Result<VisitTrackedVec<'_, u64>, _> =
                VisitTrackedVec::try_with_capacity_using(
                    refused_session.token(),
                    2,
                    VisitPayloadClass::Scratch,
                    |_, _| Err(()),
                );
            assert!(refused.is_err());
            drop(refused);
            let refused_record = refused_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(
                refused_record.blocker.as_ref().unwrap().code,
                "allocation_failed"
            );
            assert_eq!(refused_record.total.allocation_requests, 1);
            assert_eq!(refused_record.total.payload_bytes_requested, 16);
            assert_eq!(refused_record.total.payload_bytes_acquired, 0);
            assert_eq!(refused_record.total.payload_bytes_released, 0);
            assert_reconciles(&refused_record);

            let growth_context = VisitAccountingContext::new().unwrap();
            let growth_session = begin_session(&growth_context, "tracked-vec-growth-refused");
            let mut tracked = VisitTrackedVec::try_with_capacity(
                growth_session.token(),
                2,
                VisitPayloadClass::Scratch,
            )
            .unwrap();
            tracked.push_within_capacity(7u64).unwrap();
            tracked.push_within_capacity(9u64).unwrap();
            let original_capacity = tracked.capacity();
            let original_contents = tracked.as_slice().to_vec();
            let requested_growth = original_capacity.checked_add(1).unwrap();
            let growth = tracked.try_grow_replacement_using(requested_growth, |_, _| Err(()));
            assert!(growth.is_err());
            assert_eq!(tracked.capacity(), original_capacity);
            assert_eq!(tracked.as_slice(), original_contents.as_slice());
            drop(tracked);

            let growth_record = growth_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(
                growth_record.blocker.as_ref().unwrap().code,
                "allocation_failed"
            );
            assert_eq!(growth_record.total.allocation_requests, 2);
            assert_eq!(
                growth_record.total.payload_bytes_acquired,
                u64::try_from(original_capacity).unwrap() * 8
            );
            assert_eq!(
                growth_record.total.payload_bytes_released,
                growth_record.total.payload_bytes_acquired
            );
            assert_eq!(
                growth_record.memory.peak_live_payload_bytes,
                growth_record.total.payload_bytes_acquired
            );
            assert_reconciles(&growth_record);

            let activation_context = VisitAccountingContext::new().unwrap();
            let activation_session = begin_session(
                &activation_context,
                "tracked-vec-growth-activation-rejected",
            );
            let mut tracked = VisitTrackedVec::try_with_capacity(
                activation_session.token(),
                2,
                VisitPayloadClass::Scratch,
            )
            .unwrap();
            tracked.push_within_capacity(13u64).unwrap();
            tracked.push_within_capacity(17u64).unwrap();
            let original_capacity = tracked.capacity();
            let original_contents = tracked.as_slice().to_vec();
            VISIT_ACCOUNTING_ACTIVE.with(|slot| {
                let mut slot = slot.borrow_mut();
                let accounting = slot.as_mut().unwrap();
                let phase = accounting.current_phase.index();
                accounting.phases[phase].payload_bytes_acquired = u64::MAX;
                accounting.total.payload_bytes_acquired = u64::MAX;
            });
            let growth = tracked.try_grow_replacement(original_capacity.checked_add(1).unwrap());
            assert!(growth.is_err());
            assert_eq!(tracked.capacity(), original_capacity);
            assert_eq!(tracked.as_slice(), original_contents.as_slice());
            drop(tracked);

            let activation_record = activation_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(
                activation_record.blocker.as_ref().unwrap().code,
                "counter_overflow"
            );
            assert_eq!(
                activation_record.blocker.as_ref().unwrap().counter,
                Some("payload_bytes_acquired")
            );
            assert_eq!(activation_record.total.allocation_requests, 2);
            assert_eq!(activation_record.total.payload_bytes_acquired, u64::MAX);
            assert_eq!(
                activation_record.total.payload_bytes_released,
                u64::try_from(original_capacity).unwrap() * 8
            );
            assert_eq!(
                activation_record
                    .memory
                    .pending_allocation_requests_at_finish,
                0
            );
            assert_eq!(activation_record.memory.pending_payload_bytes_at_finish, 0);
            assert_eq!(activation_record.memory.live_payload_bytes_at_finish, 0);
            assert!(!activation_record.reconciliation.memory_balanced);
            assert_overflow_reconciles(&activation_record);
        });
    }

    #[test]
    fn tracked_vec_drops_elements_before_releasing_its_lease() {
        use std::cell::Cell;

        struct DropProbe<'a> {
            observed_live_lease: &'a Cell<bool>,
            byte: u8,
        }

        impl Drop for DropProbe<'_> {
            fn drop(&mut self) {
                let _ = self.byte;
                VISIT_ACCOUNTING_ACTIVE.with(|slot| {
                    let slot = slot.borrow();
                    let accounting = slot.as_ref().expect("drop remains inside the session");
                    assert!(accounting.live_payload_bytes > 0);
                    assert!(accounting.live_scratch_payload_bytes > 0);
                });
                self.observed_live_lease.set(true);
            }
        }

        in_owner_pool(|| {
            let observed = Cell::new(false);
            let context = VisitAccountingContext::new().unwrap();
            let session = begin_session(&context, "tracked-vec-drop-order");
            let mut tracked =
                VisitTrackedVec::try_with_capacity(session.token(), 1, VisitPayloadClass::Scratch)
                    .unwrap();
            let actual_capacity = tracked.capacity();
            tracked
                .push_within_capacity(DropProbe {
                    observed_live_lease: &observed,
                    byte: 1,
                })
                .ok()
                .unwrap();
            drop(tracked);
            assert!(observed.get());

            let record = session.finish(VisitDispositionV1::Incomplete);
            let actual_bytes = u64::try_from(actual_capacity).unwrap()
                * u64::try_from(std::mem::size_of::<DropProbe<'_>>()).unwrap();
            assert_eq!(record.total.payload_bytes_acquired, actual_bytes);
            assert_eq!(record.total.payload_bytes_released, actual_bytes);
            assert_reconciles(&record);
        });
    }

    #[test]
    fn tracked_vec_zero_zst_clone_unwind_and_forget_are_fail_closed() {
        in_owner_pool(|| {
            let zero_context = VisitAccountingContext::new().unwrap();
            let zero_session = begin_session(&zero_context, "tracked-vec-zero-zst");
            let zero = VisitTrackedVec::<u64>::try_with_capacity_using(
                zero_session.token(),
                0,
                VisitPayloadClass::Scratch,
                |_, _| panic!("zero capacity reached allocator hook"),
            )
            .unwrap();
            let zst = VisitTrackedVec::<()>::try_with_capacity_using(
                zero_session.token(),
                usize::MAX,
                VisitPayloadClass::Scratch,
                |_, _| panic!("ZST capacity reached allocator hook"),
            )
            .unwrap();
            drop(zero);
            drop(zst);
            let zero_record = zero_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(zero_record.total.allocation_requests, 0);
            assert_eq!(zero_record.total.payload_bytes_requested, 0);
            assert_eq!(zero_record.total.payload_bytes_acquired, 0);
            assert_eq!(zero_record.total.payload_bytes_released, 0);
            assert_reconciles(&zero_record);

            struct PanicClone(u8);
            impl Clone for PanicClone {
                fn clone(&self) -> Self {
                    let _ = self.0;
                    panic!("injected tracked-vector clone panic")
                }
            }

            let unwind_context = VisitAccountingContext::new().unwrap();
            let unwind_session = begin_session(&unwind_context, "tracked-vec-clone-unwind");
            let unwind = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                let _ = VisitTrackedVec::try_with_len(
                    unwind_session.token(),
                    2,
                    PanicClone(1),
                    VisitPayloadClass::Scratch,
                );
            }));
            assert!(unwind.is_err());
            let unwind_record = unwind_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(unwind_record.total.allocation_requests, 1);
            assert!(unwind_record.total.payload_bytes_acquired >= 2);
            assert_eq!(
                unwind_record.total.payload_bytes_released,
                unwind_record.total.payload_bytes_acquired
            );
            assert_reconciles(&unwind_record);

            let forgotten_context = VisitAccountingContext::new().unwrap();
            let forgotten_session = begin_session(&forgotten_context, "tracked-vec-forgotten");
            let forgotten = VisitTrackedVec::<u64>::try_with_capacity(
                forgotten_session.token(),
                2,
                VisitPayloadClass::Scratch,
            )
            .unwrap();
            let forgotten_bytes = u64::try_from(forgotten.capacity()).unwrap() * 8;
            std::mem::forget(forgotten);
            let forgotten_record = forgotten_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(
                forgotten_record.blocker.as_ref().unwrap().code,
                "memory_reconciliation_mismatch"
            );
            assert_eq!(
                forgotten_record.total.payload_bytes_acquired,
                forgotten_bytes
            );
            assert_eq!(forgotten_record.total.payload_bytes_released, 0);
            assert_eq!(
                forgotten_record.memory.live_payload_bytes_at_finish,
                forgotten_bytes
            );
            assert_eq!(
                forgotten_record.memory.live_scratch_payload_bytes_at_finish,
                forgotten_bytes
            );
            assert!(!forgotten_record.reconciliation.memory_balanced);
        });
    }

    #[test]
    fn payload_leases_track_nested_live_and_scratch_peaks_exactly() {
        in_owner_pool(|| {
            let context = VisitAccountingContext::new().unwrap();
            let session = begin_session(&context, "payload-nested-peaks");
            let account = VisitAccount::On(session.token());

            let persistent = account
                .request_payload::<u8>(16, VisitPayloadClass::Persistent)
                .unwrap()
                .unwrap()
                .activate(16)
                .unwrap();
            let scratch_24 = account
                .request_payload::<u8>(24, VisitPayloadClass::Scratch)
                .unwrap()
                .unwrap()
                .activate(24)
                .unwrap();
            let scratch_8 = account
                .request_payload::<u8>(8, VisitPayloadClass::Scratch)
                .unwrap()
                .unwrap()
                .activate(8)
                .unwrap();
            drop(scratch_8);
            drop(scratch_24);
            drop(persistent);

            let record = session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(record.total.allocation_requests, 3);
            assert_eq!(record.total.payload_bytes_requested, 48);
            assert_eq!(record.total.payload_bytes_acquired, 48);
            assert_eq!(record.total.payload_bytes_released, 48);
            assert_eq!(record.memory.peak_live_payload_bytes, 48);
            assert_eq!(record.memory.peak_scratch_payload_bytes, 32);
            assert_reconciles(&record);
        });
    }

    #[test]
    fn payload_excess_capacity_is_charged_and_valid() {
        in_owner_pool(|| {
            let context = VisitAccountingContext::new().unwrap();
            let session = begin_session(&context, "payload-excess-capacity");
            let account = VisitAccount::On(session.token());
            let lease = account
                .request_payload::<u8>(16, VisitPayloadClass::Persistent)
                .unwrap()
                .unwrap()
                .activate(32)
                .unwrap();
            drop(lease);

            let record = session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(record.total.allocation_requests, 1);
            assert_eq!(record.total.payload_bytes_requested, 16);
            assert_eq!(record.total.payload_bytes_acquired, 32);
            assert_eq!(record.total.payload_bytes_released, 32);
            assert_eq!(record.memory.peak_live_payload_bytes, 32);
            assert_eq!(record.blocker.as_ref().unwrap().code, "memory_tracking_gap");
            assert_reconciles(&record);
        });
    }

    #[test]
    fn payload_request_bundle_overflows_are_atomic() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);

            let request_context = VisitAccountingContext::new().unwrap();
            let request_session = begin_counter_overflow_session(
                &request_context,
                "payload-request-count-overflow",
                &opts,
                false,
                VisitAccountingCounter::AllocationRequests,
            );
            let request_result = VisitAccount::On(request_session.token())
                .request_payload::<u8>(16, VisitPayloadClass::Persistent);
            assert!(request_result.is_err());
            drop(request_result);
            let request_record = request_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(request_record.total.allocation_requests, u64::MAX);
            assert_eq!(request_record.total.payload_bytes_requested, 0);
            assert_eq!(
                request_record.memory.pending_allocation_requests_at_finish,
                0
            );
            assert_eq!(request_record.memory.pending_payload_bytes_at_finish, 0);
            assert_eq!(
                request_record.blocker.as_ref().unwrap().counter,
                Some("allocation_requests")
            );
            assert!(request_record.reconciliation.memory_balanced);
            assert_overflow_reconciles(&request_record);

            let bytes_context = VisitAccountingContext::new().unwrap();
            let bytes_session = begin_counter_overflow_session(
                &bytes_context,
                "payload-request-bytes-overflow",
                &opts,
                false,
                VisitAccountingCounter::PayloadBytesRequested,
            );
            let bytes_result = VisitAccount::On(bytes_session.token())
                .request_payload::<u8>(16, VisitPayloadClass::Persistent);
            assert!(bytes_result.is_err());
            drop(bytes_result);
            let bytes_record = bytes_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(bytes_record.total.allocation_requests, 0);
            assert_eq!(bytes_record.total.payload_bytes_requested, u64::MAX);
            assert_eq!(bytes_record.memory.pending_allocation_requests_at_finish, 0);
            assert_eq!(bytes_record.memory.pending_payload_bytes_at_finish, 0);
            assert_eq!(
                bytes_record.blocker.as_ref().unwrap().counter,
                Some("payload_bytes_requested")
            );
            assert!(bytes_record.reconciliation.memory_balanced);
            assert_overflow_reconciles(&bytes_record);
        });
    }

    #[test]
    fn payload_request_late_members_and_total_only_overflows_are_atomic() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);

            let total_request_context = VisitAccountingContext::new().unwrap();
            let mut total_request_builder = VisitAccountingBuilder::new(
                request("payload-total-request-overflow"),
                &opts,
                false,
            );
            total_request_builder.total.allocation_requests = u64::MAX;
            total_request_builder.phases[VisitAccountingPhaseV1::RootExtraction.index()]
                .allocation_requests = u64::MAX;
            let total_request_session =
                VisitAccountingSession::begin(total_request_builder, &total_request_context)
                    .ok()
                    .unwrap();
            let result = VisitAccount::On(total_request_session.token())
                .request_payload::<u8>(16, VisitPayloadClass::Persistent);
            assert!(result.is_err());
            drop(result);
            let total_request = total_request_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(total_request.total.allocation_requests, u64::MAX);
            assert_eq!(total_request.total.payload_bytes_requested, 0);
            assert_eq!(
                phase_work(&total_request, VisitAccountingPhaseV1::Validation).allocation_requests,
                0
            );
            assert_eq!(
                total_request.blocker.as_ref().unwrap().counter,
                Some("allocation_requests")
            );
            assert!(total_request.reconciliation.memory_balanced);
            assert_overflow_reconciles(&total_request);

            let total_bytes_context = VisitAccountingContext::new().unwrap();
            let mut total_bytes_builder =
                VisitAccountingBuilder::new(request("payload-total-bytes-overflow"), &opts, false);
            total_bytes_builder.total.payload_bytes_requested = u64::MAX;
            total_bytes_builder.phases[VisitAccountingPhaseV1::RootExtraction.index()]
                .payload_bytes_requested = u64::MAX;
            let total_bytes_session =
                VisitAccountingSession::begin(total_bytes_builder, &total_bytes_context)
                    .ok()
                    .unwrap();
            let result = VisitAccount::On(total_bytes_session.token())
                .request_payload::<u8>(16, VisitPayloadClass::Persistent);
            assert!(result.is_err());
            drop(result);
            let total_bytes = total_bytes_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(total_bytes.total.allocation_requests, 0);
            assert_eq!(total_bytes.total.payload_bytes_requested, u64::MAX);
            let validation = phase_work(&total_bytes, VisitAccountingPhaseV1::Validation);
            assert_eq!(validation.allocation_requests, 0);
            assert_eq!(validation.payload_bytes_requested, 0);
            assert_eq!(
                total_bytes.blocker.as_ref().unwrap().counter,
                Some("payload_bytes_requested")
            );
            assert!(total_bytes.reconciliation.memory_balanced);
            assert_overflow_reconciles(&total_bytes);

            let pending_count_context = VisitAccountingContext::new().unwrap();
            let mut pending_count_builder = VisitAccountingBuilder::new(
                request("payload-pending-count-overflow"),
                &opts,
                false,
            );
            pending_count_builder.pending_allocation_requests = u64::MAX;
            let pending_count_session =
                VisitAccountingSession::begin(pending_count_builder, &pending_count_context)
                    .ok()
                    .unwrap();
            let result = VisitAccount::On(pending_count_session.token())
                .request_payload::<u8>(16, VisitPayloadClass::Persistent);
            assert!(result.is_err());
            drop(result);
            let pending_count = pending_count_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(pending_count.total.allocation_requests, 0);
            assert_eq!(pending_count.total.payload_bytes_requested, 0);
            assert_eq!(
                pending_count.memory.pending_allocation_requests_at_finish,
                u64::MAX
            );
            assert_eq!(pending_count.memory.pending_payload_bytes_at_finish, 0);
            assert_eq!(
                pending_count.blocker.as_ref().unwrap().counter,
                Some("pending_allocation_requests")
            );
            assert!(!pending_count.reconciliation.memory_balanced);
            assert_overflow_reconciles(&pending_count);

            let pending_bytes_context = VisitAccountingContext::new().unwrap();
            let mut pending_bytes_builder = VisitAccountingBuilder::new(
                request("payload-pending-bytes-overflow"),
                &opts,
                false,
            );
            pending_bytes_builder.pending_payload_bytes = u64::MAX;
            let pending_bytes_session =
                VisitAccountingSession::begin(pending_bytes_builder, &pending_bytes_context)
                    .ok()
                    .unwrap();
            let result = VisitAccount::On(pending_bytes_session.token())
                .request_payload::<u8>(16, VisitPayloadClass::Persistent);
            assert!(result.is_err());
            drop(result);
            let pending_bytes = pending_bytes_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(pending_bytes.total.allocation_requests, 0);
            assert_eq!(pending_bytes.total.payload_bytes_requested, 0);
            assert_eq!(
                pending_bytes.memory.pending_allocation_requests_at_finish,
                0
            );
            assert_eq!(
                pending_bytes.memory.pending_payload_bytes_at_finish,
                u64::MAX
            );
            assert_eq!(
                pending_bytes.blocker.as_ref().unwrap().counter,
                Some("pending_payload_bytes")
            );
            assert!(!pending_bytes.reconciliation.memory_balanced);
            assert_overflow_reconciles(&pending_bytes);
        });
    }

    #[test]
    fn payload_layout_overflow_precedes_request_accounting() {
        in_owner_pool(|| {
            let context = VisitAccountingContext::new().unwrap();
            let session = begin_session(&context, "payload-layout-overflow");
            let result = VisitAccount::On(session.token())
                .request_payload::<u64>(usize::MAX, VisitPayloadClass::Persistent);
            assert!(result.is_err());
            drop(result);

            let record = session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(record.total.allocation_requests, 0);
            assert_eq!(record.total.payload_bytes_requested, 0);
            assert_eq!(record.total.payload_bytes_acquired, 0);
            assert_eq!(record.total.payload_bytes_released, 0);
            assert_eq!(record.memory.pending_allocation_requests_at_finish, 0);
            assert_eq!(record.memory.live_payload_bytes_at_finish, 0);
            let blocker = record.blocker.as_ref().unwrap();
            assert_eq!(blocker.code, "counter_overflow");
            assert_eq!(blocker.counter, Some("payload_bytes_requested"));
            assert!(record.reconciliation.memory_balanced);
            assert_overflow_reconciles(&record);
        });
    }

    #[test]
    fn payload_release_after_sticky_blocker_preserves_first_reason() {
        in_owner_pool(|| {
            let context = VisitAccountingContext::new().unwrap();
            let session = begin_session(&context, "payload-sticky-release");
            let account = VisitAccount::On(session.token());
            let lease = account
                .request_payload::<u8>(16, VisitPayloadClass::Persistent)
                .unwrap()
                .unwrap()
                .activate(16)
                .unwrap();
            assert_eq!(
                account.block("seeded_payload_block", None, "seeded for cleanup control"),
                VisitAccountingControl::Stop
            );
            drop(lease);

            let record = session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(
                record.blocker.as_ref().unwrap().code,
                "seeded_payload_block"
            );
            assert_eq!(record.total.payload_bytes_acquired, 16);
            assert_eq!(record.total.payload_bytes_released, 16);
            assert_reconciles(&record);
        });
    }

    #[test]
    fn payload_release_during_external_pause_blocks_but_balances() {
        in_owner_pool(|| {
            let context = VisitAccountingContext::new().unwrap();
            let session = begin_session(&context, "payload-suspended-release");
            let account = VisitAccount::On(session.token());
            let lease = account
                .request_payload::<u8>(16, VisitPayloadClass::Scratch)
                .unwrap()
                .unwrap()
                .activate(16)
                .unwrap();
            let pause = account.pause_external().unwrap();
            drop(lease);
            drop(pause);

            let record = session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(
                record.blocker.as_ref().unwrap().code,
                "payload_release_during_external_work"
            );
            assert_eq!(record.total.payload_bytes_acquired, 16);
            assert_eq!(record.total.payload_bytes_released, 16);
            assert_reconciles(&record);
        });
    }

    #[test]
    fn forgotten_payload_lease_fails_memory_reconciliation() {
        in_owner_pool(|| {
            let context = VisitAccountingContext::new().unwrap();
            let session = begin_session(&context, "payload-forgotten-lease");
            let lease = VisitAccount::On(session.token())
                .request_payload::<u8>(16, VisitPayloadClass::Scratch)
                .unwrap()
                .unwrap()
                .activate(16)
                .unwrap();
            std::mem::forget(lease);

            let record = session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(record.total.allocation_requests, 1);
            assert_eq!(record.total.payload_bytes_requested, 16);
            assert_eq!(record.total.payload_bytes_acquired, 16);
            assert_eq!(record.total.payload_bytes_released, 0);
            assert_eq!(record.memory.pending_allocation_requests_at_finish, 0);
            assert_eq!(record.memory.live_payload_bytes_at_finish, 16);
            assert_eq!(record.memory.live_scratch_payload_bytes_at_finish, 16);
            assert_eq!(record.memory.peak_live_payload_bytes, 16);
            assert_eq!(record.memory.peak_scratch_payload_bytes, 16);
            assert!(!record.reconciliation.memory_balanced);
            assert_eq!(
                record.blocker.as_ref().unwrap().code,
                "memory_reconciliation_mismatch"
            );
            let mut sum = VisitAccountingWorkV1::default();
            for phase in &record.phases {
                sum.checked_add_assign(&phase.work).unwrap();
            }
            assert_eq!(sum, record.total);
        });
    }

    #[test]
    fn forgotten_and_dropped_payload_reservations_are_distinct() {
        in_owner_pool(|| {
            let forgotten_context = VisitAccountingContext::new().unwrap();
            let forgotten_session = begin_session(&forgotten_context, "payload-forgotten-request");
            let reservation = VisitAccount::On(forgotten_session.token())
                .request_payload::<u8>(16, VisitPayloadClass::Persistent)
                .unwrap()
                .unwrap();
            std::mem::forget(reservation);
            let forgotten = forgotten_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(forgotten.total.allocation_requests, 1);
            assert_eq!(forgotten.total.payload_bytes_requested, 16);
            assert_eq!(forgotten.total.payload_bytes_acquired, 0);
            assert_eq!(forgotten.memory.pending_allocation_requests_at_finish, 1);
            assert_eq!(forgotten.memory.pending_payload_bytes_at_finish, 16);
            assert_eq!(forgotten.memory.live_payload_bytes_at_finish, 0);
            assert!(!forgotten.reconciliation.memory_balanced);
            assert_eq!(
                forgotten.blocker.as_ref().unwrap().code,
                "memory_reconciliation_mismatch"
            );

            let dropped_context = VisitAccountingContext::new().unwrap();
            let dropped_session = begin_session(&dropped_context, "payload-dropped-request");
            let reservation = VisitAccount::On(dropped_session.token())
                .request_payload::<u8>(16, VisitPayloadClass::Persistent)
                .unwrap()
                .unwrap();
            drop(reservation);
            let dropped = dropped_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(
                dropped.blocker.as_ref().unwrap().code,
                "allocation_request_abandoned"
            );
            assert_eq!(dropped.memory.pending_allocation_requests_at_finish, 0);
            assert_eq!(dropped.memory.pending_payload_bytes_at_finish, 0);
            assert_reconciles(&dropped);
        });
    }

    #[test]
    fn payload_requests_reject_wrong_and_foreign_owners_uncharged() {
        in_owner_pool(|| {
            let owning_context = VisitAccountingContext::new().unwrap();
            let wrong_context = VisitAccountingContext::new().unwrap();
            let wrong_session = begin_session(&owning_context, "payload-wrong-token");
            let wrong = VisitAccount::On(wrong_context.unbound_test_token())
                .request_payload::<u8>(16, VisitPayloadClass::Persistent);
            assert!(wrong.is_err());
            let wrong_record = wrong_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(
                wrong_record.blocker.as_ref().unwrap().code,
                "accounting_token_mismatch"
            );
            assert_eq!(wrong_record.total.allocation_requests, 0);
            assert_eq!(wrong_record.total.payload_bytes_requested, 0);
            assert_eq!(wrong_record.total.payload_bytes_acquired, 0);
            assert_eq!(wrong_record.memory.pending_allocation_requests_at_finish, 0);
            assert_reconciles(&wrong_record);

            let foreign_context = VisitAccountingContext::new().unwrap();
            let foreign_session = begin_session(&foreign_context, "payload-foreign-token");
            let token = foreign_session.token();
            let stopped = std::thread::scope(|scope| {
                scope
                    .spawn(move || {
                        VisitAccount::On(token)
                            .request_payload::<u8>(16, VisitPayloadClass::Persistent)
                            .is_err()
                    })
                    .join()
                    .unwrap()
            });
            assert!(stopped);
            let foreign_record = foreign_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(
                foreign_record.blocker.as_ref().unwrap().code,
                "foreign_thread_work"
            );
            assert_eq!(foreign_record.total.allocation_requests, 0);
            assert_eq!(foreign_record.total.payload_bytes_requested, 0);
            assert_eq!(foreign_record.total.payload_bytes_acquired, 0);
            assert_eq!(
                foreign_record.memory.pending_allocation_requests_at_finish,
                0
            );
            assert_reconciles(&foreign_record);
        });
    }

    #[test]
    fn payload_allocator_failure_retains_request_without_live_bytes() {
        in_owner_pool(|| {
            let context = VisitAccountingContext::new().unwrap();
            let session = begin_session(&context, "payload-allocation-failed");
            let reservation = VisitAccount::On(session.token())
                .request_payload::<u8>(16, VisitPayloadClass::Persistent)
                .unwrap()
                .unwrap();
            assert_eq!(
                reservation.allocation_failed("injected allocator refusal"),
                VisitAccountingControl::Stop
            );

            let record = session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(record.blocker.as_ref().unwrap().code, "allocation_failed");
            assert_eq!(record.total.allocation_requests, 1);
            assert_eq!(record.total.payload_bytes_requested, 16);
            assert_eq!(record.total.payload_bytes_acquired, 0);
            assert_eq!(record.total.payload_bytes_released, 0);
            assert_eq!(record.memory.pending_allocation_requests_at_finish, 0);
            assert_eq!(record.memory.live_payload_bytes_at_finish, 0);
            assert_reconciles(&record);
        });
    }

    #[test]
    fn payload_activation_shortfall_and_capacity_overflow_resolve_pending() {
        in_owner_pool(|| {
            let short_context = VisitAccountingContext::new().unwrap();
            let short_session = begin_session(&short_context, "payload-capacity-shortfall");
            let short = VisitAccount::On(short_session.token())
                .request_payload::<u8>(16, VisitPayloadClass::Persistent)
                .unwrap()
                .unwrap()
                .activate(15);
            assert!(short.is_err());
            drop(short);
            let short_record = short_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(
                short_record.blocker.as_ref().unwrap().code,
                "allocator_capacity_shortfall"
            );
            assert_eq!(short_record.total.payload_bytes_acquired, 0);
            assert_eq!(short_record.memory.pending_allocation_requests_at_finish, 0);
            assert!(short_record.reconciliation.memory_balanced);
            assert_reconciles(&short_record);

            let overflow_context = VisitAccountingContext::new().unwrap();
            let overflow_session = begin_session(&overflow_context, "payload-capacity-overflow");
            let overflow = VisitAccount::On(overflow_session.token())
                .request_payload::<u64>(1, VisitPayloadClass::Persistent)
                .unwrap()
                .unwrap()
                .activate(usize::MAX);
            assert!(overflow.is_err());
            drop(overflow);
            let overflow_record = overflow_session.finish(VisitDispositionV1::Incomplete);
            let blocker = overflow_record.blocker.as_ref().unwrap();
            assert_eq!(blocker.code, "allocator_capacity_overflow");
            assert_eq!(blocker.counter, Some("payload_bytes_acquired"));
            assert_eq!(overflow_record.total.payload_bytes_acquired, 0);
            assert_eq!(
                overflow_record.memory.pending_allocation_requests_at_finish,
                0
            );
            assert_eq!(overflow_record.memory.live_payload_bytes_at_finish, 0);
            assert!(overflow_record.reconciliation.memory_balanced);
            assert_overflow_reconciles(&overflow_record);
        });
    }

    #[test]
    fn payload_activation_suspension_and_late_live_overflow_fail_closed() {
        in_owner_pool(|| {
            let suspended_context = VisitAccountingContext::new().unwrap();
            let suspended_session =
                begin_session(&suspended_context, "payload-activation-suspended");
            let suspended_account = VisitAccount::On(suspended_session.token());
            let reservation = suspended_account
                .request_payload::<u8>(16, VisitPayloadClass::Persistent)
                .unwrap()
                .unwrap();
            let pause = suspended_account.pause_external().unwrap();
            let activation = reservation.activate(16);
            assert!(activation.is_err());
            drop(activation);
            drop(pause);
            let suspended = suspended_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(
                suspended.blocker.as_ref().unwrap().code,
                "payload_activation_during_external_work"
            );
            assert_eq!(suspended.total.allocation_requests, 1);
            assert_eq!(suspended.total.payload_bytes_requested, 16);
            assert_eq!(suspended.total.payload_bytes_acquired, 0);
            assert_eq!(suspended.memory.pending_allocation_requests_at_finish, 0);
            assert_eq!(suspended.memory.pending_payload_bytes_at_finish, 0);
            assert!(suspended.reconciliation.memory_balanced);
            assert_reconciles(&suspended);

            let opts = F4Options::new(Ordering::Grevlex, 4);
            let live_context = VisitAccountingContext::new().unwrap();
            let mut live_builder =
                VisitAccountingBuilder::new(request("payload-live-overflow"), &opts, false);
            live_builder.live_payload_bytes = u64::MAX;
            live_builder.peak_live_payload_bytes = u64::MAX;
            let live_session = VisitAccountingSession::begin(live_builder, &live_context)
                .ok()
                .unwrap();
            let activation = VisitAccount::On(live_session.token())
                .request_payload::<u8>(16, VisitPayloadClass::Persistent)
                .unwrap()
                .unwrap()
                .activate(16);
            assert!(activation.is_err());
            drop(activation);
            let live = live_session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(live.total.allocation_requests, 1);
            assert_eq!(live.total.payload_bytes_requested, 16);
            assert_eq!(live.total.payload_bytes_acquired, 0);
            assert_eq!(live.memory.pending_allocation_requests_at_finish, 0);
            assert_eq!(live.memory.pending_payload_bytes_at_finish, 0);
            assert_eq!(live.memory.live_payload_bytes_at_finish, u64::MAX);
            let blocker = live.blocker.as_ref().unwrap();
            assert_eq!(blocker.code, "counter_overflow");
            assert_eq!(blocker.counter, Some("live_payload_bytes"));
            assert!(!live.reconciliation.memory_balanced);
            assert_overflow_reconciles(&live);
        });
    }

    #[test]
    fn payload_acquired_counter_overflow_resolves_pending_without_lease() {
        in_owner_pool(|| {
            let opts = F4Options::new(Ordering::Grevlex, 4);
            let context = VisitAccountingContext::new().unwrap();
            let session = begin_counter_overflow_session(
                &context,
                "payload-acquired-overflow",
                &opts,
                false,
                VisitAccountingCounter::PayloadBytesAcquired,
            );
            let activation = VisitAccount::On(session.token())
                .request_payload::<u8>(16, VisitPayloadClass::Persistent)
                .unwrap()
                .unwrap()
                .activate(16);
            assert!(activation.is_err());
            drop(activation);

            let record = session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(record.total.allocation_requests, 1);
            assert_eq!(record.total.payload_bytes_requested, 16);
            assert_eq!(record.total.payload_bytes_acquired, u64::MAX);
            assert_eq!(record.total.payload_bytes_released, 0);
            assert_eq!(record.memory.pending_allocation_requests_at_finish, 0);
            assert_eq!(record.memory.pending_payload_bytes_at_finish, 0);
            assert_eq!(record.memory.live_payload_bytes_at_finish, 0);
            assert!(!record.reconciliation.memory_balanced);
            let blocker = record.blocker.as_ref().unwrap();
            assert_eq!(blocker.code, "counter_overflow");
            assert_eq!(blocker.counter, Some("payload_bytes_acquired"));
            assert_overflow_reconciles(&record);
        });
    }

    #[test]
    fn payload_phase_attribution_follows_request_activation_and_release() {
        in_owner_pool(|| {
            let context = VisitAccountingContext::new().unwrap();
            let session = begin_session(&context, "payload-phase-attribution");
            let account = VisitAccount::On(session.token());

            let (traversal, control) = account.phase_scope(VisitAccountingPhaseV1::Traversal);
            assert_eq!(control, VisitAccountingControl::Continue);
            let lease = account
                .request_payload::<u8>(16, VisitPayloadClass::Persistent)
                .unwrap()
                .unwrap()
                .activate(16)
                .unwrap();
            drop(traversal);

            let (verification, control) =
                account.phase_scope(VisitAccountingPhaseV1::CandidateVerification);
            assert_eq!(control, VisitAccountingControl::Continue);
            drop(lease);
            drop(verification);

            let record = session.finish(VisitDispositionV1::Incomplete);
            let traversal = phase_work(&record, VisitAccountingPhaseV1::Traversal);
            assert_eq!(traversal.allocation_requests, 1);
            assert_eq!(traversal.payload_bytes_requested, 16);
            assert_eq!(traversal.payload_bytes_acquired, 16);
            assert_eq!(traversal.payload_bytes_released, 0);
            let verification = phase_work(&record, VisitAccountingPhaseV1::CandidateVerification);
            assert_eq!(verification.allocation_requests, 0);
            assert_eq!(verification.payload_bytes_requested, 0);
            assert_eq!(verification.payload_bytes_acquired, 0);
            assert_eq!(verification.payload_bytes_released, 16);
            assert_reconciles(&record);
        });
    }

    #[test]
    fn payload_release_overflow_leaves_live_state_for_seal() {
        in_owner_pool(|| {
            let context = VisitAccountingContext::new().unwrap();
            let session = begin_session(&context, "payload-release-overflow");
            let lease = VisitAccount::On(session.token())
                .request_payload::<u8>(16, VisitPayloadClass::Persistent)
                .unwrap()
                .unwrap()
                .activate(16)
                .unwrap();
            VISIT_ACCOUNTING_ACTIVE.with(|slot| {
                let mut slot = slot.borrow_mut();
                let accounting = slot.as_mut().unwrap();
                let phase = accounting.current_phase.index();
                accounting.phases[phase].payload_bytes_released = u64::MAX;
                accounting.total.payload_bytes_released = u64::MAX;
            });
            drop(lease);

            let record = session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(record.total.payload_bytes_acquired, 16);
            assert_eq!(record.total.payload_bytes_released, u64::MAX);
            assert_eq!(record.memory.live_payload_bytes_at_finish, 16);
            assert!(!record.reconciliation.memory_balanced);
            let blocker = record.blocker.as_ref().unwrap();
            assert_eq!(blocker.code, "counter_overflow");
            assert_eq!(blocker.counter, Some("payload_bytes_released"));
            assert_overflow_reconciles(&record);
        });
    }

    #[test]
    fn payload_total_only_release_overflow_does_not_commit_phase_or_live_state() {
        in_owner_pool(|| {
            let context = VisitAccountingContext::new().unwrap();
            let session = begin_session(&context, "payload-total-release-overflow");
            let lease = VisitAccount::On(session.token())
                .request_payload::<u8>(16, VisitPayloadClass::Persistent)
                .unwrap()
                .unwrap()
                .activate(16)
                .unwrap();
            VISIT_ACCOUNTING_ACTIVE.with(|slot| {
                let mut slot = slot.borrow_mut();
                let accounting = slot.as_mut().unwrap();
                accounting.total.payload_bytes_released = u64::MAX;
                accounting.phases[VisitAccountingPhaseV1::RootExtraction.index()]
                    .payload_bytes_released = u64::MAX;
            });
            drop(lease);

            let record = session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(record.total.payload_bytes_acquired, 16);
            assert_eq!(record.total.payload_bytes_released, u64::MAX);
            assert_eq!(
                phase_work(&record, VisitAccountingPhaseV1::Validation).payload_bytes_released,
                0
            );
            assert_eq!(record.memory.live_payload_bytes_at_finish, 16);
            assert!(!record.reconciliation.memory_balanced);
            let blocker = record.blocker.as_ref().unwrap();
            assert_eq!(blocker.code, "counter_overflow");
            assert_eq!(blocker.counter, Some("payload_bytes_released"));
            assert_overflow_reconciles(&record);
        });
    }

    #[test]
    fn payload_zero_capacity_and_zst_are_uncharged() {
        in_owner_pool(|| {
            let context = VisitAccountingContext::new().unwrap();
            let session = begin_session(&context, "payload-zero-zst");
            let account = VisitAccount::On(session.token());
            assert!(account
                .request_payload::<u64>(0, VisitPayloadClass::Persistent)
                .unwrap()
                .is_none());
            assert!(account
                .request_payload::<()>(usize::MAX, VisitPayloadClass::Scratch)
                .unwrap()
                .is_none());

            let record = session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(record.total.allocation_requests, 0);
            assert_eq!(record.total.payload_bytes_requested, 0);
            assert_eq!(record.total.payload_bytes_acquired, 0);
            assert_eq!(record.total.payload_bytes_released, 0);
            assert_eq!(record.memory.peak_live_payload_bytes, 0);
            assert_eq!(record.memory.peak_scratch_payload_bytes, 0);
            assert_reconciles(&record);
        });
    }

    #[test]
    fn caught_unwind_drops_payload_lease_and_balances() {
        in_owner_pool(|| {
            let context = VisitAccountingContext::new().unwrap();
            let session = begin_session(&context, "payload-caught-unwind");
            let token = session.token();
            let unwind = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                let _lease = VisitAccount::On(token)
                    .request_payload::<u8>(16, VisitPayloadClass::Scratch)
                    .unwrap()
                    .unwrap()
                    .activate(16)
                    .unwrap();
                panic!("synthetic caught unwind");
            }));
            assert!(unwind.is_err());

            let record = session.finish(VisitDispositionV1::Incomplete);
            assert_eq!(record.total.payload_bytes_requested, 16);
            assert_eq!(record.total.payload_bytes_acquired, 16);
            assert_eq!(record.total.payload_bytes_released, 16);
            assert_reconciles(&record);
        });
    }

    #[test]
    fn unsupported_configuration_and_invalid_binding_retain_ledgers() {
        let outside = solve_visit_accounted_v1(
            &[],
            0,
            ACCOUNTED_TEST_P,
            &F4Options::new(Ordering::Grevlex, 4),
            &[],
            request("outside-pool"),
            |_| false,
        )
        .unwrap_err();
        assert_eq!(
            outside.accounting.solver_disposition,
            VisitDispositionV1::Unsupported
        );
        assert_eq!(
            outside.accounting.blocker.as_ref().unwrap().code,
            "unsupported_configuration"
        );
        assert_reconciles_rejected(&outside.accounting);

        let invalid = in_owner_pool(|| {
            let mut bad = request("bad-binding");
            bad.binding.case_sha256 = "not-a-digest".into();
            solve_visit_accounted_v1(
                &[],
                0,
                ACCOUNTED_TEST_P,
                &F4Options::new(Ordering::Grevlex, 4),
                &[],
                bad,
                |_| false,
            )
            .unwrap_err()
        });
        assert_eq!(
            invalid.accounting.solver_disposition,
            VisitDispositionV1::InvalidInput
        );
        assert_eq!(
            invalid.accounting.blocker.as_ref().unwrap().code,
            "invalid_binding"
        );
        assert_reconciles_rejected(&invalid.accounting);

        let observed = in_owner_pool(|| {
            let (sender, _receiver) = std::sync::mpsc::channel();
            observe_progress(sender, || {
                solve_visit_accounted_v1(
                    &[],
                    0,
                    ACCOUNTED_TEST_P,
                    &F4Options::new(Ordering::Grevlex, 4),
                    &[],
                    request("progress-observer"),
                    |_| false,
                )
                .unwrap_err()
            })
        });
        assert_eq!(
            observed.accounting.solver_disposition,
            VisitDispositionV1::Unsupported
        );
        assert!(observed.message.contains("progress observation"));
        assert_reconciles_rejected(&observed.accounting);
    }

    #[test]
    fn checked_overflow_and_reconciliation_faults_fail_closed() {
        let opts = F4Options::new(Ordering::Grevlex, 4);
        let mut overflow = VisitAccountingBuilder::new(request("overflow"), &opts, false);
        overflow.total.callback_deliveries = u64::MAX;
        overflow.phases[VisitAccountingPhaseV1::Validation.index()].callback_deliveries = u64::MAX;
        overflow.charge(VisitAccountingCounter::CallbackDeliveries, 1);
        overflow.operation_tracking_complete = true;
        overflow.memory_tracking_complete = true;
        overflow.work_ownership_complete = true;
        let overflow = overflow.seal(VisitDispositionV1::CompleteEmpty);
        assert_eq!(overflow.blocker.as_ref().unwrap().code, "counter_overflow");
        assert!(!overflow.accounting_complete);
        assert!(!overflow.reconciliation.checked_arithmetic);

        let mut mismatch = VisitAccountingBuilder::new(request("mismatch"), &opts, false);
        mismatch.phases[VisitAccountingPhaseV1::Validation.index()].traversal_nodes = 1;
        mismatch.operation_tracking_complete = true;
        mismatch.memory_tracking_complete = true;
        mismatch.work_ownership_complete = true;
        let mismatch = mismatch.seal(VisitDispositionV1::CompleteEmpty);
        assert_eq!(
            mismatch.blocker.as_ref().unwrap().code,
            "reconciliation_mismatch"
        );
        assert!(!mismatch.accounting_complete);
        assert!(!mismatch.reconciliation.phase_sum_equals_total);

        let mut ownership = VisitAccountingBuilder::new(request("ownership"), &opts, false);
        ownership.operation_tracking_complete = true;
        ownership.memory_tracking_complete = true;
        let ownership = ownership.seal(VisitDispositionV1::CompleteEmpty);
        assert_eq!(
            ownership.blocker.as_ref().unwrap().code,
            "work_ownership_gap"
        );
        assert!(!ownership.accounting_complete);
        assert!(!ownership.reconciliation.work_ownership_complete);
    }

    #[test]
    fn concurrent_owned_workers_do_not_cross_contaminate() {
        let handles: Vec<_> = [3usize, 7]
            .into_iter()
            .map(|callbacks| {
                std::thread::spawn(move || {
                    in_owner_pool(|| {
                        let domains = [Some((0..callbacks as u64).collect())];
                        let report = solve_visit_accounted_v1(
                            &[],
                            1,
                            ACCOUNTED_TEST_P,
                            &F4Options::new(Ordering::Grevlex, 2),
                            &domains,
                            request(&format!("concurrent-{callbacks}")),
                            |_| false,
                        )
                        .unwrap();
                        let record = report.accounting_v1.unwrap();
                        (callbacks, record)
                    })
                })
            })
            .collect();
        for handle in handles {
            let (callbacks, record) = handle.join().unwrap();
            assert_eq!(record.total.callback_deliveries, callbacks as u64);
            assert_eq!(record.total.branch_deliveries, callbacks as u64);
            assert_eq!(record.total.traversal_nodes, callbacks as u64 + 1);
            assert!(record.binding.attempt_id.ends_with(&callbacks.to_string()));
            assert_reconciles(&record);
        }
    }

    #[test]
    fn callback_body_is_outside_the_solver_owned_meter() {
        let report = in_owner_pool(|| {
            solve_visit_accounted_v1(
                &[],
                0,
                ACCOUNTED_TEST_P,
                &F4Options::new(Ordering::Grevlex, 4),
                &[],
                request("callback-boundary"),
                |_| {
                    assert_eq!(mulmod(3, 5, 7), 1);
                    let _ = normalise_owned(vec![(vec![], 3), (vec![], 4)], 7, Ordering::Grevlex);
                    let nested_input = vec![vec![(vec![1], 1), (vec![0], 6)]];
                    let mut nested = Vec::new();
                    solve_visit(
                        &nested_input,
                        1,
                        7,
                        &F4Options::new(Ordering::Grevlex, 2),
                        &[None],
                        |solution| {
                            nested.push(solution.to_vec());
                            false
                        },
                    )
                    .unwrap();
                    assert_eq!(nested, vec![vec![1]]);

                    let nested_accounted = solve_visit_accounted_v1(
                        &[],
                        0,
                        ACCOUNTED_TEST_P,
                        &F4Options::new(Ordering::Grevlex, 2),
                        &[],
                        request("callback-nested-accounted"),
                        |_| panic!("rejected nested accounted call reached callback"),
                    )
                    .unwrap_err();
                    assert_eq!(
                        nested_accounted.accounting.solver_disposition,
                        VisitDispositionV1::Unsupported
                    );
                    assert_eq!(
                        nested_accounted.accounting.blocker.as_ref().unwrap().code,
                        "nested_accounted_call"
                    );
                    assert_reconciles_rejected(&nested_accounted.accounting);

                    let packed_input = vec![vec![(vec![2], 1)], vec![(vec![2], 1), (vec![0], 1)]];
                    let packed_report = solve_visit(
                        &packed_input,
                        1,
                        7,
                        &F4Options::new(Ordering::Grevlex, 4),
                        &[None],
                        |_| panic!("inconsistent nested packed solve reached callback"),
                    )
                    .unwrap();
                    assert!(packed_report.complete);
                    assert_eq!(packed_report.solutions_visited, 0);
                    false
                },
            )
            .unwrap()
        });
        let record = accounting(&report);
        assert_eq!(record.total.callback_deliveries, 1);
        assert_eq!(record.total.field_multiplications, 0);
        assert_eq!(record.total.field_additions, 0);
        assert_reconciles(record);
    }

    #[test]
    fn trace_sink_body_is_outside_the_solver_owned_meter() {
        let report = in_owner_pool(|| {
            solve_visit_traced_accounted_v1(
                &[],
                0,
                ACCOUNTED_TEST_P,
                &F4Options::new(Ordering::Grevlex, 4),
                &[],
                request("trace-boundary"),
                |_| false,
                |_| {
                    assert_eq!(mulmod(3, 5, 7), 1);
                    Ok(())
                },
            )
            .unwrap()
        });
        let record = accounting(&report);
        assert_eq!(record.total.trace_deliveries, 2);
        assert_eq!(record.total.callback_deliveries, 1);
        assert_eq!(record.total.field_multiplications, 0);
        assert_reconciles(record);
    }

    #[test]
    fn accounted_real_f4_preserves_plain_solution_sequence() {
        let input = vec![vec![(vec![2], 1), (vec![0], ACCOUNTED_TEST_P - 1)]];
        let opts = F4Options::new(Ordering::Grevlex, 4);
        let mut plain = Vec::new();
        solve_visit(&input, 1, ACCOUNTED_TEST_P, &opts, &[None], |solution| {
            plain.push(solution.to_vec());
            false
        })
        .unwrap();
        let (accounted, record) = in_owner_pool(|| {
            let mut solutions = Vec::new();
            let report = solve_visit_accounted_v1(
                &input,
                1,
                ACCOUNTED_TEST_P,
                &opts,
                &[None],
                request("real-f4-parity"),
                |solution| {
                    solutions.push(solution.to_vec());
                    false
                },
            )
            .unwrap();
            (solutions, report.accounting_v1.unwrap())
        });
        assert_eq!(plain, vec![vec![1], vec![ACCOUNTED_TEST_P - 1]]);
        assert_eq!(accounted, plain);
        assert!(record.total.traversal_nodes > 0);
        assert!(record.total.field_multiplications > 0);
        assert_unrestricted_root_payload_chain(&record);
        assert_eq!(
            record.arm.legacy_bitops_enabled,
            super::super::jv_bitops::enabled()
        );
        assert_reconciles(&record);
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Verdict {
    Inconsistent,
    Solutions(Vec<Vec<u64>>),
    /// The degree bound (or the deadline) was reached before the system
    /// resolved.
    Undetermined,
}

#[derive(Clone, Debug)]
pub struct SolveReport {
    pub verdict: Verdict,
    /// Solving degree of the top-level run.
    pub solving_degree: u32,
    pub degree_reached: u32,
    pub max_rows: usize,
    pub max_cols: usize,
    pub f4_runs: usize,
    pub ms: f64,
    /// Wall nanoseconds from entry to return of the substitution recursion.
    pub recursion_total_ns: u64,
    /// Wall nanoseconds inside all `f4` calls in the substitution tree.
    pub f4_ns: u64,
    /// Wall nanoseconds selecting a variable and its roots from each basis.
    pub root_selection_ns: u64,
    /// Wall nanoseconds specializing and normalizing each recursive system.
    pub specialization_ns: u64,
    /// Recursion wall nanoseconds outside the three measured spans: traversal,
    /// candidate assembly, checks, and dispatch overhead.
    pub recursion_traversal_ns: u64,
    /// Wall nanoseconds in the final check against the original input.
    pub final_filter_ns: u64,
    pub timed_out: bool,
    /// `F_p` multiplications spent in row reduction, summed over the F4
    /// runs of the substitution tree. This excludes root extraction, whose
    /// elapsed time is included in `root_selection_ns`.
    pub field_ops: u64,
    /// Block-reduced steps of the top-level run.
    pub blocked_steps: usize,
    /// Candidate points the substitution tree produced that do not satisfy
    /// the input, and were dropped.  A truncated run (pairs above the
    /// degree bound, or a staircase stop) returns a basis of a sub-ideal,
    /// whose variety can be strictly larger than the input's; the final
    /// evaluation against the input keeps the verdict exact.  Non-zero only
    /// when some run of the tree was truncated.
    pub candidates_rejected: usize,
}

/// Seed of the Cantor–Zassenhaus split stream shared with the unrestricted
/// univariate path of the visitor.  The split stream changes only the work,
/// never the root set.
const VISIT_ROOT_SEED: u64 = 0x4634_524f_4f54;

/// Value → position of a finite domain (the visitor validates that its
/// values are distinct and below `p`).  Built once per traversal and
/// variable, then shared by every node.
pub(crate) fn domain_position_index(domain: &[u64]) -> FxMap<u64, usize> {
    let mut index = FxMap::default();
    index.reserve(domain.len());
    for (position, &x) in domain.iter().enumerate() {
        index.insert(x, position);
    }
    index
}

/// The shared rational-root kernel with its field operations owned by this
/// visitor call. `Ok(None)` is only a deadline; an observer refusal is the
/// distinct `F4Stop::Accounting` error. The returned multiplication count is
/// the successfully admitted diagnostic prefix, including an interrupted run.
fn roots_fp_routed<'a>(
    coefficients: &[u64],
    p: u64,
    seed: u64,
    deadline: Option<Instant>,
    result_class: VisitPayloadClass,
    account: VisitHelperAccount<'a>,
) -> (Result<Option<VisitRootValues<'a>>, F4Stop>, u64) {
    let meter = ScalarMeter::from(account);
    if let Err(stop) = meter.control() {
        return (Err(stop), 0);
    }
    // Preserve the kernel's expired-at-entry behavior: an already-expired
    // call performs neither arithmetic nor result allocation.
    if deadline.is_some_and(|deadline| Instant::now() >= deadline) {
        return (Ok(None), 0);
    }
    let mut multiplications = 0u64;
    let mut observe = |operation| {
        use super::glv_invariant_base::RootFieldOperation;

        match operation {
            RootFieldOperation::Multiplication => {
                meter.admit_field_work(1, 0, 0)?;
                multiplications = meter.checked_add(
                    multiplications,
                    1,
                    "field_multiplications",
                    "root multiplication diagnostic overflowed",
                )?;
            }
            RootFieldOperation::Addition => meter.admit_field_work(0, 1, 0)?,
            RootFieldOperation::Inversion => meter.admit_field_work(0, 0, 1)?,
        }
        Ok(())
    };
    let result = match account {
        VisitHelperAccount::LegacyTls => super::glv_invariant_base::poly_roots_fp_observed_until(
            coefficients,
            p,
            seed,
            deadline,
            &mut observe,
        )
        .map(|roots| roots.map(VisitRootValues::Plain)),
        VisitHelperAccount::Owned(token) => {
            let root_bound = coefficients
                .iter()
                .rposition(|coefficient| *coefficient != 0)
                .unwrap_or(0)
                .min(usize::try_from(p).unwrap_or(usize::MAX));
            let mut output =
                match VisitTrackedVec::try_with_capacity(token, root_bound, result_class) {
                    Ok(output) => output,
                    Err(_) => return (Err(F4Stop::Accounting), multiplications),
                };
            match super::glv_invariant_base::poly_roots_fp_observed_into_until(
                coefficients,
                p,
                seed,
                deadline,
                &mut output,
                &mut observe,
            ) {
                Ok(Some(())) => Ok(Some(VisitRootValues::Tracked(output))),
                Ok(None) => Ok(None),
                Err(stop) => Err(stop),
            }
        }
    };
    (result, multiplications)
}

fn add_root_multiplication_diagnostic(
    total: &mut u64,
    delta: u64,
    detail: &'static str,
    account: VisitHelperAccount<'_>,
) -> Result<(), F4Stop> {
    *total =
        ScalarMeter::from(account).checked_add(*total, delta, "field_multiplications", detail)?;
    Ok(())
}

/// The roots in a finite domain of the univariate `coefficients` (low to
/// high), in domain order: the counted `F_p`-root finder
/// ([`super::glv_invariant_base::poly_roots_fp_counted_until`]), then the
/// domain index.  Exact because the domain lies in `F_p`; `None` only when
/// the deadline expires.  Multiplications are added to `muls`.
#[cfg(test)]
pub(crate) fn domain_roots_frobenius(
    coefficients: &[u64],
    index: &FxMap<u64, usize>,
    p: u64,
    muls: &mut u64,
    deadline: Option<Instant>,
) -> Option<Vec<u64>> {
    let rational = super::glv_invariant_base::poly_roots_fp_counted_until(
        coefficients,
        p,
        VISIT_ROOT_SEED,
        muls,
        deadline,
    )?;
    let mut hits: Vec<(usize, u64)> = rational
        .into_iter()
        .filter_map(|r| index.get(&r).map(|&position| (position, r)))
        .collect();
    hits.sort_unstable_by_key(|&(position, _)| position);
    Some(hits.into_iter().map(|(_, r)| r).collect())
}

/// The domain scan exactly as the visitor runs it (the control), with its
/// multiplications counted: `terms` are `(exponent, coefficient)`.
#[cfg(test)]
pub(crate) fn domain_roots_scan(
    terms: &[(u32, u64)],
    domain: &[u64],
    p: u64,
    muls: &mut u64,
) -> Vec<u64> {
    let exponents: Vec<u32> = terms.iter().map(|&(e, _)| e).collect();
    *muls += domain_scan_cost(&exponents, domain.len());
    domain
        .iter()
        .copied()
        .filter(|&x| {
            terms.iter().fold(0, |v, &(e, c)| {
                (v + mulmod(c, powmod(x, u64::from(e), p), p)) % p
            }) == 0
        })
        .collect()
}

// ── Batched sibling extraction (`F4Options::sibling_batch`) ────────────────
//
// A sparse polynomial over the child's local variables, as the visitor's
// `specialise` produces it (exponent vector, coefficient), without the
// normalisation the F4 path needs.
pub(crate) type SparsePoly = Vec<(Vec<u32>, u64)>;

/// The generators of a branching node rewritten once for all its children:
/// for each generator, its terms grouped by the exponent vector with the
/// branch variable removed, each group's coefficient a univariate in the
/// branch variable (low to high).  Specialising at `x = v` is one Horner
/// evaluation per group.
pub(crate) type SiblingFamily = Vec<Vec<(Vec<u32>, Vec<u64>)>>;

pub(crate) fn sibling_family(generators: &[Poly], var: usize) -> SiblingFamily {
    generators
        .iter()
        .map(|g| {
            let mut groups: std::collections::BTreeMap<Vec<u32>, Vec<u64>> =
                std::collections::BTreeMap::new();
            for (e, c) in g {
                let mut rest = e.clone();
                let k = rest.remove(var) as usize;
                let coeffs = groups.entry(rest).or_default();
                if coeffs.len() <= k {
                    coeffs.resize(k + 1, 0);
                }
                coeffs[k] = *c;
            }
            groups.into_iter().collect()
        })
        .collect()
}

/// The children's system at `x = v`: Horner on every coefficient group,
/// zero terms and zero polynomials dropped.
pub(crate) fn specialise_family(
    family: &SiblingFamily,
    v: u64,
    p: u64,
    muls: &mut u64,
) -> Vec<SparsePoly> {
    family
        .iter()
        .filter_map(|groups| {
            let terms: SparsePoly = groups
                .iter()
                .filter_map(|(e, coeffs)| {
                    let mut acc = 0u64;
                    for &c in coeffs.iter().rev() {
                        acc = (mulmod(acc, v, p) + c) % p;
                    }
                    *muls += coeffs.len().saturating_sub(1) as u64;
                    (acc != 0).then(|| (e.clone(), acc))
                })
                .collect();
            (!terms.is_empty()).then_some(terms)
        })
        .collect()
}

/// Substitute local variable `z = r` in every polynomial and drop it from
/// the exponent vectors; equal monomials are merged and zero polynomials
/// dropped.
pub(crate) fn substitute_var(
    polys: &[SparsePoly],
    z: usize,
    r: u64,
    p: u64,
    muls: &mut u64,
) -> Vec<SparsePoly> {
    polys
        .iter()
        .filter_map(|g| {
            let mut merged: std::collections::BTreeMap<Vec<u32>, u64> =
                std::collections::BTreeMap::new();
            for (e, c) in g {
                let mut rest = e.clone();
                let k = u64::from(rest.remove(z));
                let t = if k == 0 {
                    *c
                } else {
                    *muls += powmod_muls(k) + 1;
                    mulmod(*c, powmod(r, k, p), p)
                };
                let slot = merged.entry(rest).or_insert(0);
                *slot = (*slot + t) % p;
            }
            let out: SparsePoly = merged.into_iter().filter(|(_, c)| *c != 0).collect();
            (!out.is_empty()).then_some(out)
        })
        .collect()
}

fn dense_trim(mut v: Vec<u64>) -> Vec<u64> {
    while v.last() == Some(&0) {
        v.pop();
    }
    v
}

/// `a mod b` for dense polynomials (low to high), `b` trimmed and nonzero.
fn dense_rem(a: &[u64], b: &[u64], p: u64, muls: &mut u64) -> Vec<u64> {
    let mut r = dense_trim(a.to_vec());
    let inv = inv_mod_u64(*b.last().expect("nonzero divisor"), p);
    while r.len() >= b.len() {
        let lead = mulmod(*r.last().expect("nonempty"), inv, p);
        let shift = r.len() - b.len();
        for (i, &bi) in b.iter().enumerate() {
            r[shift + i] = (r[shift + i] + p - mulmod(lead, bi, p)) % p;
        }
        *muls += b.len() as u64 + 1;
        r = dense_trim(r);
    }
    r
}

/// Monic gcd of two dense polynomials (either may be zero).
pub(crate) fn dense_gcd(a: &[u64], b: &[u64], p: u64, muls: &mut u64) -> Vec<u64> {
    let (mut x, mut y) = (dense_trim(a.to_vec()), dense_trim(b.to_vec()));
    while !y.is_empty() {
        let r = dense_rem(&x, &y, p, muls);
        x = y;
        y = r;
    }
    if let Some(&lead) = x.last() {
        let inv = inv_mod_u64(lead, p);
        *muls += x.len() as u64;
        for c in &mut x {
            *c = mulmod(*c, inv, p);
        }
    }
    x
}

/// Square root modulo an odd prime (Tonelli–Shanks), multiplications
/// counted; `None` for a non-residue.
pub(crate) fn sqrt_mod_counted(n: u64, p: u64, muls: &mut u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    let pw = |a: u64, e: u64, muls: &mut u64| {
        *muls += powmod_muls(e);
        powmod(a, e, p)
    };
    if p % 4 == 3 {
        let root = pw(n, (p + 1) / 4, muls);
        *muls += 1;
        return (mulmod(root, root, p) == n).then_some(root);
    }
    if pw(n, (p - 1) / 2, muls) != 1 {
        return None;
    }
    let (mut q, mut s) = (p - 1, 0u32);
    while q % 2 == 0 {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while pw(z, (p - 1) / 2, muls) != p - 1 {
        z += 1;
    }
    let (mut m, mut c, mut t, mut r) = (
        s,
        pw(z, q, muls),
        pw(n, q, muls),
        pw(n, q.div_ceil(2), muls),
    );
    while t != 1 {
        let (mut i, mut tt) = (0u32, t);
        while tt != 1 {
            tt = mulmod(tt, tt, p);
            *muls += 1;
            i += 1;
            if i == m {
                return None;
            }
        }
        let mut b = c;
        for _ in 0..(m - i - 1) {
            b = mulmod(b, b, p);
            *muls += 1;
        }
        m = i;
        c = mulmod(b, b, p);
        t = mulmod(t, c, p);
        r = mulmod(r, b, p);
        *muls += 3;
    }
    Some(r)
}

/// All `F_p`-roots of the dense polynomial `h` (low to high, trimmed,
/// degree at least one), ascending: closed form for degree one and, at an
/// odd prime, two; the counted Frobenius root finder otherwise.  `None`
/// only when the deadline expires.
pub(crate) fn dense_roots_fp(
    h: &[u64],
    p: u64,
    muls: &mut u64,
    deadline: Option<Instant>,
) -> Option<Vec<u64>> {
    if deadline.is_some_and(|d| Instant::now() >= d) {
        return None;
    }
    let mut roots = match h.len() {
        0 | 1 => Vec::new(),
        2 => {
            *muls += 1;
            vec![mulmod((p - h[0]) % p, inv_mod_u64(h[1], p), p)]
        }
        3 if p % 2 == 1 => {
            let (c0, c1, c2) = (h[0], h[1], h[2]);
            let disc = (mulmod(c1, c1, p) + p - mulmod(4 % p, mulmod(c2, c0, p), p)) % p;
            *muls += 3;
            match sqrt_mod_counted(disc, p, muls) {
                None => Vec::new(),
                Some(s) => {
                    *muls += 2;
                    let inv2a = inv_mod_u64(mulmod(2, c2, p), p);
                    let neg_b = (p - c1) % p;
                    let r1 = mulmod((neg_b + s) % p, inv2a, p);
                    if s == 0 {
                        vec![r1]
                    } else {
                        *muls += 1;
                        let r2 = mulmod((neg_b + p - s) % p, inv2a, p);
                        vec![r1, r2]
                    }
                }
            }
        }
        _ => super::glv_invariant_base::poly_roots_fp_counted_until(
            h,
            p,
            VISIT_ROOT_SEED,
            muls,
            deadline,
        )?,
    };
    roots.sort_unstable();
    roots.dedup();
    if deadline.is_some_and(|d| Instant::now() >= d) {
        None
    } else {
        Some(roots)
    }
}

/// All roots of a sparse univariate polynomial over the prime field, in
/// ascending order. A cancelled extraction is distinct from an empty root set.
/// The automatic policy uses closed forms through degree two and the visitor's
/// existing scan/Frobenius cost estimate for higher degrees.
fn roots_univariate(
    coeffs: &[(u32, u64)],
    p: u64,
    mode: DomainRootMode,
    deadline: Option<Instant>,
) -> Option<Vec<u64>> {
    let expired = || deadline.is_some_and(|d| Instant::now() >= d);
    if expired() {
        return None;
    }
    let exponents: Vec<u32> = coeffs
        .iter()
        .filter(|(_, c)| !c.is_multiple_of(p))
        .map(|&(k, _)| k)
        .collect();
    let degree = exponents.iter().copied().max().unwrap_or(0);
    let scan = mode == DomainRootMode::Scan
        || p == 2
        || (mode == DomainRootMode::Auto
            && degree > 2
            && domain_scan_cost(&exponents, p as usize) <= domain_frobenius_cost(degree, p));
    if scan {
        return roots_univariate_exhaustive_until(coeffs, p, deadline);
    }
    let mut dense = vec![0; degree as usize + 1];
    for &(k, c) in coeffs {
        // Ignore zero terms before indexing, including a trailing term whose
        // exponent exceeds the actual degree. Merge duplicate exponents.
        if !c.is_multiple_of(p) {
            dense[k as usize] =
                ((u128::from(dense[k as usize]) + u128::from(c % p)) % u128::from(p)) as u64;
        }
    }
    let dense = dense_trim(dense);
    if dense.is_empty() {
        return roots_univariate_exhaustive_until(coeffs, p, deadline);
    }
    let mut muls = 0;
    let roots = dense_roots_fp(&dense, p, &mut muls, deadline)?;
    if expired() {
        None
    } else {
        Some(roots)
    }
}

/// Original sparse evaluation control, with cooperative cancellation. Keep
/// the arithmetic and root order so historical small-field runs can replay.
fn roots_univariate_exhaustive_until(
    coeffs: &[(u32, u64)],
    p: u64,
    deadline: Option<Instant>,
) -> Option<Vec<u64>> {
    let mut roots = Vec::new();
    for x in 0..p {
        if x % 256 == 0 && deadline.is_some_and(|d| Instant::now() >= d) {
            return None;
        }
        let mut value = 0u64;
        for &(k, c) in coeffs {
            value = (value + mulmod(c, powmod(x, u64::from(k), p), p)) % p;
        }
        if value == 0 {
            roots.push(x);
        }
    }
    if deadline.is_some_and(|d| Instant::now() >= d) {
        None
    } else {
        Some(roots)
    }
}

#[cfg(test)]
fn roots_univariate_exhaustive(coeffs: &[(u32, u64)], p: u64) -> Vec<u64> {
    roots_univariate_exhaustive_until(coeffs, p, None).unwrap()
}

/// A forced assignment from a pure nonconstant linear univariate equation.
/// Combine coefficients so duplicate or zero terms cannot invent a pivot.
fn linear_assignment(g: &Poly, p: u64) -> Option<(usize, u64)> {
    let mut variable = None;
    let (mut a, mut b) = (0u64, 0u64);
    for (powers, coefficient) in g {
        let coefficient = coefficient % p;
        if coefficient == 0 {
            continue;
        }
        let mut support = powers.iter().enumerate().filter(|(_, power)| **power != 0);
        match support.next() {
            None => b = ((b as u128 + coefficient as u128) % p as u128) as u64,
            Some((i, 1)) if support.next().is_none() => {
                if variable.is_some_and(|previous| previous != i) {
                    return None;
                }
                variable = Some(i);
                a = ((a as u128 + coefficient as u128) % p as u128) as u64;
            }
            _ => return None,
        }
    }
    (a != 0).then(|| (variable.unwrap(), mulmod((p - b) % p, inv_mod_u64(a, p), p)))
}

fn powmod(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64;
    a %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = mulmod(r, a, p);
        }
        a = mulmod(a, a, p);
        e >>= 1;
    }
    r
}

/// Substitute `x_i = a` and drop variable `i`.
fn specialise(f: &Poly, i: usize, a: u64, p: u64) -> Vec<(Vec<u32>, u64)> {
    f.iter()
        .map(|(e, c)| {
            let mut e2 = e.clone();
            let k = e2.remove(i);
            (e2, mulmod(*c, powmod(a, k as u64, p), p))
        })
        .collect()
}

/// Token-routed counterpart of [`specialise`] for the admitted visitor.
/// Each term's complete multiplication bundle is admitted before its first
/// field operation; owned arithmetic then stays below the TLS hooks.
fn specialise_routed(
    f: &Poly,
    i: usize,
    a: u64,
    p: u64,
    account: VisitHelperAccount<'_>,
) -> Result<Poly, F4Stop> {
    let meter = ScalarMeter::from(account);
    meter.control()?;
    if matches!(account, VisitHelperAccount::LegacyTls) {
        return Ok(specialise(f, i, a, p));
    }
    let fp = Barrett::new(p);
    let mut specialized = Vec::with_capacity(f.len());
    for (exponents, coefficient) in f {
        let exponent = u64::from(exponents[i]);
        let multiplications = meter.checked_add(
            powmod_muls(exponent),
            1,
            "field_multiplications",
            "specialization term multiplication count overflowed",
        )?;
        meter.admit_field_work(multiplications, 0, 0)?;
        let mut remaining = exponents.clone();
        remaining.remove(i);
        let power = powmod_barrett_raw(a, exponent, fp);
        specialized.push((
            remaining,
            barrett_mul_raw(fp.reduce(*coefficient), power, fp),
        ));
    }
    Ok(specialized)
}

/// Evaluate one univariate at one finite-domain point. Unlike general
/// [`eval`], the visitor's scan multiplies every coefficient by `x^e`, even
/// for `e = 0`; this helper preserves that exact operation sequence.
fn eval_univariate_routed(
    f: &Poly,
    variable: usize,
    x: u64,
    p: u64,
    account: VisitHelperAccount<'_>,
) -> Result<(u64, u64), F4Stop> {
    let meter = ScalarMeter::from(account);
    meter.control()?;
    let mut multiplications = 0u64;
    for (exponents, _) in f {
        let term = meter.checked_add(
            powmod_muls(u64::from(exponents[variable])),
            1,
            "field_multiplications",
            "finite-domain root term multiplication count overflowed",
        )?;
        multiplications = meter.checked_add(
            multiplications,
            term,
            "field_multiplications",
            "finite-domain root evaluation multiplication count overflowed",
        )?;
    }
    let additions = meter.checked_count(
        f.len(),
        "field_additions",
        "finite-domain root evaluation term count does not fit u64",
    )?;
    meter.admit_field_work(multiplications, additions, 0)?;

    let fp = Barrett::new(p);
    let mut value = 0u64;
    for (exponents, coefficient) in f {
        let power = powmod_barrett_raw(x, u64::from(exponents[variable]), fp);
        let term = barrett_mul_raw(fp.reduce(*coefficient), power, fp);
        value = barrett_add_raw(value, term, fp);
    }
    Ok((value, multiplications))
}

/// Solve a zero-dimensional system over `F_p` by degree-bounded F4 and
/// substitution.  Solutions are full assignments `(x_0, …, x_{n−1})`.
pub fn solve(input: &[Poly], n_vars: usize, p: u64, opts: &F4Options) -> SolveReport {
    solve_with_root_mode(input, n_vars, p, opts, DomainRootMode::Auto)
}

/// Solve with an explicit univariate root policy. `Scan` retains the exhaustive
/// control, `Frobenius` forces algebraic extraction, and `Auto` is the normal
/// [`solve`] policy. This policy applies to the full field. Finite-domain
/// visitor extraction remains controlled by [`F4Options::domain_roots`].
pub fn solve_with_root_mode(
    input: &[Poly],
    n_vars: usize,
    p: u64,
    opts: &F4Options,
    root_mode: DomainRootMode,
) -> SolveReport {
    let linear_roots = std::env::var("F4_FP_LINEAR_ROOTS").is_ok_and(|v| v == "1");
    solve_with_linear_roots(input, n_vars, p, opts, linear_roots, root_mode)
}

fn solve_with_linear_roots(
    input: &[Poly],
    n_vars: usize,
    p: u64,
    opts: &F4Options,
    linear_roots: bool,
    root_mode: DomainRootMode,
) -> SolveReport {
    let t0 = Instant::now();
    let ops0 = field_ops_now();
    let mut runs = 0usize;
    let mut max_rows = 0;
    let mut max_cols = 0;
    let mut top: Option<(u32, u32)> = None;
    let mut timed_out = false;
    let mut blocked = 0usize;
    let mut f4_ns = 0u128;
    let mut root_selection_ns = 0u128;
    let mut specialization_ns = 0u128;
    let recursion_start = Instant::now();
    let verdict = solve_rec(
        input,
        n_vars,
        p,
        opts,
        linear_roots,
        root_mode,
        &mut runs,
        &mut max_rows,
        &mut max_cols,
        &mut top,
        &mut timed_out,
        &mut blocked,
        &mut f4_ns,
        &mut root_selection_ns,
        &mut specialization_ns,
    );
    let recursion_ns = recursion_start.elapsed().as_nanos();
    let measured_ns = f4_ns + root_selection_ns + specialization_ns;
    assert!(measured_ns <= recursion_ns, "F4 stage timers overlap");
    let (solving_degree, degree_reached) = top.unwrap_or((0, 0));
    // Every run of the substitution tree may be a truncation (pairs above
    // the degree bound dropped, or a staircase stop), and a truncated basis
    // generates a sub-ideal of the input: its variety is a superset of the
    // input's, never a subset, and the same holds for every specialised
    // basis further down.  The tree therefore returns a superset of the
    // solutions, and the input itself decides which candidates are real.
    // A refutation needs no check: `1` in a truncated basis is `1` in the
    // ideal.
    let mut candidates_rejected = 0usize;
    let filter_start = Instant::now();
    let verdict = match verdict {
        Verdict::Solutions(sols) => {
            let kept: Vec<Vec<u64>> = sols
                .into_iter()
                .filter(|s| {
                    let ok = input.iter().all(|f| eval(f, s, p) == 0);
                    if !ok {
                        candidates_rejected += 1;
                    }
                    ok
                })
                .collect();
            if kept.is_empty() {
                Verdict::Inconsistent
            } else {
                Verdict::Solutions(kept)
            }
        }
        other => other,
    };
    let final_filter_ns = filter_start.elapsed().as_nanos();
    SolveReport {
        verdict,
        solving_degree,
        degree_reached,
        max_rows,
        max_cols,
        f4_runs: runs,
        ms: t0.elapsed().as_secs_f64() * 1e3,
        recursion_total_ns: recursion_ns.min(u64::MAX as u128) as u64,
        f4_ns: f4_ns.min(u64::MAX as u128) as u64,
        root_selection_ns: root_selection_ns.min(u64::MAX as u128) as u64,
        specialization_ns: specialization_ns.min(u64::MAX as u128) as u64,
        recursion_traversal_ns: (recursion_ns - measured_ns).min(u64::MAX as u128) as u64,
        final_filter_ns: final_filter_ns.min(u64::MAX as u128) as u64,
        timed_out,
        field_ops: field_ops_now() - ops0,
        blocked_steps: blocked,
        candidates_rejected,
    }
}

#[allow(clippy::too_many_arguments)]
fn solve_rec(
    input: &[Poly],
    n_vars: usize,
    p: u64,
    opts: &F4Options,
    linear_roots: bool,
    root_mode: DomainRootMode,
    runs: &mut usize,
    max_rows: &mut usize,
    max_cols: &mut usize,
    top: &mut Option<(u32, u32)>,
    timed_out: &mut bool,
    blocked: &mut usize,
    f4_ns: &mut u128,
    root_selection_ns: &mut u128,
    specialization_ns: &mut u128,
) -> Verdict {
    if n_vars == 0 {
        // constants only: consistent iff all zero
        let bad = input.iter().any(|f| f.iter().any(|(_, c)| *c % p != 0));
        return if bad {
            Verdict::Inconsistent
        } else {
            Verdict::Solutions(vec![vec![]])
        };
    }
    let f4_start = Instant::now();
    let r = f4(input, n_vars, p, opts);
    *f4_ns += f4_start.elapsed().as_nanos();
    *runs += 1;
    *max_rows = (*max_rows).max(r.max_rows);
    *max_cols = (*max_cols).max(r.max_cols);
    if top.is_none() {
        *top = Some((r.solving_degree, r.degree_reached));
        *blocked = r.blocked_steps;
    }
    if r.timed_out {
        *timed_out = true;
        return Verdict::Undetermined;
    }
    if r.resource_limit.is_some() {
        return Verdict::Undetermined;
    }
    if r.inconsistent {
        return Verdict::Inconsistent;
    }
    // a univariate element?  prefer the variable with the fewest roots
    // A forced linear value is valid even for a truncated basis: every
    // basis polynomial lies in the input ideal. Other constraints are
    // still checked by recursion and by solve's final exact input filter.
    let root_selection_start = Instant::now();
    let mut best = if linear_roots {
        r.basis
            .iter()
            .find_map(|g| linear_assignment(g, p))
            .map(|(i, x)| (i, vec![x]))
    } else {
        None
    };
    if best.is_none() {
        for g in &r.basis {
            let vars: HashSet<usize> = g
                .iter()
                .flat_map(|(e, _)| e.iter().enumerate().filter(|(_, &k)| k > 0).map(|(i, _)| i))
                .collect();
            if vars.len() == 1 {
                let i = *vars.iter().next().unwrap();
                let coeffs: Vec<(u32, u64)> = g.iter().map(|(e, c)| (e[i], *c)).collect();
                let Some(roots) = roots_univariate(&coeffs, p, root_mode, opts.deadline) else {
                    *root_selection_ns += root_selection_start.elapsed().as_nanos();
                    *timed_out = true;
                    return Verdict::Undetermined;
                };
                if best.as_ref().is_none_or(|(_, rs)| roots.len() < rs.len()) {
                    best = Some((i, roots));
                }
            }
        }
    }
    let (var, roots, field_values) = match best {
        Some((i, roots)) => (i, roots, 0..0),
        None => {
            // Without a univariate element every value of the first
            // variable is tried.  With a truncation (`pairs_above_bound`)
            // the basis is that of a sub-ideal, so this and the root
            // enumeration above return a superset of the solutions, which
            // `solve` filters against the input.
            // Iterate lazily so a large field cannot allocate p entries
            // before the recursion gets a chance to observe its deadline.
            (0, Vec::new(), 0..p)
        }
    };
    *root_selection_ns += root_selection_start.elapsed().as_nanos();
    let mut sols: Vec<Vec<u64>> = Vec::new();
    for a in roots.into_iter().chain(field_values) {
        if let Some(d) = opts.deadline {
            if Instant::now() > d {
                *timed_out = true;
                return Verdict::Undetermined;
            }
        }
        let specialization_start = Instant::now();
        let sub: Vec<Poly> = r
            .basis
            .iter()
            .map(|g| normalise_owned(specialise(g, var, a, p), p, opts.order))
            .filter(|g| !g.is_empty())
            .collect();
        *specialization_ns += specialization_start.elapsed().as_nanos();
        match solve_rec(
            &sub,
            n_vars - 1,
            p,
            opts,
            linear_roots,
            root_mode,
            runs,
            max_rows,
            max_cols,
            top,
            timed_out,
            blocked,
            f4_ns,
            root_selection_ns,
            specialization_ns,
        ) {
            Verdict::Inconsistent => {}
            Verdict::Undetermined => return Verdict::Undetermined,
            Verdict::Solutions(ss) => {
                for mut s in ss {
                    s.insert(var, a);
                    sols.push(s);
                }
            }
        }
    }
    if sols.is_empty() {
        Verdict::Inconsistent
    } else {
        Verdict::Solutions(sols)
    }
}

/// Evaluate a polynomial at a point.
pub fn eval(f: &Poly, x: &[u64], p: u64) -> u64 {
    let mut v = 0u64;
    for (e, c) in f {
        let mut t = *c;
        for (i, &k) in e.iter().enumerate() {
            if k > 0 {
                t = mulmod(t, powmod(x[i], k as u64, p), p);
            }
        }
        v = (v + t) % p;
        visit_account_charge(VisitAccountingCounter::FieldAdditions, 1);
    }
    v
}

/// Token-routed counterpart of [`eval`] for candidate verification. A term's
/// multiplications and its accumulator addition are admitted before any of
/// that term's field arithmetic or mutation.
fn eval_routed(
    f: &Poly,
    x: &[u64],
    p: u64,
    account: VisitHelperAccount<'_>,
) -> Result<u64, F4Stop> {
    let meter = ScalarMeter::from(account);
    meter.control()?;
    if matches!(account, VisitHelperAccount::LegacyTls) {
        return Ok(eval(f, x, p));
    }
    let fp = Barrett::new(p);
    let mut value = 0u64;
    for (exponents, coefficient) in f {
        let mut multiplications = 0u64;
        for &exponent in exponents {
            if exponent == 0 {
                continue;
            }
            let factor = meter.checked_add(
                powmod_muls(u64::from(exponent)),
                1,
                "field_multiplications",
                "candidate term factor multiplication count overflowed",
            )?;
            multiplications = meter.checked_add(
                multiplications,
                factor,
                "field_multiplications",
                "candidate term multiplication count overflowed",
            )?;
        }
        meter.admit_field_work(multiplications, 1, 0)?;
        let mut term = fp.reduce(*coefficient);
        for (index, &exponent) in exponents.iter().enumerate() {
            if exponent > 0 {
                let power = powmod_barrett_raw(x[index], u64::from(exponent), fp);
                term = barrett_mul_raw(term, power, fp);
            }
        }
        value = barrett_add_raw(value, term, fp);
    }
    Ok(value)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    fn roots_test_rng(state: &mut u64) -> u64 {
        *state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        *state >> 11
    }

    #[test]
    fn root_policies_match_every_small_cubic() {
        for p in [2u64, 3, 5, 7] {
            for encoded in 0..p.pow(4) {
                let mut digits = encoded;
                let coeffs: Vec<_> = (0..4)
                    .map(|k| {
                        let c = digits % p;
                        digits /= p;
                        (k, c)
                    })
                    .collect();
                let want = roots_univariate_exhaustive(&coeffs, p);
                for mode in [DomainRootMode::Auto, DomainRootMode::Frobenius] {
                    assert_eq!(
                        roots_univariate(&coeffs, p, mode, None),
                        Some(want.clone()),
                        "p={p} coeffs={coeffs:?} mode={mode:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn root_policies_match_13_bit_repeated_root_polynomials() {
        for p in [4099u64, 6151, 8191] {
            for degree in [1, 2, 4, 8, 16, 32, 64] {
                let mut dense = vec![1];
                let mut want = Vec::new();
                for k in 0..degree {
                    // Include zero and repeated roots without relying on
                    // the extraction implementation to construct the oracle.
                    let root = (k / 2 * 137) % p;
                    want.push(root);
                    let mut next = vec![0; dense.len() + 1];
                    for (i, &c) in dense.iter().enumerate() {
                        next[i] = (next[i] + p - mulmod(c, root, p)) % p;
                        next[i + 1] = (next[i + 1] + c) % p;
                    }
                    dense = next;
                }
                want.sort_unstable();
                want.dedup();
                let coeffs: Vec<_> = dense
                    .into_iter()
                    .enumerate()
                    .map(|(i, c)| (i as u32, c))
                    .collect();
                assert_eq!(roots_univariate_exhaustive(&coeffs, p), want);
                for mode in [DomainRootMode::Auto, DomainRootMode::Frobenius] {
                    assert_eq!(roots_univariate(&coeffs, p, mode, None), Some(want.clone()));
                }
            }
        }
    }

    #[test]
    fn root_policies_preserve_zero_terms_and_cancellation() {
        let cases = [
            vec![],
            vec![(0, 0)],
            vec![(1, 1), (1, 4)],
            vec![(1, 1), (0, 4), (u32::MAX, 0)],
            vec![(2, 6), (2, 4), (1, 1), (0, 4)],
        ];
        for mode in [
            DomainRootMode::Scan,
            DomainRootMode::Frobenius,
            DomainRootMode::Auto,
        ] {
            for coeffs in &cases {
                assert_eq!(
                    roots_univariate(coeffs, 5, mode, None),
                    Some(roots_univariate_exhaustive(coeffs, 5))
                );
                assert_eq!(
                    roots_univariate(coeffs, 5, mode, Some(Instant::now())),
                    None
                );
            }
            let mut opts = F4Options::new(Ordering::Grevlex, 4);
            opts.deadline = Some(Instant::now());
            let report =
                solve_with_root_mode(&[vec![(vec![2], 1), (vec![0], 4)]], 1, 5, &opts, mode);
            assert!(report.timed_out);
            assert!(matches!(report.verdict, Verdict::Undetermined));
        }
        assert_eq!(domain_frobenius_cost(u32::MAX, 8191), u64::MAX);
    }

    #[test]
    fn public_solver_root_modes_preserve_complete_solutions() {
        let p = 101;
        let input = vec![
            vec![(vec![4, 0], 1), (vec![0, 0], p - 1)],
            vec![(vec![0, 1], 1), (vec![1, 0], p - 1)],
        ];
        let want: Vec<_> = (0..p)
            .filter(|&x| input.iter().all(|g| eval(g, &[x, x], p) == 0))
            .map(|x| vec![x, x])
            .collect();
        let opts = F4Options::new(Ordering::Grevlex, 8);
        for mode in [
            DomainRootMode::Scan,
            DomainRootMode::Frobenius,
            DomainRootMode::Auto,
        ] {
            let report = solve_with_root_mode(&input, 2, p, &opts, mode);
            assert!(!report.timed_out);
            let Verdict::Solutions(mut got) = report.verdict else {
                panic!("{mode:?}: no roots");
            };
            got.sort();
            assert_eq!(got, want);
        }
        let Verdict::Solutions(mut got) = solve(&input, 2, p, &opts).verdict else {
            panic!("default: no roots");
        };
        got.sort();
        assert_eq!(got, want);
    }

    #[test]
    fn split_roots_match_the_exhaustive_scan() {
        let mut state = 7u64;
        for p in [3u64, 5, 7, 101, 10_007, 65_537] {
            for trial in 0..60 {
                let deg = 1 + (roots_test_rng(&mut state) % 12) as u32;
                let mut coeffs: Vec<(u32, u64)> = Vec::new();
                for k in 0..=deg {
                    if !roots_test_rng(&mut state).is_multiple_of(3) {
                        coeffs.push((k, roots_test_rng(&mut state) % p));
                    }
                }
                if trial % 4 == 0 {
                    // Force several roots, a repeated one and zero.
                    let mut f = vec![1u64];
                    for r in [0, 1 % p, 1 % p, (p - 2) % p, 5 % p] {
                        let mut g = vec![0u64; f.len() + 1];
                        for (i, &c) in f.iter().enumerate() {
                            g[i + 1] = (g[i + 1] + c) % p;
                            g[i] = (g[i] + p - mulmod(c, r, p)) % p;
                        }
                        f = g;
                    }
                    coeffs = f.iter().enumerate().map(|(k, &c)| (k as u32, c)).collect();
                }
                let fast = roots_univariate(&coeffs, p, DomainRootMode::Frobenius, None);
                let slow = roots_univariate_exhaustive(&coeffs, p);
                assert_eq!(fast, Some(slow), "p={p} coeffs={coeffs:?}");
            }
        }
    }

    #[test]
    fn large_field_roots_use_the_split_path() {
        let p = 2_147_483_647u64;
        let want: Vec<u64> = vec![0, 3, 77_777, 1_234_567_890, 2_147_483_646];
        // prod (x - r) * (x^2 + 1); -1 is a non-residue mod p = 3 (mod 4).
        let mut f = vec![1u64, 0, 1];
        for &r in &want {
            let mut g = vec![0u64; f.len() + 1];
            for (i, &c) in f.iter().enumerate() {
                g[i + 1] = (g[i + 1] + c) % p;
                g[i] = (g[i] + p - mulmod(c, r, p)) % p;
            }
            f = g;
        }
        let coeffs: Vec<(u32, u64)> = f.iter().enumerate().map(|(k, &c)| (k as u32, c)).collect();
        assert_eq!(
            roots_univariate(&coeffs, p, DomainRootMode::Auto, None),
            Some(want)
        );
        assert_eq!(
            roots_univariate(&[(0, 5)], p, DomainRootMode::Auto, None),
            Some(Vec::new())
        );
    }

    #[test]
    fn analytic_linear_roots_match_exhaustive_field_roots() {
        for p in [2, 3, 5, 7, 59] {
            for a in 1..p {
                for b in 0..p {
                    let g = vec![(vec![0, 1], a), (vec![0, 0], b)];
                    let (var, root) = linear_assignment(&g, p).unwrap();
                    assert_eq!(var, 1);
                    assert_eq!(
                        roots_univariate(&[(1, a), (0, b)], p, DomainRootMode::Auto, None),
                        Some(vec![root])
                    );
                }
            }
        }
        assert_eq!(
            linear_assignment(&vec![(vec![1], 1), (vec![1], 4)], 5),
            None
        );
        assert_eq!(
            linear_assignment(&vec![(vec![1, 0], 1), (vec![0, 1], 1)], 5),
            None
        );
        assert_eq!(linear_assignment(&vec![(vec![2], 1)], 5), None);
        assert_eq!(linear_assignment(&vec![(vec![0], 1)], 5), None);
    }

    #[test]
    fn linear_root_policy_preserves_recursive_and_inconsistent_answers() {
        for p in [3, 5, 7] {
            for c in 0..p {
                let input = vec![
                    vec![(vec![2, 0], 1), (vec![0, 0], c)],
                    vec![(vec![0, 1], 1), (vec![1, 0], p - 1)],
                ];
                let opts = F4Options::new(Ordering::Grevlex, 8);
                let baseline =
                    solve_with_linear_roots(&input, 2, p, &opts, false, DomainRootMode::Auto);
                let candidate =
                    solve_with_linear_roots(&input, 2, p, &opts, true, DomainRootMode::Auto);
                match (baseline.verdict, candidate.verdict) {
                    (Verdict::Inconsistent, Verdict::Inconsistent) => {}
                    (Verdict::Solutions(mut a), Verdict::Solutions(mut b)) => {
                        a.sort();
                        b.sort();
                        assert_eq!(a, b);
                    }
                    (a, b) => panic!("linear policy changed verdict: {a:?} vs {b:?}"),
                }
            }
        }
    }

    #[test]
    fn semi_regular_hilbert_matches_hand_computed_series() {
        // Square complete intersection of two quadrics in two variables:
        // (1 - t^2)^2 / (1 - t)^2 = (1 + t)^2 = 1 + 2t + t^2.
        assert_eq!(semi_regular_hilbert(&[2, 2], 2), Some(vec![1, 2, 1]));
        // Over-determined: three quadrics in two variables,
        // (1 - t^2)^3 / (1 - t)^2, truncated at the first non-positive
        // coefficient, is [1, 2].
        assert_eq!(semi_regular_hilbert(&[2, 2, 2], 2), Some(vec![1, 2]));
        // One linear form in one variable: 1 / (1 - t) * (1 - t) = 1.
        assert_eq!(semi_regular_hilbert(&[1], 1), Some(vec![1]));
    }

    #[test]
    fn diagnostic_staircase_matches_exact_counts_and_obeys_the_original_deadline() {
        let leading = [vec![2, 0], vec![1, 1]];
        let lms: Vec<&[u32]> = leading.iter().map(Vec::as_slice).collect();
        for degree in 0..=8 {
            assert_eq!(
                diagnostic_staircase_count(&lms, 2, degree, None),
                Some(uncovered_in_degree(&lms, 2, degree))
            );
        }
        let expired = Some(Instant::now() - Duration::from_millis(1));
        assert_eq!(diagnostic_staircase_count(&lms, 2, 8, expired), None);
        assert_eq!(semi_regular_hilbert_before(&[2, 2], 2, expired), None);
    }

    #[test]
    fn affine_staircase_extinction_is_not_top_form_regularity() {
        // x^2-1 and xy-1 give the affine basis {x-y, y^2-1}, whose
        // staircase is empty in degree 2. Their top forms generate (x^2,xy),
        // which retains y^d at every degree and has no finite regularity degree.
        let input = vec![
            vec![(vec![2, 0], 1), (vec![0, 0], 6)],
            vec![(vec![1, 1], 1), (vec![0, 0], 6)],
        ];
        let opts = F4Options::new(Ordering::Grevlex, 8).recording_hilbert_diagnostics();
        let report = f4(&input, 2, 7, &opts);
        assert!(!report.inconsistent && !report.timed_out);
        assert_eq!(report.staircase_extinction_degree, Some(2));
        let top = [vec![2, 0], vec![1, 1]];
        let lms: Vec<&[u32]> = top.iter().map(Vec::as_slice).collect();
        assert_eq!(diagnostic_staircase_count(&lms, 2, 8, None), Some(1));
    }

    #[test]
    fn hilbert_expectation_overflow_is_unavailable_instead_of_wrapping() {
        assert!(semi_regular_hilbert(&[2; 128], 128).is_none());
    }

    #[test]
    fn hilbert_deviations_absent_for_a_regular_sequence() {
        // x^2 - 1, y^2 - 1 over F_7: a regular sequence (square complete
        // intersection), so the realized Hilbert function equals the
        // semi-regular expectation at every degree — no degree fall — and the
        // quotient {1, x, y, xy} vanishes at degree 3.
        let input: Vec<Poly> = vec![
            vec![(vec![2, 0], 1), (vec![0, 0], 6)], // x^2 - 1 (mod 7)
            vec![(vec![0, 2], 1), (vec![0, 0], 6)], // y^2 - 1
        ];
        let mut opts = F4Options::new(Ordering::Grevlex, 8);
        opts.record_hilbert_diagnostics = true;
        let r = f4(&input, 2, 7, &opts);
        assert!(!r.inconsistent && !r.timed_out);
        assert!(!r.hilbert_deviations.is_empty(), "the diagnostic ran");
        assert!(
            r.hilbert_deviations.iter().all(|s| !s.is_below_expectation),
            "a regular sequence has no degree fall: {:?}",
            r.hilbert_deviations
        );
        assert_eq!(r.first_hilbert_deviation_degree, None);
        assert_eq!(r.last_hilbert_deviation_degree, None);
        assert_eq!(r.staircase_extinction_degree, Some(3));
        let realized: Vec<usize> = r
            .hilbert_deviations
            .iter()
            .take(3)
            .map(|s| s.hilbert_realized)
            .collect();
        assert_eq!(realized, vec![1, 2, 1]);
    }

    #[test]
    fn hilbert_deviation_does_not_claim_a_formal_first_fall_degree() {
        // x^2 - 1, y^2 - 1, x*y - x over F_7. The extra form forces y = 1
        // (reduced basis {x^2 - 1, y - 1}), so the realized Hilbert function
        // {1, x} is [1, 1, 0] — below the semi-regular [1, 2] at degree 1.
        // The staircase deviates at degree 1 and is empty at degree 2.
        // Every input has degree 2, so V_{F,1} is zero: a formal degree
        // fall at degree 1 is impossible. This prevents the old relabelling.
        let input: Vec<Poly> = vec![
            vec![(vec![2, 0], 1), (vec![0, 0], 6)], // x^2 - 1
            vec![(vec![0, 2], 1), (vec![0, 0], 6)], // y^2 - 1
            vec![(vec![1, 1], 1), (vec![1, 0], 6)], // x*y - x
        ];
        let mut opts = F4Options::new(Ordering::Grevlex, 8);
        opts.record_hilbert_diagnostics = true;
        let r = f4(&input, 2, 7, &opts);
        assert!(!r.inconsistent && !r.timed_out);
        assert_eq!(r.first_hilbert_deviation_degree, Some(1));
        assert_eq!(r.last_hilbert_deviation_degree, Some(1));
        assert_eq!(r.staircase_extinction_degree, Some(2));
        let d1 = r.hilbert_deviations.iter().find(|s| s.degree == 1).unwrap();
        assert_eq!(
            (
                d1.hilbert_realized,
                d1.hilbert_expected,
                d1.is_below_expectation
            ),
            (1, 2, true)
        );
    }

    #[test]
    fn hilbert_deviations_off_by_default() {
        // Without record_hilbert_diagnostics the diagnostic does not run (zero cost).
        let input: Vec<Poly> = vec![
            vec![(vec![2, 0], 1), (vec![0, 0], 6)],
            vec![(vec![0, 2], 1), (vec![0, 0], 6)],
        ];
        let opts = F4Options::new(Ordering::Grevlex, 8);
        let r = f4(&input, 2, 7, &opts);
        assert!(r.hilbert_deviations.is_empty());
        assert_eq!(r.first_hilbert_deviation_degree, None);
        assert_eq!(r.staircase_extinction_degree, None);
    }

    #[test]
    fn recursive_visitors_reject_all_checkpoint_options_before_callbacks_or_file_effects() {
        let root = std::env::temp_dir().join(format!(
            "f4-visitor-checkpoint-rejection-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir(&root).unwrap();
        let existing = root.join("existing.checkpoint");
        let absent_parent = root.join("absent");
        let absent = absent_parent.join("new.checkpoint");
        let sentinel = b"not a native checkpoint; must remain untouched";
        std::fs::write(&existing, sentinel).unwrap();
        // The empty system would immediately visit a solution; the quadratic
        // would invoke native F4. Reject before either traversal can begin.
        for (input, n_vars, domains) in [
            (vec![], 0, vec![]),
            (vec![vec![(vec![2], 1), (vec![0], 6)]], 1, vec![None]),
        ] {
            for path in [&existing, &absent] {
                // Each option alone, each hook with a checkpoint path, and all
                // options together. Orphan hooks must not silently be ignored.
                for case in 0..8 {
                    let mut opts = F4Options::new(Ordering::Grevlex, 4);
                    if case == 0 || case >= 4 {
                        opts.checkpoint = Some((path.clone(), Duration::ZERO));
                    }
                    if matches!(case, 1 | 4 | 7) {
                        opts.checkpoint_stop_after = Some(0);
                    }
                    if matches!(case, 2 | 5 | 7) {
                        opts.checkpoint_in_step = Some(Duration::ZERO);
                    }
                    if matches!(case, 3 | 6 | 7) {
                        opts.checkpoint_stop_in_rref = Some(0);
                    }
                    let plain = solve_visit(&input, n_vars, 7, &opts, &domains, |_| {
                        panic!("checkpoint options reached the solution visitor")
                    });
                    let traced = solve_visit_traced(
                        &input,
                        n_vars,
                        7,
                        &opts,
                        &domains,
                        |_| panic!("checkpoint options reached the traced solution visitor"),
                        |_| panic!("checkpoint options reached the trace sink"),
                    );
                    for result in [plain, traced] {
                        assert_eq!(
                            result.unwrap_err(),
                            "recursive visitor does not support checkpoint options",
                            "case {case}, path {path:?}, n_vars {n_vars}"
                        );
                    }
                    assert_eq!(std::fs::read(&existing).unwrap(), sentinel);
                    assert!(!absent_parent.exists());
                    assert_eq!(std::fs::read_dir(&root).unwrap().count(), 1);
                }
            }
        }
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn traced_visit_matches_plain_with_unrestricted_auxiliary_and_serializable_events() {
        // x in {4}, y unrestricted, y^2=x over F7. In particular the
        // valid auxiliary y=2 must not inherit the singleton leaf domain {4}.
        let input = vec![vec![(vec![0, 2], 1), (vec![1, 0], 6)]];
        let domains = [Some(vec![4]), None];
        for order in [Ordering::Lex, Ordering::Grevlex] {
            let opts = F4Options::new(order, 4);
            let mut plain = Vec::new();
            let a = solve_visit(&input, 2, 7, &opts, &domains, |s| {
                plain.push(s.to_vec());
                false
            })
            .unwrap();
            let mut traced = Vec::new();
            let mut systems = 0;
            let mut native = 0;
            let mut candidates = 0;
            let b = solve_visit_traced(
                &input,
                2,
                7,
                &opts,
                &domains,
                |s| {
                    traced.push(s.to_vec());
                    false
                },
                |event| {
                    // The callback can durably encode without owning the native data.
                    assert!(serde_json::to_vec(&event).is_ok());
                    match event {
                        VisitEvent::System {
                            node_id,
                            active_variables,
                            assignments,
                            ..
                        } => {
                            assert_eq!(node_id, systems);
                            systems += 1;
                            assert_eq!(active_variables.len() + assignments.len(), 2);
                            for (original, _) in assignments {
                                assert!(!active_variables.contains(original));
                            }
                        }
                        VisitEvent::NativeResult { report, trace, .. } => {
                            native += 1;
                            assert!(!report.timed_out);
                            assert!(!trace.input_lms.is_empty());
                        }
                        VisitEvent::Candidate {
                            residual_satisfied,
                            original_satisfied,
                            ..
                        } => {
                            candidates += 1;
                            assert!(residual_satisfied);
                            assert_eq!(original_satisfied, Some(true));
                        }
                        _ => {}
                    }
                    Ok(())
                },
            )
            .unwrap();
            plain.sort();
            traced.sort();
            assert_eq!(plain, vec![vec![4, 2], vec![4, 5]]);
            assert_eq!(traced, plain);
            assert!(a.complete && b.complete && !b.trace_stopped);
            assert_eq!(native, b.f4_runs);
            assert_eq!(candidates, b.solutions_visited);
            assert!(b.factored_univariates > 0);
            assert_eq!(b.full_field_branches, 0);
        }
    }

    #[test]
    fn traced_visit_sink_failure_is_sticky_and_distinct_from_other_stops() {
        let input = vec![vec![(vec![2], 1), (vec![0], 6)]];
        let opts = F4Options::new(Ordering::Grevlex, 4);
        let mut calls = 0;
        let before = solve_visit_traced(
            &input,
            1,
            7,
            &opts,
            &[None],
            |_| panic!("sink rejected before any witness"),
            |_| {
                calls += 1;
                Err("é".repeat(400))
            },
        )
        .unwrap();
        assert_eq!(calls, 1);
        assert_eq!(before.f4_runs, 0);
        assert!(
            before.trace_stopped && !before.complete && !before.stopped_early && !before.timed_out
        );
        assert_eq!(before.trace_error.unwrap().len(), 512);

        let mut sequence = Vec::new();
        let during = solve_visit_traced(
            &input,
            1,
            7,
            &opts,
            &[None],
            |_| panic!("sink rejects before visiting candidate"),
            |event| {
                match event {
                    VisitEvent::System { .. } => sequence.push("system"),
                    VisitEvent::NativeResult { .. } => sequence.push("native"),
                    VisitEvent::Branch { .. } => {
                        sequence.push("branch");
                        return Err("event limit".into());
                    }
                    VisitEvent::Candidate { .. } => panic!("after sink failure"),
                }
                Ok(())
            },
        )
        .unwrap();
        assert_eq!(sequence, ["system", "native", "branch"]);
        assert_eq!(during.f4_runs, 1);
        assert_eq!(during.solutions_visited, 0);
        assert!(
            during.trace_stopped && !during.complete && !during.stopped_early && !during.timed_out
        );
        assert_eq!(during.trace_error.as_deref(), Some("event limit"));

        let positive =
            solve_visit_traced(&input, 1, 7, &opts, &[None], |_| true, |_| Ok(())).unwrap();
        assert!(positive.stopped_early && !positive.complete && !positive.trace_stopped);
        let expired = F4Options::new(Ordering::Grevlex, 4).with_budget(Duration::ZERO);
        let timeout = solve_visit_traced(
            &input,
            1,
            7,
            &expired,
            &[None],
            |_| panic!("expired visitor"),
            |_| panic!("expired sink"),
        )
        .unwrap();
        assert!(timeout.timed_out && !timeout.complete && !timeout.trace_stopped);
    }

    #[test]
    fn traced_visit_checks_truncated_candidates_and_stops_lazy_full_field_branching() {
        let input = vec![
            vec![(vec![2, 0], 1), (vec![0, 1], 6)],
            vec![(vec![0, 2], 1), (vec![1, 0], 6)],
        ];
        let opts = F4Options::new(Ordering::Grevlex, 1);
        let mut roots = Vec::new();
        let report = solve_visit_traced(
            &input,
            2,
            7,
            &opts,
            &[None, None],
            |s| {
                assert!(input.iter().all(|g| eval(g, s, 7) == 0));
                roots.push(s.to_vec());
                false
            },
            |_| Ok(()),
        )
        .unwrap();
        let expected: Vec<_> = (0..7)
            .flat_map(|x| (0..7).map(move |y| vec![x, y]))
            .filter(|s| input.iter().all(|g| eval(g, s, 7) == 0))
            .collect();
        roots.sort();
        assert_eq!(roots, expected);
        assert!(report.complete);

        // An unconstrained variable would have billions of values. Reject the
        // first branch: no range collection, child F4 or candidate is allowed.
        let p = 4_294_967_291;
        let mut branches = 0;
        let lazy = solve_visit_traced(
            &[],
            1,
            p,
            &opts,
            &[None],
            |_| panic!("branch rejected"),
            |event| {
                if let VisitEvent::Branch { value, source, .. } = event {
                    branches += 1;
                    assert_eq!(value, 0);
                    assert_eq!(source, "full_field");
                    return Err("branch cap".into());
                }
                Ok(())
            },
        )
        .unwrap();
        assert_eq!(branches, 1);
        assert!(lazy.trace_stopped && !lazy.complete);
        assert_eq!(lazy.f4_runs, 1);
        assert_eq!(lazy.solutions_visited, 0);
    }

    #[test]
    fn streaming_domains_follow_original_variables_and_match_the_legacy_solver() {
        let p = 7;
        // x^2=1, y=x*z, z^2=1. Variable elimination may remove z
        // before y; the support tag still belongs to the original x.
        let input = vec![
            vec![(vec![2, 0, 0], 1), (vec![0, 0, 0], p - 1)],
            vec![(vec![0, 1, 0], 1), (vec![1, 0, 1], p - 1)],
            vec![(vec![0, 0, 2], 1), (vec![0, 0, 0], p - 1)],
        ];
        for order in [Ordering::Lex, Ordering::Grevlex] {
            let opts = F4Options::new(order, 6);
            let Verdict::Solutions(mut want) = solve(&input, 3, p, &opts).verdict else {
                panic!("control must resolve");
            };
            want.sort();
            let mut got = Vec::new();
            let report = solve_visit(&input, 3, p, &opts, &[Some(vec![1, 6]), None, None], |s| {
                got.push(s.to_vec());
                false
            })
            .unwrap();
            got.sort();
            assert_eq!(got, want);
            assert!(report.complete && !report.stopped_early && !report.timed_out);
            assert!(report.domain_evaluations > 0);
            assert!(report.factored_univariates > 0);
            assert_eq!(report.full_field_branches, 0);
        }
    }

    #[test]
    fn streaming_verifies_truncated_roots_and_distinguishes_stop_timeout_and_exhaustion() {
        // A deliberately truncated F4 can leave candidate supersets. The
        // visitor still sees only exact roots of the original equations.
        let input = vec![
            vec![(vec![2, 0], 1), (vec![0, 1], 6)],
            vec![(vec![0, 2], 1), (vec![1, 0], 6)],
        ];
        let opts = F4Options::new(Ordering::Grevlex, 1);
        let mut count = 0;
        let report = solve_visit(&input, 2, 7, &opts, &[None, None], |s| {
            assert!(input.iter().all(|g| eval(g, s, 7) == 0));
            count += 1;
            count == 2
        })
        .unwrap();
        assert_eq!(count, 2);
        assert!(report.stopped_early && !report.complete && !report.timed_out);
        let expired = F4Options::new(Ordering::Grevlex, 4).with_budget(Duration::ZERO);
        let timeout =
            solve_visit(&input, 2, 7, &expired, &[None, None], |_| panic!("expired")).unwrap();
        assert!(timeout.timed_out && !timeout.complete && !timeout.stopped_early);
        let empty = solve_visit(&input, 2, 7, &opts, &[Some(vec![]), None], |_| {
            panic!("empty domain")
        })
        .unwrap();
        assert!(empty.complete && !empty.stopped_early && !empty.timed_out);
        assert_eq!(empty.solutions_visited, 0);
        assert!(solve_visit(&input, 2, 7, &opts, &[Some(vec![1, 1]), None], |_| false).is_err());
    }

    #[test]
    fn unrestricted_rational_factors_handle_repeated_roots_and_characteristic_two() {
        for p in [2, 5, 7, 13] {
            // x^p-x is squarefree and vanishes at the whole field; its
            // square checks that factor extraction does not repeat roots.
            let f = vec![
                (vec![2 * p as u32], 1),
                (vec![p as u32 + 1], (2 * p - 2) % p),
                (vec![2], 1),
            ];
            let input = vec![f4_fp_normalise_for_test(&f, p)];
            let mut got = Vec::new();
            let report = solve_visit(
                &input,
                1,
                p,
                &F4Options::new(Ordering::Grevlex, 30),
                &[None],
                |s| {
                    got.push(s[0]);
                    false
                },
            )
            .unwrap();
            got.sort();
            assert_eq!(got, (0..p).collect::<Vec<_>>());
            assert!(report.complete);
        }
    }

    fn f4_fp_normalise_for_test(f: &Poly, p: u64) -> Poly {
        normalise(f, p, Ordering::Grevlex)
    }

    #[cfg(target_arch = "x86_64")]
    #[test]
    fn avx2_lazy_accumulation_matches_scalar_at_boundaries() {
        if !std::arch::is_x86_feature_detected!("avx2") {
            return;
        }
        let fp = Barrett::new(65521);
        for width in [0, 1, 3, 4, 5, 7, 8, 15, 16, 17, 33, 257, 4097] {
            let pivot: Vec<u32> = (0..width)
                .map(|i| ((i * 7919 + 137) % 65521) as u32)
                .collect();
            for from in [0, width.min(1), width / 3, width] {
                let initial: Vec<u64> = (0..width)
                    .map(|i| ((i * 1_000_003 + 17) as u64) % 65521)
                    .collect();
                let mut scalar = initial.clone();
                let mut vector = initial;
                for update in 0..256 {
                    let factor = ((update * 4093 + 1) % 65521) as u64;
                    add_lazy_scalar(&mut scalar, &pivot, from, factor);
                    // SAFETY: the runtime AVX2 feature was checked above.
                    unsafe { add_lazy_avx2(&mut vector, &pivot, from, factor) };
                    assert_eq!(vector, scalar, "width={width} from={from} update={update}");
                }
                normalize_lazy(&mut scalar, fp);
                normalize_lazy(&mut vector, fp);
                assert_eq!(vector, scalar, "normalization width={width} from={from}");
            }
        }
    }

    #[cfg(target_arch = "x86_64")]
    #[test]
    fn avx512_lazy_accumulation_matches_scalar_at_boundaries() {
        if !std::arch::is_x86_feature_detected!("avx512f")
            || !std::arch::is_x86_feature_detected!("avx2")
        {
            return;
        }
        let fp = Barrett::new(65521);
        for width in [0, 1, 7, 8, 9, 15, 16, 17, 33, 257, 4097] {
            let pivot: Vec<u32> = (0..width)
                .map(|i| ((i * 7919 + 137) % 65521) as u32)
                .collect();
            for from in [0, width.min(1), width / 3, width] {
                let initial: Vec<u64> = (0..width)
                    .map(|i| ((i * 1_000_003 + 17) as u64) % 65521)
                    .collect();
                let mut scalar = initial.clone();
                let mut vector = initial;
                for update in 0..256 {
                    let factor = ((update * 4093 + 1) % 65521) as u64;
                    add_lazy_scalar(&mut scalar, &pivot, from, factor);
                    // SAFETY: the runtime AVX-512F and AVX2 features were checked above.
                    unsafe { add_lazy_avx512(&mut vector, &pivot, from, factor) };
                    assert_eq!(vector, scalar, "width={width} from={from} update={update}");
                }
                normalize_lazy(&mut scalar, fp);
                normalize_lazy(&mut vector, fp);
                assert_eq!(vector, scalar, "normalization width={width} from={from}");
            }
        }
    }

    pub(super) fn poly(terms: &[(&[u32], u64)]) -> Poly {
        terms.iter().map(|(e, c)| (e.to_vec(), *c)).collect()
    }

    #[test]
    fn circle_and_line_over_f7_match_buchberger() {
        // x² + y² − 1, x − y over F_7: y² = 4 → y = ±2
        let p = 7;
        let f = poly(&[(&[2, 0], 1), (&[0, 2], 1), (&[0, 0], 6)]);
        let g = poly(&[(&[1, 0], 1), (&[0, 1], 6)]);
        let r = f4(
            &[f.clone(), g.clone()],
            2,
            p,
            &F4Options::new(Ordering::Grevlex, 8),
        );
        assert!(!r.inconsistent);
        for b in &r.basis {
            for x in 0..p {
                for y in 0..p {
                    if eval(&f, &[x, y], p) == 0 && eval(&g, &[x, y], p) == 0 {
                        assert_eq!(eval(b, &[x, y], p), 0);
                    }
                }
            }
        }
        let s = solve(&[f, g], 2, p, &F4Options::new(Ordering::Grevlex, 8));
        let mut sols = match s.verdict {
            Verdict::Solutions(v) => v,
            other => panic!("{other:?}"),
        };
        sols.sort();
        assert_eq!(sols, vec![vec![2, 2], vec![5, 5]]);
    }

    #[test]
    fn solving_degree_max_sees_the_highest_productive_step() {
        // x⁸ − 1 and x² + x + 1 over F_7 have no common root (x⁸ = 1 and
        // x³ = 1 force x² = 1).  The only pair has degree 8 and falls to a
        // linear element; the pair after it, of degree 2, yields 1.  The last
        // productive step is at degree 2, but the run learned something at
        // degree 8 first.
        let p = 7;
        let f = poly(&[(&[8], 1), (&[0], 6)]);
        let g = poly(&[(&[2], 1), (&[1], 1), (&[0], 1)]);
        let r = f4(&[f, g], 1, p, &F4Options::new(Ordering::Grevlex, 16));
        assert!(r.inconsistent);
        assert_eq!(r.solving_degree, 2);
        assert_eq!(r.solving_degree_max, 8);
        assert!(r.max_cols_to_solution <= r.max_cols);
        assert!(r.steps_to_solution <= r.steps);
    }

    #[test]
    fn staircase_counts_standard_monomials() {
        // (x², y²) leaves 1, x, y, xy; adding xy leaves three; no pure power
        // of y leaves infinitely many.
        let x2: &[u32] = &[2, 0];
        let y2: &[u32] = &[0, 2];
        let xy: &[u32] = &[1, 1];
        assert_eq!(staircase_at_most(&[x2, y2], 2, 10), Some(4));
        assert_eq!(staircase_at_most(&[x2, y2, xy], 2, 10), Some(3));
        assert_eq!(staircase_at_most(&[x2, y2], 2, 3), None);
        assert_eq!(staircase_at_most(&[x2, xy], 2, 100), None);
    }

    // A tiny deterministic generator for the Hilbert-stop tests.
    fn lcg(s: &mut u64) -> u64 {
        *s = s
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        *s >> 33
    }

    /// `n` random polynomials of degree 2 in `n` variables over `F_p`.
    fn random_quadrics(n: usize, p: u64, seed: u64) -> Vec<Poly> {
        let mut s = seed;
        let mut monos: Vec<Vec<u32>> = vec![vec![0; n]];
        for i in 0..n {
            let mut e = vec![0; n];
            e[i] = 1;
            monos.push(e);
            for j in i..n {
                let mut e = vec![0; n];
                e[i] += 1;
                e[j] += 1;
                monos.push(e);
            }
        }
        (0..n)
            .map(|_| {
                let t: Vec<(Vec<u32>, u64)> =
                    monos.iter().map(|m| (m.clone(), lcg(&mut s) % p)).collect();
                normalise(&t, p, Ordering::Grevlex)
            })
            .collect()
    }

    fn sorted(mut b: Vec<Poly>) -> Vec<Poly> {
        b.sort();
        b
    }

    #[test]
    fn hilbert_function_of_a_complete_intersection() {
        assert_eq!(
            complete_intersection_hilbert(&[2; 6]),
            vec![1, 6, 15, 20, 15, 6, 1]
        );
        assert_eq!(complete_intersection_hilbert(&[2, 3]), vec![1, 2, 2, 1]);
        assert_eq!(
            complete_intersection_hilbert(&[3, 3, 2])
                .iter()
                .sum::<usize>(),
            18
        );
    }

    #[test]
    fn run_log_is_opt_in() {
        let sys = random_quadrics(3, 101, 19);
        let _ = take_run_log();
        let _ = f4(&sys, 3, 101, &F4Options::new(Ordering::Grevlex, 16));
        assert!(take_run_log().steps.is_empty());

        let _ = f4(
            &sys,
            3,
            101,
            &F4Options::new(Ordering::Grevlex, 16).capturing_run_log(),
        );
        assert!(!take_run_log().steps.is_empty());
    }

    #[test]
    fn hilbert_stop_gives_the_same_reduced_basis_as_the_plain_run() {
        // Reports use a process-wide counter by default, so other parallel
        // tests can contaminate an operation-cost comparison. Keep every solve
        // on one worker and compare its existing thread-local operation counts.
        // The basis, applicability and savings assertions remain unchanged.
        rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap()
            .install(|| {
                let p = 101;
                let (mut applied, mut cheaper) = (0, 0);
                for n in [3usize, 4, 5, 6] {
                    for seed in 0..6u64 {
                        let sys = random_quadrics(n, p, 1000 * n as u64 + seed);
                        let counted = |options: &F4Options| {
                            FIELD_OPS_THREAD.with(|counter| {
                                let before = counter.get();
                                let report = f4(&sys, n, p, options);
                                (report, counter.get() - before)
                            })
                        };
                        let (plain, plain_ops) = counted(&F4Options::new(Ordering::Grevlex, 24));
                        for chunk in [1usize, 3, usize::MAX] {
                            let (h, hilbert_ops) = counted(
                                &F4Options::new(Ordering::Grevlex, 24).stopping_by_hilbert(chunk),
                            );
                            assert_eq!(
                                sorted(h.basis.clone()),
                                sorted(plain.basis.clone()),
                                "n = {n}, seed {seed}, chunk {chunk}, outcome {:?}",
                                h.hilbert
                            );
                            if h.hilbert == HilbertStop::Applied {
                                applied += 1;
                                assert!(
                                    h.hilbert_check_ops > 0 && h.hilbert_check_ops <= h.field_ops
                                );
                                if chunk == 1 && hilbert_ops < plain_ops {
                                    cheaper += 1;
                                }
                            }
                        }
                    }
                }
                // random quadrics are regular with overwhelming probability
                assert!(applied >= 60, "{applied}");
                assert!(cheaper >= 20, "{cheaper}");
            });
    }

    #[test]
    fn hilbert_stop_falls_back_when_the_leading_forms_are_not_regular() {
        let p = 101;
        // two conics with the same leading form xy: a solution at infinity
        let f1: Poly = normalise(&[(vec![1, 1], 1), (vec![0, 0], 1)], p, Ordering::Grevlex);
        let f2: Poly = normalise(
            &[(vec![1, 1], 1), (vec![1, 0], 1), (vec![0, 0], 2)],
            p,
            Ordering::Grevlex,
        );
        let sys = vec![f1, f2];
        let plain = f4(&sys, 2, p, &F4Options::new(Ordering::Grevlex, 12));
        let h = f4(
            &sys,
            2,
            p,
            &F4Options::new(Ordering::Grevlex, 12).stopping_by_hilbert(1),
        );
        assert_eq!(h.hilbert, HilbertStop::CheckFailed);
        assert_eq!(sorted(h.basis), sorted(plain.basis));
        // a non-square system is never certified
        let mut three = random_quadrics(2, p, 5);
        three.push(random_quadrics(2, p, 6).remove(0));
        let plain = f4(&three, 2, p, &F4Options::new(Ordering::Grevlex, 12));
        let h = f4(
            &three,
            2,
            p,
            &F4Options::new(Ordering::Grevlex, 12).stopping_by_hilbert(1),
        );
        assert_eq!(h.hilbert, HilbertStop::CheckFailed);
        assert_eq!(sorted(h.basis), sorted(plain.basis));
    }

    #[test]
    fn stopping_below_a_staircase_keeps_every_solution() {
        // Two Kummer towers over F_17 (y0² = y1, y1² = 1 and the same for
        // z), linked by y0 + z0 = c.  The towers alone leave 16 standard
        // monomials, so zero-dimensionality is there from the start and must
        // not stop the run; a bound of 2 may.  When it does, every root of
        // the system must still be a zero of every element of the basis, and
        // the staircase it stopped at bounds the number of roots.
        let p = 17;
        // variables: y0, y1, z0, z1
        let tower = |a: usize, b: usize| {
            let mut sq = vec![0u32; 4];
            sq[a] = 2;
            let mut nx = vec![0u32; 4];
            nx[b] = 1;
            vec![(sq, 1), (nx, p - 1)]
        };
        let last = |a: usize| {
            let mut sq = vec![0u32; 4];
            sq[a] = 2;
            vec![(sq, 1), (vec![0; 4], p - 1)]
        };
        for c in 0..p {
            let link = vec![
                (vec![1, 0, 0, 0], 1),
                (vec![0, 0, 1, 0], 1),
                (vec![0; 4], (p - c) % p),
            ];
            let sys: Vec<Poly> = vec![tower(0, 1), last(1), tower(2, 3), last(3), link];
            let mut roots = Vec::new();
            for y0 in 0..p {
                for z0 in 0..p {
                    let x = [y0, y0 * y0 % p, z0, z0 * z0 % p];
                    if sys.iter().all(|f| eval(f, &x, p) == 0) {
                        roots.push(x);
                    }
                }
            }
            let r = f4(
                &sys,
                4,
                p,
                &F4Options::new(Ordering::Grevlex, 12).stopping_below(2),
            );
            if r.inconsistent {
                assert!(roots.is_empty(), "c = {c}: refuted a system with roots");
                continue;
            }
            if let Some(s) = r.staircase_at_stop {
                assert!(
                    s <= 2 && s >= roots.len(),
                    "c = {c}: stopped at {s} with {} roots",
                    roots.len()
                );
            }
            for x in &roots {
                for b in &r.basis {
                    assert_eq!(eval(b, x, p), 0, "c = {c}: a basis element misses a root");
                }
            }
            // A bound of zero can only be met by 1, which is a refutation, so
            // it never stops a run early.
            let full = f4(
                &sys,
                4,
                p,
                &F4Options::new(Ordering::Grevlex, 12).stopping_below(0),
            );
            assert_eq!(full.staircase_at_stop, None);
            assert_eq!(full.inconsistent, roots.is_empty(), "c = {c}");
        }
    }

    #[test]
    fn autoreduce_keeps_generators_with_equal_leading_monomials() {
        // x² + y and x² + 2y generate (x², y): interreduce would wrongly
        // drop one of them, autoreduce must keep two generators
        let p = 31;
        let f = poly(&[(&[2, 0], 1), (&[0, 1], 1)]);
        let g = poly(&[(&[2, 0], 1), (&[0, 1], 2)]);
        let a = autoreduce(&[f.clone(), g.clone()], p, Ordering::Grevlex);
        assert_eq!(a.len(), 2, "{a:?}");
        assert!(a.iter().any(|h| h == &poly(&[(&[2, 0], 1)])), "{a:?}");
        assert!(a.iter().any(|h| h == &poly(&[(&[0, 1], 1)])), "{a:?}");
        // multiples of a generator are dropped
        let m = poly(&[(&[3, 1], 1), (&[1, 2], 1)]); // x·y·(x² + y)
        let a = autoreduce(&[f.clone(), m], p, Ordering::Grevlex);
        assert_eq!(a.len(), 1, "{a:?}");
    }

    #[test]
    fn inconsistent_system_is_refuted() {
        let p = 31;
        let f = poly(&[(&[1, 0], 1), (&[0, 0], 1)]); // x + 1
        let g = poly(&[(&[1, 0], 1), (&[0, 0], 2)]); // x + 2
        let r = f4(&[f, g], 2, p, &F4Options::new(Ordering::Grevlex, 4));
        assert!(r.inconsistent);
    }

    #[test]
    fn degree_bound_truncates_and_reports_it() {
        // x³ − y, y³ − x, x·y − 1 over F_101 has finitely many solutions;
        // a bound of 2 cannot form the degree-3 pairs.
        let p = 101;
        let f = poly(&[(&[3, 0], 1), (&[0, 1], p - 1)]);
        let g = poly(&[(&[0, 3], 1), (&[1, 0], p - 1)]);
        let h = poly(&[(&[1, 1], 1), (&[0, 0], p - 1)]);
        let r = f4(
            &[f.clone(), g.clone(), h.clone()],
            2,
            p,
            &F4Options::new(Ordering::Grevlex, 2),
        );
        assert!(r.pairs_above_bound > 0);
        let s = solve(
            &[f.clone(), g.clone(), h.clone()],
            2,
            p,
            &F4Options::new(Ordering::Grevlex, 8),
        );
        let sols = match s.verdict {
            Verdict::Solutions(v) => v,
            other => panic!("{other:?}"),
        };
        for x in 0..p {
            for y in 0..p {
                let on = [&f, &g, &h].iter().all(|q| eval(q, &[x, y], p) == 0);
                assert_eq!(on, sols.contains(&vec![x, y]), "({x}, {y})");
            }
        }
    }

    #[test]
    fn random_zero_dimensional_systems_agree_with_brute_force() {
        // three random quadrics in three unknowns over F_13, plus the
        // field equations' role played by brute force
        let p = 13;
        let mut seed = 0x1234_5678u64;
        let mut rnd = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed % p
        };
        let monos: Vec<Vec<u32>> = {
            let mut v = Vec::new();
            for a in 0..=2 {
                for b in 0..=2 - a {
                    for c in 0..=2 - a - b {
                        v.push(vec![a, b, c]);
                    }
                }
            }
            v
        };
        for _ in 0..6 {
            let sys: Vec<Poly> = (0..3)
                .map(|_| monos.iter().map(|m| (m.clone(), rnd())).collect())
                .collect();
            let s = solve(&sys, 3, p, &F4Options::new(Ordering::Grevlex, 10));
            let mut expected: Vec<Vec<u64>> = Vec::new();
            for x in 0..p {
                for y in 0..p {
                    for z in 0..p {
                        if sys.iter().all(|q| eval(q, &[x, y, z], p) == 0) {
                            expected.push(vec![x, y, z]);
                        }
                    }
                }
            }
            let mut got = match s.verdict {
                Verdict::Solutions(v) => v,
                Verdict::Inconsistent => vec![],
                Verdict::Undetermined => panic!("undetermined"),
            };
            got.sort();
            expected.sort();
            assert_eq!(got, expected);
        }
    }

    #[test]
    fn barrett_matches_the_hardware_remainder() {
        let mut x = 0x0123_4567_89ab_cdefu64;
        for p in [2u64, 3, 31, 65_521, 2_147_483_647, 4_294_967_291] {
            let fp = Barrett::new(p);
            for probe in [0, 1, p - 1, p, p + 1, p * p - 1, u64::MAX, u64::MAX - 1] {
                assert_eq!(fp.reduce(probe), probe % p, "{probe} mod {p}");
            }
            for _ in 0..10_000 {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                assert_eq!(fp.reduce(x), x % p, "{x} mod {p}");
            }
        }
    }

    /// The blocked `D − C·B'` equals the product computed entry by entry,
    /// across tile boundaries, late-starting `B'` rows and several blocks.
    #[test]
    fn blocked_pair_reduction_matches_direct_product() {
        let mut x = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for p in [31u64, 65_521] {
            let fp = Barrett::new(p);
            for (n_red, n_free, n_pairs) in [(3, 5, 2), (40, 300, 70), (90, 600, 130)] {
                // reducers lead columns 0..n_red; the free columns follow
                let n_cols = n_red + n_free;
                let reducer_at: Vec<u32> = (0..n_cols)
                    .map(|c| if c < n_red { c as u32 } else { u32::MAX })
                    .collect();
                let free_index: Vec<u32> = (0..n_cols)
                    .map(|c| {
                        if c < n_red {
                            u32::MAX
                        } else {
                            (c - n_red) as u32
                        }
                    })
                    .collect();
                let bstart: Vec<usize> = (0..n_red).map(|_| next() as usize % n_free).collect();
                let bprime: Vec<Vec<u32>> = bstart
                    .iter()
                    .map(|&b| {
                        (0..n_free)
                            .map(|i| if i < b { 0 } else { (next() % p) as u32 })
                            .collect()
                    })
                    .collect();
                let mut pair_rows: Vec<Vec<(u32, u64)>> = Vec::new();
                for _ in 0..n_pairs {
                    let mut row = Vec::new();
                    for c in 0..n_cols {
                        if next() % 3 == 0 {
                            row.push((c as u32, 1 + next() % (p - 1)));
                        }
                    }
                    pair_rows.push(row);
                }
                let got = reduce_pairs_blocked(
                    &pair_rows,
                    &bprime,
                    &bstart,
                    &reducer_at,
                    &free_index,
                    n_free,
                    fp,
                    None,
                )
                .unwrap();
                for (r, row) in pair_rows.iter().zip(&got) {
                    let mut want = vec![0u64; n_free];
                    for &(c, v) in r {
                        let c = c as usize;
                        if c >= n_red {
                            want[c - n_red] = (want[c - n_red] + v) % p;
                        } else {
                            for (w, &b) in want.iter_mut().zip(&bprime[c]) {
                                *w = (*w + (p - v) * u64::from(b)) % p;
                            }
                        }
                    }
                    let row: Vec<u64> = row.iter().map(|&v| u64::from(v)).collect();
                    assert_eq!(row, want, "p={p} n_red={n_red} n_free={n_free}");
                }
            }
        }
    }

    /// The column-tiled `B'` build gives the row build's `B'` for any
    /// tiling, on random monic echelon reducer sets.
    #[test]
    fn bprime_tiled_matches_row_build() {
        let mut s = 0x2545_f491_4f6c_dd1du64;
        let mut rnd = move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s
        };
        for &p in &[31u64, 65521] {
            let fp = Barrett::new(p);
            for &(n_cols, density) in &[(40usize, 3u64), (300, 5), (700, 9)] {
                // reducers led by a random half of the columns, monic, with
                // random entries to the right of the lead
                let leads: Vec<usize> = (0..n_cols).filter(|_| rnd() % 2 == 0).collect();
                let reducers: Vec<Vec<(u32, u64)>> = leads
                    .iter()
                    .map(|&l| {
                        let mut r = vec![(l as u32, 1u64)];
                        for c in l + 1..n_cols {
                            if rnd() % density == 0 {
                                r.push((c as u32, 1 + rnd() % (p - 1)));
                            }
                        }
                        r
                    })
                    .collect();
                const NONE: u32 = u32::MAX;
                let mut reducer_at = vec![NONE; n_cols];
                for (k, r) in reducers.iter().enumerate() {
                    reducer_at[r[0].0 as usize] = k as u32;
                }
                let free_cols: Vec<usize> =
                    (0..n_cols).filter(|&c| reducer_at[c] == NONE).collect();
                let n_free = free_cols.len();
                let mut free_index = vec![NONE; n_cols];
                for (i, &c) in free_cols.iter().enumerate() {
                    free_index[c] = i as u32;
                }
                let bstart: Vec<usize> = reducers
                    .iter()
                    .map(|r| free_cols.partition_point(|&c| c <= r[0].0 as usize))
                    .collect();
                let mut order: Vec<usize> = (0..reducers.len()).collect();
                order.sort_unstable_by_key(|&k| std::cmp::Reverse(reducers[k][0].0));
                let mut position = vec![0usize; reducers.len()];
                for (pos, &k) in order.iter().enumerate() {
                    position[k] = pos;
                }
                // the row build, one reducer at a time, exact mod p
                let mut want: Vec<Vec<u32>> = vec![Vec::new(); reducers.len()];
                for &k in &order {
                    let mut acc = vec![0u64; n_free];
                    for &(c, v) in &reducers[k][1..] {
                        let fi = free_index[c as usize];
                        if fi != NONE {
                            acc[fi as usize] = (acc[fi as usize] + v) % p;
                        } else {
                            let j = reducer_at[c as usize] as usize;
                            for (x, &y) in acc.iter_mut().zip(&want[j]) {
                                *x = (*x + (p - v) * u64::from(y)) % p;
                            }
                        }
                    }
                    want[k] = acc.into_iter().map(|x| x as u32).collect();
                }
                for tiles in [1usize, 2, 3, 7] {
                    let got = bprime_tiled(
                        &reducers,
                        &reducer_at,
                        &free_index,
                        &bstart,
                        &order,
                        &position,
                        n_free,
                        fp,
                        None,
                        tiles,
                    )
                    .unwrap();
                    assert_eq!(got, want, "p={p} cols={n_cols} tiles={tiles}");
                }
                // the column-tiled finish of one row block, against the
                // rows finished before it
                let block_start = order.len().saturating_sub(64) / 2;
                let block: Vec<usize> =
                    order[block_start..(block_start + 64).min(order.len())].to_vec();
                let partial: Vec<(Vec<u64>, usize, Vec<(usize, u64)>)> = block
                    .iter()
                    .map(|&k| {
                        let mut acc = vec![0u64; n_free];
                        let mut later = Vec::new();
                        for &(c, v) in &reducers[k][1..] {
                            let fi = free_index[c as usize];
                            if fi != NONE {
                                acc[fi as usize] = (acc[fi as usize] + v) % p;
                            } else {
                                let j = reducer_at[c as usize] as usize;
                                if position[j] < block_start {
                                    for (x, &y) in acc.iter_mut().zip(&want[j]) {
                                        *x = (*x + (p - v) * u64::from(y)) % p;
                                    }
                                } else {
                                    later.push((j, v));
                                }
                            }
                        }
                        (acc, 0, later)
                    })
                    .collect();
                for threads in [1usize, 2, 3, 4] {
                    let segs = finish_block_tiled(
                        &partial,
                        &bstart,
                        &position,
                        block_start,
                        n_free,
                        fp,
                        lazy_simd_kind(),
                        threads,
                    );
                    for (bi, &k) in block.iter().enumerate() {
                        let mut row = Vec::new();
                        for ((a, b), seg) in &segs {
                            let w = *b - *a;
                            row.extend_from_slice(&seg[bi * w..(bi + 1) * w]);
                        }
                        assert_eq!(row, want[k], "block p={p} cols={n_cols} threads={threads}");
                    }
                }
            }
        }
    }

    #[test]
    fn mem_fused_apply_matches_sequential() {
        let mut x = 0x5eed_f00d_1234_5678u64;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let p = 65521u64;
        for len in [1usize, 7, 8, 9, 31, 64, 257] {
            for n in 1..=MEM_K {
                let rows: Vec<Vec<u32>> = (0..n)
                    .map(|_| (0..len).map(|_| (next() % p) as u32).collect())
                    .collect();
                let start: Vec<usize> = (0..n).map(|_| (next() as usize) % len).collect();
                let f: Vec<u64> = (0..n).map(|_| next() % p).collect();
                let base: Vec<u64> = (0..len).map(|_| next() % p).collect();
                for lo in [0usize, len / 3] {
                    let hi = len - len / 4;
                    for simd in [0u8, lazy_simd_kind()] {
                        let mut want = base.clone();
                        for t in 0..n {
                            let a = start[t].max(lo);
                            if a < hi {
                                add_lazy_range(&mut want, &rows[t], a, hi, f[t], 0);
                            }
                        }
                        let mut got = base.clone();
                        let mut g = MemGroup::new();
                        for t in 0..n {
                            g.push(&rows[t], start[t], f[t]);
                        }
                        g.flush(&mut got, lo, hi, simd);
                        assert_eq!(got, want, "len {len} n {n} lo {lo} simd {simd}");
                    }
                }
            }
        }
    }

    #[test]
    fn narrow_accumulators_match_wide_rref() {
        let mut x = 0x0fed_cba9_8765_4321u64;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for p in [2u64, 3, 29, 53, 101, 251, 4093] {
            let fp = Barrett::new(p);
            let narrow = Barrett32::new(p);
            // the 32-bit reduction holds on every u32, not only on p(p-1)
            for probe in [0u32, 1, u32::MAX, u32::MAX - 1, 1 << 31] {
                assert_eq!(narrow.reduce(probe) as u64, probe as u64 % p, "p={p}");
            }
            for _ in 0..10_000 {
                let probe = next() as u32;
                assert_eq!(narrow.reduce(probe) as u64, probe as u64 % p, "p={p}");
            }
            let interval = narrow_acc_interval_for(p);
            assert!(interval.is_some_and(|k| k >= 256), "p={p}");
            for every in [1usize, 2, 7, interval.unwrap()] {
                for (rows, cols) in [(1, 1), (7, 9), (20, 15), (40, 33), (64, 70)] {
                    let mut wide: Vec<Vec<u64>> = (0..rows)
                        .map(|_| (0..cols).map(|_| next() % p).collect())
                        .collect();
                    let mut narrow_rows: Vec<Vec<u32>> = wide
                        .iter()
                        .map(|row| row.iter().map(|&v| v as u32).collect())
                        .collect();
                    let want = rref(&mut wide, fp, None).unwrap();
                    let got =
                        rref32_deferred_n32(&mut narrow_rows, narrow, fp, None, every).unwrap();
                    assert_eq!(got, want, "p={p} every={every} {rows}x{cols}");
                    let widened: Vec<Vec<u64>> = narrow_rows
                        .into_iter()
                        .map(|row| row.into_iter().map(u64::from).collect())
                        .collect();
                    assert_eq!(widened, wide, "p={p} every={every} {rows}x{cols}");
                }
            }
        }
        assert_eq!(narrow_acc_interval_for(4099), None);
        assert_eq!(narrow_acc_interval_for(65_521), None);
    }

    #[test]
    fn narrow_arithmetic_matches_wide_rref() {
        let mut x = 0x0123_4567_89ab_cdefu64;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for p in [2u64, 3, 29, 31, 101, 65_521] {
            let fp = Barrett::new(p);
            let narrow = Barrett32::new(p);
            let max_update = (p * (p - 1)) as u32;
            for probe in [0, 1, (p - 1) as u32, p as u32, max_update - 1] {
                assert_eq!(narrow.reduce(probe) as u64, fp.reduce(probe as u64));
            }
            for _ in 0..10_000 {
                let probe = (next() % p.saturating_mul(p - 1)) as u32;
                assert_eq!(narrow.reduce(probe) as u64, probe as u64 % p);
            }
            for (rows, cols) in [(1, 1), (7, 9), (20, 15), (25, 40)] {
                let mut wide: Vec<Vec<u64>> = (0..rows)
                    .map(|_| (0..cols).map(|_| next() % p).collect())
                    .collect();
                let mut narrow_rows: Vec<Vec<u32>> = wide
                    .iter()
                    .map(|row| row.iter().map(|&v| v as u32).collect())
                    .collect();
                let mut deferred_rows = narrow_rows.clone();
                let want = rref(&mut wide, fp, None).unwrap();
                let got = rref32(&mut narrow_rows, narrow, None).unwrap();
                let got_deferred = rref32_deferred(&mut deferred_rows, narrow, fp, None).unwrap();
                assert_eq!(got, want, "p={p}, shape={rows}x{cols}");
                assert_eq!(got_deferred, want, "deferred p={p}, shape={rows}x{cols}");
                let widened: Vec<Vec<u64>> = narrow_rows
                    .into_iter()
                    .map(|row| row.into_iter().map(u64::from).collect())
                    .collect();
                assert_eq!(widened, wide, "p={p}, shape={rows}x{cols}");
                let widened_deferred: Vec<Vec<u64>> = deferred_rows
                    .into_iter()
                    .map(|row| row.into_iter().map(u64::from).collect())
                    .collect();
                assert_eq!(
                    widened_deferred, wide,
                    "deferred p={p}, shape={rows}x{cols}"
                );
            }
        }
    }

    #[test]
    fn reduce_chunk_gemm_matches_lazy_on_ntt_prime() {
        // Direct A/B of the blocked GEMM helper against per-row `reduce_lazy_by`
        // on p = 786433 (exact-f64 GEMM prime used by E2LOCMS45).
        let p = 786_433u64;
        assert!(super::super::fp_gemm::supports_f64_gemm(p));
        let fp = Barrett::new(p);
        let simd = lazy_simd_kind();
        let mut x = 0xC0FF_EE00_D15C_AFE1u64;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for (n_piv, n_rows, n_cols) in [(12usize, 16usize, 96usize), (24, 32, 128), (40, 48, 160)] {
            let mut known: Vec<(usize, Vec<u32>)> = Vec::with_capacity(n_piv);
            for j in 0..n_piv {
                let c = j * (n_cols / n_piv);
                let mut row = vec![0u32; n_cols];
                row[c] = 1;
                for t in (c + 1)..n_cols {
                    row[t] = (next() % p) as u32;
                }
                // Zero earlier pivot columns (forward-elim shape).
                for &(pc, _) in &known {
                    row[pc] = 0;
                }
                known.push((c, row));
            }
            let sources: Vec<Vec<u32>> = (0..n_rows)
                .map(|_| (0..n_cols).map(|_| (next() % p) as u32).collect())
                .collect();
            let gemm = reduce_chunk_by_known_gemm(&sources, &known, fp);
            let lazy: Vec<(Vec<u64>, usize)> = sources
                .iter()
                .map(|s| {
                    let mut acc: Vec<u64> = s.iter().copied().map(u64::from).collect();
                    let mut pending = 0usize;
                    reduce_lazy_by(&mut acc, &known, fp, simd, &mut pending);
                    normalize_lazy(&mut acc, fp);
                    (acc, 0usize)
                })
                .collect();
            assert_eq!(
                gemm.len(),
                lazy.len(),
                "row count {n_piv}/{n_rows}x{n_cols}"
            );
            for (i, ((ga, _), (la, _))) in gemm.iter().zip(lazy.iter()).enumerate() {
                assert_eq!(ga, la, "row {i} piv={n_piv} {n_rows}x{n_cols}");
            }
        }
    }

    #[test]
    fn narrow_f4_matches_wide_basis() {
        let monomials = [
            vec![0, 0, 0],
            vec![1, 0, 0],
            vec![0, 1, 0],
            vec![0, 0, 1],
            vec![2, 0, 0],
            vec![0, 2, 0],
            vec![0, 0, 2],
            vec![1, 1, 0],
            vec![1, 0, 1],
            vec![0, 1, 1],
        ];
        let mut seed = 0x5eed_2026_u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for p in [29u64, 31, 65_521] {
            let sys: Vec<Poly> = (0..3)
                .map(|_| monomials.iter().map(|m| (m.clone(), next() % p)).collect())
                .collect();
            let opts = F4Options::new(Ordering::Grevlex, 6);
            let wide = f4_with_arithmetic(&sys, 3, p, &opts, 0, VisitAccount::Off, TraceMode::Off);
            let narrow =
                f4_with_arithmetic(&sys, 3, p, &opts, 1, VisitAccount::Off, TraceMode::Off);
            let deferred =
                f4_with_arithmetic(&sys, 3, p, &opts, 2, VisitAccount::Off, TraceMode::Off);
            assert_eq!(narrow.basis, wide.basis, "p={p}");
            assert_eq!(narrow.steps, wide.steps, "p={p}");
            assert_eq!(
                (narrow.max_rows, narrow.max_cols),
                (wide.max_rows, wide.max_cols)
            );
            assert_eq!(narrow.inconsistent, wide.inconsistent, "p={p}");
            assert_eq!(deferred.basis, wide.basis, "deferred p={p}");
            assert_eq!(deferred.steps, wide.steps, "deferred p={p}");
            assert_eq!(
                (deferred.max_rows, deferred.max_cols),
                (wide.max_rows, wide.max_cols),
                "deferred p={p}"
            );
            assert_eq!(deferred.inconsistent, wide.inconsistent, "deferred p={p}");
        }
    }

    /// `S(f, g)` of two monic polynomials.
    fn spoly(f: &Poly, g: &Poly, p: u64, ord: Ordering) -> Poly {
        let l: Vec<u32> = f[0].0.iter().zip(&g[0].0).map(|(a, b)| *a.max(b)).collect();
        let mut terms: Vec<(Vec<u32>, u64)> = Vec::new();
        for (h, sign) in [(f, 1), (g, p - 1)] {
            for (e, c) in h {
                let em = e
                    .iter()
                    .zip(&l)
                    .zip(&h[0].0)
                    .map(|((x, a), b)| x + a - b)
                    .collect();
                terms.push((em, mulmod(*c, sign, p)));
            }
        }
        let mut map: BTreeMap<Vec<u32>, u64> = BTreeMap::new();
        for (e, c) in terms {
            let v = map.entry(e).or_insert(0);
            *v = (*v + c) % p;
        }
        let mut out: Poly = map.into_iter().filter(|(_, c)| *c != 0).collect();
        out.sort_by(|(a, _), (b, _)| cmp_monomial(b, a, ord));
        out
    }

    #[test]
    fn basis_from_the_parallel_path_is_a_reduced_groebner_basis() {
        // six random quadrics in six unknowns over F_65521: the larger
        // steps exceed `PAR_WORK` and run the row reductions in parallel
        let (n, p, ord) = (6usize, 65_521u64, Ordering::Grevlex);
        let mut seed = 0x0bad_c0de_1234_5678u64;
        let mut rnd = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed % p
        };
        let mut monos: Vec<Vec<u32>> = Vec::new();
        for m in 0u32..(3u32.pow(n as u32)) {
            let e: Vec<u32> = (0..n).map(|i| (m / 3u32.pow(i as u32)) % 3).collect();
            if e.iter().sum::<u32>() <= 2 {
                monos.push(e);
            }
        }
        let sys: Vec<Poly> = (0..n)
            .map(|_| monos.iter().map(|m| (m.clone(), rnd())).collect())
            .collect();
        let r = f4(&sys, n, p, &F4Options::new(ord, 20));
        assert!(!r.inconsistent && !r.timed_out);
        assert_eq!(r.pairs_above_bound, 0);
        assert!(r.max_rows * r.max_cols > PAR_WORK, "not the parallel path");
        let g = &r.basis;
        for f in &sys {
            assert!(reduce(&normalise(f, p, ord), g, p, ord).is_empty());
        }
        for i in 0..g.len() {
            for j in i + 1..g.len() {
                let s = spoly(&g[i], &g[j], p, ord);
                assert!(reduce(&s, g, p, ord).is_empty(), "S({i}, {j})");
            }
            // reduced: no term of g[i] is divisible by another leading monomial
            for (e, _) in &g[i] {
                for (j, h) in g.iter().enumerate() {
                    assert!(
                        j == i || !divides(&h[0].0, e),
                        "g[{i}] not reduced by g[{j}]"
                    );
                }
            }
        }
    }
}

#[cfg(test)]
mod degree_bound_solve_tests {
    use super::tests::poly;
    use super::*;

    /// `{x³ + 1, xy − 1, x + y}` over `F_5` is inconsistent (x + y = 0 and
    /// xy = 1 force x² = −1, so x⁴ = 1 and x³ + 1 = x⁻¹ + 1 ≠ 0 for every
    /// root of x² + 1, i.e. x ∈ {2, 3}).  At degree bound 2 the step finds
    /// x² + 1, retires x³ + 1, and drops their degree-3 pair: the truncated
    /// basis no longer generates the input ideal, so a solver that trusts
    /// it reports solutions of a system that has none.
    #[test]
    fn truncated_run_must_not_certify_solutions() {
        let p = 5;
        let f = poly(&[(&[3, 0], 1), (&[0, 0], 1)]); // x³ + 1
        let g = poly(&[(&[1, 1], 1), (&[0, 0], p - 1)]); // xy − 1
        let h = poly(&[(&[1, 0], 1), (&[0, 1], 1)]); // x + y
        let sys = [f, g, h];
        let r = f4(&sys, 2, p, &F4Options::new(Ordering::Grevlex, 2));
        assert!(
            r.pairs_above_bound > 0,
            "the counterexample needs a dropped pair"
        );
        let s = solve(&sys, 2, p, &F4Options::new(Ordering::Grevlex, 2));
        assert!(
            matches!(s.verdict, Verdict::Inconsistent),
            "{:?}",
            s.verdict
        );
        assert_eq!(
            s.candidates_rejected, 2,
            "both spurious roots x ∈ {{2, 3}} are dropped"
        );
        // With a sufficient bound the verdict is exact.
        let s = solve(&sys, 2, p, &F4Options::new(Ordering::Grevlex, 8));
        assert!(
            matches!(s.verdict, Verdict::Inconsistent),
            "{:?}",
            s.verdict
        );
    }
}

#[cfg(test)]
mod progress_observer_tests {
    use super::*;
    #[test]
    fn observing_and_nested_observers_preserve_the_basis_and_restore_scope() {
        let input = vec![
            normalise(&[(vec![2, 0], 1), (vec![0, 1], 4)], 5, Ordering::Grevlex),
            normalise(&[(vec![1, 1], 1), (vec![0, 0], 4)], 5, Ordering::Grevlex),
        ];
        let opts = F4Options::new(Ordering::Grevlex, 8);
        let reference = f4(&input, 2, 5, &opts);
        let (outer, outer_rx) = std::sync::mpsc::channel();
        let (inner, inner_rx) = std::sync::mpsc::channel();
        let observed = observe_progress(outer, || {
            observe_progress(inner, || {
                let _ = f4(&input, 2, 5, &opts);
            });
            f4(&input, 2, 5, &opts)
        });
        assert_eq!(reference.basis, observed.basis);
        assert_eq!(reference.solving_degree_max, observed.solving_degree_max);
        assert_eq!(reference.degree_reached, observed.degree_reached);
        for events in [
            outer_rx.into_iter().collect::<Vec<_>>(),
            inner_rx.into_iter().collect::<Vec<_>>(),
        ] {
            assert_eq!(events.first().unwrap().event, "begin");
            assert_eq!(events.last().unwrap().event, "complete");
            assert!(events.iter().any(|e| e.event == "matrix"));
        }
        let _ = f4(&input, 2, 5, &opts);
    }
    #[test]
    fn observer_is_restored_after_unwind() {
        let (tx, rx) = std::sync::mpsc::channel();
        let result =
            std::panic::catch_unwind(|| observe_progress(tx, || panic!("observer scope control")));
        assert!(result.is_err());
        assert!(rx.recv().is_err());
        let _ = f4(
            &[normalise(&[(vec![1], 1)], 3, Ordering::Grevlex)],
            1,
            3,
            &F4Options::new(Ordering::Grevlex, 2),
        );
    }
}

/// `interreduce`, `autoreduce` and `normalise` on packed monomials and sorted
/// terms, against the exponent-vector and ordered-map code they replace.
#[cfg(test)]
mod packed_set_tests {
    use super::tests::poly;
    use super::*;
    use std::collections::BTreeMap;
    use std::hash::Hasher;

    /// A small deterministic generator.
    struct Xs(u64);

    impl Xs {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }
    }

    /// Every exponent vector of total degree at most `d` in `n` variables.
    fn monomials_up_to(n: usize, d: u32) -> Vec<Vec<u32>> {
        fn go(k: usize, left: u32, cur: &mut Vec<u32>, out: &mut Vec<Vec<u32>>) {
            if k == cur.len() {
                out.push(cur.clone());
                return;
            }
            for e in 0..=left {
                cur[k] = e;
                go(k + 1, left - e, cur, out);
            }
            cur[k] = 0;
        }
        let mut out = Vec::new();
        go(0, d, &mut vec![0; n], &mut out);
        out
    }

    /// `m` dense random polynomials of degree at most `d` in `n` variables.
    fn random_dense(n: usize, m: usize, d: u32, p: u64, rng: &mut Xs) -> Vec<Poly> {
        let monos = monomials_up_to(n, d);
        (0..m)
            .map(|_| {
                let f: Vec<_> = monos.iter().map(|e| (e.clone(), rng.below(p))).collect();
                normalise(&f, p, Ordering::Grevlex)
            })
            .collect()
    }

    #[test]
    fn packed_monomials_behave_like_exponent_vectors() {
        let mut rng = Xs(0xfeed_beef);
        for n in [1usize, 2, 3, 7, 8, 9, 12, 15, 16] {
            let mono = |rng: &mut Xs, top: u64| -> Vec<u32> {
                (0..n).map(|_| rng.below(top) as u32).collect()
            };
            for _ in 0..400 {
                // small exponents, so that equal and dividing pairs occur
                let (a, b) = (mono(&mut rng, 4), mono(&mut rng, 4));
                let (pa, pb) = (set_pack(&a).unwrap(), set_pack(&b).unwrap());
                assert_eq!(unpack(pa, n), a);
                assert_eq!(set_degree(pa), total_degree(&a));
                assert_eq!(packed_divides(pa, pb), divides(&a, &b), "{a:?} | {b:?}");
                assert!(!packed_divides(SET_NEVER, pa));
                let prod: Vec<u32> = a.iter().zip(&b).map(|(x, y)| x + y).collect();
                assert_eq!(set_mul(pa, pb), Some(set_pack(&prod).unwrap()));
                if divides(&a, &b) {
                    let q: Vec<u32> = b.iter().zip(&a).map(|(x, y)| x - y).collect();
                    assert_eq!(pb - pa, set_pack(&q).unwrap());
                }
                for ord in [Ordering::Lex, Ordering::Grlex, Ordering::Grevlex] {
                    // the key sorts ascending where cmp_monomial sorts descending
                    assert_eq!(
                        set_order_key(ord, pa).cmp(&set_order_key(ord, pb)),
                        cmp_monomial(&b, &a, ord),
                        "{ord:?}: {a:?} vs {b:?}"
                    );
                    assert_eq!(set_from_order_key(ord, set_order_key(ord, pa)), pa);
                }
            }
            // exponents up to 127 pack, with the degree up to 16 · 127
            let top = vec![127u32; n];
            let ptop = set_pack(&top).unwrap();
            assert_eq!(unpack(ptop, n), top);
            assert_eq!(set_degree(ptop), 127 * n as u32);
            assert!(packed_divides(ptop, ptop));
            assert!(!packed_divides(SET_NEVER, ptop));
            // and the first that does not
            let mut over = vec![0u32; n];
            over[n - 1] = 128;
            assert_eq!(set_pack(&over), None);
            assert_eq!(set_mul(ptop, set_pack(&vec![1; n]).unwrap()), None);
            assert_eq!(
                set_mul(
                    set_pack(&vec![64; n]).unwrap(),
                    set_pack(&vec![64; n]).unwrap()
                ),
                None
            );
            let mut small = vec![0u32; n];
            small[0] = 64;
            assert!(set_mul(set_pack(&small).unwrap(), set_pack(&small).unwrap()).is_none());
            small[0] = 63;
            assert!(set_mul(set_pack(&small).unwrap(), set_pack(&small).unwrap()).is_some());
        }
        assert_eq!(set_pack(&[0; 17]), None);
        assert_eq!(set_pack(&[0; 16]), Some(0));
        // the hasher the work map uses spreads neighbouring monomials
        let mut seen = HashSet::new();
        for a in 0..8u32 {
            for b in 0..8u32 {
                for c in 0..8u32 {
                    let mut h = PackedHasher::default();
                    h.write_u128(set_pack(&[a, b, c, 0, 0, 0, 0, 0, 0]).unwrap());
                    seen.insert(h.finish() & 0x3ff);
                }
            }
        }
        // 512 keys into 1024 buckets: a random function leaves about 403
        assert!(
            seen.len() > 340,
            "{} of 512 monomials hash apart",
            seen.len()
        );
    }

    #[test]
    fn first_divisor_skips_only_the_skipped() {
        let lm = |e: &[u32]| set_pack(e).unwrap();
        let lms = [
            lm(&[2, 0]),
            SET_NEVER,
            lm(&[1, 0]),
            lm(&[1, 1]),
            lm(&[0, 0]),
        ];
        let x = lm(&[1, 1]);
        assert_eq!(first_divisor(&lms, usize::MAX, x), Some(2));
        assert_eq!(first_divisor(&lms, 2, x), Some(3));
        assert_eq!(first_divisor(&lms, 3, x), Some(2));
        assert_eq!(first_divisor(&lms, 4, x), Some(2));
        assert_eq!(first_divisor(&lms, 5, x), Some(2));
        assert_eq!(first_divisor(&lms[..3], 2, lm(&[0, 5])), None);
        assert_eq!(first_divisor(&lms, 4, lm(&[0, 5])), None);
        assert_eq!(first_divisor(&[], 0, x), None);
    }

    /// Elimination by a pivot's non-zero list is the elimination by the
    /// pivot row: same entries, same row operations.
    #[test]
    fn sparse_pivot_elimination_matches_the_dense_scan() {
        use rand::{Rng, SeedableRng};
        let mut rng = rand::rngs::StdRng::seed_from_u64(23);
        for &p in &[786_433u64, 65_521, 4_294_967_291] {
            let fp = Barrett::new(p);
            for round in 0..60 {
                let n = 40 + round * 3;
                let col = rng.gen_range(0..8usize);
                let density = [0.02, 0.1, 0.24, 0.5][round % 4];
                let mut pivot: Vec<u64> = (0..n)
                    .map(|_| {
                        if rng.gen_bool(density) {
                            rng.gen_range(1..p)
                        } else {
                            0
                        }
                    })
                    .collect();
                pivot[col] = 1;
                let row: Vec<u64> = (0..n).map(|_| rng.gen_range(0..p)).collect();
                let mut dense = row.clone();
                let ops = eliminate(&mut dense, &pivot, col, fp);
                match sparse_tail(&pivot, col) {
                    Some(nz) => {
                        let mut sparse = row.clone();
                        assert_eq!(eliminate_sparse(&mut sparse, &nz, col, fp), ops);
                        assert_eq!(sparse, dense, "p = {p}, density {density}");
                    }
                    None => {
                        let nnz = pivot[col..].iter().filter(|&&y| y != 0).count();
                        assert!(pivot.len() - col < 32 || nnz * 4 > pivot.len() - col);
                    }
                }
            }
        }
    }

    /// The half-word divisibility scan agrees with [`packed_divides`] on
    /// random leads (exponents up to 127, bytes of both halves, and
    /// `SET_NEVER`) and every `skip`.
    #[test]
    fn first_divisor_agrees_with_packed_divides() {
        use rand::{Rng, SeedableRng};
        let mut rng = rand::rngs::StdRng::seed_from_u64(17);
        for round in 0..200 {
            let max = [1u32, 2, 3, 127][round % 4];
            let word = |rng: &mut rand::rngs::StdRng| {
                let e: Vec<u32> = (0..16).map(|_| rng.gen_range(0..=max)).collect();
                set_pack(&e).unwrap()
            };
            let mut lms: Vec<u128> = (0..40).map(|_| word(&mut rng)).collect();
            lms[rng.gen_range(0..40)] = SET_NEVER;
            for _ in 0..40 {
                let x = word(&mut rng);
                for skip in [0, 3, 17, 39, 40, usize::MAX] {
                    let cut = skip.min(lms.len());
                    let want = (0..lms.len())
                        .filter(|&i| i != cut)
                        .find(|&i| packed_divides(lms[i], x));
                    assert_eq!(first_divisor(&lms, skip, x), want);
                }
            }
        }
    }

    /// Reduction by a set with its monomials packed against the vector one,
    /// for sets that reduce a good deal (multiples of one another).
    #[test]
    fn first_alive_divisor_matches_the_u128_scan() {
        let mut rng = Xs(0x5eed_0fd1_d1d0_u64);
        for n in 1usize..=15 {
            let guard = (0..n).fold(0u128, |g, i| g | 0x80u128 << (8 * i));
            let mono = |rng: &mut Xs, top: u64| {
                (0..n).fold(0u128, |a, i| a | ((rng.below(top) as u128) << (8 * i)))
            };
            for len in [0usize, 1, 3, 4, 5, 9, 31] {
                let lms: Vec<u128> = (0..len).map(|_| mono(&mut rng, 3)).collect();
                for _ in 0..200 {
                    let m = mono(&mut rng, 6);
                    let want = lms.iter().position(|&a| ((m | guard) - a) & guard == guard);
                    assert_eq!(first_alive_divisor(&lms, guard, m), want, "n={n} len={len}");
                }
            }
        }
    }

    #[test]
    fn diverged_replays_record_and_follow_branches() {
        let mut rng = Xs(0x0b5a_2c11_7e57_0001);
        let (n, p) = (3usize, 31u64);
        let monos = monomials_up_to(n, 2);
        // dense quadrics, some with middle coefficients forced to zero:
        // the input leading monomials stay, later steps can differ
        let system = |rng: &mut Xs, zeros: &[usize]| -> Vec<Poly> {
            (0..n)
                .map(|k| {
                    let f: Vec<_> = monos
                        .iter()
                        .enumerate()
                        .map(|(i, m)| {
                            let c = if k == 0 && i > 0 && zeros.contains(&i) {
                                0
                            } else {
                                1 + rng.below(p - 1)
                            };
                            (m.clone(), c)
                        })
                        .filter(|(_, c)| *c != 0)
                        .collect();
                    normalise(&f, p, Ordering::Grevlex)
                })
                .collect()
        };
        let opts = F4Options::new(Ordering::Grevlex, 10);
        let (_, trace) = f4_record(&system(&mut rng, &[]), n, p, &opts);
        let mut followed = 0;
        for t in 0..60 {
            let zeros = [1 + t % 7, 2 + (t * 3) % 7];
            let sys = system(&mut rng, &zeros);
            let plain = f4(&sys, n, p, &opts);
            let first = f4_replay(&sys, n, p, &opts, &trace);
            if !first.trace_mismatch {
                assert_eq!(first.basis, plain.basis, "system {t}");
                continue;
            }
            if !trace_growth() {
                continue; // another test turned recording off
            }
            // the same system again: the branch its first replay recorded
            // (unless this step's branches are full) takes it to the end
            let second = f4_replay(&sys, n, p, &opts, &trace);
            if !second.trace_mismatch {
                followed += 1;
                assert_eq!(second.basis, plain.basis, "system {t}, on its branch");
            }
        }
        if trace_growth() {
            assert!(followed > 0, "no replay followed a branch");
        }
    }

    #[test]
    fn frozen_replay_steps_match_fresh_ones() {
        let mut rng = Xs(0x7eed_f00d_1234_5678);
        let (n, p) = (3usize, 53u64);
        let monos = monomials_up_to(n, 2);
        // dense quadrics: every system has the recorded shape, except those
        // with one coefficient forced to zero (another support)
        let system = |rng: &mut Xs, zero: Option<usize>| -> Vec<Poly> {
            (0..n)
                .map(|k| {
                    let f: Vec<_> = monos
                        .iter()
                        .enumerate()
                        .map(|(i, m)| {
                            let c = if k == 0 && zero == Some(i) {
                                0
                            } else {
                                1 + rng.below(p - 1)
                            };
                            (m.clone(), c)
                        })
                        .filter(|(_, c)| *c != 0)
                        .collect();
                    normalise(&f, p, Ordering::Grevlex)
                })
                .collect()
        };
        let opts = F4Options::new(Ordering::Grevlex, 10);
        let (rec, trace) = f4_record(&system(&mut rng, None), n, p, &opts);
        assert!(!rec.trace_mismatch);
        let before = frozen_steps_total();
        for t in 0..12 {
            let zero = (t % 4 == 3).then_some(1 + t % 3);
            let sys = system(&mut rng, zero);
            let plain = f4(&sys, n, p, &opts);
            // the first replay of a step freezes it, the second reuses it
            let first = f4_replay(&sys, n, p, &opts, &trace);
            let second = f4_replay(&sys, n, p, &opts, &trace);
            assert_eq!(first.basis, second.basis, "system {t}");
            assert_eq!(first.trace_mismatch, second.trace_mismatch, "system {t}");
            if !first.trace_mismatch {
                assert_eq!(first.basis, plain.basis, "system {t}");
            }
        }
        assert!(frozen_steps_total() > before, "no step was reused");
    }

    #[test]
    fn mono_table_interns_like_a_map() {
        let mut rng = Xs(0x0bad_cafe_dead_beef);
        let mut t = MonoTable::with_capacity(4);
        let mut m: std::collections::HashMap<u128, u32> = Default::default();
        for _ in 0..20_000 {
            // small packed monomials in 6 fields, many repeats
            let x = (0..6).fold(0u128, |a, i| a | ((rng.below(5) as u128) << (8 * i)));
            let next = m.len() as u32;
            let want = *m.entry(x).or_insert(next);
            assert_eq!(t.get_or_insert(x, next), want);
        }
        assert_eq!(t.len, m.len());
    }

    #[test]
    fn packed_linear_interreduction_matches_the_vector_path() {
        let mut rng = Xs(0x2468_ace0_1357_9bdf);
        for (n, p) in [(3usize, 31u64), (4, 53), (5, 65_521), (6, 251)] {
            for _ in 0..6 {
                let monos = monomials_up_to(n, 3);
                let gens: Vec<Poly> = (0..n + 1)
                    .map(|_| {
                        let k = 3 + rng.below(6) as usize;
                        let f: Vec<_> = (0..k)
                            .map(|_| {
                                (
                                    monos[rng.below(monos.len() as u64) as usize].clone(),
                                    1 + rng.below(p - 1),
                                )
                            })
                            .collect();
                        normalise(&f, p, Ordering::Grevlex)
                    })
                    .filter(|f| !f.is_empty())
                    .collect();
                // the reduced basis with tails left unreduced (F4's alive
                // basis before its final interreduction): g_i = f_i + c f_j
                // for an element f_j of smaller leading monomial keeps every
                // leading monomial, so the interreduction must give back
                // the reduced basis
                let basis = f4(&gens, n, p, &F4Options::new(Ordering::Grevlex, 10)).basis;
                let mut raw = basis.clone();
                for i in 1..raw.len() {
                    let j = rng.below(i as u64) as usize;
                    let c = 1 + rng.below(p - 1);
                    let mut g = basis[i].clone();
                    g.extend(basis[j].iter().map(|(e, v)| (e.clone(), v * c % p)));
                    raw[i] = normalise(&g, p, Ordering::Grevlex);
                }
                let what = format!("n={n} p={p}");
                let packed = interreduce_linear_with(&raw, n, p, Ordering::Grevlex, true);
                let plain = interreduce_linear_with(&raw, n, p, Ordering::Grevlex, false);
                assert!(packed.is_some(), "linear interreduction declined {what}");
                assert_eq!(packed, plain, "packed vs vector {what}");
                let mut want = basis.clone();
                want.sort_by(|a, b| cmp_monomial(&a[0].0, &b[0].0, Ordering::Grevlex));
                assert_eq!(packed.unwrap(), want, "vs the reduced basis {what}");
                // a generating set that is not a basis: the two paths still
                // build the same matrix
                assert_eq!(
                    interreduce_linear_with(&gens, n, p, Ordering::Grevlex, true),
                    interreduce_linear_with(&gens, n, p, Ordering::Grevlex, false),
                    "generators {what}"
                );
            }
        }
    }

    #[test]
    fn packed_reduction_matches_the_vector_reduction() {
        let mut rng = Xs(0x1357_9bdf_2468_ace0);
        for (n, p, ord) in [
            (4usize, 31u64, Ordering::Grevlex),
            (5, 65_521, Ordering::Grevlex),
            (3, 13, Ordering::Grlex),
            (3, 786_433, Ordering::Lex),
            (3, 4_294_967_291, Ordering::Grevlex),
        ] {
            let monos = monomials_up_to(n, 3);
            let gens: Vec<Poly> = (0..5)
                .map(|_| {
                    let k = 2 + rng.below(5) as usize;
                    let f: Vec<_> = (0..k)
                        .map(|_| {
                            (
                                monos[rng.below(monos.len() as u64) as usize].clone(),
                                1 + rng.below(p - 1),
                            )
                        })
                        .collect();
                    normalise(&f, p, ord)
                })
                .filter(|f| !f.is_empty())
                .collect();
            // the generators and their multiples by the monomials of degree <= 1
            let mut set = gens.clone();
            for f in &gens {
                for m in monomials_up_to(n, 1) {
                    let g: Vec<_> = f
                        .iter()
                        .map(|(e, c)| (e.iter().zip(&m).map(|(a, b)| a + b).collect(), *c))
                        .collect();
                    set.push(normalise(&g, p, ord));
                }
            }
            let what = format!("n={n} p={p} {ord:?}");
            assert_eq!(
                autoreduce_with(&set, p, ord, true),
                autoreduce_with(&set, p, ord, false),
                "autoreduce {what}"
            );
            let basis = f4(&gens, n, p, &F4Options::new(Ordering::Grevlex, 8)).basis;
            if !basis.is_empty() && ord == Ordering::Grevlex {
                assert_eq!(
                    interreduce_with(&basis, p, ord, true),
                    interreduce_with(&basis, p, ord, false),
                    "interreduce {what}"
                );
            }
            // one reduction at a time, skipping each element in turn
            let ps = PackedSet::new(&set).unwrap();
            for i in 0..set.len() {
                assert_eq!(
                    reduce_skipping_packed(&set[i], &set, &ps, i, p, ord).unwrap(),
                    reduce_skipping_vecs(&set[i], &set, i, p, ord),
                    "{what}: element {i}"
                );
            }
            // `make_monic` is what `normalise` leaves to do
            for i in 0..set.len() {
                let r = reduce_skipping_vecs(&set[i], &set, i, p, ord);
                if !r.is_empty() {
                    assert_eq!(make_monic(r.clone(), p), normalise(&r, p, ord), "{what}");
                }
            }
        }
    }

    #[test]
    fn reduction_by_what_does_not_pack_falls_back() {
        let p = 31;
        let ord = Ordering::Grevlex;
        // an exponent above 127 in the set, and in the polynomial reduced
        let set = vec![
            poly(&[(&[130, 0], 1), (&[0, 1], 3)]),
            poly(&[(&[0, 2], 1), (&[0, 0], 5)]),
            poly(&[(&[1, 1], 1), (&[0, 0], 1)]),
        ];
        let ps = PackedSet::new(&set).unwrap();
        assert!(ps.terms[0].is_none() && ps.lms[0] == SET_NEVER);
        assert!(ps.terms[1].is_some());
        let f = poly(&[(&[0, 3], 2), (&[1, 1], 4)]);
        let want = reduce_skipping_vecs(&f, &set, usize::MAX, p, ord);
        assert_eq!(
            reduce_skipping_packed(&f, &set, &ps, usize::MAX, p, ord),
            Some(want)
        );
        let big = poly(&[(&[131, 0], 2)]);
        assert_eq!(
            reduce_skipping_packed(&big, &set, &ps, usize::MAX, p, ord),
            None
        );
        // the dispatcher gives the vector answer
        let mut sets = set.clone();
        sets.push(big);
        let ps = PackedSet::new(&sets).unwrap();
        let last = sets.len() - 1;
        assert_eq!(
            reduce_skipping(&sets, Some(&ps), last, p, ord),
            reduce_skipping_vecs(&sets[last], &sets, last, p, ord)
        );
        assert_eq!(
            autoreduce_with(&sets, p, ord, true),
            autoreduce_with(&sets, p, ord, false)
        );
    }

    /// Polynomials in different numbers of unknowns are not packed at all
    /// (the exponent-vector code compares only what the shorter has): the
    /// result is the vector code's.
    #[test]
    fn a_set_of_mixed_widths_is_not_packed() {
        let p = 31;
        let ord = Ordering::Grevlex;
        let set = vec![
            poly(&[(&[1, 1], 1), (&[0, 0], 1)]),
            poly(&[(&[1, 0, 0], 1), (&[0, 0, 1], 3)]),
        ];
        assert!(PackedSet::new(&set).is_none());
        assert_eq!(
            interreduce_with(&set, p, ord, true),
            interreduce_with(&set, p, ord, false)
        );
        assert_eq!(
            autoreduce_with(&set, p, ord, true),
            autoreduce_with(&set, p, ord, false)
        );
    }

    /// A set element whose lead packs and whose tail does not (under lex a
    /// tail can carry a bigger exponent than the lead) still divides
    /// monomials of the others, so the packed reduction must not pass it by.
    #[test]
    fn an_element_with_an_unpackable_tail_still_reduces_the_others() {
        let p = 31;
        let ord = Ordering::Lex;
        // x·y + z²⁰⁰ and x² + x·y·z, whose term x·y·z is divisible by x·y
        let g = poly(&[(&[1, 1, 0], 1), (&[0, 0, 200], 1)]);
        let h = poly(&[(&[2, 0, 0], 1), (&[1, 1, 1], 1)]);
        let set = vec![g, h];
        let want = interreduce_with(&set, p, ord, false);
        assert!(want.contains(&poly(&[(&[2, 0, 0], 1), (&[0, 0, 201], p - 1)])));
        assert_eq!(interreduce_with(&set, p, ord, true), want);
        assert_eq!(interreduce(&set, p, ord), want);
        assert_eq!(
            autoreduce_with(&set, p, ord, true),
            autoreduce_with(&set, p, ord, false)
        );
    }

    /// Under lex the exponents of a run's basis grow far past the degrees of
    /// the input (here to about 110, in an ordinary dense system with a small
    /// degree bound; one degree more takes them to the thousands, and the
    /// run to minutes), and `f4` ends by interreducing it.  That basis is
    /// interreduced already, so the exponent-vector interreduction leaves it
    /// as it is, and so does the packed one.
    #[test]
    fn lex_bases_with_large_exponents_are_interreduced() {
        let p = 536_870_909;
        let ord = Ordering::Lex;
        let sys = random_dense(4, 5, 2, p, &mut Xs(0xd1ff_000a));
        let r = f4(&sys, 4, p, &F4Options::new(ord, 9));
        let top = r.basis.iter().flatten().flat_map(|(e, _)| e).max();
        assert!(top > Some(&64), "the exponents did not grow: {top:?}");
        assert_eq!(interreduce_with(&r.basis, p, ord, false), r.basis);
        assert_eq!(interreduce_with(&r.basis, p, ord, true), r.basis);
    }

    /// An element that packs only in its lead keeps that lead in the packed
    /// set, where one whose lead does not pack has none.
    #[test]
    fn a_lead_that_packs_is_kept_when_the_tail_does_not() {
        let set = vec![
            poly(&[(&[1, 1, 0], 1), (&[0, 0, 200], 1)]),
            poly(&[(&[130, 0, 0], 1), (&[0, 0, 1], 3)]),
            poly(&[(&[2, 0, 0], 1), (&[0, 1, 1], 5)]),
        ];
        let ps = PackedSet::new(&set).unwrap();
        assert!(ps.terms[0].is_none() && ps.lms[0] == set_pack(&[1, 1, 0]).unwrap());
        assert!(ps.terms[1].is_none() && ps.lms[1] == SET_NEVER);
        assert!(ps.terms[2].is_some() && ps.lms[2] == set_pack(&[2, 0, 0]).unwrap());
        // a replacement is looked at again
        let mut ps = ps;
        ps.replace(0, &poly(&[(&[1, 1, 0], 1), (&[0, 0, 2], 1)]));
        assert!(ps.terms[0].is_some() && ps.lms[0] == set_pack(&[1, 1, 0]).unwrap());
        ps.replace(2, &poly(&[(&[200, 0, 0], 1)]));
        assert!(ps.terms[2].is_none() && ps.lms[2] == SET_NEVER);
        ps.remove(1);
        assert_eq!((ps.terms.len(), ps.lms.len()), (2, 2));
    }

    /// The packed reduction gives the vector reduction's answer or gives up,
    /// and gives up exactly when the divisor it would take has a tail that
    /// does not pack.
    #[test]
    fn a_tail_that_does_not_pack_only_matters_to_the_element_that_divides() {
        let p = 31;
        let ord = Ordering::Lex;
        let hole = poly(&[(&[1, 1, 0], 1), (&[0, 0, 200], 1)]); // lead x·y
        let plain = poly(&[(&[1, 0, 0], 1), (&[0, 0, 1], 3)]); // x + 3z
        let g = poly(&[(&[1, 1, 1], 1), (&[0, 1, 0], 2)]); // x·y·z + 2y

        // x·y·z is divided by x + 3z first, so the hole behind it is not taken
        let set = vec![plain.clone(), hole.clone(), g.clone()];
        let ps = PackedSet::new(&set).unwrap();
        let want = reduce_skipping_vecs(&set[2], &set, 2, p, ord);
        assert_eq!(
            reduce_skipping_packed(&set[2], &set, &ps, 2, p, ord),
            Some(want)
        );
        // and by the hole first when it comes first
        let set = vec![hole.clone(), plain, g];
        let ps = PackedSet::new(&set).unwrap();
        assert_eq!(reduce_skipping_packed(&set[2], &set, &ps, 2, p, ord), None);
        // the hole itself has a monomial that does not pack, and is not reduced
        assert_eq!(reduce_skipping_packed(&set[0], &set, &ps, 0, p, ord), None);
        // the dispatcher takes the vector answer
        assert_eq!(
            reduce_skipping(&set, Some(&ps), 2, p, ord),
            reduce_skipping_vecs(&set[2], &set, 2, p, ord)
        );
        assert_ne!(reduce_skipping(&set, Some(&ps), 2, p, ord), set[2]);
    }

    /// Sets whose exponents straddle the packed range, under each order, so
    /// that leads and tails that do and do not pack are mixed: the packed
    /// code agrees with the vector code on every reduction it takes, and
    /// `interreduce` and `autoreduce` are the same with the packed code off.
    #[test]
    fn exponents_straddling_the_packed_range_agree_across_the_paths() {
        let mut rng = Xs(0x5712_adde_0127_0128);
        let n = 3;
        let mut with_a_hole = 0;
        let mut declined = 0;
        let mut taken = 0;
        for (ord, p) in [
            (Ordering::Lex, 31u64),
            (Ordering::Grlex, 31),
            (Ordering::Grevlex, 31),
            (Ordering::Lex, 536_870_909),
        ] {
            for _ in 0..8 {
                let gens: Vec<Poly> = (0..3)
                    .map(|_| {
                        let k = 2 + rng.below(2) as usize;
                        let f: Vec<_> = (0..k)
                            .map(|_| {
                                // small exponents, the first variable the smallest
                                // so that under lex the leads pack and the tails
                                // may not; and often one exponent at the edge of
                                // the packed range or past it (never two: a
                                // reduction would then run through millions of
                                // monomials, in both codes)
                                let mut e: Vec<u32> = (0..n)
                                    .map(|v| rng.below(if v == 0 { 3 } else { 4 }) as u32)
                                    .collect();
                                if rng.below(5) == 0 {
                                    let v = rng.below(n as u64) as usize;
                                    e[v] = [127, 128, 129, 130][rng.below(4) as usize];
                                }
                                (e, 1 + rng.below(p - 1))
                            })
                            .collect();
                        normalise(&f, p, ord)
                    })
                    .filter(|f| !f.is_empty())
                    .collect();
                // the generators and their multiples by each variable
                let mut set = gens.clone();
                for f in &gens {
                    for v in 0..n {
                        let g: Vec<_> = f
                            .iter()
                            .map(|(e, c)| {
                                let mut e = e.clone();
                                e[v] += 1;
                                (e, *c)
                            })
                            .collect();
                        set.push(normalise(&g, p, ord));
                    }
                }
                if set.is_empty() {
                    continue;
                }
                let what = format!("{ord:?} p={p}");
                let ps = PackedSet::new(&set).unwrap();
                with_a_hole += (0..set.len())
                    .filter(|&j| ps.terms[j].is_none() && ps.lms[j] != SET_NEVER)
                    .count();
                for i in 0..set.len() {
                    let want = reduce_skipping_vecs(&set[i], &set, i, p, ord);
                    match reduce_skipping_packed(&set[i], &set, &ps, i, p, ord) {
                        Some(got) => {
                            taken += 1;
                            assert_eq!(got, want, "{what}: element {i}");
                        }
                        None => declined += 1,
                    }
                    assert_eq!(reduce_skipping(&set, Some(&ps), i, p, ord), want);
                }
                // one pass of interreduction over the whole set, and
                // autoreduction (which runs until nothing changes, and on
                // a set with far exponents and all those multiples can run
                // a long time) over the generators alone
                assert_eq!(
                    interreduce_with(&set, p, ord, true),
                    interreduce_with(&set, p, ord, false),
                    "interreduce {what}"
                );
                assert_eq!(
                    autoreduce_with(&gens, p, ord, true),
                    autoreduce_with(&gens, p, ord, false),
                    "autoreduce {what}"
                );
            }
        }
        // the corpus must leave the packed range for the test to say anything
        assert!(with_a_hole > 0, "no lead packed with a tail that did not");
        assert!(
            taken > 0 && declined > 0,
            "{taken} taken, {declined} declined"
        );
    }

    /// Inputs the polynomial type allows and a field does not: an empty
    /// polynomial and a modulus of 1.  The exponent-vector code takes both
    /// without a panic (a lone empty polynomial comes back from `interreduce`
    /// as it is, and modulo 1 every coefficient is zero), so the packed paths
    /// must read no term that is not there and build no Barrett step, which
    /// needs `p >= 2`.
    #[test]
    fn empty_polynomials_and_a_modulus_of_one_are_taken_as_before() {
        let empty: Poly = Vec::new();
        let x = poly(&[(&[1], 1)]);
        let (lone_empty, lone_x) = (std::slice::from_ref(&empty), std::slice::from_ref(&x));
        for ord in [Ordering::Lex, Ordering::Grlex, Ordering::Grevlex] {
            for p in [2u64, 3, 7, 65_521, 4_294_967_291, (1 << 61) - 1] {
                for packed in [false, true] {
                    assert_eq!(
                        interreduce_with(lone_empty, p, ord, packed),
                        vec![empty.clone()],
                        "interreduce of one empty polynomial, p = {p}, {ord:?}"
                    );
                }
                assert_eq!(interreduce(lone_empty, p, ord), vec![empty.clone()]);
                assert!(autoreduce(lone_empty, p, ord).is_empty());
                assert!(reduce(&empty, lone_x, p, ord).is_empty());
            }
            for packed in [false, true] {
                assert_eq!(
                    interreduce_with(lone_x, 1, ord, packed),
                    vec![x.clone()],
                    "interreduce modulo 1, {ord:?}"
                );
                let ps = if packed { PackedSet::new(lone_x) } else { None };
                assert!(reduce_skipping(lone_x, ps.as_ref(), 0, 1, ord).is_empty());
            }
            assert!(autoreduce(lone_x, 1, ord).is_empty());
            assert!(reduce(&x, lone_x, 1, ord).is_empty());
            assert!(normalise(&x, 1, ord).is_empty());
        }
    }

    /// [`normalise`] as it was before it sorted instead of building a map.
    fn normalise_with_a_map(terms: &[(Vec<u32>, u64)], p: u64, ord: Ordering) -> Poly {
        let mut map: BTreeMap<Vec<u32>, u64> = BTreeMap::new();
        for (e, c) in terms {
            let c = c % p;
            if c == 0 {
                continue;
            }
            let v = map.entry(e.clone()).or_insert(0);
            *v = (*v + c) % p;
        }
        let mut out: Poly = map.into_iter().filter(|(_, c)| *c != 0).collect();
        out.sort_by(|(a, _), (b, _)| cmp_monomial(b, a, ord));
        if let Some((_, lc)) = out.first() {
            let mut inv = 1u64;
            let mut base = lc % p;
            let mut e = p - 2;
            while e > 0 {
                if e & 1 == 1 {
                    inv = mulmod(inv, base, p);
                }
                base = mulmod(base, base, p);
                e >>= 1;
            }
            for (_, c) in out.iter_mut() {
                *c = mulmod(*c, inv, p);
            }
        }
        out
    }

    #[test]
    fn normalise_matches_the_map_based_original() {
        let mut rng = Xs(0x6e6f_726d);
        for p in [
            2u64,
            3,
            5,
            31,
            65_521,
            786_433,
            4_294_967_291,
            (1 << 61) - 1,
        ] {
            for ord in [Ordering::Lex, Ordering::Grlex, Ordering::Grevlex] {
                for _ in 0..60 {
                    let n = 1 + rng.below(4) as usize;
                    let k = rng.below(14) as usize;
                    // few distinct monomials, so that terms repeat and cancel;
                    // coefficients beyond p, and multiples of p
                    let terms: Vec<(Vec<u32>, u64)> = (0..k)
                        .map(|_| {
                            let e = (0..n).map(|_| rng.below(3) as u32).collect();
                            let c = match rng.below(4) {
                                0 => 0,
                                1 => p * rng.below(3),
                                _ => rng.below(p.saturating_mul(2).max(2)),
                            };
                            (e, c)
                        })
                        .collect();
                    assert_eq!(
                        normalise(&terms, p, ord),
                        normalise_with_a_map(&terms, p, ord),
                        "p = {p}, {ord:?}, {terms:?}"
                    );
                    assert_eq!(
                        normalise_owned(terms.clone(), p, ord),
                        normalise_with_a_map(&terms, p, ord),
                        "owned: p = {p}, {ord:?}, {terms:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn invmod_inverts() {
        let mut rng = Xs(0x1234_5678_9abc_def1);
        for p in [
            2u64,
            3,
            5,
            31,
            65_521,
            786_433,
            4_294_967_291,
            (1 << 61) - 1,
        ] {
            for a in (1..40u64).chain((0..200).map(|_| 1 + rng.next() % (u64::MAX - 1))) {
                if a % p == 0 {
                    continue;
                }
                assert_eq!(mulmod(a % p, invmod(a, p), p), 1, "{a}^-1 mod {p}");
            }
        }
    }
}

#[cfg(test)]
mod domain_root_tests {
    //! [`DomainRootMode`]: the Frobenius extraction returns the scan's roots,
    //! in the scan's order, so the visitor's traversal cannot tell them apart.
    use super::*;
    use rand::rngs::StdRng;
    use rand::{Rng, SeedableRng};

    fn mul_poly(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
        let mut out = vec![0u64; a.len() + b.len() - 1];
        for (i, &x) in a.iter().enumerate() {
            for (j, &y) in b.iter().enumerate() {
                out[i + j] = (out[i + j] + mulmod(x, y, p)) % p;
            }
        }
        out
    }

    /// Coefficients (low to high) with a nonzero leading coefficient and
    /// degree at least one: planted roots (some repeated, some outside the
    /// domain), an optional random cofactor that may carry irreducible
    /// factors, and a random scale.
    fn random_univariate(rng: &mut StdRng, p: u64, planted: &[u64]) -> Vec<u64> {
        let mut f = vec![1u64];
        for &r in planted {
            f = mul_poly(&f, &[(p - r % p) % p, 1], p);
        }
        if planted.is_empty() || rng.gen_bool(0.5) {
            let d = rng.gen_range(1..=4usize);
            let mut cof: Vec<u64> = (0..d).map(|_| rng.gen_range(0..p)).collect();
            cof.push(rng.gen_range(1..p.max(2)));
            f = mul_poly(&f, &cof, p);
        }
        let scale = rng.gen_range(1..p.max(2));
        f.iter().map(|&c| mulmod(c, scale, p)).collect()
    }

    fn terms_of(f: &[u64]) -> Vec<(u32, u64)> {
        f.iter()
            .enumerate()
            .filter(|(_, &c)| c != 0)
            .map(|(e, &c)| (e as u32, c))
            .collect()
    }

    pub(super) fn random_domain(rng: &mut StdRng, p: u64, size: usize, must: &[u64]) -> Vec<u64> {
        let mut seen = HashSet::new();
        let mut d = Vec::new();
        for &x in must {
            if seen.insert(x % p) {
                d.push(x % p);
            }
        }
        let size = size.min(p as usize);
        while d.len() < size {
            let x = rng.gen_range(0..p);
            if seen.insert(x) {
                d.push(x);
            }
        }
        // Domain order is arbitrary in the visitor; the extraction must keep it.
        for i in (1..d.len()).rev() {
            d.swap(i, rng.gen_range(0..=i));
        }
        d
    }

    fn check(f: &[u64], domain: &[u64], p: u64) {
        let index = domain_position_index(domain);
        let (mut scan_muls, mut frob_muls) = (0u64, 0u64);
        let scan = domain_roots_scan(&terms_of(f), domain, p, &mut scan_muls);
        let frob = domain_roots_frobenius(f, &index, p, &mut frob_muls, None).unwrap();
        assert_eq!(frob, scan, "p = {p}, f = {f:?}, |D| = {}", domain.len());
    }

    #[test]
    fn frobenius_extraction_returns_the_scans_roots_in_domain_order() {
        let mut rng = StdRng::seed_from_u64(0x0F4D_0A1B);
        let primes = [
            2u64,
            3,
            5,
            7,
            13,
            101,
            1009,
            65_521,
            1_000_003,
            2_147_483_647,
            4_294_967_291,
        ];
        let mut cases = 0usize;
        for &p in &primes {
            for _ in 0..60 {
                let k = rng.gen_range(0..=6usize);
                let planted: Vec<u64> = (0..k).map(|_| rng.gen_range(0..p)).collect();
                // Repeat a planted root now and then.
                let mut planted = planted;
                if !planted.is_empty() && rng.gen_bool(0.3) {
                    planted.push(planted[0]);
                }
                let f = random_univariate(&mut rng, p, &planted);
                let inside: Vec<u64> = planted
                    .iter()
                    .copied()
                    .filter(|_| rng.gen_bool(0.6))
                    .collect();
                let size = if p <= 13 {
                    rng.gen_range(0..=p as usize)
                } else {
                    rng.gen_range(0..=200usize)
                };
                let domain = random_domain(&mut rng, p, size, &inside);
                check(&f, &domain, p);
                cases += 1;
            }
            if p <= 13 {
                // Degree at least p, vanishing on the whole field: x^p − x, and
                // its product with a planted factor; full and partial domains.
                let mut xp_x = vec![0u64; p as usize + 1];
                xp_x[1] = p - 1;
                xp_x[p as usize] = 1;
                let full: Vec<u64> = (0..p).rev().collect();
                check(&xp_x, &full, p);
                check(&mul_poly(&xp_x, &[1, 1], p), &full[..full.len() / 2], p);
                check(&[0, 1], &[], p);
                cases += 3;
            }
        }
        assert!(cases > 600);
    }

    #[test]
    fn frobenius_needs_far_fewer_multiplications_on_a_large_domain() {
        let p = 2_147_483_647u64;
        let mut rng = StdRng::seed_from_u64(7);
        let planted = [11u64, 23, 99_991];
        let f = random_univariate(&mut rng, p, &planted);
        let domain = random_domain(&mut rng, p, 1 << 14, &planted);
        let index = domain_position_index(&domain);
        let (mut s, mut fr) = (0u64, 0u64);
        let a = domain_roots_scan(&terms_of(&f), &domain, p, &mut s);
        let b = domain_roots_frobenius(&f, &index, p, &mut fr, None).unwrap();
        assert_eq!(a, b);
        assert_eq!(a.len(), 3);
        assert!(fr * 10 < s, "frobenius {fr} vs scan {s}");
    }

    /// Dense random quadrics in three variables through planted points, with
    /// finite domains on some variables: the generic F4 bases produce
    /// univariates of degree up to eight with arbitrary roots.
    pub(super) fn planted_system(rng: &mut StdRng, p: u64, n: usize) -> (Vec<Poly>, Vec<Vec<u64>>) {
        let points: Vec<Vec<u64>> = (0..rng.gen_range(1..=3usize))
            .map(|_| (0..n).map(|_| rng.gen_range(0..p)).collect())
            .collect();
        let mut monomials: Vec<Vec<u32>> = Vec::new();
        for i in 0..n {
            for j in i..n {
                let mut e = vec![0u32; n];
                e[i] += 1;
                e[j] += 1;
                monomials.push(e);
            }
            let mut e = vec![0u32; n];
            e[i] = 1;
            monomials.push(e);
        }
        let eval = |e: &[u32], x: &[u64]| {
            e.iter().zip(x).fold(1u64, |v, (&k, &xi)| {
                mulmod(v, powmod(xi, u64::from(k), p), p)
            })
        };
        // Each equation is a random combination of monomials, with the constant
        // chosen to vanish at the first planted point, times nothing else: the
        // other planted points are kept only by the linear span (a degenerate
        // system is still a valid traversal test).
        let mut system = Vec::new();
        for _ in 0..n {
            let coeffs: Vec<u64> = monomials.iter().map(|_| rng.gen_range(0..p)).collect();
            let mut terms: Vec<(Vec<u32>, u64)> = monomials
                .iter()
                .cloned()
                .zip(coeffs.iter().copied())
                .collect();
            let at = |x: &[u64]| {
                terms
                    .iter()
                    .fold(0u64, |v, (e, c)| (v + mulmod(*c, eval(e, x), p)) % p)
            };
            let c0 = (p - at(&points[0])) % p;
            terms.push((vec![0u32; n], c0));
            system.push(normalise(&terms, p, Ordering::Grevlex));
        }
        (system, points)
    }

    type Branches = Vec<(usize, usize, u64, &'static str)>;

    fn traverse(
        system: &[Poly],
        n: usize,
        p: u64,
        domains: &[Option<Vec<u64>>],
        mode: DomainRootMode,
        stop_after: Option<usize>,
    ) -> (Vec<Vec<u64>>, Branches, VisitReport) {
        let opts = F4Options::new(Ordering::Grevlex, 12).with_domain_roots(mode);
        let mut seen = Vec::new();
        let mut branches = Vec::new();
        let report = solve_visit_traced(
            system,
            n,
            p,
            &opts,
            domains,
            |s| {
                seen.push(s.to_vec());
                stop_after.is_some_and(|k| seen.len() >= k)
            },
            |event| {
                if let VisitEvent::Branch {
                    node_id,
                    original_variable,
                    value,
                    source,
                } = event
                {
                    branches.push((node_id, original_variable, value, source));
                }
                Ok(())
            },
        )
        .unwrap();
        (seen, branches, report)
    }

    #[test]
    fn every_mode_gives_the_identical_traversal() {
        let mut rng = StdRng::seed_from_u64(0xD0_4A1E);
        let mut with_frobenius = 0usize;
        for round in 0..40 {
            let p = [101u64, 1009, 65_521, 1_000_003][round % 4];
            let n = 2 + round % 2;
            let (system, points) = planted_system(&mut rng, p, n);
            let domains: Vec<Option<Vec<u64>>> = (0..n)
                .map(|i| {
                    rng.gen_bool(0.75).then(|| {
                        let must: Vec<u64> = points.iter().map(|pt| pt[i]).collect();
                        let size = rng.gen_range(must.len()..=must.len() + 300);
                        random_domain(&mut rng, p, size, &must)
                    })
                })
                .collect();
            for stop in [None, Some(1)] {
                let (s0, b0, r0) = traverse(&system, n, p, &domains, DomainRootMode::Scan, stop);
                for mode in [DomainRootMode::Frobenius, DomainRootMode::Auto] {
                    let (s1, b1, r1) = traverse(&system, n, p, &domains, mode, stop);
                    assert_eq!(s1, s0, "solutions differ, round {round}, {mode:?}");
                    assert_eq!(b1, b0, "branch sequence differs, round {round}, {mode:?}");
                    assert_eq!(
                        (
                            r1.complete,
                            r1.stopped_early,
                            r1.timed_out,
                            r1.solutions_visited
                        ),
                        (
                            r0.complete,
                            r0.stopped_early,
                            r0.timed_out,
                            r0.solutions_visited
                        )
                    );
                    // `field_ops` is a delta of the process-wide counter (unless
                    // `F4_FP_THREAD_OPS=1`), so tests running in parallel leak into
                    // it; it is not compared here.  The identical branch sequence
                    // above already fixes every F4 input, and the single-process
                    // example `fb_domain_rootfind` asserts `field_ops` equality.
                    assert_eq!(
                        (r1.candidates_rejected, r1.f4_runs, r1.full_field_branches),
                        (r0.candidates_rejected, r0.f4_runs, r0.full_field_branches)
                    );
                    if mode == DomainRootMode::Frobenius {
                        assert_eq!(r1.domain_evaluations, 0);
                        with_frobenius += r1.domain_frobenius_univariates;
                    }
                }
                assert_eq!(r0.domain_frobenius_univariates, 0);
            }
        }
        assert!(
            with_frobenius > 20,
            "only {with_frobenius} domain univariates exercised"
        );
    }

    #[test]
    fn default_reports_serialise_without_the_new_fields() {
        let json = serde_json::to_value(VisitReport::default()).unwrap();
        for key in [
            "domain_frobenius_univariates",
            "domain_root_field_multiplications",
            "domain_index_entries",
        ] {
            assert!(
                json.get(key).is_none(),
                "{key} serialised under the default"
            );
        }
        assert_eq!(
            F4Options::new(Ordering::Grevlex, 4).domain_roots,
            DomainRootMode::Scan
        );
    }
}

#[cfg(test)]
mod sibling_batch_tests {
    //! [`F4Options::sibling_batch`]: the batched, F4-free child solve finds
    //! the scan's solution set (and, for one-level univariate children, the
    //! scan's exact sequence), and its arithmetic helpers are exact.
    use super::domain_root_tests::{planted_system, random_domain};
    use super::*;
    use rand::rngs::StdRng;
    use rand::{Rng, SeedableRng};

    #[test]
    fn counted_sqrt_and_dense_roots_match_brute_force() {
        let mut rng = StdRng::seed_from_u64(0x5157);
        for p in [3u64, 5, 7, 11, 13, 17, 101, 1009, 65_537] {
            for _ in 0..300 {
                let n = rng.gen_range(0..p);
                let mut muls = 0;
                let euler = n == 0 || powmod(n, (p - 1) / 2, p) == 1;
                match sqrt_mod_counted(n, p, &mut muls) {
                    Some(r) => assert_eq!(mulmod(r, r, p), n, "sqrt({n}) mod {p}"),
                    None => assert!(!euler, "missed square root of {n} mod {p}"),
                }
                assert_eq!(sqrt_mod_counted(n, p, &mut muls).is_some(), euler);
            }
            if p > 1009 {
                continue;
            }
            for _ in 0..200 {
                let degree = rng.gen_range(1..=6usize);
                let mut h: Vec<u64> = (0..degree).map(|_| rng.gen_range(0..p)).collect();
                h.push(rng.gen_range(1..p));
                let mut muls = 0;
                let got = dense_roots_fp(&h, p, &mut muls, None).unwrap();
                let want: Vec<u64> = (0..p)
                    .filter(|&x| h.iter().rev().fold(0, |v, &c| (mulmod(v, x, p) + c) % p) == 0)
                    .collect();
                assert_eq!(got, want, "p = {p}, h = {h:?}");
            }
        }
    }

    /// `S₃` in the symmetric odd-characteristic expansion (as the prime-chain
    /// builder writes it); `None` puts the target abscissa in a slot.
    fn s3(slots: [Option<usize>; 3], n: usize, x: u64, a: u64, b: u64, p: u64) -> Poly {
        let neg = |v: u64| (p - v % p) % p;
        let raw: [([u32; 3], u64); 13] = [
            ([2, 2, 0], 1),
            ([2, 0, 2], 1),
            ([0, 2, 2], 1),
            ([2, 1, 1], neg(2)),
            ([1, 2, 1], neg(2)),
            ([1, 1, 2], neg(2)),
            ([1, 1, 0], neg(mulmod(2, a, p))),
            ([1, 0, 1], neg(mulmod(2, a, p))),
            ([0, 1, 1], neg(mulmod(2, a, p))),
            ([1, 0, 0], neg(mulmod(4, b, p))),
            ([0, 1, 0], neg(mulmod(4, b, p))),
            ([0, 0, 1], neg(mulmod(4, b, p))),
            ([0, 0, 0], mulmod(a, a, p)),
        ];
        let terms: Vec<(Vec<u32>, u64)> = raw
            .iter()
            .map(|(powers, c)| {
                let mut e = vec![0u32; n];
                let mut c = *c;
                for (axis, &k) in powers.iter().enumerate() {
                    match slots[axis] {
                        Some(v) => e[v] += k,
                        None => c = mulmod(c, powmod(x, u64::from(k), p), p),
                    }
                }
                (e, c)
            })
            .collect();
        normalise(&terms, p, Ordering::Grevlex)
    }

    fn visit(
        system: &[Poly],
        n: usize,
        p: u64,
        domains: &[Option<Vec<u64>>],
        batch: bool,
        mode: DomainRootMode,
        stop_after: Option<usize>,
    ) -> (Vec<Vec<u64>>, VisitReport) {
        let opts = F4Options::new(Ordering::Grevlex, 12)
            .with_domain_roots(mode)
            .with_sibling_batch(batch);
        let mut seen = Vec::new();
        let report = solve_visit(system, n, p, &opts, domains, |s| {
            seen.push(s.to_vec());
            stop_after.is_some_and(|k| seen.len() >= k)
        })
        .unwrap();
        (seen, report)
    }

    fn sorted(mut v: Vec<Vec<u64>>) -> Vec<Vec<u64>> {
        v.sort();
        v
    }

    #[test]
    fn one_level_children_give_the_scans_exact_sequence() {
        let mut rng = StdRng::seed_from_u64(0xB47C);
        let mut solutions = 0usize;
        for round in 0..24 {
            let p = [101u64, 103, 1009][round % 3];
            let (a, b, x) = (
                rng.gen_range(0..p),
                rng.gen_range(1..p),
                rng.gen_range(0..p),
            );
            let system = vec![s3([Some(0), Some(1), None], 2, x, a, b, p)];
            let size = rng.gen_range(p as usize / 3..=p as usize);
            let domains = vec![
                Some(random_domain(&mut rng, p, size, &[])),
                Some(random_domain(&mut rng, p, size, &[])),
            ];
            let (s0, r0) = visit(&system, 2, p, &domains, false, DomainRootMode::Scan, None);
            for mode in [DomainRootMode::Scan, DomainRootMode::Frobenius] {
                let (s1, r1) = visit(&system, 2, p, &domains, true, mode, None);
                assert_eq!(s1, s0, "round {round}: sequence differs");
                assert_eq!(r1.solutions_visited, r0.solutions_visited);
                assert!(r1.complete);
                assert_eq!(r1.batched_nodes, 1);
                assert_eq!(r1.batched_children, size);
                assert_eq!(r1.batched_fallbacks, 0);
                assert!(r1.f4_runs < r0.f4_runs, "batched children ran F4");
            }
            solutions += s0.len();
        }
        assert!(solutions > 100, "only {solutions} solutions exercised");
    }

    #[test]
    fn chains_and_dense_systems_give_the_scans_solution_set() {
        let mut rng = StdRng::seed_from_u64(0xC4A1);
        let (mut batched, mut fallbacks, mut solutions) = (0usize, 0usize, 0usize);
        for round in 0..30 {
            let p = [101u64, 103, 211][round % 3];
            let (system, n, domains): (Vec<Poly>, usize, Vec<Option<Vec<u64>>>) = if round % 2 == 0
            {
                // m = 3 chain: S3(x0, x1, u) = 0, S3(u, x2, X) = 0, x_i in D, u free.
                let (a, b, x) = (
                    rng.gen_range(0..p),
                    rng.gen_range(1..p),
                    rng.gen_range(0..p),
                );
                let size = rng.gen_range(8..=24);
                let d = random_domain(&mut rng, p, size, &[]);
                (
                    vec![
                        s3([Some(0), Some(1), Some(3)], 4, x, a, b, p),
                        s3([Some(3), Some(2), None], 4, x, a, b, p),
                    ],
                    4,
                    vec![Some(d.clone()), Some(d.clone()), Some(d), None],
                )
            } else {
                let n = 3;
                let (system, points) = planted_system(&mut rng, p, n);
                let domains = (0..n)
                    .map(|i| {
                        let must: Vec<u64> = points.iter().map(|pt| pt[i]).collect();
                        {
                            let size = rng.gen_range(must.len()..=40);
                            Some(random_domain(&mut rng, p, size, &must))
                        }
                    })
                    .collect();
                (system, n, domains)
            };
            let (s0, r0) = visit(&system, n, p, &domains, false, DomainRootMode::Scan, None);
            let (s1, r1) = visit(
                &system,
                n,
                p,
                &domains,
                true,
                DomainRootMode::Frobenius,
                None,
            );
            assert_eq!(
                sorted(s1.clone()),
                sorted(s0.clone()),
                "round {round}: solution sets differ"
            );
            assert_eq!(
                (r1.complete, r1.solutions_visited),
                (r0.complete, r0.solutions_visited)
            );
            for s in &s1 {
                assert!(
                    system.iter().all(|g| eval(g, s, p) == 0),
                    "not a solution: {s:?}"
                );
            }
            batched += r1.batched_children;
            fallbacks += r1.batched_fallbacks;
            solutions += s0.len();
        }
        assert!(batched > 200, "batched path barely exercised ({batched})");
        assert!(fallbacks > 0, "the F4 fallback was never exercised");
        assert!(solutions > 20, "only {solutions} solutions");
    }

    #[test]
    fn stopping_early_returns_a_genuine_solution_and_default_is_off() {
        let p = 1009;
        let system = vec![s3([Some(0), Some(1), None], 2, 77, 3, 11, p)];
        let domains = vec![Some((0..p).collect()), Some((0..p).collect())];
        let (s, r) = visit(
            &system,
            2,
            p,
            &domains,
            true,
            DomainRootMode::Frobenius,
            Some(1),
        );
        assert_eq!(s.len(), 1);
        assert!(r.stopped_early);
        assert_eq!(eval(&system[0], &s[0], p), 0);
        assert!(!F4Options::new(Ordering::Grevlex, 4).sibling_batch);
        let json = serde_json::to_value(VisitReport::default()).unwrap();
        for key in [
            "batched_nodes",
            "batched_children",
            "batched_fallbacks",
            "batched_field_multiplications",
        ] {
            assert!(
                json.get(key).is_none(),
                "{key} serialised under the default"
            );
        }
    }

    #[test]
    fn tracked_rref_charges_jv_bitops_without_changing_f4_report_field_ops() {
        let p = 1009u64;
        let opts = F4Options::new(Ordering::Grevlex, 4);
        let system = vec![
            vec![(vec![2, 0], 1), (vec![0, 1], 5), (vec![0, 0], 13)],
            vec![(vec![1, 1], 1), (vec![1, 0], 7), (vec![0, 0], 29)],
            vec![(vec![0, 2], 1), (vec![1, 0], 11), (vec![0, 1], 3)],
        ];
        // `F4Report::field_ops` is a difference of the process-wide counter, so
        // F4 tests running in parallel leak into it (CI read 668 and 629 for
        // 312).  Run both solves on one dedicated worker and compare that
        // thread's own operation count, as the Hilbert-stop test does.
        rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap()
            .install(|| {
                let counted = || {
                    FIELD_OPS_THREAD.with(|counter| {
                        let before = counter.get();
                        let (report, trace) = f4_record(&system, 2, p, &opts);
                        (report, trace, counter.get() - before)
                    })
                };
                super::super::jv_bitops::enable(false);
                let (rep_off, trace_off, ops_off) = counted();

                super::super::jv_bitops::enable(true);
                super::super::jv_bitops::claim();
                super::super::jv_bitops::set_moduli(p, p);
                let guard = super::super::jv_bitops::enter(super::super::jv_bitops::Phase::Descent);
                let before = super::super::jv_bitops::snapshot();
                let (rep_on, trace_on, ops_on) = counted();
                let delta = super::super::jv_bitops::snapshot().since(&before).total();
                drop(guard);
                super::super::jv_bitops::enable(false);

                assert_eq!(ops_off, ops_on);
                assert_eq!(rep_off.basis, rep_on.basis);
                assert_eq!(trace_off.steps.len(), trace_on.steps.len());
                assert!(delta.get(super::super::jv_bitops::Kind::FieldMul) > ops_on);
                assert!(delta.get(super::super::jv_bitops::Kind::WordOp) > 0);
            });
    }
}
