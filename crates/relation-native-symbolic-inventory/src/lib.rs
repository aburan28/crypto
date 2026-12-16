//! Bounded, thread-local observation of symbolic requests, never a proof cache.
//! It never supplies a reduction answer or updates the caller's proof counters.
//! Observation has overhead; the caller's original deadline still applies.
use std::cell::RefCell;
use std::collections::BTreeMap;
use std::marker::PhantomData;
use std::rc::Rc;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Limits {
    pub max_scopes: usize,
    pub max_entries: usize,
    pub max_arity: usize,
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            max_scopes: 32,
            max_entries: 100_000,
            max_arity: 16,
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Counts {
    pub requests: u64,
    pub distinct_requests: u64,
    pub repeated_requests: u64,
    pub requested_shift_terms: u64,
    pub distinct_shift_terms: u64,
    pub repeated_shift_terms: u64,
    pub completed_shift_terms: u64,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ScopeSnapshot {
    pub kind: &'static str,
    pub prime: u64,
    pub variables: usize,
    pub basis_rows: usize,
    pub accepted: bool,
    pub ended: bool,
    pub counts: Counts,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Snapshot {
    /// Exactness of this census, not acceptance of any mathematical claim.
    pub complete: bool,
    pub limits: Limits,
    pub lookup_events: u64,
    pub shift_events: u64,
    pub retained_entries: usize,
    pub reasons: Vec<&'static str>,
    pub scopes: Vec<ScopeSnapshot>,
    pub entries: Vec<RequestSnapshot>,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RequestSnapshot {
    pub scope: usize,
    pub monomial: Vec<u32>,
    pub divisor: Option<usize>,
    pub shift_terms: usize,
    pub occurrences: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CollectError {
    AlreadyActive,
}

type Choice = Option<(usize, usize)>;
struct State {
    owner: Rc<()>,
    snapshot: Snapshot,
    stack: Vec<Option<usize>>,
    seen: BTreeMap<(usize, Vec<u32>), (Choice, u64)>,
}
impl State {
    fn incomplete(&mut self, reason: &'static str) {
        self.snapshot.complete = false;
        if !self.snapshot.reasons.contains(&reason) {
            self.snapshot.reasons.push(reason);
        }
    }
    fn current(&mut self) -> Option<usize> {
        match self.stack.last().copied() {
            Some(scope) => scope,
            None => {
                self.incomplete("missing_scope");
                None
            }
        }
    }
}
thread_local! {
    static STATE: RefCell<Option<State>> = const { RefCell::new(None) };
}

fn increment(value: &mut u64, amount: u64) -> bool {
    match value.checked_add(amount) {
        Some(next) => {
            *value = next;
            true
        }
        None => false,
    }
}

struct CollectorGuard;
impl Drop for CollectorGuard {
    fn drop(&mut self) {
        STATE.with(|cell| {
            cell.borrow_mut().take();
        });
    }
}

/// Panic unwinding clears the observer and preserves the original panic.
/// Nested collection refuses before invoking the inner closure.
pub fn collect<T>(limits: Limits, work: impl FnOnce() -> T) -> Result<(T, Snapshot), CollectError> {
    STATE.with(|cell| {
        let mut cell = cell.borrow_mut();
        if cell.is_some() {
            return Err(CollectError::AlreadyActive);
        }
        *cell = Some(State {
            owner: Rc::new(()),
            snapshot: Snapshot {
                complete: true,
                limits,
                lookup_events: 0,
                shift_events: 0,
                retained_entries: 0,
                reasons: vec![],
                scopes: vec![],
                entries: vec![],
            },
            stack: vec![],
            seen: BTreeMap::new(),
        });
        Ok(())
    })?;
    let guard = CollectorGuard;
    let result = work();
    let snapshot = STATE.with(|cell| {
        let mut state = cell.borrow_mut().take().expect("collector owns state");
        if !state.stack.is_empty() {
            state.incomplete("unclosed_scope");
        }
        state.snapshot.retained_entries = state.seen.len();
        state.snapshot.entries = state
            .seen
            .into_iter()
            .map(
                |((scope, monomial), (choice, occurrences))| RequestSnapshot {
                    scope,
                    monomial,
                    divisor: choice.map(|v| v.0),
                    shift_terms: choice.map_or(0, |v| v.1),
                    occurrences,
                },
            )
            .collect();
        state.snapshot
    });
    drop(guard);
    Ok((result, snapshot))
}

pub fn is_collecting() -> bool {
    STATE.with(|cell| cell.borrow().is_some())
}

/// !Send: scope ordering belongs to the observing thread.
pub struct Scope {
    owner: Option<Rc<()>>,
    depth: Option<usize>,
    index: Option<usize>,
    accepted: bool,
    _thread: PhantomData<Rc<()>>,
}
pub fn begin_scope(kind: &'static str, prime: u64, variables: usize, basis_rows: usize) -> Scope {
    let (owner, depth, index) = STATE.with(|cell| {
        let mut cell = cell.borrow_mut();
        let Some(state) = cell.as_mut() else {
            return (None, None, None);
        };
        if state.stack.len() >= state.snapshot.limits.max_scopes {
            state.incomplete("scope_depth_limit");
            return (None, None, None);
        }
        let depth = state.stack.len();
        let index = if state.snapshot.scopes.len() < state.snapshot.limits.max_scopes {
            let index = state.snapshot.scopes.len();
            state.snapshot.scopes.push(ScopeSnapshot {
                kind,
                prime,
                variables,
                basis_rows,
                accepted: false,
                ended: false,
                counts: Counts::default(),
            });
            Some(index)
        } else {
            state.incomplete("scope_limit");
            None
        };
        state.stack.push(index);
        (Some(state.owner.clone()), Some(depth), index)
    });
    Scope {
        owner,
        depth,
        index,
        accepted: false,
        _thread: PhantomData,
    }
}
impl Scope {
    pub fn complete(mut self, accepted: bool) {
        self.accepted = accepted;
    }
}
impl Drop for Scope {
    fn drop(&mut self) {
        let Some(depth) = self.depth else {
            return;
        };
        STATE.with(|cell| {
            let mut cell = cell.borrow_mut();
            let Some(state) = cell.as_mut() else {
                return;
            };
            if !self
                .owner
                .as_ref()
                .is_some_and(|owner| Rc::ptr_eq(owner, &state.owner))
            {
                return;
            }
            if state.stack.len() != depth + 1 || state.stack.last().copied() != Some(self.index) {
                state.incomplete("scope_order");
                return;
            }
            state.stack.pop();
            if let Some(index) = self.index {
                state.snapshot.scopes[index].accepted = self.accepted;
                state.snapshot.scopes[index].ended = true;
            }
        });
    }
}

/// Record the actually selected first divisor, or the actual missing divisor.
/// The entry key is scoped to one immutable native basis and exact monomial.
/// Shift totals here are requested support, not completed coefficient work.
pub fn record_lookup(monomial: &[u32], divisor: Choice) {
    STATE.with(|cell| {
        let mut cell = cell.borrow_mut();
        let Some(state) = cell.as_mut() else {
            return;
        };
        if !increment(&mut state.snapshot.lookup_events, 1) {
            state.incomplete("counter_overflow");
        }
        let Some(index) = state.current() else {
            return;
        };
        let terms = divisor.map_or(0, |(_, count)| count as u64);
        let counts = &mut state.snapshot.scopes[index].counts;
        if !(increment(&mut counts.requests, 1)
            & increment(&mut counts.requested_shift_terms, terms))
        {
            state.incomplete("counter_overflow");
        }
        if monomial.len() > state.snapshot.limits.max_arity {
            state.incomplete("arity_limit");
            return;
        }
        let key = (index, monomial.to_vec());
        if let Some((previous, occurrences)) = state.seen.get_mut(&key) {
            let consistent = *previous == divisor;
            let occurrence_ok = increment(occurrences, 1);
            let counts = &mut state.snapshot.scopes[index].counts;
            if !(increment(&mut counts.repeated_requests, 1)
                & increment(&mut counts.repeated_shift_terms, terms))
            {
                state.incomplete("counter_overflow");
            }
            if !consistent {
                state.incomplete("basis_changed");
            }
            if !occurrence_ok {
                state.incomplete("counter_overflow");
            }
        } else if state.seen.len() < state.snapshot.limits.max_entries {
            state.seen.insert(key, (divisor, 1));
            let counts = &mut state.snapshot.scopes[index].counts;
            if !(increment(&mut counts.distinct_requests, 1)
                & increment(&mut counts.distinct_shift_terms, terms))
            {
                state.incomplete("counter_overflow");
            }
        } else {
            state.incomplete("entry_limit");
        }
    });
}

/// Called only after the original checked exponent shift succeeds.
pub fn record_completed_shift() {
    STATE.with(|cell| {
        let mut cell = cell.borrow_mut();
        let Some(state) = cell.as_mut() else {
            return;
        };
        if !increment(&mut state.snapshot.shift_events, 1) {
            state.incomplete("counter_overflow");
        }
        if let Some(index) = state.current() {
            if !increment(
                &mut state.snapshot.scopes[index].counts.completed_shift_terms,
                1,
            ) {
                state.incomplete("counter_overflow");
            }
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    fn scope() -> Scope {
        begin_scope("exhaustive", 2147483647, 2, 3)
    }
    #[test]
    fn repeated_requests_keep_exact_scope_and_completed_shift_counts() {
        let (answer, data) = collect(Limits::default(), || {
            let s = scope();
            for _ in 0..3 {
                record_lookup(&[2, 1], Some((0, 2)));
                record_completed_shift();
                record_completed_shift();
            }
            record_lookup(&[3, 0], None);
            s.complete(true);
            73
        })
        .unwrap();
        assert_eq!(answer, 73);
        assert!(data.complete);
        assert_eq!(data.retained_entries, 2);
        assert_eq!(
            data.scopes[0].counts,
            Counts {
                requests: 4,
                distinct_requests: 2,
                repeated_requests: 2,
                requested_shift_terms: 6,
                distinct_shift_terms: 2,
                repeated_shift_terms: 4,
                completed_shift_terms: 6
            }
        );
        assert!(data.scopes[0].accepted && data.scopes[0].ended);
        assert_eq!(
            data.entries[0],
            RequestSnapshot {
                scope: 0,
                monomial: vec![2, 1],
                divisor: Some(0),
                shift_terms: 2,
                occurrences: 3
            }
        );
    }
    #[test]
    fn scopes_and_collections_do_not_share_cached_keys() {
        for _ in 0..2 {
            let (_, data) = collect(Limits::default(), || {
                for _ in 0..2 {
                    let s = scope();
                    record_lookup(&[1, 0], Some((0, 1)));
                    s.complete(true);
                }
            })
            .unwrap();
            assert_eq!(data.retained_entries, 2);
            assert!(data.scopes.iter().all(|s| s.counts.repeated_requests == 0));
        }
    }
    #[test]
    fn budgets_censor_observation_without_stopping_work() {
        let mut work = 0;
        let (_, data) = collect(
            Limits {
                max_entries: 1,
                max_scopes: 1,
                max_arity: 2,
            },
            || {
                let s = scope();
                record_lookup(&[1, 0], Some((0, 1)));
                record_lookup(&[2, 0], Some((1, 1)));
                record_lookup(&[1, 0, 0], None);
                s.complete(true);
                let s = scope();
                work += 1;
                record_lookup(&[1, 0], None);
                s.complete(false);
            },
        )
        .unwrap();
        assert_eq!(work, 1);
        assert!(!data.complete);
        assert_eq!(data.retained_entries, 1);
        for reason in ["entry_limit", "arity_limit", "scope_limit"] {
            assert!(data.reasons.contains(&reason));
        }
    }
    #[test]
    fn missing_scope_and_changed_basis_are_not_exact_censuses() {
        let (_, data) = collect(Limits::default(), || {
            record_lookup(&[1, 0], None);
            let s = scope();
            record_lookup(&[1, 0], Some((0, 1)));
            record_lookup(&[1, 0], Some((1, 1)));
            s.complete(true);
        })
        .unwrap();
        assert!(!data.complete);
        assert!(data.reasons.contains(&"missing_scope"));
        assert!(data.reasons.contains(&"basis_changed"));
    }
    #[test]
    fn nesting_refuses_before_inner_work_and_keeps_outer_scope() {
        let (_, data) = collect(Limits::default(), || {
            let s = scope();
            let inner = collect(Limits::default(), || panic!("must not execute"));
            assert_eq!(inner, Err(CollectError::AlreadyActive));
            record_lookup(&[1, 0], None);
            s.complete(true);
        })
        .unwrap();
        assert!(data.complete);
        assert_eq!(data.lookup_events, 1);
    }
    #[test]
    fn panic_cleanup_and_early_false_scope_are_preserved() {
        let panic = std::panic::catch_unwind(|| {
            collect(Limits::default(), || {
                let _s = scope();
                panic!("original panic")
            })
        });
        assert!(panic.is_err());
        assert!(!is_collecting());
        let (_, data) = collect(Limits::default(), || {
            let _s = scope();
            record_lookup(&[1, 0], None);
        })
        .unwrap();
        assert!(data.complete);
        assert!(!data.scopes[0].accepted);
        assert!(data.scopes[0].ended);
    }
    #[test]
    fn overflow_never_wraps_or_becomes_complete() {
        let (_, data) = collect(Limits::default(), || {
            let s = scope();
            STATE.with(|v| v.borrow_mut().as_mut().unwrap().snapshot.lookup_events = u64::MAX);
            record_lookup(&[1, 0], None);
            s.complete(true);
        })
        .unwrap();
        assert_eq!(data.lookup_events, u64::MAX);
        assert!(!data.complete);
        assert!(data.reasons.contains(&"counter_overflow"));
    }
    #[test]
    fn escaped_scope_cannot_modify_a_later_collector() {
        let (old, first) = collect(Limits::default(), scope).unwrap();
        assert!(!first.complete);
        let (_, second) = collect(Limits::default(), || {
            let s = scope();
            drop(old);
            record_lookup(&[1, 0], None);
            s.complete(true);
        })
        .unwrap();
        assert!(second.complete);
        assert_eq!(second.lookup_events, 1);
        assert!(second.scopes[0].accepted);
    }
    #[test]
    fn nested_scope_depth_is_bounded_without_changing_work() {
        let (_, data) = collect(
            Limits {
                max_scopes: 1,
                ..Limits::default()
            },
            || {
                let first = scope();
                let second = scope();
                record_lookup(&[1, 0], None);
                second.complete(true);
                first.complete(true);
            },
        )
        .unwrap();
        assert!(!data.complete);
        assert!(data.reasons.contains(&"scope_depth_limit"));
        assert!(data.scopes[0].accepted);
    }
}
