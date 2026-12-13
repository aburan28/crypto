//! Ordered storage only. Callers retain arithmetic, accounting and proof checks.

use std::cmp::Ordering;
use std::collections::BTreeMap;

/// The caller must supply a stable total order, equal only for equal monomials.
pub type CompareMonomials = fn(&[u32], &[u32]) -> Ordering;

struct Key {
    monomial: Vec<u32>,
    compare: CompareMonomials,
}

impl PartialEq for Key {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Key {}
impl PartialOrd for Key {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Key {
    fn cmp(&self, other: &Self) -> Ordering {
        (self.compare)(&self.monomial, &other.monomial)
    }
}

/// A private-key ordered map with exactly one comparator per instance.
/// Zero-valued entries remain present until popped. This type neither reduces
/// coefficients nor counts operations, validates bases or certifies results.
pub struct OrderedFrontier {
    work: BTreeMap<Key, u64>,
    compare: CompareMonomials,
}

impl OrderedFrontier {
    pub fn new(compare: CompareMonomials) -> Self {
        Self {
            work: BTreeMap::new(),
            compare,
        }
    }

    pub fn len(&self) -> usize {
        self.work.len()
    }

    pub fn is_empty(&self) -> bool {
        self.work.is_empty()
    }

    pub fn coefficient_mut(&mut self, monomial: Vec<u32>) -> &mut u64 {
        self.work
            .entry(Key {
                monomial,
                compare: self.compare,
            })
            .or_default()
    }

    /// Return the largest monomial by ownership, including zero coefficients.
    pub fn pop_leading(&mut self) -> Option<(Vec<u32>, u64)> {
        self.work
            .pop_last()
            .map(|(key, coefficient)| (key.monomial, coefficient))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering as AtomicOrdering};

    fn lex(a: &[u32], b: &[u32]) -> Ordering {
        a.cmp(b)
    }
    fn grlex(a: &[u32], b: &[u32]) -> Ordering {
        a.iter().sum::<u32>().cmp(&b.iter().sum()).then(a.cmp(b))
    }
    fn grevlex(a: &[u32], b: &[u32]) -> Ordering {
        a.iter()
            .sum::<u32>()
            .cmp(&b.iter().sum())
            .then_with(|| a.iter().rev().cmp(b.iter().rev()).reverse())
    }
    fn old_pop(
        work: &mut BTreeMap<Vec<u32>, u64>,
        compare: CompareMonomials,
    ) -> Option<(Vec<u32>, u64)> {
        let key = work.keys().max_by(|a, b| compare(a, b))?.clone();
        let value = work.remove(&key).unwrap();
        Some((key, value))
    }

    #[test]
    fn empty_duplicates_and_cancellation_keep_zero_entries() {
        let mut work = OrderedFrontier::new(grevlex);
        assert!(work.is_empty());
        assert_eq!(work.pop_leading(), None);
        *work.coefficient_mut(vec![1, 0, 0]) = 7;
        *work.coefficient_mut(vec![1, 0, 0]) = 0;
        assert_eq!(work.len(), 1);
        assert!(!work.is_empty());
        assert_eq!(work.pop_leading(), Some((vec![1, 0, 0], 0)));
        assert!(work.is_empty());
    }

    #[test]
    fn supplied_grevlex_order_is_not_storage_lex_order() {
        let mut work = OrderedFrontier::new(grevlex);
        for m in [vec![1, 0, 1], vec![0, 2, 0], vec![0, 0, 3]] {
            *work.coefficient_mut(m) = 1;
        }
        assert_eq!(work.pop_leading(), Some((vec![0, 0, 3], 1)));
        assert_eq!(work.pop_leading(), Some((vec![0, 2, 0], 1)));
        assert_eq!(work.pop_leading(), Some((vec![1, 0, 1], 1)));
    }

    #[test]
    fn interleaved_updates_and_pops_match_scan_controls() {
        let mut operations = 0u64;
        for p in [2147483647u64, 9007199254740881] {
            for n in [3usize, 4, 6] {
                for compare in [lex as CompareMonomials, grlex, grevlex] {
                    let mut ordered = OrderedFrontier::new(compare);
                    let mut control = BTreeMap::<Vec<u32>, u64>::new();
                    for i in 0..384usize {
                        let m: Vec<_> = (0..n)
                            .map(|j| ((i / 5usize.pow(j as u32)) % 5) as u32)
                            .collect();
                        let delta = if i % 7 == 0 { 0 } else { p - 1 - i as u64 };
                        let a = ordered.coefficient_mut(m.clone());
                        *a = (*a + delta) % p;
                        let b = control.entry(m).or_default();
                        *b = (*b + delta) % p;
                        operations += 1;
                        assert_eq!(ordered.len(), control.len());
                        assert_eq!(ordered.is_empty(), control.is_empty());
                        if i % 3 == 2 {
                            assert_eq!(ordered.pop_leading(), old_pop(&mut control, compare));
                        }
                    }
                    while !control.is_empty() {
                        assert_eq!(ordered.len(), control.len());
                        assert_eq!(ordered.pop_leading(), old_pop(&mut control, compare));
                    }
                    assert_eq!(ordered.pop_leading(), None);
                    assert!(ordered.is_empty());
                }
            }
        }
        assert_eq!(operations, 6912);
    }

    #[test]
    fn popped_key_keeps_its_owned_vector_and_zero_value() {
        let key = vec![3, 2, 1];
        let pointer = key.as_ptr();
        let mut work = OrderedFrontier::new(grevlex);
        *work.coefficient_mut(key) = 0;
        let (popped, coefficient) = work.pop_leading().unwrap();
        assert_eq!(popped.as_ptr(), pointer);
        assert_eq!(popped, vec![3, 2, 1]);
        assert_eq!(coefficient, 0);
    }

    #[test]
    fn independent_frontiers_keep_their_comparators() {
        let mut a = OrderedFrontier::new(lex);
        let mut b = OrderedFrontier::new(grevlex);
        for m in [vec![1, 0, 1], vec![0, 2, 0]] {
            *a.coefficient_mut(m.clone()) = 1;
            *b.coefficient_mut(m) = 1;
        }
        assert_eq!(a.pop_leading().unwrap().0, vec![1, 0, 1]);
        assert_eq!(b.pop_leading().unwrap().0, vec![0, 2, 0]);
    }

    #[cfg(feature = "count-field-ops")]
    #[test]
    fn pure_container_does_not_charge_producer_counters() {
        crate::reset_counters();
        let mut work = OrderedFrontier::new(grevlex);
        *work.coefficient_mut(vec![2, 0, 0]) = 63;
        assert_eq!(work.pop_leading().unwrap().1, 63);
        let c = crate::counters();
        assert_eq!(
            (
                c.modular_products,
                c.coefficient_updates,
                c.nontrivial_inversions
            ),
            (0, 0, 0)
        );
    }

    static CALLBACKS: AtomicU64 = AtomicU64::new(0);
    fn counted_grevlex(a: &[u32], b: &[u32]) -> Ordering {
        CALLBACKS.fetch_add(1, AtomicOrdering::Relaxed);
        grevlex(a, b)
    }
    #[test]
    fn count_only_diagnostic_includes_ordered_insertions() {
        let keys: Vec<Vec<u32>> = (0..256).map(|i| vec![i, 0, 0]).collect();
        CALLBACKS.store(0, AtomicOrdering::Relaxed);
        let mut ordered = OrderedFrontier::new(counted_grevlex);
        for m in &keys {
            *ordered.coefficient_mut(m.clone()) = 0;
        }
        while ordered.pop_leading().is_some() {}
        let ordered_calls = CALLBACKS.load(AtomicOrdering::Relaxed);
        let mut control: BTreeMap<Vec<u32>, u64> = keys.into_iter().map(|m| (m, 0)).collect();
        CALLBACKS.store(0, AtomicOrdering::Relaxed);
        while old_pop(&mut control, counted_grevlex).is_some() {}
        let scan_calls = CALLBACKS.load(AtomicOrdering::Relaxed);
        assert!(ordered_calls < scan_calls);
        println!("FRONTIER_DIAGNOSTIC {{\"terms\":256,\"ordered_callback_calls_including_insertions\":{ordered_calls},\"old_leading_scan_callback_calls_excluding_lex_map_costs\":{scan_calls},\"runtime_or_full_reducer_cost\":false}}");
    }
}
