//! Call-local diagnostic factorization. Default builds retain the frozen solver.
//! Counts are field work, not runtime; complete proof export remains mandatory.
use crate::{counters, Counters};
use serde::Serialize;
use std::cell::RefCell;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
pub enum Mode {
    Dense,
    DenseSkip,
    IncrementalSkip,
}
#[derive(Debug, Serialize)]
pub struct Query {
    pub vector: Vec<u64>,
    pub columns: Vec<Vec<u64>>,
    pub coefficients: Option<Vec<u64>>,
    pub modular_products: u64,
    pub nontrivial_inversions: u64,
    pub dense_matrix_elements: usize,
    pub retained_elements_after: usize,
    pub residual_scratch_elements: usize,
}
thread_local! {
    static SESSION: RefCell<Option<(Mode, Vec<Query>)>> = const { RefCell::new(None) };
}
/// A lexical session, with no cross-call cache; panic also restores the default.
pub fn collect<T>(mode: Mode, work: impl FnOnce() -> T) -> (T, Vec<Query>) {
    SESSION.with(|s| {
        let mut s = s.borrow_mut();
        assert!(s.is_none(), "nested quotient session");
        *s = Some((mode, Vec::new()));
    });
    struct Reset;
    impl Drop for Reset {
        fn drop(&mut self) {
            SESSION.with(|s| *s.borrow_mut() = None);
        }
    }
    let _reset = Reset;
    let result = work();
    let (_, trace) = SESSION.with(|s| s.borrow_mut().take().unwrap());
    (result, trace)
}
type Product = fn(u64, u64, u64) -> u64;
type Inverse = fn(u64, u64) -> u64;
struct Factor {
    pivot: usize,
    vector: Vec<u64>,
    // U_j = sum_i transform[i] * original_column_i.
    transform: Vec<u64>,
}
pub(crate) struct State {
    mode: Mode,
    recording: bool,
    factors: Vec<Factor>,
    originals: Vec<Vec<u64>>,
    queries: usize,
}
fn sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}
impl State {
    pub(crate) fn new() -> Self {
        let mode = SESSION.with(|s| s.borrow().as_ref().map(|v| v.0));
        Self {
            mode: mode.unwrap_or(Mode::Dense),
            recording: mode.is_some(),
            factors: Vec::new(),
            originals: Vec::new(),
            queries: 0,
        }
    }
    pub(crate) fn query(
        &mut self,
        v: &[u64],
        columns: &[Vec<u64>],
        p: u64,
        mul: Product,
        inv: Inverse,
        dense: impl FnOnce(&[u64], &[Vec<u64>], u64) -> Option<Vec<u64>>,
    ) -> Option<Vec<u64>> {
        #[cfg(feature = "phase-ledger")]
        let _phase = crate::phase_ledger::enter("linear_dependence_query");
        // Feature enabled outside collect remains the unchanged dense algorithm.
        if !self.recording {
            return dense(v, columns, p);
        }
        assert!((2..=8).contains(&v.len()) && columns.len() <= v.len());
        assert!(columns.iter().all(|c| c.len() == v.len()));
        assert!(v.iter().chain(columns.iter().flatten()).all(|c| *c < p));
        self.queries += 1;
        assert!(self.queries <= 256, "bounded diagnostic query trace");
        let before = counters();
        let result = match self.mode {
            Mode::Dense => dense(v, columns, p),
            Mode::DenseSkip => dense_skip(v, columns, p, mul, inv),
            Mode::IncrementalSkip => self.incremental(v, columns, p, mul, inv),
        };
        let Counters {
            modular_products,
            nontrivial_inversions,
            ..
        } = counters();
        let trace = Query {
            vector: v.to_vec(),
            columns: columns.to_vec(),
            coefficients: result.clone(),
            modular_products: modular_products
                .checked_sub(before.modular_products)
                .unwrap(),
            nontrivial_inversions: nontrivial_inversions
                .checked_sub(before.nontrivial_inversions)
                .unwrap(),
            dense_matrix_elements: if self.mode == Mode::IncrementalSkip {
                0
            } else {
                v.len() * (columns.len() + 1)
            },
            retained_elements_after: self
                .factors
                .iter()
                .map(|f| f.vector.len() + f.transform.len())
                .sum::<usize>()
                + self.originals.iter().map(Vec::len).sum::<usize>(),
            residual_scratch_elements: if self.mode == Mode::IncrementalSkip {
                v.len() + columns.len()
            } else {
                0
            },
        };
        SESSION.with(|s| {
            let mut s = s.borrow_mut();
            let (mode, records) = s.as_mut().expect("session must own state");
            assert_eq!(*mode, self.mode);
            assert!(records.len() < 256);
            records.push(trace);
        });
        result
    }
    fn incremental(
        &mut self,
        v: &[u64],
        columns: &[Vec<u64>],
        p: u64,
        mul: Product,
        inv: Inverse,
    ) -> Option<Vec<u64>> {
        assert_eq!(columns, self.originals, "factorization column identity");
        let k = columns.len();
        assert_eq!(self.factors.len(), k);
        let mut residual = v.to_vec();
        let mut coefficients = vec![0; k];
        for f in &self.factors {
            let scalar = residual[f.pivot];
            if scalar == 0 {
                continue;
            }
            for (r, u) in residual.iter_mut().zip(&f.vector) {
                *r = sub(*r, mul(scalar, *u, p), p);
            }
            for (c, b) in coefficients.iter_mut().zip(&f.transform) {
                *c = ((*c as u128 + mul(scalar, *b, p) as u128) % p as u128) as u64;
            }
        }
        let Some(pivot) = residual.iter().position(|c| *c != 0) else {
            return Some(coefficients);
        };
        assert!(k < v.len(), "independent residual at full rank");
        let inverse = inv(residual[pivot], p);
        for c in &mut residual {
            *c = mul(*c, inverse, p);
        }
        let mut transform: Vec<_> = coefficients
            .iter()
            .map(|c| sub(0, mul(*c, inverse, p), p))
            .collect();
        transform.push(inverse);
        // In insertion order, every later factor is zero at all earlier pivots.
        assert_eq!(residual[pivot], 1);
        assert!(self.factors.iter().all(|f| residual[f.pivot] == 0));
        self.factors.push(Factor {
            pivot,
            vector: residual,
            transform,
        });
        self.originals.push(v.to_vec());
        None
    }
}
fn dense_skip(
    v: &[u64],
    columns: &[Vec<u64>],
    p: u64,
    mul: Product,
    inv: Inverse,
) -> Option<Vec<u64>> {
    let k = columns.len();
    let mut matrix: Vec<Vec<u64>> = (0..v.len())
        .map(|i| columns.iter().map(|c| c[i]).chain([v[i]]).collect())
        .collect();
    for j in 0..k {
        let r = (j..matrix.len()).find(|r| matrix[*r][j] != 0)?;
        matrix.swap(j, r);
        let scalar = inv(matrix[j][j], p);
        for value in matrix[j].iter_mut().skip(j) {
            *value = mul(*value, scalar, p);
        }
        for r in 0..matrix.len() {
            if r == j {
                continue;
            }
            let scalar = matrix[r][j];
            if scalar == 0 {
                continue;
            }
            for c in j..=k {
                matrix[r][c] = sub(matrix[r][c], mul(scalar, matrix[j][c], p), p);
            }
        }
    }
    if matrix.iter().skip(k).any(|r| r[k] != 0) {
        None
    } else {
        Some((0..k).map(|j| matrix[j][k]).collect())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn compare(p: u64, sequence: &[Vec<u64>]) {
        for mode in [Mode::DenseSkip, Mode::IncrementalSkip] {
            let (_, trace) = collect(mode, || {
                let mut state = State::new();
                let mut columns = Vec::new();
                for v in sequence {
                    let expected = dense_skip(v, &columns, p, crate::mul, crate::inv);
                    let actual = state.query(v, &columns, p, crate::mul, crate::inv, |v, c, p| {
                        dense_skip(v, c, p, crate::mul, crate::inv)
                    });
                    assert_eq!(actual, expected);
                    if actual.is_none() {
                        columns.push(v.clone());
                    }
                }
            });
            assert_eq!(trace.len(), sequence.len());
        }
    }
    #[test]
    fn insertion_pivots_need_not_be_sorted() {
        for p in [2147483647, 9007199254740881] {
            compare(
                p,
                &[
                    vec![0, 0, 0],
                    vec![0, 0, 2],
                    vec![3, 0, 4],
                    vec![5, 0, 6],
                    vec![0, 7, 8],
                    vec![p - 1, p - 2, p - 3],
                    vec![0, 0, 0],
                ],
            );
        }
    }
    #[test]
    fn nilpotent_quotient_vectors_keep_zero_and_full_rank() {
        for p in [2147483647, 9007199254740881] {
            compare(
                p,
                &[
                    vec![1, 0, 0],
                    vec![0, 1, 0],
                    vec![0, 0, 1],
                    vec![0, 0, 0],
                    vec![1, p - 1, 1],
                ],
            );
        }
    }
    #[test]
    fn panic_resets_session_and_nested_collect_refuses() {
        assert!(
            std::panic::catch_unwind(|| collect(Mode::Dense, || collect(Mode::Dense, || ())))
                .is_err()
        );
        assert!(
            std::panic::catch_unwind(|| collect(Mode::IncrementalSkip, || panic!("canary")))
                .is_err()
        );
        assert!(collect(Mode::Dense, || 7).1.is_empty());
    }
    #[test]
    fn outside_session_calls_reference_only() {
        assert!(State::new()
            .query(
                &[1, 0],
                &[],
                2147483647,
                crate::mul,
                crate::inv,
                |_, _, _| Some(vec![17])
            )
            .is_some());
    }
}
