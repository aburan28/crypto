//! Exact experiment infrastructure for the six-term sparse-jet locator.
//!
//! The Frobenius–Stickelberger identity is classical. This crate tests only
//! whether its prescribed-element sparse-span form is a useful locator under
//! the frozen protocol.

pub mod baseline;
pub mod emitter;
pub mod fixture;
pub mod ir;
pub mod linear;
pub mod mutations;
pub mod runner;
pub mod scorer;
pub mod system;

pub use baseline::{generic_three_plus_three, GenericBaselineResult};
pub use fixture::{eligible_toy_queries, prime31_query, toy_curve};
pub use ir::{
    direct_support_matches, jet_row, truth_supports, JetRow, QueryClass, SparseJetQuery, ARITY,
    JET_DIMENSION,
};
pub use linear::{determinant, solve_sparse_span, support_determinant};
pub use system::{random_matroid_system, system_from_query, SparseSystem};

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fixture::all_affine_points;
    use crate::ir::{for_each_support, unscaled_jet_row};

    #[test]
    fn scaled_jet_matches_repeated_derivative_formulas_exhaustively() {
        for p in [31, 127] {
            let curve = toy_curve(p).unwrap();
            for point in all_affine_points(&curve).unwrap() {
                let scaled = jet_row(&curve, point).0;
                let unscaled = unscaled_jet_row(&curve, point).0;
                for (column, factor) in [1, 1, 2, 2, 24, 24, 144].into_iter().enumerate() {
                    assert_eq!(
                        curve.mul(factor, scaled[column]),
                        unscaled[column],
                        "p={p}, point={point:?}, column={column}"
                    );
                }
            }
        }
    }

    #[test]
    fn determinant_and_sparse_span_match_every_tiny_six_sum() {
        for p in [31, 127] {
            let mut positive_queries = 0_usize;
            let mut miss_queries = 0_usize;
            let mut multi_output_queries = 0_usize;
            for query in eligible_toy_queries(p).unwrap() {
                let mut truth_count = 0_usize;
                for_each_support(query.base.len(), |support| {
                    let direct = direct_support_matches(&query, support).unwrap();
                    let determinant_zero = support_determinant(&query, support).unwrap() == 0;
                    let coefficients = solve_sparse_span(&query, support).unwrap();
                    assert_eq!(
                        direct, determinant_zero,
                        "determinant mismatch for {} {support:?}",
                        query.id
                    );
                    assert_eq!(
                        direct,
                        coefficients.is_some(),
                        "span mismatch for {} {support:?}",
                        query.id
                    );
                    if let Some(coefficients) = coefficients {
                        assert!(coefficients.iter().all(|&coefficient| coefficient != 0));
                    }
                    truth_count += usize::from(direct);
                });
                if truth_count == 0 {
                    miss_queries += 1;
                } else {
                    positive_queries += 1;
                }
                multi_output_queries += usize::from(truth_count >= 2);
            }
            assert!(positive_queries > 0, "p={p}");
            assert!(miss_queries > 0, "p={p}");
            assert!(multi_output_queries > 0, "p={p}");
        }
    }
}
