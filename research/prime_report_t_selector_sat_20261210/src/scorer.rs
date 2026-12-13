use crate::emitter::{
    emit_incremental_base, ArithmeticStyle, Backend, ForbiddenCounters, MuxStyle, QueryStatistics,
    Rewrite,
};
use crate::ir::ReportTSpec;
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct StructuralMetrics {
    pub semantic_index_bits: usize,
    pub functional_variables: usize,
    pub assertions: usize,
    pub smt_nodes: usize,
    pub formula_bytes: usize,
    pub formula_bytes_without_comments: usize,
    pub mux_depth: usize,
    pub maximum_multiplication_depth: usize,
    pub maximum_algebraic_degree: usize,
    pub additions: usize,
    pub subtractions: usize,
    pub multiplications: usize,
    pub exact_field_operations: usize,
    pub conditional_nodes: usize,
    pub semantic_zero_tests: usize,
    pub declared_arithmetic_peak_bits: usize,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct RewriteScore {
    pub arm_id: String,
    pub rewrite: Rewrite,
    pub statistics: QueryStatistics,
    pub metrics: StructuralMetrics,
    pub dominated_by: Vec<String>,
    pub retained: bool,
    pub retention_basis: String,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct RewriteScoreReport {
    pub schema: String,
    pub spec_id: String,
    pub rows: Vec<RewriteScore>,
    pub retained_arm_ids: Vec<String>,
    pub forbidden: ForbiddenCounters,
    pub solver_feedback_inputs: u64,
    pub pcc: String,
}

pub fn score_rewrite_product(spec: &ReportTSpec) -> Result<RewriteScoreReport, String> {
    let mut rows = Vec::new();
    for mux in [MuxStyle::Balanced, MuxStyle::Linear] {
        for arithmetic in [ArithmeticStyle::Inline, ArithmeticStyle::Ssa] {
            for share_dickson_denominator_square in [true, false] {
                for backend in [
                    Backend::QfffGb,
                    Backend::QfffSplit,
                    Backend::QfbvMersenneCadical,
                ] {
                    let rewrite = Rewrite {
                        mux,
                        arithmetic,
                        share_dickson_denominator_square,
                        backend,
                    };
                    let emitted = emit_incremental_base(spec, rewrite)?;
                    let statistics = emitted.statistics;
                    let exact_field_operations = statistics
                        .additions
                        .checked_add(statistics.subtractions)
                        .and_then(|value| value.checked_add(statistics.multiplications))
                        .ok_or("exact-operation count overflow")?;
                    let field_bits = (u64::BITS - spec.curve.p.leading_zeros()) as usize;
                    let metrics = StructuralMetrics {
                        semantic_index_bits: statistics.semantic_index_bits,
                        functional_variables: statistics
                            .boolean_variables
                            .checked_add(statistics.field_variables)
                            .ok_or("functional-variable count overflow")?,
                        assertions: emitted
                            .text
                            .lines()
                            .filter(|line| line.trim_start().starts_with("(assert "))
                            .count(),
                        smt_nodes: emitted.text.bytes().filter(|byte| *byte == b'(').count(),
                        formula_bytes: statistics.formula_bytes,
                        formula_bytes_without_comments: emitted
                            .text
                            .lines()
                            .filter(|line| !line.trim_start().starts_with(';'))
                            .map(|line| line.len() + 1)
                            .sum(),
                        mux_depth: statistics.mux_depth,
                        maximum_multiplication_depth: statistics.maximum_multiplication_depth,
                        maximum_algebraic_degree: statistics.maximum_algebraic_degree,
                        additions: statistics.additions,
                        subtractions: statistics.subtractions,
                        multiplications: statistics.multiplications,
                        exact_field_operations,
                        conditional_nodes: statistics.conditional_nodes,
                        semantic_zero_tests: 3,
                        declared_arithmetic_peak_bits: match backend {
                            Backend::QfffGb | Backend::QfffSplit => field_bits,
                            Backend::QfbvMersenneCadical => field_bits
                                .checked_mul(2)
                                .ok_or("declared arithmetic width overflow")?,
                        },
                    };
                    rows.push(RewriteScore {
                        arm_id: arm_id(rewrite),
                        rewrite,
                        statistics,
                        metrics,
                        dominated_by: Vec::new(),
                        retained: false,
                        retention_basis: "pending".into(),
                    });
                }
            }
        }
    }

    let snapshot = rows.clone();
    for row in &mut rows {
        row.dominated_by = snapshot
            .iter()
            .filter(|candidate| {
                candidate.arm_id != row.arm_id && dominates(&candidate.metrics, &row.metrics)
            })
            .map(|candidate| candidate.arm_id.clone())
            .collect();
        let global_pareto = row.dominated_by.is_empty();
        let backend_local_pareto = !snapshot.iter().any(|candidate| {
            candidate.arm_id != row.arm_id
                && candidate.rewrite.backend == row.rewrite.backend
                && dominates(&candidate.metrics, &row.metrics)
        });
        row.retained = global_pareto || backend_local_pareto;
        row.retention_basis = if global_pareto {
            "global-pareto"
        } else if backend_local_pareto {
            "backend-local-pareto"
        } else {
            "dominated"
        }
        .into();
    }
    let retained_arm_ids = rows
        .iter()
        .filter(|row| row.retained)
        .map(|row| row.arm_id.clone())
        .collect();
    Ok(RewriteScoreReport {
        schema: "prime.report-t-rewrite-score/v1".into(),
        spec_id: spec.id.clone(),
        rows,
        retained_arm_ids,
        forbidden: ForbiddenCounters::default(),
        solver_feedback_inputs: 0,
        pcc: "unverified".into(),
    })
}

fn dominates(left: &StructuralMetrics, right: &StructuralMetrics) -> bool {
    let left_values = dominance_values(left);
    let right_values = dominance_values(right);
    left_values
        .iter()
        .zip(&right_values)
        .all(|(left, right)| left <= right)
        && left_values
            .iter()
            .zip(&right_values)
            .any(|(left, right)| left < right)
}

fn dominance_values(metrics: &StructuralMetrics) -> [usize; 14] {
    [
        metrics.functional_variables,
        metrics.assertions,
        metrics.smt_nodes,
        metrics.formula_bytes_without_comments,
        metrics.mux_depth,
        metrics.maximum_multiplication_depth,
        metrics.maximum_algebraic_degree,
        metrics.additions,
        metrics.subtractions,
        metrics.multiplications,
        metrics.exact_field_operations,
        metrics.conditional_nodes,
        metrics.semantic_zero_tests,
        metrics.declared_arithmetic_peak_bits,
    ]
}

fn arm_id(rewrite: Rewrite) -> String {
    format!(
        "{}-{}-{}-{}",
        match rewrite.mux {
            MuxStyle::Balanced => "balanced",
            MuxStyle::Linear => "linear",
        },
        match rewrite.arithmetic {
            ArithmeticStyle::Inline => "inline",
            ArithmeticStyle::Ssa => "ssa",
        },
        if rewrite.share_dickson_denominator_square {
            "shared"
        } else {
            "duplicated"
        },
        match rewrite.backend {
            Backend::QfffGb => "qfff-gb",
            Backend::QfffSplit => "qfff-split",
            Backend::QfbvMersenneCadical => "qfbv-mersenne-cadical",
        }
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fixture::toy_control_spec;

    #[test]
    fn full_product_is_scored_without_solver_feedback() {
        let report = score_rewrite_product(&toy_control_spec(31, 4).unwrap()).unwrap();
        assert_eq!(report.rows.len(), 24);
        assert_eq!(report.solver_feedback_inputs, 0);
        assert_eq!(report.forbidden, ForbiddenCounters::default());
        for backend in [
            Backend::QfffGb,
            Backend::QfffSplit,
            Backend::QfbvMersenneCadical,
        ] {
            assert!(report
                .rows
                .iter()
                .any(|row| row.retained && row.rewrite.backend == backend));
        }
        assert!(report
            .rows
            .iter()
            .any(|row| !row.retained && !row.dominated_by.is_empty()));
    }
}
