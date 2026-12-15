use crate::emitter::{all_rewrites, emit_query, Backend, Encoding, QueryStatistics, Rewrite};
use crate::system::SparseSystem;
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ScoredRewrite {
    pub rewrite: Rewrite,
    pub statistics: QueryStatistics,
    pub pareto_survivor: bool,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct RewriteScoreSummary {
    pub schema: String,
    pub system_id: String,
    pub arms: Vec<ScoredRewrite>,
    pub pcc: String,
}

pub fn score_rewrites(system: &SparseSystem) -> Result<RewriteScoreSummary, String> {
    let mut arms = all_rewrites()
        .into_iter()
        .map(|rewrite| {
            emit_query(system, rewrite, &[]).map(|emitted| ScoredRewrite {
                rewrite,
                statistics: emitted.statistics,
                pareto_survivor: false,
            })
        })
        .collect::<Result<Vec<_>, _>>()?;
    for index in 0..arms.len() {
        arms[index].pareto_survivor = !(0..arms.len()).any(|other| {
            other != index
                && arms[other].rewrite.encoding == arms[index].rewrite.encoding
                && arms[other].rewrite.backend == arms[index].rewrite.backend
                && dominates(&arms[other].statistics, &arms[index].statistics)
        });
    }
    Ok(RewriteScoreSummary {
        schema: "prime.sixterm-sparse-jet-rewrite-score/v1".into(),
        system_id: system.id.clone(),
        arms,
        pcc: "unverified".into(),
    })
}

fn dominates(left: &QueryStatistics, right: &QueryStatistics) -> bool {
    let left_values = score_values(left);
    let right_values = score_values(right);
    left_values
        .iter()
        .zip(&right_values)
        .all(|(left, right)| left <= right)
        && left_values
            .iter()
            .zip(&right_values)
            .any(|(left, right)| left < right)
}

fn score_values(statistics: &QueryStatistics) -> [usize; 13] {
    [
        statistics.boolean_variables,
        statistics.field_variables,
        statistics.functional_variables,
        statistics.assertions,
        statistics.cardinality_gates,
        statistics.additions,
        statistics.constant_multiplications,
        statistics.variable_multiplications,
        statistics.zero_tests,
        statistics.mux_depth,
        statistics.arithmetic_depth,
        statistics.estimated_peak_live_field_words,
        statistics.formula_bytes,
    ]
}

pub fn survivor_rewrites(summary: &RewriteScoreSummary) -> Vec<Rewrite> {
    let mut survivors = summary
        .arms
        .iter()
        .filter(|arm| arm.pareto_survivor)
        .map(|arm| arm.rewrite)
        .collect::<Vec<_>>();
    for encoding in [Encoding::SupportMask, Encoding::OrderedSelectors] {
        for backend in [
            Backend::QfffGb,
            Backend::QfffSplit,
            Backend::QfbvMersenneCadical,
        ] {
            if survivors
                .iter()
                .any(|rewrite| rewrite.encoding == encoding && rewrite.backend == backend)
            {
                continue;
            }
            if let Some(arm) = summary
                .arms
                .iter()
                .filter(|arm| arm.rewrite.encoding == encoding && arm.rewrite.backend == backend)
                .min_by_key(|arm| arm.statistics.formula_bytes)
            {
                survivors.push(arm.rewrite);
            }
        }
    }
    survivors
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fixture::prime31_query;
    use crate::ir::QueryClass;
    use crate::system::system_from_query;

    #[test]
    fn scoring_retains_each_representation_backend_family() {
        let system = system_from_query(&prime31_query(8, QueryClass::Positive).unwrap()).unwrap();
        let summary = score_rewrites(&system).unwrap();
        assert_eq!(summary.arms.len(), 48);
        let survivors = survivor_rewrites(&summary);
        for encoding in [Encoding::SupportMask, Encoding::OrderedSelectors] {
            for backend in [
                Backend::QfffGb,
                Backend::QfffSplit,
                Backend::QfbvMersenneCadical,
            ] {
                assert!(survivors
                    .iter()
                    .any(|rewrite| rewrite.encoding == encoding && rewrite.backend == backend));
            }
        }
    }
}
