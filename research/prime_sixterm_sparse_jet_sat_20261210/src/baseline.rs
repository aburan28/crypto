use crate::ir::{direct_support_matches, SparseJetQuery, ARITY};
use prime31_selector_sat::AffinePoint;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeSet, HashMap};

#[derive(Clone, Debug, Default, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct GenericBaselineCounters {
    pub triples: u64,
    pub group_additions: u64,
    pub table_entries: u64,
    pub complement_probes: u64,
    pub collision_candidates: u64,
    pub disjoint_candidates: u64,
    pub verifier_replays: u64,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct GenericBaselineResult {
    pub schema: String,
    pub query_id: String,
    pub supports: Vec<[usize; ARITY]>,
    pub counters: GenericBaselineCounters,
    pub pcc: String,
}

fn triples(size: usize) -> Vec<[usize; 3]> {
    let mut result = Vec::new();
    for i in 0..size {
        for j in i + 1..size {
            for k in j + 1..size {
                result.push([i, j, k]);
            }
        }
    }
    result
}

fn triple_sum(
    query: &SparseJetQuery,
    triple: [usize; 3],
    counters: &mut GenericBaselineCounters,
) -> Option<AffinePoint> {
    let first = query
        .curve
        .point_add(Some(query.base[triple[0]]), Some(query.base[triple[1]]));
    counters.group_additions += 1;
    let sum = query.curve.point_add(first, Some(query.base[triple[2]]));
    counters.group_additions += 1;
    sum
}

pub fn generic_three_plus_three(query: &SparseJetQuery) -> Result<GenericBaselineResult, String> {
    query.validate()?;
    let triples = triples(query.base.len());
    let mut counters = GenericBaselineCounters {
        triples: triples.len() as u64,
        ..GenericBaselineCounters::default()
    };
    let mut sums = Vec::with_capacity(triples.len());
    let mut table: HashMap<Option<AffinePoint>, Vec<[usize; 3]>> = HashMap::new();
    for &triple in &triples {
        let sum = triple_sum(query, triple, &mut counters);
        sums.push(sum);
        table.entry(sum).or_default().push(triple);
        counters.table_entries += 1;
    }

    let mut supports = BTreeSet::new();
    for (&left, &left_sum) in triples.iter().zip(&sums) {
        let complement = query
            .curve
            .point_add(Some(query.residual), query.curve.point_neg(left_sum));
        counters.group_additions += 1;
        counters.complement_probes += 1;
        let Some(matches) = table.get(&complement) else {
            continue;
        };
        counters.collision_candidates += matches.len() as u64;
        for &right in matches {
            if left.iter().any(|index| right.contains(index)) {
                continue;
            }
            counters.disjoint_candidates += 1;
            let mut support = [left[0], left[1], left[2], right[0], right[1], right[2]];
            support.sort_unstable();
            if supports.insert(support) {
                counters.verifier_replays += 1;
                if !direct_support_matches(query, &support)? {
                    return Err(format!(
                        "generic baseline emitted false support {support:?}"
                    ));
                }
            }
        }
    }

    Ok(GenericBaselineResult {
        schema: "prime.sixterm-generic-3plus3/v1".into(),
        query_id: query.id.clone(),
        supports: supports.into_iter().collect(),
        counters,
        pcc: "unverified".into(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fixture::{eligible_toy_queries, prime31_query};
    use crate::ir::{truth_supports, QueryClass};

    #[test]
    fn generic_baseline_matches_exhaustive_truth() {
        for query in eligible_toy_queries(31).unwrap() {
            assert_eq!(
                generic_three_plus_three(&query).unwrap().supports,
                truth_supports(&query).unwrap(),
                "{}",
                query.id
            );
        }
        for size in [8, 12] {
            for class in [QueryClass::Positive, QueryClass::PredictedMiss] {
                let query = prime31_query(size, class).unwrap();
                assert_eq!(
                    generic_three_plus_three(&query).unwrap().supports,
                    truth_supports(&query).unwrap(),
                    "{}",
                    query.id
                );
            }
        }
    }
}
