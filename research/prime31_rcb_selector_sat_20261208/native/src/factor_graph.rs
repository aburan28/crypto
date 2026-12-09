//! Typed Boolean factor hypergraph for structural contraction experiments.

use crate::formula::sha256_hex;
use serde::{Deserialize, Serialize};
use std::collections::HashSet;

pub const BOOLEAN_FACTOR_GRAPH_SCHEMA: &str = "prime31.rcb-selector-factor-graph/v1";

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum BooleanFactorKind {
    And,
    Xor,
    Assertion,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct BooleanFactor {
    kind: BooleanFactorKind,
    arity: u8,
    scope: [u32; 3],
}

impl BooleanFactor {
    pub fn kind(self) -> BooleanFactorKind {
        self.kind
    }

    pub fn scope(&self) -> &[u32] {
        &self.scope[..usize::from(self.arity)]
    }
}

#[derive(Clone, Debug)]
pub struct BooleanFactorGraph {
    variables: u32,
    semantic_inputs: usize,
    factors: Vec<BooleanFactor>,
    sha256: String,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct BooleanFactorGraphStatistics {
    pub schema: String,
    pub boolean_variables: u32,
    pub semantic_inputs: usize,
    pub functional_wires: u32,
    pub factor_hyperedges: usize,
    pub and_factors: usize,
    pub xor_factors: usize,
    pub assertion_factors: usize,
    pub ordinary_primal_edges: usize,
    pub maximum_primal_degree: usize,
    pub maximum_factor_arity: usize,
    pub isolated_primal_vertices: usize,
    pub precision_growth_bits: u64,
    pub graph_sha256: String,
}

impl BooleanFactorGraph {
    pub(crate) fn from_typed_scopes(
        variables: u32,
        semantic_inputs: usize,
        typed_scopes: impl IntoIterator<Item = (BooleanFactorKind, Vec<u32>)>,
    ) -> Result<Self, String> {
        if variables == 0 || semantic_inputs > variables as usize {
            return Err("invalid factor-graph variable counts".into());
        }
        let mut factors = Vec::new();
        let mut produced = vec![false; variables as usize + 1];
        for (kind, mut scope) in typed_scopes {
            scope.sort_unstable();
            scope.dedup();
            if scope.len() > 3 || scope.iter().any(|&wire| wire == 0 || wire > variables) {
                return Err("factor scope is malformed or outside the wire range".into());
            }
            match kind {
                BooleanFactorKind::And | BooleanFactorKind::Xor => {
                    if scope.len() != 3 {
                        return Err("functional Boolean factor does not have arity three".into());
                    }
                    let output = *scope.last().expect("arity checked");
                    if output as usize <= semantic_inputs || produced[output as usize] {
                        return Err("functional Boolean factor has an invalid output wire".into());
                    }
                    produced[output as usize] = true;
                }
                BooleanFactorKind::Assertion => {
                    if scope.len() != 1 {
                        return Err("assertion factor does not have arity one".into());
                    }
                }
            }
            let mut packed = [0u32; 3];
            packed[..scope.len()].copy_from_slice(&scope);
            factors.push(BooleanFactor {
                kind,
                arity: scope.len() as u8,
                scope: packed,
            });
        }
        if produced
            .iter()
            .enumerate()
            .skip(semantic_inputs + 1)
            .any(|(_, &seen)| !seen)
        {
            return Err("factor graph is missing a functional wire producer".into());
        }

        let mut digest_bytes = Vec::with_capacity(factors.len() * 14 + 64);
        digest_bytes.extend_from_slice(BOOLEAN_FACTOR_GRAPH_SCHEMA.as_bytes());
        digest_bytes.push(0);
        digest_bytes.extend_from_slice(&variables.to_be_bytes());
        digest_bytes.extend_from_slice(&(semantic_inputs as u64).to_be_bytes());
        for factor in &factors {
            digest_bytes.push(match factor.kind {
                BooleanFactorKind::And => 0,
                BooleanFactorKind::Xor => 1,
                BooleanFactorKind::Assertion => 2,
            });
            digest_bytes.push(factor.arity);
            for &wire in factor.scope() {
                digest_bytes.extend_from_slice(&wire.to_be_bytes());
            }
        }
        let sha256 = sha256_hex(&digest_bytes);
        Ok(Self {
            variables,
            semantic_inputs,
            factors,
            sha256,
        })
    }

    pub fn variables(&self) -> u32 {
        self.variables
    }

    pub fn semantic_inputs(&self) -> usize {
        self.semantic_inputs
    }

    pub fn factors(&self) -> &[BooleanFactor] {
        &self.factors
    }

    pub fn sha256(&self) -> &str {
        &self.sha256
    }

    pub fn reverse_topological_order(&self) -> Vec<u32> {
        (1..=self.variables).rev().collect()
    }

    pub fn statistics(&self) -> BooleanFactorGraphStatistics {
        let mut primal_edges = HashSet::with_capacity(self.factors.len() * 3);
        let mut degrees = vec![0usize; self.variables as usize + 1];
        let mut and_factors = 0;
        let mut xor_factors = 0;
        let mut assertion_factors = 0;
        let mut maximum_factor_arity = 0;
        for factor in &self.factors {
            match factor.kind {
                BooleanFactorKind::And => and_factors += 1,
                BooleanFactorKind::Xor => xor_factors += 1,
                BooleanFactorKind::Assertion => assertion_factors += 1,
            }
            let scope = factor.scope();
            maximum_factor_arity = maximum_factor_arity.max(scope.len());
            for (index, &left) in scope.iter().enumerate() {
                for &right in &scope[index + 1..] {
                    let key = (u64::from(left) << 32) | u64::from(right);
                    if primal_edges.insert(key) {
                        degrees[left as usize] += 1;
                        degrees[right as usize] += 1;
                    }
                }
            }
        }
        BooleanFactorGraphStatistics {
            schema: BOOLEAN_FACTOR_GRAPH_SCHEMA.into(),
            boolean_variables: self.variables,
            semantic_inputs: self.semantic_inputs,
            functional_wires: self.variables - self.semantic_inputs as u32,
            factor_hyperedges: self.factors.len(),
            and_factors,
            xor_factors,
            assertion_factors,
            ordinary_primal_edges: primal_edges.len(),
            maximum_primal_degree: degrees.iter().copied().max().unwrap_or(0),
            maximum_factor_arity,
            isolated_primal_vertices: degrees
                .iter()
                .skip(1)
                .filter(|&&degree| degree == 0)
                .count(),
            precision_growth_bits: 0,
            graph_sha256: self.sha256.clone(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_missing_and_duplicate_functional_producers() {
        assert!(BooleanFactorGraph::from_typed_scopes(
            4,
            2,
            [(BooleanFactorKind::And, vec![1, 2, 3])]
        )
        .is_err());
        assert!(BooleanFactorGraph::from_typed_scopes(
            3,
            2,
            [
                (BooleanFactorKind::And, vec![1, 2, 3]),
                (BooleanFactorKind::Xor, vec![1, 2, 3]),
            ]
        )
        .is_err());
    }

    #[test]
    fn simple_typed_graph_statistics_are_exact() {
        let graph = BooleanFactorGraph::from_typed_scopes(
            4,
            2,
            [
                (BooleanFactorKind::And, vec![1, 2, 3]),
                (BooleanFactorKind::Xor, vec![1, 3, 4]),
                (BooleanFactorKind::Assertion, vec![4]),
            ],
        )
        .unwrap();
        let statistics = graph.statistics();
        assert_eq!(statistics.boolean_variables, 4);
        assert_eq!(statistics.functional_wires, 2);
        assert_eq!(statistics.factor_hyperedges, 3);
        assert_eq!(statistics.ordinary_primal_edges, 5);
        assert_eq!(statistics.maximum_primal_degree, 3);
        assert_eq!(statistics.maximum_factor_arity, 3);
        assert_eq!(statistics.isolated_primal_vertices, 0);
        assert_eq!(graph.reverse_topological_order(), vec![4, 3, 2, 1]);
    }
}
