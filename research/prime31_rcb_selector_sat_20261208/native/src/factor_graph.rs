//! Typed Boolean factor hypergraph for structural contraction experiments.

use crate::formula::sha256_hex;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeSet, HashSet};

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

    pub fn from_cnf_xor_rendering(
        rendering: &str,
        variables: u32,
        semantic_inputs: usize,
        and_gates: usize,
        xor_gates: usize,
        assertions: usize,
    ) -> Result<Self, String> {
        let mut header = None;
        let mut ordinary = Vec::new();
        let mut xors = Vec::new();
        for line in rendering.lines() {
            let line = line.trim();
            if line.is_empty() || line.starts_with('c') {
                continue;
            }
            if line.starts_with('p') {
                if header.is_some() {
                    return Err("CNF/XOR rendering has more than one header".into());
                }
                let fields = line.split_whitespace().collect::<Vec<_>>();
                if fields.len() != 4 || fields[0] != "p" || fields[1] != "cnf" {
                    return Err("CNF/XOR rendering has a malformed header".into());
                }
                let header_variables = fields[2]
                    .parse::<u32>()
                    .map_err(|error| format!("parse CNF variable count: {error}"))?;
                let header_constraints = fields[3]
                    .parse::<usize>()
                    .map_err(|error| format!("parse CNF constraint count: {error}"))?;
                header = Some((header_variables, header_constraints));
                continue;
            }
            if line.starts_with('x') {
                xors.push(parse_rendered_literals(line, true, variables)?);
            } else {
                ordinary.push(parse_rendered_literals(line, false, variables)?);
            }
        }
        let (header_variables, header_constraints) =
            header.ok_or("CNF/XOR rendering has no header")?;
        if header_variables != variables
            || header_constraints != ordinary.len() + xors.len()
            || ordinary.len() != and_gates * 3 + assertions
            || xors.len() != xor_gates
        {
            return Err("CNF/XOR rendering counts differ from the pinned circuit shape".into());
        }

        let mut typed_scopes = Vec::with_capacity(and_gates + xor_gates + assertions);
        let (and_groups, remainder) = ordinary[..and_gates * 3].as_chunks::<3>();
        if !remainder.is_empty() {
            return Err("CNF/XOR AND clause prefix is not grouped by three".into());
        }
        for clauses in and_groups {
            if clauses[0].len() != 3 || clauses[1].len() != 2 || clauses[2].len() != 2 {
                return Err("CNF/XOR AND group has the wrong clause arities".into());
            }
            let binary_left = clauses[1].iter().copied().collect::<BTreeSet<_>>();
            let binary_right = clauses[2].iter().copied().collect::<BTreeSet<_>>();
            let shared = binary_left
                .intersection(&binary_right)
                .copied()
                .collect::<Vec<_>>();
            if shared.len() != 1 || shared[0] >= 0 {
                return Err("CNF/XOR AND group has no unique negated output".into());
            }
            let output = -shared[0];
            let left = clauses[1]
                .iter()
                .copied()
                .find(|&literal| literal != shared[0])
                .expect("binary clause and one shared literal");
            let right = clauses[2]
                .iter()
                .copied()
                .find(|&literal| literal != shared[0])
                .expect("binary clause and one shared literal");
            let expected_long = [-left, -right, output].into_iter().collect::<BTreeSet<_>>();
            if clauses[0].iter().copied().collect::<BTreeSet<_>>() != expected_long {
                return Err("CNF/XOR AND group does not encode its binary clauses".into());
            }
            let scope = clauses
                .iter()
                .flat_map(|clause| clause.iter().copied())
                .map(i64::unsigned_abs)
                .map(|wire| u32::try_from(wire).expect("parser bounded every wire"))
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect::<Vec<_>>();
            if scope.len() != 3 {
                return Err("CNF/XOR AND group does not bind three wires".into());
            }
            typed_scopes.push((BooleanFactorKind::And, scope));
        }
        for scope in &ordinary[and_gates * 3..] {
            if scope.len() != 1 {
                return Err("CNF/XOR assertion is not a unit clause".into());
            }
            typed_scopes.push((
                BooleanFactorKind::Assertion,
                vec![u32::try_from(scope[0].unsigned_abs())
                    .expect("parser bounded every assertion wire")],
            ));
        }
        for literals in xors {
            if literals.len() != 3
                || literals.iter().skip(1).any(|&literal| literal < 0)
                || !literals
                    .windows(2)
                    .all(|pair| pair[0].unsigned_abs() < pair[1].unsigned_abs())
            {
                return Err("CNF/XOR native XOR row does not bind three wires".into());
            }
            let scope = literals
                .into_iter()
                .map(i64::unsigned_abs)
                .map(|wire| u32::try_from(wire).expect("parser bounded every wire"))
                .collect();
            typed_scopes.push((BooleanFactorKind::Xor, scope));
        }
        let graph = Self::from_typed_scopes(variables, semantic_inputs, typed_scopes)?;
        let statistics = graph.statistics();
        if statistics.and_factors != and_gates
            || statistics.xor_factors != xor_gates
            || statistics.assertion_factors != assertions
        {
            return Err("parsed factor graph differs from the pinned circuit shape".into());
        }
        Ok(graph)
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

fn parse_rendered_literals(
    line: &str,
    native_xor: bool,
    variables: u32,
) -> Result<Vec<i64>, String> {
    let fields = line.split_whitespace().collect::<Vec<_>>();
    let literals = if native_xor {
        if fields.first() != Some(&"x") {
            return Err("native XOR row lacks its marker".into());
        }
        &fields[1..]
    } else {
        &fields[..]
    };
    if literals.last() != Some(&"0") {
        return Err("CNF/XOR constraint lacks a zero terminator".into());
    }
    let mut scope = BTreeSet::new();
    let mut parsed = Vec::with_capacity(literals.len().saturating_sub(1));
    for token in &literals[..literals.len() - 1] {
        let literal = token
            .parse::<i64>()
            .map_err(|error| format!("parse CNF/XOR literal: {error}"))?;
        let wire = u32::try_from(literal.unsigned_abs())
            .map_err(|_| "CNF/XOR literal exceeds the wire range")?;
        if wire == 0 || wire > variables || !scope.insert(wire) {
            return Err("CNF/XOR constraint has an invalid or duplicate wire".into());
        }
        parsed.push(literal);
    }
    Ok(parsed)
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

    #[test]
    fn strict_cnf_xor_parser_recovers_functional_factors() {
        let rendering = concat!(
            "c schema test\n",
            "p cnf 4 5\n",
            "-1 -2 3 0\n",
            "1 -3 0\n",
            "2 -3 0\n",
            "4 0\n",
            "x -1 3 4 0\n",
        );
        let graph = BooleanFactorGraph::from_cnf_xor_rendering(rendering, 4, 2, 1, 1, 1).unwrap();
        let statistics = graph.statistics();
        assert_eq!(statistics.and_factors, 1);
        assert_eq!(statistics.xor_factors, 1);
        assert_eq!(statistics.assertion_factors, 1);
        assert_eq!(statistics.functional_wires, 2);
        assert_eq!(statistics.ordinary_primal_edges, 5);
        assert!(BooleanFactorGraph::from_cnf_xor_rendering(
            &rendering.replace("1 -3 0", "1 2 -3 0"),
            4,
            2,
            1,
            1,
            1
        )
        .is_err());
    }
}
