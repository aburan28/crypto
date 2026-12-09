//! Deterministic primal-graph elimination instruments.
//!
//! Minimum-degree ties use `(degree, fill, wire_id)`. Minimum-fill ties use
//! `(fill, degree, wire_id)`. These secondary scores are fixed here before any
//! induced-width result is generated.

use crate::factor_graph::BooleanFactorGraph;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashSet};

#[derive(Clone, Debug)]
pub struct PrimalGraph {
    adjacency: Vec<HashSet<u32>>,
    edge_count: usize,
}

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum EliminationHeuristic {
    ReverseTopological,
    MinimumDegree,
    MinimumFill,
}

impl EliminationHeuristic {
    fn tag(self) -> &'static str {
        match self {
            Self::ReverseTopological => "reverse_topological",
            Self::MinimumDegree => "minimum_degree",
            Self::MinimumFill => "minimum_fill",
        }
    }
}

#[derive(Clone, Debug)]
pub struct EliminationOrder {
    pub heuristic: EliminationHeuristic,
    pub order: Vec<u32>,
    pub induced_width_upper_bound: usize,
    pub maximum_live_boundary_bits: usize,
    pub order_sha256: String,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct EliminationOrderSummary {
    pub heuristic: EliminationHeuristic,
    pub variables: usize,
    pub induced_width_upper_bound: usize,
    pub maximum_live_boundary_bits: usize,
    pub order_sha256: String,
}

impl EliminationOrder {
    pub fn summary(&self) -> EliminationOrderSummary {
        EliminationOrderSummary {
            heuristic: self.heuristic,
            variables: self.order.len(),
            induced_width_upper_bound: self.induced_width_upper_bound,
            maximum_live_boundary_bits: self.maximum_live_boundary_bits,
            order_sha256: self.order_sha256.clone(),
        }
    }
}

impl PrimalGraph {
    pub fn from_factor_graph(graph: &BooleanFactorGraph) -> Self {
        let mut adjacency = (0..=graph.variables())
            .map(|_| HashSet::new())
            .collect::<Vec<_>>();
        let mut edge_count = 0;
        for factor in graph.factors() {
            let scope = factor.scope();
            for (index, &left) in scope.iter().enumerate() {
                for &right in &scope[index + 1..] {
                    if adjacency[left as usize].insert(right) {
                        adjacency[right as usize].insert(left);
                        edge_count += 1;
                    }
                }
            }
        }
        Self {
            adjacency,
            edge_count,
        }
    }

    #[cfg(test)]
    fn from_edges(variables: usize, edges: &[(u32, u32)]) -> Self {
        let mut adjacency = (0..=variables).map(|_| HashSet::new()).collect::<Vec<_>>();
        let mut edge_count = 0;
        for &(left, right) in edges {
            assert!(left > 0 && right > 0 && left as usize <= variables);
            assert!(right as usize <= variables && left != right);
            if adjacency[left as usize].insert(right) {
                adjacency[right as usize].insert(left);
                edge_count += 1;
            }
        }
        Self {
            adjacency,
            edge_count,
        }
    }

    pub fn variables(&self) -> usize {
        self.adjacency.len() - 1
    }

    pub fn edges(&self) -> usize {
        self.edge_count
    }

    pub fn maximum_degree(&self) -> usize {
        self.adjacency
            .iter()
            .skip(1)
            .map(HashSet::len)
            .max()
            .unwrap_or(0)
    }

    pub fn reverse_topological_order(&self) -> Result<EliminationOrder, String> {
        let order = (1..=self.variables() as u32).rev().collect::<Vec<_>>();
        self.execute_order(EliminationHeuristic::ReverseTopological, order)
    }

    pub fn minimum_degree_order(&self) -> Result<EliminationOrder, String> {
        self.greedy_order(EliminationHeuristic::MinimumDegree)
    }

    pub fn minimum_fill_order(&self) -> Result<EliminationOrder, String> {
        self.greedy_order(EliminationHeuristic::MinimumFill)
    }

    pub fn execute_order(
        &self,
        heuristic: EliminationHeuristic,
        order: Vec<u32>,
    ) -> Result<EliminationOrder, String> {
        validate_order(self.variables(), &order)?;
        let maximum_live_boundary_bits = self.live_boundary(&order)?;
        let mut adjacency = self.adjacency.clone();
        let mut induced_width_upper_bound = 0;
        for &wire in &order {
            let neighbours = sorted_neighbours(&adjacency, wire);
            induced_width_upper_bound = induced_width_upper_bound.max(neighbours.len());
            eliminate_wire(&mut adjacency, wire, &neighbours, None);
        }
        Ok(EliminationOrder {
            heuristic,
            order_sha256: order_digest(heuristic, &order),
            order,
            induced_width_upper_bound,
            maximum_live_boundary_bits,
        })
    }

    pub fn minor_min_width_lower_bound(&self) -> usize {
        let variables = self.variables();
        let mut adjacency = self.adjacency.clone();
        let mut gone = vec![false; variables + 1];
        let mut versions = vec![0u64; variables + 1];
        let mut heap = BinaryHeap::with_capacity(variables);
        for wire in 1..=variables as u32 {
            heap.push(Reverse((adjacency[wire as usize].len(), wire, 0u64)));
        }
        let mut lower_bound = 0;
        let mut remaining = variables;
        while remaining != 0 {
            let Reverse((_, wire, version)) = heap
                .pop()
                .expect("one current minor-min-width heap entry per live wire");
            let wire_index = wire as usize;
            if gone[wire_index] || version != versions[wire_index] {
                continue;
            }
            let neighbours = sorted_neighbours(&adjacency, wire);
            lower_bound = lower_bound.max(neighbours.len());
            gone[wire_index] = true;
            remaining -= 1;
            if neighbours.is_empty() {
                continue;
            }
            let target = neighbours
                .iter()
                .copied()
                .min_by_key(|&candidate| (adjacency[candidate as usize].len(), candidate))
                .expect("nonempty neighbours");
            let mut affected = HashSet::new();
            for &neighbour in &neighbours {
                adjacency[neighbour as usize].remove(&wire);
                if neighbour != target && adjacency[target as usize].insert(neighbour) {
                    adjacency[neighbour as usize].insert(target);
                }
                affected.insert(neighbour);
            }
            adjacency[wire_index].clear();
            for affected_wire in affected {
                let index = affected_wire as usize;
                if gone[index] {
                    continue;
                }
                versions[index] += 1;
                heap.push(Reverse((
                    adjacency[index].len(),
                    affected_wire,
                    versions[index],
                )));
            }
        }
        lower_bound
    }

    fn greedy_order(&self, heuristic: EliminationHeuristic) -> Result<EliminationOrder, String> {
        if !matches!(
            heuristic,
            EliminationHeuristic::MinimumDegree | EliminationHeuristic::MinimumFill
        ) {
            return Err("unsupported greedy elimination heuristic".into());
        }
        let variables = self.variables();
        let mut adjacency = self.adjacency.clone();
        let mut eliminated = vec![false; variables + 1];
        let mut versions = vec![0u64; variables + 1];
        let mut heap = BinaryHeap::with_capacity(variables);
        for wire in 1..=variables as u32 {
            let (primary, secondary) = elimination_score(&adjacency, heuristic, wire);
            heap.push(Reverse((primary, secondary, wire, 0u64)));
        }
        let mut order = Vec::with_capacity(variables);
        let mut induced_width_upper_bound = 0;
        while order.len() != variables {
            let Reverse((_, _, wire, version)) = heap
                .pop()
                .expect("one current greedy heap entry per live wire");
            let wire_index = wire as usize;
            if eliminated[wire_index] || version != versions[wire_index] {
                continue;
            }
            let neighbours = sorted_neighbours(&adjacency, wire);
            induced_width_upper_bound = induced_width_upper_bound.max(neighbours.len());
            let mut affected = HashSet::with_capacity(neighbours.len() * 2);
            eliminate_wire(&mut adjacency, wire, &neighbours, Some(&mut affected));
            eliminated[wire_index] = true;
            order.push(wire);
            for affected_wire in affected {
                let index = affected_wire as usize;
                if eliminated[index] {
                    continue;
                }
                versions[index] += 1;
                let (primary, secondary) = elimination_score(&adjacency, heuristic, affected_wire);
                heap.push(Reverse((
                    primary,
                    secondary,
                    affected_wire,
                    versions[index],
                )));
            }
        }
        let maximum_live_boundary_bits = self.live_boundary(&order)?;
        Ok(EliminationOrder {
            heuristic,
            order_sha256: order_digest(heuristic, &order),
            order,
            induced_width_upper_bound,
            maximum_live_boundary_bits,
        })
    }

    fn live_boundary(&self, order: &[u32]) -> Result<usize, String> {
        validate_order(self.variables(), order)?;
        let mut position = vec![0usize; self.variables() + 1];
        for (index, &wire) in order.iter().enumerate() {
            position[wire as usize] = index;
        }
        let mut changes = vec![0i64; self.variables() + 1];
        for wire in 1..=self.variables() as u32 {
            let wire_position = position[wire as usize];
            let earliest = self.adjacency[wire as usize]
                .iter()
                .map(|&neighbour| position[neighbour as usize])
                .filter(|&neighbour_position| neighbour_position < wire_position)
                .min();
            if let Some(start) = earliest {
                changes[start] += 1;
                changes[wire_position] -= 1;
            }
        }
        let mut current = 0i64;
        let mut maximum = 0i64;
        for change in changes.into_iter().take(self.variables()) {
            current += change;
            maximum = maximum.max(current);
        }
        usize::try_from(maximum).map_err(|_| "negative live boundary".into())
    }
}

fn elimination_score(
    adjacency: &[HashSet<u32>],
    heuristic: EliminationHeuristic,
    wire: u32,
) -> (u64, u64) {
    let degree = adjacency[wire as usize].len() as u64;
    let fill = fill_score(adjacency, wire);
    match heuristic {
        EliminationHeuristic::MinimumDegree => (degree, fill),
        EliminationHeuristic::MinimumFill => (fill, degree),
        EliminationHeuristic::ReverseTopological => unreachable!("not a greedy score"),
    }
}

fn fill_score(adjacency: &[HashSet<u32>], wire: u32) -> u64 {
    let neighbours = sorted_neighbours(adjacency, wire);
    let mut missing = 0u64;
    for (index, &left) in neighbours.iter().enumerate() {
        for &right in &neighbours[index + 1..] {
            if !adjacency[left as usize].contains(&right) {
                missing += 1;
            }
        }
    }
    missing
}

fn sorted_neighbours(adjacency: &[HashSet<u32>], wire: u32) -> Vec<u32> {
    let mut neighbours = adjacency[wire as usize].iter().copied().collect::<Vec<_>>();
    neighbours.sort_unstable();
    neighbours
}

fn eliminate_wire(
    adjacency: &mut [HashSet<u32>],
    wire: u32,
    neighbours: &[u32],
    mut affected: Option<&mut HashSet<u32>>,
) {
    for &neighbour in neighbours {
        adjacency[neighbour as usize].remove(&wire);
        if let Some(ref mut set) = affected {
            set.insert(neighbour);
        }
    }
    adjacency[wire as usize].clear();
    for (index, &left) in neighbours.iter().enumerate() {
        for &right in &neighbours[index + 1..] {
            if adjacency[left as usize].insert(right) {
                adjacency[right as usize].insert(left);
                if let Some(ref mut set) = affected {
                    set.insert(left);
                    set.insert(right);
                    let (smaller, larger) =
                        if adjacency[left as usize].len() <= adjacency[right as usize].len() {
                            (left, right)
                        } else {
                            (right, left)
                        };
                    let common = adjacency[smaller as usize]
                        .iter()
                        .copied()
                        .filter(|&candidate| {
                            candidate != larger && adjacency[larger as usize].contains(&candidate)
                        })
                        .collect::<Vec<_>>();
                    set.extend(common);
                }
            }
        }
    }
}

fn validate_order(variables: usize, order: &[u32]) -> Result<(), String> {
    if order.len() != variables {
        return Err("elimination order length differs from graph size".into());
    }
    let mut seen = vec![false; variables + 1];
    for &wire in order {
        let index = wire as usize;
        if wire == 0 || index > variables || seen[index] {
            return Err("elimination order is not a wire permutation".into());
        }
        seen[index] = true;
    }
    Ok(())
}

fn order_digest(heuristic: EliminationHeuristic, order: &[u32]) -> String {
    let mut hash = Sha256::new();
    hash.update(b"prime31.rcb-selector-elimination-order/v1\0");
    hash.update(heuristic.tag().as_bytes());
    hash.update([0]);
    hash.update((order.len() as u64).to_be_bytes());
    for &wire in order {
        hash.update(wire.to_be_bytes());
    }
    format!("{:x}", hash.finalize())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn brute_greedy_order(graph: &PrimalGraph, heuristic: EliminationHeuristic) -> Vec<u32> {
        let variables = graph.variables();
        let mut adjacency = graph.adjacency.clone();
        let mut eliminated = vec![false; variables + 1];
        let mut order = Vec::with_capacity(variables);
        while order.len() != variables {
            let wire = (1..=variables as u32)
                .filter(|&candidate| !eliminated[candidate as usize])
                .min_by_key(|&candidate| {
                    let (primary, secondary) = elimination_score(&adjacency, heuristic, candidate);
                    (primary, secondary, candidate)
                })
                .expect("at least one live wire");
            let neighbours = sorted_neighbours(&adjacency, wire);
            eliminate_wire(&mut adjacency, wire, &neighbours, None);
            eliminated[wire as usize] = true;
            order.push(wire);
        }
        order
    }

    fn path() -> PrimalGraph {
        PrimalGraph::from_edges(6, &[(1, 2), (2, 3), (3, 4), (4, 5), (5, 6)])
    }

    fn cycle() -> PrimalGraph {
        PrimalGraph::from_edges(6, &[(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 1)])
    }

    #[test]
    fn path_cycle_and_clique_have_expected_bounds() {
        for graph in [path(), cycle()] {
            let expected = if graph.edges() == 5 { 1 } else { 2 };
            assert_eq!(
                graph
                    .minimum_degree_order()
                    .unwrap()
                    .induced_width_upper_bound,
                expected
            );
            assert_eq!(
                graph
                    .minimum_fill_order()
                    .unwrap()
                    .induced_width_upper_bound,
                expected
            );
            assert_eq!(graph.minor_min_width_lower_bound(), expected);
        }
        let clique = PrimalGraph::from_edges(
            5,
            &[
                (1, 2),
                (1, 3),
                (1, 4),
                (1, 5),
                (2, 3),
                (2, 4),
                (2, 5),
                (3, 4),
                (3, 5),
                (4, 5),
            ],
        );
        assert_eq!(
            clique
                .reverse_topological_order()
                .unwrap()
                .induced_width_upper_bound,
            4
        );
        assert_eq!(clique.minor_min_width_lower_bound(), 4);
    }

    #[test]
    fn fixed_order_width_and_live_boundary_are_exact() {
        let graph = path();
        let forward = graph
            .execute_order(
                EliminationHeuristic::ReverseTopological,
                vec![1, 2, 3, 4, 5, 6],
            )
            .unwrap();
        assert_eq!(forward.induced_width_upper_bound, 1);
        assert_eq!(forward.maximum_live_boundary_bits, 1);
        let center_first = graph
            .execute_order(
                EliminationHeuristic::ReverseTopological,
                vec![3, 4, 2, 5, 1, 6],
            )
            .unwrap();
        assert_eq!(center_first.induced_width_upper_bound, 2);
        assert_eq!(center_first.maximum_live_boundary_bits, 2);
        assert_ne!(forward.order_sha256, center_first.order_sha256);
    }

    #[test]
    fn malformed_orders_are_rejected() {
        let graph = path();
        assert!(graph
            .execute_order(EliminationHeuristic::ReverseTopological, vec![1, 2, 3])
            .is_err());
        assert!(graph
            .execute_order(
                EliminationHeuristic::ReverseTopological,
                vec![1, 2, 3, 4, 5, 5]
            )
            .is_err());
    }

    #[test]
    fn incremental_greedy_scores_match_global_rescans_exhaustively() {
        let vertices = 5usize;
        let possible_edges = (1..=vertices as u32)
            .flat_map(|left| (left + 1..=vertices as u32).map(move |right| (left, right)))
            .collect::<Vec<_>>();
        for mask in 0u32..1u32 << possible_edges.len() {
            let edges = possible_edges
                .iter()
                .enumerate()
                .filter(|(bit, _)| mask & (1 << bit) != 0)
                .map(|(_, &edge)| edge)
                .collect::<Vec<_>>();
            let graph = PrimalGraph::from_edges(vertices, &edges);
            for heuristic in [
                EliminationHeuristic::MinimumDegree,
                EliminationHeuristic::MinimumFill,
            ] {
                let incremental = graph.greedy_order(heuristic).unwrap();
                let brute = brute_greedy_order(&graph, heuristic);
                assert_eq!(incremental.order, brute, "mask={mask} {heuristic:?}");
                assert_eq!(
                    graph
                        .execute_order(heuristic, brute)
                        .unwrap()
                        .induced_width_upper_bound,
                    incremental.induced_width_upper_bound,
                    "mask={mask} {heuristic:?}"
                );
            }
        }
    }
}
