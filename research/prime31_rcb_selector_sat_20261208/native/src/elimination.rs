//! Deterministic primal-graph elimination instruments.
//!
//! Minimum-degree ties use `(degree, fill, wire_id)`. Minimum-fill ties use
//! `(fill, degree, wire_id)`. MCS-M selection maximizes `(label,
//! remaining_degree)` and then minimizes `wire_id`. These secondary scores are
//! fixed here before any MCS-M induced-width result is generated.

use crate::factor_graph::BooleanFactorGraph;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashSet};

pub const FACTOR_TABLE_OPERATION_PEAK_LOG2_CEILING: usize = 26;

#[derive(Clone, Debug)]
pub struct PrimalGraph {
    adjacency: Vec<HashSet<u32>>,
    edge_count: usize,
    initial_factor_arities: Vec<usize>,
}

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum EliminationHeuristic {
    ReverseTopological,
    MinimumDegree,
    MinimumFill,
    McsM,
}

impl EliminationHeuristic {
    fn tag(self) -> &'static str {
        match self {
            Self::ReverseTopological => "reverse_topological",
            Self::MinimumDegree => "minimum_degree",
            Self::MinimumFill => "minimum_fill",
            Self::McsM => "mcs_m",
        }
    }
}

#[derive(Clone, Debug)]
pub struct EliminationOrder {
    pub heuristic: EliminationHeuristic,
    pub order: Vec<u32>,
    pub induced_width_upper_bound: usize,
    pub maximum_live_boundary_bits: usize,
    pub maximum_gf2_prefix_cut_rank: usize,
    pub factor_table: FactorTableCostSummary,
    pub order_sha256: String,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct FactorTableCostSummary {
    pub peak_log2_entries: usize,
    pub peak_entries: String,
    pub peak_payload_bytes: String,
    pub operation_peak_log2_ceiling: usize,
    pub operations_censored: bool,
    pub exact_operations: Option<String>,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct EliminationOrderSummary {
    pub heuristic: EliminationHeuristic,
    pub variables: usize,
    pub induced_width_upper_bound: usize,
    pub maximum_live_boundary_bits: usize,
    pub maximum_gf2_prefix_cut_rank: usize,
    pub factor_table: FactorTableCostSummary,
    pub order_sha256: String,
}

impl EliminationOrder {
    pub fn summary(&self) -> EliminationOrderSummary {
        EliminationOrderSummary {
            heuristic: self.heuristic,
            variables: self.order.len(),
            induced_width_upper_bound: self.induced_width_upper_bound,
            maximum_live_boundary_bits: self.maximum_live_boundary_bits,
            maximum_gf2_prefix_cut_rank: self.maximum_gf2_prefix_cut_rank,
            factor_table: self.factor_table.clone(),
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
            initial_factor_arities: graph
                .factors()
                .iter()
                .map(|factor| factor.scope().len())
                .collect(),
        }
    }

    pub fn from_ordinary_edges(variables: usize, edges: &[(u32, u32)]) -> Result<Self, String> {
        if variables == 0 || variables > u32::MAX as usize {
            return Err("ordinary-edge graph has an invalid variable count".into());
        }
        let mut adjacency = (0..=variables).map(|_| HashSet::new()).collect::<Vec<_>>();
        let mut edge_count = 0;
        for &(left, right) in edges {
            if left == 0
                || right == 0
                || left as usize > variables
                || right as usize > variables
                || left == right
            {
                return Err("ordinary edge is malformed or outside the vertex range".into());
            }
            if adjacency[left as usize].insert(right) {
                adjacency[right as usize].insert(left);
                edge_count += 1;
            }
        }
        Ok(Self {
            adjacency,
            edge_count,
            initial_factor_arities: vec![2; edge_count],
        })
    }

    #[cfg(test)]
    fn from_edges(variables: usize, edges: &[(u32, u32)]) -> Self {
        Self::from_ordinary_edges(variables, edges).expect("valid test graph")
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

    pub fn mcs_m_order(&self) -> Result<EliminationOrder, String> {
        let variables = self.variables();
        let mut unnumbered = vec![true; variables + 1];
        let mut weights = vec![0u32; variables + 1];
        let mut remaining_degrees = self.adjacency.iter().map(HashSet::len).collect::<Vec<_>>();
        let mut versions = vec![0u64; variables + 1];
        let mut selection_heap = BinaryHeap::with_capacity(variables);
        for wire in 1..=variables as u32 {
            selection_heap.push((0u32, remaining_degrees[wire as usize], Reverse(wire), 0u64));
        }
        let mut distance = vec![0u32; variables + 1];
        let mut distance_generation = vec![0u32; variables + 1];
        let mut generation = 0u32;
        let mut maximum_weight = 0u32;
        let mut selection = Vec::with_capacity(variables);
        while selection.len() != variables {
            let (weight, _, Reverse(wire), _) = loop {
                let entry = selection_heap
                    .pop()
                    .expect("one current MCS-M heap entry per unnumbered wire");
                let index = entry.2 .0 as usize;
                if unnumbered[index]
                    && entry.0 == weights[index]
                    && entry.1 == remaining_degrees[index]
                    && entry.3 == versions[index]
                {
                    break entry;
                }
            };
            debug_assert_eq!(weight, weights[wire as usize]);
            unnumbered[wire as usize] = false;
            selection.push(wire);
            for &neighbour in &self.adjacency[wire as usize] {
                let index = neighbour as usize;
                if unnumbered[index] {
                    remaining_degrees[index] -= 1;
                    versions[index] += 1;
                    selection_heap.push((
                        weights[index],
                        remaining_degrees[index],
                        Reverse(neighbour),
                        versions[index],
                    ));
                }
            }

            generation = generation
                .checked_add(1)
                .ok_or("MCS-M distance generation overflow")?;
            let mut reachability = BinaryHeap::new();
            for &neighbour in &self.adjacency[wire as usize] {
                let index = neighbour as usize;
                if unnumbered[index]
                    && (distance_generation[index] != generation || distance[index] > 0)
                {
                    distance_generation[index] = generation;
                    distance[index] = 0;
                    reachability.push(Reverse((0u32, neighbour)));
                }
            }
            let mut update_nodes = Vec::new();
            while let Some(Reverse((bottleneck, candidate))) = reachability.pop() {
                let index = candidate as usize;
                if distance_generation[index] != generation || distance[index] != bottleneck {
                    continue;
                }
                if bottleneck <= weights[index] {
                    update_nodes.push(candidate);
                }
                let through_candidate = bottleneck.max(weights[index].saturating_add(1));
                if through_candidate > maximum_weight {
                    continue;
                }
                for &neighbour in &self.adjacency[index] {
                    let neighbour_index = neighbour as usize;
                    if !unnumbered[neighbour_index] {
                        continue;
                    }
                    if distance_generation[neighbour_index] != generation
                        || through_candidate < distance[neighbour_index]
                    {
                        distance_generation[neighbour_index] = generation;
                        distance[neighbour_index] = through_candidate;
                        reachability.push(Reverse((through_candidate, neighbour)));
                    }
                }
            }
            for update in update_nodes {
                let index = update as usize;
                weights[index] += 1;
                maximum_weight = maximum_weight.max(weights[index]);
                versions[index] += 1;
                selection_heap.push((
                    weights[index],
                    remaining_degrees[index],
                    Reverse(update),
                    versions[index],
                ));
            }
        }
        selection.reverse();
        self.execute_order(EliminationHeuristic::McsM, selection)
    }

    pub fn execute_order(
        &self,
        heuristic: EliminationHeuristic,
        order: Vec<u32>,
    ) -> Result<EliminationOrder, String> {
        validate_order(self.variables(), &order)?;
        let maximum_live_boundary_bits = self.live_boundary(&order)?;
        let maximum_gf2_prefix_cut_rank = self.maximum_gf2_prefix_cut_rank(&order)?;
        let mut adjacency = self.adjacency.clone();
        let mut induced_width_upper_bound = 0;
        let mut factor_table = FactorTableCostAccumulator::new(&self.initial_factor_arities)?;
        for &wire in &order {
            let neighbours = sorted_neighbours(&adjacency, wire);
            induced_width_upper_bound = induced_width_upper_bound.max(neighbours.len());
            factor_table.record_elimination(neighbours.len())?;
            eliminate_wire(&mut adjacency, wire, &neighbours, None);
        }
        Ok(EliminationOrder {
            heuristic,
            order_sha256: order_digest(heuristic, &order),
            order,
            induced_width_upper_bound,
            maximum_live_boundary_bits,
            maximum_gf2_prefix_cut_rank,
            factor_table: factor_table.finish(),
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
        let mut factor_table = FactorTableCostAccumulator::new(&self.initial_factor_arities)?;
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
            factor_table.record_elimination(neighbours.len())?;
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
        let maximum_gf2_prefix_cut_rank = self.maximum_gf2_prefix_cut_rank(&order)?;
        Ok(EliminationOrder {
            heuristic,
            order_sha256: order_digest(heuristic, &order),
            order,
            induced_width_upper_bound,
            maximum_live_boundary_bits,
            maximum_gf2_prefix_cut_rank,
            factor_table: factor_table.finish(),
        })
    }

    /// Returns the maximum GF(2) rank of the original primal adjacency block
    /// from an order prefix to its suffix.
    ///
    /// The row space is maintained exactly while each step deletes the next
    /// suffix column and inserts the corresponding prefix row. Basis pivots are
    /// the least live column, so only the row pivoting on the deleted column
    /// needs to be reduced again.
    pub fn maximum_gf2_prefix_cut_rank(&self, order: &[u32]) -> Result<usize, String> {
        validate_order(self.variables(), order)?;
        let variables = self.variables();
        let mut position = vec![0u32; variables + 1];
        for (index, &wire) in order.iter().enumerate() {
            position[wire as usize] =
                u32::try_from(index + 1).map_err(|_| "cut-rank order position exceeds u32")?;
        }

        let mut basis: Vec<Option<Vec<u32>>> = vec![None; variables + 1];
        let mut rank = 0usize;
        let mut maximum_rank = 0usize;
        for (zero_based_cut, &wire) in order.iter().enumerate() {
            let cut = zero_based_cut + 1;
            if let Some(pivot_row) = basis[cut].take() {
                debug_assert_eq!(pivot_row.first().copied(), Some(cut as u32));
                rank -= 1;
                if insert_sparse_binary_row(&mut basis, pivot_row[1..].to_vec()) {
                    rank += 1;
                }
            }

            let mut new_row = self.adjacency[wire as usize]
                .iter()
                .map(|&neighbour| position[neighbour as usize])
                .filter(|&neighbour_position| neighbour_position > cut as u32)
                .collect::<Vec<_>>();
            new_row.sort_unstable();
            if insert_sparse_binary_row(&mut basis, new_row) {
                rank += 1;
            }
            maximum_rank = maximum_rank.max(rank);
        }
        debug_assert_eq!(rank, 0);
        debug_assert!(basis.iter().all(Option::is_none));
        Ok(maximum_rank)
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

struct FactorTableCostAccumulator {
    peak_log2_entries: usize,
    saw_table: bool,
    exact_operations: Option<u128>,
}

impl FactorTableCostAccumulator {
    fn new(initial_factor_arities: &[usize]) -> Result<Self, String> {
        let mut accumulator = Self {
            peak_log2_entries: 0,
            saw_table: false,
            exact_operations: Some(0),
        };
        for &arity in initial_factor_arities {
            accumulator.record_table(arity)?;
        }
        Ok(accumulator)
    }

    fn record_elimination(&mut self, current_degree: usize) -> Result<(), String> {
        self.record_table(
            current_degree
                .checked_add(1)
                .ok_or("factor-table exponent overflow")?,
        )
    }

    fn record_table(&mut self, log2_entries: usize) -> Result<(), String> {
        self.saw_table = true;
        self.peak_log2_entries = self.peak_log2_entries.max(log2_entries);
        if log2_entries > FACTOR_TABLE_OPERATION_PEAK_LOG2_CEILING {
            self.exact_operations = None;
        } else if let Some(total) = self.exact_operations.as_mut() {
            let entries = 1u128
                .checked_shl(
                    u32::try_from(log2_entries).map_err(|_| "factor-table exponent exceeds u32")?,
                )
                .ok_or("factor-table entry count exceeds u128")?;
            *total = total
                .checked_add(entries)
                .ok_or("exact factor-table operation count exceeds u128")?;
        }
        Ok(())
    }

    fn finish(self) -> FactorTableCostSummary {
        let peak_entries = if self.saw_table {
            decimal_power_of_two(self.peak_log2_entries)
        } else {
            "0".into()
        };
        FactorTableCostSummary {
            peak_log2_entries: self.peak_log2_entries,
            peak_payload_bytes: peak_entries.clone(),
            peak_entries,
            operation_peak_log2_ceiling: FACTOR_TABLE_OPERATION_PEAK_LOG2_CEILING,
            operations_censored: self.exact_operations.is_none(),
            exact_operations: self
                .exact_operations
                .map(|operations| operations.to_string()),
        }
    }
}

fn decimal_power_of_two(exponent: usize) -> String {
    let mut digits = vec![1u8];
    for _ in 0..exponent {
        let mut carry = 0u8;
        for digit in &mut digits {
            let doubled = *digit * 2 + carry;
            *digit = doubled % 10;
            carry = doubled / 10;
        }
        if carry != 0 {
            digits.push(carry);
        }
    }
    digits
        .into_iter()
        .rev()
        .map(|digit| char::from(b'0' + digit))
        .collect()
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
        EliminationHeuristic::ReverseTopological | EliminationHeuristic::McsM => {
            unreachable!("not a greedy score")
        }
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

fn insert_sparse_binary_row(basis: &mut [Option<Vec<u32>>], mut row: Vec<u32>) -> bool {
    while let Some(&pivot) = row.first() {
        let index = pivot as usize;
        if let Some(existing) = basis[index].as_ref() {
            row = sorted_symmetric_difference(&row, existing);
        } else {
            basis[index] = Some(row);
            return true;
        }
    }
    false
}

fn sorted_symmetric_difference(left: &[u32], right: &[u32]) -> Vec<u32> {
    let mut output = Vec::with_capacity(left.len() + right.len());
    let mut left_index = 0usize;
    let mut right_index = 0usize;
    while left_index != left.len() && right_index != right.len() {
        match left[left_index].cmp(&right[right_index]) {
            std::cmp::Ordering::Less => {
                output.push(left[left_index]);
                left_index += 1;
            }
            std::cmp::Ordering::Greater => {
                output.push(right[right_index]);
                right_index += 1;
            }
            std::cmp::Ordering::Equal => {
                left_index += 1;
                right_index += 1;
            }
        }
    }
    output.extend_from_slice(&left[left_index..]);
    output.extend_from_slice(&right[right_index..]);
    output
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
    use std::collections::VecDeque;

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

    fn brute_mcs_m_path(
        graph: &PrimalGraph,
        start: u32,
        target: u32,
        unnumbered: &[bool],
        weights: &[u32],
    ) -> bool {
        let mut seen = vec![false; graph.variables() + 1];
        let mut queue = VecDeque::from([start]);
        seen[start as usize] = true;
        while let Some(wire) = queue.pop_front() {
            for &neighbour in &graph.adjacency[wire as usize] {
                let index = neighbour as usize;
                if neighbour == target {
                    return true;
                }
                if unnumbered[index] && !seen[index] && weights[index] < weights[target as usize] {
                    seen[index] = true;
                    queue.push_back(neighbour);
                }
            }
        }
        false
    }

    fn brute_mcs_m_order(graph: &PrimalGraph) -> Vec<u32> {
        let variables = graph.variables();
        let mut unnumbered = vec![true; variables + 1];
        let mut weights = vec![0u32; variables + 1];
        let mut remaining_degrees = graph.adjacency.iter().map(HashSet::len).collect::<Vec<_>>();
        let mut selection = Vec::with_capacity(variables);
        while selection.len() != variables {
            let wire = (1..=variables as u32)
                .filter(|&candidate| unnumbered[candidate as usize])
                .max_by_key(|&candidate| {
                    (
                        weights[candidate as usize],
                        remaining_degrees[candidate as usize],
                        Reverse(candidate),
                    )
                })
                .expect("at least one unnumbered wire");
            unnumbered[wire as usize] = false;
            selection.push(wire);
            for &neighbour in &graph.adjacency[wire as usize] {
                if unnumbered[neighbour as usize] {
                    remaining_degrees[neighbour as usize] -= 1;
                }
            }
            let updates = (1..=variables as u32)
                .filter(|&target| {
                    unnumbered[target as usize]
                        && brute_mcs_m_path(graph, wire, target, &unnumbered, &weights)
                })
                .collect::<Vec<_>>();
            for update in updates {
                weights[update as usize] += 1;
            }
        }
        selection.reverse();
        selection
    }

    fn brute_gf2_rank(mut rows: Vec<u64>, columns: usize) -> usize {
        let mut rank = 0usize;
        for column in 0..columns {
            let Some(pivot) = (rank..rows.len()).find(|&row| rows[row] & (1u64 << column) != 0)
            else {
                continue;
            };
            rows.swap(rank, pivot);
            let pivot_row = rows[rank];
            for row in &mut rows[rank + 1..] {
                if *row & (1u64 << column) != 0 {
                    *row ^= pivot_row;
                }
            }
            rank += 1;
        }
        rank
    }

    fn brute_maximum_gf2_prefix_cut_rank(graph: &PrimalGraph, order: &[u32]) -> usize {
        assert!(graph.variables() <= 64);
        let mut position = vec![0usize; graph.variables() + 1];
        for (index, &wire) in order.iter().enumerate() {
            position[wire as usize] = index;
        }
        (1..=graph.variables())
            .map(|cut| {
                let rows = order[..cut]
                    .iter()
                    .map(|&wire| {
                        graph.adjacency[wire as usize]
                            .iter()
                            .filter_map(|&neighbour| {
                                let neighbour_position = position[neighbour as usize];
                                (neighbour_position >= cut).then_some(1u64 << neighbour_position)
                            })
                            .fold(0u64, |row, entry| row | entry)
                    })
                    .collect::<Vec<_>>();
                brute_gf2_rank(rows, graph.variables())
            })
            .max()
            .unwrap_or(0)
    }

    fn next_permutation(values: &mut [u32]) -> bool {
        let Some(pivot) = (0..values.len().saturating_sub(1))
            .rev()
            .find(|&index| values[index] < values[index + 1])
        else {
            values.reverse();
            return false;
        };
        let successor = (pivot + 1..values.len())
            .rev()
            .find(|&index| values[pivot] < values[index])
            .expect("permutation pivot has a successor");
        values.swap(pivot, successor);
        values[pivot + 1..].reverse();
        true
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
        assert_eq!(forward.maximum_gf2_prefix_cut_rank, 1);
        let center_first = graph
            .execute_order(
                EliminationHeuristic::ReverseTopological,
                vec![3, 4, 2, 5, 1, 6],
            )
            .unwrap();
        assert_eq!(center_first.induced_width_upper_bound, 2);
        assert_eq!(center_first.maximum_live_boundary_bits, 2);
        assert_eq!(center_first.maximum_gf2_prefix_cut_rank, 2);
        assert_ne!(forward.order_sha256, center_first.order_sha256);
    }

    #[test]
    fn factor_table_cost_matches_the_inherited_exact_counter_and_censor() {
        let graph = PrimalGraph::from_edges(3, &[(1, 2), (2, 3)]);
        let exact = graph
            .execute_order(EliminationHeuristic::ReverseTopological, vec![1, 2, 3])
            .unwrap();
        assert_eq!(exact.factor_table.peak_log2_entries, 2);
        assert_eq!(exact.factor_table.peak_entries, "4");
        assert_eq!(exact.factor_table.peak_payload_bytes, "4");
        assert!(!exact.factor_table.operations_censored);
        assert_eq!(exact.factor_table.exact_operations.as_deref(), Some("18"));

        let variables = 27usize;
        let edges = (1..=variables as u32)
            .flat_map(|left| (left + 1..=variables as u32).map(move |right| (left, right)))
            .collect::<Vec<_>>();
        let clique = PrimalGraph::from_edges(variables, &edges);
        let censored = clique.reverse_topological_order().unwrap();
        assert_eq!(censored.factor_table.peak_log2_entries, 27);
        assert_eq!(censored.factor_table.peak_entries, "134217728");
        assert_eq!(censored.factor_table.peak_payload_bytes, "134217728");
        assert!(censored.factor_table.operations_censored);
        assert_eq!(censored.factor_table.exact_operations, None);

        assert_eq!(
            decimal_power_of_two(128),
            "340282366920938463463374607431768211456"
        );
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

    #[test]
    fn minimax_mcs_m_matches_literal_path_search_exhaustively() {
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
            let minimax = graph.mcs_m_order().unwrap();
            let literal = brute_mcs_m_order(&graph);
            assert_eq!(minimax.order, literal, "mask={mask}");
            assert_eq!(
                graph
                    .execute_order(EliminationHeuristic::McsM, literal)
                    .unwrap()
                    .induced_width_upper_bound,
                minimax.induced_width_upper_bound,
                "mask={mask}"
            );
        }
    }

    #[test]
    fn dynamic_prefix_cut_rank_matches_fresh_elimination_exhaustively() {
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
            let mut order = (1..=vertices as u32).collect::<Vec<_>>();
            loop {
                assert_eq!(
                    graph.maximum_gf2_prefix_cut_rank(&order).unwrap(),
                    brute_maximum_gf2_prefix_cut_rank(&graph, &order),
                    "mask={mask} order={order:?}"
                );
                if !next_permutation(&mut order) {
                    break;
                }
            }
        }
    }
}
