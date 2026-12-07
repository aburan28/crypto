//! Exact stopping-event analysis for a fixed-terminal natural relation capture.

use serde_json::{json, Map, Value};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs;
use std::path::Path;

const MODULUS: u64 = 2_147_446_831;
const TARGET_COLUMN: u64 = u32::MAX as u64;
const RHS_COLUMN: u64 = u64::MAX;

type Sparse = BTreeMap<u64, u64>;

fn mul(a: u64, b: u64) -> u64 {
    (a as u128 * b as u128 % MODULUS as u128) as u64
}

fn inverse(value: u64) -> u64 {
    let mut base = value;
    let mut exponent = MODULUS - 2;
    let mut result = 1;
    while exponent != 0 {
        if exponent & 1 != 0 {
            result = mul(result, base);
        }
        base = mul(base, base);
        exponent >>= 1;
    }
    result
}

fn add_scaled(destination: &mut Sparse, source: &Sparse, scale: u64) {
    if scale == 0 {
        return;
    }
    for (&column, &coefficient) in source {
        let next =
            (destination.get(&column).copied().unwrap_or(0) + mul(scale, coefficient)) % MODULUS;
        if next == 0 {
            destination.remove(&column);
        } else {
            destination.insert(column, next);
        }
    }
}

#[derive(Clone)]
struct Row {
    id: usize,
    large: Sparse,
    small: Sparse,
    rhs: u64,
}

fn sparse(value: &Value) -> Result<Sparse, String> {
    let entries = value.as_array().ok_or("terms are not an array")?;
    let mut result = Sparse::new();
    let mut previous = None;
    for entry in entries {
        let pair = entry.as_array().ok_or("term is not a pair")?;
        if pair.len() != 2 {
            return Err("term is not length two".into());
        }
        let column = pair[0].as_u64().ok_or("column is not u64")?;
        let coefficient = pair[1].as_u64().ok_or("coefficient is not u64")? % MODULUS;
        if coefficient == 0 || previous.is_some_and(|old| old >= column) {
            return Err("terms are not strictly ordered and nonzero".into());
        }
        previous = Some(column);
        result.insert(column, coefficient);
    }
    Ok(result)
}

fn rows(value: &Value) -> Result<Vec<Row>, String> {
    let mut result = Vec::new();
    let mut previous = None;
    for raw in value.as_array().ok_or("admitted_rows is not an array")? {
        let id = raw["id"].as_u64().ok_or("row id is not u64")? as usize;
        if previous.is_some_and(|old| old >= id) {
            return Err("row ids are not strictly increasing".into());
        }
        previous = Some(id);
        let large = sparse(&raw["large"])?;
        if large.len() > 2 {
            return Err(format!("row {id} exceeds LP arity two"));
        }
        result.push(Row {
            id,
            large,
            small: sparse(&raw["small"])?,
            rhs: raw["rhs"].as_u64().ok_or("rhs is not u64")? % MODULUS,
        });
    }
    Ok(result)
}

#[derive(Default)]
struct Rank {
    pivots: BTreeMap<u64, Sparse>,
}

impl Rank {
    fn add(&mut self, mut row: Sparse) -> bool {
        for (&pivot, basis) in &self.pivots {
            if let Some(coefficient) = row.get(&pivot).copied() {
                add_scaled(&mut row, basis, MODULUS - coefficient);
            }
        }
        let Some((&pivot, &coefficient)) = row.first_key_value() else {
            return false;
        };
        let scale = inverse(coefficient);
        let original = row.clone();
        row.clear();
        add_scaled(&mut row, &original, scale);
        self.pivots.insert(pivot, row);
        true
    }

    fn len(&self) -> usize {
        self.pivots.len()
    }
}

#[derive(Clone)]
struct Carried {
    large: Sparse,
    small: Sparse,
    rhs: u64,
    weights: Sparse,
}

#[derive(Default)]
struct LargeEliminator {
    pivots: BTreeMap<u64, Carried>,
}

impl LargeEliminator {
    fn process(&mut self, mut row: Carried) -> (bool, Carried) {
        for (&pivot, basis) in &self.pivots {
            let Some(coefficient) = row.large.get(&pivot).copied() else {
                continue;
            };
            let scale = MODULUS - coefficient;
            add_scaled(&mut row.large, &basis.large, scale);
            add_scaled(&mut row.small, &basis.small, scale);
            row.rhs = (row.rhs + mul(scale, basis.rhs)) % MODULUS;
            add_scaled(&mut row.weights, &basis.weights, scale);
        }
        let Some((&pivot, &coefficient)) = row.large.first_key_value() else {
            return (false, row);
        };
        let scale = inverse(coefficient);
        let mut normalized = Carried {
            large: Sparse::new(),
            small: Sparse::new(),
            rhs: mul(row.rhs, scale),
            weights: Sparse::new(),
        };
        add_scaled(&mut normalized.large, &row.large, scale);
        add_scaled(&mut normalized.small, &row.small, scale);
        add_scaled(&mut normalized.weights, &row.weights, scale);
        self.pivots.insert(pivot, normalized.clone());
        (true, normalized)
    }

    fn len(&self) -> usize {
        self.pivots.len()
    }
}

#[derive(Default)]
struct GainDsu {
    parent: BTreeMap<u64, u64>,
    weight: BTreeMap<u64, u64>,
}

impl GainDsu {
    fn find(&mut self, vertex: u64) -> (u64, u64) {
        let parent = *self.parent.entry(vertex).or_insert(vertex);
        self.weight.entry(vertex).or_insert(1);
        if parent == vertex {
            return (vertex, 1);
        }
        let (root, parent_weight) = self.find(parent);
        let value = mul(self.weight[&vertex], parent_weight);
        self.parent.insert(vertex, root);
        self.weight.insert(vertex, value);
        (root, value)
    }

    fn add(&mut self, large: &Sparse) -> (bool, bool) {
        let mut edge = large.iter();
        let (&u, &a) = edge.next().expect("two-entry edge");
        let (&v, &b) = edge.next().expect("two-entry edge");
        assert!(edge.next().is_none());
        let (root_u, potential_u) = self.find(u);
        let (root_v, potential_v) = self.find(v);
        let gain = mul(MODULUS - a, inverse(b));
        if root_u == root_v {
            let implied = mul(potential_v, inverse(potential_u));
            return (true, implied == gain);
        }
        self.parent.insert(root_v, root_u);
        self.weight
            .insert(root_v, mul(mul(gain, potential_u), inverse(potential_v)));
        (false, false)
    }
}

fn event(
    panel_position: usize,
    row: &Row,
    reduced: &Carried,
    lp_rank: usize,
    vertices: usize,
) -> Value {
    json!({
        "panel_position": panel_position,
        "source_position": row.id + 1,
        "lp_rank": lp_rank,
        "observed_large_columns": vertices,
        "projected_target_coefficient": reduced.small.get(&TARGET_COLUMN).copied().unwrap_or(0),
        "projected_small_nonzeros": reduced.small.len(),
        "projected_rhs": reduced.rhs,
        "witness": reduced.weights.iter().map(|(&id, &coefficient)| json!([id, coefficient])).collect::<Vec<_>>(),
    })
}

fn analyze(input: &[Row], exactly_two: bool) -> Value {
    let selected: Vec<_> = input
        .iter()
        .filter(|row| !exactly_two || row.large.len() == 2)
        .collect();
    let mut eliminator = LargeEliminator::default();
    let mut projected = Rank::default();
    let mut without_target = Rank::default();
    let mut augmented = Rank::default();
    let mut dsu = exactly_two.then(GainDsu::default);
    let mut vertices = BTreeSet::new();
    let mut first_graph = None;
    let mut first_balanced = None;
    let mut first_dependency = None;
    let mut first_target = None;
    let mut first_projected = None;
    let mut first_unique = None;
    let mut dependencies = 0;
    let mut target_dependencies = 0;

    for (offset, row) in selected.iter().enumerate() {
        let position = offset + 1;
        vertices.extend(row.large.keys().copied());
        if let Some(graph) = &mut dsu {
            let (closes, balanced) = graph.add(&row.large);
            if closes && first_graph.is_none() {
                first_graph =
                    Some(json!({"panel_position": position, "source_position": row.id + 1}));
            }
            if balanced && first_balanced.is_none() {
                first_balanced =
                    Some(json!({"panel_position": position, "source_position": row.id + 1}));
            }
        }
        let mut weights = Sparse::new();
        weights.insert(row.id as u64, 1);
        let (independent, reduced) = eliminator.process(Carried {
            large: row.large.clone(),
            small: row.small.clone(),
            rhs: row.rhs,
            weights,
        });
        if independent {
            continue;
        }
        dependencies += 1;
        let record = event(position, row, &reduced, eliminator.len(), vertices.len());
        if first_dependency.is_none() {
            first_dependency = Some(record.clone());
        }
        if reduced.small.contains_key(&TARGET_COLUMN) {
            target_dependencies += 1;
            if first_target.is_none() {
                first_target = Some(record.clone());
            }
        }
        let increased = projected.add(reduced.small.clone());
        let mut no_target = reduced.small.clone();
        no_target.remove(&TARGET_COLUMN);
        without_target.add(no_target);
        let mut with_rhs = reduced.small.clone();
        if reduced.rhs != 0 {
            with_rhs.insert(RHS_COLUMN, reduced.rhs);
        }
        augmented.add(with_rhs);
        if increased && first_projected.is_none() {
            first_projected = Some(record.clone());
        }
        if projected.len() == without_target.len() + 1
            && augmented.len() == projected.len()
            && first_unique.is_none()
        {
            first_unique = Some(record);
        }
    }
    let consistent = augmented.len() == projected.len();
    json!({
        "selection": if exactly_two { "exactly_two_large" } else { "all_admitted_arity_le_2" },
        "source_rows_observed": input.len(),
        "panel_rows": selected.len(),
        "distinct_large_columns_observed": vertices.len(),
        "source_censor_position": input.last().map_or(0, |row| row.id + 1),
        "lp_rank": eliminator.len(),
        "lp_left_nullity": selected.len() - eliminator.len(),
        "dependency_count": dependencies,
        "target_projecting_dependencies": target_dependencies,
        "projected_rank": projected.len(),
        "projected_rank_without_target": without_target.len(),
        "augmented_rank": augmented.len(),
        "consistent": consistent,
        "target_unique_at_censor": consistent && projected.len() == without_target.len() + 1,
        "events": {
            "first_graph_cycle": first_graph,
            "first_balanced_simple_cycle": first_balanced,
            "first_lp_dependency": first_dependency,
            "first_nonzero_target_projection": first_target,
            "first_projected_rank_increase": first_projected,
            "first_exact_target_uniqueness": first_unique,
        },
    })
}

fn validate_capture(capture: &Value) -> Result<(), String> {
    let configured = capture["configured_query_count"]
        .as_u64()
        .ok_or("missing configured query count")?;
    let executed = capture["executed_query_count"]
        .as_u64()
        .ok_or("missing executed query count")?;
    if capture["capture_fixed_terminal"] != true || configured != executed {
        return Err("capture did not reach its fixed terminal query count".into());
    }
    let queries = capture["queries"]
        .as_array()
        .ok_or("queries are not an array")?;
    let relation_rows = capture["relation_rows"]
        .as_array()
        .ok_or("relation_rows are not an array")?;
    if queries.len() as u64 != executed {
        return Err("query array length differs from terminal count".into());
    }
    let pair_entries = capture["pair_entries"]
        .as_u64()
        .ok_or("missing pair_entries")?;
    let mut accepted = 0u64;
    for (label, query) in queries.iter().enumerate() {
        if query["label"].as_u64() != Some(label as u64) {
            return Err("query labels are not consecutive".into());
        }
        let ledger = &query["probe_ledger"];
        if ledger["schema"] != "ic-natural-cycle-probe-ledger/v1"
            || ledger["left_probes"].as_u64() != Some(pair_entries)
            || ledger["sha256"]
                .as_str()
                .is_none_or(|value| value.len() != 64)
        {
            return Err(format!("invalid probe ledger at query {label}"));
        }
        accepted += ledger["accepted_relation"]
            .as_u64()
            .ok_or("missing accepted count")?;
    }
    if accepted != relation_rows.len() as u64 {
        return Err("accepted ledger count differs from retained relations".into());
    }
    Ok(())
}

fn run(input: &Path, output: &Path) -> Result<(), String> {
    let bytes = fs::read(input).map_err(|error| error.to_string())?;
    let capture: Value = serde_json::from_slice(&bytes).map_err(|error| error.to_string())?;
    validate_capture(&capture)?;
    let mut k_results = Map::new();
    let panels = capture["nested_k_panels"]
        .as_array()
        .ok_or("nested_k_panels is not an array")?;
    for panel in panels {
        let k = panel["k"].as_u64().ok_or("panel k is not u64")?;
        let parsed = rows(&panel["admitted_rows"])?;
        k_results.insert(
            k.to_string(),
            json!({
                "two_lp_only": analyze(&parsed, true),
                "all_admitted": analyze(&parsed, false),
            }),
        );
    }
    let result = json!({
        "schema": "ic-natural-cycle-scaling-trial/v1",
        "modulus": MODULUS,
        "target_column": TARGET_COLUMN,
        "input": {
            "path": input,
            "sha256": format!("{:x}", Sha256::digest(&bytes)),
            "seed": capture["seed"],
            "configured_query_count": capture["configured_query_count"],
            "executed_query_count": capture["executed_query_count"],
            "relation_rows": capture["relation_rows"].as_array().map_or(0, Vec::len),
        },
        "k_results": k_results,
    });
    fs::write(
        output,
        serde_json::to_vec_pretty(&result).map_err(|error| error.to_string())?,
    )
    .map_err(|error| error.to_string())
}

fn main() {
    let arguments: Vec<_> = env::args().collect();
    if arguments.len() != 3 {
        eprintln!("usage: natural-cycle-analyze <capture.json> <result.json>");
        std::process::exit(2);
    }
    if let Err(error) = run(Path::new(&arguments[1]), Path::new(&arguments[2])) {
        eprintln!("analysis refused: {error}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(id: usize, large: &[(u64, u64)], small: &[(u64, u64)]) -> Row {
        Row {
            id,
            large: large.iter().copied().collect(),
            small: small.iter().copied().collect(),
            rhs: 0,
        }
    }

    #[test]
    fn ordinary_cycle_is_not_a_balanced_dependency() {
        let triangle = [
            row(0, &[(0, 1), (1, 1)], &[(TARGET_COLUMN, 1)]),
            row(1, &[(1, 1), (2, 1)], &[(TARGET_COLUMN, 1)]),
            row(2, &[(0, 1), (2, 1)], &[(TARGET_COLUMN, 1)]),
        ];
        let result = analyze(&triangle, true);
        assert_eq!(result["events"]["first_graph_cycle"]["panel_position"], 3);
        assert!(result["events"]["first_lp_dependency"].is_null());
    }

    #[test]
    fn balanced_square_projects_and_identifies_target() {
        let square = [
            row(0, &[(0, 1), (1, 1)], &[(TARGET_COLUMN, 1)]),
            row(1, &[(1, 1), (2, 1)], &[(TARGET_COLUMN, 1)]),
            row(2, &[(2, 1), (3, 1)], &[(TARGET_COLUMN, 1)]),
            row(3, &[(0, 1), (3, 1)], &[(TARGET_COLUMN, 2)]),
        ];
        let result = analyze(&square, true);
        assert_eq!(
            result["events"]["first_balanced_simple_cycle"]["panel_position"],
            4
        );
        assert_eq!(result["events"]["first_lp_dependency"]["panel_position"], 4);
        assert_eq!(
            result["events"]["first_exact_target_uniqueness"]["panel_position"],
            4
        );
    }
}
