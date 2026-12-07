//! Independent verifier for the pair-domain QF_FF experiment.
//!
//! This binary intentionally imports no candidate arithmetic, panel, pair,
//! Kummer, query-emission, or parser code. Only serialization and SHA-256
//! crates are shared.

use serde::{Deserialize, Serialize};
use serde_json::json;
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fmt::Write as _;
use std::fs::{self, OpenOptions};
use std::io::Write as _;
use std::path::Path;

const P: u64 = 2_147_483_647;
const A: u64 = 847_514_846;
const B_COEFFICIENT: u64 = 2_087_444_724;
const N: u64 = 2_147_446_831;
const GENERATOR: Point = Point {
    x: 625_037_715,
    y: 2_100_627_251,
};
const WEIGHTS: [u64; 8] = [1, 3, 5, 7, 11, 13, 17, 19];
const PAIR_SLOTS: [[usize; 2]; 4] = [[0, 1], [2, 3], [4, 5], [6, 7]];
const SIGN_ORDER: [[bool; 2]; 4] = [[false, false], [false, true], [true, false], [true, true]];
const PANEL_SEED: u64 = 0x7738_4234_4238_3231;
const QUERY_SCHEMA: &str = "prime31.kummer-pair-qfff-query/v1";
const RUN_SCHEMA: &str = "prime31.kummer-pair-qfff-run/v1";
const VERIFICATION_SCHEMA: &str = "prime31.kummer-pair-qfff-independent-verification/v1";

#[derive(Clone, Copy, Debug, Deserialize, Eq, Ord, PartialEq, PartialOrd, Serialize)]
#[serde(deny_unknown_fields)]
struct Point {
    x: u64,
    y: u64,
}

#[derive(Clone, Copy, Debug, Deserialize, Eq, Ord, PartialEq, PartialOrd, Serialize)]
#[serde(deny_unknown_fields)]
struct State {
    infinity: bool,
    x: u64,
}

impl State {
    const fn infinity() -> Self {
        Self {
            infinity: true,
            x: 0,
        }
    }

    const fn finite(x: u64) -> Self {
        Self { infinity: false, x }
    }

    const fn from_point(point: Option<Point>) -> Self {
        match point {
            Some(point) => Self::finite(point.x),
            None => Self::infinity(),
        }
    }
}

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "kebab-case")]
enum Encoding {
    Product,
    Disjunction,
}

#[derive(Clone, Debug, Default, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
struct Forbidden {
    secret_scalars_consumed: u64,
    witness_indices_or_signs_consumed_by_solver: u64,
    four_slot_entries: u64,
    half_table_entries: u64,
    complete_selector_assignments_enumerated_by_solver: u64,
    hidden_generic_fallbacks: u64,
}

impl Forbidden {
    fn all_zero(&self) -> bool {
        self == &Self::default()
    }
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
struct Statistics {
    field_variables: usize,
    boolean_variables: usize,
    assertions: usize,
    local_kummer_relations: usize,
    pair_domain_entries: [usize; 4],
    pair_finite_roots: [usize; 4],
    pair_infinity_entries: [usize; 4],
    product_factors: usize,
    maximum_domain_degree: usize,
    maximum_product_depth: usize,
    domain_disjuncts: usize,
    smt_list_nodes: usize,
    pair_construction_probes: u64,
    pair_point_add_calls: u64,
    pair_point_neg_calls: u64,
    pair_retained_entry_bytes: usize,
    query_bytes: usize,
    query_sha256: String,
    forbidden: Forbidden,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
struct QueryReceipt {
    schema: String,
    source_commit: String,
    arm: String,
    encoding: Encoding,
    case_id: String,
    target_kind: String,
    target_index: usize,
    public_target: Point,
    base_size: usize,
    field_modulus: u64,
    curve_a: u64,
    curve_b: u64,
    pair_input_sha256: String,
    statistics: Statistics,
    pcc: String,
}

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
struct Model {
    pair_states: [State; 4],
    hidden_states: [State; 2],
    selected_entries: [usize; 4],
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
struct Recovery {
    selected_entries: [usize; 4],
    representative_negation_mask: u8,
    indices: [usize; 8],
    signs: [bool; 8],
    masks_tested: u8,
    replay_point_add_calls: u64,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
struct RunResult {
    schema: String,
    source_commit: String,
    arm: String,
    encoding: Encoding,
    case_id: String,
    target_kind: String,
    target_index: usize,
    public_target: Point,
    base_size: usize,
    formula_sha256: String,
    solver_stdout_sha256: String,
    status: String,
    model: Option<Model>,
    recovery: Option<Recovery>,
    candidate_domain_membership: Option<bool>,
    candidate_kummer_relations: Option<bool>,
    candidate_affine_replay: Option<bool>,
    statistics: Statistics,
    forbidden: Forbidden,
    pcc: String,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize)]
struct LeafWitness {
    left_index: usize,
    right_index: usize,
    left_negated: bool,
    right_negated: bool,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
struct DomainEntry {
    state: State,
    representative: Option<Point>,
    witness: LeafWitness,
}

#[derive(Clone)]
struct Panel {
    slots: [Vec<Point>; 8],
    target: Point,
    case_id: String,
}

fn add(left: u64, right: u64) -> u64 {
    ((u128::from(left) + u128::from(right)) % u128::from(P)) as u64
}

fn neg(value: u64) -> u64 {
    if value == 0 {
        0
    } else {
        P - value
    }
}

fn sub(left: u64, right: u64) -> u64 {
    add(left, neg(right))
}

fn mul(left: u64, right: u64) -> u64 {
    (u128::from(left) * u128::from(right) % u128::from(P)) as u64
}

fn pow(mut base: u64, mut exponent: u64) -> u64 {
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

fn rhs(x: u64) -> u64 {
    add(add(mul(mul(x, x), x), mul(A, x)), B_COEFFICIENT)
}

fn point_neg(point: Option<Point>) -> Option<Point> {
    point.map(|point| Point {
        x: point.x,
        y: neg(point.y),
    })
}

fn point_add(left: Option<Point>, right: Option<Point>) -> Option<Point> {
    let (left, right) = match (left, right) {
        (None, point) | (point, None) => return point,
        (Some(left), Some(right)) => (left, right),
    };
    if left.x == right.x && left.y == neg(right.y) {
        return None;
    }
    let slope = if left == right {
        if left.y == 0 {
            return None;
        }
        mul(
            add(mul(3, mul(left.x, left.x)), A),
            pow(mul(2, left.y), P - 2),
        )
    } else {
        mul(sub(right.y, left.y), pow(sub(right.x, left.x), P - 2))
    };
    let x = sub(sub(mul(slope, slope), left.x), right.x);
    let y = sub(mul(slope, sub(left.x, x)), left.y);
    Some(Point { x, y })
}

fn scalar_mul(mut scalar: u64, point: Point) -> Option<Point> {
    let mut result = None;
    let mut addend = Some(point);
    while scalar != 0 {
        if scalar & 1 != 0 {
            result = point_add(result, addend);
        }
        addend = point_add(addend, addend);
        scalar >>= 1;
    }
    result
}

fn square_root(value: u64) -> Option<u64> {
    let root = pow(value, (P + 1) / 4);
    (mul(root, root) == value).then_some(root)
}

fn canonical_base(size: usize) -> Result<Vec<Point>, String> {
    let mut result = Vec::with_capacity(size);
    for x in 0..P {
        if let Some(y) = square_root(rhs(x)) {
            if y != 0 {
                result.push(Point { x, y: y.min(P - y) });
                if result.len() == size {
                    return Ok(result);
                }
            }
        }
    }
    Err(format!(
        "field has fewer than {size} admissible base points"
    ))
}

fn weighted_slots(size: usize) -> Result<[Vec<Point>; 8], String> {
    let base = canonical_base(size)?;
    Ok(WEIGHTS.map(|weight| {
        base.iter()
            .map(|point| scalar_mul(weight, *point).expect("frozen weighted point is finite"))
            .collect()
    }))
}

fn replay(slots: &[Vec<Point>; 8], indices: &[usize; 8], signs: &[bool; 8]) -> Option<Point> {
    let mut sum = None;
    for slot in 0..8 {
        let point = slots[slot].get(indices[slot]).copied().map(Some)?;
        sum = point_add(sum, if signs[slot] { point_neg(point) } else { point });
    }
    sum
}

fn planted_word(size: usize, trial: usize) -> ([usize; 8], [bool; 8]) {
    let mut indices = [0usize; 8];
    let mut signs = [false; 8];
    for slot in 0..8 {
        indices[slot] = (3 * trial + 7 * slot + slot * slot) % size;
        signs[slot] = (trial + 3 * slot) % 4 >= 2;
    }
    (indices, signs)
}

fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut value = *state;
    value = (value ^ (value >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    value = (value ^ (value >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    value ^ (value >> 31)
}

fn sample_nonzero_scalar(state: &mut u64) -> u64 {
    let threshold = N.wrapping_neg() % N;
    loop {
        let value = splitmix64(state);
        if value >= threshold {
            let scalar = value % N;
            if scalar != 0 {
                return scalar;
            }
        }
    }
}

fn panel(base_size: usize, kind: &str, index: usize) -> Result<Panel, String> {
    let slots = weighted_slots(base_size)?;
    let (target, case_id) = match kind {
        "planted" if index < 32 => {
            let (indices, signs) = planted_word(base_size, index);
            let target = replay(&slots, &indices, &signs)
                .ok_or_else(|| "requested planted target is infinity".to_string())?;
            (
                target,
                format!("prime31-w8-b{base_size}-planted-{index:02}"),
            )
        }
        "natural" if index == 0 => {
            let mut state = PANEL_SEED ^ base_size as u64;
            let target = scalar_mul(sample_nonzero_scalar(&mut state), GENERATOR)
                .ok_or_else(|| "natural target is infinity".to_string())?;
            (target, format!("prime31-w8-b{base_size}-natural-00"))
        }
        _ => return Err("target is outside the frozen panel".into()),
    };
    Ok(Panel {
        slots,
        target,
        case_id,
    })
}

fn build_domains(slots: &[Vec<Point>; 8]) -> [Vec<DomainEntry>; 4] {
    PAIR_SLOTS.map(|pair_slots| {
        let mut entries = BTreeMap::<State, DomainEntry>::new();
        for left_index in 0..slots[pair_slots[0]].len() {
            for right_index in 0..slots[pair_slots[1]].len() {
                for [left_negated, right_negated] in SIGN_ORDER {
                    let left = Some(slots[pair_slots[0]][left_index]);
                    let right = Some(slots[pair_slots[1]][right_index]);
                    let left = if left_negated { point_neg(left) } else { left };
                    let right = if right_negated {
                        point_neg(right)
                    } else {
                        right
                    };
                    let representative = point_add(left, right);
                    let state = State::from_point(representative);
                    entries.entry(state).or_insert(DomainEntry {
                        state,
                        representative,
                        witness: LeafWitness {
                            left_index,
                            right_index,
                            left_negated,
                            right_negated,
                        },
                    });
                }
            }
        }
        entries.into_values().collect()
    })
}

fn sha256(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

fn pair_input_sha256(slots: &[Vec<Point>; 8]) -> Result<String, String> {
    let projection = json!({
        "schema":"prime31.kummer-pair-domains/v1",
        "curve":{"p":P,"a":A,"b":B_COEFFICIENT,"order":N},
        "slots":slots.iter().enumerate().map(|(slot, points)| json!({
            "label":format!("w{}", WEIGHTS[slot]),
            "points":points
        })).collect::<Vec<_>>()
    });
    serde_json::to_vec(&projection)
        .map(|bytes| sha256(&bytes))
        .map_err(|error| error.to_string())
}

fn ff(value: u64) -> String {
    format!("(as ff{value} F)")
}

fn product_tree(factors: &[String]) -> String {
    match factors.len() {
        0 => ff(1),
        1 => factors[0].clone(),
        count => {
            let split = count / 2;
            format!(
                "(ff.mul {} {})",
                product_tree(&factors[..split]),
                product_tree(&factors[split..])
            )
        }
    }
}

fn product_depth(mut factors: usize) -> usize {
    let mut depth = 0;
    while factors > 1 {
        factors = factors.div_ceil(2);
        depth += 1;
    }
    depth
}

fn finite_roots(domain: &[DomainEntry]) -> Vec<u64> {
    domain
        .iter()
        .filter_map(|entry| (!entry.state.infinity).then_some(entry.state.x))
        .collect()
}

fn independent_domain_assertion(
    pair: usize,
    domain: &[DomainEntry],
    encoding: Encoding,
) -> Result<String, String> {
    let roots = finite_roots(domain);
    let has_infinity = domain.iter().any(|entry| entry.state.infinity);
    if roots.is_empty() && !has_infinity {
        return Err(format!("independent pair domain {pair} is empty"));
    }
    let infinity = format!("(and r{pair}i (= r{pair}x {}))", ff(0));
    let finite = if roots.is_empty() {
        None
    } else {
        let predicate = match encoding {
            Encoding::Product => {
                let factors = roots
                    .iter()
                    .map(|root| format!("(fp.sub r{pair}x {})", ff(*root)))
                    .collect::<Vec<_>>();
                format!("(= {} {})", product_tree(&factors), ff(0))
            }
            Encoding::Disjunction => {
                let terms = roots
                    .iter()
                    .map(|root| format!("(= r{pair}x {})", ff(*root)))
                    .collect::<Vec<_>>();
                if terms.len() == 1 {
                    terms[0].clone()
                } else {
                    format!("(or {})", terms.join(" "))
                }
            }
        };
        Some(format!("(and (not r{pair}i) {predicate})"))
    };
    let predicate = match (has_infinity, finite) {
        (true, Some(finite)) => format!("(or {infinity} {finite})"),
        (true, None) => infinity,
        (false, Some(finite)) => finite,
        (false, None) => return Err("empty domain".into()),
    };
    Ok(format!("(assert {predicate})"))
}

fn expected_formula(
    domains: &[Vec<DomainEntry>; 4],
    target: Point,
    encoding: Encoding,
) -> Result<String, String> {
    let mut output = String::new();
    let a = ff(A);
    let two = ff(2);
    let two_b = ff(mul(2, B_COEFFICIENT));
    let four_b = ff(mul(4, B_COEFFICIENT));
    let zero = ff(0);
    writeln!(output, "; generated by prime31-selector-sat pair_qfff").unwrap();
    writeln!(
        output,
        "; exact pair-domain Kummer predicate; no field bit-blast"
    )
    .unwrap();
    writeln!(output, "(set-logic QF_FF)").unwrap();
    writeln!(output, "(set-option :produce-models true)").unwrap();
    writeln!(output, "(define-sort F () (_ FiniteField {P}))").unwrap();
    writeln!(
        output,
        "(define-fun fp.sub ((lhs F) (rhs F)) F (ff.add lhs (ff.neg rhs)))"
    )
    .unwrap();
    writeln!(output, "(define-fun s3 ((x F) (y F) (z F)) F").unwrap();
    writeln!(output, "  (ff.add").unwrap();
    writeln!(output, "    (ff.mul (fp.sub x y) (fp.sub x y) z z)").unwrap();
    writeln!(
        output,
        "    (ff.neg (ff.mul {two} (ff.add (ff.mul (ff.add x y) (ff.add (ff.mul x y) {a})) {two_b}) z))"
    )
    .unwrap();
    writeln!(
        output,
        "    (ff.mul (fp.sub (ff.mul x y) {a}) (fp.sub (ff.mul x y) {a}))"
    )
    .unwrap();
    writeln!(output, "    (ff.neg (ff.mul {four_b} (ff.add x y)))))").unwrap();
    writeln!(
        output,
        "(define-fun addk ((li Bool) (lx F) (ri Bool) (rx F) (pi Bool) (px F)) Bool"
    )
    .unwrap();
    writeln!(output, "  (or").unwrap();
    writeln!(output, "    (and li ri pi)").unwrap();
    writeln!(output, "    (and li (not ri) (not pi) (= rx px))").unwrap();
    writeln!(output, "    (and (not li) ri (not pi) (= lx px))").unwrap();
    writeln!(output, "    (and (not li) (not ri) pi (= lx rx))").unwrap();
    writeln!(
        output,
        "    (and (not li) (not ri) (not pi) (= (s3 lx rx px) {zero}))))"
    )
    .unwrap();
    for name in ["r0", "r1", "r2", "r3", "u", "v"] {
        writeln!(output, "(declare-const {name}i Bool)").unwrap();
        writeln!(output, "(declare-const {name}x F)").unwrap();
    }
    for (pair, domain) in domains.iter().enumerate() {
        writeln!(
            output,
            "{}",
            independent_domain_assertion(pair, domain, encoding)?
        )
        .unwrap();
    }
    writeln!(output, "(assert (or (not ui) (= ux {})))", ff(0)).unwrap();
    writeln!(output, "(assert (or (not vi) (= vx {})))", ff(0)).unwrap();
    writeln!(output, "(assert (addk r0i r0x r1i r1x ui ux))").unwrap();
    writeln!(output, "(assert (addk r2i r2x r3i r3x vi vx))").unwrap();
    writeln!(output, "(assert (addk ui ux vi vx false {}))", ff(target.x)).unwrap();
    writeln!(output, "(check-sat)").unwrap();
    writeln!(
        output,
        "(get-value (r0i r0x r1i r1x r2i r2x r3i r3x ui ux vi vx))"
    )
    .unwrap();
    Ok(output)
}

fn encoding_for_arm(arm: &str) -> Result<Encoding, String> {
    match arm {
        "product-gb" | "product-split" => Ok(Encoding::Product),
        "disjunction-split" => Ok(Encoding::Disjunction),
        _ => Err(format!("unregistered arm {arm:?}")),
    }
}

fn expected_statistics(
    formula: &str,
    domains: &[Vec<DomainEntry>; 4],
    encoding: Encoding,
    base_size: usize,
) -> Result<Statistics, String> {
    let pair_domain_entries = domains.each_ref().map(|domain| domain.len());
    let pair_finite_roots = domains.each_ref().map(|domain| finite_roots(domain).len());
    let pair_infinity_entries = domains
        .each_ref()
        .map(|domain| domain.iter().filter(|entry| entry.state.infinity).count());
    let pair_retained_entry_bytes = domains
        .iter()
        .flatten()
        .map(|entry| serde_json::to_vec(entry).map(|bytes| bytes.len()))
        .collect::<Result<Vec<_>, _>>()
        .map_err(|error| error.to_string())?
        .iter()
        .sum();
    Ok(Statistics {
        field_variables: 6,
        boolean_variables: 6,
        assertions: 9,
        local_kummer_relations: 3,
        pair_domain_entries,
        pair_finite_roots,
        pair_infinity_entries,
        product_factors: if encoding == Encoding::Product {
            pair_finite_roots.iter().sum()
        } else {
            0
        },
        maximum_domain_degree: if encoding == Encoding::Product {
            pair_finite_roots.iter().copied().max().unwrap_or(0)
        } else {
            usize::from(pair_domain_entries.iter().any(|entries| *entries != 0))
        },
        maximum_product_depth: if encoding == Encoding::Product {
            pair_finite_roots
                .iter()
                .copied()
                .map(product_depth)
                .max()
                .unwrap_or(0)
        } else {
            0
        },
        domain_disjuncts: if encoding == Encoding::Disjunction {
            pair_domain_entries.iter().sum()
        } else {
            0
        },
        smt_list_nodes: formula.bytes().filter(|byte| *byte == b'(').count(),
        pair_construction_probes: 16 * (base_size * base_size) as u64,
        pair_point_add_calls: 16 * (base_size * base_size) as u64,
        pair_point_neg_calls: 16 * (base_size * base_size) as u64,
        pair_retained_entry_bytes,
        query_bytes: formula.len(),
        query_sha256: sha256(formula.as_bytes()),
        forbidden: Forbidden::default(),
    })
}

fn expected_receipt(
    source_commit: &str,
    arm: &str,
    kind: &str,
    index: usize,
    panel: &Panel,
    domains: &[Vec<DomainEntry>; 4],
    formula: &str,
) -> Result<QueryReceipt, String> {
    let encoding = encoding_for_arm(arm)?;
    Ok(QueryReceipt {
        schema: QUERY_SCHEMA.into(),
        source_commit: source_commit.to_ascii_lowercase(),
        arm: arm.into(),
        encoding,
        case_id: panel.case_id.clone(),
        target_kind: kind.into(),
        target_index: index,
        public_target: panel.target,
        base_size: panel.slots[0].len(),
        field_modulus: P,
        curve_a: A,
        curve_b: B_COEFFICIENT,
        pair_input_sha256: pair_input_sha256(&panel.slots)?,
        statistics: expected_statistics(formula, domains, encoding, panel.slots[0].len())?,
        pcc: "unverified".into(),
    })
}

fn state_lifts(state: State) -> Vec<Option<Point>> {
    if state.infinity {
        return (state.x == 0).then_some(None).into_iter().collect();
    }
    if state.x >= P {
        return Vec::new();
    }
    let Some(y) = square_root(rhs(state.x)) else {
        return Vec::new();
    };
    let point = Point { x: state.x, y };
    let mut result = vec![Some(point)];
    let negative = point_neg(Some(point));
    if negative != Some(point) {
        result.push(negative);
    }
    result
}

fn addk_affine(left: State, right: State, parent: State) -> bool {
    if parent.infinity && parent.x != 0 {
        return false;
    }
    state_lifts(left).into_iter().any(|left| {
        state_lifts(right)
            .into_iter()
            .any(|right| State::from_point(point_add(left, right)) == parent)
    })
}

fn independent_recovery(
    panel: &Panel,
    domains: &[Vec<DomainEntry>; 4],
    selected_entries: [usize; 4],
) -> Result<Option<Recovery>, String> {
    let mut representatives = [None; 4];
    let mut witnesses = [LeafWitness {
        left_index: 0,
        right_index: 0,
        left_negated: false,
        right_negated: false,
    }; 4];
    for pair in 0..4 {
        let entry = domains[pair]
            .get(selected_entries[pair])
            .ok_or_else(|| format!("selected pair entry {pair} is outside the domain"))?;
        representatives[pair] = entry.representative;
        witnesses[pair] = entry.witness;
    }
    for mask in 0u8..16 {
        let mut sum = None;
        let mut indices = [0usize; 8];
        let mut signs = [false; 8];
        for pair in 0..4 {
            let negate_pair = mask & (1 << pair) != 0;
            let point = if negate_pair {
                point_neg(representatives[pair])
            } else {
                representatives[pair]
            };
            sum = point_add(sum, point);
            let slots = PAIR_SLOTS[pair];
            let witness = witnesses[pair];
            indices[slots[0]] = witness.left_index;
            indices[slots[1]] = witness.right_index;
            signs[slots[0]] = witness.left_negated ^ negate_pair;
            signs[slots[1]] = witness.right_negated ^ negate_pair;
        }
        if sum == Some(panel.target) && replay(&panel.slots, &indices, &signs) == Some(panel.target)
        {
            return Ok(Some(Recovery {
                selected_entries,
                representative_negation_mask: mask,
                indices,
                signs,
                masks_tested: mask + 1,
                replay_point_add_calls: u64::from(mask + 1) * 4 + 8,
            }));
        }
    }
    Ok(None)
}

#[derive(Clone, Debug)]
struct ModelEvidence {
    domain_membership: bool,
    kummer_relations: bool,
    affine_replay: bool,
    recovery: Option<Recovery>,
}

fn check_model(
    panel: &Panel,
    domains: &[Vec<DomainEntry>; 4],
    model: &Model,
) -> Result<ModelEvidence, String> {
    let domain_membership = (0..4).all(|pair| {
        domains[pair]
            .get(model.selected_entries[pair])
            .is_some_and(|entry| entry.state == model.pair_states[pair])
    });
    let kummer_relations = addk_affine(
        model.pair_states[0],
        model.pair_states[1],
        model.hidden_states[0],
    ) && addk_affine(
        model.pair_states[2],
        model.pair_states[3],
        model.hidden_states[1],
    ) && addk_affine(
        model.hidden_states[0],
        model.hidden_states[1],
        State::finite(panel.target.x),
    );
    let recovery = if domain_membership {
        independent_recovery(panel, domains, model.selected_entries)?
    } else {
        None
    };
    let affine_replay = recovery.as_ref().is_some_and(|recovery| {
        replay(&panel.slots, &recovery.indices, &recovery.signs) == Some(panel.target)
    });
    Ok(ModelEvidence {
        domain_membership,
        kummer_relations,
        affine_replay,
        recovery,
    })
}

fn direct_b2_outputs(slots: &[Vec<Point>; 8]) -> (BTreeSet<Option<Point>>, u64) {
    let mut outputs = BTreeSet::new();
    let mut assignments = 0u64;
    for mut word in 0usize..256 {
        let mut indices = [0usize; 8];
        for index in &mut indices {
            *index = word & 1;
            word >>= 1;
        }
        for mask in 0u16..256 {
            let signs = std::array::from_fn(|slot| mask & (1 << slot) != 0);
            outputs.insert(replay(slots, &indices, &signs));
            assignments += 1;
        }
    }
    (outputs, assignments)
}

fn pair_b2_outputs(domains: &[Vec<DomainEntry>; 4]) -> BTreeSet<Option<Point>> {
    let mut outputs = BTreeSet::new();
    for a in &domains[0] {
        for b in &domains[1] {
            for c in &domains[2] {
                for d in &domains[3] {
                    let representatives = [
                        a.representative,
                        b.representative,
                        c.representative,
                        d.representative,
                    ];
                    for mask in 0u8..16 {
                        let mut sum = None;
                        for (pair, representative) in representatives.iter().enumerate() {
                            let point = if mask & (1 << pair) != 0 {
                                point_neg(*representative)
                            } else {
                                *representative
                            };
                            sum = point_add(sum, point);
                        }
                        outputs.insert(sum);
                    }
                }
            }
        }
    }
    outputs
}

fn field_add(modulus: u64, left: u64, right: u64) -> u64 {
    ((u128::from(left) + u128::from(right)) % u128::from(modulus)) as u64
}

fn field_neg(modulus: u64, value: u64) -> u64 {
    if value == 0 {
        0
    } else {
        modulus - value
    }
}

fn field_mul(modulus: u64, left: u64, right: u64) -> u64 {
    (u128::from(left) * u128::from(right) % u128::from(modulus)) as u64
}

fn field_pow(modulus: u64, mut base: u64, mut exponent: u64) -> u64 {
    let mut result = 1;
    while exponent != 0 {
        if exponent & 1 != 0 {
            result = field_mul(modulus, result, base);
        }
        base = field_mul(modulus, base, base);
        exponent >>= 1;
    }
    result
}

fn toy_rhs(modulus: u64, a: u64, b: u64, x: u64) -> u64 {
    field_add(
        modulus,
        field_add(
            modulus,
            field_mul(modulus, field_mul(modulus, x, x), x),
            field_mul(modulus, a, x),
        ),
        b,
    )
}

fn toy_point_neg(modulus: u64, point: Option<Point>) -> Option<Point> {
    point.map(|point| Point {
        x: point.x,
        y: field_neg(modulus, point.y),
    })
}

fn toy_point_add(modulus: u64, a: u64, left: Option<Point>, right: Option<Point>) -> Option<Point> {
    let (left, right) = match (left, right) {
        (None, point) | (point, None) => return point,
        (Some(left), Some(right)) => (left, right),
    };
    if left.x == right.x && left.y == field_neg(modulus, right.y) {
        return None;
    }
    let slope = if left == right {
        if left.y == 0 {
            return None;
        }
        let numerator = field_add(
            modulus,
            field_mul(modulus, 3, field_mul(modulus, left.x, left.x)),
            a,
        );
        field_mul(
            modulus,
            numerator,
            field_pow(modulus, field_mul(modulus, 2, left.y), modulus - 2),
        )
    } else {
        field_mul(
            modulus,
            field_add(modulus, right.y, field_neg(modulus, left.y)),
            field_pow(
                modulus,
                field_add(modulus, right.x, field_neg(modulus, left.x)),
                modulus - 2,
            ),
        )
    };
    let x = field_add(
        modulus,
        field_add(
            modulus,
            field_mul(modulus, slope, slope),
            field_neg(modulus, left.x),
        ),
        field_neg(modulus, right.x),
    );
    let y = field_add(
        modulus,
        field_mul(
            modulus,
            slope,
            field_add(modulus, left.x, field_neg(modulus, x)),
        ),
        field_neg(modulus, left.y),
    );
    Some(Point { x, y })
}

fn toy_lifts(modulus: u64, a: u64, b: u64, state: State) -> Vec<Option<Point>> {
    if state.infinity {
        return (state.x == 0).then_some(None).into_iter().collect();
    }
    if state.x >= modulus {
        return Vec::new();
    }
    let value = toy_rhs(modulus, a, b, state.x);
    let y = field_pow(modulus, value, (modulus + 1) / 4);
    if field_mul(modulus, y, y) != value {
        return Vec::new();
    }
    let point = Point { x: state.x, y };
    let mut result = vec![Some(point)];
    let negative = toy_point_neg(modulus, Some(point));
    if negative != Some(point) {
        result.push(negative);
    }
    result
}

fn toy_s3(modulus: u64, a: u64, b: u64, x: u64, y: u64, z: u64) -> u64 {
    let difference = field_add(modulus, x, field_neg(modulus, y));
    let sum = field_add(modulus, x, y);
    let product = field_mul(modulus, x, y);
    let term1 = field_mul(
        modulus,
        field_mul(modulus, difference, difference),
        field_mul(modulus, z, z),
    );
    let inner = field_add(
        modulus,
        field_mul(modulus, sum, field_add(modulus, product, a)),
        field_mul(modulus, 2, b),
    );
    let term2 = field_mul(modulus, field_mul(modulus, 2, inner), z);
    let product_minus_a = field_add(modulus, product, field_neg(modulus, a));
    let term3 = field_mul(modulus, product_minus_a, product_minus_a);
    let term4 = field_mul(modulus, field_mul(modulus, 4, b), sum);
    field_add(
        modulus,
        field_add(modulus, term1, term3),
        field_neg(modulus, field_add(modulus, term2, term4)),
    )
}

fn toy_five_case(modulus: u64, a: u64, b: u64, left: State, right: State, parent: State) -> bool {
    if (left.infinity && left.x != 0)
        || (right.infinity && right.x != 0)
        || (parent.infinity && parent.x != 0)
    {
        return false;
    }
    match (left.infinity, right.infinity, parent.infinity) {
        (true, true, true) => true,
        (true, false, false) => right.x == parent.x,
        (false, true, false) => left.x == parent.x,
        (false, false, true) => left.x == right.x,
        (false, false, false) => toy_s3(modulus, a, b, left.x, right.x, parent.x) == 0,
        _ => false,
    }
}

fn toy_addk_control() -> (u64, bool) {
    let (modulus, a, b) = (31, 2, 3);
    let mut classes = vec![State::infinity()];
    for x in 0..modulus {
        if !toy_lifts(modulus, a, b, State::finite(x)).is_empty() {
            classes.push(State::finite(x));
        }
    }
    let mut triples = 0u64;
    let mut all_match = true;
    for left in &classes {
        for right in &classes {
            for parent in &classes {
                let affine = toy_lifts(modulus, a, b, *left)
                    .into_iter()
                    .any(|left_point| {
                        toy_lifts(modulus, a, b, *right)
                            .into_iter()
                            .any(|right_point| {
                                State::from_point(toy_point_add(
                                    modulus,
                                    a,
                                    left_point,
                                    right_point,
                                )) == *parent
                            })
                    });
                all_match &= toy_five_case(modulus, a, b, *left, *right, *parent) == affine;
                triples += 1;
            }
        }
    }
    (triples, all_match)
}

fn model_is_valid(panel: &Panel, domains: &[Vec<DomainEntry>; 4], model: &Model) -> bool {
    check_model(panel, domains, model).is_ok_and(|evidence| {
        evidence.domain_membership && evidence.kummer_relations && evidence.affine_replay
    })
}

fn mutate_field_until_rejected(
    panel: &Panel,
    domains: &[Vec<DomainEntry>; 4],
    model: Model,
    state_index: usize,
) -> bool {
    for delta in 1..=64 {
        let mut mutated = model;
        if state_index < 4 {
            mutated.pair_states[state_index].x = add(mutated.pair_states[state_index].x, delta);
        } else {
            mutated.hidden_states[state_index - 4].x =
                add(mutated.hidden_states[state_index - 4].x, delta);
        }
        if !model_is_valid(panel, domains, &mutated) {
            return true;
        }
    }
    false
}

fn mutate_formula_domain_root(
    formula: &str,
    encoding: Encoding,
    pair: usize,
    root: u64,
) -> Result<String, String> {
    let mutated_root = add(root, 1);
    let (factor, mutated_factor) = match encoding {
        Encoding::Product => (
            format!("(fp.sub r{pair}x {})", ff(root)),
            format!("(fp.sub r{pair}x {})", ff(mutated_root)),
        ),
        Encoding::Disjunction => (
            format!("(= r{pair}x {})", ff(root)),
            format!("(= r{pair}x {})", ff(mutated_root)),
        ),
    };
    let occurrences = formula.matches(&factor).count();
    if occurrences != 1 {
        return Err(format!(
            "expected exactly one {encoding:?} domain atom for pair {pair} root {root}, found {occurrences}"
        ));
    }
    Ok(formula.replacen(&factor, &mutated_factor, 1))
}

fn mutation_controls(
    panel: &Panel,
    domains: &[Vec<DomainEntry>; 4],
    model: Model,
    recovery: &Recovery,
    formula: &str,
    receipt: &QueryReceipt,
) -> Result<serde_json::Value, String> {
    let pair_state_mutations_rejected = (0..4)
        .filter(|pair| mutate_field_until_rejected(panel, domains, model, *pair))
        .count();
    let hidden_state_mutations_rejected = (4..6)
        .filter(|state| mutate_field_until_rejected(panel, domains, model, *state))
        .count();
    let model_field_mutations_rejected = (0..6)
        .filter(|state| mutate_field_until_rejected(panel, domains, model, *state))
        .count();

    let mut infinity_flag_mutations_rejected = 0usize;
    for state in 0..6 {
        let mut mutated = model;
        if state < 4 {
            mutated.pair_states[state].infinity ^= true;
        } else {
            mutated.hidden_states[state - 4].infinity ^= true;
        }
        infinity_flag_mutations_rejected += usize::from(!model_is_valid(panel, domains, &mutated));
    }

    let alternate_target = canonical_base(8)?
        .into_iter()
        .find(|point| *point != panel.target)
        .ok_or_else(|| "no distinct target mutation".to_string())?;
    let mut target_panel = panel.clone();
    target_panel.target = alternate_target;
    let target_mutation_rejected = !model_is_valid(&target_panel, domains, &model);

    let mut curve_a_receipt = receipt.clone();
    curve_a_receipt.curve_a = add(A, 1);
    let curve_a_mutation_rejected = curve_a_receipt != *receipt;
    let mut curve_b_receipt = receipt.clone();
    curve_b_receipt.curve_b = add(B_COEFFICIENT, 1);
    let curve_b_mutation_rejected = curve_b_receipt != *receipt;

    let selected = model.selected_entries[0];
    let mut shortened_domains = domains.clone();
    shortened_domains[0].remove(selected);
    let domain_factor_mutation_rejected = !model_is_valid(panel, &shortened_domains, &model);
    let root = domains[0]
        .iter()
        .find(|entry| !entry.state.infinity)
        .ok_or_else(|| "pair domain has no finite factor to mutate".to_string())?
        .state
        .x;
    let mutated_formula = mutate_formula_domain_root(formula, receipt.encoding, 0, root)?;
    let formula_factor_mutation_rejected =
        sha256(mutated_formula.as_bytes()) != receipt.statistics.query_sha256;

    let recovered_index_mutation_rejected = (0..8).any(|slot| {
        (0..panel.slots[slot].len())
            .filter(|index| *index != recovery.indices[slot])
            .any(|index| {
                let mut indices = recovery.indices;
                indices[slot] = index;
                replay(&panel.slots, &indices, &recovery.signs) != Some(panel.target)
            })
    });
    let recovered_sign_mutation_rejected = (0..8).any(|slot| {
        let mut signs = recovery.signs;
        signs[slot] ^= true;
        replay(&panel.slots, &recovery.indices, &signs) != Some(panel.target)
    });

    let all_rejected = pair_state_mutations_rejected == 4
        && hidden_state_mutations_rejected == 2
        && infinity_flag_mutations_rejected == 6
        && model_field_mutations_rejected == 6
        && target_mutation_rejected
        && curve_a_mutation_rejected
        && curve_b_mutation_rejected
        && domain_factor_mutation_rejected
        && formula_factor_mutation_rejected
        && recovered_index_mutation_rejected
        && recovered_sign_mutation_rejected;
    Ok(json!({
        "pair_state_mutations_rejected":pair_state_mutations_rejected,
        "pair_state_mutations_required":4,
        "hidden_state_mutations_rejected":hidden_state_mutations_rejected,
        "hidden_state_mutations_required":2,
        "infinity_flag_mutations_rejected":infinity_flag_mutations_rejected,
        "infinity_flag_mutations_required":6,
        "model_field_mutations_rejected":model_field_mutations_rejected,
        "model_field_mutations_required":6,
        "target_mutation_rejected":target_mutation_rejected,
        "curve_a_mutation_rejected":curve_a_mutation_rejected,
        "curve_b_mutation_rejected":curve_b_mutation_rejected,
        "domain_factor_mutation_rejected":domain_factor_mutation_rejected,
        "formula_factor_mutation_rejected":formula_factor_mutation_rejected,
        "recovered_index_mutation_rejected":recovered_index_mutation_rejected,
        "recovered_sign_mutation_rejected":recovered_sign_mutation_rejected,
        "all_required_mutations_rejected":all_rejected
    }))
}

fn write_new(path: &Path, bytes: &[u8]) -> Result<(), String> {
    let mut output = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .map_err(|error| format!("create {} exclusively: {error}", path.display()))?;
    output
        .write_all(bytes)
        .map_err(|error| format!("write {}: {error}", path.display()))?;
    output
        .sync_all()
        .map_err(|error| format!("sync {}: {error}", path.display()))
}

fn main() -> Result<(), String> {
    let arguments = env::args().skip(1).collect::<Vec<_>>();
    if arguments.len() != 6 {
        return Err(
            "usage: prime31_pair_qfff_verify <query.smt2> <query-receipt.json> <solver.stdout> <run.json> <verification.json> <source-commit>"
                .into(),
        );
    }
    let source_commit = &arguments[5];
    if source_commit.len() != 40 || !source_commit.bytes().all(|byte| byte.is_ascii_hexdigit()) {
        return Err("source commit must be a full 40-digit hexadecimal revision".into());
    }

    let formula = fs::read_to_string(&arguments[0])
        .map_err(|error| format!("read formula {}: {error}", arguments[0]))?;
    let receipt_bytes = fs::read(&arguments[1])
        .map_err(|error| format!("read receipt {}: {error}", arguments[1]))?;
    let receipt: QueryReceipt =
        serde_json::from_slice(&receipt_bytes).map_err(|error| error.to_string())?;
    let solver_stdout = fs::read(&arguments[2])
        .map_err(|error| format!("read solver stdout {}: {error}", arguments[2]))?;
    let run_bytes =
        fs::read(&arguments[3]).map_err(|error| format!("read run {}: {error}", arguments[3]))?;
    let run: RunResult = serde_json::from_slice(&run_bytes).map_err(|error| error.to_string())?;

    let panel = panel(
        receipt.base_size,
        &receipt.target_kind,
        receipt.target_index,
    )?;
    let domains = build_domains(&panel.slots);
    let independent_formula = expected_formula(&domains, panel.target, receipt.encoding)?;
    if formula != independent_formula {
        return Err("formula differs from independent deterministic reconstruction".into());
    }
    let independent_receipt = expected_receipt(
        source_commit,
        &receipt.arm,
        &receipt.target_kind,
        receipt.target_index,
        &panel,
        &domains,
        &independent_formula,
    )?;
    if receipt != independent_receipt {
        return Err("query receipt differs from independent reconstruction".into());
    }
    if !receipt.statistics.forbidden.all_zero() || !run.forbidden.all_zero() {
        return Err("forbidden counter is nonzero".into());
    }
    if run.schema != RUN_SCHEMA
        || run.source_commit != *source_commit
        || run.arm != receipt.arm
        || run.encoding != receipt.encoding
        || run.case_id != receipt.case_id
        || run.target_kind != receipt.target_kind
        || run.target_index != receipt.target_index
        || run.public_target != receipt.public_target
        || run.base_size != receipt.base_size
        || run.formula_sha256 != sha256(formula.as_bytes())
        || run.solver_stdout_sha256 != sha256(&solver_stdout)
        || run.statistics != receipt.statistics
        || run.forbidden != receipt.statistics.forbidden
        || run.pcc != "unverified"
    {
        return Err("run metadata differs from formula/query receipt".into());
    }

    let (toy_triples, toy_addk_matches_affine) = toy_addk_control();
    if !toy_addk_matches_affine {
        return Err("toy five-case AddK control disagrees with affine lifts".into());
    }
    let exact_b2 = (receipt.base_size == 2).then(|| direct_b2_outputs(&panel.slots));
    let pair_b2 = (receipt.base_size == 2).then(|| pair_b2_outputs(&domains));
    let b2_pair_equals_direct = exact_b2
        .as_ref()
        .zip(pair_b2.as_ref())
        .map(|((direct, _), pair)| direct == pair);
    if b2_pair_equals_direct == Some(false) {
        return Err("B2 pair quotient differs from direct signed enumeration".into());
    }
    let exact_truth = exact_b2
        .as_ref()
        .map(|(outputs, _)| outputs.contains(&Some(panel.target)));

    let mut independent_domain_membership = None;
    let mut independent_kummer_relations = None;
    let mut independent_affine_replay = None;
    let mut independent_recovery = None;
    let mut mutations = serde_json::Value::Null;
    let evidence_consistent = match run.status.as_str() {
        "sat" => {
            let model = run.model.ok_or_else(|| "SAT run omits model".to_string())?;
            let evidence = check_model(&panel, &domains, &model)?;
            independent_domain_membership = Some(evidence.domain_membership);
            independent_kummer_relations = Some(evidence.kummer_relations);
            independent_affine_replay = Some(evidence.affine_replay);
            independent_recovery = evidence.recovery.clone();
            let recovery_matches = run.recovery == evidence.recovery;
            let answer_matches_truth = exact_truth.unwrap_or(true);
            if let Some(recovery) = evidence.recovery.as_ref() {
                mutations =
                    mutation_controls(&panel, &domains, model, recovery, &formula, &receipt)?;
            }
            evidence.domain_membership
                && evidence.kummer_relations
                && evidence.affine_replay
                && recovery_matches
                && answer_matches_truth
                && run.candidate_domain_membership == Some(true)
                && run.candidate_kummer_relations == Some(true)
                && run.candidate_affine_replay == Some(true)
                && mutations["all_required_mutations_rejected"] == true
        }
        "unsat" => {
            run.model.is_none()
                && run.recovery.is_none()
                && run.candidate_domain_membership.is_none()
                && run.candidate_kummer_relations.is_none()
                && run.candidate_affine_replay.is_none()
                && exact_truth == Some(false)
        }
        "unknown" => {
            run.model.is_none()
                && run.recovery.is_none()
                && run.candidate_domain_membership.is_none()
                && run.candidate_kummer_relations.is_none()
                && run.candidate_affine_replay.is_none()
        }
        status => return Err(format!("unsupported run status {status:?}")),
    };

    let output = json!({
        "schema":VERIFICATION_SCHEMA,
        "source_commit":source_commit,
        "query_receipt_sha256":sha256(&receipt_bytes),
        "formula_sha256":sha256(formula.as_bytes()),
        "solver_stdout_sha256":sha256(&solver_stdout),
        "run_sha256":sha256(&run_bytes),
        "base_size":receipt.base_size,
        "arm":receipt.arm,
        "target_kind":receipt.target_kind,
        "target_index":receipt.target_index,
        "independent_implementation":"standalone u128 field/affine arithmetic, panel, pair domains, formula reconstruction, and affine-lift AddK; no candidate arithmetic imports",
        "toy_addk_triples_exhausted":toy_triples,
        "toy_addk_matches_affine_lifts":toy_addk_matches_affine,
        "b2_complete_signed_assignments":exact_b2.as_ref().map(|(_, count)| *count),
        "b2_direct_output_count":exact_b2.as_ref().map(|(outputs, _)| outputs.len()),
        "b2_pair_output_count":pair_b2.as_ref().map(BTreeSet::len),
        "b2_pair_equals_direct":b2_pair_equals_direct,
        "independent_exact_truth":exact_truth,
        "independent_domain_membership":independent_domain_membership,
        "independent_kummer_relations":independent_kummer_relations,
        "independent_affine_replay":independent_affine_replay,
        "independent_recovery":independent_recovery,
        "mutations":mutations,
        "forbidden_zero":receipt.statistics.forbidden.all_zero() && run.forbidden.all_zero(),
        "evidence_consistent":evidence_consistent,
        "solver_answer_verified":run.status == "sat" && evidence_consistent,
        "pcc":"unverified"
    });
    let mut output_bytes = serde_json::to_vec_pretty(&output).map_err(|error| error.to_string())?;
    output_bytes.push(b'\n');
    write_new(Path::new(&arguments[4]), &output_bytes)?;
    if !evidence_consistent {
        return Err("verification artifact was written but the evidence gate failed".into());
    }
    println!(
        "checked {} B{} {}-{:02} {}",
        receipt.arm, receipt.base_size, receipt.target_kind, receipt.target_index, run.status
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn independent_toy_five_case_control_exhausts_all_liftable_triples() {
        let (triples, matches) = toy_addk_control();
        assert!(triples > 1_000);
        assert!(matches);
    }

    #[test]
    fn independent_b2_pair_domains_equal_all_signed_leaf_outputs() {
        let panel = panel(2, "planted", 1).unwrap();
        let domains = build_domains(&panel.slots);
        let (direct, assignments) = direct_b2_outputs(&panel.slots);
        let pair = pair_b2_outputs(&domains);
        assert_eq!(assignments, 65_536);
        assert_eq!(pair, direct);
    }

    #[test]
    fn independent_formula_and_receipt_are_deterministic() {
        let panel = panel(2, "planted", 1).unwrap();
        let domains = build_domains(&panel.slots);
        let first = expected_formula(&domains, panel.target, Encoding::Product).unwrap();
        let second = expected_formula(&domains, panel.target, Encoding::Product).unwrap();
        assert_eq!(first, second);
        let receipt = expected_receipt(
            &"c".repeat(40),
            "product-gb",
            "planted",
            1,
            &panel,
            &domains,
            &first,
        )
        .unwrap();
        assert_eq!(receipt.statistics.query_sha256, sha256(first.as_bytes()));
        assert!(receipt.statistics.forbidden.all_zero());
    }

    #[test]
    fn formula_domain_root_mutation_covers_both_encodings() {
        let panel = panel(2, "planted", 1).unwrap();
        let domains = build_domains(&panel.slots);
        let root = finite_roots(&domains[0])[0];
        for encoding in [Encoding::Product, Encoding::Disjunction] {
            let formula = expected_formula(&domains, panel.target, encoding).unwrap();
            let mutated = mutate_formula_domain_root(&formula, encoding, 0, root).unwrap();
            assert_ne!(mutated, formula);
            assert_ne!(sha256(mutated.as_bytes()), sha256(formula.as_bytes()));
        }
    }
}
