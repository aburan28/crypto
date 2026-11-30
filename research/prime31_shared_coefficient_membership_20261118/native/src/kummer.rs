//! Exact x-only Kummer/Semaev lowering of the typed eight-slot relation.
//!
//! The SAT instance sees public selector tables and six existential Kummer
//! states.  It never sees signs, ordinates, pair tables, or a known witness.
//! Signs are recovered only after SAT by independent affine replay.

use crate::algebra::{AffinePoint, Curve};
use crate::circuit::{
    evaluate_gates, forbid_value, hex_digest, normalize_xor, push_clause, ArithmeticCounts,
    CircuitBuilder, Constraints, ForbiddenCounters, Gate, GateKind, Lit, SelectorWitness, Word,
};
use crate::ir::RelationSpec;
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::collections::BTreeSet;
use std::fmt::Write as _;

pub const KUMMER_ENCODING_SCHEMA: &str = "prime31.kummer-s3-circuit/v1";

#[derive(Clone, Copy, Debug, Deserialize, Eq, Ord, PartialEq, PartialOrd, Serialize)]
#[serde(deny_unknown_fields)]
pub struct KummerState {
    pub infinity: bool,
    pub x: u64,
}

impl KummerState {
    pub const fn infinity() -> Self {
        Self {
            infinity: true,
            x: 0,
        }
    }

    pub const fn finite(x: u64) -> Self {
        Self { infinity: false, x }
    }

    pub const fn from_point(point: Option<AffinePoint>) -> Self {
        match point {
            Some(point) => Self::finite(point.x),
            None => Self::infinity(),
        }
    }
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct KummerSemanticWitness {
    pub indices: [usize; 8],
    /// `k01,k23,k45,k67,k03,k47` in that order.
    pub internal: [KummerState; 6],
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct KummerRecovery {
    pub witness: SelectorWitness,
    pub sign_vectors_tested: u16,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct KummerEncodingStatistics {
    pub schema: String,
    pub case_id: String,
    pub relation_sha256: String,
    pub kummer_input_sha256: String,
    pub topology: String,
    pub field_bits: usize,
    pub base_size: usize,
    pub selector_input_bits: usize,
    pub existential_state_bits: usize,
    pub semantic_input_bits: usize,
    pub boolean_variables: u32,
    pub and_gates: usize,
    pub xor_gates: usize,
    pub assertions: usize,
    pub ordinary_cnf_clauses: usize,
    pub cnf_xor_ordinary_clauses: usize,
    pub cnf_xor_rows: usize,
    pub local_kummer_relations: usize,
    pub postsolve_sign_search_bound: usize,
    pub arithmetic: ArithmeticCounts,
    pub forbidden: ForbiddenCounters,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct KummerTopologyScore {
    pub shape: String,
    pub vertices: usize,
    pub edges: usize,
    pub local_relations: usize,
    pub existential_states: usize,
    pub maximum_leaf_depth: usize,
    pub summed_leaf_depth: usize,
    pub sethi_ullman_live_states: usize,
    pub maximum_frontier_state_bits: usize,
    pub log2_cut_rank_upper_bound: usize,
    pub individual_abscissa_degree: usize,
    pub total_local_degree: usize,
    pub precision_growth_bits: usize,
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum Shape {
    Leaf(usize),
    Branch(Box<Self>, Box<Self>),
}

impl Shape {
    fn text(&self) -> String {
        match self {
            Self::Leaf(index) => index.to_string(),
            Self::Branch(left, right) => format!("({},{})", left.text(), right.text()),
        }
    }

    fn leaf_depths(&self, depth: usize, output: &mut Vec<usize>) {
        match self {
            Self::Leaf(_) => output.push(depth),
            Self::Branch(left, right) => {
                left.leaf_depths(depth + 1, output);
                right.leaf_depths(depth + 1, output);
            }
        }
    }

    fn sethi_ullman(&self) -> usize {
        match self {
            Self::Leaf(_) => 1,
            Self::Branch(left, right) => {
                let left = left.sethi_ullman();
                let right = right.sethi_ullman();
                if left == right {
                    left + 1
                } else {
                    left.max(right)
                }
            }
        }
    }
}

fn ordered_shapes(begin: usize, end: usize) -> Vec<Shape> {
    if end - begin == 1 {
        return vec![Shape::Leaf(begin)];
    }
    let mut result = Vec::new();
    for split in begin + 1..end {
        for left in ordered_shapes(begin, split) {
            for right in ordered_shapes(split, end) {
                result.push(Shape::Branch(Box::new(left.clone()), Box::new(right)));
            }
        }
    }
    result
}

fn score_shape(shape: &Shape) -> KummerTopologyScore {
    let mut depths = Vec::with_capacity(8);
    shape.leaf_depths(0, &mut depths);
    let live = shape.sethi_ullman();
    KummerTopologyScore {
        shape: shape.text(),
        vertices: 15,
        edges: 14,
        local_relations: 7,
        existential_states: 6,
        maximum_leaf_depth: *depths.iter().max().expect("eight leaves"),
        summed_leaf_depth: depths.iter().sum(),
        sethi_ullman_live_states: live,
        maximum_frontier_state_bits: live * 32,
        log2_cut_rank_upper_bound: live * 32,
        individual_abscissa_degree: 2,
        total_local_degree: 4,
        precision_growth_bits: 0,
    }
}

pub fn topology_scores() -> Vec<KummerTopologyScore> {
    ordered_shapes(0, 8)
        .iter()
        .map(score_shape)
        .collect::<Vec<_>>()
}

pub fn selected_topology() -> Result<KummerTopologyScore, String> {
    let scores = topology_scores();
    if scores.len() != 429 {
        return Err(format!(
            "ordered topology count is {}; expected 429",
            scores.len()
        ));
    }
    let selected = scores
        .into_iter()
        .min_by_key(|score| {
            (
                score.maximum_leaf_depth,
                score.summed_leaf_depth,
                score.shape.clone(),
            )
        })
        .ok_or_else(|| "empty topology screen".to_owned())?;
    let expected = "(((0,1),(2,3)),((4,5),(6,7)))";
    if selected.shape != expected {
        return Err(format!(
            "topology selector chose {}; expected {expected}",
            selected.shape
        ));
    }
    Ok(selected)
}

#[derive(Clone, Debug)]
pub(crate) struct StateBits {
    pub(crate) infinity: Lit,
    pub(crate) x: Word,
}

#[derive(Clone, Debug)]
struct StateIds {
    infinity: u32,
    x: Vec<u32>,
}

fn relation_digest(relation: &RelationSpec) -> Result<String, String> {
    serde_json::to_vec(relation)
        .map(|bytes| hex_digest(&bytes))
        .map_err(|error| error.to_string())
}

fn kummer_input_digest(relation: &RelationSpec) -> Result<String, String> {
    let projection = json!({
        "schema": KUMMER_ENCODING_SCHEMA,
        "case_id": relation.case_id,
        "curve": {
            "p": relation.curve.p,
            "a": relation.curve.a,
            "b": relation.curve.b,
            "order": relation.curve.order
        },
        "target_x": relation.target.x,
        "slots": relation.slots.iter().map(|slot| json!({
            "label": slot.label,
            "xs": slot.points.iter().map(|point| point.x).collect::<Vec<_>>()
        })).collect::<Vec<_>>()
    });
    serde_json::to_vec(&projection)
        .map(|bytes| hex_digest(&bytes))
        .map_err(|error| error.to_string())
}

fn semaev_s3_zero(
    builder: &mut CircuitBuilder,
    curve: Curve,
    u: &[Lit],
    v: &[Lit],
    w: &[Lit],
) -> Result<Lit, String> {
    let width = u.len();
    if width == 0 || v.len() != width || w.len() != width {
        return Err("S3 word-width mismatch".into());
    }
    let a = CircuitBuilder::constant_word(curve.a, width);
    let two_b = CircuitBuilder::constant_word(curve.mul(2, curve.b), width);
    let four_b = CircuitBuilder::constant_word(curve.mul(4, curve.b), width);

    let difference = builder.field_sub(u, v)?;
    let difference_square = builder.field_square(&difference)?;
    let w_square = builder.field_square(w)?;
    let term1 = builder.field_mul(&difference_square, &w_square)?;

    let sum = builder.field_add(u, v)?;
    let product = builder.field_mul(u, v)?;
    let product_plus_a = builder.field_add(&product, &a)?;
    let inner_product = builder.field_mul(&sum, &product_plus_a)?;
    let inner = builder.field_add(&inner_product, &two_b)?;
    let inner_w = builder.field_mul(&inner, w)?;
    let term2 = builder.field_double(&inner_w)?;

    let product_minus_a = builder.field_sub(&product, &a)?;
    let term3 = builder.field_square(&product_minus_a)?;
    let term4 = builder.field_mul(&four_b, &sum)?;

    let left = builder.field_add(&term1, &term3)?;
    let right = builder.field_add(&term2, &term4)?;
    builder.word_equal(&left, &right)
}

pub(crate) fn constrain_state(
    builder: &mut CircuitBuilder,
    state: &StateBits,
) -> Result<(), String> {
    let all_ones = builder.and_many(state.x.iter().copied())?;
    builder.assert_true(all_ones.not());
    let zero = builder.field_zero(&state.x)?;
    let infinity_has_zero_x = builder.or(state.infinity.not(), zero)?;
    builder.assert_true(infinity_has_zero_x);
    Ok(())
}

pub(crate) fn constrain_kummer_add(
    builder: &mut CircuitBuilder,
    curve: Curve,
    left: &StateBits,
    right: &StateBits,
    parent: &StateBits,
) -> Result<(), String> {
    let parent_right = builder.word_equal(&parent.x, &right.x)?;
    let parent_left = builder.word_equal(&parent.x, &left.x)?;
    let children_equal = builder.word_equal(&left.x, &right.x)?;
    let s3_zero = semaev_s3_zero(builder, curve, &left.x, &right.x, &parent.x)?;

    let case_oo = builder.and_many([left.infinity, right.infinity, parent.infinity])?;
    let case_of = builder.and_many([
        left.infinity,
        right.infinity.not(),
        parent.infinity.not(),
        parent_right,
    ])?;
    let case_fo = builder.and_many([
        left.infinity.not(),
        right.infinity,
        parent.infinity.not(),
        parent_left,
    ])?;
    let case_ffi = builder.and_many([
        left.infinity.not(),
        right.infinity.not(),
        parent.infinity,
        children_equal,
    ])?;
    let case_fff = builder.and_many([
        left.infinity.not(),
        right.infinity.not(),
        parent.infinity.not(),
        s3_zero,
    ])?;
    let allowed = builder.or_many([case_oo, case_of, case_fo, case_ffi, case_fff])?;
    builder.assert_true(allowed);
    Ok(())
}

#[derive(Clone, Debug)]
pub struct KummerEncoding {
    case_id: String,
    relation_sha256: String,
    kummer_input_sha256: String,
    topology: String,
    field_bits: usize,
    base_size: usize,
    selector_ids: Vec<Vec<u32>>,
    state_ids: Vec<StateIds>,
    semantic_ids: Vec<u32>,
    max_variable: u32,
    gates: Vec<Gate>,
    assertions: Vec<Lit>,
    arithmetic: ArithmeticCounts,
}

impl KummerEncoding {
    pub fn from_relation(relation: &RelationSpec) -> Result<Self, String> {
        relation.validate().map_err(|error| error.to_string())?;
        let topology = selected_topology()?.shape;
        let p_plus_one = relation
            .curve
            .p
            .checked_add(1)
            .ok_or_else(|| "field modulus overflow".to_owned())?;
        if !p_plus_one.is_power_of_two() {
            return Err("Kummer circuit requires a Mersenne-prime modulus".into());
        }
        let field_bits = p_plus_one.trailing_zeros() as usize;
        if field_bits == 0 || field_bits >= 64 {
            return Err("unsupported Mersenne field width".into());
        }
        let base_size = relation.base_size();
        let selector_width = usize::max(
            1,
            usize::BITS as usize - (base_size - 1).leading_zeros() as usize,
        );

        let mut builder = CircuitBuilder::default();
        let mut selector_lits = Vec::with_capacity(8);
        let mut selector_ids = Vec::with_capacity(8);
        let mut semantic_ids = Vec::new();
        for _ in 0..8 {
            let selector = builder.input_word(selector_width)?;
            let ids = selector
                .iter()
                .map(|literal| literal.signed().expect("input variable") as u32)
                .collect::<Vec<_>>();
            semantic_ids.extend(ids.iter().copied());
            selector_lits.push(selector);
            selector_ids.push(ids);
        }

        let mut state_bits = Vec::with_capacity(6);
        let mut state_ids = Vec::with_capacity(6);
        for _ in 0..6 {
            let infinity = builder.input()?;
            let infinity_id = infinity.signed().expect("input variable") as u32;
            semantic_ids.push(infinity_id);
            let x = builder.input_word(field_bits)?;
            let x_ids = x
                .iter()
                .map(|literal| literal.signed().expect("input variable") as u32)
                .collect::<Vec<_>>();
            semantic_ids.extend(x_ids.iter().copied());
            state_bits.push(StateBits { infinity, x });
            state_ids.push(StateIds {
                infinity: infinity_id,
                x: x_ids,
            });
        }

        // All semantic inputs precede every auxiliary gate.
        if !base_size.is_power_of_two() {
            for selector in &selector_lits {
                builder.assert_less_than_constant(selector, base_size)?;
            }
        }
        for state in &state_bits {
            constrain_state(&mut builder, state)?;
        }

        let mut leaves = Vec::with_capacity(8);
        for (slot, selector) in selector_lits.iter().enumerate() {
            let xs = relation.slots[slot]
                .points
                .iter()
                .map(|point| point.x)
                .collect::<Vec<_>>();
            leaves.push(StateBits {
                infinity: Lit::Const(false),
                x: builder.select_constant_word(selector, &xs, field_bits)?,
            });
        }

        constrain_kummer_add(
            &mut builder,
            relation.curve,
            &leaves[0],
            &leaves[1],
            &state_bits[0],
        )?;
        constrain_kummer_add(
            &mut builder,
            relation.curve,
            &leaves[2],
            &leaves[3],
            &state_bits[1],
        )?;
        constrain_kummer_add(
            &mut builder,
            relation.curve,
            &leaves[4],
            &leaves[5],
            &state_bits[2],
        )?;
        constrain_kummer_add(
            &mut builder,
            relation.curve,
            &leaves[6],
            &leaves[7],
            &state_bits[3],
        )?;
        constrain_kummer_add(
            &mut builder,
            relation.curve,
            &state_bits[0],
            &state_bits[1],
            &state_bits[4],
        )?;
        constrain_kummer_add(
            &mut builder,
            relation.curve,
            &state_bits[2],
            &state_bits[3],
            &state_bits[5],
        )?;
        let target = StateBits {
            infinity: Lit::Const(false),
            x: CircuitBuilder::constant_word(relation.target.x, field_bits),
        };
        constrain_kummer_add(
            &mut builder,
            relation.curve,
            &state_bits[4],
            &state_bits[5],
            &target,
        )?;

        Ok(Self {
            case_id: relation.case_id.clone(),
            relation_sha256: relation_digest(relation)?,
            kummer_input_sha256: kummer_input_digest(relation)?,
            topology,
            field_bits,
            base_size,
            selector_ids,
            state_ids,
            semantic_ids,
            max_variable: builder.next_id,
            gates: builder.gates,
            assertions: builder.assertions,
            arithmetic: builder.arithmetic,
        })
    }

    pub fn statistics(&self) -> KummerEncodingStatistics {
        let and_gates = self
            .gates
            .iter()
            .filter(|gate| matches!(gate.kind, GateKind::And(..)))
            .count();
        let xor_gates = self.gates.len() - and_gates;
        let selector_input_bits = self.selector_ids.iter().map(Vec::len).sum::<usize>();
        let existential_state_bits = self.state_ids.len() * (self.field_bits + 1);
        KummerEncodingStatistics {
            schema: KUMMER_ENCODING_SCHEMA.into(),
            case_id: self.case_id.clone(),
            relation_sha256: self.relation_sha256.clone(),
            kummer_input_sha256: self.kummer_input_sha256.clone(),
            topology: self.topology.clone(),
            field_bits: self.field_bits,
            base_size: self.base_size,
            selector_input_bits,
            existential_state_bits,
            semantic_input_bits: selector_input_bits + existential_state_bits,
            boolean_variables: self.max_variable,
            and_gates,
            xor_gates,
            assertions: self.assertions.len(),
            ordinary_cnf_clauses: and_gates * 3 + xor_gates * 4 + self.assertions.len(),
            cnf_xor_ordinary_clauses: and_gates * 3 + self.assertions.len(),
            cnf_xor_rows: xor_gates,
            local_kummer_relations: 7,
            postsolve_sign_search_bound: 256,
            arithmetic: self.arithmetic.clone(),
            forbidden: ForbiddenCounters::default(),
        }
    }

    fn check_relation(&self, relation: &RelationSpec) -> Result<(), String> {
        if relation.case_id != self.case_id {
            return Err("relation/circuit case ID mismatch".into());
        }
        if relation_digest(relation)? != self.relation_sha256 {
            return Err("relation/circuit digest mismatch".into());
        }
        Ok(())
    }

    fn assignment_for_witness(&self, witness: &KummerSemanticWitness) -> Result<Vec<bool>, String> {
        let mut assignment = vec![false; self.max_variable as usize + 1];
        for slot in 0..8 {
            if witness.indices[slot] >= self.base_size {
                return Err(format!("slot {slot} index is outside the base"));
            }
            for (bit, id) in self.selector_ids[slot].iter().copied().enumerate() {
                assignment[id as usize] = (witness.indices[slot] >> bit) & 1 != 0;
            }
        }
        for (state, ids) in witness.internal.iter().zip(&self.state_ids) {
            if state.x >= (1u64 << self.field_bits) - 1 {
                return Err("noncanonical Kummer abscissa".into());
            }
            if state.infinity && state.x != 0 {
                return Err("infinity Kummer state has nonzero abscissa".into());
            }
            assignment[ids.infinity as usize] = state.infinity;
            for (bit, id) in ids.x.iter().copied().enumerate() {
                assignment[id as usize] = (state.x >> bit) & 1 != 0;
            }
        }
        evaluate_gates(&self.gates, &mut assignment);
        Ok(assignment)
    }

    pub fn evaluate_semantic_witness(
        &self,
        witness: &KummerSemanticWitness,
    ) -> Result<bool, String> {
        let assignment = self.assignment_for_witness(witness)?;
        Ok(self
            .assertions
            .iter()
            .all(|literal| literal.value(&assignment)))
    }

    pub fn witness_from_signed_replay(
        &self,
        relation: &RelationSpec,
        witness: &SelectorWitness,
    ) -> Result<KummerSemanticWitness, String> {
        self.check_relation(relation)?;
        let mut leaves = [None; 8];
        for (slot, leaf) in leaves.iter_mut().enumerate() {
            let point = *relation.slots[slot]
                .points
                .get(witness.indices[slot])
                .ok_or_else(|| format!("slot {slot} index is outside the base"))?;
            *leaf = if witness.signs[slot] {
                relation.curve.point_neg(Some(point))
            } else {
                Some(point)
            };
        }
        let k01 = relation.curve.point_add(leaves[0], leaves[1]);
        let k23 = relation.curve.point_add(leaves[2], leaves[3]);
        let k45 = relation.curve.point_add(leaves[4], leaves[5]);
        let k67 = relation.curve.point_add(leaves[6], leaves[7]);
        let k03 = relation.curve.point_add(k01, k23);
        let k47 = relation.curve.point_add(k45, k67);
        let root = relation.curve.point_add(k03, k47);
        if root != Some(relation.target) {
            return Err("signed witness does not sum to the exact target".into());
        }
        Ok(KummerSemanticWitness {
            indices: witness.indices,
            internal: [k01, k23, k45, k67, k03, k47].map(KummerState::from_point),
        })
    }

    fn recover_signs(
        &self,
        relation: &RelationSpec,
        indices: [usize; 8],
    ) -> Result<KummerRecovery, String> {
        self.check_relation(relation)?;
        for mask in 0u16..256 {
            let signs = std::array::from_fn(|slot| (mask >> slot) & 1 != 0);
            if relation.replay(&indices, &signs) == Some(relation.target) {
                return Ok(KummerRecovery {
                    witness: SelectorWitness { indices, signs },
                    sign_vectors_tested: mask + 1,
                });
            }
        }
        Err("decoded Kummer indices have no affine sign replay to the target".into())
    }

    fn decode_assignment(
        &self,
        relation: &RelationSpec,
        assignment: &[bool],
    ) -> Result<KummerRecovery, String> {
        self.check_relation(relation)?;
        if assignment.len() != self.max_variable as usize + 1 {
            return Err("assignment length mismatch".into());
        }
        for gate in &self.gates {
            let expected = match gate.kind {
                GateKind::And(left, right) => left.value(assignment) & right.value(assignment),
                GateKind::Xor(left, right) => left.value(assignment) ^ right.value(assignment),
            };
            if assignment[gate.output as usize] != expected {
                return Err(format!(
                    "model violates gate defining variable {}",
                    gate.output
                ));
            }
        }
        if !self
            .assertions
            .iter()
            .all(|literal| literal.value(assignment))
        {
            return Err("model violates a Kummer circuit assertion".into());
        }
        let mut indices = [0usize; 8];
        for (slot, index) in indices.iter_mut().enumerate() {
            for (bit, id) in self.selector_ids[slot].iter().copied().enumerate() {
                *index |= usize::from(assignment[id as usize]) << bit;
            }
            if *index >= self.base_size {
                return Err(format!("decoded slot {slot} index is outside the base"));
            }
        }
        self.recover_signs(relation, indices)
    }

    pub fn semantic_prefix(&self, witness: &KummerSemanticWitness) -> Result<String, String> {
        let assignment = self.assignment_for_witness(witness)?;
        Ok(self
            .semantic_ids
            .iter()
            .map(|id| if assignment[*id as usize] { '1' } else { '0' })
            .collect())
    }

    pub fn decode_semantic_prefix(
        &self,
        relation: &RelationSpec,
        prefix: &str,
    ) -> Result<KummerRecovery, String> {
        if prefix.len() != self.semantic_ids.len() {
            return Err(format!(
                "semantic model prefix has {} bits; expected {}",
                prefix.len(),
                self.semantic_ids.len()
            ));
        }
        let mut assignment = vec![false; self.max_variable as usize + 1];
        for (id, byte) in self.semantic_ids.iter().copied().zip(prefix.bytes()) {
            assignment[id as usize] = match byte {
                b'0' => false,
                b'1' => true,
                _ => return Err("semantic model prefix contains a non-binary character".into()),
            };
        }
        evaluate_gates(&self.gates, &mut assignment);
        self.decode_assignment(relation, &assignment)
    }

    pub fn decode_solver_model(
        &self,
        relation: &RelationSpec,
        solver_output: &str,
    ) -> Result<KummerRecovery, String> {
        let sat_line = solver_output
            .lines()
            .any(|line| matches!(line.trim(), "s SATISFIABLE" | "SAT" | "SATISFIABLE"));
        if !sat_line {
            return Err("solver output does not declare SAT".into());
        }
        let mut values = vec![None; self.max_variable as usize + 1];
        for line in solver_output.lines().map(str::trim) {
            let body = if let Some(rest) = line.strip_prefix("v ") {
                rest
            } else if line.starts_with('-')
                || line.as_bytes().first().is_some_and(u8::is_ascii_digit)
            {
                line
            } else {
                continue;
            };
            for token in body.split_whitespace() {
                let literal = token
                    .parse::<i64>()
                    .map_err(|_| format!("invalid model literal {token:?}"))?;
                if literal == 0 {
                    continue;
                }
                let id = literal.unsigned_abs() as usize;
                if id == 0 || id > self.max_variable as usize {
                    return Err(format!("model variable {id} is outside the formula"));
                }
                let value = literal > 0;
                if values[id].is_some_and(|old| old != value) {
                    return Err(format!("contradictory model value for variable {id}"));
                }
                values[id] = Some(value);
            }
        }
        let mut assignment = vec![false; values.len()];
        for id in 1..values.len() {
            assignment[id] = values[id].ok_or_else(|| format!("model omits variable {id}"))?;
        }
        self.decode_assignment(relation, &assignment)
    }

    pub fn to_dimacs(&self) -> String {
        self.render(false)
    }

    pub fn to_cnf_xor(&self) -> String {
        self.render(true)
    }

    fn render(&self, native_xor: bool) -> String {
        let (clauses, xors) = self.constraints(native_xor);
        let mut output = String::new();
        writeln!(output, "c schema {KUMMER_ENCODING_SCHEMA}").expect("String write");
        writeln!(output, "c case_id {}", self.case_id).expect("String write");
        writeln!(output, "c kummer_input_sha256 {}", self.kummer_input_sha256)
            .expect("String write");
        writeln!(output, "c topology {}", self.topology).expect("String write");
        writeln!(output, "c field_bits {}", self.field_bits).expect("String write");
        for slot in 0..8 {
            let selector = self.selector_ids[slot]
                .iter()
                .map(u32::to_string)
                .collect::<Vec<_>>()
                .join(",");
            writeln!(output, "c slot {slot} selector_bits {selector}").expect("String write");
        }
        for (index, state) in self.state_ids.iter().enumerate() {
            let xs = state
                .x
                .iter()
                .map(u32::to_string)
                .collect::<Vec<_>>()
                .join(",");
            writeln!(
                output,
                "c state {index} infinity {} x_bits {xs}",
                state.infinity
            )
            .expect("String write");
        }
        writeln!(
            output,
            "p cnf {} {}",
            self.max_variable,
            clauses.len() + xors.len()
        )
        .expect("String write");
        for clause in clauses {
            for literal in clause {
                write!(output, "{literal} ").expect("String write");
            }
            output.push_str("0\n");
        }
        for (variables, rhs) in xors {
            output.push_str("x ");
            for (index, variable) in variables.iter().copied().enumerate() {
                let literal = if index == 0 && !rhs {
                    -(variable as i64)
                } else {
                    variable as i64
                };
                write!(output, "{literal} ").expect("String write");
            }
            output.push_str("0\n");
        }
        output
    }

    fn constraints(&self, native_xor: bool) -> Constraints {
        let mut clauses = Vec::new();
        let mut xors = Vec::new();
        for gate in &self.gates {
            let output = Lit::positive(gate.output);
            match gate.kind {
                GateKind::And(left, right) => {
                    push_clause(&mut clauses, &[left.not(), right.not(), output]);
                    push_clause(&mut clauses, &[left, output.not()]);
                    push_clause(&mut clauses, &[right, output.not()]);
                }
                GateKind::Xor(left, right) if native_xor => {
                    xors.push(normalize_xor(&[output, left, right]));
                }
                GateKind::Xor(left, right) => {
                    for left_value in [false, true] {
                        for right_value in [false, true] {
                            let invalid_output = !(left_value ^ right_value);
                            push_clause(
                                &mut clauses,
                                &[
                                    forbid_value(left, left_value),
                                    forbid_value(right, right_value),
                                    forbid_value(output, invalid_output),
                                ],
                            );
                        }
                    }
                }
            }
        }
        for assertion in &self.assertions {
            push_clause(&mut clauses, &[*assertion]);
        }
        (clauses, xors)
    }
}

/// Independent direct evaluation of Semaev's third polynomial.
pub fn semaev_s3(curve: Curve, u: u64, v: u64, w: u64) -> u64 {
    let difference = curve.sub(u, v);
    let sum = curve.add(u, v);
    let product = curve.mul(u, v);
    let term1 = curve.mul(curve.mul(difference, difference), curve.mul(w, w));
    let inner = curve.add(
        curve.mul(sum, curve.add(product, curve.a)),
        curve.mul(2, curve.b),
    );
    let term2 = curve.mul(curve.mul(2, inner), w);
    let product_minus_a = curve.sub(product, curve.a);
    let term3 = curve.mul(product_minus_a, product_minus_a);
    let term4 = curve.mul(curve.mul(4, curve.b), sum);
    curve.sub(curve.add(term1, term3), curve.add(term2, term4))
}

fn lifts(curve: Curve, state: KummerState) -> Vec<Option<AffinePoint>> {
    if state.infinity {
        return (state.x == 0).then_some(None).into_iter().collect();
    }
    if state.x >= curve.p {
        return Vec::new();
    }
    let Some(y) = curve.sqrt(curve.rhs(state.x)) else {
        return Vec::new();
    };
    let first = AffinePoint { x: state.x, y };
    let mut result = vec![Some(first)];
    let negative = curve.point_neg(Some(first));
    if negative != Some(first) {
        result.push(negative);
    }
    result
}

pub fn direct_kummer_outputs(
    curve: Curve,
    left: KummerState,
    right: KummerState,
) -> BTreeSet<KummerState> {
    let mut outputs = BTreeSet::new();
    for left in lifts(curve, left) {
        for right in lifts(curve, right) {
            outputs.insert(KummerState::from_point(curve.point_add(left, right)));
        }
    }
    outputs
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::circuit::validate_dimacs;
    use crate::ir::{SlotDomain, RELATION_SCHEMA};

    fn toy_curve() -> Curve {
        Curve {
            p: 31,
            a: 2,
            b: 3,
            order: None,
        }
    }

    fn toy_slots() -> Vec<SlotDomain> {
        let curve = toy_curve();
        let base = curve.canonical_base(4).unwrap();
        (0..8)
            .map(|slot| SlotDomain {
                label: format!("toy-{slot}"),
                points: vec![base[slot % 4], base[(slot + 1) % 4]],
            })
            .collect()
    }

    fn toy_relation(target: AffinePoint) -> RelationSpec {
        RelationSpec {
            schema: RELATION_SCHEMA.into(),
            case_id: "toy-kummer-b2".into(),
            curve: toy_curve(),
            target,
            slots: toy_slots(),
        }
    }

    fn all_kummer_classes(curve: Curve) -> Vec<KummerState> {
        let mut classes = vec![KummerState::infinity()];
        for x in 0..curve.p {
            if curve.sqrt(curve.rhs(x)).is_some() {
                classes.push(KummerState::finite(x));
            }
        }
        classes
    }

    fn eval_local_boolean(
        curve: Curve,
        left: KummerState,
        right: KummerState,
        parent: KummerState,
    ) -> bool {
        let width = (curve.p + 1).trailing_zeros() as usize;
        let mut builder = CircuitBuilder::default();
        let mut state = || {
            let infinity = builder.input().unwrap();
            let x = builder.input_word(width).unwrap();
            StateBits { infinity, x }
        };
        let left_bits = state();
        let right_bits = state();
        let parent_bits = state();
        for bits in [&left_bits, &right_bits, &parent_bits] {
            constrain_state(&mut builder, bits).unwrap();
        }
        constrain_kummer_add(&mut builder, curve, &left_bits, &right_bits, &parent_bits).unwrap();
        let mut assignment = vec![false; builder.next_id as usize + 1];
        for (offset, value) in [left, right, parent].into_iter().enumerate() {
            let begin = offset * (width + 1);
            assignment[builder.input_ids[begin] as usize] = value.infinity;
            for bit in 0..width {
                assignment[builder.input_ids[begin + 1 + bit] as usize] = (value.x >> bit) & 1 != 0;
            }
        }
        evaluate_gates(&builder.gates, &mut assignment);
        builder
            .assertions
            .iter()
            .all(|literal| literal.value(&assignment))
    }

    #[test]
    fn topology_screen_selects_balanced_shape_before_solver_data() {
        let scores = topology_scores();
        assert_eq!(scores.len(), 429);
        let selected = selected_topology().unwrap();
        assert_eq!(selected.shape, "(((0,1),(2,3)),((4,5),(6,7)))");
        assert_eq!(selected.maximum_leaf_depth, 3);
        assert_eq!(selected.summed_leaf_depth, 24);
        assert_eq!(selected.precision_growth_bits, 0);
    }

    #[test]
    fn local_boolean_relation_exhausts_typed_children_and_all_parent_words() {
        let curve = toy_curve();
        let classes = all_kummer_classes(curve);
        for left in classes.iter().copied() {
            for right in classes.iter().copied() {
                let expected = direct_kummer_outputs(curve, left, right);
                let mut parents = vec![KummerState::infinity()];
                parents.extend((0..curve.p).map(KummerState::finite));
                for parent in parents {
                    assert_eq!(
                        eval_local_boolean(curve, left, right, parent),
                        expected.contains(&parent),
                        "left={left:?} right={right:?} parent={parent:?}"
                    );
                }
            }
        }
    }

    fn combine_sets(
        curve: Curve,
        left: &BTreeSet<KummerState>,
        right: &BTreeSet<KummerState>,
    ) -> BTreeSet<KummerState> {
        let mut output = BTreeSet::new();
        for left in left.iter().copied() {
            for right in right.iter().copied() {
                output.extend(direct_kummer_outputs(curve, left, right));
            }
        }
        output
    }

    #[test]
    fn exhaustive_toy_b2_tree_matches_all_affine_sign_vectors() {
        let curve = toy_curve();
        let slots = toy_slots();
        for index_mask in 0u16..256 {
            let indices: [usize; 8] =
                std::array::from_fn(|slot| usize::from((index_mask >> slot) & 1));
            let mut direct = BTreeSet::new();
            for sign_mask in 0u16..256 {
                let mut sum = None;
                for slot in 0..8 {
                    let point = slots[slot].points[indices[slot]];
                    let point = if (sign_mask >> slot) & 1 != 0 {
                        curve.point_neg(Some(point))
                    } else {
                        Some(point)
                    };
                    sum = curve.point_add(sum, point);
                }
                direct.insert(KummerState::from_point(sum));
            }
            let leaves = std::array::from_fn::<_, 8, _>(|slot| {
                BTreeSet::from([KummerState::finite(slots[slot].points[indices[slot]].x)])
            });
            let k01 = combine_sets(curve, &leaves[0], &leaves[1]);
            let k23 = combine_sets(curve, &leaves[2], &leaves[3]);
            let k45 = combine_sets(curve, &leaves[4], &leaves[5]);
            let k67 = combine_sets(curve, &leaves[6], &leaves[7]);
            let k03 = combine_sets(curve, &k01, &k23);
            let k47 = combine_sets(curve, &k45, &k67);
            let tree = combine_sets(curve, &k03, &k47);
            assert_eq!(tree, direct, "index mask {index_mask}");
        }
    }

    fn planted_toy() -> (RelationSpec, SelectorWitness) {
        let curve = toy_curve();
        let slots = toy_slots();
        let indices = [1, 0, 1, 0, 1, 1, 0, 1];
        // The first pair cancels, so k03 also covers identity propagation.
        let signs = [false, true, false, false, false, true, false, false];
        let seed = RelationSpec {
            schema: RELATION_SCHEMA.into(),
            case_id: "toy-kummer-b2".into(),
            curve,
            target: slots[0].points[0],
            slots,
        };
        let target = seed.replay(&indices, &signs).expect("non-infinity target");
        (toy_relation(target), SelectorWitness { indices, signs })
    }

    fn complete_model(encoding: &KummerEncoding, witness: &KummerSemanticWitness) -> String {
        let assignment = encoding.assignment_for_witness(witness).unwrap();
        let mut output = String::from("s SATISFIABLE\nv ");
        for (id, value) in assignment.iter().copied().enumerate().skip(1) {
            let literal = if value { id as i64 } else { -(id as i64) };
            write!(output, "{literal} ").unwrap();
        }
        output.push_str("0\n");
        output
    }

    #[test]
    fn planted_semantics_recover_signs_and_mutations_fail() {
        let (relation, signed) = planted_toy();
        let encoding = KummerEncoding::from_relation(&relation).unwrap();
        let semantic = encoding
            .witness_from_signed_replay(&relation, &signed)
            .unwrap();
        assert!(semantic.internal.iter().any(|state| state.infinity));
        assert!(encoding.evaluate_semantic_witness(&semantic).unwrap());
        let prefix = encoding.semantic_prefix(&semantic).unwrap();
        let recovered = encoding.decode_semantic_prefix(&relation, &prefix).unwrap();
        assert_eq!(
            relation.replay(&recovered.witness.indices, &recovered.witness.signs),
            Some(relation.target)
        );
        assert!((1..=256).contains(&recovered.sign_vectors_tested));

        let mut changed = semantic.clone();
        changed.indices[0] ^= 1;
        assert!(!encoding.evaluate_semantic_witness(&changed).unwrap());
        let mut changed = semantic.clone();
        changed.internal[1].x = (changed.internal[1].x + 1) % relation.curve.p;
        assert!(!encoding.evaluate_semantic_witness(&changed).unwrap());
        let mut changed = semantic.clone();
        changed.internal[1] = KummerState::infinity();
        assert!(!encoding.evaluate_semantic_witness(&changed).unwrap());

        let alternate = relation.slots[0]
            .points
            .iter()
            .copied()
            .find(|point| point.x != relation.target.x)
            .unwrap();
        let mut changed_relation = relation.clone();
        changed_relation.target = alternate;
        let changed_encoding = KummerEncoding::from_relation(&changed_relation).unwrap();
        assert!(!changed_encoding
            .evaluate_semantic_witness(&semantic)
            .unwrap());

        let model = complete_model(&encoding, &semantic);
        assert!(encoding.decode_solver_model(&relation, &model).is_ok());
        let omitted = model.replacen("1 ", "", 1);
        assert!(encoding.decode_solver_model(&relation, &omitted).is_err());
        let contradictory = model.replacen("0\n", "1 -1 0\n", 1);
        assert!(encoding
            .decode_solver_model(&relation, &contradictory)
            .is_err());
        let assignment = encoding.assignment_for_witness(&semantic).unwrap();
        let gate_id = encoding.gates[0].output as usize;
        let old = if assignment[gate_id] {
            gate_id.to_string()
        } else {
            format!("-{gate_id}")
        };
        let new = if assignment[gate_id] {
            format!("-{gate_id}")
        } else {
            gate_id.to_string()
        };
        let bad_gate = model.replacen(&format!("{old} "), &format!("{new} "), 1);
        assert!(encoding.decode_solver_model(&relation, &bad_gate).is_err());
    }

    #[test]
    fn ordinates_do_not_change_formula_and_renderings_are_strict() {
        let (relation, _) = planted_toy();
        let first = KummerEncoding::from_relation(&relation).unwrap();
        let mut negated = relation.clone();
        for slot in &mut negated.slots {
            for point in &mut slot.points {
                point.y = negated.curve.neg(point.y);
            }
        }
        negated.target.y = negated.curve.neg(negated.target.y);
        let second = KummerEncoding::from_relation(&negated).unwrap();
        assert_ne!(first.relation_sha256, second.relation_sha256);
        assert_eq!(first.kummer_input_sha256, second.kummer_input_sha256);
        assert_eq!(first.to_dimacs(), second.to_dimacs());
        assert_eq!(first.to_cnf_xor(), second.to_cnf_xor());

        let cnf = first.to_dimacs();
        let xnf = first.to_cnf_xor();
        validate_dimacs(&cnf, false).unwrap();
        validate_dimacs(&xnf, true).unwrap();
        assert_eq!(cnf, first.to_dimacs());
        assert_eq!(xnf, first.to_cnf_xor());
        assert!(first.statistics().forbidden.all_zero());
    }

    #[test]
    fn direct_s3_matches_all_finite_real_sums() {
        let curve = toy_curve();
        let classes = all_kummer_classes(curve);
        for left in classes.iter().copied().filter(|state| !state.infinity) {
            for right in classes.iter().copied().filter(|state| !state.infinity) {
                for parent in direct_kummer_outputs(curve, left, right) {
                    if !parent.infinity {
                        assert_eq!(semaev_s3(curve, left.x, right.x, parent.x), 0);
                    }
                }
            }
        }
    }
}
