//! Pair-compressed input domains for the incremental Kummer SAT experiment.
//!
//! This module constructs only four signed two-slot domains. It deliberately
//! has no type capable of storing a four-slot support or a pair-of-pair table.

use crate::algebra::AffinePoint;
use crate::circuit::{
    evaluate_gates, forbid_value, hex_digest, normalize_xor, push_clause, ArithmeticCounts,
    CircuitBuilder, Constraints, ForbiddenCounters, Gate, GateKind, Lit,
};
use crate::ir::RelationSpec;
use crate::kummer::{constrain_kummer_add, constrain_state, KummerState, StateBits};
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::collections::BTreeMap;
use std::fmt::Write as _;

pub const PAIR_INCREMENTAL_SCHEMA: &str = "prime31.kummer-pair-domains/v1";
pub const PAIR_PARAMETRIC_ENCODING_SCHEMA: &str = "prime31.kummer-pair-parametric-circuit/v1";
pub const PAIR_SLOTS: [[usize; 2]; 4] = [[0, 1], [2, 3], [4, 5], [6, 7]];
const SIGN_ORDER: [[bool; 2]; 4] = [[false, false], [false, true], [true, false], [true, true]];

#[derive(Clone, Copy, Debug, Deserialize, Eq, Ord, PartialEq, PartialOrd, Serialize)]
#[serde(deny_unknown_fields)]
pub struct PairLeafWitness {
    pub left_index: usize,
    pub right_index: usize,
    pub left_negated: bool,
    pub right_negated: bool,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct PairDomainEntry {
    pub state: KummerState,
    pub representative: Option<AffinePoint>,
    pub witness: PairLeafWitness,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct PairDomainStatistics {
    pub slots: [usize; 2],
    pub construction_probes: u64,
    pub point_add_calls: u64,
    pub point_neg_calls: u64,
    pub retained_entries: usize,
    pub duplicate_outputs: u64,
    pub retained_entry_bytes: usize,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct PairDomain {
    pub slots: [usize; 2],
    pub entries: Vec<PairDomainEntry>,
    pub statistics: PairDomainStatistics,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct PairDomainSet {
    pub schema: String,
    pub source_case_id: String,
    pub pair_input_sha256: String,
    pub base_size: usize,
    pub domains: [PairDomain; 4],
    pub construction_probes: u64,
    pub point_add_calls: u64,
    pub point_neg_calls: u64,
    pub retained_entries: usize,
    pub duplicate_outputs: u64,
    pub retained_entry_bytes: usize,
    pub four_slot_entries: u64,
    pub half_table_entries: u64,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct PairRecovery {
    pub selected_entries: [usize; 4],
    pub representative_negation_mask: u8,
    pub indices: [usize; 8],
    pub signs: [bool; 8],
    pub masks_tested: u8,
    pub replay_point_add_calls: u64,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct PairParametricStatistics {
    pub schema: String,
    pub pair_input_sha256: String,
    pub field_bits: usize,
    pub base_size: usize,
    pub pair_selector_input_bits: usize,
    pub existential_state_bits: usize,
    pub target_assumption_bits: usize,
    pub semantic_input_bits: usize,
    pub boolean_variables: u32,
    pub and_gates: usize,
    pub xor_gates: usize,
    pub assertions: usize,
    pub ordinary_cnf_clauses: usize,
    pub cnf_xor_ordinary_clauses: usize,
    pub cnf_xor_rows: usize,
    pub local_kummer_relations: usize,
    pub pair_construction_probes: u64,
    pub pair_retained_entries: usize,
    pub pair_duplicate_outputs: u64,
    pub pair_retained_entry_bytes: usize,
    pub four_slot_entries: u64,
    pub half_table_entries: u64,
    pub arithmetic: ArithmeticCounts,
    pub forbidden: ForbiddenCounters,
}

#[derive(Clone, Debug)]
struct StateIds {
    infinity: u32,
    x: Vec<u32>,
}

#[derive(Clone, Debug)]
pub struct PairParametricEncoding {
    pair_input_sha256: String,
    field_bits: usize,
    base_size: usize,
    domains: PairDomainSet,
    selector_ids: [Vec<u32>; 4],
    state_ids: [StateIds; 2],
    target_ids: Vec<u32>,
    semantic_ids: Vec<u32>,
    max_variable: u32,
    gates: Vec<Gate>,
    assertions: Vec<Lit>,
    arithmetic: ArithmeticCounts,
}

fn pair_input_digest(relation: &RelationSpec) -> Result<String, String> {
    let projection = json!({
        "schema": PAIR_INCREMENTAL_SCHEMA,
        "curve": {
            "p": relation.curve.p,
            "a": relation.curve.a,
            "b": relation.curve.b,
            "order": relation.curve.order
        },
        "slots": relation.slots.iter().map(|slot| json!({
            "label": slot.label,
            "points": slot.points
        })).collect::<Vec<_>>()
    });
    serde_json::to_vec(&projection)
        .map(|bytes| hex_digest(&bytes))
        .map_err(|error| error.to_string())
}

fn signed_point(
    relation: &RelationSpec,
    slot: usize,
    index: usize,
    negated: bool,
) -> Option<AffinePoint> {
    let point = relation.slots[slot].points[index];
    if negated {
        relation.curve.point_neg(Some(point))
    } else {
        Some(point)
    }
}

fn build_domain(relation: &RelationSpec, slots: [usize; 2]) -> PairDomain {
    let base_size = relation.base_size();
    let mut by_state = BTreeMap::<KummerState, PairDomainEntry>::new();
    let mut construction_probes = 0u64;
    let mut point_neg_calls = 0u64;

    for left_index in 0..base_size {
        for right_index in 0..base_size {
            for [left_negated, right_negated] in SIGN_ORDER {
                construction_probes += 1;
                point_neg_calls += u64::from(left_negated) + u64::from(right_negated);
                let left = signed_point(relation, slots[0], left_index, left_negated);
                let right = signed_point(relation, slots[1], right_index, right_negated);
                let representative = relation.curve.point_add(left, right);
                let state = KummerState::from_point(representative);
                by_state.entry(state).or_insert_with(|| PairDomainEntry {
                    state,
                    representative,
                    witness: PairLeafWitness {
                        left_index,
                        right_index,
                        left_negated,
                        right_negated,
                    },
                });
            }
        }
    }

    let entries = by_state.into_values().collect::<Vec<_>>();
    let retained_entry_bytes = entries
        .iter()
        .map(|entry| {
            serde_json::to_vec(entry)
                .expect("serializable pair entry")
                .len()
        })
        .sum();
    let retained_entries = entries.len();
    let duplicate_outputs = construction_probes - retained_entries as u64;
    PairDomain {
        slots,
        entries,
        statistics: PairDomainStatistics {
            slots,
            construction_probes,
            point_add_calls: construction_probes,
            point_neg_calls,
            retained_entries,
            duplicate_outputs,
            retained_entry_bytes,
        },
    }
}

impl PairDomainSet {
    pub fn from_relation(relation: &RelationSpec) -> Result<Self, String> {
        relation.validate().map_err(|error| error.to_string())?;
        let domains = PAIR_SLOTS.map(|slots| build_domain(relation, slots));
        let construction_probes = domains
            .iter()
            .map(|domain| domain.statistics.construction_probes)
            .sum();
        let point_add_calls = domains
            .iter()
            .map(|domain| domain.statistics.point_add_calls)
            .sum();
        let point_neg_calls = domains
            .iter()
            .map(|domain| domain.statistics.point_neg_calls)
            .sum();
        let retained_entries = domains
            .iter()
            .map(|domain| domain.statistics.retained_entries)
            .sum();
        let duplicate_outputs = domains
            .iter()
            .map(|domain| domain.statistics.duplicate_outputs)
            .sum();
        let retained_entry_bytes = domains
            .iter()
            .map(|domain| domain.statistics.retained_entry_bytes)
            .sum();
        let base_size = relation.base_size();
        if construction_probes != 16 * (base_size * base_size) as u64 {
            return Err("pair construction probe invariant failed".into());
        }
        if retained_entries > 16 * base_size * base_size {
            return Err("pair retained-entry bound failed".into());
        }
        Ok(Self {
            schema: PAIR_INCREMENTAL_SCHEMA.into(),
            source_case_id: relation.case_id.clone(),
            pair_input_sha256: pair_input_digest(relation)?,
            base_size,
            domains,
            construction_probes,
            point_add_calls,
            point_neg_calls,
            retained_entries,
            duplicate_outputs,
            retained_entry_bytes,
            four_slot_entries: 0,
            half_table_entries: 0,
        })
    }

    pub fn recover(
        &self,
        relation: &RelationSpec,
        selected_entries: [usize; 4],
    ) -> Result<Option<PairRecovery>, String> {
        if relation.base_size() != self.base_size
            || pair_input_digest(relation)? != self.pair_input_sha256
        {
            return Err("pair domains/relation mismatch".into());
        }
        let mut representatives = [None; 4];
        let mut pair_witnesses = [PairLeafWitness {
            left_index: 0,
            right_index: 0,
            left_negated: false,
            right_negated: false,
        }; 4];
        for pair in 0..4 {
            let entry = self.domains[pair]
                .entries
                .get(selected_entries[pair])
                .ok_or_else(|| format!("pair {pair} entry is outside the domain"))?;
            representatives[pair] = entry.representative;
            pair_witnesses[pair] = entry.witness;
        }

        for mask in 0u8..16 {
            let mut sum = None;
            let mut indices = [0usize; 8];
            let mut signs = [false; 8];
            for pair in 0..4 {
                let negate_pair = mask & (1 << pair) != 0;
                let point = if negate_pair {
                    relation.curve.point_neg(representatives[pair])
                } else {
                    representatives[pair]
                };
                sum = relation.curve.point_add(sum, point);
                let slots = PAIR_SLOTS[pair];
                let witness = pair_witnesses[pair];
                indices[slots[0]] = witness.left_index;
                indices[slots[1]] = witness.right_index;
                signs[slots[0]] = witness.left_negated ^ negate_pair;
                signs[slots[1]] = witness.right_negated ^ negate_pair;
            }
            if sum == Some(relation.target)
                && relation.replay(&indices, &signs) == Some(relation.target)
            {
                return Ok(Some(PairRecovery {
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
}

impl PairParametricEncoding {
    pub fn from_relation(relation: &RelationSpec) -> Result<Self, String> {
        relation.validate().map_err(|error| error.to_string())?;
        let p_plus_one = relation
            .curve
            .p
            .checked_add(1)
            .ok_or_else(|| "field modulus overflow".to_owned())?;
        if !p_plus_one.is_power_of_two() {
            return Err("pair-parametric circuit requires a Mersenne-prime modulus".into());
        }
        let field_bits = p_plus_one.trailing_zeros() as usize;
        if field_bits == 0 || field_bits >= 64 {
            return Err("unsupported Mersenne field width".into());
        }

        let domains = PairDomainSet::from_relation(relation)?;
        let pair_input_sha256 = domains.pair_input_sha256.clone();
        let mut builder = CircuitBuilder::default();
        let mut selector_lits = Vec::with_capacity(4);
        let mut selector_ids = Vec::with_capacity(4);
        for domain in &domains.domains {
            let width = usize::max(
                1,
                usize::BITS as usize - (domain.entries.len() - 1).leading_zeros() as usize,
            );
            let selector = builder.input_word(width)?;
            selector_ids.push(
                selector
                    .iter()
                    .map(|literal| literal.signed().expect("input variable") as u32)
                    .collect::<Vec<_>>(),
            );
            selector_lits.push(selector);
        }

        let mut hidden_bits = Vec::with_capacity(2);
        let mut state_ids = Vec::with_capacity(2);
        for _ in 0..2 {
            let infinity = builder.input()?;
            let infinity_id = infinity.signed().expect("input variable") as u32;
            let x = builder.input_word(field_bits)?;
            let x_ids = x
                .iter()
                .map(|literal| literal.signed().expect("input variable") as u32)
                .collect::<Vec<_>>();
            hidden_bits.push(StateBits { infinity, x });
            state_ids.push(StateIds {
                infinity: infinity_id,
                x: x_ids,
            });
        }
        let target_x = builder.input_word(field_bits)?;
        let target_ids = target_x
            .iter()
            .map(|literal| literal.signed().expect("input variable") as u32)
            .collect::<Vec<_>>();

        let mut semantic_ids = selector_ids.iter().flatten().copied().collect::<Vec<_>>();
        for state in &state_ids {
            semantic_ids.push(state.infinity);
            semantic_ids.extend(state.x.iter().copied());
        }
        semantic_ids.extend(target_ids.iter().copied());

        for (selector, domain) in selector_lits.iter().zip(&domains.domains) {
            if !domain.entries.len().is_power_of_two() {
                builder.assert_less_than_constant(selector, domain.entries.len())?;
            }
        }
        for state in &hidden_bits {
            constrain_state(&mut builder, state)?;
        }
        let target = StateBits {
            infinity: Lit::Const(false),
            x: target_x,
        };
        constrain_state(&mut builder, &target)?;

        let mut leaves = Vec::with_capacity(4);
        for (selector, domain) in selector_lits.iter().zip(&domains.domains) {
            let infinities = domain
                .entries
                .iter()
                .map(|entry| u64::from(entry.state.infinity))
                .collect::<Vec<_>>();
            let xs = domain
                .entries
                .iter()
                .map(|entry| entry.state.x)
                .collect::<Vec<_>>();
            let infinity_word = builder.select_constant_word(selector, &infinities, 1)?;
            leaves.push(StateBits {
                infinity: infinity_word[0],
                x: builder.select_constant_word(selector, &xs, field_bits)?,
            });
        }
        for leaf in &leaves {
            constrain_state(&mut builder, leaf)?;
        }

        constrain_kummer_add(
            &mut builder,
            relation.curve,
            &leaves[0],
            &leaves[1],
            &hidden_bits[0],
        )?;
        constrain_kummer_add(
            &mut builder,
            relation.curve,
            &leaves[2],
            &leaves[3],
            &hidden_bits[1],
        )?;
        constrain_kummer_add(
            &mut builder,
            relation.curve,
            &hidden_bits[0],
            &hidden_bits[1],
            &target,
        )?;

        Ok(Self {
            pair_input_sha256,
            field_bits,
            base_size: relation.base_size(),
            domains,
            selector_ids: selector_ids.try_into().expect("four pair selectors"),
            state_ids: state_ids.try_into().expect("two hidden states"),
            target_ids,
            semantic_ids,
            max_variable: builder.next_id,
            gates: builder.gates,
            assertions: builder.assertions,
            arithmetic: builder.arithmetic,
        })
    }

    fn check_relation(&self, relation: &RelationSpec) -> Result<(), String> {
        relation.validate().map_err(|error| error.to_string())?;
        if relation.base_size() != self.base_size
            || pair_input_digest(relation)? != self.pair_input_sha256
        {
            return Err("relation does not match the target-independent pair input".into());
        }
        Ok(())
    }

    pub fn domains(&self) -> &PairDomainSet {
        &self.domains
    }

    pub fn semantic_variable_ids(&self) -> &[u32] {
        &self.semantic_ids
    }

    pub fn target_assumptions(&self, relation: &RelationSpec) -> Result<Vec<i64>, String> {
        self.check_relation(relation)?;
        Ok(self
            .target_ids
            .iter()
            .copied()
            .enumerate()
            .map(|(bit, id)| {
                if relation.target.x >> bit & 1 != 0 {
                    i64::from(id)
                } else {
                    -i64::from(id)
                }
            })
            .collect())
    }

    pub fn statistics(&self) -> PairParametricStatistics {
        let and_gates = self
            .gates
            .iter()
            .filter(|gate| matches!(gate.kind, GateKind::And(..)))
            .count();
        let xor_gates = self.gates.len() - and_gates;
        let pair_selector_input_bits = self.selector_ids.iter().map(Vec::len).sum::<usize>();
        let existential_state_bits = self.state_ids.len() * (self.field_bits + 1);
        PairParametricStatistics {
            schema: PAIR_PARAMETRIC_ENCODING_SCHEMA.into(),
            pair_input_sha256: self.pair_input_sha256.clone(),
            field_bits: self.field_bits,
            base_size: self.base_size,
            pair_selector_input_bits,
            existential_state_bits,
            target_assumption_bits: self.target_ids.len(),
            semantic_input_bits: self.semantic_ids.len(),
            boolean_variables: self.max_variable,
            and_gates,
            xor_gates,
            assertions: self.assertions.len(),
            ordinary_cnf_clauses: and_gates * 3 + xor_gates * 4 + self.assertions.len(),
            cnf_xor_ordinary_clauses: and_gates * 3 + self.assertions.len(),
            cnf_xor_rows: xor_gates,
            local_kummer_relations: 3,
            pair_construction_probes: self.domains.construction_probes,
            pair_retained_entries: self.domains.retained_entries,
            pair_duplicate_outputs: self.domains.duplicate_outputs,
            pair_retained_entry_bytes: self.domains.retained_entry_bytes,
            four_slot_entries: self.domains.four_slot_entries,
            half_table_entries: self.domains.half_table_entries,
            arithmetic: self.arithmetic.clone(),
            forbidden: ForbiddenCounters::default(),
        }
    }

    fn assignment_for_semantics(
        &self,
        relation: &RelationSpec,
        selected_entries: [usize; 4],
        internal: [KummerState; 2],
    ) -> Result<Vec<bool>, String> {
        self.check_relation(relation)?;
        let mut assignment = vec![false; self.max_variable as usize + 1];
        for (pair, selected_entry) in selected_entries.iter().copied().enumerate() {
            if selected_entry >= self.domains.domains[pair].entries.len() {
                return Err(format!("pair {pair} entry is outside the domain"));
            }
            for (bit, id) in self.selector_ids[pair].iter().copied().enumerate() {
                assignment[id as usize] = selected_entry >> bit & 1 != 0;
            }
        }
        for (state, ids) in internal.iter().zip(&self.state_ids) {
            if state.x >= (1u64 << self.field_bits) - 1 || (state.infinity && state.x != 0) {
                return Err("invalid hidden Kummer state".into());
            }
            assignment[ids.infinity as usize] = state.infinity;
            for (bit, id) in ids.x.iter().copied().enumerate() {
                assignment[id as usize] = state.x >> bit & 1 != 0;
            }
        }
        for (bit, id) in self.target_ids.iter().copied().enumerate() {
            assignment[id as usize] = relation.target.x >> bit & 1 != 0;
        }
        evaluate_gates(&self.gates, &mut assignment);
        Ok(assignment)
    }

    pub fn evaluate_semantics(
        &self,
        relation: &RelationSpec,
        selected_entries: [usize; 4],
        internal: [KummerState; 2],
    ) -> Result<bool, String> {
        let assignment = self.assignment_for_semantics(relation, selected_entries, internal)?;
        Ok(self
            .assertions
            .iter()
            .all(|literal| literal.value(&assignment)))
    }

    pub fn semantic_prefix(
        &self,
        relation: &RelationSpec,
        selected_entries: [usize; 4],
        internal: [KummerState; 2],
    ) -> Result<String, String> {
        let assignment = self.assignment_for_semantics(relation, selected_entries, internal)?;
        Ok(self
            .semantic_ids
            .iter()
            .map(|id| if assignment[*id as usize] { '1' } else { '0' })
            .collect())
    }

    fn decode_assignment(
        &self,
        relation: &RelationSpec,
        assignment: &[bool],
    ) -> Result<PairRecovery, String> {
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
            return Err("model violates a pair-parametric assertion".into());
        }
        for (bit, id) in self.target_ids.iter().copied().enumerate() {
            if assignment[id as usize] != (relation.target.x >> bit & 1 != 0) {
                return Err(format!(
                    "model target bit {bit} disagrees with the public target"
                ));
            }
        }
        let mut selected_entries = [0usize; 4];
        for (pair, selected_entry) in selected_entries.iter_mut().enumerate() {
            for (bit, id) in self.selector_ids[pair].iter().copied().enumerate() {
                *selected_entry |= usize::from(assignment[id as usize]) << bit;
            }
            if *selected_entry >= self.domains.domains[pair].entries.len() {
                return Err(format!("decoded pair {pair} entry is outside the domain"));
            }
        }
        self.domains
            .recover(relation, selected_entries)?
            .ok_or_else(|| "decoded pair classes have no exact affine replay".into())
    }

    pub fn decode_semantic_prefix(
        &self,
        relation: &RelationSpec,
        prefix: &str,
    ) -> Result<PairRecovery, String> {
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

    pub fn decode_native_model(
        &self,
        relation: &RelationSpec,
        model: &[bool],
    ) -> Result<PairRecovery, String> {
        if model.len() != self.max_variable as usize {
            return Err(format!(
                "native model has {} variables; expected {}",
                model.len(),
                self.max_variable
            ));
        }
        let mut assignment = vec![false; model.len() + 1];
        assignment[1..].copy_from_slice(model);
        self.decode_assignment(relation, &assignment)
    }

    pub fn to_dimacs(&self) -> String {
        self.render(false, None)
    }

    pub fn to_cnf_xor(&self) -> String {
        self.render(true, None)
    }

    pub fn to_cnf_xor_with_target_units(&self, relation: &RelationSpec) -> Result<String, String> {
        self.check_relation(relation)?;
        Ok(self.render(true, Some(relation.target.x)))
    }

    fn render(&self, native_xor: bool, target_units: Option<u64>) -> String {
        let (mut clauses, xors) = self.constraints(native_xor);
        if let Some(target_x) = target_units {
            for (bit, id) in self.target_ids.iter().copied().enumerate() {
                clauses.push(vec![if target_x >> bit & 1 != 0 {
                    i64::from(id)
                } else {
                    -i64::from(id)
                }]);
            }
        }
        let mut output = String::new();
        writeln!(output, "c schema {PAIR_PARAMETRIC_ENCODING_SCHEMA}").expect("String write");
        writeln!(output, "c pair_input_sha256 {}", self.pair_input_sha256).expect("String write");
        writeln!(output, "c field_bits {}", self.field_bits).expect("String write");
        for pair in 0..4 {
            let ids = self.selector_ids[pair]
                .iter()
                .map(u32::to_string)
                .collect::<Vec<_>>()
                .join(",");
            writeln!(output, "c pair {pair} selector_bits {ids}").expect("String write");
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
        let target_ids = self
            .target_ids
            .iter()
            .map(u32::to_string)
            .collect::<Vec<_>>()
            .join(",");
        writeln!(output, "c target_x_bits {target_ids}").expect("String write");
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::circuit::validate_dimacs;
    use crate::ir::{SlotDomain, RELATION_SCHEMA};
    use crate::kummer::KummerEncoding;
    use crate::panel::{planted_word, prime31_weighted_relation, PanelTarget};
    use crate::{Curve, KummerState};
    use std::collections::BTreeSet;

    fn point_key(point: Option<AffinePoint>) -> (bool, u64, u64) {
        match point {
            None => (true, 0, 0),
            Some(point) => (false, point.x, point.y),
        }
    }

    fn direct_outputs(relation: &RelationSpec) -> BTreeSet<(bool, u64, u64)> {
        let base_size = relation.base_size();
        let mut outputs = BTreeSet::new();
        let words = base_size.pow(8);
        for mut word in 0..words {
            let mut indices = [0usize; 8];
            for index in &mut indices {
                *index = word % base_size;
                word /= base_size;
            }
            for sign_mask in 0u16..256 {
                let mut signs = [false; 8];
                for (slot, sign) in signs.iter_mut().enumerate() {
                    *sign = sign_mask & (1 << slot) != 0;
                }
                outputs.insert(point_key(relation.replay(&indices, &signs)));
            }
        }
        outputs
    }

    fn compressed_outputs(
        relation: &RelationSpec,
        domains: &PairDomainSet,
    ) -> BTreeSet<(bool, u64, u64)> {
        let mut outputs = BTreeSet::new();
        for a in &domains.domains[0].entries {
            for b in &domains.domains[1].entries {
                for c in &domains.domains[2].entries {
                    for d in &domains.domains[3].entries {
                        let representatives = [
                            a.representative,
                            b.representative,
                            c.representative,
                            d.representative,
                        ];
                        for mask in 0u8..16 {
                            let mut sum = None;
                            for (pair, representative) in
                                representatives.iter().copied().enumerate()
                            {
                                let point = if mask & (1 << pair) != 0 {
                                    relation.curve.point_neg(representative)
                                } else {
                                    representative
                                };
                                sum = relation.curve.point_add(sum, point);
                            }
                            outputs.insert(point_key(sum));
                        }
                    }
                }
            }
        }
        outputs
    }

    fn toy_relation() -> RelationSpec {
        let curve = Curve {
            p: 31,
            a: 2,
            b: 3,
            order: None,
        };
        let base = curve.canonical_base(2).unwrap();
        RelationSpec {
            schema: RELATION_SCHEMA.into(),
            case_id: "toy-f31-pair-b2".into(),
            curve,
            target: base[0],
            slots: (0..8)
                .map(|slot| SlotDomain {
                    label: format!("toy-{slot}"),
                    points: base.clone(),
                })
                .collect(),
        }
    }

    fn planted_semantics(
        relation: &RelationSpec,
        domains: &PairDomainSet,
        trial: usize,
    ) -> ([usize; 4], [KummerState; 2]) {
        let (indices, signs) = planted_word(relation.base_size(), trial);
        let mut pair_points = [None; 4];
        let mut selected_entries = [0usize; 4];
        for pair in 0..4 {
            let slots = PAIR_SLOTS[pair];
            let left = signed_point(relation, slots[0], indices[slots[0]], signs[slots[0]]);
            let right = signed_point(relation, slots[1], indices[slots[1]], signs[slots[1]]);
            pair_points[pair] = relation.curve.point_add(left, right);
            let state = KummerState::from_point(pair_points[pair]);
            selected_entries[pair] = domains.domains[pair]
                .entries
                .iter()
                .position(|entry| entry.state == state)
                .expect("planted pair class in domain");
        }
        let internal = [
            KummerState::from_point(relation.curve.point_add(pair_points[0], pair_points[1])),
            KummerState::from_point(relation.curve.point_add(pair_points[2], pair_points[3])),
        ];
        (selected_entries, internal)
    }

    #[test]
    fn toy_b2_pair_quotient_preserves_every_exact_output() {
        let relation = toy_relation();
        let domains = PairDomainSet::from_relation(&relation).unwrap();
        assert_eq!(
            direct_outputs(&relation),
            compressed_outputs(&relation, &domains)
        );
        assert_eq!(domains.construction_probes, 64);
        assert_eq!(domains.four_slot_entries, 0);
        assert_eq!(domains.half_table_entries, 0);
    }

    #[test]
    fn prime31_b2_pair_quotient_preserves_every_exact_output() {
        let relation = prime31_weighted_relation(2, PanelTarget::Natural(0)).unwrap();
        let domains = PairDomainSet::from_relation(&relation).unwrap();
        assert_eq!(
            direct_outputs(&relation),
            compressed_outputs(&relation, &domains)
        );
        assert!(domains.retained_entries <= 64);
        assert_eq!(domains.construction_probes, 64);
    }

    #[test]
    fn construction_is_deterministic_and_keeps_lexicographic_witnesses() {
        let relation = prime31_weighted_relation(3, PanelTarget::Natural(0)).unwrap();
        let first = PairDomainSet::from_relation(&relation).unwrap();
        let second = PairDomainSet::from_relation(&relation).unwrap();
        assert_eq!(first, second);
        for domain in &first.domains {
            assert!(domain
                .entries
                .windows(2)
                .all(|window| window[0].state < window[1].state));
        }
    }

    #[test]
    fn planted_pair_selection_recovers_an_exact_leaf_witness() {
        let relation = prime31_weighted_relation(3, PanelTarget::Planted(0)).unwrap();
        let domains = PairDomainSet::from_relation(&relation).unwrap();
        for a in 0..domains.domains[0].entries.len() {
            for b in 0..domains.domains[1].entries.len() {
                for c in 0..domains.domains[2].entries.len() {
                    for d in 0..domains.domains[3].entries.len() {
                        if let Some(recovery) = domains.recover(&relation, [a, b, c, d]).unwrap() {
                            assert_eq!(
                                relation.replay(&recovery.indices, &recovery.signs),
                                Some(relation.target)
                            );
                            return;
                        }
                    }
                }
            }
        }
        panic!("planted relation was not recoverable from pair domains");
    }

    #[test]
    fn parametric_formula_is_target_independent_and_target_bits_are_assumptions() {
        let natural = prime31_weighted_relation(2, PanelTarget::Natural(0)).unwrap();
        let planted = prime31_weighted_relation(2, PanelTarget::Planted(1)).unwrap();
        let natural_encoding = PairParametricEncoding::from_relation(&natural).unwrap();
        let planted_encoding = PairParametricEncoding::from_relation(&planted).unwrap();
        assert_eq!(natural_encoding.to_cnf_xor(), planted_encoding.to_cnf_xor());
        assert_ne!(
            natural_encoding.target_assumptions(&natural).unwrap(),
            natural_encoding.target_assumptions(&planted).unwrap()
        );
        assert_eq!(
            natural_encoding.target_assumptions(&natural).unwrap().len(),
            31
        );
        validate_dimacs(&natural_encoding.to_dimacs(), false).unwrap();
        validate_dimacs(&natural_encoding.to_cnf_xor(), true).unwrap();
        validate_dimacs(
            &natural_encoding
                .to_cnf_xor_with_target_units(&planted)
                .unwrap(),
            true,
        )
        .unwrap();
    }

    #[test]
    fn planted_semantic_prefix_satisfies_and_recovers_exactly() {
        let relation = prime31_weighted_relation(3, PanelTarget::Planted(0)).unwrap();
        let encoding = PairParametricEncoding::from_relation(&relation).unwrap();
        let (selected_entries, internal) = planted_semantics(&relation, encoding.domains(), 0);
        assert!(encoding
            .evaluate_semantics(&relation, selected_entries, internal)
            .unwrap());
        let prefix = encoding
            .semantic_prefix(&relation, selected_entries, internal)
            .unwrap();
        let recovery = encoding.decode_semantic_prefix(&relation, &prefix).unwrap();
        assert_eq!(
            relation.replay(&recovery.indices, &recovery.signs),
            Some(relation.target)
        );
        assert!(encoding
            .decode_semantic_prefix(&relation, &prefix[..prefix.len() - 1])
            .is_err());

        let mut wrong_target = prefix.into_bytes();
        let target_begin = wrong_target.len() - 31;
        wrong_target[target_begin] = if wrong_target[target_begin] == b'0' {
            b'1'
        } else {
            b'0'
        };
        assert!(encoding
            .decode_semantic_prefix(&relation, std::str::from_utf8(&wrong_target).unwrap())
            .is_err());
    }

    #[test]
    fn three_relation_pair_circuit_is_strictly_smaller_than_frozen_b2_circuit() {
        let relation = prime31_weighted_relation(2, PanelTarget::Natural(0)).unwrap();
        let pair = PairParametricEncoding::from_relation(&relation).unwrap();
        let frozen = KummerEncoding::from_relation(&relation).unwrap();
        let pair_stats = pair.statistics();
        let frozen_stats = frozen.statistics();
        assert_eq!(pair_stats.local_kummer_relations, 3);
        assert_eq!(pair_stats.existential_state_bits, 64);
        assert_eq!(pair_stats.target_assumption_bits, 31);
        assert!(pair_stats.boolean_variables < frozen_stats.boolean_variables);
        assert!(pair_stats.cnf_xor_ordinary_clauses < frozen_stats.cnf_xor_ordinary_clauses);
        assert!(pair_stats.cnf_xor_rows < frozen_stats.cnf_xor_rows);
        assert_eq!(pair_stats.four_slot_entries, 0);
        assert_eq!(pair_stats.half_table_entries, 0);
        assert!(pair_stats.forbidden.all_zero());
    }
}
