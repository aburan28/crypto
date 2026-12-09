//! Functional Boolean lowering of the canonical weighted-selector predicate.
//!
//! The bit-level field arithmetic is the historical Mersenne implementation,
//! with deterministic commutative literal interning added at the gate boundary.
//! The exact parsed RCB instruction streams are lowered through `ProgramBackend`;
//! no formula operation is transcribed or reordered here.

use crate::factor_graph::{BooleanFactorGraph, BooleanFactorKind};
use crate::formula::{sha256_hex, PinnedFormulae, Program, ProgramBackend};
use crate::topology::Tree;
use prime31_selector_sat::{RelationSpec, SelectorWitness};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

pub const RCB_ENCODING_SCHEMA: &str = "prime31.rcb-selector-circuit/v1";

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub(crate) enum Lit {
    Const(bool),
    Var { id: u32, negated: bool },
}

impl Lit {
    const fn positive(id: u32) -> Self {
        Self::Var { id, negated: false }
    }

    const fn not(self) -> Self {
        match self {
            Self::Const(value) => Self::Const(!value),
            Self::Var { id, negated } => Self::Var {
                id,
                negated: !negated,
            },
        }
    }

    const fn value(self, assignment: &[bool]) -> bool {
        match self {
            Self::Const(value) => value,
            Self::Var { id, negated } => assignment[id as usize] ^ negated,
        }
    }

    const fn signed(self) -> Option<i64> {
        match self {
            Self::Const(_) => None,
            Self::Var { id, negated } => Some(if negated { -(id as i64) } else { id as i64 }),
        }
    }

    const fn variable_id(self) -> Option<u32> {
        match self {
            Self::Const(_) => None,
            Self::Var { id, .. } => Some(id),
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum GateKind {
    And(Lit, Lit),
    Xor(Lit, Lit),
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) struct Gate {
    pub output: u32,
    pub kind: GateKind,
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum GateOperator {
    And,
    Xor,
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct GateKey {
    operator: GateOperator,
    left: Lit,
    right: Lit,
}

type Word = Vec<Lit>;
type Constraints = (Vec<Vec<i64>>, Vec<(Vec<u32>, bool)>);

#[derive(Clone, Debug)]
struct PointBits {
    x: Word,
    y: Word,
    z: Word,
}

#[derive(Clone, Debug, Default, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct RcbArithmeticCounts {
    pub field_additions: u64,
    pub field_negations: u64,
    pub field_multiplications: u64,
    pub field_zero_tests: u64,
    pub word_muxes: u64,
    pub mixed_rcb_additions: u64,
    pub full_rcb_additions: u64,
}

#[derive(Clone, Debug, Default, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct RcbForbiddenCounters {
    pub secret_scalars_consumed: u64,
    pub witness_indices_or_signs_consumed: u64,
    pub pair_table_entries_consumed: u64,
    pub half_table_entries_consumed: u64,
    pub complete_selector_assignments_enumerated: u64,
    pub grader_records_consumed_after_target_extraction: u64,
    pub target_specific_topology_or_solver_advice_consumed: u64,
    pub precomputed_point_sums_consumed: u64,
}

impl RcbForbiddenCounters {
    pub fn all_zero(&self) -> bool {
        self == &Self::default()
    }
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct RcbEncodingStatistics {
    pub schema: String,
    pub candidate_id: String,
    pub case_id: String,
    pub relation_sha256: String,
    pub topology_sha256: String,
    pub field_bits: usize,
    pub base_size: usize,
    pub semantic_input_bits: usize,
    pub functional_variables: u32,
    pub boolean_variables: u32,
    pub and_gates: usize,
    pub xor_gates: usize,
    pub cse_hits: u64,
    pub assertions: usize,
    pub ordinary_cnf_clauses: usize,
    pub cnf_xor_ordinary_clauses: usize,
    pub cnf_xor_rows: usize,
    pub precision_growth_bits: u64,
    pub arithmetic: RcbArithmeticCounts,
    pub forbidden: RcbForbiddenCounters,
}

#[derive(Default)]
struct CircuitBuilder {
    next_id: u32,
    input_ids: Vec<u32>,
    gates: Vec<Gate>,
    assertions: Vec<Lit>,
    arithmetic: RcbArithmeticCounts,
    interned: BTreeMap<GateKey, u32>,
    cse_hits: u64,
}

impl CircuitBuilder {
    fn fresh_id(&mut self) -> Result<u32, String> {
        self.next_id = self
            .next_id
            .checked_add(1)
            .ok_or_else(|| "Boolean variable ID overflow".to_owned())?;
        Ok(self.next_id)
    }

    fn input(&mut self) -> Result<Lit, String> {
        let id = self.fresh_id()?;
        self.input_ids.push(id);
        Ok(Lit::positive(id))
    }

    fn gate(&mut self, operator: GateOperator, left: Lit, right: Lit) -> Result<Lit, String> {
        let (left, right) = if left <= right {
            (left, right)
        } else {
            (right, left)
        };
        let key = GateKey {
            operator,
            left,
            right,
        };
        if let Some(output) = self.interned.get(&key).copied() {
            self.cse_hits += 1;
            return Ok(Lit::positive(output));
        }
        let output = self.fresh_id()?;
        let kind = match operator {
            GateOperator::And => GateKind::And(left, right),
            GateOperator::Xor => GateKind::Xor(left, right),
        };
        self.gates.push(Gate { output, kind });
        self.interned.insert(key, output);
        Ok(Lit::positive(output))
    }

    fn and(&mut self, left: Lit, right: Lit) -> Result<Lit, String> {
        match (left, right) {
            (Lit::Const(false), _) | (_, Lit::Const(false)) => Ok(Lit::Const(false)),
            (Lit::Const(true), value) | (value, Lit::Const(true)) => Ok(value),
            (left, right) if left == right => Ok(left),
            (left, right) if left == right.not() => Ok(Lit::Const(false)),
            (left, right) => self.gate(GateOperator::And, left, right),
        }
    }

    fn xor(&mut self, left: Lit, right: Lit) -> Result<Lit, String> {
        match (left, right) {
            (Lit::Const(false), value) | (value, Lit::Const(false)) => Ok(value),
            (Lit::Const(true), value) | (value, Lit::Const(true)) => Ok(value.not()),
            (left, right) if left == right => Ok(Lit::Const(false)),
            (left, right) if left == right.not() => Ok(Lit::Const(true)),
            (left, right) => self.gate(GateOperator::Xor, left, right),
        }
    }

    fn or(&mut self, left: Lit, right: Lit) -> Result<Lit, String> {
        let both_false = self.and(left.not(), right.not())?;
        Ok(both_false.not())
    }

    fn and_many(&mut self, values: impl IntoIterator<Item = Lit>) -> Result<Lit, String> {
        let mut result = Lit::Const(true);
        for value in values {
            result = self.and(result, value)?;
        }
        Ok(result)
    }

    fn mux(&mut self, select: Lit, when_true: Lit, when_false: Lit) -> Result<Lit, String> {
        if when_true == when_false {
            return Ok(when_true);
        }
        let selected_true = self.and(select, when_true)?;
        let selected_false = self.and(select.not(), when_false)?;
        self.xor(selected_true, selected_false)
    }

    fn mux_word(
        &mut self,
        select: Lit,
        when_true: &[Lit],
        when_false: &[Lit],
    ) -> Result<Word, String> {
        if when_true.len() != when_false.len() {
            return Err("word mux width mismatch".into());
        }
        self.arithmetic.word_muxes += 1;
        when_true
            .iter()
            .copied()
            .zip(when_false.iter().copied())
            .map(|(left, right)| self.mux(select, left, right))
            .collect()
    }

    fn assert_true(&mut self, value: Lit) {
        if value != Lit::Const(true) {
            self.assertions.push(value);
        }
    }

    fn constant_word(value: u64, width: usize) -> Word {
        (0..width)
            .map(|bit| Lit::Const((value >> bit) & 1 != 0))
            .collect()
    }

    fn full_adder(&mut self, a: Lit, b: Lit, carry: Lit) -> Result<(Lit, Lit), String> {
        let pair_xor = self.xor(a, b)?;
        let sum = self.xor(pair_xor, carry)?;
        let pair_carry = self.and(a, b)?;
        let carry_through = self.and(pair_xor, carry)?;
        let carry_out = self.xor(pair_carry, carry_through)?;
        Ok((sum, carry_out))
    }

    fn ripple_add(&mut self, left: &[Lit], right: &[Lit]) -> Result<Word, String> {
        let width = left.len().max(right.len());
        let mut result = Vec::with_capacity(width + 1);
        let mut carry = Lit::Const(false);
        for bit in 0..width {
            let a = left.get(bit).copied().unwrap_or(Lit::Const(false));
            let b = right.get(bit).copied().unwrap_or(Lit::Const(false));
            let (sum, next_carry) = self.full_adder(a, b, carry)?;
            result.push(sum);
            carry = next_carry;
        }
        result.push(carry);
        Ok(result)
    }

    fn increment_if(&mut self, word: &[Lit], increment: Lit) -> Result<Word, String> {
        let mut output = Vec::with_capacity(word.len());
        let mut carry = increment;
        for bit in word.iter().copied() {
            output.push(self.xor(bit, carry)?);
            carry = self.and(bit, carry)?;
        }
        Ok(output)
    }

    fn canonicalize_mersenne(&mut self, word: &[Lit]) -> Result<Word, String> {
        let all_ones = self.and_many(word.iter().copied())?;
        word.iter()
            .copied()
            .map(|bit| self.and(bit, all_ones.not()))
            .collect()
    }

    fn field_add(&mut self, left: &[Lit], right: &[Lit]) -> Result<Word, String> {
        if left.len() != right.len() || left.is_empty() {
            return Err("field-add width mismatch".into());
        }
        self.arithmetic.field_additions += 1;
        let width = left.len();
        let sum = self.ripple_add(left, right)?;
        let folded = self.increment_if(&sum[..width], sum[width])?;
        self.canonicalize_mersenne(&folded)
    }

    fn field_neg(&mut self, value: &[Lit]) -> Result<Word, String> {
        self.arithmetic.field_negations += 1;
        let complemented = value.iter().copied().map(Lit::not).collect::<Vec<_>>();
        self.canonicalize_mersenne(&complemented)
    }

    fn field_sub(&mut self, left: &[Lit], right: &[Lit]) -> Result<Word, String> {
        let negative = self.field_neg(right)?;
        self.field_add(left, &negative)
    }

    fn field_mul(&mut self, left: &[Lit], right: &[Lit]) -> Result<Word, String> {
        if left.len() != right.len() || left.is_empty() {
            return Err("field-multiply width mismatch".into());
        }
        self.arithmetic.field_multiplications += 1;
        let width = left.len();
        let mut columns = vec![Vec::<Lit>::new(); width * 2 + 2];
        for (i, left_bit) in left.iter().copied().enumerate() {
            for (j, right_bit) in right.iter().copied().enumerate() {
                columns[i + j].push(self.and(left_bit, right_bit)?);
            }
        }
        for column in 0..columns.len() - 1 {
            while columns[column].len() >= 3 {
                let c = columns[column].pop().expect("length checked");
                let b = columns[column].pop().expect("length checked");
                let a = columns[column].pop().expect("length checked");
                let (sum, carry) = self.full_adder(a, b, c)?;
                columns[column].push(sum);
                columns[column + 1].push(carry);
            }
        }
        if columns.last().is_some_and(|column| column.len() > 2) {
            return Err("carry-save product overflowed allocated columns".into());
        }
        let mut row0 = Vec::with_capacity(columns.len());
        let mut row1 = Vec::with_capacity(columns.len());
        for column in columns {
            row0.push(column.first().copied().unwrap_or(Lit::Const(false)));
            row1.push(column.get(1).copied().unwrap_or(Lit::Const(false)));
        }
        let product = self.ripple_add(&row0, &row1)?;
        let mut reduced = vec![Lit::Const(false); width];
        for chunk in product.chunks(width) {
            let mut padded = vec![Lit::Const(false); width];
            padded[..chunk.len()].copy_from_slice(chunk);
            reduced = self.field_add(&reduced, &padded)?;
        }
        Ok(reduced)
    }

    fn field_zero(&mut self, value: &[Lit]) -> Result<Lit, String> {
        self.arithmetic.field_zero_tests += 1;
        self.and_many(value.iter().copied().map(Lit::not))
    }

    fn assert_word_equal(&mut self, left: &[Lit], right: &[Lit]) -> Result<(), String> {
        if left.len() != right.len() {
            return Err("field equality width mismatch".into());
        }
        for (left, right) in left.iter().copied().zip(right.iter().copied()) {
            let different = self.xor(left, right)?;
            self.assert_true(different.not());
        }
        Ok(())
    }

    fn assert_less_than_constant(&mut self, word: &[Lit], constant: usize) -> Result<(), String> {
        let mut borrow = Lit::Const(false);
        for (bit, input) in word.iter().copied().enumerate() {
            let constant_bit = (constant >> bit) & 1 != 0;
            borrow = if constant_bit {
                self.or(input.not(), borrow)?
            } else {
                self.and(input.not(), borrow)?
            };
        }
        self.assert_true(borrow);
        Ok(())
    }

    fn select_constant_word(
        &mut self,
        selector: &[Lit],
        constants: &[u64],
        width: usize,
    ) -> Result<Word, String> {
        let leaf_count = 1usize
            .checked_shl(selector.len() as u32)
            .ok_or_else(|| "selector width overflow".to_owned())?;
        if constants.is_empty() || constants.len() > leaf_count {
            return Err("selector constant-table shape mismatch".into());
        }
        let mut level = (0..leaf_count)
            .map(|index| Self::constant_word(*constants.get(index).unwrap_or(&constants[0]), width))
            .collect::<Vec<_>>();
        for select in selector.iter().copied() {
            let mut next = Vec::with_capacity(level.len() / 2);
            for pair_index in 0..level.len() / 2 {
                let pair = &level[2 * pair_index..2 * pair_index + 2];
                next.push(self.mux_word(select, &pair[1], &pair[0])?);
            }
            level = next;
        }
        level.pop().ok_or_else(|| "empty selector mux tree".into())
    }
}

struct BooleanFieldBackend<'a> {
    builder: &'a mut CircuitBuilder,
    width: usize,
}

impl ProgramBackend for BooleanFieldBackend<'_> {
    type Value = Word;

    fn constant(&mut self, value: u64) -> Result<Self::Value, String> {
        Ok(CircuitBuilder::constant_word(value, self.width))
    }

    fn add(&mut self, left: &Word, right: &Word) -> Result<Word, String> {
        self.builder.field_add(left, right)
    }

    fn subtract(&mut self, left: &Word, right: &Word) -> Result<Word, String> {
        self.builder.field_sub(left, right)
    }

    fn multiply(&mut self, left: &Word, right: &Word) -> Result<Word, String> {
        self.builder.field_mul(left, right)
    }
}

fn evaluate_formula(
    builder: &mut CircuitBuilder,
    width: usize,
    formula: &Program,
    curve_a: u64,
    curve_b: u64,
    left: &PointBits,
    right: &PointBits,
) -> Result<PointBits, String> {
    let mut inputs = BTreeMap::from([
        ("X1".into(), left.x.clone()),
        ("Y1".into(), left.y.clone()),
        ("Z1".into(), left.z.clone()),
        ("X2".into(), right.x.clone()),
        ("Y2".into(), right.y.clone()),
        ("Z2".into(), right.z.clone()),
        ("a".into(), CircuitBuilder::constant_word(curve_a, width)),
        (
            "b3".into(),
            CircuitBuilder::constant_word(
                (3 * u128::from(curve_b) % ((1u128 << width) - 1)) as u64,
                width,
            ),
        ),
    ]);
    let mut backend = BooleanFieldBackend { builder, width };
    inputs = formula.evaluate(&mut backend, inputs)?;
    let output = |name: &str| {
        inputs
            .get(name)
            .cloned()
            .ok_or_else(|| format!("EFD program did not assign {name}"))
    };
    Ok(PointBits {
        x: output("X3")?,
        y: output("Y3")?,
        z: output("Z3")?,
    })
}

fn evaluate_tree_bits(
    tree: &Tree,
    leaves: &[PointBits; 8],
    relation: &RelationSpec,
    formulae: &PinnedFormulae,
    width: usize,
    builder: &mut CircuitBuilder,
) -> Result<(PointBits, bool), String> {
    match tree {
        Tree::Leaf(slot) => leaves
            .get(*slot as usize)
            .cloned()
            .map(|point| (point, true))
            .ok_or_else(|| format!("topology leaf {slot} is outside 0..8")),
        Tree::Node(left_tree, right_tree) => {
            let (left, left_is_leaf) =
                evaluate_tree_bits(left_tree, leaves, relation, formulae, width, builder)?;
            let (right, right_is_leaf) =
                evaluate_tree_bits(right_tree, leaves, relation, formulae, width, builder)?;
            let result = match (left_is_leaf, right_is_leaf) {
                (true, true) | (false, true) => {
                    builder.arithmetic.mixed_rcb_additions += 1;
                    evaluate_formula(
                        builder,
                        width,
                        &formulae.mixed,
                        relation.curve.a,
                        relation.curve.b,
                        &left,
                        &right,
                    )?
                }
                (true, false) => {
                    builder.arithmetic.mixed_rcb_additions += 1;
                    evaluate_formula(
                        builder,
                        width,
                        &formulae.mixed,
                        relation.curve.a,
                        relation.curve.b,
                        &right,
                        &left,
                    )?
                }
                (false, false) => {
                    builder.arithmetic.full_rcb_additions += 1;
                    evaluate_formula(
                        builder,
                        width,
                        &formulae.full,
                        relation.curve.a,
                        relation.curve.b,
                        &left,
                        &right,
                    )?
                }
            };
            Ok((result, false))
        }
    }
}

#[derive(Clone, Debug)]
pub struct RcbBooleanEncoding {
    candidate_id: String,
    case_id: String,
    relation_sha256: String,
    topology_sha256: String,
    topology_text: String,
    field_bits: usize,
    base_size: usize,
    selector_ids: Vec<Vec<u32>>,
    sign_ids: Vec<u32>,
    max_variable: u32,
    gates: Vec<Gate>,
    assertions: Vec<Lit>,
    arithmetic: RcbArithmeticCounts,
    cse_hits: u64,
}

impl RcbBooleanEncoding {
    pub fn from_relation(
        candidate_id: impl Into<String>,
        relation: &RelationSpec,
        tree: &Tree,
    ) -> Result<Self, String> {
        relation.validate().map_err(|error| error.to_string())?;
        if tree.leaves() != (0..8).collect::<Vec<_>>() {
            return Err("candidate topology must contain leaves 0 through 7 exactly once".into());
        }
        let p_plus_one = relation
            .curve
            .p
            .checked_add(1)
            .ok_or_else(|| "field modulus overflow".to_owned())?;
        if !p_plus_one.is_power_of_two() {
            return Err("RCB selector circuit requires a Mersenne-prime modulus".into());
        }
        let field_bits = p_plus_one.trailing_zeros() as usize;
        if field_bits == 0 || field_bits >= 64 {
            return Err("unsupported Mersenne field width".into());
        }
        let base_size = relation.base_size();
        let selector_width = usize::BITS as usize - (base_size - 1).leading_zeros() as usize;
        let relation_bytes = serde_json::to_vec(relation).map_err(|error| error.to_string())?;
        let relation_sha256 = sha256_hex(&relation_bytes);
        let topology_text = tree.canonical_text();
        let topology_sha256 = sha256_hex(topology_text.as_bytes());
        let formulae = PinnedFormulae::load()?;

        let mut builder = CircuitBuilder::default();
        let mut selector_lits = Vec::with_capacity(8);
        let mut selector_ids = Vec::with_capacity(8);
        let mut sign_lits = Vec::with_capacity(8);
        let mut sign_ids = Vec::with_capacity(8);
        for _ in 0..8 {
            let selector = (0..selector_width)
                .map(|_| builder.input())
                .collect::<Result<Vec<_>, _>>()?;
            let ids = selector
                .iter()
                .map(|literal| literal.signed().expect("input is a variable") as u32)
                .collect::<Vec<_>>();
            let sign = builder.input()?;
            sign_ids.push(sign.signed().expect("input is a variable") as u32);
            selector_lits.push(selector);
            selector_ids.push(ids);
            sign_lits.push(sign);
        }
        if !base_size.is_power_of_two() {
            for selector in &selector_lits {
                builder.assert_less_than_constant(selector, base_size)?;
            }
        }

        let mut selected = Vec::with_capacity(8);
        for slot in 0..8 {
            let xs = relation.slots[slot]
                .points
                .iter()
                .map(|point| point.x)
                .collect::<Vec<_>>();
            let ys = relation.slots[slot]
                .points
                .iter()
                .map(|point| point.y)
                .collect::<Vec<_>>();
            let x = builder.select_constant_word(&selector_lits[slot], &xs, field_bits)?;
            let positive_y = builder.select_constant_word(&selector_lits[slot], &ys, field_bits)?;
            let negative_y = builder.field_neg(&positive_y)?;
            let y = builder.mux_word(sign_lits[slot], &negative_y, &positive_y)?;
            selected.push(PointBits {
                x,
                y,
                z: CircuitBuilder::constant_word(1, field_bits),
            });
        }
        let leaves: [PointBits; 8] = selected
            .try_into()
            .map_err(|_| "internal selected-leaf count is not eight".to_owned())?;
        let (sum, root_is_leaf) =
            evaluate_tree_bits(tree, &leaves, relation, &formulae, field_bits, &mut builder)?;
        if root_is_leaf {
            return Err("eight-leaf topology unexpectedly reduced to one leaf".into());
        }

        let z_zero = builder.field_zero(&sum.z)?;
        builder.assert_true(z_zero.not());
        let target_x = CircuitBuilder::constant_word(relation.target.x, field_bits);
        let target_y = CircuitBuilder::constant_word(relation.target.y, field_bits);
        let target_x_z = builder.field_mul(&target_x, &sum.z)?;
        let target_y_z = builder.field_mul(&target_y, &sum.z)?;
        builder.assert_word_equal(&sum.x, &target_x_z)?;
        builder.assert_word_equal(&sum.y, &target_y_z)?;

        let semantic_input_bits = selector_ids.iter().map(Vec::len).sum::<usize>() + sign_ids.len();
        if builder.input_ids.len() != semantic_input_bits
            || builder.input_ids != (1..=semantic_input_bits as u32).collect::<Vec<_>>()
        {
            return Err("semantic inputs are not the complete leading variable prefix".into());
        }

        Ok(Self {
            candidate_id: candidate_id.into(),
            case_id: relation.case_id.clone(),
            relation_sha256,
            topology_sha256,
            topology_text,
            field_bits,
            base_size,
            selector_ids,
            sign_ids,
            max_variable: builder.next_id,
            gates: builder.gates,
            assertions: builder.assertions,
            arithmetic: builder.arithmetic,
            cse_hits: builder.cse_hits,
        })
    }

    pub fn statistics(&self) -> RcbEncodingStatistics {
        let and_gates = self
            .gates
            .iter()
            .filter(|gate| matches!(gate.kind, GateKind::And(..)))
            .count();
        let xor_gates = self.gates.len() - and_gates;
        let semantic_input_bits =
            self.selector_ids.iter().map(Vec::len).sum::<usize>() + self.sign_ids.len();
        RcbEncodingStatistics {
            schema: RCB_ENCODING_SCHEMA.into(),
            candidate_id: self.candidate_id.clone(),
            case_id: self.case_id.clone(),
            relation_sha256: self.relation_sha256.clone(),
            topology_sha256: self.topology_sha256.clone(),
            field_bits: self.field_bits,
            base_size: self.base_size,
            semantic_input_bits,
            functional_variables: self.max_variable - semantic_input_bits as u32,
            boolean_variables: self.max_variable,
            and_gates,
            xor_gates,
            cse_hits: self.cse_hits,
            assertions: self.assertions.len(),
            ordinary_cnf_clauses: and_gates * 3 + xor_gates * 4 + self.assertions.len(),
            cnf_xor_ordinary_clauses: and_gates * 3 + self.assertions.len(),
            cnf_xor_rows: xor_gates,
            precision_growth_bits: 0,
            arithmetic: self.arithmetic.clone(),
            forbidden: RcbForbiddenCounters::default(),
        }
    }

    pub fn topology_text(&self) -> &str {
        &self.topology_text
    }

    pub fn semantic_variable_ids(&self) -> Vec<u32> {
        let mut ids = Vec::with_capacity(
            self.selector_ids.iter().map(Vec::len).sum::<usize>() + self.sign_ids.len(),
        );
        for slot in 0..8 {
            ids.extend(self.selector_ids[slot].iter().copied());
            ids.push(self.sign_ids[slot]);
        }
        ids
    }

    pub fn network_sha256(&self) -> String {
        let mut hash = Sha256::new();
        for field in [
            RCB_ENCODING_SCHEMA,
            &self.candidate_id,
            &self.case_id,
            &self.relation_sha256,
            &self.topology_sha256,
        ] {
            hash.update(field.as_bytes());
            hash.update([0]);
        }
        hash.update(self.field_bits.to_be_bytes());
        hash.update(self.base_size.to_be_bytes());
        hash.update(self.max_variable.to_be_bytes());
        for id in self.semantic_variable_ids() {
            hash.update(id.to_be_bytes());
        }
        for gate in &self.gates {
            hash.update(gate.output.to_be_bytes());
            match gate.kind {
                GateKind::And(left, right) => {
                    hash.update([0]);
                    hash_literal(&mut hash, left);
                    hash_literal(&mut hash, right);
                }
                GateKind::Xor(left, right) => {
                    hash.update([1]);
                    hash_literal(&mut hash, left);
                    hash_literal(&mut hash, right);
                }
            }
        }
        hash.update([2]);
        for assertion in &self.assertions {
            hash_literal(&mut hash, *assertion);
        }
        hash.finalize()
            .iter()
            .map(|byte| format!("{byte:02x}"))
            .collect()
    }

    pub fn factor_graph(&self) -> Result<BooleanFactorGraph, String> {
        let mut typed_scopes = Vec::with_capacity(self.gates.len() + self.assertions.len());
        for gate in &self.gates {
            let (kind, left, right) = match gate.kind {
                GateKind::And(left, right) => (BooleanFactorKind::And, left, right),
                GateKind::Xor(left, right) => (BooleanFactorKind::Xor, left, right),
            };
            let mut scope = vec![gate.output];
            if let Some(wire) = left.variable_id() {
                scope.push(wire);
            }
            if let Some(wire) = right.variable_id() {
                scope.push(wire);
            }
            typed_scopes.push((kind, scope));
        }
        for assertion in &self.assertions {
            typed_scopes.push((
                BooleanFactorKind::Assertion,
                assertion.variable_id().into_iter().collect(),
            ));
        }
        BooleanFactorGraph::from_typed_scopes(
            self.max_variable,
            self.semantic_variable_ids().len(),
            typed_scopes,
        )
    }

    pub fn evaluate_witness(&self, witness: &SelectorWitness) -> Result<bool, String> {
        let mut assignment = vec![false; self.max_variable as usize + 1];
        for slot in 0..8 {
            if witness.indices[slot] >= self.base_size {
                return Err(format!("slot {slot} index is outside the base"));
            }
            for (bit, id) in self.selector_ids[slot].iter().copied().enumerate() {
                assignment[id as usize] = (witness.indices[slot] >> bit) & 1 != 0;
            }
            assignment[self.sign_ids[slot] as usize] = witness.signs[slot];
        }
        evaluate_gates(&self.gates, &mut assignment);
        Ok(self
            .assertions
            .iter()
            .all(|literal| literal.value(&assignment)))
    }

    pub fn replay_witness(
        &self,
        relation: &RelationSpec,
        witness: &SelectorWitness,
    ) -> Result<bool, String> {
        if relation.case_id != self.case_id {
            return Err("relation/circuit case ID mismatch".into());
        }
        if sha256_hex(&serde_json::to_vec(relation).map_err(|error| error.to_string())?)
            != self.relation_sha256
        {
            return Err("relation/circuit digest mismatch".into());
        }
        Ok(relation.replay(&witness.indices, &witness.signs) == Some(relation.target))
    }

    pub fn decode_semantic_prefix(
        &self,
        relation: &RelationSpec,
        prefix: &str,
    ) -> Result<SelectorWitness, String> {
        let expected = self.semantic_variable_ids().len();
        if prefix.len() != expected {
            return Err(format!(
                "semantic model prefix has {} bits; expected {expected}",
                prefix.len()
            ));
        }
        let bits = prefix
            .bytes()
            .map(|byte| match byte {
                b'0' => Ok(false),
                b'1' => Ok(true),
                _ => Err("semantic model prefix contains a non-binary character".to_owned()),
            })
            .collect::<Result<Vec<_>, _>>()?;
        let mut cursor = 0;
        let mut witness = SelectorWitness {
            indices: [0; 8],
            signs: [false; 8],
        };
        for slot in 0..8 {
            for bit in 0..self.selector_ids[slot].len() {
                witness.indices[slot] |= usize::from(bits[cursor]) << bit;
                cursor += 1;
            }
            witness.signs[slot] = bits[cursor];
            cursor += 1;
            if witness.indices[slot] >= self.base_size {
                return Err(format!("decoded slot {slot} index is outside the base"));
            }
        }
        if !self.evaluate_witness(&witness)? {
            return Err("semantic model prefix fails complete circuit reevaluation".into());
        }
        if !self.replay_witness(relation, &witness)? {
            return Err("semantic model prefix fails independent EC replay".into());
        }
        Ok(witness)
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
        writeln!(output, "c schema {RCB_ENCODING_SCHEMA}").expect("String write");
        writeln!(output, "c candidate_id {}", self.candidate_id).expect("String write");
        writeln!(output, "c case_id {}", self.case_id).expect("String write");
        writeln!(output, "c relation_sha256 {}", self.relation_sha256).expect("String write");
        writeln!(output, "c topology_sha256 {}", self.topology_sha256).expect("String write");
        writeln!(output, "c field_bits {}", self.field_bits).expect("String write");
        for slot in 0..8 {
            let selector = self.selector_ids[slot]
                .iter()
                .map(u32::to_string)
                .collect::<Vec<_>>()
                .join(",");
            writeln!(
                output,
                "c slot {slot} selector_bits {selector} sign {}",
                self.sign_ids[slot]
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

fn hash_literal(hash: &mut Sha256, literal: Lit) {
    match literal {
        Lit::Const(false) => hash.update([0]),
        Lit::Const(true) => hash.update([1]),
        Lit::Var { id, negated } => {
            hash.update([if negated { 3 } else { 2 }]);
            hash.update(id.to_be_bytes());
        }
    }
}

fn evaluate_gates(gates: &[Gate], assignment: &mut [bool]) {
    for gate in gates {
        assignment[gate.output as usize] = match gate.kind {
            GateKind::And(left, right) => left.value(assignment) & right.value(assignment),
            GateKind::Xor(left, right) => left.value(assignment) ^ right.value(assignment),
        };
    }
}

const fn forbid_value(literal: Lit, value: bool) -> Lit {
    if value {
        literal.not()
    } else {
        literal
    }
}

fn push_clause(clauses: &mut Vec<Vec<i64>>, literals: &[Lit]) {
    let mut clause = BTreeSet::new();
    for literal in literals {
        match literal {
            Lit::Const(true) => return,
            Lit::Const(false) => {}
            Lit::Var { .. } => {
                let signed = literal.signed().expect("variable literal");
                if clause.contains(&-signed) {
                    return;
                }
                clause.insert(signed);
            }
        }
    }
    clauses.push(clause.into_iter().collect());
}

fn normalize_xor(literals: &[Lit]) -> (Vec<u32>, bool) {
    let mut variables = BTreeSet::new();
    let mut rhs = false;
    for literal in literals {
        match literal {
            Lit::Const(value) => rhs ^= value,
            Lit::Var { id, negated } => {
                rhs ^= negated;
                if !variables.insert(*id) {
                    variables.remove(id);
                }
            }
        }
    }
    (variables.into_iter().collect(), rhs)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::topology::{left_sequential_tree, ordered_eight_leaf_trees};
    use prime31_selector_sat::circuit::validate_dimacs;
    use prime31_selector_sat::ir::RELATION_SCHEMA;
    use prime31_selector_sat::{AffinePoint, Curve, SlotDomain, W8_ODD_WEIGHTS};

    fn evaluate_field_binary(width: usize, left: u64, right: u64, multiply: bool) -> u64 {
        let mut builder = CircuitBuilder::default();
        let left_bits = (0..width)
            .map(|_| builder.input().unwrap())
            .collect::<Vec<_>>();
        let right_bits = (0..width)
            .map(|_| builder.input().unwrap())
            .collect::<Vec<_>>();
        let output = if multiply {
            builder.field_mul(&left_bits, &right_bits).unwrap()
        } else {
            builder.field_add(&left_bits, &right_bits).unwrap()
        };
        let mut assignment = vec![false; builder.next_id as usize + 1];
        for bit in 0..width {
            assignment[builder.input_ids[bit] as usize] = (left >> bit) & 1 != 0;
            assignment[builder.input_ids[width + bit] as usize] = (right >> bit) & 1 != 0;
        }
        evaluate_gates(&builder.gates, &mut assignment);
        output.iter().enumerate().fold(0, |value, (bit, literal)| {
            value | (u64::from(literal.value(&assignment)) << bit)
        })
    }

    fn control_curve() -> Curve {
        Curve {
            p: 31,
            a: 1,
            b: 3,
            order: Some(41),
        }
    }

    fn tiny_relation() -> (RelationSpec, SelectorWitness) {
        let curve = control_curve();
        let base = curve.canonical_base(1).unwrap();
        let slots = W8_ODD_WEIGHTS
            .iter()
            .enumerate()
            .map(|(slot, weight)| SlotDomain {
                label: format!("w{weight}-slot-{slot}"),
                points: vec![curve.scalar_mul(*weight, base[0]).unwrap()],
            })
            .collect::<Vec<_>>();
        let seed = RelationSpec {
            schema: RELATION_SCHEMA.into(),
            case_id: "rcb-tiny-f31-b1".into(),
            curve,
            target: base[0],
            slots,
        };
        let (target, witness) = (0u16..256)
            .find_map(|mask| {
                let witness = SelectorWitness {
                    indices: [0; 8],
                    signs: std::array::from_fn(|slot| (mask >> slot) & 1 != 0),
                };
                seed.replay(&witness.indices, &witness.signs)
                    .map(|target| (target, witness))
            })
            .expect("at least one sign word has a finite sum");
        (RelationSpec { target, ..seed }, witness)
    }

    #[test]
    fn commutative_gate_interning_is_deterministic() {
        let mut builder = CircuitBuilder::default();
        let left = builder.input().unwrap();
        let right = builder.input().unwrap();
        assert_eq!(
            builder.and(left, right).unwrap(),
            builder.and(right, left).unwrap()
        );
        assert_eq!(
            builder.xor(left, right).unwrap(),
            builder.xor(right, left).unwrap()
        );
        assert_eq!(builder.gates.len(), 2);
        assert_eq!(builder.cse_hits, 2);
    }

    #[test]
    fn cse_mersenne_f31_arithmetic_is_exhaustive() {
        for left in 0..31 {
            for right in 0..31 {
                assert_eq!(
                    evaluate_field_binary(5, left, right, false),
                    (left + right) % 31
                );
                assert_eq!(
                    evaluate_field_binary(5, left, right, true),
                    (left * right) % 31
                );
            }
        }
    }

    #[test]
    fn sequential_rcb_circuit_matches_every_f31_b1_sign_word() {
        let (relation, planted) = tiny_relation();
        let encoding =
            RcbBooleanEncoding::from_relation("RCB-SEQ-MADD", &relation, &left_sequential_tree())
                .unwrap();
        assert_eq!(encoding.statistics().semantic_input_bits, 8);
        assert!(encoding.statistics().forbidden.all_zero());
        assert!(encoding.evaluate_witness(&planted).unwrap());
        assert!(encoding.replay_witness(&relation, &planted).unwrap());
        for mask in 0u16..256 {
            let witness = SelectorWitness {
                indices: [0; 8],
                signs: std::array::from_fn(|slot| (mask >> slot) & 1 != 0),
            };
            let direct = relation.replay(&witness.indices, &witness.signs) == Some(relation.target);
            assert_eq!(encoding.evaluate_witness(&witness).unwrap(), direct);
        }
        let cnf = encoding.to_dimacs();
        let xnf = encoding.to_cnf_xor();
        validate_dimacs(&cnf, false).unwrap();
        validate_dimacs(&xnf, true).unwrap();
        assert_eq!(cnf, encoding.to_dimacs());
        assert_eq!(xnf, encoding.to_cnf_xor());
    }

    #[test]
    fn representative_tree_orientations_match_native_semantics() {
        let (relation, planted) = tiny_relation();
        let trees = ordered_eight_leaf_trees();
        for index in [0, 1, 64, 214, 427, 428] {
            let encoding = RcbBooleanEncoding::from_relation(
                format!("RCB-TREE-{index:03}"),
                &relation,
                &trees[index],
            )
            .unwrap();
            assert!(encoding.evaluate_witness(&planted).unwrap());
            assert!(encoding.replay_witness(&relation, &planted).unwrap());
            assert_eq!(
                encoding.statistics().arithmetic.mixed_rcb_additions
                    + encoding.statistics().arithmetic.full_rcb_additions,
                7
            );
        }
    }

    #[test]
    fn semantic_prefix_decodes_and_replays_independently() {
        let (relation, witness) = tiny_relation();
        let encoding =
            RcbBooleanEncoding::from_relation("RCB-SEQ-MADD", &relation, &left_sequential_tree())
                .unwrap();
        let prefix = witness
            .signs
            .iter()
            .map(|sign| if *sign { '1' } else { '0' })
            .collect::<String>();
        assert_eq!(
            encoding.decode_semantic_prefix(&relation, &prefix).unwrap(),
            witness
        );
    }

    #[test]
    fn typed_factor_graph_matches_the_functional_circuit() {
        let (relation, _) = tiny_relation();
        let encoding =
            RcbBooleanEncoding::from_relation("RCB-SEQ-MADD", &relation, &left_sequential_tree())
                .unwrap();
        let circuit = encoding.statistics();
        let graph = encoding.factor_graph().unwrap();
        let statistics = graph.statistics();
        assert_eq!(statistics.boolean_variables, circuit.boolean_variables);
        assert_eq!(statistics.semantic_inputs, circuit.semantic_input_bits);
        assert_eq!(statistics.functional_wires, circuit.functional_variables);
        assert_eq!(statistics.and_factors, circuit.and_gates);
        assert_eq!(statistics.xor_factors, circuit.xor_gates);
        assert_eq!(statistics.assertion_factors, circuit.assertions);
        assert_eq!(
            statistics.factor_hyperedges,
            circuit.and_gates + circuit.xor_gates + circuit.assertions
        );
        assert_eq!(statistics.maximum_factor_arity, 3);
        assert_eq!(statistics.precision_growth_bits, 0);
        assert_eq!(graph.sha256(), encoding.factor_graph().unwrap().sha256());
    }

    #[test]
    fn malformed_topology_is_rejected_before_lowering() {
        let (relation, _) = tiny_relation();
        let malformed = Tree::Node(Box::new(Tree::Leaf(0)), Box::new(Tree::Leaf(0)));
        assert!(RcbBooleanEncoding::from_relation("bad", &relation, &malformed).is_err());
    }

    #[test]
    fn expected_control_point_is_on_curve() {
        let curve = control_curve();
        let point = AffinePoint { x: 1, y: 6 };
        assert!(curve.on_curve(point));
    }
}
