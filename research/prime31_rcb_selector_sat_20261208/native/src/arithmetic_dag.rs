//! Typed word-level arithmetic DAGs for the historical and complete-RCB predicates.
//!
//! The tracer preserves every counted field operation in the source lowering.
//! In particular, a Mersenne multiplication emits one multiplication node and
//! the same three modular-fold additions charged by the Boolean implementation
//! at every protocol width. Constants are typed operands rather than vertices;
//! this avoids manufacturing a high-degree shared-constant hub.

use crate::boolean::RcbArithmeticCounts;
use crate::elimination::{EliminationHeuristic, PrimalGraph};
use crate::formula::{PinnedFormulae, Program, ProgramBackend};
use crate::topology::Tree;
use prime31_selector_sat::RelationSpec;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet, HashSet};

pub const ARITHMETIC_DAG_SCHEMA: &str = "prime31.rcb-selector-arithmetic-dag/v1";

#[derive(Clone, Copy, Debug, Deserialize, Eq, Ord, PartialEq, PartialOrd, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum ArithmeticNodeKind {
    SemanticBit,
    FieldAdd,
    FieldNegate,
    FieldMultiply,
    FieldZeroTest,
    WordMux,
    FieldEquality,
    AssertTrue,
    SelectorRangeAssertion,
}

impl ArithmeticNodeKind {
    const fn tag(self) -> u8 {
        match self {
            Self::SemanticBit => 0,
            Self::FieldAdd => 1,
            Self::FieldNegate => 2,
            Self::FieldMultiply => 3,
            Self::FieldZeroTest => 4,
            Self::WordMux => 5,
            Self::FieldEquality => 6,
            Self::AssertTrue => 7,
            Self::SelectorRangeAssertion => 8,
        }
    }

    const fn output_type(self) -> ValueType {
        match self {
            Self::SemanticBit | Self::FieldZeroTest | Self::FieldEquality => ValueType::Bit,
            Self::FieldAdd | Self::FieldNegate | Self::WordMux => ValueType::Field,
            Self::FieldMultiply => ValueType::WideProduct,
            Self::AssertTrue | Self::SelectorRangeAssertion => ValueType::Unit,
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum ValueType {
    Bit,
    Field,
    WideProduct,
    Unit,
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum ArithmeticOperand {
    Node(u32),
    NegatedBitNode(u32),
    ProductChunk { product: u32, index: u32 },
    FieldConstant(u64),
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct FieldValue(ArithmeticOperand);

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct BitValue(ArithmeticOperand);

impl BitValue {
    fn not(self) -> Self {
        match self.0 {
            ArithmeticOperand::Node(id) => Self(ArithmeticOperand::NegatedBitNode(id)),
            ArithmeticOperand::NegatedBitNode(id) => Self(ArithmeticOperand::Node(id)),
            ArithmeticOperand::ProductChunk { .. } | ArithmeticOperand::FieldConstant(_) => {
                unreachable!("a bit value cannot contain a field constant")
            }
        }
    }
}

#[derive(Clone, Debug)]
struct ArithmeticNode {
    id: u32,
    kind: ArithmeticNodeKind,
    operands: Vec<ArithmeticOperand>,
}

#[derive(Clone, Debug, Default, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ArithmeticDagOperationCounts {
    pub field_additions: u64,
    pub field_negations: u64,
    pub field_multiplications: u64,
    pub field_zero_tests: u64,
    pub word_muxes: u64,
    pub mixed_curve_additions: u64,
    pub full_curve_additions: u64,
    pub jacobian_doublings: u64,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ArithmeticDagStatistics {
    pub schema: String,
    pub candidate_id: String,
    pub case_id: String,
    pub field_bits: usize,
    pub vertices: usize,
    pub semantic_bit_vertices: usize,
    pub operation_vertices: usize,
    pub ordinary_dependency_edges: usize,
    pub maximum_in_degree: usize,
    pub maximum_out_degree: usize,
    pub maximum_undirected_degree: usize,
    pub field_equalities: usize,
    pub assertions: usize,
    pub selector_range_assertions: usize,
    pub constant_operand_occurrences: usize,
    pub distinct_field_constants: usize,
    pub precision_growth_bits: u64,
    pub arithmetic: ArithmeticDagOperationCounts,
    pub graph_sha256: String,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ArithmeticDagOrderSummary {
    pub heuristic: EliminationHeuristic,
    pub vertices: usize,
    pub induced_width_upper_bound: usize,
    pub maximum_live_boundary_vertices: usize,
    pub maximum_gf2_prefix_cut_rank: usize,
    pub order_sha256: String,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ArithmeticDagStructuralMeasurement {
    pub graph: ArithmeticDagStatistics,
    pub minor_min_width_lower_bound: usize,
    pub orders: Vec<ArithmeticDagOrderSummary>,
}

#[derive(Clone, Debug)]
pub struct ArithmeticDag {
    candidate_id: String,
    case_id: String,
    field_bits: usize,
    nodes: Vec<ArithmeticNode>,
    arithmetic: ArithmeticDagOperationCounts,
}

#[derive(Clone, Copy)]
struct PointValue {
    x: FieldValue,
    y: FieldValue,
    z: FieldValue,
}

struct ArithmeticDagBuilder {
    field_bits: usize,
    modulus: u64,
    nodes: Vec<ArithmeticNode>,
    arithmetic: ArithmeticDagOperationCounts,
}

impl ArithmeticDagBuilder {
    fn new(field_bits: usize, modulus: u64) -> Result<Self, String> {
        if !(3..64).contains(&field_bits) || modulus != (1u64 << field_bits) - 1 {
            return Err("arithmetic DAG requires a supported Mersenne field".into());
        }
        Ok(Self {
            field_bits,
            modulus,
            nodes: Vec::new(),
            arithmetic: ArithmeticDagOperationCounts::default(),
        })
    }

    fn field_constant(&self, value: u64) -> FieldValue {
        FieldValue(ArithmeticOperand::FieldConstant(value % self.modulus))
    }

    fn semantic_bit(&mut self) -> Result<BitValue, String> {
        let id = self.push_node(ArithmeticNodeKind::SemanticBit, Vec::new())?;
        Ok(BitValue(ArithmeticOperand::Node(id)))
    }

    fn push_node(
        &mut self,
        kind: ArithmeticNodeKind,
        mut operands: Vec<ArithmeticOperand>,
    ) -> Result<u32, String> {
        if matches!(
            kind,
            ArithmeticNodeKind::FieldAdd
                | ArithmeticNodeKind::FieldMultiply
                | ArithmeticNodeKind::FieldEquality
        ) {
            operands.sort_unstable();
        }
        validate_operand_types(kind, &operands, &self.nodes)?;
        let id =
            u32::try_from(self.nodes.len() + 1).map_err(|_| "arithmetic DAG vertex ID overflow")?;
        self.nodes.push(ArithmeticNode { id, kind, operands });
        Ok(id)
    }

    fn field_add(&mut self, left: FieldValue, right: FieldValue) -> Result<FieldValue, String> {
        self.arithmetic.field_additions += 1;
        let id = self.push_node(ArithmeticNodeKind::FieldAdd, vec![left.0, right.0])?;
        Ok(FieldValue(ArithmeticOperand::Node(id)))
    }

    fn field_negate(&mut self, value: FieldValue) -> Result<FieldValue, String> {
        self.arithmetic.field_negations += 1;
        let id = self.push_node(ArithmeticNodeKind::FieldNegate, vec![value.0])?;
        Ok(FieldValue(ArithmeticOperand::Node(id)))
    }

    fn field_subtract(
        &mut self,
        left: FieldValue,
        right: FieldValue,
    ) -> Result<FieldValue, String> {
        let negative = self.field_negate(right)?;
        self.field_add(left, negative)
    }

    fn field_double(&mut self, value: FieldValue) -> Result<FieldValue, String> {
        self.field_add(value, value)
    }

    fn field_multiply(
        &mut self,
        left: FieldValue,
        right: FieldValue,
    ) -> Result<FieldValue, String> {
        self.arithmetic.field_multiplications += 1;
        let product = self.push_node(ArithmeticNodeKind::FieldMultiply, vec![left.0, right.0])?;
        let chunks = mersenne_product_chunks(self.field_bits)?;
        let mut reduced = self.field_constant(0);
        for index in 0..chunks {
            let chunk = FieldValue(ArithmeticOperand::ProductChunk {
                product,
                index: u32::try_from(index).map_err(|_| "product chunk index exceeds u32")?,
            });
            reduced = self.field_add(reduced, chunk)?;
        }
        Ok(reduced)
    }

    fn field_square(&mut self, value: FieldValue) -> Result<FieldValue, String> {
        self.field_multiply(value, value)
    }

    fn field_zero(&mut self, value: FieldValue) -> Result<BitValue, String> {
        self.arithmetic.field_zero_tests += 1;
        let id = self.push_node(ArithmeticNodeKind::FieldZeroTest, vec![value.0])?;
        Ok(BitValue(ArithmeticOperand::Node(id)))
    }

    fn word_mux(
        &mut self,
        select: BitValue,
        when_true: FieldValue,
        when_false: FieldValue,
    ) -> Result<FieldValue, String> {
        self.arithmetic.word_muxes += 1;
        let id = self.push_node(
            ArithmeticNodeKind::WordMux,
            vec![select.0, when_true.0, when_false.0],
        )?;
        Ok(FieldValue(ArithmeticOperand::Node(id)))
    }

    fn mux_point(
        &mut self,
        select: BitValue,
        when_true: PointValue,
        when_false: PointValue,
    ) -> Result<PointValue, String> {
        Ok(PointValue {
            x: self.word_mux(select, when_true.x, when_false.x)?,
            y: self.word_mux(select, when_true.y, when_false.y)?,
            z: self.word_mux(select, when_true.z, when_false.z)?,
        })
    }

    fn field_equality(&mut self, left: FieldValue, right: FieldValue) -> Result<BitValue, String> {
        let id = self.push_node(ArithmeticNodeKind::FieldEquality, vec![left.0, right.0])?;
        Ok(BitValue(ArithmeticOperand::Node(id)))
    }

    fn assert_true(&mut self, value: BitValue) -> Result<(), String> {
        self.push_node(ArithmeticNodeKind::AssertTrue, vec![value.0])?;
        Ok(())
    }

    fn assert_selector_range(&mut self, selector: &[BitValue]) -> Result<(), String> {
        self.push_node(
            ArithmeticNodeKind::SelectorRangeAssertion,
            selector.iter().map(|value| value.0).collect(),
        )?;
        Ok(())
    }

    fn select_constant_word(
        &mut self,
        selector: &[BitValue],
        constants: &[u64],
    ) -> Result<FieldValue, String> {
        let leaf_count = 1usize
            .checked_shl(u32::try_from(selector.len()).map_err(|_| "selector width exceeds u32")?)
            .ok_or("selector width overflow")?;
        if constants.is_empty() || constants.len() > leaf_count {
            return Err("selector constant-table shape mismatch".into());
        }
        let first = constants[0];
        let mut level = (0..leaf_count)
            .map(|index| self.field_constant(*constants.get(index).unwrap_or(&first)))
            .collect::<Vec<_>>();
        for &select in selector {
            let mut next = Vec::with_capacity(level.len() / 2);
            let (pairs, remainder) = level.as_chunks::<2>();
            debug_assert!(remainder.is_empty());
            for pair in pairs {
                next.push(self.word_mux(select, pair[1], pair[0])?);
            }
            level = next;
        }
        level.pop().ok_or_else(|| "empty selector mux tree".into())
    }
}

fn mersenne_product_chunks(field_bits: usize) -> Result<usize, String> {
    let product_bits = field_bits
        .checked_mul(2)
        .and_then(|bits| bits.checked_add(3))
        .ok_or("Mersenne product width overflow")?;
    Ok(product_bits.div_ceil(field_bits))
}

fn validate_operand_types(
    kind: ArithmeticNodeKind,
    operands: &[ArithmeticOperand],
    prior_nodes: &[ArithmeticNode],
) -> Result<(), String> {
    let operand_type = |operand: ArithmeticOperand| -> Result<ValueType, String> {
        match operand {
            ArithmeticOperand::FieldConstant(_) => Ok(ValueType::Field),
            ArithmeticOperand::Node(id) => {
                if id == 0 || id as usize > prior_nodes.len() {
                    return Err("arithmetic DAG operand is not a prior vertex".into());
                }
                Ok(prior_nodes[id as usize - 1].kind.output_type())
            }
            ArithmeticOperand::NegatedBitNode(id) => {
                if id == 0 || id as usize > prior_nodes.len() {
                    return Err("arithmetic DAG operand is not a prior vertex".into());
                }
                if prior_nodes[id as usize - 1].kind.output_type() != ValueType::Bit {
                    return Err("arithmetic DAG negates a non-bit vertex".into());
                }
                Ok(ValueType::Bit)
            }
            ArithmeticOperand::ProductChunk { product, .. } => {
                if product == 0 || product as usize > prior_nodes.len() {
                    return Err("arithmetic DAG product chunk has no prior product".into());
                }
                if prior_nodes[product as usize - 1].kind != ArithmeticNodeKind::FieldMultiply {
                    return Err("arithmetic DAG product chunk references a non-product".into());
                }
                Ok(ValueType::Field)
            }
        }
    };
    let actual = operands
        .iter()
        .copied()
        .map(operand_type)
        .collect::<Result<Vec<_>, _>>()?;
    let valid = match kind {
        ArithmeticNodeKind::SemanticBit => actual.is_empty(),
        ArithmeticNodeKind::FieldAdd
        | ArithmeticNodeKind::FieldMultiply
        | ArithmeticNodeKind::FieldEquality => actual == [ValueType::Field, ValueType::Field],
        ArithmeticNodeKind::FieldNegate | ArithmeticNodeKind::FieldZeroTest => {
            actual == [ValueType::Field]
        }
        ArithmeticNodeKind::WordMux => {
            actual == [ValueType::Bit, ValueType::Field, ValueType::Field]
        }
        ArithmeticNodeKind::AssertTrue => actual == [ValueType::Bit],
        ArithmeticNodeKind::SelectorRangeAssertion => {
            !actual.is_empty() && actual.iter().all(|&value| value == ValueType::Bit)
        }
    };
    if !valid {
        return Err(format!(
            "arithmetic DAG {kind:?} has malformed operand types {actual:?}"
        ));
    }
    Ok(())
}

fn selector_width(base_size: usize) -> Result<usize, String> {
    if base_size == 0 {
        return Err("arithmetic DAG requires nonempty selector domains".into());
    }
    Ok(usize::max(
        1,
        usize::BITS as usize - (base_size - 1).leading_zeros() as usize,
    ))
}

fn build_selected_points(
    builder: &mut ArithmeticDagBuilder,
    relation: &RelationSpec,
) -> Result<Vec<PointValue>, String> {
    let width = selector_width(relation.base_size())?;
    let mut selectors = Vec::with_capacity(8);
    let mut signs = Vec::with_capacity(8);
    for _ in 0..8 {
        selectors.push(
            (0..width)
                .map(|_| builder.semantic_bit())
                .collect::<Result<Vec<_>, _>>()?,
        );
        signs.push(builder.semantic_bit()?);
    }
    if !relation.base_size().is_power_of_two() {
        for selector in &selectors {
            builder.assert_selector_range(selector)?;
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
        let x = builder.select_constant_word(&selectors[slot], &xs)?;
        let positive_y = builder.select_constant_word(&selectors[slot], &ys)?;
        let negative_y = builder.field_negate(positive_y)?;
        let y = builder.word_mux(signs[slot], negative_y, positive_y)?;
        selected.push(PointValue {
            x,
            y,
            z: builder.field_constant(1),
        });
    }
    Ok(selected)
}

struct TraceFieldBackend<'a> {
    builder: &'a mut ArithmeticDagBuilder,
}

impl ProgramBackend for TraceFieldBackend<'_> {
    type Value = FieldValue;

    fn constant(&mut self, value: u64) -> Result<Self::Value, String> {
        Ok(self.builder.field_constant(value))
    }

    fn add(&mut self, left: &FieldValue, right: &FieldValue) -> Result<FieldValue, String> {
        self.builder.field_add(*left, *right)
    }

    fn subtract(&mut self, left: &FieldValue, right: &FieldValue) -> Result<FieldValue, String> {
        self.builder.field_subtract(*left, *right)
    }

    fn multiply(&mut self, left: &FieldValue, right: &FieldValue) -> Result<FieldValue, String> {
        self.builder.field_multiply(*left, *right)
    }
}

fn evaluate_rcb_formula(
    builder: &mut ArithmeticDagBuilder,
    formula: &Program,
    relation: &RelationSpec,
    left: PointValue,
    right: PointValue,
) -> Result<PointValue, String> {
    let mut values = BTreeMap::from([
        ("X1".into(), left.x),
        ("Y1".into(), left.y),
        ("Z1".into(), left.z),
        ("X2".into(), right.x),
        ("Y2".into(), right.y),
        ("Z2".into(), right.z),
        ("a".into(), builder.field_constant(relation.curve.a)),
        (
            "b3".into(),
            builder.field_constant(
                (3 * u128::from(relation.curve.b) % u128::from(relation.curve.p)) as u64,
            ),
        ),
    ]);
    let mut backend = TraceFieldBackend { builder };
    values = formula.evaluate(&mut backend, values)?;
    let output = |name: &str| {
        values
            .get(name)
            .copied()
            .ok_or_else(|| format!("EFD program did not assign {name}"))
    };
    Ok(PointValue {
        x: output("X3")?,
        y: output("Y3")?,
        z: output("Z3")?,
    })
}

fn evaluate_rcb_tree(
    builder: &mut ArithmeticDagBuilder,
    tree: &Tree,
    leaves: &[PointValue; 8],
    relation: &RelationSpec,
    formulae: &PinnedFormulae,
) -> Result<(PointValue, bool), String> {
    match tree {
        Tree::Leaf(slot) => leaves
            .get(*slot as usize)
            .copied()
            .map(|point| (point, true))
            .ok_or_else(|| format!("topology leaf {slot} is outside 0..8")),
        Tree::Node(left_tree, right_tree) => {
            let (left, left_is_leaf) =
                evaluate_rcb_tree(builder, left_tree, leaves, relation, formulae)?;
            let (right, right_is_leaf) =
                evaluate_rcb_tree(builder, right_tree, leaves, relation, formulae)?;
            let result = match (left_is_leaf, right_is_leaf) {
                (true, true) | (false, true) => {
                    builder.arithmetic.mixed_curve_additions += 1;
                    evaluate_rcb_formula(builder, &formulae.mixed, relation, left, right)?
                }
                (true, false) => {
                    builder.arithmetic.mixed_curve_additions += 1;
                    evaluate_rcb_formula(builder, &formulae.mixed, relation, right, left)?
                }
                (false, false) => {
                    builder.arithmetic.full_curve_additions += 1;
                    evaluate_rcb_formula(builder, &formulae.full, relation, left, right)?
                }
            };
            Ok((result, false))
        }
    }
}

fn jacobian_double(
    builder: &mut ArithmeticDagBuilder,
    point: PointValue,
    curve_a: u64,
) -> Result<PointValue, String> {
    builder.arithmetic.jacobian_doublings += 1;
    let xx = builder.field_square(point.x)?;
    let yy = builder.field_square(point.y)?;
    let yyyy = builder.field_square(yy)?;
    let zz = builder.field_square(point.z)?;

    let x_plus_yy = builder.field_add(point.x, yy)?;
    let x_plus_yy_sq = builder.field_square(x_plus_yy)?;
    let s0 = builder.field_subtract(x_plus_yy_sq, xx)?;
    let s1 = builder.field_subtract(s0, yyyy)?;
    let s = builder.field_double(s1)?;

    let two_xx = builder.field_double(xx)?;
    let three_xx = builder.field_add(two_xx, xx)?;
    let zzzz = builder.field_square(zz)?;
    let a_zzzz = builder.field_multiply(builder.field_constant(curve_a), zzzz)?;
    let m = builder.field_add(three_xx, a_zzzz)?;
    let m_sq = builder.field_square(m)?;
    let two_s = builder.field_double(s)?;
    let x3 = builder.field_subtract(m_sq, two_s)?;

    let s_minus_x3 = builder.field_subtract(s, x3)?;
    let m_times = builder.field_multiply(m, s_minus_x3)?;
    let two_yyyy = builder.field_double(yyyy)?;
    let four_yyyy = builder.field_double(two_yyyy)?;
    let eight_yyyy = builder.field_double(four_yyyy)?;
    let y3 = builder.field_subtract(m_times, eight_yyyy)?;

    let y_plus_z = builder.field_add(point.y, point.z)?;
    let y_plus_z_sq = builder.field_square(y_plus_z)?;
    let z0 = builder.field_subtract(y_plus_z_sq, yy)?;
    let z3 = builder.field_subtract(z0, zz)?;
    Ok(PointValue {
        x: x3,
        y: y3,
        z: z3,
    })
}

fn jacobian_mixed_add(
    builder: &mut ArithmeticDagBuilder,
    point: PointValue,
    affine: PointValue,
    curve_a: u64,
) -> Result<PointValue, String> {
    builder.arithmetic.mixed_curve_additions += 1;
    let z1z1 = builder.field_square(point.z)?;
    let u2 = builder.field_multiply(affine.x, z1z1)?;
    let z1_cubed = builder.field_multiply(point.z, z1z1)?;
    let s2 = builder.field_multiply(affine.y, z1_cubed)?;
    let h = builder.field_subtract(u2, point.x)?;
    let delta = builder.field_subtract(s2, point.y)?;

    let hh = builder.field_square(h)?;
    let two_hh = builder.field_double(hh)?;
    let i = builder.field_double(two_hh)?;
    let j = builder.field_multiply(h, i)?;
    let r = builder.field_double(delta)?;
    let v = builder.field_multiply(point.x, i)?;
    let r_sq = builder.field_square(r)?;
    let r_sq_minus_j = builder.field_subtract(r_sq, j)?;
    let two_v = builder.field_double(v)?;
    let generic_x = builder.field_subtract(r_sq_minus_j, two_v)?;
    let v_minus_x = builder.field_subtract(v, generic_x)?;
    let r_times = builder.field_multiply(r, v_minus_x)?;
    let y1j = builder.field_multiply(point.y, j)?;
    let two_y1j = builder.field_double(y1j)?;
    let generic_y = builder.field_subtract(r_times, two_y1j)?;
    let z_plus_h = builder.field_add(point.z, h)?;
    let z_plus_h_sq = builder.field_square(z_plus_h)?;
    let z_minus_z1z1 = builder.field_subtract(z_plus_h_sq, z1z1)?;
    let generic_z = builder.field_subtract(z_minus_z1z1, hh)?;
    let generic = PointValue {
        x: generic_x,
        y: generic_y,
        z: generic_z,
    };

    let doubled = jacobian_double(builder, point, curve_a)?;
    let infinity = PointValue {
        x: builder.field_constant(0),
        y: builder.field_constant(1),
        z: builder.field_constant(0),
    };
    let point_infinity = builder.field_zero(point.z)?;
    let h_zero = builder.field_zero(h)?;
    let delta_zero = builder.field_zero(delta)?;
    let y_zero = builder.field_zero(point.y)?;
    let same_or_tangent = builder.mux_point(y_zero, infinity, doubled)?;
    let exceptional = builder.mux_point(delta_zero, same_or_tangent, infinity)?;
    let non_infinity = builder.mux_point(h_zero, exceptional, generic)?;
    builder.mux_point(point_infinity, affine, non_infinity)
}

impl ArithmeticDag {
    pub fn complete_rcb(
        candidate_id: impl Into<String>,
        relation: &RelationSpec,
        tree: &Tree,
    ) -> Result<Self, String> {
        relation.validate().map_err(|error| error.to_string())?;
        if tree.leaves() != (0..8).collect::<Vec<_>>() {
            return Err("candidate topology must contain leaves 0 through 7 exactly once".into());
        }
        let field_bits = relation
            .curve
            .p
            .checked_add(1)
            .ok_or("field modulus overflow")?
            .trailing_zeros() as usize;
        let mut builder = ArithmeticDagBuilder::new(field_bits, relation.curve.p)?;
        let selected = build_selected_points(&mut builder, relation)?;
        let leaves: [PointValue; 8] = selected
            .try_into()
            .map_err(|_| "internal selected-leaf count is not eight")?;
        let formulae = PinnedFormulae::load()?;
        let (sum, root_is_leaf) =
            evaluate_rcb_tree(&mut builder, tree, &leaves, relation, &formulae)?;
        if root_is_leaf {
            return Err("eight-leaf topology unexpectedly reduced to one leaf".into());
        }
        let z_zero = builder.field_zero(sum.z)?;
        builder.assert_true(z_zero.not())?;
        let target_x_z =
            builder.field_multiply(builder.field_constant(relation.target.x), sum.z)?;
        let target_y_z =
            builder.field_multiply(builder.field_constant(relation.target.y), sum.z)?;
        let x_equal = builder.field_equality(sum.x, target_x_z)?;
        let y_equal = builder.field_equality(sum.y, target_y_z)?;
        builder.assert_true(x_equal)?;
        builder.assert_true(y_equal)?;
        let dag = Self {
            candidate_id: candidate_id.into(),
            case_id: relation.case_id.clone(),
            field_bits,
            nodes: builder.nodes,
            arithmetic: builder.arithmetic,
        };
        dag.validate()?;
        Ok(dag)
    }

    pub fn historical_jacobian(relation: &RelationSpec) -> Result<Self, String> {
        relation.validate().map_err(|error| error.to_string())?;
        let field_bits = relation
            .curve
            .p
            .checked_add(1)
            .ok_or("field modulus overflow")?
            .trailing_zeros() as usize;
        let mut builder = ArithmeticDagBuilder::new(field_bits, relation.curve.p)?;
        let selected = build_selected_points(&mut builder, relation)?;
        let mut sum = selected[0];
        for &point in &selected[1..] {
            sum = jacobian_mixed_add(&mut builder, sum, point, relation.curve.a)?;
        }
        let z_zero = builder.field_zero(sum.z)?;
        builder.assert_true(z_zero.not())?;
        let z2 = builder.field_square(sum.z)?;
        let z3 = builder.field_multiply(z2, sum.z)?;
        let target_x_z2 = builder.field_multiply(builder.field_constant(relation.target.x), z2)?;
        let target_y_z3 = builder.field_multiply(builder.field_constant(relation.target.y), z3)?;
        let x_equal = builder.field_equality(sum.x, target_x_z2)?;
        let y_equal = builder.field_equality(sum.y, target_y_z3)?;
        builder.assert_true(x_equal)?;
        builder.assert_true(y_equal)?;
        let dag = Self {
            candidate_id: "JAC-SEQ-V1".into(),
            case_id: relation.case_id.clone(),
            field_bits,
            nodes: builder.nodes,
            arithmetic: builder.arithmetic,
        };
        dag.validate()?;
        Ok(dag)
    }

    pub fn arithmetic(&self) -> &ArithmeticDagOperationCounts {
        &self.arithmetic
    }

    pub fn matches_rcb_counts(&self, counts: &RcbArithmeticCounts) -> bool {
        self.arithmetic.field_additions == counts.field_additions
            && self.arithmetic.field_negations == counts.field_negations
            && self.arithmetic.field_multiplications == counts.field_multiplications
            && self.arithmetic.field_zero_tests == counts.field_zero_tests
            && self.arithmetic.word_muxes == counts.word_muxes
            && self.arithmetic.mixed_curve_additions == counts.mixed_rcb_additions
            && self.arithmetic.full_curve_additions == counts.full_rcb_additions
            && self.arithmetic.jacobian_doublings == 0
    }

    pub fn matches_historical_counts(
        &self,
        counts: &prime31_selector_sat::circuit::ArithmeticCounts,
    ) -> bool {
        self.arithmetic.field_additions == counts.field_additions
            && self.arithmetic.field_negations == counts.field_negations
            && self.arithmetic.field_multiplications == counts.field_multiplications
            && self.arithmetic.field_zero_tests == counts.field_zero_tests
            && self.arithmetic.word_muxes == counts.word_muxes
            && self.arithmetic.mixed_curve_additions == counts.mixed_ec_additions
            && self.arithmetic.jacobian_doublings == counts.jacobian_doublings
            && self.arithmetic.full_curve_additions == 0
    }

    pub fn statistics(&self) -> ArithmeticDagStatistics {
        let edges = self.dependency_edges();
        let mut in_degrees = vec![0usize; self.nodes.len() + 1];
        let mut out_degrees = vec![0usize; self.nodes.len() + 1];
        let mut undirected = vec![HashSet::new(); self.nodes.len() + 1];
        for &(source, target) in &edges {
            in_degrees[target as usize] += 1;
            out_degrees[source as usize] += 1;
            undirected[source as usize].insert(target);
            undirected[target as usize].insert(source);
        }
        let semantic_bit_vertices = self
            .nodes
            .iter()
            .filter(|node| node.kind == ArithmeticNodeKind::SemanticBit)
            .count();
        let field_equalities = self
            .nodes
            .iter()
            .filter(|node| node.kind == ArithmeticNodeKind::FieldEquality)
            .count();
        let assertions = self
            .nodes
            .iter()
            .filter(|node| node.kind == ArithmeticNodeKind::AssertTrue)
            .count();
        let selector_range_assertions = self
            .nodes
            .iter()
            .filter(|node| node.kind == ArithmeticNodeKind::SelectorRangeAssertion)
            .count();
        let constants = self
            .nodes
            .iter()
            .flat_map(|node| node.operands.iter())
            .filter_map(|operand| match operand {
                ArithmeticOperand::FieldConstant(value) => Some(*value),
                ArithmeticOperand::Node(_)
                | ArithmeticOperand::NegatedBitNode(_)
                | ArithmeticOperand::ProductChunk { .. } => None,
            })
            .collect::<Vec<_>>();
        ArithmeticDagStatistics {
            schema: ARITHMETIC_DAG_SCHEMA.into(),
            candidate_id: self.candidate_id.clone(),
            case_id: self.case_id.clone(),
            field_bits: self.field_bits,
            vertices: self.nodes.len(),
            semantic_bit_vertices,
            operation_vertices: self.nodes.len() - semantic_bit_vertices,
            ordinary_dependency_edges: edges.len(),
            maximum_in_degree: in_degrees.into_iter().max().unwrap_or(0),
            maximum_out_degree: out_degrees.into_iter().max().unwrap_or(0),
            maximum_undirected_degree: undirected.iter().map(HashSet::len).max().unwrap_or(0),
            field_equalities,
            assertions,
            selector_range_assertions,
            constant_operand_occurrences: constants.len(),
            distinct_field_constants: constants.into_iter().collect::<BTreeSet<_>>().len(),
            precision_growth_bits: 0,
            arithmetic: self.arithmetic.clone(),
            graph_sha256: self.sha256(),
        }
    }

    pub fn structural_measurement(&self) -> Result<ArithmeticDagStructuralMeasurement, String> {
        let primal = PrimalGraph::from_ordinary_edges(self.nodes.len(), &self.dependency_edges())?;
        let minor_min_width_lower_bound = primal.minor_min_width_lower_bound();
        let orders = vec![
            primal.reverse_topological_order()?,
            primal.minimum_degree_order()?,
            primal.minimum_fill_order()?,
            primal.mcs_m_order()?,
        ];
        if orders
            .iter()
            .any(|order| order.induced_width_upper_bound < minor_min_width_lower_bound)
        {
            return Err("arithmetic DAG upper width is below its MMW lower bound".into());
        }
        Ok(ArithmeticDagStructuralMeasurement {
            graph: self.statistics(),
            minor_min_width_lower_bound,
            orders: orders
                .into_iter()
                .map(|order| ArithmeticDagOrderSummary {
                    heuristic: order.heuristic,
                    vertices: order.order.len(),
                    induced_width_upper_bound: order.induced_width_upper_bound,
                    maximum_live_boundary_vertices: order.maximum_live_boundary_bits,
                    maximum_gf2_prefix_cut_rank: order.maximum_gf2_prefix_cut_rank,
                    order_sha256: order.order_sha256,
                })
                .collect(),
        })
    }

    pub(crate) fn dependency_edges(&self) -> Vec<(u32, u32)> {
        let mut edges = BTreeSet::new();
        for node in &self.nodes {
            for operand in &node.operands {
                if let ArithmeticOperand::Node(source) | ArithmeticOperand::NegatedBitNode(source) =
                    operand
                {
                    edges.insert((*source, node.id));
                } else if let ArithmeticOperand::ProductChunk { product, .. } = operand {
                    edges.insert((*product, node.id));
                }
            }
        }
        edges.into_iter().collect()
    }

    fn validate(&self) -> Result<(), String> {
        let expected_chunk_count = mersenne_product_chunks(self.field_bits)?;
        let expected_chunks = (0..u32::try_from(expected_chunk_count)
            .map_err(|_| "product chunk count exceeds u32")?)
            .collect::<Vec<_>>();
        let mut chunk_uses = vec![Vec::new(); self.nodes.len() + 1];
        for (index, node) in self.nodes.iter().enumerate() {
            if node.id as usize != index + 1 {
                return Err("arithmetic DAG vertex IDs are not canonical".into());
            }
            validate_operand_types(node.kind, &node.operands, &self.nodes[..index])?;
            for operand in &node.operands {
                if let ArithmeticOperand::ProductChunk {
                    product,
                    index: chunk,
                } = operand
                {
                    chunk_uses[*product as usize].push(*chunk);
                }
            }
        }
        for node in &self.nodes {
            if node.kind == ArithmeticNodeKind::FieldMultiply {
                let mut actual = chunk_uses[node.id as usize].clone();
                actual.sort_unstable();
                if actual != expected_chunks {
                    return Err(format!(
                        "arithmetic DAG product {} has chunk uses {actual:?}; expected {expected_chunks:?}",
                        node.id
                    ));
                }
            }
        }
        let derived = self.nodes.iter().fold(
            ArithmeticDagOperationCounts::default(),
            |mut counts, node| {
                match node.kind {
                    ArithmeticNodeKind::FieldAdd => counts.field_additions += 1,
                    ArithmeticNodeKind::FieldNegate => counts.field_negations += 1,
                    ArithmeticNodeKind::FieldMultiply => counts.field_multiplications += 1,
                    ArithmeticNodeKind::FieldZeroTest => counts.field_zero_tests += 1,
                    ArithmeticNodeKind::WordMux => counts.word_muxes += 1,
                    ArithmeticNodeKind::SemanticBit
                    | ArithmeticNodeKind::FieldEquality
                    | ArithmeticNodeKind::AssertTrue
                    | ArithmeticNodeKind::SelectorRangeAssertion => {}
                }
                counts
            },
        );
        if derived.field_additions != self.arithmetic.field_additions
            || derived.field_negations != self.arithmetic.field_negations
            || derived.field_multiplications != self.arithmetic.field_multiplications
            || derived.field_zero_tests != self.arithmetic.field_zero_tests
            || derived.word_muxes != self.arithmetic.word_muxes
        {
            return Err("arithmetic DAG node counts differ from its operation ledger".into());
        }
        Ok(())
    }

    fn sha256(&self) -> String {
        let mut hash = Sha256::new();
        for field in [ARITHMETIC_DAG_SCHEMA, &self.candidate_id, &self.case_id] {
            hash.update(field.as_bytes());
            hash.update([0]);
        }
        hash.update((self.field_bits as u64).to_be_bytes());
        hash.update((self.nodes.len() as u64).to_be_bytes());
        for node in &self.nodes {
            hash.update(node.id.to_be_bytes());
            hash.update([node.kind.tag()]);
            hash.update((node.operands.len() as u64).to_be_bytes());
            for operand in &node.operands {
                match operand {
                    ArithmeticOperand::Node(id) => {
                        hash.update([0]);
                        hash.update(id.to_be_bytes());
                    }
                    ArithmeticOperand::NegatedBitNode(id) => {
                        hash.update([1]);
                        hash.update(id.to_be_bytes());
                    }
                    ArithmeticOperand::ProductChunk { product, index } => {
                        hash.update([2]);
                        hash.update(product.to_be_bytes());
                        hash.update(index.to_be_bytes());
                    }
                    ArithmeticOperand::FieldConstant(value) => {
                        hash.update([3]);
                        hash.update(value.to_be_bytes());
                    }
                }
            }
        }
        format!("{:x}", hash.finalize())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::boolean::RcbBooleanEncoding;
    use crate::fixtures::structural_fixture_relation;
    use crate::topology::ordered_eight_leaf_trees;
    use prime31_selector_sat::BooleanEncoding;

    #[test]
    fn typed_arithmetic_dags_match_both_boolean_operation_ledgers() {
        let relation = structural_fixture_relation(5).unwrap();
        let trees = ordered_eight_leaf_trees();
        for topology_index in [148usize, 428] {
            let candidate_id = format!("RCB-TREE-{topology_index:03}");
            let encoding = RcbBooleanEncoding::from_relation(
                candidate_id.clone(),
                &relation,
                &trees[topology_index],
            )
            .unwrap();
            let dag = ArithmeticDag::complete_rcb(candidate_id, &relation, &trees[topology_index])
                .unwrap();
            assert!(dag.matches_rcb_counts(&encoding.statistics().arithmetic));
            assert_eq!(dag.statistics(), dag.statistics());
            assert_eq!(dag.statistics().semantic_bit_vertices, 24);
            assert_eq!(dag.statistics().precision_growth_bits, 0);
        }

        let historical = BooleanEncoding::from_relation(&relation).unwrap();
        let dag = ArithmeticDag::historical_jacobian(&relation).unwrap();
        assert!(dag.matches_historical_counts(&historical.statistics().arithmetic));
        assert_eq!(dag.statistics().semantic_bit_vertices, 24);
        assert_eq!(dag.statistics().precision_growth_bits, 0);
    }

    #[test]
    fn typed_operands_reject_forward_references_and_wrong_domains() {
        let mut nodes = Vec::new();
        assert!(validate_operand_types(
            ArithmeticNodeKind::FieldNegate,
            &[ArithmeticOperand::Node(1)],
            &nodes,
        )
        .is_err());
        nodes.push(ArithmeticNode {
            id: 1,
            kind: ArithmeticNodeKind::SemanticBit,
            operands: Vec::new(),
        });
        assert!(validate_operand_types(
            ArithmeticNodeKind::FieldNegate,
            &[ArithmeticOperand::Node(1)],
            &nodes,
        )
        .is_err());
        assert!(validate_operand_types(
            ArithmeticNodeKind::FieldAdd,
            &[
                ArithmeticOperand::FieldConstant(0),
                ArithmeticOperand::ProductChunk {
                    product: 1,
                    index: 0,
                },
            ],
            &nodes,
        )
        .is_err());
        assert!(validate_operand_types(
            ArithmeticNodeKind::AssertTrue,
            &[ArithmeticOperand::NegatedBitNode(1)],
            &nodes,
        )
        .is_ok());
    }
}
