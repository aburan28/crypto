//! Deterministic SAT synthesis and independent replay for the frozen BTMS1
//! bounded-treewidth integer-multiplier experiment.

use hashed_ecdl_tensor::canonical::{CanonicalNetwork, ExportPolicy, IrProvenance};
use hashed_ecdl_tensor::encoding::Encoder;
use hashed_ecdl_tensor::treewidth::{
    eliminate_best_of, mmd_plus_lower_bound, width_of_order, Heuristic, PrimalGraph,
};
use hashed_ecdl_tensor::{Limits, Meter};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::Instant;

const CANDIDATE_SCHEMA: &str = "isogeny-labs/btms1-candidate/v1";
const FORMULA_SCHEMA: &str = "isogeny-labs/btms1-formula/v1";
const PROOF_CONTROL_SCHEMA: &str = "isogeny-labs/btms1-proof-control/v3";
const STRICT_SCHEMA: &str = "isogeny-labs/btms1-strict-report/v1";
const MAX_OPERAND_BITS: usize = 8;

type AppResult<T> = Result<T, Box<dyn std::error::Error>>;

#[derive(Clone, Copy, Debug, Deserialize, Eq, Ord, PartialEq, PartialOrd, Serialize)]
#[serde(rename_all = "SCREAMING_SNAKE_CASE")]
enum GateOp {
    Const0,
    Const1,
    Not1,
    And2,
    Or2,
    Xor2,
    Xor3,
    Maj3,
}

impl GateOp {
    const ALL: [Self; 8] = [
        Self::Const0,
        Self::Const1,
        Self::Not1,
        Self::And2,
        Self::Or2,
        Self::Xor2,
        Self::Xor3,
        Self::Maj3,
    ];

    fn arity(self) -> usize {
        match self {
            Self::Const0 | Self::Const1 => 0,
            Self::Not1 => 1,
            Self::And2 | Self::Or2 | Self::Xor2 => 2,
            Self::Xor3 | Self::Maj3 => 3,
        }
    }

    fn is_constant(self) -> bool {
        matches!(self, Self::Const0 | Self::Const1)
    }

    fn is_commutative(self) -> bool {
        !matches!(self, Self::Const0 | Self::Const1 | Self::Not1)
    }

    fn evaluate(self, inputs: &[bool]) -> bool {
        debug_assert_eq!(inputs.len(), self.arity());
        match self {
            Self::Const0 => false,
            Self::Const1 => true,
            Self::Not1 => !inputs[0],
            Self::And2 => inputs[0] & inputs[1],
            Self::Or2 => inputs[0] | inputs[1],
            Self::Xor2 => inputs[0] ^ inputs[1],
            Self::Xor3 => inputs[0] ^ inputs[1] ^ inputs[2],
            Self::Maj3 => {
                usize::from(inputs[0]) + usize::from(inputs[1]) + usize::from(inputs[2]) >= 2
            }
        }
    }

    fn truth_table(self) -> u16 {
        let mut table = 0u16;
        for assignment in 0..(1usize << self.arity()) {
            let inputs = (0..self.arity())
                .map(|bit| assignment & (1usize << bit) != 0)
                .collect::<Vec<_>>();
            if self.evaluate(&inputs) {
                table |= 1u16 << assignment;
            }
        }
        table
    }

    fn name(self) -> &'static str {
        match self {
            Self::Const0 => "CONST0",
            Self::Const1 => "CONST1",
            Self::Not1 => "NOT1",
            Self::And2 => "AND2",
            Self::Or2 => "OR2",
            Self::Xor2 => "XOR2",
            Self::Xor3 => "XOR3",
            Self::Maj3 => "MAJ3",
        }
    }
}

#[derive(Clone, Debug, Deserialize, Eq, Ord, PartialEq, PartialOrd, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
enum Source {
    False,
    True,
    Input { index: usize },
    Gate { slot: usize },
}

impl Source {
    fn signal_id(&self, operand_bits: usize) -> usize {
        match self {
            Self::False => 0,
            Self::True => 1,
            Self::Input { index } => 2 + index,
            Self::Gate { slot } => 2 + 2 * operand_bits + slot,
        }
    }

    fn from_signal_id(id: usize, operand_bits: usize) -> Self {
        let first_gate = 2 + 2 * operand_bits;
        match id {
            0 => Self::False,
            1 => Self::True,
            _ if id < first_gate => Self::Input { index: id - 2 },
            _ => Self::Gate {
                slot: id - first_gate,
            },
        }
    }
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
struct Gate {
    op: GateOp,
    inputs: Vec<Source>,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
struct Candidate {
    schema: String,
    operand_bits: usize,
    slots: Vec<Gate>,
    outputs: Vec<Source>,
    shared_order: Vec<u32>,
    constrained_assignments: Vec<u64>,
    cnf_sha256: Option<String>,
    model_literals: Vec<i32>,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
struct Counterexample {
    packed_assignment: u64,
    left: u64,
    right: u64,
    expected_product: u64,
    actual_product: u64,
}

#[derive(Clone, Debug, Serialize)]
struct StrictReport {
    schema: &'static str,
    operand_bits: usize,
    gate_slots: usize,
    live_nonconstant_gates: usize,
    shared_variables: usize,
    shared_edges: usize,
    shared_width: usize,
    shared_order: Vec<u32>,
    strict_vertices: usize,
    strict_edges: usize,
    strict_interface_edges: usize,
    strict_maximum_degree: usize,
    strict_lower_bound: usize,
    strict_width: usize,
    strict_log2_table_operations: f64,
    strict_order: Vec<u32>,
    canonical_bytes: usize,
    canonical_sha256: String,
    canonical_roundtrip: bool,
}

fn compare_strict_reports(left: &StrictReport, right: &StrictReport) -> Ordering {
    left.strict_width
        .cmp(&right.strict_width)
        .then_with(|| {
            left.strict_log2_table_operations
                .total_cmp(&right.strict_log2_table_operations)
        })
        .then_with(|| left.strict_edges.cmp(&right.strict_edges))
        .then_with(|| left.strict_maximum_degree.cmp(&right.strict_maximum_degree))
        .then_with(|| {
            left.live_nonconstant_gates
                .cmp(&right.live_nonconstant_gates)
        })
        .then_with(|| left.canonical_sha256.cmp(&right.canonical_sha256))
}

#[derive(Debug, Serialize)]
struct ProofPrefixCheck {
    lines: usize,
    bytes: usize,
    accepted: bool,
    rejected: bool,
    call: LimitedOutput,
}

#[derive(Debug, Serialize)]
struct ProofControlReport {
    schema: &'static str,
    formula_sha256: String,
    proof_sha256: String,
    proof_bytes: usize,
    proof_lines: usize,
    full_accepted: bool,
    empty_rejected: bool,
    first_accepted_line_boundary: Option<usize>,
    rejected_immediate_predecessor: Option<usize>,
    admitted: bool,
    checks: Vec<ProofPrefixCheck>,
}

fn gate_slots(operand_bits: usize) -> Result<usize, String> {
    if operand_bits == 0 || operand_bits > MAX_OPERAND_BITS {
        return Err(format!("operand bits must be in 1..={MAX_OPERAND_BITS}"));
    }
    if operand_bits == 1 {
        Ok(1)
    } else {
        3usize
            .checked_mul(operand_bits)
            .and_then(|value| value.checked_mul(operand_bits))
            .and_then(|value| value.checked_sub(2))
            .ok_or_else(|| "gate-slot count overflow".to_owned())
    }
}

fn signal_count(operand_bits: usize) -> Result<usize, String> {
    Ok(2 + 2 * operand_bits + gate_slots(operand_bits)?)
}

fn packed_operands(operand_bits: usize, assignment: u64) -> (u64, u64) {
    let mask = (1u64 << operand_bits) - 1;
    (assignment & mask, (assignment >> operand_bits) & mask)
}

fn initial_assignments(operand_bits: usize) -> Result<Vec<u64>, String> {
    gate_slots(operand_bits)?;
    let width = 2 * operand_bits;
    let all = (1u64 << width) - 1;
    let operand_mask = (1u64 << operand_bits) - 1;
    let mut alternating_low = 0u64;
    for bit in 0..operand_bits {
        if bit % 2 == 0 {
            alternating_low |= 1u64 << bit;
        }
    }
    let alternating_high = operand_mask ^ alternating_low;
    let mut assignments = vec![0, all];
    assignments.extend((0..width).map(|bit| 1u64 << bit));
    assignments.extend([
        alternating_low | (alternating_high << operand_bits),
        alternating_high | (alternating_low << operand_bits),
        alternating_low | (alternating_low << operand_bits),
        alternating_high | (alternating_high << operand_bits),
    ]);
    assignments.sort_unstable();
    assignments.dedup();
    Ok(assignments)
}

fn source_valid(source: &Source, operand_bits: usize, before_slot: usize) -> bool {
    match source {
        Source::False | Source::True => true,
        Source::Input { index } => *index < 2 * operand_bits,
        Source::Gate { slot } => *slot < before_slot,
    }
}

impl Candidate {
    fn validate(&self) -> Result<(), String> {
        if self.schema != CANDIDATE_SCHEMA {
            return Err("candidate schema".to_owned());
        }
        let expected_slots = gate_slots(self.operand_bits)?;
        if self.slots.len() != expected_slots || self.outputs.len() != 2 * self.operand_bits {
            return Err("candidate shape".to_owned());
        }
        let mut live = vec![false; self.slots.len()];
        for (slot, gate) in self.slots.iter().enumerate() {
            if gate.inputs.len() != gate.op.arity()
                || gate
                    .inputs
                    .iter()
                    .any(|source| !source_valid(source, self.operand_bits, slot))
            {
                return Err(format!("gate {slot} shape or topology"));
            }
            if gate.op.is_commutative() && gate.inputs.windows(2).any(|pair| pair[0] > pair[1]) {
                return Err(format!("gate {slot} input order"));
            }
            for source in &gate.inputs {
                if let Source::Gate { slot } = source {
                    live[*slot] = true;
                }
            }
        }
        for source in &self.outputs {
            if !source_valid(source, self.operand_bits, self.slots.len()) {
                return Err("output source".to_owned());
            }
            if let Source::Gate { slot } = source {
                live[*slot] = true;
            }
        }
        for (slot, gate) in self.slots.iter().enumerate() {
            if !gate.op.is_constant() && !live[slot] {
                return Err(format!("dead nonconstant gate {slot}"));
            }
        }
        let variables = signal_count(self.operand_bits)?;
        if self.shared_order.len() != variables
            || width_of_order(&self.shared_graph()?, &self.shared_order).is_none()
        {
            return Err("shared elimination order".to_owned());
        }
        let assignment_limit = 1u64 << (2 * self.operand_bits);
        if self
            .constrained_assignments
            .iter()
            .any(|&assignment| assignment >= assignment_limit)
        {
            return Err("constrained assignment range".to_owned());
        }
        Ok(())
    }

    fn source_value(
        &self,
        source: &Source,
        assignment: u64,
        gates: &[bool],
    ) -> Result<bool, String> {
        match source {
            Source::False => Ok(false),
            Source::True => Ok(true),
            Source::Input { index } if *index < 2 * self.operand_bits => {
                Ok(assignment & (1u64 << index) != 0)
            }
            Source::Gate { slot } if *slot < gates.len() => Ok(gates[*slot]),
            _ => Err("source outside evaluation prefix".to_owned()),
        }
    }

    fn evaluate(&self, assignment: u64) -> Result<u64, String> {
        let limit = 1u64 << (2 * self.operand_bits);
        if assignment >= limit {
            return Err("assignment range".to_owned());
        }
        let mut gates = Vec::with_capacity(self.slots.len());
        for gate in &self.slots {
            let inputs = gate
                .inputs
                .iter()
                .map(|source| self.source_value(source, assignment, &gates))
                .collect::<Result<Vec<_>, _>>()?;
            gates.push(gate.op.evaluate(&inputs));
        }
        let mut output = 0u64;
        for (bit, source) in self.outputs.iter().enumerate() {
            if self.source_value(source, assignment, &gates)? {
                output |= 1u64 << bit;
            }
        }
        Ok(output)
    }

    fn first_counterexample(&self) -> Result<Option<Counterexample>, String> {
        self.validate()?;
        let limit = 1u64 << (2 * self.operand_bits);
        for assignment in 0..limit {
            let (left, right) = packed_operands(self.operand_bits, assignment);
            let expected_product = left * right;
            let actual_product = self.evaluate(assignment)?;
            if actual_product != expected_product {
                return Ok(Some(Counterexample {
                    packed_assignment: assignment,
                    left,
                    right,
                    expected_product,
                    actual_product,
                }));
            }
        }
        Ok(None)
    }

    fn shared_graph(&self) -> Result<PrimalGraph, String> {
        let variables = signal_count(self.operand_bits)?;
        let mut scopes = (0..(2 + 2 * self.operand_bits))
            .map(|signal| vec![signal as u32])
            .collect::<Vec<_>>();
        for (slot, gate) in self.slots.iter().enumerate() {
            let mut scope = gate
                .inputs
                .iter()
                .map(|source| source.signal_id(self.operand_bits) as u32)
                .collect::<Vec<_>>();
            scope.push((2 + 2 * self.operand_bits + slot) as u32);
            scope.sort_unstable();
            scope.dedup();
            scopes.push(scope);
        }
        scopes.extend(
            self.outputs
                .iter()
                .map(|source| vec![source.signal_id(self.operand_bits) as u32]),
        );
        Ok(PrimalGraph::from_scopes(variables, &scopes))
    }

    fn lower_strict(&self, meter: &mut Meter) -> AppResult<StrictReport> {
        self.validate().map_err(app_error)?;
        if let Some(counterexample) = self.first_counterexample().map_err(app_error)? {
            return Err(app_error(format!(
                "candidate is not multiplication: assignment {} gives {} instead of {}",
                counterexample.packed_assignment,
                counterexample.actual_product,
                counterexample.expected_product
            )));
        }

        let mut encoder = Encoder::new();
        let false_word = encoder.boolean_function(&[], 0, meter)?;
        let true_word = encoder.boolean_function(&[], 1, meter)?;
        let primary = encoder.input_word(2 * self.operand_bits, meter)?;
        encoder.mark_interface(&primary, meter)?;
        let mut words = vec![false_word, true_word];
        words.extend(
            (0..primary.width()).map(|index| primary.bit(index).expect("input bit is in range")),
        );
        for gate in &self.slots {
            let inputs = gate
                .inputs
                .iter()
                .map(|source| words[source.signal_id(self.operand_bits)].clone())
                .collect::<Vec<_>>();
            let output = encoder.boolean_function(&inputs, gate.op.truth_table(), meter)?;
            words.push(output);
        }
        for source in &self.outputs {
            encoder.mark_interface(&words[source.signal_id(self.operand_bits)], meter)?;
        }
        let network = encoder.finish(meter)?;
        let pins = vec![None; network.edge_count()];
        let canonical = CanonicalNetwork::capture(
            &network,
            &pins,
            IrProvenance {
                source: format!(
                    "BTMS1 {}x{} exact multiplier",
                    self.operand_bits, self.operand_bits
                ),
                generator: "tensor-multiplier-synth".into(),
                revision: "BTMS1-20261208".into(),
            },
            ExportPolicy::RequireTagged,
            meter,
        )?;
        let canonical_bytes = canonical.to_bytes(meter)?;
        let parsed = CanonicalNetwork::from_bytes(&canonical_bytes, meter)?;
        let canonical_roundtrip = parsed.to_bytes(meter)? == canonical_bytes;
        let canonical_sha256 = hex_digest(&canonical_bytes);

        let shared = self.shared_graph().map_err(app_error)?;
        let shared_width = width_of_order(&shared, &self.shared_order)
            .ok_or_else(|| app_error("invalid shared order"))?;
        let strict = PrimalGraph::from_network(&network);
        let min_fill = eliminate_best_of(&strict, Heuristic::MinFill, 64);
        let min_degree = eliminate_best_of(&strict, Heuristic::MinDegree, 64);
        let best =
            if (min_fill.width, min_fill.log2_cost) <= (min_degree.width, min_degree.log2_cost) {
                min_fill
            } else {
                min_degree
            };
        let strict_width = width_of_order(&strict, &best.order)
            .ok_or_else(|| app_error("invalid strict order"))?;
        let strict_lower_bound = strict
            .clique_lower_bound()
            .max(mmd_plus_lower_bound(&strict));

        Ok(StrictReport {
            schema: STRICT_SCHEMA,
            operand_bits: self.operand_bits,
            gate_slots: self.slots.len(),
            live_nonconstant_gates: self
                .slots
                .iter()
                .filter(|gate| !gate.op.is_constant())
                .count(),
            shared_variables: shared.variable_count(),
            shared_edges: shared.edge_count(),
            shared_width,
            shared_order: self.shared_order.clone(),
            strict_vertices: network.vertex_count(),
            strict_edges: network.edge_count(),
            strict_interface_edges: network.interface().len(),
            strict_maximum_degree: network.maximum_degree(),
            strict_lower_bound,
            strict_width,
            strict_log2_table_operations: best.log2_cost,
            strict_order: best.order,
            canonical_bytes: canonical_bytes.len(),
            canonical_sha256,
            canonical_roundtrip,
        })
    }
}

fn sorted_inputs(mut inputs: Vec<Source>) -> Vec<Source> {
    inputs.sort();
    inputs
}

fn push_gate(slots: &mut Vec<Gate>, op: GateOp, inputs: Vec<Source>) -> Source {
    let slot = slots.len();
    slots.push(Gate {
        op,
        inputs: if op.is_commutative() {
            sorted_inputs(inputs)
        } else {
            inputs
        },
    });
    Source::Gate { slot }
}

fn registered_control(operand_bits: usize) -> Result<Candidate, String> {
    let slot_limit = gate_slots(operand_bits)?;
    let left = (0..operand_bits)
        .map(|index| Source::Input { index })
        .collect::<Vec<_>>();
    let right = (0..operand_bits)
        .map(|index| Source::Input {
            index: operand_bits + index,
        })
        .collect::<Vec<_>>();
    let mut slots = Vec::with_capacity(slot_limit);
    let mut partials = vec![vec![Source::False; operand_bits]; operand_bits];
    for row in 0..operand_bits {
        for column in 0..operand_bits {
            partials[row][column] = push_gate(
                &mut slots,
                GateOp::And2,
                vec![left[column].clone(), right[row].clone()],
            );
        }
    }
    let mut accumulated = vec![Source::False; 2 * operand_bits];
    accumulated[..operand_bits].clone_from_slice(&partials[0]);
    for row in 1..operand_bits {
        let mut carry = Source::False;
        for column in 0..operand_bits {
            let position = row + column;
            let inputs = vec![
                accumulated[position].clone(),
                partials[row][column].clone(),
                carry,
            ];
            let sum = push_gate(&mut slots, GateOp::Xor3, inputs.clone());
            carry = push_gate(&mut slots, GateOp::Maj3, inputs);
            accumulated[position] = sum;
        }
        accumulated[row + operand_bits] = carry;
    }
    while slots.len() < slot_limit {
        slots.push(Gate {
            op: GateOp::Const0,
            inputs: Vec::new(),
        });
    }
    if slots.len() != slot_limit {
        return Err("registered control exceeds BTMS1 slot cap".to_owned());
    }
    let mut candidate = Candidate {
        schema: CANDIDATE_SCHEMA.into(),
        operand_bits,
        slots,
        outputs: accumulated,
        shared_order: Vec::new(),
        constrained_assignments: initial_assignments(operand_bits)?,
        cnf_sha256: None,
        model_literals: Vec::new(),
    };
    let graph = candidate.shared_graph()?;
    candidate.shared_order = eliminate_best_of(&graph, Heuristic::MinFill, 64).order;
    candidate.validate()?;
    Ok(candidate)
}

fn app_error(message: impl Into<String>) -> Box<dyn std::error::Error> {
    Box::new(std::io::Error::new(
        std::io::ErrorKind::InvalidData,
        message.into(),
    ))
}

fn hex_bytes(bytes: &[u8]) -> String {
    let mut out = String::with_capacity(64);
    for byte in bytes {
        use std::fmt::Write;
        write!(&mut out, "{byte:02x}").expect("writing to String cannot fail");
    }
    out
}

fn hex_digest(bytes: &[u8]) -> String {
    hex_bytes(&Sha256::digest(bytes))
}

type Lit = i32;

#[derive(Clone, Debug)]
struct Cnf {
    names: Vec<String>,
    clauses: Vec<Vec<Lit>>,
}

impl Cnf {
    fn new() -> Self {
        Self {
            names: Vec::new(),
            clauses: Vec::new(),
        }
    }

    fn variable(&mut self, name: impl Into<String>) -> Lit {
        self.names.push(name.into());
        i32::try_from(self.names.len()).expect("BTMS1 variable count fits i32")
    }

    fn clause(&mut self, clause: impl Into<Vec<Lit>>) {
        let clause = clause.into();
        assert!(!clause.is_empty());
        assert!(clause.iter().all(|literal| *literal != 0));
        self.clauses.push(clause);
    }

    fn exactly_one(&mut self, literals: &[Lit]) {
        assert!(!literals.is_empty());
        self.clause(literals.to_vec());
        for left in 0..literals.len() {
            for right in left + 1..literals.len() {
                self.clause(vec![-literals[left], -literals[right]]);
            }
        }
    }

    fn at_most(&mut self, literals: &[Lit], bound: usize, label: &str) {
        if bound >= literals.len() {
            return;
        }
        if bound == 0 {
            for &literal in literals {
                self.clause(vec![-literal]);
            }
            return;
        }
        let mut counters = Vec::with_capacity(literals.len());
        for row in 0..literals.len() {
            let mut values = Vec::with_capacity(bound);
            for column in 0..bound {
                values.push(self.variable(format!("card/{label}/{row}/{column}")));
            }
            counters.push(values);
        }
        for (row, &literal) in literals.iter().enumerate() {
            self.clause(vec![-literal, counters[row][0]]);
            if row == 0 {
                continue;
            }
            for column in 0..bound {
                self.clause(vec![-counters[row - 1][column], counters[row][column]]);
            }
            for column in 1..bound {
                self.clause(vec![
                    -literal,
                    -counters[row - 1][column - 1],
                    counters[row][column],
                ]);
            }
            self.clause(vec![-literal, -counters[row - 1][bound - 1]]);
        }
    }

    fn render(&self) -> Vec<u8> {
        let mut text = String::new();
        use std::fmt::Write;
        writeln!(
            &mut text,
            "p cnf {} {}",
            self.names.len(),
            self.clauses.len()
        )
        .expect("writing to String cannot fail");
        for clause in &self.clauses {
            for literal in clause {
                write!(&mut text, "{literal} ").expect("writing to String cannot fail");
            }
            writeln!(&mut text, "0").expect("writing to String cannot fail");
        }
        text.into_bytes()
    }
}

#[derive(Clone, Debug, Serialize)]
struct FormulaManifest {
    schema: &'static str,
    operand_bits: usize,
    width_bound: usize,
    constrained_assignments: Vec<u64>,
    variables: usize,
    clauses: usize,
    cnf_sha256: String,
    variable_names: Vec<String>,
}

#[derive(Clone, Debug)]
struct EncodedFormula {
    operand_bits: usize,
    width_bound: usize,
    samples: Vec<u64>,
    cnf: Cnf,
    op: Vec<Vec<Lit>>,
    selectors: Vec<Vec<Vec<Lit>>>,
    outputs: Vec<Vec<Lit>>,
    order: Vec<Vec<Lit>>,
}

#[derive(Clone, Copy)]
enum FormulaValue {
    Constant(bool),
    Variable(Lit),
}

fn pair_variable(matrix: &[Vec<Lit>], left: usize, right: usize) -> Lit {
    assert_ne!(left, right);
    matrix[left][right]
}

fn before_literal(order: &[Vec<Lit>], left: usize, right: usize) -> Lit {
    assert_ne!(left, right);
    if left < right {
        order[left][right]
    } else {
        -order[left][right]
    }
}

fn formula_source_value(
    operand_bits: usize,
    sample: u64,
    source: usize,
    simulation: &[Lit],
) -> FormulaValue {
    let first_gate = 2 + 2 * operand_bits;
    match source {
        0 => FormulaValue::Constant(false),
        1 => FormulaValue::Constant(true),
        _ if source < first_gate => FormulaValue::Constant(sample & (1u64 << (source - 2)) != 0),
        _ => FormulaValue::Variable(simulation[source - first_gate]),
    }
}

fn imply_equal(cnf: &mut Cnf, selector: Lit, target: Lit, source: FormulaValue) {
    match source {
        FormulaValue::Constant(false) => cnf.clause(vec![-selector, -target]),
        FormulaValue::Constant(true) => cnf.clause(vec![-selector, target]),
        FormulaValue::Variable(source) => {
            cnf.clause(vec![-selector, -target, source]);
            cnf.clause(vec![-selector, target, -source]);
        }
    }
}

fn imply_expected(cnf: &mut Cnf, selector: Lit, source: FormulaValue, expected: bool) {
    match source {
        FormulaValue::Constant(value) => {
            if value != expected {
                cnf.clause(vec![-selector]);
            }
        }
        FormulaValue::Variable(value) => {
            cnf.clause(vec![-selector, if expected { value } else { -value }]);
        }
    }
}

impl EncodedFormula {
    fn build(
        operand_bits: usize,
        width_bound: usize,
        mut samples: Vec<u64>,
    ) -> Result<Self, String> {
        let slots = gate_slots(operand_bits)?;
        let variables = signal_count(operand_bits)?;
        if width_bound >= variables {
            return Err("width bound must be below signal count".to_owned());
        }
        let assignment_limit = 1u64 << (2 * operand_bits);
        samples.sort_unstable();
        samples.dedup();
        if samples.is_empty() || samples.iter().any(|&sample| sample >= assignment_limit) {
            return Err("formula sample set".to_owned());
        }

        let first_gate = 2 + 2 * operand_bits;
        let mut cnf = Cnf::new();
        let mut op = Vec::with_capacity(slots);
        let mut selectors = Vec::with_capacity(slots);
        for slot in 0..slots {
            let operations = GateOp::ALL
                .iter()
                .map(|operation| cnf.variable(format!("slot/{slot}/op/{}", operation.name())))
                .collect::<Vec<_>>();
            cnf.exactly_one(&operations);
            op.push(operations);

            let sources = first_gate + slot;
            let mut ports = Vec::with_capacity(3);
            for port in 0..3 {
                let choices = (0..sources)
                    .map(|source| cnf.variable(format!("slot/{slot}/port/{port}/source/{source}")))
                    .collect::<Vec<_>>();
                cnf.exactly_one(&choices);
                ports.push(choices);
            }
            selectors.push(ports);
        }

        let mut outputs = Vec::with_capacity(2 * operand_bits);
        for bit in 0..2 * operand_bits {
            let choices = (0..variables)
                .map(|source| cnf.variable(format!("output/{bit}/source/{source}")))
                .collect::<Vec<_>>();
            cnf.exactly_one(&choices);
            outputs.push(choices);
        }

        for slot in 0..slots {
            for (operation_index, operation) in GateOp::ALL.iter().copied().enumerate() {
                let operation_literal = op[slot][operation_index];
                for port in operation.arity()..3 {
                    cnf.clause(vec![-operation_literal, selectors[slot][port][0]]);
                }
                if operation.is_commutative() {
                    for left_port in 0..operation.arity() {
                        for right_port in left_port + 1..operation.arity() {
                            for left_source in 0..selectors[slot][left_port].len() {
                                for right_source in 0..left_source {
                                    cnf.clause(vec![
                                        -operation_literal,
                                        -selectors[slot][left_port][left_source],
                                        -selectors[slot][right_port][right_source],
                                    ]);
                                }
                            }
                        }
                    }
                }
            }
        }

        for slot in 0..slots {
            let source = first_gate + slot;
            let mut references = Vec::new();
            for choices in &outputs {
                references.push(choices[source]);
            }
            for later in slot + 1..slots {
                for port in 0..3 {
                    references.push(selectors[later][port][source]);
                }
            }
            let mut clause = vec![
                op[slot][GateOp::Const0 as usize],
                op[slot][GateOp::Const1 as usize],
            ];
            clause.extend(references);
            cnf.clause(clause);
        }

        for (sample_index, &sample) in samples.iter().enumerate() {
            let simulation = (0..slots)
                .map(|slot| cnf.variable(format!("sample/{sample_index}/slot/{slot}/value")))
                .collect::<Vec<_>>();
            let mut port_values = Vec::with_capacity(slots);
            for slot in 0..slots {
                let ports = (0..3)
                    .map(|port| {
                        cnf.variable(format!(
                            "sample/{sample_index}/slot/{slot}/port/{port}/value"
                        ))
                    })
                    .collect::<Vec<_>>();
                for (port, &port_value) in ports.iter().enumerate() {
                    for (source, &selector) in selectors[slot][port].iter().enumerate() {
                        imply_equal(
                            &mut cnf,
                            selector,
                            port_value,
                            formula_source_value(operand_bits, sample, source, &simulation),
                        );
                    }
                }
                port_values.push(ports);
            }
            for slot in 0..slots {
                for (operation_index, operation) in GateOp::ALL.iter().copied().enumerate() {
                    let operation_literal = op[slot][operation_index];
                    let arity = operation.arity();
                    for assignment in 0..(1usize << (arity + 1)) {
                        let input_values = (0..arity)
                            .map(|port| assignment & (1usize << port) != 0)
                            .collect::<Vec<_>>();
                        let output_value = assignment & (1usize << arity) != 0;
                        if operation.evaluate(&input_values) == output_value {
                            continue;
                        }
                        let mut clause = vec![-operation_literal];
                        for (port, &value) in input_values.iter().enumerate() {
                            clause.push(if value {
                                -port_values[slot][port]
                            } else {
                                port_values[slot][port]
                            });
                        }
                        clause.push(if output_value {
                            -simulation[slot]
                        } else {
                            simulation[slot]
                        });
                        cnf.clause(clause);
                    }
                }
            }
            let (left, right) = packed_operands(operand_bits, sample);
            let product = left * right;
            for (bit, choices) in outputs.iter().enumerate() {
                let expected = product & (1u64 << bit) != 0;
                for (source, &selector) in choices.iter().enumerate() {
                    imply_expected(
                        &mut cnf,
                        selector,
                        formula_source_value(operand_bits, sample, source, &simulation),
                        expected,
                    );
                }
            }
        }

        let mut fill = vec![vec![0; variables]; variables];
        let mut order = vec![vec![0; variables]; variables];
        for left in 0..variables {
            for right in left + 1..variables {
                let fill_variable = cnf.variable(format!("width/fill/{left}/{right}"));
                fill[left][right] = fill_variable;
                fill[right][left] = fill_variable;
                let order_variable = cnf.variable(format!("width/before/{left}/{right}"));
                order[left][right] = order_variable;
                order[right][left] = order_variable;
            }
        }

        for slot in 0..slots {
            let output_signal = first_gate + slot;
            for (operation_index, operation) in GateOp::ALL.iter().copied().enumerate() {
                let operation_literal = op[slot][operation_index];
                for port in 0..operation.arity() {
                    for source in 0..selectors[slot][port].len() {
                        cnf.clause(vec![
                            -operation_literal,
                            -selectors[slot][port][source],
                            pair_variable(&fill, source, output_signal),
                        ]);
                    }
                }
                for left_port in 0..operation.arity() {
                    for right_port in left_port + 1..operation.arity() {
                        for left_source in 0..selectors[slot][left_port].len() {
                            for right_source in 0..selectors[slot][right_port].len() {
                                if left_source == right_source {
                                    continue;
                                }
                                cnf.clause(vec![
                                    -operation_literal,
                                    -selectors[slot][left_port][left_source],
                                    -selectors[slot][right_port][right_source],
                                    pair_variable(&fill, left_source, right_source),
                                ]);
                            }
                        }
                    }
                }
            }
        }

        for first in 0..variables {
            for second in first + 1..variables {
                for third in second + 1..variables {
                    let first_second = before_literal(&order, first, second);
                    let second_third = before_literal(&order, second, third);
                    let third_first = before_literal(&order, third, first);
                    cnf.clause(vec![-first_second, -second_third, -third_first]);
                    let first_third = before_literal(&order, first, third);
                    let third_second = before_literal(&order, third, second);
                    let second_first = before_literal(&order, second, first);
                    cnf.clause(vec![-first_third, -third_second, -second_first]);
                }
            }
        }

        for eliminated in 0..variables {
            let others = (0..variables)
                .filter(|&variable| variable != eliminated)
                .collect::<Vec<_>>();
            for left_index in 0..others.len() {
                for right_index in left_index + 1..others.len() {
                    let left = others[left_index];
                    let right = others[right_index];
                    cnf.clause(vec![
                        -pair_variable(&fill, eliminated, left),
                        -pair_variable(&fill, eliminated, right),
                        -before_literal(&order, eliminated, left),
                        -before_literal(&order, eliminated, right),
                        pair_variable(&fill, left, right),
                    ]);
                }
            }
        }

        for eliminated in 0..variables {
            let mut later = Vec::with_capacity(variables - 1);
            for neighbour in 0..variables {
                if neighbour == eliminated {
                    continue;
                }
                let later_variable = cnf.variable(format!("width/later/{eliminated}/{neighbour}"));
                let fill_variable = pair_variable(&fill, eliminated, neighbour);
                let before = before_literal(&order, eliminated, neighbour);
                cnf.clause(vec![-later_variable, fill_variable]);
                cnf.clause(vec![-later_variable, before]);
                cnf.clause(vec![-fill_variable, -before, later_variable]);
                later.push(later_variable);
            }
            cnf.at_most(&later, width_bound, &format!("width/{eliminated}"));
        }

        Ok(Self {
            operand_bits,
            width_bound,
            samples,
            cnf,
            op,
            selectors,
            outputs,
            order,
        })
    }

    fn cnf_bytes(&self) -> Vec<u8> {
        self.cnf.render()
    }

    fn circuit_blocking_clause(&self, model: &SatModel) -> Result<Vec<Lit>, String> {
        let selected = |choices: &[Lit]| -> Result<Lit, String> {
            let selected = choices
                .iter()
                .copied()
                .filter(|literal| model.literal(*literal) == Some(true))
                .collect::<Vec<_>>();
            if selected.len() != 1 {
                return Err("blocking-clause one-hot selection".to_owned());
            }
            Ok(selected[0])
        };
        let mut clause = Vec::new();
        for operations in &self.op {
            clause.push(-selected(operations)?);
        }
        for slot in &self.selectors {
            for port in slot {
                clause.push(-selected(port)?);
            }
        }
        for output in &self.outputs {
            clause.push(-selected(output)?);
        }
        if clause
            .iter()
            .any(|literal| model.literal(*literal) != Some(false))
        {
            return Err("blocking clause does not exclude decoded model".to_owned());
        }
        Ok(clause)
    }

    fn manifest(&self) -> FormulaManifest {
        let bytes = self.cnf_bytes();
        FormulaManifest {
            schema: FORMULA_SCHEMA,
            operand_bits: self.operand_bits,
            width_bound: self.width_bound,
            constrained_assignments: self.samples.clone(),
            variables: self.cnf.names.len(),
            clauses: self.cnf.clauses.len(),
            cnf_sha256: hex_digest(&bytes),
            variable_names: self.cnf.names.clone(),
        }
    }

    fn decode(&self, model: &SatModel) -> Result<Candidate, String> {
        if model.values.len() != self.cnf.names.len() + 1 {
            return Err("model variable width".to_owned());
        }
        let selected = |literals: &[Lit]| -> Result<usize, String> {
            let found = literals
                .iter()
                .enumerate()
                .filter(|(_, literal)| model.literal(**literal).unwrap_or(false))
                .map(|(index, _)| index)
                .collect::<Vec<_>>();
            if found.len() != 1 {
                return Err("model one-hot decode".to_owned());
            }
            Ok(found[0])
        };
        let mut slots = Vec::with_capacity(self.op.len());
        for slot in 0..self.op.len() {
            let operation = GateOp::ALL[selected(&self.op[slot])?];
            let mut inputs = Vec::with_capacity(operation.arity());
            for port in 0..operation.arity() {
                inputs.push(Source::from_signal_id(
                    selected(&self.selectors[slot][port])?,
                    self.operand_bits,
                ));
            }
            slots.push(Gate {
                op: operation,
                inputs,
            });
        }
        let outputs = self
            .outputs
            .iter()
            .map(|choices| {
                selected(choices).map(|source| Source::from_signal_id(source, self.operand_bits))
            })
            .collect::<Result<Vec<_>, _>>()?;

        let variables = signal_count(self.operand_bits)?;
        let mut ranked = Vec::with_capacity(variables);
        for variable in 0..variables {
            let predecessors = (0..variables)
                .filter(|&other| {
                    other != variable
                        && model
                            .literal(before_literal(&self.order, other, variable))
                            .unwrap_or(false)
                })
                .count();
            ranked.push((predecessors, variable as u32));
        }
        ranked.sort_unstable();
        if ranked
            .iter()
            .enumerate()
            .any(|(rank, (predecessors, _))| rank != *predecessors)
        {
            return Err("model order is not total and transitive".to_owned());
        }
        let shared_order = ranked.into_iter().map(|(_, variable)| variable).collect();
        let model_literals = (1..=self.cnf.names.len())
            .map(|variable| {
                let variable = i32::try_from(variable).expect("BTMS1 variable count fits i32");
                model
                    .literal(variable)
                    .map(|value| if value { variable } else { -variable })
                    .ok_or_else(|| "partial model".to_owned())
            })
            .collect::<Result<Vec<_>, _>>()?;
        let candidate = Candidate {
            schema: CANDIDATE_SCHEMA.into(),
            operand_bits: self.operand_bits,
            slots,
            outputs,
            shared_order,
            constrained_assignments: self.samples.clone(),
            cnf_sha256: Some(hex_digest(&self.cnf_bytes())),
            model_literals,
        };
        candidate.validate()?;
        let width = width_of_order(&candidate.shared_graph()?, &candidate.shared_order)
            .ok_or_else(|| "decoded shared order".to_owned())?;
        if width > self.width_bound {
            return Err(format!(
                "decoded shared width {width} exceeds {}",
                self.width_bound
            ));
        }
        for &assignment in &self.samples {
            let (left, right) = packed_operands(self.operand_bits, assignment);
            if candidate.evaluate(assignment)? != left * right {
                return Err("decoded candidate violates constrained assignment".to_owned());
            }
        }
        Ok(candidate)
    }
}

#[derive(Clone, Debug)]
struct SatModel {
    values: Vec<Option<bool>>,
}

#[derive(Clone, Debug, Deserialize)]
struct SeedManifest {
    master_seed_hex: String,
}

#[derive(Clone, Debug, Serialize)]
struct DerivedSeed {
    domain: String,
    fields: Vec<u64>,
    digest_hex: String,
    raw_u64_le: u64,
    cadical_seed: u64,
}

#[derive(Clone, Debug, Serialize)]
struct LimitedOutput {
    argv: Vec<String>,
    status_code: Option<i32>,
    wall_milliseconds: u128,
    stdout_sha256: String,
    stderr_sha256: String,
}

fn decode_hex_32(text: &str) -> Result<[u8; 32], String> {
    if text.len() != 64 || !text.bytes().all(|byte| byte.is_ascii_hexdigit()) {
        return Err("master seed must be 32 hexadecimal bytes".to_owned());
    }
    let mut bytes = [0u8; 32];
    for (index, byte) in bytes.iter_mut().enumerate() {
        *byte = u8::from_str_radix(&text[2 * index..2 * index + 2], 16)
            .map_err(|_| "master seed hexadecimal syntax".to_owned())?;
    }
    Ok(bytes)
}

fn derive_seed(
    manifest: &SeedManifest,
    domain: &str,
    fields: &[u64],
) -> Result<DerivedSeed, String> {
    if domain.is_empty() {
        return Err("empty seed domain".to_owned());
    }
    let master = decode_hex_32(&manifest.master_seed_hex)?;
    let mut hasher = Sha256::new();
    hasher.update(master);
    hasher.update([0]);
    hasher.update(domain.as_bytes());
    for field in fields {
        hasher.update(field.to_le_bytes());
    }
    let digest: [u8; 32] = hasher.finalize().into();
    let raw_u64_le = u64::from_le_bytes(digest[..8].try_into().expect("eight digest bytes"));
    let cadical_seed = 1 + raw_u64_le % 2_000_000_000;
    Ok(DerivedSeed {
        domain: domain.to_owned(),
        fields: fields.to_vec(),
        digest_hex: hex_bytes(&digest),
        raw_u64_le,
        cadical_seed,
    })
}

fn run_limited(
    program: &Path,
    arguments: &[String],
    stdout_path: &Path,
    stderr_path: &Path,
) -> AppResult<LimitedOutput> {
    let mut argv = vec![program.display().to_string()];
    argv.extend(arguments.iter().cloned());
    let start = Instant::now();
    let output = Command::new("/usr/bin/prlimit")
        .arg("--as=2147483648")
        .arg("--")
        .arg("/usr/bin/timeout")
        .arg("--signal=TERM")
        .arg("--kill-after=5s")
        .arg("120s")
        .arg(program)
        .args(arguments)
        .output()?;
    let wall_milliseconds = start.elapsed().as_millis();
    fs::write(stdout_path, &output.stdout)?;
    fs::write(stderr_path, &output.stderr)?;
    Ok(LimitedOutput {
        argv,
        status_code: output.status.code(),
        wall_milliseconds,
        stdout_sha256: hex_digest(&output.stdout),
        stderr_sha256: hex_digest(&output.stderr),
    })
}

fn checker_accepted(stdout: &[u8], stderr: &[u8], status_code: Option<i32>) -> bool {
    let output = [stdout, stderr].concat();
    status_code == Some(0)
        && output
            .windows(b"s VERIFIED".len())
            .filter(|window| *window == b"s VERIFIED")
            .count()
            == 1
        && output
            .windows(b"s NOT VERIFIED".len())
            .all(|window| window != b"s NOT VERIFIED")
}

fn checker_rejected(stdout: &[u8], stderr: &[u8], status_code: Option<i32>) -> bool {
    let output = [stdout, stderr].concat();
    status_code == Some(1)
        && output
            .windows(b"s NOT VERIFIED".len())
            .filter(|window| *window == b"s NOT VERIFIED")
            .count()
            == 1
        && output
            .windows(b"s VERIFIED".len())
            .all(|window| window != b"s VERIFIED")
}

fn proof_line_boundaries(proof: &[u8]) -> Result<Vec<usize>, String> {
    if proof.is_empty() {
        return Err("empty UNSAT proof".to_owned());
    }
    std::str::from_utf8(proof).map_err(|_| "UNSAT proof is not textual UTF-8".to_owned())?;
    let mut boundaries = proof
        .iter()
        .enumerate()
        .filter_map(|(index, byte)| (*byte == b'\n').then_some(index + 1))
        .collect::<Vec<_>>();
    if boundaries.last().copied() != Some(proof.len()) {
        boundaries.push(proof.len());
    }
    let mut start = 0;
    for end in &boundaries {
        if proof[start..*end]
            .iter()
            .all(|byte| byte.is_ascii_whitespace())
        {
            return Err("UNSAT proof contains an empty line".to_owned());
        }
        start = *end;
    }
    Ok(boundaries)
}

fn run_proof_prefix_check(
    formula_path: &Path,
    proof: &[u8],
    boundaries: &[usize],
    lines: usize,
    drat_trim: &Path,
    output_directory: &Path,
) -> AppResult<ProofPrefixCheck> {
    let bytes = if lines == 0 {
        0
    } else {
        *boundaries
            .get(lines - 1)
            .ok_or_else(|| app_error("proof-prefix line index out of range"))?
    };
    let stem = format!("prefix-{lines:06}");
    let prefix_path = output_directory.join(format!("{stem}.drat"));
    fs::write(&prefix_path, &proof[..bytes])?;
    let arguments = vec![
        formula_path.display().to_string(),
        prefix_path.display().to_string(),
    ];
    let call = run_limited(
        drat_trim,
        &arguments,
        &output_directory.join(format!("{stem}.stdout")),
        &output_directory.join(format!("{stem}.stderr")),
    )?;
    write_json(&output_directory.join(format!("{stem}.call.json")), &call)?;
    let stdout = fs::read(output_directory.join(format!("{stem}.stdout")))?;
    let stderr = fs::read(output_directory.join(format!("{stem}.stderr")))?;
    let accepted = checker_accepted(&stdout, &stderr, call.status_code);
    let rejected = checker_rejected(&stdout, &stderr, call.status_code);
    if accepted == rejected {
        return Err(app_error(
            "proof-prefix checker did not return exactly one explicit verdict",
        ));
    }
    Ok(ProofPrefixCheck {
        lines,
        bytes,
        accepted,
        rejected,
        call,
    })
}

fn run_proof_control(
    formula_path: &Path,
    proof_path: &Path,
    drat_trim: &Path,
    output_directory: &Path,
) -> AppResult<ProofControlReport> {
    fs::create_dir_all(output_directory)?;
    let formula = fs::read(formula_path)?;
    let proof = fs::read(proof_path)?;
    let boundaries = proof_line_boundaries(&proof).map_err(app_error)?;
    let proof_lines = boundaries.len();
    let mut checks = BTreeMap::<usize, ProofPrefixCheck>::new();

    for lines in [0, proof_lines] {
        checks.insert(
            lines,
            run_proof_prefix_check(
                formula_path,
                &proof,
                &boundaries,
                lines,
                drat_trim,
                output_directory,
            )?,
        );
    }
    let full_accepted = checks
        .get(&proof_lines)
        .expect("full proof check inserted")
        .accepted;
    let empty_rejected = checks.get(&0).expect("empty proof check inserted").rejected;

    let mut first_accepted_line_boundary = None;
    let mut rejected_immediate_predecessor = None;
    if full_accepted && empty_rejected {
        // DRAT acceptance is monotone over complete-line prefixes: before a
        // conflict the checker reports NOT VERIFIED; after a conflict,
        // appending valid proof lines cannot restore satisfiability. Locate
        // the exact transition and test both adjacent prefixes.
        let mut rejected = 0usize;
        let mut accepted = proof_lines;
        while accepted - rejected > 1 {
            let middle = rejected + (accepted - rejected) / 2;
            checks.insert(
                middle,
                run_proof_prefix_check(
                    formula_path,
                    &proof,
                    &boundaries,
                    middle,
                    drat_trim,
                    output_directory,
                )?,
            );
            if checks.get(&middle).expect("middle check inserted").accepted {
                accepted = middle;
            } else {
                rejected = middle;
            }
        }
        first_accepted_line_boundary = Some(accepted);
        rejected_immediate_predecessor = Some(rejected);
    }
    let admitted = full_accepted
        && empty_rejected
        && first_accepted_line_boundary
            .zip(rejected_immediate_predecessor)
            .is_some_and(|(accepted, rejected)| accepted == rejected + 1);

    Ok(ProofControlReport {
        schema: PROOF_CONTROL_SCHEMA,
        formula_sha256: hex_digest(&formula),
        proof_sha256: hex_digest(&proof),
        proof_bytes: proof.len(),
        proof_lines,
        full_accepted,
        empty_rejected,
        first_accepted_line_boundary,
        rejected_immediate_predecessor,
        admitted,
        checks: checks.into_values().collect(),
    })
}

impl SatModel {
    fn parse(text: &str, variables: usize) -> Result<Self, String> {
        if text.lines().any(|line| line.trim() == "s UNSATISFIABLE") {
            return Err("cannot decode an UNSAT result".to_owned());
        }
        if !text.lines().any(|line| line.trim() == "s SATISFIABLE") {
            return Err("missing SAT status".to_owned());
        }
        let mut values = vec![None; variables + 1];
        for line in text.lines() {
            let line = line.trim();
            if !line.starts_with('v') {
                continue;
            }
            for token in line[1..].split_whitespace() {
                let literal = token
                    .parse::<i32>()
                    .map_err(|_| "model literal syntax".to_owned())?;
                if literal == 0 {
                    continue;
                }
                let variable = literal.unsigned_abs() as usize;
                if variable == 0 || variable > variables || values[variable].is_some() {
                    return Err("model literal range or duplicate".to_owned());
                }
                values[variable] = Some(literal > 0);
            }
        }
        if values[1..].iter().any(Option::is_none) {
            return Err("partial SAT model".to_owned());
        }
        Ok(Self { values })
    }

    fn literal(&self, literal: Lit) -> Option<bool> {
        let value = self
            .values
            .get(literal.unsigned_abs() as usize)
            .copied()??;
        Some(if literal > 0 { value } else { !value })
    }
}

fn parse_usize(value: Option<&String>, name: &str) -> AppResult<usize> {
    value
        .ok_or_else(|| app_error(format!("missing {name}")))?
        .parse::<usize>()
        .map_err(|_| app_error(format!("invalid {name}")))
}

fn parse_samples(specification: &str, operand_bits: usize) -> AppResult<Vec<u64>> {
    if specification == "initial" {
        return initial_assignments(operand_bits).map_err(app_error);
    }
    let limit = 1u64 << (2 * operand_bits);
    let mut samples = BTreeSet::new();
    for token in specification.split(',') {
        let sample = token
            .parse::<u64>()
            .map_err(|_| app_error("invalid sample assignment"))?;
        if sample >= limit {
            return Err(app_error("sample assignment out of range"));
        }
        samples.insert(sample);
    }
    if samples.is_empty() {
        return Err(app_error("empty sample set"));
    }
    Ok(samples.into_iter().collect())
}

fn write_json(path: &Path, value: &impl Serialize) -> AppResult<()> {
    let bytes = serde_json::to_vec_pretty(value)?;
    fs::write(path, bytes)?;
    Ok(())
}

fn read_candidate(path: &Path) -> AppResult<Candidate> {
    let candidate: Candidate = serde_json::from_slice(&fs::read(path)?)?;
    candidate.validate().map_err(app_error)?;
    Ok(candidate)
}

fn command_initial(arguments: &[String]) -> AppResult<()> {
    let operand_bits = parse_usize(arguments.get(2), "operand bits")?;
    let assignments = initial_assignments(operand_bits).map_err(app_error)?;
    println!("{}", serde_json::to_string_pretty(&assignments)?);
    Ok(())
}

fn command_control(arguments: &[String]) -> AppResult<()> {
    let operand_bits = parse_usize(arguments.get(2), "operand bits")?;
    let directory = PathBuf::from(
        arguments
            .get(3)
            .ok_or_else(|| app_error("missing output directory"))?,
    );
    fs::create_dir_all(&directory)?;
    let candidate = registered_control(operand_bits).map_err(app_error)?;
    let mut meter = Meter::new(Limits::default());
    let report = candidate.lower_strict(&mut meter)?;
    write_json(&directory.join("candidate.json"), &candidate)?;
    write_json(&directory.join("strict-report.json"), &report)?;
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}

fn command_emit(arguments: &[String]) -> AppResult<()> {
    let operand_bits = parse_usize(arguments.get(2), "operand bits")?;
    let width_bound = parse_usize(arguments.get(3), "width bound")?;
    let sample_specification = arguments
        .get(4)
        .ok_or_else(|| app_error("missing sample specification"))?;
    let directory = PathBuf::from(
        arguments
            .get(5)
            .ok_or_else(|| app_error("missing output directory"))?,
    );
    let samples = parse_samples(sample_specification, operand_bits)?;
    let formula = EncodedFormula::build(operand_bits, width_bound, samples).map_err(app_error)?;
    fs::create_dir_all(&directory)?;
    fs::write(directory.join("formula.cnf"), formula.cnf_bytes())?;
    write_json(&directory.join("variables.json"), &formula.manifest())?;
    println!("{}", serde_json::to_string_pretty(&formula.manifest())?);
    Ok(())
}

fn command_decode(arguments: &[String]) -> AppResult<()> {
    let operand_bits = parse_usize(arguments.get(2), "operand bits")?;
    let width_bound = parse_usize(arguments.get(3), "width bound")?;
    let sample_specification = arguments
        .get(4)
        .ok_or_else(|| app_error("missing sample specification"))?;
    let model_path = PathBuf::from(
        arguments
            .get(5)
            .ok_or_else(|| app_error("missing model path"))?,
    );
    let candidate_path = PathBuf::from(
        arguments
            .get(6)
            .ok_or_else(|| app_error("missing candidate path"))?,
    );
    let samples = parse_samples(sample_specification, operand_bits)?;
    let formula = EncodedFormula::build(operand_bits, width_bound, samples).map_err(app_error)?;
    let model_text = fs::read_to_string(model_path)?;
    let model = SatModel::parse(&model_text, formula.cnf.names.len()).map_err(app_error)?;
    let candidate = formula.decode(&model).map_err(app_error)?;
    let counterexample = candidate.first_counterexample().map_err(app_error)?;
    write_json(&candidate_path, &candidate)?;
    println!(
        "{}",
        serde_json::to_string_pretty(&serde_json::json!({
            "candidate": candidate_path,
            "counterexample": counterexample,
        }))?
    );
    Ok(())
}

fn command_proof_control(arguments: &[String]) -> AppResult<()> {
    let formula_path = fs::canonicalize(PathBuf::from(
        arguments
            .get(2)
            .ok_or_else(|| app_error("missing formula path"))?,
    ))?;
    let proof_path = fs::canonicalize(PathBuf::from(
        arguments
            .get(3)
            .ok_or_else(|| app_error("missing proof path"))?,
    ))?;
    let toolchain_directory = PathBuf::from(
        arguments
            .get(4)
            .ok_or_else(|| app_error("missing toolchain directory"))?,
    );
    let output_directory = PathBuf::from(
        arguments
            .get(5)
            .ok_or_else(|| app_error("missing output directory"))?,
    );
    let source_commit = arguments
        .get(6)
        .ok_or_else(|| app_error("missing source commit"))?
        .clone();
    if source_commit.len() != 40 || !source_commit.bytes().all(|byte| byte.is_ascii_hexdigit()) {
        return Err(app_error(
            "source commit must be a full hexadecimal Git hash",
        ));
    }
    if output_directory.exists() && fs::read_dir(&output_directory)?.next().is_some() {
        return Err(app_error("proof-control output directory is not empty"));
    }
    fs::create_dir_all(&output_directory)?;
    let output_directory = fs::canonicalize(output_directory)?;
    let runner = fs::canonicalize(env::current_exe()?)?;
    let runner_bytes = fs::read(&runner)?;
    let drat_trim = fs::canonicalize(toolchain_directory.join("bin/drat-trim"))?;
    let drat_trim_sha256 = hex_digest(&fs::read(&drat_trim)?);
    if drat_trim_sha256 != "11928317347a53f2699a0278c7b2156320057318c9ac5cbc8eb2174383b501ce" {
        return Err(app_error("proof checker executable hash"));
    }
    write_json(
        &output_directory.join("precall.json"),
        &serde_json::json!({
            "schema": "isogeny-labs/btms1-proof-control-precall/v3",
            "source_commit": source_commit,
            "runner": {
                "path": runner,
                "sha256": hex_digest(&runner_bytes),
                "bytes": runner_bytes.len(),
            },
            "formula": formula_path,
            "proof": proof_path,
            "drat_trim": drat_trim,
            "drat_trim_sha256": drat_trim_sha256,
            "limits": {
                "address_space_bytes": 2147483648u64,
                "command_wall_seconds": 120,
            },
        }),
    )?;
    let report = run_proof_control(
        &formula_path,
        &proof_path,
        &drat_trim,
        &output_directory.join("checks"),
    )?;
    write_json(&output_directory.join("proof-control.json"), &report)?;
    println!("{}", serde_json::to_string_pretty(&report)?);
    if !report.admitted {
        return Err(app_error("proof boundary control failed"));
    }
    Ok(())
}

fn enumeration_summary(
    status: &str,
    operand_bits: usize,
    width_bound: usize,
    models: &[serde_json::Value],
    reports: &[StrictReport],
    control: &StrictReport,
    termination: serde_json::Value,
) -> serde_json::Value {
    let best_model_index = reports
        .iter()
        .enumerate()
        .min_by(|(_, left), (_, right)| compare_strict_reports(left, right))
        .map(|(index, _)| index);
    let best_report = best_model_index.map(|index| &reports[index]);
    let best_beats_control = best_report
        .map(|report| compare_strict_reports(report, control) == Ordering::Less)
        .unwrap_or(false);
    serde_json::json!({
        "schema": "isogeny-labs/btms1-enumeration/v1",
        "status": status,
        "operand_bits": operand_bits,
        "width_bound": width_bound,
        "model_limit": 16,
        "models_retained": models.len(),
        "best_model_index": best_model_index,
        "best_strict_report": best_report,
        "registered_control": control,
        "best_beats_control": best_beats_control,
        "models": models,
        "termination": termination,
    })
}

fn command_enumerate_cell(arguments: &[String]) -> AppResult<()> {
    let operand_bits = parse_usize(arguments.get(2), "operand bits")?;
    let width_bound = parse_usize(arguments.get(3), "width bound")?;
    if (operand_bits, width_bound) != (2, 4) {
        return Err(app_error(
            "amendment-003 enumeration is frozen to operand bits 2 and width bound 4",
        ));
    }
    let seed_manifest_path = fs::canonicalize(PathBuf::from(
        arguments
            .get(4)
            .ok_or_else(|| app_error("missing seed manifest"))?,
    ))?;
    let toolchain_directory = PathBuf::from(
        arguments
            .get(5)
            .ok_or_else(|| app_error("missing toolchain directory"))?,
    );
    let output_directory = PathBuf::from(
        arguments
            .get(6)
            .ok_or_else(|| app_error("missing output directory"))?,
    );
    let source_commit = arguments
        .get(7)
        .ok_or_else(|| app_error("missing source commit"))?
        .clone();
    if source_commit.len() != 40 || !source_commit.bytes().all(|byte| byte.is_ascii_hexdigit()) {
        return Err(app_error(
            "source commit must be a full hexadecimal Git hash",
        ));
    }
    if output_directory.exists() && fs::read_dir(&output_directory)?.next().is_some() {
        return Err(app_error("enumeration output directory is not empty"));
    }
    fs::create_dir_all(&output_directory)?;
    let output_directory = fs::canonicalize(output_directory)?;
    let runner = fs::canonicalize(env::current_exe()?)?;
    let runner_bytes = fs::read(&runner)?;
    let runner_sha256 = hex_digest(&runner_bytes);
    let seed_manifest: SeedManifest = serde_json::from_slice(&fs::read(&seed_manifest_path)?)?;
    let cadical = fs::canonicalize(toolchain_directory.join("bin/cadical"))?;
    let drat_trim = fs::canonicalize(toolchain_directory.join("bin/drat-trim"))?;
    let cadical_sha256 = hex_digest(&fs::read(&cadical)?);
    let drat_trim_sha256 = hex_digest(&fs::read(&drat_trim)?);
    if cadical_sha256 != "dd2eb780dc696539639a80c75e4ce6b7d468e889a62f24232474a307be026dc8"
        || drat_trim_sha256 != "11928317347a53f2699a0278c7b2156320057318c9ac5cbc8eb2174383b501ce"
    {
        return Err(app_error("toolchain executable hash"));
    }
    let domain = if operand_bits == 4 {
        "btms1/cadical/heldout"
    } else {
        "btms1/cadical/training"
    };
    let assignments = (0..1u64 << (2 * operand_bits)).collect::<Vec<_>>();
    let mut formula =
        EncodedFormula::build(operand_bits, width_bound, assignments.clone()).map_err(app_error)?;
    let control_candidate = registered_control(operand_bits).map_err(app_error)?;
    if let Some(counterexample) = control_candidate
        .first_counterexample()
        .map_err(app_error)?
    {
        return Err(app_error(format!(
            "registered control failed exhaustive replay: {}",
            serde_json::to_string(&counterexample)?
        )));
    }
    let mut meter = Meter::new(Limits::default());
    let control_report = control_candidate.lower_strict(&mut meter)?;
    if control_report.shared_width != width_bound {
        return Err(app_error(
            "enumeration width differs from registered control",
        ));
    }
    write_json(
        &output_directory.join("registered-control-candidate.json"),
        &control_candidate,
    )?;
    write_json(
        &output_directory.join("registered-control-strict-report.json"),
        &control_report,
    )?;
    write_json(
        &output_directory.join("precall.json"),
        &serde_json::json!({
            "schema": "isogeny-labs/btms1-enumeration-precall/v1",
            "operand_bits": operand_bits,
            "width_bound": width_bound,
            "source_commit": source_commit,
            "runner": {
                "path": runner,
                "sha256": runner_sha256,
                "bytes": runner_bytes.len(),
            },
            "seed_manifest": seed_manifest_path,
            "seed_domain": domain,
            "seed_fields": ["operand_bits", "width_bound", 0, "model_index"],
            "toolchain": {
                "cadical": cadical,
                "cadical_sha256": cadical_sha256,
                "drat_trim": drat_trim,
                "drat_trim_sha256": drat_trim_sha256,
            },
            "limits": {
                "threads": 1,
                "address_space_bytes": 2147483648u64,
                "command_wall_seconds": 120,
                "models": 16,
            },
            "complete_assignments": assignments,
            "initial_formula": formula.manifest(),
            "blocking_scope": "selected gate operations, all three selected gate sources, and selected outputs; order/fill/simulation auxiliaries excluded",
            "registered_control": control_report,
        }),
    )?;

    let mut models = Vec::<serde_json::Value>::new();
    let mut reports = Vec::<StrictReport>::new();
    for model_index in 0..16usize {
        let model_directory = output_directory.join(format!("model-{model_index:02}"));
        fs::create_dir(&model_directory)?;
        let formula_path = model_directory.join("formula.cnf");
        let variable_path = model_directory.join("variables.json");
        let proof_path = model_directory.join("proof.drat");
        fs::write(&formula_path, formula.cnf_bytes())?;
        let manifest = formula.manifest();
        write_json(&variable_path, &manifest)?;
        let seed = derive_seed(
            &seed_manifest,
            domain,
            &[
                operand_bits as u64,
                width_bound as u64,
                0,
                model_index as u64,
            ],
        )
        .map_err(app_error)?;
        write_json(&model_directory.join("seed.json"), &seed)?;
        let solver_arguments = vec![
            format!("--seed={}", seed.cadical_seed),
            "--no-binary".to_owned(),
            "-t".to_owned(),
            "120".to_owned(),
            formula_path.display().to_string(),
            proof_path.display().to_string(),
        ];
        let solver_call = run_limited(
            &cadical,
            &solver_arguments,
            &model_directory.join("solver.stdout"),
            &model_directory.join("solver.stderr"),
        )?;
        write_json(&model_directory.join("solver-call.json"), &solver_call)?;
        let solver_stdout = fs::read(model_directory.join("solver.stdout"))?;
        let solver_stderr = fs::read(model_directory.join("solver.stderr"))?;

        match solver_call.status_code {
            Some(10) => {
                let model_text = std::str::from_utf8(&solver_stdout)
                    .map_err(|_| app_error("solver stdout is not UTF-8"))?;
                let model =
                    SatModel::parse(model_text, formula.cnf.names.len()).map_err(app_error)?;
                let candidate = formula.decode(&model).map_err(app_error)?;
                if let Some(counterexample) = candidate.first_counterexample().map_err(app_error)? {
                    return Err(app_error(format!(
                        "enumerated candidate failed exhaustive replay: {}",
                        serde_json::to_string(&counterexample)?
                    )));
                }
                write_json(&model_directory.join("candidate.json"), &candidate)?;
                write_json(
                    &model_directory.join("replay.json"),
                    &serde_json::json!({
                        "exhaustive_assignments": assignments.len(),
                        "counterexample": null,
                    }),
                )?;
                let mut meter = Meter::new(Limits::default());
                let report = candidate.lower_strict(&mut meter)?;
                write_json(&model_directory.join("strict-report.json"), &report)?;
                let blocker = formula.circuit_blocking_clause(&model).map_err(app_error)?;
                let blocked_selection_names = blocker
                    .iter()
                    .map(|literal| formula.cnf.names[literal.unsigned_abs() as usize - 1].clone())
                    .collect::<Vec<_>>();
                let blocker_bytes = serde_json::to_vec(&blocker)?;
                write_json(
                    &model_directory.join("circuit-blocker.json"),
                    &serde_json::json!({
                        "schema": "isogeny-labs/btms1-circuit-blocker/v1",
                        "model_index": model_index,
                        "literals": blocker,
                        "selected_names": blocked_selection_names,
                        "sha256": hex_digest(&blocker_bytes),
                        "excludes_current_model": true,
                    }),
                )?;
                models.push(serde_json::json!({
                    "model_index": model_index,
                    "formula_sha256": manifest.cnf_sha256,
                    "solver": solver_call,
                    "canonical_sha256": report.canonical_sha256,
                    "strict_report": report,
                    "blocker_sha256": hex_digest(&blocker_bytes),
                }));
                reports.push(report);
                formula.cnf.clause(blocker);
                let status = if models.len() == 16 {
                    "MODEL_LIMIT"
                } else {
                    "IN_PROGRESS"
                };
                let summary = enumeration_summary(
                    status,
                    operand_bits,
                    width_bound,
                    &models,
                    &reports,
                    &control_report,
                    serde_json::Value::Null,
                );
                write_json(&output_directory.join("enumeration.json"), &summary)?;
                if models.len() == 16 {
                    println!("{}", serde_json::to_string_pretty(&summary)?);
                    return Ok(());
                }
            }
            Some(20) => {
                if !proof_path.is_file() {
                    return Err(app_error("enumeration UNSAT result lacks proof"));
                }
                let proof_control = run_proof_control(
                    &formula_path,
                    &proof_path,
                    &drat_trim,
                    &model_directory.join("proof-control-v3"),
                )?;
                write_json(
                    &model_directory.join("proof-control-v3.json"),
                    &proof_control,
                )?;
                if !proof_control.admitted {
                    return Err(app_error("enumeration proof boundary control failed"));
                }
                let summary = enumeration_summary(
                    "EXHAUSTED",
                    operand_bits,
                    width_bound,
                    &models,
                    &reports,
                    &control_report,
                    serde_json::json!({
                        "model_index": model_index,
                        "formula_sha256": manifest.cnf_sha256,
                        "solver": solver_call,
                        "proof_control": proof_control,
                    }),
                );
                write_json(&output_directory.join("enumeration.json"), &summary)?;
                println!("{}", serde_json::to_string_pretty(&summary)?);
                return Ok(());
            }
            Some(124) | Some(137) | Some(143) => {
                let summary = enumeration_summary(
                    "TIMEOUT_OR_RESOURCE",
                    operand_bits,
                    width_bound,
                    &models,
                    &reports,
                    &control_report,
                    serde_json::json!({
                        "model_index": model_index,
                        "formula_sha256": manifest.cnf_sha256,
                        "solver": solver_call,
                        "stderr_sha256": hex_digest(&solver_stderr),
                    }),
                );
                write_json(&output_directory.join("enumeration.json"), &summary)?;
                println!("{}", serde_json::to_string_pretty(&summary)?);
                return Ok(());
            }
            _ => {
                let summary = enumeration_summary(
                    "INVALID",
                    operand_bits,
                    width_bound,
                    &models,
                    &reports,
                    &control_report,
                    serde_json::json!({
                        "model_index": model_index,
                        "formula_sha256": manifest.cnf_sha256,
                        "solver": solver_call,
                        "stderr_sha256": hex_digest(&solver_stderr),
                    }),
                );
                write_json(&output_directory.join("enumeration.json"), &summary)?;
                return Err(app_error("invalid enumeration solver exit"));
            }
        }
    }
    Err(app_error("enumeration loop ended without terminal status"))
}

fn command_solve_cell(arguments: &[String]) -> AppResult<()> {
    let operand_bits = parse_usize(arguments.get(2), "operand bits")?;
    let width_bound = parse_usize(arguments.get(3), "width bound")?;
    let seed_manifest_path = PathBuf::from(
        arguments
            .get(4)
            .ok_or_else(|| app_error("missing seed manifest"))?,
    );
    let toolchain_directory = PathBuf::from(
        arguments
            .get(5)
            .ok_or_else(|| app_error("missing toolchain directory"))?,
    );
    let output_directory = PathBuf::from(
        arguments
            .get(6)
            .ok_or_else(|| app_error("missing output directory"))?,
    );
    let source_commit = arguments
        .get(7)
        .ok_or_else(|| app_error("missing source commit"))?
        .clone();
    if source_commit.len() != 40 || !source_commit.bytes().all(|byte| byte.is_ascii_hexdigit()) {
        return Err(app_error(
            "source commit must be a full hexadecimal Git hash",
        ));
    }
    if output_directory.exists() && fs::read_dir(&output_directory)?.next().is_some() {
        return Err(app_error("solve-cell output directory is not empty"));
    }
    fs::create_dir_all(&output_directory)?;
    let output_directory = fs::canonicalize(output_directory)?;
    let runner = fs::canonicalize(env::current_exe()?)?;
    let runner_bytes = fs::read(&runner)?;
    let runner_sha256 = hex_digest(&runner_bytes);

    let seed_manifest: SeedManifest = serde_json::from_slice(&fs::read(&seed_manifest_path)?)?;
    let cadical = fs::canonicalize(toolchain_directory.join("bin/cadical"))?;
    let drat_trim = fs::canonicalize(toolchain_directory.join("bin/drat-trim"))?;
    let cadical_sha256 = hex_digest(&fs::read(&cadical)?);
    let drat_trim_sha256 = hex_digest(&fs::read(&drat_trim)?);
    if cadical_sha256 != "dd2eb780dc696539639a80c75e4ce6b7d468e889a62f24232474a307be026dc8"
        || drat_trim_sha256 != "11928317347a53f2699a0278c7b2156320057318c9ac5cbc8eb2174383b501ce"
    {
        return Err(app_error("toolchain executable hash"));
    }
    let domain = if operand_bits == 4 {
        "btms1/cadical/heldout"
    } else {
        "btms1/cadical/training"
    };
    let mut samples = initial_assignments(operand_bits).map_err(app_error)?;
    let mut rounds = Vec::new();
    write_json(
        &output_directory.join("precall.json"),
        &serde_json::json!({
            "schema": "isogeny-labs/btms1-precall/v1",
            "operand_bits": operand_bits,
            "width_bound": width_bound,
            "source_commit": source_commit,
            "runner": {
                "path": runner,
                "sha256": runner_sha256,
                "bytes": runner_bytes.len(),
            },
            "seed_manifest": seed_manifest_path,
            "toolchain": {
                "cadical": cadical,
                "cadical_sha256": cadical_sha256,
                "drat_trim": drat_trim,
                "drat_trim_sha256": drat_trim_sha256,
            },
            "limits": {
                "threads": 1,
                "address_space_bytes": 2147483648u64,
                "command_wall_seconds": 120,
                "cegis_rounds": 32,
            },
            "initial_assignments": samples,
        }),
    )?;

    for round in 0..32usize {
        let round_directory = output_directory.join(format!("round-{round:02}"));
        fs::create_dir(&round_directory)?;
        let formula =
            EncodedFormula::build(operand_bits, width_bound, samples.clone()).map_err(app_error)?;
        let formula_path = round_directory.join("formula.cnf");
        let variable_path = round_directory.join("variables.json");
        let proof_path = round_directory.join("proof.drat");
        fs::write(&formula_path, formula.cnf_bytes())?;
        write_json(&variable_path, &formula.manifest())?;
        let seed = derive_seed(
            &seed_manifest,
            domain,
            &[operand_bits as u64, width_bound as u64, round as u64, 0],
        )
        .map_err(app_error)?;
        write_json(&round_directory.join("seed.json"), &seed)?;
        let solver_arguments = vec![
            format!("--seed={}", seed.cadical_seed),
            "--no-binary".to_owned(),
            "-t".to_owned(),
            "120".to_owned(),
            formula_path.display().to_string(),
            proof_path.display().to_string(),
        ];
        let solver_call = run_limited(
            &cadical,
            &solver_arguments,
            &round_directory.join("solver.stdout"),
            &round_directory.join("solver.stderr"),
        )?;
        write_json(&round_directory.join("solver-call.json"), &solver_call)?;
        let solver_stdout = fs::read(round_directory.join("solver.stdout"))?;
        let solver_stderr = fs::read(round_directory.join("solver.stderr"))?;
        let formula_sha256 = formula.manifest().cnf_sha256;

        match solver_call.status_code {
            Some(10) => {
                let model_text = std::str::from_utf8(&solver_stdout)
                    .map_err(|_| app_error("solver stdout is not UTF-8"))?;
                let model =
                    SatModel::parse(model_text, formula.cnf.names.len()).map_err(app_error)?;
                let candidate = formula.decode(&model).map_err(app_error)?;
                write_json(&round_directory.join("candidate.json"), &candidate)?;
                let counterexample = candidate.first_counterexample().map_err(app_error)?;
                write_json(
                    &round_directory.join("replay.json"),
                    &serde_json::json!({
                        "exhaustive_assignments": 1u64 << (2 * operand_bits),
                        "counterexample": counterexample,
                    }),
                )?;
                if let Some(counterexample) = counterexample {
                    if !samples.contains(&counterexample.packed_assignment) {
                        samples.push(counterexample.packed_assignment);
                        samples.sort_unstable();
                    } else {
                        return Err(app_error("repeated CEGIS counterexample"));
                    }
                    rounds.push(serde_json::json!({
                        "round": round,
                        "formula_sha256": formula_sha256,
                        "solver": solver_call,
                        "status": "COUNTEREXAMPLE",
                        "counterexample": counterexample,
                    }));
                    continue;
                }
                let mut meter = Meter::new(Limits::default());
                let report = candidate.lower_strict(&mut meter)?;
                write_json(&round_directory.join("strict-report.json"), &report)?;
                rounds.push(serde_json::json!({
                    "round": round,
                    "formula_sha256": formula_sha256,
                    "solver": solver_call,
                    "status": "SAT_REPLAYED",
                    "strict_report": report,
                }));
                let summary = serde_json::json!({
                    "schema": "isogeny-labs/btms1-cell/v1",
                    "operand_bits": operand_bits,
                    "width_bound": width_bound,
                    "status": "SAT",
                    "rounds": rounds,
                    "final_assignments": samples,
                });
                write_json(&output_directory.join("cell.json"), &summary)?;
                println!("{}", serde_json::to_string_pretty(&summary)?);
                return Ok(());
            }
            Some(20) => {
                if !proof_path.is_file() {
                    return Err(app_error("UNSAT result lacks proof"));
                }
                let proof = fs::read(&proof_path)?;
                let proof_control = run_proof_control(
                    &formula_path,
                    &proof_path,
                    &drat_trim,
                    &round_directory.join("proof-control-v3"),
                )?;
                write_json(
                    &round_directory.join("proof-control-v3.json"),
                    &proof_control,
                )?;
                if !proof_control.admitted {
                    return Err(app_error("proof boundary control failed"));
                }
                rounds.push(serde_json::json!({
                    "round": round,
                    "formula_sha256": formula_sha256,
                    "solver": solver_call,
                    "status": "UNSAT_PROOF_CHECKED",
                    "proof_sha256": hex_digest(&proof),
                    "proof_bytes": proof.len(),
                    "proof_control": proof_control,
                }));
                let summary = serde_json::json!({
                    "schema": "isogeny-labs/btms1-cell/v1",
                    "operand_bits": operand_bits,
                    "width_bound": width_bound,
                    "status": "UNSAT",
                    "rounds": rounds,
                    "final_assignments": samples,
                });
                write_json(&output_directory.join("cell.json"), &summary)?;
                println!("{}", serde_json::to_string_pretty(&summary)?);
                return Ok(());
            }
            Some(124) | Some(137) | Some(143) => {
                rounds.push(serde_json::json!({
                    "round": round,
                    "formula_sha256": formula_sha256,
                    "solver": solver_call,
                    "status": "TIMEOUT_OR_RESOURCE",
                    "stderr_sha256": hex_digest(&solver_stderr),
                }));
                let summary = serde_json::json!({
                    "schema": "isogeny-labs/btms1-cell/v1",
                    "operand_bits": operand_bits,
                    "width_bound": width_bound,
                    "status": "TIMEOUT_OR_RESOURCE",
                    "rounds": rounds,
                    "final_assignments": samples,
                });
                write_json(&output_directory.join("cell.json"), &summary)?;
                println!("{}", serde_json::to_string_pretty(&summary)?);
                return Ok(());
            }
            _ => {
                rounds.push(serde_json::json!({
                    "round": round,
                    "formula_sha256": formula_sha256,
                    "solver": solver_call,
                    "status": "INVALID_SOLVER_EXIT",
                    "stderr_sha256": hex_digest(&solver_stderr),
                }));
                let summary = serde_json::json!({
                    "schema": "isogeny-labs/btms1-cell/v1",
                    "operand_bits": operand_bits,
                    "width_bound": width_bound,
                    "status": "INVALID",
                    "rounds": rounds,
                    "final_assignments": samples,
                });
                write_json(&output_directory.join("cell.json"), &summary)?;
                return Err(app_error("invalid solver exit"));
            }
        }
    }
    let summary = serde_json::json!({
        "schema": "isogeny-labs/btms1-cell/v1",
        "operand_bits": operand_bits,
        "width_bound": width_bound,
        "status": "CEGIS_LIMIT",
        "rounds": rounds,
        "final_assignments": samples,
    });
    write_json(&output_directory.join("cell.json"), &summary)?;
    println!("{}", serde_json::to_string_pretty(&summary)?);
    Ok(())
}

fn command_replay(arguments: &[String]) -> AppResult<()> {
    let candidate_path = PathBuf::from(
        arguments
            .get(2)
            .ok_or_else(|| app_error("missing candidate path"))?,
    );
    let report_path = PathBuf::from(
        arguments
            .get(3)
            .ok_or_else(|| app_error("missing report path"))?,
    );
    let candidate = read_candidate(&candidate_path)?;
    if let Some(counterexample) = candidate.first_counterexample().map_err(app_error)? {
        return Err(app_error(format!(
            "candidate failed exhaustive replay: {}",
            serde_json::to_string(&counterexample)?
        )));
    }
    let mut meter = Meter::new(Limits::default());
    let report = candidate.lower_strict(&mut meter)?;
    write_json(&report_path, &report)?;
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}

fn usage() -> &'static str {
    "usage:\n  tensor-multiplier-synth initial <w>\n  tensor-multiplier-synth control <w> <out-dir>\n  tensor-multiplier-synth emit <w> <k> <initial|comma-samples> <out-dir>\n  tensor-multiplier-synth decode <w> <k> <initial|comma-samples> <model> <candidate.json>\n  tensor-multiplier-synth proof-control <formula.cnf> <proof.drat> <toolchain-dir> <out-dir> <source-commit>\n  tensor-multiplier-synth enumerate-cell <w> <k> <SEEDS.json> <toolchain-dir> <out-dir> <source-commit>\n  tensor-multiplier-synth solve-cell <w> <k> <SEEDS.json> <toolchain-dir> <out-dir> <source-commit>\n  tensor-multiplier-synth replay <candidate.json> <strict-report.json>"
}

fn run() -> AppResult<()> {
    let arguments = env::args().collect::<Vec<_>>();
    match arguments.get(1).map(String::as_str) {
        Some("initial") if arguments.len() == 3 => command_initial(&arguments),
        Some("control") if arguments.len() == 4 => command_control(&arguments),
        Some("emit") if arguments.len() == 6 => command_emit(&arguments),
        Some("decode") if arguments.len() == 7 => command_decode(&arguments),
        Some("proof-control") if arguments.len() == 7 => command_proof_control(&arguments),
        Some("enumerate-cell") if arguments.len() == 8 => command_enumerate_cell(&arguments),
        Some("solve-cell") if arguments.len() == 8 => command_solve_cell(&arguments),
        Some("replay") if arguments.len() == 4 => command_replay(&arguments),
        _ => Err(app_error(usage())),
    }
}

fn main() {
    if let Err(error) = run() {
        eprintln!("tensor-multiplier-synth: {error}");
        std::process::exit(2);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gate_truth_tables_match_named_operations() {
        let expected = [
            0x0000, 0x0001, 0x0001, 0x0008, 0x000e, 0x0006, 0x0096, 0x00e8,
        ];
        for (operation, expected) in GateOp::ALL.into_iter().zip(expected) {
            assert_eq!(operation.truth_table(), expected, "{}", operation.name());
        }
    }

    #[test]
    fn initial_assignments_are_sorted_unique_and_bounded() {
        for operand_bits in 1..=4 {
            let assignments = initial_assignments(operand_bits).unwrap();
            assert!(assignments.windows(2).all(|pair| pair[0] < pair[1]));
            assert!(assignments
                .iter()
                .all(|assignment| *assignment < 1u64 << (2 * operand_bits)));
            assert!(assignments.contains(&0));
            assert!(assignments.contains(&((1u64 << (2 * operand_bits)) - 1)));
        }
    }

    #[test]
    fn registered_controls_replay_exhaustively() {
        for operand_bits in 1..=4 {
            let candidate = registered_control(operand_bits).unwrap();
            assert_eq!(candidate.first_counterexample().unwrap(), None);
            assert_eq!(candidate.slots.len(), gate_slots(operand_bits).unwrap());
        }
    }

    #[test]
    fn output_mutation_is_detected() {
        let mut candidate = registered_control(3).unwrap();
        candidate.outputs.swap(0, 1);
        let counterexample = candidate.first_counterexample().unwrap().unwrap();
        assert_ne!(
            counterexample.actual_product,
            counterexample.expected_product
        );
    }

    #[test]
    fn formula_emission_is_byte_deterministic() {
        let samples = initial_assignments(2).unwrap();
        let first = EncodedFormula::build(2, 8, samples.clone()).unwrap();
        let second = EncodedFormula::build(2, 8, samples).unwrap();
        assert_eq!(first.cnf_bytes(), second.cnf_bytes());
        assert_eq!(
            serde_json::to_vec(&first.manifest()).unwrap(),
            serde_json::to_vec(&second.manifest()).unwrap()
        );
    }

    #[test]
    fn circuit_blocker_excludes_only_complete_selected_circuit() {
        let formula = EncodedFormula::build(1, 2, vec![0, 1, 2, 3]).unwrap();
        let mut values = vec![Some(false); formula.cnf.names.len() + 1];
        for choices in formula.op.iter().chain(
            formula
                .selectors
                .iter()
                .flat_map(|slot| slot.iter())
                .chain(formula.outputs.iter()),
        ) {
            values[choices[0] as usize] = Some(true);
        }
        let model = SatModel { values };
        let blocker = formula.circuit_blocking_clause(&model).unwrap();
        assert_eq!(blocker.len(), 6);
        assert!(blocker
            .iter()
            .all(|literal| model.literal(*literal) == Some(false)));
        assert!(blocker.iter().all(|literal| *literal < 0));
        assert!(blocker.iter().all(|literal| {
            let name = &formula.cnf.names[literal.unsigned_abs() as usize - 1];
            name.starts_with("slot/") || name.starts_with("output/")
        }));
    }

    #[test]
    fn strict_score_uses_frozen_lexicographic_order() {
        let mut meter = Meter::new(Limits::default());
        let control = registered_control(2)
            .unwrap()
            .lower_strict(&mut meter)
            .unwrap();
        let mut candidate = control.clone();
        assert_eq!(
            compare_strict_reports(&candidate, &control),
            Ordering::Equal
        );
        candidate.strict_width += 1;
        candidate.strict_log2_table_operations = 0.0;
        assert_eq!(
            compare_strict_reports(&candidate, &control),
            Ordering::Greater
        );
    }

    #[test]
    fn solver_seed_derivation_matches_independent_vector() {
        let manifest = SeedManifest {
            master_seed_hex: "50aeee18a1db076a905d23a72acb222a7f33b06dd4c1f9d055f5ef3a39f5da10"
                .into(),
        };
        let seed = derive_seed(&manifest, "btms1/cadical/training", &[1, 2, 0, 0]).unwrap();
        assert_eq!(
            seed.digest_hex,
            "89f0be03cca98fc1554acb40e2b66f0a7855f3e92e2f99aec63986c15c2354d0"
        );
        assert_eq!(seed.raw_u64_le, 13_947_553_264_690_983_049);
        assert_eq!(seed.cadical_seed, 690_983_050);

        let enumeration = derive_seed(&manifest, "btms1/cadical/training", &[2, 4, 0, 0]).unwrap();
        assert_eq!(
            enumeration.digest_hex,
            "db79f875a0d7eb0f5e0f953f709a81054685b4bcddc8bd48494321e0ce315e3a"
        );
        assert_eq!(enumeration.raw_u64_le, 1_147_247_614_269_880_795);
        assert_eq!(enumeration.cadical_seed, 269_880_796);
    }

    #[test]
    fn proof_prefixes_use_complete_nonempty_text_lines() {
        assert_eq!(
            proof_line_boundaries(b"1 0\n-2 0\n0\n").unwrap(),
            [4, 9, 11]
        );
        assert_eq!(proof_line_boundaries(b"1 0\n0").unwrap(), [4, 5]);
        assert!(proof_line_boundaries(b"").is_err());
        assert!(proof_line_boundaries(b"1 0\n\n0\n").is_err());
        assert!(proof_line_boundaries(b"\xff\n").is_err());
    }

    #[test]
    fn proof_checker_verdict_requires_clean_explicit_status() {
        assert!(checker_accepted(b"s VERIFIED\n", b"", Some(0)));
        assert!(checker_rejected(b"s NOT VERIFIED\n", b"", Some(1)));
        assert!(!checker_accepted(b"s VERIFIED\n", b"", Some(1)));
        assert!(!checker_rejected(b"s NOT VERIFIED\n", b"", Some(0)));
        assert!(!checker_accepted(
            b"s VERIFIED\ns NOT VERIFIED\n",
            b"",
            Some(0)
        ));
        assert!(!checker_rejected(
            b"s VERIFIED\ns NOT VERIFIED\n",
            b"",
            Some(1)
        ));
        assert!(!checker_accepted(b"s VERIFIED\ns VERIFIED\n", b"", Some(0)));
        assert!(!checker_rejected(
            b"s NOT VERIFIED\ns NOT VERIFIED\n",
            b"",
            Some(1)
        ));
        assert!(!checker_accepted(b"", b"", Some(0)));
        assert!(!checker_rejected(b"", b"", Some(1)));
    }

    #[test]
    fn malformed_orders_are_rejected() {
        let mut candidate = registered_control(2).unwrap();
        candidate.shared_order[1] = candidate.shared_order[0];
        assert!(candidate.validate().is_err());
    }

    #[test]
    fn strict_control_roundtrips_canonical_ir() {
        let candidate = registered_control(2).unwrap();
        let mut meter = Meter::new(Limits::default());
        let report = candidate.lower_strict(&mut meter).unwrap();
        assert!(report.canonical_roundtrip);
        assert_eq!(
            report.shared_width,
            width_of_order(&candidate.shared_graph().unwrap(), &candidate.shared_order).unwrap()
        );
    }
}
