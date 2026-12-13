use crate::ir::{ARITY, JET_DIMENSION};
use crate::system::SparseSystem;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::fmt::Write as _;

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum Encoding {
    SupportMask,
    OrderedSelectors,
}

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum MuxStyle {
    Balanced,
    Linear,
}

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum SumStyle {
    Balanced,
    LeftFold,
}

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum ArithmeticStyle {
    Inline,
    Ssa,
}

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum CardinalityStyle {
    SequentialCounter,
    Totalizer,
}

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum Backend {
    QfffGb,
    QfffSplit,
    QfbvMersenneCadical,
}

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Rewrite {
    pub encoding: Encoding,
    pub mux: MuxStyle,
    pub sum: SumStyle,
    pub arithmetic: ArithmeticStyle,
    pub cardinality: CardinalityStyle,
    pub backend: Backend,
}

#[derive(Clone, Debug, Default, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ForbiddenCounters {
    pub scalar_labels: u64,
    pub planted_supports: u64,
    pub pair_tables: u64,
    pub triple_tables: u64,
    pub truth_sets: u64,
    pub candidate_assignment_enumerations: u64,
}

#[derive(Clone, Debug, Default, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct QueryStatistics {
    pub semantic_boolean_variables: usize,
    pub boolean_variables: usize,
    pub field_variables: usize,
    /// Selector-dependent public-coordinate expressions (mux outputs).
    pub functional_variables: usize,
    /// Top-level SMT assertions in the initial formula.
    pub assertions: usize,
    pub cardinality_gates: usize,
    pub additions: usize,
    pub constant_multiplications: usize,
    pub variable_multiplications: usize,
    pub zero_tests: usize,
    pub mux_depth: usize,
    pub arithmetic_depth: usize,
    /// Conservative source-IR evaluation bound, in field-sized words.
    pub estimated_peak_live_field_words: usize,
    pub blocked_supports: usize,
    pub formula_bytes: usize,
    pub formula_sha256: String,
    pub forbidden: ForbiddenCounters,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct EmittedQuery {
    pub text: String,
    pub model_names: Vec<String>,
    pub statistics: QueryStatistics,
}

#[derive(Clone, Copy)]
enum Dialect {
    FiniteField { p: u64 },
    BitVector { bits: usize, p: u64 },
}

impl Dialect {
    fn sort(self) -> String {
        match self {
            Self::FiniteField { .. } => "F".into(),
            Self::BitVector { bits, .. } => format!("(_ BitVec {bits})"),
        }
    }

    fn constant(self, value: u64) -> String {
        match self {
            Self::FiniteField { p } => format!("(as ff{} F)", value % p),
            Self::BitVector { bits, p } => format!("(_ bv{} {bits})", value % p),
        }
    }

    fn add(self, left: &str, right: &str) -> String {
        match self {
            Self::FiniteField { .. } => format!("(ff.add {left} {right})"),
            Self::BitVector { .. } => format!("(fp.add {left} {right})"),
        }
    }

    fn multiply(self, left: &str, right: &str) -> String {
        match self {
            Self::FiniteField { .. } => format!("(ff.mul {left} {right})"),
            Self::BitVector { .. } => format!("(fp.mul {left} {right})"),
        }
    }
}

struct EmitContext {
    output: String,
    dialect: Dialect,
    arithmetic: ArithmeticStyle,
    next_bool: usize,
    next_field: usize,
    statistics: QueryStatistics,
}

impl EmitContext {
    fn declare_bool_expr(&mut self, expression: &str) -> String {
        let name = format!("card{}", self.next_bool);
        self.next_bool += 1;
        writeln!(self.output, "(declare-const {name} Bool)").unwrap();
        writeln!(self.output, "(assert (= {name} {expression}))").unwrap();
        self.statistics.boolean_variables += 1;
        self.statistics.cardinality_gates += 1;
        name
    }

    fn field_wire(&mut self, expression: String) -> String {
        if self.arithmetic == ArithmeticStyle::Inline {
            return expression;
        }
        let name = format!("f{}", self.next_field);
        self.next_field += 1;
        writeln!(
            self.output,
            "(declare-const {name} {})",
            self.dialect.sort()
        )
        .unwrap();
        writeln!(self.output, "(assert (= {name} {expression}))").unwrap();
        self.statistics.field_variables += 1;
        name
    }

    fn product(&mut self, left: &str, right: &str, constant: bool) -> String {
        if constant {
            self.statistics.constant_multiplications += 1;
        } else {
            self.statistics.variable_multiplications += 1;
        }
        let expression = self.dialect.multiply(left, right);
        self.field_wire(expression)
    }

    fn sum(&mut self, terms: &[String], style: SumStyle) -> String {
        assert!(!terms.is_empty());
        if terms.len() == 1 {
            return terms[0].clone();
        }
        self.statistics.additions += terms.len() - 1;
        match style {
            SumStyle::LeftFold => {
                let mut value = terms[0].clone();
                for term in &terms[1..] {
                    value = self.field_wire(self.dialect.add(&value, term));
                }
                value
            }
            SumStyle::Balanced => self.balanced_sum(terms),
        }
    }

    fn balanced_sum(&mut self, terms: &[String]) -> String {
        if terms.len() == 1 {
            return terms[0].clone();
        }
        let middle = terms.len() / 2;
        let left = self.balanced_sum(&terms[..middle]);
        let right = self.balanced_sum(&terms[middle..]);
        self.field_wire(self.dialect.add(&left, &right))
    }
}

pub fn all_rewrites() -> Vec<Rewrite> {
    let mut rewrites = Vec::new();
    for backend in [
        Backend::QfffGb,
        Backend::QfffSplit,
        Backend::QfbvMersenneCadical,
    ] {
        for sum in [SumStyle::Balanced, SumStyle::LeftFold] {
            for arithmetic in [ArithmeticStyle::Inline, ArithmeticStyle::Ssa] {
                for cardinality in [
                    CardinalityStyle::SequentialCounter,
                    CardinalityStyle::Totalizer,
                ] {
                    rewrites.push(Rewrite {
                        encoding: Encoding::SupportMask,
                        mux: MuxStyle::Balanced,
                        sum,
                        arithmetic,
                        cardinality,
                        backend,
                    });
                }
                for mux in [MuxStyle::Balanced, MuxStyle::Linear] {
                    rewrites.push(Rewrite {
                        encoding: Encoding::OrderedSelectors,
                        mux,
                        sum,
                        arithmetic,
                        cardinality: CardinalityStyle::SequentialCounter,
                        backend,
                    });
                }
            }
        }
    }
    rewrites
}

pub fn emit_query(
    system: &SparseSystem,
    rewrite: Rewrite,
    blocked_supports: &[[usize; ARITY]],
) -> Result<EmittedQuery, String> {
    system.validate()?;
    for support in blocked_supports {
        crate::ir::validate_support(system.rows.len(), support)?;
    }
    let dialect = dialect(system.p, rewrite.backend)?;
    let mut context = EmitContext {
        output: String::new(),
        dialect,
        arithmetic: rewrite.arithmetic,
        next_bool: 0,
        next_field: 0,
        statistics: QueryStatistics::default(),
    };
    emit_prelude(&mut context.output, dialect, rewrite.backend)?;
    let model_names = match rewrite.encoding {
        Encoding::SupportMask => emit_support_mask(&mut context, system, rewrite)?,
        Encoding::OrderedSelectors => emit_ordered(&mut context, system, rewrite)?,
    };
    for support in blocked_supports {
        writeln!(
            context.output,
            "{}",
            blocking_assertion(system.rows.len(), rewrite.encoding, support)?
        )
        .unwrap();
    }
    context.statistics.blocked_supports = blocked_supports.len();
    context.statistics.assertions = context
        .output
        .lines()
        .filter(|line| line.starts_with("(assert "))
        .count();
    context.statistics.estimated_peak_live_field_words =
        estimated_peak_live_field_words(system, rewrite, &context.statistics);
    context.statistics.formula_bytes = context.output.len();
    context.statistics.formula_sha256 = format!("{:x}", Sha256::digest(context.output.as_bytes()));
    Ok(EmittedQuery {
        text: context.output,
        model_names,
        statistics: context.statistics,
    })
}

fn dialect(p: u64, backend: Backend) -> Result<Dialect, String> {
    match backend {
        Backend::QfffGb | Backend::QfffSplit => Ok(Dialect::FiniteField { p }),
        Backend::QfbvMersenneCadical => {
            let plus_one = p.checked_add(1).ok_or("field modulus overflow")?;
            if !plus_one.is_power_of_two() {
                return Err("bit-vector backend requires a Mersenne prime".into());
            }
            Ok(Dialect::BitVector {
                bits: plus_one.trailing_zeros() as usize,
                p,
            })
        }
    }
}

fn emit_support_mask(
    context: &mut EmitContext,
    system: &SparseSystem,
    rewrite: Rewrite,
) -> Result<Vec<String>, String> {
    let sort = context.dialect.sort();
    let zero = context.dialect.constant(0);
    let mut model_names = Vec::with_capacity(system.rows.len());
    let mut coefficients = Vec::with_capacity(system.rows.len());
    for index in 0..system.rows.len() {
        let active = format!("z{index}");
        let coefficient = format!("c{index}");
        writeln!(context.output, "(declare-const {active} Bool)").unwrap();
        writeln!(context.output, "(declare-const {coefficient} {sort})").unwrap();
        emit_canonical_bv(context, &coefficient);
        writeln!(
            context.output,
            "(assert (= {active} (not (= {coefficient} {zero}))))"
        )
        .unwrap();
        context.statistics.zero_tests += 1;
        context.statistics.boolean_variables += 1;
        context.statistics.field_variables += 1;
        model_names.push(active);
        coefficients.push(coefficient);
    }
    context.statistics.semantic_boolean_variables = system.rows.len();
    emit_cardinality(context, &model_names, rewrite.cardinality, ARITY)?;
    for column in 0..JET_DIMENSION {
        let mut terms = Vec::new();
        for (index, coefficient) in coefficients.iter().enumerate() {
            let value = system.rows[index].0[column];
            if value == 0 {
                continue;
            }
            if value == 1 {
                terms.push(coefficient.clone());
            } else {
                let constant = context.dialect.constant(value);
                terms.push(context.product(coefficient, &constant, true));
            }
        }
        if terms.is_empty() {
            terms.push(zero.clone());
        }
        let sum = context.sum(&terms, rewrite.sum);
        writeln!(
            context.output,
            "(assert (= {sum} {}))",
            context.dialect.constant(system.target.0[column])
        )
        .unwrap();
    }
    context.statistics.arithmetic_depth = match rewrite.sum {
        SumStyle::Balanced => {
            usize::BITS as usize - system.rows.len().saturating_sub(1).leading_zeros() as usize
        }
        SumStyle::LeftFold => system.rows.len().saturating_sub(1),
    } + 1;
    Ok(model_names)
}

fn emit_ordered(
    context: &mut EmitContext,
    system: &SparseSystem,
    rewrite: Rewrite,
) -> Result<Vec<String>, String> {
    let bits = index_bits(system.rows.len());
    let sort = context.dialect.sort();
    let zero = context.dialect.constant(0);
    let mut model_names = Vec::new();
    let mut coefficients = Vec::new();
    for slot in 0..ARITY {
        for bit in 0..bits {
            let name = format!("s{slot}b{bit}");
            writeln!(context.output, "(declare-const {name} Bool)").unwrap();
            context.statistics.boolean_variables += 1;
            model_names.push(name);
        }
        writeln!(
            context.output,
            "(assert {})",
            range_predicate(&format!("s{slot}b"), bits, system.rows.len())
        )
        .unwrap();
        let coefficient = format!("c{slot}");
        writeln!(context.output, "(declare-const {coefficient} {sort})").unwrap();
        emit_canonical_bv(context, &coefficient);
        writeln!(context.output, "(assert (not (= {coefficient} {zero})))").unwrap();
        context.statistics.zero_tests += 1;
        context.statistics.field_variables += 1;
        coefficients.push(coefficient);
    }
    context.statistics.semantic_boolean_variables = ARITY * bits;
    for slot in 0..ARITY - 1 {
        writeln!(
            context.output,
            "(assert {})",
            less_than_bits(&format!("s{slot}b"), &format!("s{}b", slot + 1), bits)
        )
        .unwrap();
    }
    for column in 0..JET_DIMENSION {
        let values = system
            .rows
            .iter()
            .map(|row| row.0[column])
            .collect::<Vec<_>>();
        let mut terms = Vec::with_capacity(ARITY);
        for (slot, coefficient) in coefficients.iter().enumerate() {
            if values.iter().all(|&value| value == values[0]) {
                match values[0] {
                    0 => terms.push(zero.clone()),
                    1 => terms.push(coefficient.clone()),
                    value => {
                        let constant = context.dialect.constant(value);
                        terms.push(context.product(coefficient, &constant, true));
                    }
                }
            } else {
                let mux = mux_expression(
                    &format!("s{slot}b"),
                    bits,
                    &values,
                    rewrite.mux,
                    context.dialect,
                );
                context.statistics.functional_variables += 1;
                terms.push(context.product(coefficient, &mux, false));
            }
        }
        let sum = context.sum(&terms, rewrite.sum);
        writeln!(
            context.output,
            "(assert (= {sum} {}))",
            context.dialect.constant(system.target.0[column])
        )
        .unwrap();
    }
    context.statistics.mux_depth = match rewrite.mux {
        MuxStyle::Balanced => bits,
        MuxStyle::Linear => system.rows.len().saturating_sub(1),
    };
    context.statistics.arithmetic_depth = match rewrite.sum {
        SumStyle::Balanced => 4,
        SumStyle::LeftFold => ARITY,
    };
    Ok(model_names)
}

fn estimated_peak_live_field_words(
    system: &SparseSystem,
    rewrite: Rewrite,
    statistics: &QueryStatistics,
) -> usize {
    if rewrite.arithmetic == ArithmeticStyle::Ssa {
        return statistics.field_variables;
    }
    let persistent_witnesses = match rewrite.encoding {
        Encoding::SupportMask => system.rows.len(),
        Encoding::OrderedSelectors => ARITY,
    };
    let summed_terms = match rewrite.encoding {
        Encoding::SupportMask => system.rows.len(),
        Encoding::OrderedSelectors => ARITY,
    };
    let contraction_words = match rewrite.sum {
        SumStyle::Balanced => {
            usize::BITS as usize - summed_terms.saturating_sub(1).leading_zeros() as usize + 1
        }
        SumStyle::LeftFold => 2,
    };
    let selected_coordinate_words = usize::from(rewrite.encoding == Encoding::OrderedSelectors);
    persistent_witnesses + contraction_words + selected_coordinate_words
}

fn emit_canonical_bv(context: &mut EmitContext, name: &str) {
    if let Dialect::BitVector { bits, p } = context.dialect {
        writeln!(context.output, "(assert (not (= {name} (_ bv{p} {bits}))))").unwrap();
    }
}

fn emit_cardinality(
    context: &mut EmitContext,
    inputs: &[String],
    style: CardinalityStyle,
    target: usize,
) -> Result<(), String> {
    if inputs.len() < target {
        return Err("cardinality target exceeds input count".into());
    }
    match style {
        CardinalityStyle::SequentialCounter => {
            let mut previous = vec!["true".to_string()];
            previous.resize(target + 1, "false".to_string());
            for input in inputs {
                let mut next = Vec::with_capacity(target + 1);
                for count in 0..=target {
                    let expression = if count == 0 {
                        format!("(and {} (not {input}))", previous[0])
                    } else {
                        format!(
                            "(or (and {} (not {input})) (and {} {input}))",
                            previous[count],
                            previous[count - 1]
                        )
                    };
                    next.push(context.declare_bool_expr(&expression));
                }
                previous = next;
            }
            writeln!(context.output, "(assert {})", previous[target]).unwrap();
        }
        CardinalityStyle::Totalizer => {
            let root = totalizer(context, inputs);
            if root.len() < target {
                return Err("totalizer root is narrower than target".into());
            }
            writeln!(context.output, "(assert {})", root[target - 1]).unwrap();
            if root.len() > target {
                writeln!(context.output, "(assert (not {}))", root[target]).unwrap();
            }
        }
    }
    Ok(())
}

fn totalizer(context: &mut EmitContext, inputs: &[String]) -> Vec<String> {
    if inputs.len() == 1 {
        return vec![inputs[0].clone()];
    }
    let middle = inputs.len() / 2;
    let left = totalizer(context, &inputs[..middle]);
    let right = totalizer(context, &inputs[middle..]);
    let width = (left.len() + right.len()).min(ARITY + 1);
    let mut result = Vec::with_capacity(width);
    for threshold in 1..=width {
        let mut terms = Vec::new();
        for left_count in 0..=threshold {
            let right_count = threshold - left_count;
            if left_count > left.len() || right_count > right.len() {
                continue;
            }
            let left_term = if left_count == 0 {
                "true".to_string()
            } else {
                left[left_count - 1].clone()
            };
            let right_term = if right_count == 0 {
                "true".to_string()
            } else {
                right[right_count - 1].clone()
            };
            terms.push(format!("(and {left_term} {right_term})"));
        }
        let expression = format!("(or {})", terms.join(" "));
        result.push(context.declare_bool_expr(&expression));
    }
    result
}

fn emit_prelude(output: &mut String, dialect: Dialect, backend: Backend) -> Result<(), String> {
    match dialect {
        Dialect::FiniteField { p } => {
            writeln!(output, "(set-logic QF_FF)").unwrap();
            writeln!(output, "(set-option :produce-models true)").unwrap();
            writeln!(output, "(define-sort F () (_ FiniteField {p}))").unwrap();
            writeln!(output, "; finite-field arm: {backend:?}").unwrap();
        }
        Dialect::BitVector { bits, p } => {
            let top = bits - 1;
            let wide_top = 2 * bits - 1;
            writeln!(output, "(set-logic QF_BV)").unwrap();
            writeln!(output, "(set-option :produce-models true)").unwrap();
            writeln!(output, "(define-fun fp.add ((x (_ BitVec {bits})) (y (_ BitVec {bits}))) (_ BitVec {bits})").unwrap();
            writeln!(
                output,
                "  (let ((s (bvadd ((_ zero_extend 1) x) ((_ zero_extend 1) y))))"
            )
            .unwrap();
            writeln!(output, "    (let ((r (bvadd ((_ zero_extend 1) ((_ extract {top} 0) s)) ((_ zero_extend {bits}) ((_ extract {bits} {bits}) s)))))").unwrap();
            writeln!(output, "      (ite (= ((_ extract {top} 0) r) (_ bv{p} {bits})) (_ bv0 {bits}) ((_ extract {top} 0) r)))))").unwrap();
            writeln!(output, "(define-fun fp.mul ((x (_ BitVec {bits})) (y (_ BitVec {bits}))) (_ BitVec {bits})").unwrap();
            writeln!(
                output,
                "  (let ((m (bvmul ((_ zero_extend {bits}) x) ((_ zero_extend {bits}) y))))"
            )
            .unwrap();
            writeln!(output, "    (let ((s (bvadd ((_ zero_extend 1) ((_ extract {top} 0) m)) ((_ zero_extend 1) ((_ extract {wide_top} {bits}) m)))))").unwrap();
            writeln!(output, "      (let ((r (bvadd ((_ zero_extend 1) ((_ extract {top} 0) s)) ((_ zero_extend {bits}) ((_ extract {bits} {bits}) s)))))").unwrap();
            writeln!(output, "        (ite (= ((_ extract {top} 0) r) (_ bv{p} {bits})) (_ bv0 {bits}) ((_ extract {top} 0) r))))))").unwrap();
        }
    }
    Ok(())
}

pub fn blocking_assertion(
    size: usize,
    encoding: Encoding,
    support: &[usize; ARITY],
) -> Result<String, String> {
    crate::ir::validate_support(size, support)?;
    Ok(match encoding {
        Encoding::SupportMask => format!(
            "(assert (not (and {})))",
            support
                .iter()
                .map(|index| format!("z{index}"))
                .collect::<Vec<_>>()
                .join(" ")
        ),
        Encoding::OrderedSelectors => {
            let bits = index_bits(size);
            format!(
                "(assert (not (and {})))",
                support
                    .iter()
                    .enumerate()
                    .map(|(slot, &index)| index_pattern(&format!("s{slot}b"), bits, index))
                    .collect::<Vec<_>>()
                    .join(" ")
            )
        }
    })
}

pub fn index_bits(length: usize) -> usize {
    usize::BITS as usize - length.saturating_sub(1).leading_zeros() as usize
}

fn index_pattern(prefix: &str, bits: usize, value: usize) -> String {
    let terms = (0..bits)
        .map(|bit| {
            let name = format!("{prefix}{bit}");
            if value >> bit & 1 == 1 {
                name
            } else {
                format!("(not {name})")
            }
        })
        .collect::<Vec<_>>();
    format!("(and {})", terms.join(" "))
}

fn range_predicate(prefix: &str, bits: usize, length: usize) -> String {
    if length == 1 << bits {
        return "true".into();
    }
    format!(
        "(or {})",
        (0..length)
            .map(|value| index_pattern(prefix, bits, value))
            .collect::<Vec<_>>()
            .join(" ")
    )
}

fn less_than_bits(left: &str, right: &str, bits: usize) -> String {
    let terms = (0..bits)
        .rev()
        .map(|pivot| {
            let mut factors = (pivot + 1..bits)
                .map(|bit| format!("(= {left}{bit} {right}{bit})"))
                .collect::<Vec<_>>();
            factors.push(format!("(not {left}{pivot})"));
            factors.push(format!("{right}{pivot}"));
            format!("(and {})", factors.join(" "))
        })
        .collect::<Vec<_>>();
    format!("(or {})", terms.join(" "))
}

fn mux_expression(
    prefix: &str,
    bits: usize,
    values: &[u64],
    style: MuxStyle,
    dialect: Dialect,
) -> String {
    match style {
        MuxStyle::Linear => {
            let mut expression = dialect.constant(*values.last().unwrap());
            for index in (0..values.len().saturating_sub(1)).rev() {
                expression = format!(
                    "(ite {} {} {expression})",
                    index_pattern(prefix, bits, index),
                    dialect.constant(values[index])
                );
            }
            expression
        }
        MuxStyle::Balanced => {
            let target = 1 << bits;
            let mut padded = values.to_vec();
            padded.resize(target, *values.last().unwrap());
            balanced_mux(prefix, bits, &padded, dialect)
        }
    }
}

fn balanced_mux(prefix: &str, bits: usize, values: &[u64], dialect: Dialect) -> String {
    if values.len() == 1 {
        return dialect.constant(values[0]);
    }
    let half = values.len() / 2;
    let bit = bits - 1;
    format!(
        "(ite {prefix}{bit} {} {})",
        balanced_mux(prefix, bits - 1, &values[half..], dialect),
        balanced_mux(prefix, bits - 1, &values[..half], dialect)
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fixture::prime31_query;
    use crate::ir::QueryClass;
    use crate::system::system_from_query;

    #[test]
    fn every_rewrite_emits_without_forbidden_inputs() {
        let system = system_from_query(&prime31_query(8, QueryClass::Positive).unwrap()).unwrap();
        let rewrites = all_rewrites();
        assert_eq!(rewrites.len(), 48);
        for rewrite in rewrites {
            let emitted = emit_query(&system, rewrite, &[]).unwrap();
            assert!(!emitted.text.is_empty());
            assert_eq!(emitted.statistics.forbidden, ForbiddenCounters::default());
            assert_eq!(
                emitted.model_names.len(),
                emitted.statistics.semantic_boolean_variables
            );
        }
    }

    #[test]
    fn support_blocks_name_only_semantic_variables() {
        let support = [0, 1, 2, 4, 5, 7];
        let mask = blocking_assertion(8, Encoding::SupportMask, &support).unwrap();
        assert!(mask.contains("z0"));
        assert!(!mask.contains("c0"));
        let ordered = blocking_assertion(8, Encoding::OrderedSelectors, &support).unwrap();
        assert!(ordered.contains("s0b"));
        assert!(!ordered.contains("c0"));
    }
}
