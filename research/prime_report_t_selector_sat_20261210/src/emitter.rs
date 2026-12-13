use crate::ir::{index_bits, ReportTSpec};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::fmt::Write as _;

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum MuxStyle {
    Balanced,
    Linear,
}

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum ArithmeticStyle {
    Inline,
    Ssa,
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
    pub mux: MuxStyle,
    pub arithmetic: ArithmeticStyle,
    pub share_dickson_denominator_square: bool,
    pub backend: Backend,
}

#[derive(Clone, Debug, Default, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ForbiddenCounters {
    pub secret_scalars: u64,
    pub planted_indices: u64,
    pub pair_table_entries: u64,
    pub half_table_entries: u64,
    pub truth_labels: u64,
    pub complete_assignments_enumerated: u64,
    pub solver_feedback_inputs: u64,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct QueryStatistics {
    pub semantic_index_bits: usize,
    pub boolean_variables: usize,
    pub field_variables: usize,
    pub arithmetic_nodes: usize,
    pub additions: usize,
    pub subtractions: usize,
    pub multiplications: usize,
    pub conditional_nodes: usize,
    pub maximum_multiplication_depth: usize,
    pub maximum_algebraic_degree: usize,
    pub mux_depth: usize,
    pub blocked_pairs: usize,
    pub formula_bytes: usize,
    pub formula_sha256: String,
    pub forbidden: ForbiddenCounters,
}

#[derive(Clone, Debug)]
pub struct EmittedQuery {
    pub text: String,
    pub statistics: QueryStatistics,
    pub model_names: Vec<String>,
}

#[derive(Clone, Debug)]
enum NodeKind {
    Input(String),
    Constant(u64),
    Add(usize, usize),
    Subtract(usize, usize),
    Multiply(usize, usize),
    Ite(String, usize, usize),
}

#[derive(Clone, Debug)]
struct Node {
    kind: NodeKind,
    multiplication_depth: usize,
    algebraic_degree: usize,
}

#[derive(Default)]
struct FieldDag {
    nodes: Vec<Node>,
    additions: usize,
    subtractions: usize,
    multiplications: usize,
    conditionals: usize,
}

impl FieldDag {
    fn input(&mut self, expression: impl Into<String>) -> usize {
        self.push(NodeKind::Input(expression.into()), 0, 1)
    }

    fn constant(&mut self, value: u64) -> usize {
        self.push(NodeKind::Constant(value), 0, 0)
    }

    fn add(&mut self, left: usize, right: usize) -> usize {
        self.additions += 1;
        self.binary(NodeKind::Add(left, right), left, right, false)
    }

    fn subtract(&mut self, left: usize, right: usize) -> usize {
        self.subtractions += 1;
        self.binary(NodeKind::Subtract(left, right), left, right, false)
    }

    fn multiply(&mut self, left: usize, right: usize) -> usize {
        self.multiplications += 1;
        self.binary(NodeKind::Multiply(left, right), left, right, true)
    }

    fn ite(&mut self, condition: impl Into<String>, yes: usize, no: usize) -> usize {
        self.conditionals += 1;
        let depth = self.nodes[yes]
            .multiplication_depth
            .max(self.nodes[no].multiplication_depth);
        let degree = self.nodes[yes]
            .algebraic_degree
            .max(self.nodes[no].algebraic_degree);
        self.push(NodeKind::Ite(condition.into(), yes, no), depth, degree)
    }

    fn binary(&mut self, kind: NodeKind, left: usize, right: usize, multiply: bool) -> usize {
        let depth = self.nodes[left]
            .multiplication_depth
            .max(self.nodes[right].multiplication_depth)
            + usize::from(multiply);
        let degree = if multiply {
            self.nodes[left].algebraic_degree + self.nodes[right].algebraic_degree
        } else {
            self.nodes[left]
                .algebraic_degree
                .max(self.nodes[right].algebraic_degree)
        };
        self.push(kind, depth, degree)
    }

    fn push(
        &mut self,
        kind: NodeKind,
        multiplication_depth: usize,
        algebraic_degree: usize,
    ) -> usize {
        let id = self.nodes.len();
        self.nodes.push(Node {
            kind,
            multiplication_depth,
            algebraic_degree,
        });
        id
    }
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

    fn subtract(self, left: &str, right: &str) -> String {
        match self {
            Self::FiniteField { .. } => format!("(ff.add {left} (ff.neg {right}))"),
            Self::BitVector { .. } => format!("(fp.sub {left} {right})"),
        }
    }

    fn multiply(self, left: &str, right: &str) -> String {
        match self {
            Self::FiniteField { .. } => format!("(ff.mul {left} {right})"),
            Self::BitVector { .. } => format!("(fp.mul {left} {right})"),
        }
    }
}

pub fn emit_query(
    spec: &ReportTSpec,
    rewrite: Rewrite,
    blocked_pairs: &[(usize, usize)],
) -> Result<EmittedQuery, String> {
    emit_query_mode(spec, rewrite, blocked_pairs, true)
}

pub fn emit_incremental_base(spec: &ReportTSpec, rewrite: Rewrite) -> Result<EmittedQuery, String> {
    emit_query_mode(spec, rewrite, &[], false)
}

fn emit_query_mode(
    spec: &ReportTSpec,
    rewrite: Rewrite,
    blocked_pairs: &[(usize, usize)],
    include_commands: bool,
) -> Result<EmittedQuery, String> {
    spec.validate()?;
    for &(left, right) in blocked_pairs {
        if left >= spec.left.len() || right >= spec.right.len() {
            return Err("blocked pair is outside a public list".into());
        }
    }
    let dialect = match rewrite.backend {
        Backend::QfffGb | Backend::QfffSplit => Dialect::FiniteField { p: spec.curve.p },
        Backend::QfbvMersenneCadical => {
            let plus_one = spec
                .curve
                .p
                .checked_add(1)
                .ok_or("field modulus overflow")?;
            if !plus_one.is_power_of_two() {
                return Err("bit-vector backend requires a Mersenne prime".into());
            }
            Dialect::BitVector {
                bits: plus_one.trailing_zeros() as usize,
                p: spec.curve.p,
            }
        }
    };
    let left_bits = index_bits(spec.left.len());
    let right_bits = index_bits(spec.right.len());
    let mut output = String::new();
    emit_prelude(&mut output, dialect, rewrite.backend)?;
    declare_bits(&mut output, "li", left_bits);
    declare_bits(&mut output, "ri", right_bits);
    writeln!(
        output,
        "(assert {})",
        range_predicate("li", left_bits, spec.left.len())
    )
    .unwrap();
    writeln!(
        output,
        "(assert {})",
        range_predicate("ri", right_bits, spec.right.len())
    )
    .unwrap();
    let sort = dialect.sort();
    for name in ["x1", "y1", "x2", "y2"] {
        writeln!(output, "(declare-const {name} {sort})").unwrap();
    }
    let left_x = spec
        .left
        .iter()
        .map(|item| item.point.x)
        .collect::<Vec<_>>();
    let left_y = spec
        .left
        .iter()
        .map(|item| item.point.y)
        .collect::<Vec<_>>();
    let right_x = spec
        .right
        .iter()
        .map(|item| item.point.x)
        .collect::<Vec<_>>();
    let right_y = spec
        .right
        .iter()
        .map(|item| item.point.y)
        .collect::<Vec<_>>();
    for (name, prefix, bits, values) in [
        ("x1", "li", left_bits, &left_x),
        ("y1", "li", left_bits, &left_y),
        ("x2", "ri", right_bits, &right_x),
        ("y2", "ri", right_bits, &right_y),
    ] {
        let expression = mux_expression(prefix, bits, values, rewrite.mux, dialect);
        writeln!(output, "(assert (= {name} {expression}))").unwrap();
    }

    let mut dag = FieldDag::default();
    let x1 = dag.input("x1");
    let y1 = dag.input("y1");
    let x2 = dag.input("x2");
    let y2 = dag.input("y2");
    let two = dag.constant(2);
    let three = dag.constant(3);
    let curve_a = dag.constant(spec.curve.a);
    let same_x = "(= x1 x2)";
    let y_sum = dag.add(y1, y2);
    let tangent_numerator = {
        let x_square = dag.multiply(x1, x1);
        let three_x_square = dag.multiply(three, x_square);
        dag.add(three_x_square, curve_a)
    };
    let secant_numerator = dag.subtract(y2, y1);
    let numerator = dag.ite(same_x, tangent_numerator, secant_numerator);
    let tangent_denominator = dag.multiply(two, y1);
    let secant_denominator = dag.subtract(x2, x1);
    let denominator = dag.ite(same_x, tangent_denominator, secant_denominator);
    let z = dag.multiply(denominator, denominator);
    let numerator_square = dag.multiply(numerator, numerator);
    let x_sum = dag.add(x1, x2);
    let x_sum_z = dag.multiply(x_sum, z);
    let mut n = dag.subtract(numerator_square, x_sum_z);
    let mut h = z;
    for _ in 0..spec.dickson_degree.trailing_zeros() {
        let n_square = dag.multiply(n, n);
        let h_square_for_n = dag.multiply(h, h);
        let h_square = if rewrite.share_dickson_denominator_square {
            h_square_for_n
        } else {
            dag.multiply(h, h)
        };
        let two_h_square = dag.multiply(two, h_square_for_n);
        n = dag.subtract(n_square, two_h_square);
        h = h_square;
    }
    let rendered = render_dag(&dag, dialect, rewrite.arithmetic, &mut output)?;
    let y_sum_expression = &rendered[y_sum];
    let z_expression = &rendered[z];
    let final_n_expression = &rendered[n];
    let zero_literal = dialect.constant(0);
    writeln!(
        output,
        "(assert (not (and {same_x} (= {y_sum_expression} {zero_literal}))))"
    )
    .unwrap();
    writeln!(output, "(assert (not (= {z_expression} {zero_literal})))").unwrap();
    writeln!(output, "(assert (= {final_n_expression} {zero_literal}))").unwrap();
    for &(left, right) in blocked_pairs {
        writeln!(
            output,
            "(assert (not (and {} {})))",
            index_pattern("li", left_bits, left),
            index_pattern("ri", right_bits, right)
        )
        .unwrap();
    }
    let model_names = bit_names("li", left_bits)
        .into_iter()
        .chain(bit_names("ri", right_bits))
        .collect::<Vec<_>>();
    if include_commands {
        writeln!(output, "(check-sat)").unwrap();
        writeln!(output, "(get-value ({}))", model_names.join(" ")).unwrap();
    }

    let formula_sha256 = format!("{:x}", Sha256::digest(output.as_bytes()));
    let maximum_multiplication_depth = dag
        .nodes
        .iter()
        .map(|node| node.multiplication_depth)
        .max()
        .unwrap_or(0);
    let maximum_algebraic_degree = dag
        .nodes
        .iter()
        .map(|node| node.algebraic_degree)
        .max()
        .unwrap_or(0);
    let formula_bytes = output.len();
    Ok(EmittedQuery {
        text: output,
        statistics: QueryStatistics {
            semantic_index_bits: left_bits + right_bits,
            boolean_variables: left_bits + right_bits,
            field_variables: 4 + if rewrite.arithmetic == ArithmeticStyle::Ssa {
                dag.nodes
                    .iter()
                    .filter(|node| !matches!(node.kind, NodeKind::Input(_) | NodeKind::Constant(_)))
                    .count()
            } else {
                0
            },
            arithmetic_nodes: dag.nodes.len(),
            additions: dag.additions,
            subtractions: dag.subtractions,
            multiplications: dag.multiplications,
            conditional_nodes: dag.conditionals,
            maximum_multiplication_depth,
            maximum_algebraic_degree,
            mux_depth: match rewrite.mux {
                MuxStyle::Balanced => left_bits.max(right_bits),
                MuxStyle::Linear => spec.left.len().max(spec.right.len()).saturating_sub(1),
            },
            blocked_pairs: blocked_pairs.len(),
            formula_bytes,
            formula_sha256,
            forbidden: ForbiddenCounters::default(),
        },
        model_names,
    })
}

pub fn blocking_assertion(spec: &ReportTSpec, left: usize, right: usize) -> Result<String, String> {
    if left >= spec.left.len() || right >= spec.right.len() {
        return Err("blocked pair is outside a public list".into());
    }
    Ok(format!(
        "(assert (not (and {} {})))",
        index_pattern("li", index_bits(spec.left.len()), left),
        index_pattern("ri", index_bits(spec.right.len()), right)
    ))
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
            writeln!(output, "(define-fun fp.neg ((x (_ BitVec {bits}))) (_ BitVec {bits}) (ite (= x (_ bv0 {bits})) x (bvsub (_ bv{p} {bits}) x)))").unwrap();
            writeln!(output, "(define-fun fp.sub ((x (_ BitVec {bits})) (y (_ BitVec {bits}))) (_ BitVec {bits}) (fp.add x (fp.neg y)))").unwrap();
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

fn declare_bits(output: &mut String, prefix: &str, count: usize) {
    for name in bit_names(prefix, count) {
        writeln!(output, "(declare-const {name} Bool)").unwrap();
    }
}

fn bit_names(prefix: &str, count: usize) -> Vec<String> {
    (0..count).map(|bit| format!("{prefix}{bit}")).collect()
}

fn index_pattern(prefix: &str, bits: usize, value: usize) -> String {
    if bits == 0 {
        return "true".into();
    }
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

fn mux_expression(
    prefix: &str,
    bits: usize,
    values: &[u64],
    style: MuxStyle,
    dialect: Dialect,
) -> String {
    if bits == 0 {
        return dialect.constant(values[0]);
    }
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

fn render_dag(
    dag: &FieldDag,
    dialect: Dialect,
    style: ArithmeticStyle,
    output: &mut String,
) -> Result<Vec<String>, String> {
    match style {
        ArithmeticStyle::Inline => {
            let mut cache = vec![None; dag.nodes.len()];
            (0..dag.nodes.len())
                .map(|id| render_inline(dag, id, dialect, &mut cache))
                .collect()
        }
        ArithmeticStyle::Ssa => {
            let mut rendered = Vec::with_capacity(dag.nodes.len());
            let sort = dialect.sort();
            for (id, node) in dag.nodes.iter().enumerate() {
                let expression = render_node(node, &rendered, dialect)?;
                match node.kind {
                    NodeKind::Input(_) | NodeKind::Constant(_) => rendered.push(expression),
                    _ => {
                        let name = format!("f{id}");
                        writeln!(output, "(declare-const {name} {sort})").unwrap();
                        writeln!(output, "(assert (= {name} {expression}))").unwrap();
                        rendered.push(name);
                    }
                }
            }
            Ok(rendered)
        }
    }
}

fn render_inline(
    dag: &FieldDag,
    id: usize,
    dialect: Dialect,
    cache: &mut [Option<String>],
) -> Result<String, String> {
    if let Some(expression) = &cache[id] {
        return Ok(expression.clone());
    }
    let expression = match &dag.nodes[id].kind {
        NodeKind::Input(value) => value.clone(),
        NodeKind::Constant(value) => dialect.constant(*value),
        NodeKind::Add(left, right) => dialect.add(
            &render_inline(dag, *left, dialect, cache)?,
            &render_inline(dag, *right, dialect, cache)?,
        ),
        NodeKind::Subtract(left, right) => dialect.subtract(
            &render_inline(dag, *left, dialect, cache)?,
            &render_inline(dag, *right, dialect, cache)?,
        ),
        NodeKind::Multiply(left, right) => dialect.multiply(
            &render_inline(dag, *left, dialect, cache)?,
            &render_inline(dag, *right, dialect, cache)?,
        ),
        NodeKind::Ite(condition, yes, no) => format!(
            "(ite {condition} {} {})",
            render_inline(dag, *yes, dialect, cache)?,
            render_inline(dag, *no, dialect, cache)?
        ),
    };
    cache[id] = Some(expression.clone());
    Ok(expression)
}

fn render_node(node: &Node, rendered: &[String], dialect: Dialect) -> Result<String, String> {
    let get = |id: usize| {
        rendered
            .get(id)
            .cloned()
            .ok_or_else(|| format!("DAG reads node {id} before assignment"))
    };
    Ok(match &node.kind {
        NodeKind::Input(value) => value.clone(),
        NodeKind::Constant(value) => dialect.constant(*value),
        NodeKind::Add(left, right) => dialect.add(&get(*left)?, &get(*right)?),
        NodeKind::Subtract(left, right) => dialect.subtract(&get(*left)?, &get(*right)?),
        NodeKind::Multiply(left, right) => dialect.multiply(&get(*left)?, &get(*right)?),
        NodeKind::Ite(condition, yes, no) => {
            format!("(ite {condition} {} {})", get(*yes)?, get(*no)?)
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fixture::load_f8191_seed0_fixture;
    use std::path::Path;

    const CENSUS: &str = "../m61_dickson_m8_census_20261204/evidence/\
p8191_b32_20261204T0422Z_packed/packed/census.json.gz";

    #[test]
    fn both_backend_families_emit_without_forbidden_inputs() {
        let mut spec = load_f8191_seed0_fixture(Path::new(CENSUS)).unwrap();
        spec.left.truncate(4);
        spec.right.truncate(4);
        for backend in [Backend::QfffGb, Backend::QfbvMersenneCadical] {
            let query = emit_query(
                &spec,
                Rewrite {
                    mux: MuxStyle::Balanced,
                    arithmetic: ArithmeticStyle::Ssa,
                    share_dickson_denominator_square: true,
                    backend,
                },
                &[],
            )
            .unwrap();
            assert_eq!(query.statistics.semantic_index_bits, 4);
            assert_eq!(query.statistics.forbidden, ForbiddenCounters::default());
            assert!(query.text.contains("(check-sat)"));
            assert!(!query.text.contains("truth_pairs"));
            assert_balanced_parentheses(&query.text);
        }
    }

    fn assert_balanced_parentheses(text: &str) {
        let mut balance = 0_i64;
        for character in text.chars() {
            match character {
                '(' => balance += 1,
                ')' => balance -= 1,
                _ => {}
            }
            assert!(balance >= 0, "closing parenthesis precedes its opener");
        }
        assert_eq!(balance, 0, "unclosed parenthesis in emitted SMT-LIB");
    }

    #[test]
    fn blocking_clause_names_only_the_two_indices() {
        let mut spec = load_f8191_seed0_fixture(Path::new(CENSUS)).unwrap();
        spec.left.truncate(4);
        spec.right.truncate(4);
        let query = emit_query(
            &spec,
            Rewrite {
                mux: MuxStyle::Linear,
                arithmetic: ArithmeticStyle::Ssa,
                share_dickson_denominator_square: false,
                backend: Backend::QfffSplit,
            },
            &[(1, 2)],
        )
        .unwrap();
        assert_eq!(query.statistics.blocked_pairs, 1);
        assert!(query
            .text
            .contains("(assert (not (and (and li0 (not li1)) (and (not ri0) ri1))))"));
    }
}
