//! Compact native finite-field encoding of the exact pair-domain predicate.
//!
//! Four public pair domains are represented by one Kummer state each. The
//! candidate emits six field variables and six Boolean infinity flags; field
//! arithmetic remains in cvc5's native `QF_FF` theory and is never bit-blasted.

use crate::algebra::AffinePoint;
use crate::circuit::hex_digest;
use crate::ir::RelationSpec;
use crate::kummer::{semaev_s3, KummerState};
use crate::pair_incremental::{PairDomainSet, PairRecovery};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::fmt::Write as _;

pub const PAIR_QFFF_QUERY_SCHEMA: &str = "prime31.kummer-pair-qfff-query/v1";
pub const PAIR_QFFF_RUN_SCHEMA: &str = "prime31.kummer-pair-qfff-run/v1";

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum PairQfffEncodingKind {
    Product,
    Disjunction,
}

#[derive(Clone, Debug, Default, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct PairQfffForbiddenCounters {
    pub secret_scalars_consumed: u64,
    pub witness_indices_or_signs_consumed_by_solver: u64,
    pub four_slot_entries: u64,
    pub half_table_entries: u64,
    pub complete_selector_assignments_enumerated_by_solver: u64,
    pub hidden_generic_fallbacks: u64,
}

impl PairQfffForbiddenCounters {
    pub fn all_zero(&self) -> bool {
        self == &Self::default()
    }
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct PairQfffStatistics {
    pub field_variables: usize,
    pub boolean_variables: usize,
    pub assertions: usize,
    pub local_kummer_relations: usize,
    pub pair_domain_entries: [usize; 4],
    pub pair_finite_roots: [usize; 4],
    pub pair_infinity_entries: [usize; 4],
    pub product_factors: usize,
    pub maximum_domain_degree: usize,
    pub maximum_product_depth: usize,
    pub domain_disjuncts: usize,
    pub smt_list_nodes: usize,
    pub pair_construction_probes: u64,
    pub pair_point_add_calls: u64,
    pub pair_point_neg_calls: u64,
    pub pair_retained_entry_bytes: usize,
    pub query_bytes: usize,
    pub query_sha256: String,
    pub forbidden: PairQfffForbiddenCounters,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct PairQfffQueryReceipt {
    pub schema: String,
    pub source_commit: String,
    pub arm: String,
    pub encoding: PairQfffEncodingKind,
    pub case_id: String,
    pub target_kind: String,
    pub target_index: usize,
    pub public_target: AffinePoint,
    pub base_size: usize,
    pub field_modulus: u64,
    pub curve_a: u64,
    pub curve_b: u64,
    pub pair_input_sha256: String,
    pub statistics: PairQfffStatistics,
    pub pcc: String,
}

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct PairQfffModel {
    pub pair_states: [KummerState; 4],
    pub hidden_states: [KummerState; 2],
    pub selected_entries: [usize; 4],
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct PairQfffModelCheck {
    pub domain_membership: bool,
    pub kummer_relations: bool,
    pub affine_replay: bool,
    pub recovery: Option<PairRecovery>,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(tag = "status", rename_all = "snake_case")]
pub enum PairQfffParsedOutput {
    Sat { model: PairQfffModel },
    Unsat,
    Unknown,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct PairQfffRunResult {
    pub schema: String,
    pub source_commit: String,
    pub arm: String,
    pub encoding: PairQfffEncodingKind,
    pub case_id: String,
    pub target_kind: String,
    pub target_index: usize,
    pub public_target: AffinePoint,
    pub base_size: usize,
    pub formula_sha256: String,
    pub solver_stdout_sha256: String,
    pub status: String,
    pub model: Option<PairQfffModel>,
    pub recovery: Option<PairRecovery>,
    pub candidate_domain_membership: Option<bool>,
    pub candidate_kummer_relations: Option<bool>,
    pub candidate_affine_replay: Option<bool>,
    pub statistics: PairQfffStatistics,
    pub forbidden: PairQfffForbiddenCounters,
    pub pcc: String,
}

#[derive(Clone, Debug)]
pub struct PairQfffQuery {
    pub text: String,
    pub receipt: PairQfffQueryReceipt,
    domains: PairDomainSet,
}

fn ff(value: u64) -> String {
    format!("(as ff{value} F)")
}

fn balanced_product(factors: &[String]) -> String {
    match factors.len() {
        0 => ff(1),
        1 => factors[0].clone(),
        count => {
            let middle = count / 2;
            format!(
                "(ff.mul {} {})",
                balanced_product(&factors[..middle]),
                balanced_product(&factors[middle..])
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

fn finite_roots(domains: &PairDomainSet, pair: usize) -> Vec<u64> {
    domains.domains[pair]
        .entries
        .iter()
        .filter_map(|entry| (!entry.state.infinity).then_some(entry.state.x))
        .collect()
}

fn domain_assertion(
    domains: &PairDomainSet,
    pair: usize,
    kind: PairQfffEncodingKind,
) -> Result<String, String> {
    let roots = finite_roots(domains, pair);
    let has_infinity = domains.domains[pair]
        .entries
        .iter()
        .any(|entry| entry.state.infinity);
    if roots.is_empty() && !has_infinity {
        return Err(format!("pair domain {pair} is empty"));
    }

    let infinity = format!("(and r{pair}i (= r{pair}x {}))", ff(0));
    let finite = if roots.is_empty() {
        None
    } else {
        let membership = match kind {
            PairQfffEncodingKind::Product => {
                let factors = roots
                    .iter()
                    .map(|root| format!("(fp.sub r{pair}x {})", ff(*root)))
                    .collect::<Vec<_>>();
                format!("(= {} {})", balanced_product(&factors), ff(0))
            }
            PairQfffEncodingKind::Disjunction => {
                let equalities = roots
                    .iter()
                    .map(|root| format!("(= r{pair}x {})", ff(*root)))
                    .collect::<Vec<_>>();
                if equalities.len() == 1 {
                    equalities[0].clone()
                } else {
                    format!("(or {})", equalities.join(" "))
                }
            }
        };
        Some(format!("(and (not r{pair}i) {membership})"))
    };

    let predicate = match (has_infinity, finite) {
        (true, Some(finite)) => format!("(or {infinity} {finite})"),
        (true, None) => infinity,
        (false, Some(finite)) => finite,
        (false, None) => unreachable!("empty domain rejected above"),
    };
    Ok(format!("(assert {predicate})"))
}

fn emit_prelude(relation: &RelationSpec, output: &mut String) {
    let p = relation.curve.p;
    let a = ff(relation.curve.a);
    let two = ff(2);
    let two_b = ff(relation.curve.mul(2, relation.curve.b));
    let four_b = ff(relation.curve.mul(4, relation.curve.b));
    let zero = ff(0);
    writeln!(output, "; generated by prime31-selector-sat pair_qfff").unwrap();
    writeln!(
        output,
        "; exact pair-domain Kummer predicate; no field bit-blast"
    )
    .unwrap();
    writeln!(output, "(set-logic QF_FF)").unwrap();
    writeln!(output, "(set-option :produce-models true)").unwrap();
    writeln!(output, "(define-sort F () (_ FiniteField {p}))").unwrap();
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
}

fn validate_arm(arm: &str, encoding: PairQfffEncodingKind) -> Result<(), String> {
    let expected = match arm {
        "product-gb" | "product-split" => PairQfffEncodingKind::Product,
        "disjunction-split" => PairQfffEncodingKind::Disjunction,
        _ => return Err(format!("unregistered pair-QF_FF arm: {arm}")),
    };
    if expected != encoding {
        return Err(format!("arm {arm} does not match encoding {encoding:?}"));
    }
    Ok(())
}

fn validate_source_commit(source_commit: &str) -> Result<(), String> {
    if source_commit.len() != 40 || !source_commit.bytes().all(|byte| byte.is_ascii_hexdigit()) {
        return Err("source commit must be a full 40-digit hexadecimal revision".into());
    }
    Ok(())
}

impl PairQfffQuery {
    pub fn from_relation(
        relation: &RelationSpec,
        target_kind: &str,
        target_index: usize,
        arm: &str,
        encoding: PairQfffEncodingKind,
        source_commit: &str,
    ) -> Result<Self, String> {
        relation.validate().map_err(|error| error.to_string())?;
        if !matches!(target_kind, "planted" | "natural") {
            return Err("target kind must be planted or natural".into());
        }
        let target_limit = if target_kind == "planted" { 32 } else { 64 };
        if target_index >= target_limit {
            return Err(format!(
                "{target_kind} target index must be below {target_limit}"
            ));
        }
        validate_arm(arm, encoding)?;
        validate_source_commit(source_commit)?;

        let domains = PairDomainSet::from_relation(relation)?;
        let forbidden = PairQfffForbiddenCounters {
            four_slot_entries: domains.four_slot_entries,
            half_table_entries: domains.half_table_entries,
            ..PairQfffForbiddenCounters::default()
        };
        if !forbidden.all_zero() {
            return Err(
                "pair-domain construction crossed a forbidden materialization boundary".into(),
            );
        }

        let mut text = String::new();
        emit_prelude(relation, &mut text);
        for name in ["r0", "r1", "r2", "r3", "u", "v"] {
            writeln!(text, "(declare-const {name}i Bool)").unwrap();
            writeln!(text, "(declare-const {name}x F)").unwrap();
        }
        for pair in 0..4 {
            writeln!(text, "{}", domain_assertion(&domains, pair, encoding)?).unwrap();
        }
        writeln!(text, "(assert (or (not ui) (= ux {})))", ff(0)).unwrap();
        writeln!(text, "(assert (or (not vi) (= vx {})))", ff(0)).unwrap();
        writeln!(text, "(assert (addk r0i r0x r1i r1x ui ux))").unwrap();
        writeln!(text, "(assert (addk r2i r2x r3i r3x vi vx))").unwrap();
        writeln!(
            text,
            "(assert (addk ui ux vi vx false {}))",
            ff(relation.target.x)
        )
        .unwrap();
        writeln!(text, "(check-sat)").unwrap();
        writeln!(
            text,
            "(get-value (r0i r0x r1i r1x r2i r2x r3i r3x ui ux vi vx))"
        )
        .unwrap();

        let pair_domain_entries = std::array::from_fn(|pair| domains.domains[pair].entries.len());
        let pair_finite_roots = std::array::from_fn(|pair| finite_roots(&domains, pair).len());
        let pair_infinity_entries = std::array::from_fn(|pair| {
            domains.domains[pair]
                .entries
                .iter()
                .filter(|entry| entry.state.infinity)
                .count()
        });
        let query_sha256 = hex_digest(text.as_bytes());
        let statistics = PairQfffStatistics {
            field_variables: 6,
            boolean_variables: 6,
            assertions: 9,
            local_kummer_relations: 3,
            pair_domain_entries,
            pair_finite_roots,
            pair_infinity_entries,
            product_factors: if encoding == PairQfffEncodingKind::Product {
                pair_finite_roots.iter().sum()
            } else {
                0
            },
            maximum_domain_degree: if encoding == PairQfffEncodingKind::Product {
                pair_finite_roots.iter().copied().max().unwrap_or(0)
            } else {
                usize::from(pair_domain_entries.iter().any(|entries| *entries != 0))
            },
            maximum_product_depth: if encoding == PairQfffEncodingKind::Product {
                pair_finite_roots
                    .iter()
                    .copied()
                    .map(product_depth)
                    .max()
                    .unwrap_or(0)
            } else {
                0
            },
            domain_disjuncts: if encoding == PairQfffEncodingKind::Disjunction {
                pair_domain_entries.iter().sum()
            } else {
                0
            },
            smt_list_nodes: text.bytes().filter(|byte| *byte == b'(').count(),
            pair_construction_probes: domains.construction_probes,
            pair_point_add_calls: domains.point_add_calls,
            pair_point_neg_calls: domains.point_neg_calls,
            pair_retained_entry_bytes: domains.retained_entry_bytes,
            query_bytes: text.len(),
            query_sha256,
            forbidden,
        };
        let receipt = PairQfffQueryReceipt {
            schema: PAIR_QFFF_QUERY_SCHEMA.into(),
            source_commit: source_commit.to_ascii_lowercase(),
            arm: arm.into(),
            encoding,
            case_id: relation.case_id.clone(),
            target_kind: target_kind.into(),
            target_index,
            public_target: relation.target,
            base_size: relation.base_size(),
            field_modulus: relation.curve.p,
            curve_a: relation.curve.a,
            curve_b: relation.curve.b,
            pair_input_sha256: domains.pair_input_sha256.clone(),
            statistics,
            pcc: "unverified".into(),
        };
        Ok(Self {
            text,
            receipt,
            domains,
        })
    }

    fn validate_relation(&self, relation: &RelationSpec) -> Result<(), String> {
        relation.validate().map_err(|error| error.to_string())?;
        if relation.case_id != self.receipt.case_id
            || relation.target != self.receipt.public_target
            || relation.base_size() != self.receipt.base_size
            || relation.curve.p != self.receipt.field_modulus
            || relation.curve.a != self.receipt.curve_a
            || relation.curve.b != self.receipt.curve_b
        {
            return Err("relation does not match the QF_FF query receipt".into());
        }
        let rebuilt = PairDomainSet::from_relation(relation)?;
        if rebuilt.pair_input_sha256 != self.receipt.pair_input_sha256 {
            return Err("relation pair-domain input digest does not match the query".into());
        }
        Ok(())
    }

    pub fn formula_sha256(&self) -> String {
        hex_digest(self.text.as_bytes())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::algebra::Curve;
    use crate::ir::{SlotDomain, RELATION_SCHEMA};
    use crate::kummer::direct_kummer_outputs;
    use crate::panel::{prime31_weighted_relation, PanelTarget};

    fn source_commit() -> String {
        "a".repeat(40)
    }

    fn first_finite_b2_planted() -> (usize, RelationSpec) {
        (0..32)
            .find_map(|trial| {
                prime31_weighted_relation(2, PanelTarget::Planted(trial))
                    .ok()
                    .map(|relation| (trial, relation))
            })
            .expect("frozen B2 panel has a finite planted target")
    }

    fn product_query(relation: &RelationSpec, trial: usize) -> PairQfffQuery {
        PairQfffQuery::from_relation(
            relation,
            "planted",
            trial,
            "product-gb",
            PairQfffEncodingKind::Product,
            &source_commit(),
        )
        .unwrap()
    }

    fn recoverable_model(query: &PairQfffQuery, relation: &RelationSpec) -> PairQfffModel {
        for a in 0..query.domains.domains[0].entries.len() {
            for b in 0..query.domains.domains[1].entries.len() {
                for c in 0..query.domains.domains[2].entries.len() {
                    for d in 0..query.domains.domains[3].entries.len() {
                        let selected_entries = [a, b, c, d];
                        let Some(recovery) =
                            query.domains.recover(relation, selected_entries).unwrap()
                        else {
                            continue;
                        };
                        let pair_states = std::array::from_fn(|pair| {
                            query.domains.domains[pair].entries[selected_entries[pair]].state
                        });
                        let representatives: [Option<AffinePoint>; 4] =
                            std::array::from_fn(|pair| {
                                let point = query.domains.domains[pair].entries
                                    [selected_entries[pair]]
                                    .representative;
                                if recovery.representative_negation_mask & (1 << pair) != 0 {
                                    relation.curve.point_neg(point)
                                } else {
                                    point
                                }
                            });
                        let hidden_states = [
                            KummerState::from_point(
                                relation
                                    .curve
                                    .point_add(representatives[0], representatives[1]),
                            ),
                            KummerState::from_point(
                                relation
                                    .curve
                                    .point_add(representatives[2], representatives[3]),
                            ),
                        ];
                        return PairQfffModel {
                            pair_states,
                            hidden_states,
                            selected_entries,
                        };
                    }
                }
            }
        }
        panic!("planted relation has no recoverable pair-domain model")
    }

    fn solver_output(model: &PairQfffModel, modulus: u64) -> String {
        let mut output = String::from("sat\n(");
        for pair in 0..4 {
            write!(
                output,
                "(r{pair}i {}) (r{pair}x #f{}m{modulus}) ",
                model.pair_states[pair].infinity, model.pair_states[pair].x
            )
            .unwrap();
        }
        for (name, state) in ["u", "v"].into_iter().zip(model.hidden_states) {
            write!(
                output,
                "({name}i {}) ({name}x (as ff{} F)) ",
                state.infinity, state.x
            )
            .unwrap();
        }
        output.push_str(")\n");
        output
    }

    fn toy_relation() -> RelationSpec {
        let curve = Curve {
            p: 31,
            a: 2,
            b: 3,
            order: None,
        };
        let points = curve.canonical_base(2).unwrap();
        RelationSpec {
            schema: RELATION_SCHEMA.into(),
            case_id: "toy-qfff".into(),
            curve,
            target: points[0],
            slots: (0..8)
                .map(|slot| SlotDomain {
                    label: format!("toy-{slot}"),
                    points: points.clone(),
                })
                .collect(),
        }
    }

    #[test]
    fn product_and_disjunction_queries_are_deterministic_and_accounted() {
        let (trial, relation) = first_finite_b2_planted();
        let first = product_query(&relation, trial);
        let second = product_query(&relation, trial);
        assert_eq!(first.text, second.text);
        assert_eq!(first.receipt, second.receipt);
        assert_eq!(
            first.formula_sha256(),
            first.receipt.statistics.query_sha256
        );
        assert_eq!(first.receipt.statistics.query_bytes, first.text.len());
        assert_eq!(first.receipt.statistics.field_variables, 6);
        assert_eq!(first.receipt.statistics.boolean_variables, 6);
        assert_eq!(first.receipt.statistics.assertions, 9);
        assert_eq!(first.receipt.statistics.local_kummer_relations, 3);
        assert_eq!(
            first.receipt.statistics.product_factors,
            first
                .receipt
                .statistics
                .pair_finite_roots
                .iter()
                .sum::<usize>()
        );
        for pair in 0..4 {
            assert_eq!(
                first.receipt.statistics.pair_domain_entries[pair],
                first.receipt.statistics.pair_finite_roots[pair]
                    + first.receipt.statistics.pair_infinity_entries[pair]
            );
        }
        assert!(first.receipt.statistics.forbidden.all_zero());
        assert!(!first.text.contains("indices"));
        assert!(!first.text.contains("signs"));

        let disjunction = PairQfffQuery::from_relation(
            &relation,
            "planted",
            trial,
            "disjunction-split",
            PairQfffEncodingKind::Disjunction,
            &source_commit(),
        )
        .unwrap();
        assert_eq!(
            disjunction.receipt.statistics.domain_disjuncts,
            disjunction
                .receipt
                .statistics
                .pair_domain_entries
                .iter()
                .sum::<usize>()
        );
        assert_eq!(disjunction.receipt.statistics.product_factors, 0);
        assert_eq!(disjunction.receipt.statistics.maximum_product_depth, 0);
        assert_eq!(
            first.receipt.pair_input_sha256,
            disjunction.receipt.pair_input_sha256
        );
    }

    #[test]
    fn five_case_kummer_predicate_matches_affine_lifts_on_toy_curve() {
        let relation = toy_relation();
        let mut classes = vec![KummerState::infinity()];
        for x in 0..relation.curve.p {
            if relation.curve.sqrt(relation.curve.rhs(x)).is_some() {
                classes.push(KummerState::finite(x));
            }
        }
        for left in &classes {
            for right in &classes {
                let direct = direct_kummer_outputs(relation.curve, *left, *right);
                for parent in &classes {
                    assert_eq!(
                        kummer_add_holds(&relation, *left, *right, *parent),
                        direct.contains(parent),
                        "left={left:?} right={right:?} parent={parent:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn planted_pair_states_have_exact_kummer_and_affine_recovery() {
        let (trial, relation) = first_finite_b2_planted();
        let query = product_query(&relation, trial);
        let model = recoverable_model(&query, &relation);
        let check = query.check_model(&relation, &model).unwrap();
        assert!(check.domain_membership);
        assert!(check.kummer_relations);
        assert!(check.affine_replay);
        assert!(check.recovery.is_some());
    }

    #[test]
    fn parser_accepts_both_cvc5_field_literal_forms_without_trusting_order() {
        let (trial, relation) = first_finite_b2_planted();
        let query = product_query(&relation, trial);
        let model = recoverable_model(&query, &relation);
        let output = solver_output(&model, relation.curve.p);
        assert_eq!(
            query.parse_solver_output(&output).unwrap(),
            PairQfffParsedOutput::Sat { model }
        );
        assert_eq!(
            query.parse_solver_output("unsat\n").unwrap(),
            PairQfffParsedOutput::Unsat
        );
        assert_eq!(
            query.parse_solver_output("unknown\n").unwrap(),
            PairQfffParsedOutput::Unknown
        );
    }

    #[test]
    fn malformed_models_return_errors_instead_of_panicking() {
        let (trial, relation) = first_finite_b2_planted();
        let query = product_query(&relation, trial);
        assert!(query.parse_solver_output("sat\n((r0i false))\n").is_err());
        assert!(query.parse_solver_output("sat\nunknown\n").is_err());
        assert!(query
            .parse_solver_output(&format!(
                "sat\n((r0i false) (r0i true) (r0x #f0m{}))\n",
                relation.curve.p
            ))
            .is_err());
        assert!(query
            .parse_solver_output("sat\n((r0i false) (r0x #f0m31))\n")
            .is_err());
    }

    #[test]
    fn model_and_relation_mutations_are_rejected() {
        let (trial, relation) = first_finite_b2_planted();
        let query = product_query(&relation, trial);
        let model = recoverable_model(&query, &relation);

        let mut bad_selection = model;
        bad_selection.selected_entries[0] =
            (bad_selection.selected_entries[0] + 1) % query.domains.domains[0].entries.len();
        assert!(
            !query
                .check_model(&relation, &bad_selection)
                .unwrap()
                .domain_membership
        );

        let disallowed_x = (0..relation.curve.p)
            .find(|x| {
                !query.domains.domains[0]
                    .entries
                    .iter()
                    .any(|entry| entry.state == KummerState::finite(*x))
            })
            .unwrap();
        let mut bad_state = model;
        bad_state.pair_states[0] = KummerState::finite(disallowed_x);
        assert!(
            !query
                .check_model(&relation, &bad_state)
                .unwrap()
                .domain_membership
        );

        let mut rejected_hidden_mutation = false;
        for delta in 1..64 {
            let mut bad_hidden = model;
            bad_hidden.hidden_states[0].x =
                relation.curve.add(bad_hidden.hidden_states[0].x, delta);
            if !query
                .check_model(&relation, &bad_hidden)
                .unwrap()
                .kummer_relations
            {
                rejected_hidden_mutation = true;
                break;
            }
        }
        assert!(rejected_hidden_mutation);

        let mut wrong_relation = relation.clone();
        wrong_relation.target = relation.slots[0]
            .points
            .iter()
            .copied()
            .find(|point| *point != relation.target)
            .unwrap();
        assert!(query.check_model(&wrong_relation, &model).is_err());
    }

    #[test]
    fn evaluated_sat_result_carries_replay_and_hashes() {
        let (trial, relation) = first_finite_b2_planted();
        let query = product_query(&relation, trial);
        let model = recoverable_model(&query, &relation);
        let output = solver_output(&model, relation.curve.p);
        let result = query.evaluate_solver_output(&relation, &output).unwrap();
        assert_eq!(result.status, "sat");
        assert_eq!(result.model, Some(model));
        assert_eq!(result.formula_sha256, query.formula_sha256());
        assert_eq!(result.solver_stdout_sha256, hex_digest(output.as_bytes()));
        assert_eq!(result.candidate_domain_membership, Some(true));
        assert_eq!(result.candidate_kummer_relations, Some(true));
        assert_eq!(result.candidate_affine_replay, Some(true));
        assert!(result.recovery.is_some());
        assert!(result.forbidden.all_zero());
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum SExpr {
    Atom(String),
    List(Vec<Self>),
}

fn tokenize_smt(input: &str) -> Vec<String> {
    let bytes = input.as_bytes();
    let mut tokens = Vec::new();
    let mut at = 0usize;
    while at < bytes.len() {
        match bytes[at] {
            byte if byte.is_ascii_whitespace() => at += 1,
            b';' => {
                at += 1;
                while at < bytes.len() && bytes[at] != b'\n' {
                    at += 1;
                }
            }
            b'(' | b')' => {
                tokens.push((bytes[at] as char).to_string());
                at += 1;
            }
            _ => {
                let start = at;
                while at < bytes.len()
                    && !bytes[at].is_ascii_whitespace()
                    && !matches!(bytes[at], b'(' | b')' | b';')
                {
                    at += 1;
                }
                tokens.push(String::from_utf8_lossy(&bytes[start..at]).into_owned());
            }
        }
    }
    tokens
}

fn parse_expr(tokens: &[String], at: &mut usize) -> Result<SExpr, String> {
    let token = tokens
        .get(*at)
        .ok_or_else(|| "unexpected end of SMT output".to_string())?;
    *at += 1;
    if token == "(" {
        let mut values = Vec::new();
        while tokens.get(*at).is_some_and(|token| token != ")") {
            values.push(parse_expr(tokens, at)?);
        }
        if tokens.get(*at).is_none() {
            return Err("unterminated list in SMT output".into());
        }
        *at += 1;
        Ok(SExpr::List(values))
    } else if token == ")" {
        Err("unexpected ')' in SMT output".into())
    } else {
        Ok(SExpr::Atom(token.clone()))
    }
}

fn parse_all(input: &str) -> Result<Vec<SExpr>, String> {
    let tokens = tokenize_smt(input);
    let mut at = 0usize;
    let mut expressions = Vec::new();
    while at < tokens.len() {
        expressions.push(parse_expr(&tokens, &mut at)?);
    }
    Ok(expressions)
}

fn signed_decimal_mod(raw: &str, modulus: u64) -> Option<u64> {
    let (negative, magnitude) = raw
        .strip_prefix('-')
        .map_or((false, raw), |magnitude| (true, magnitude));
    if magnitude.is_empty() {
        return None;
    }
    let reduced = (magnitude.parse::<u128>().ok()? % u128::from(modulus)) as u64;
    Some(if negative && reduced != 0 {
        modulus - reduced
    } else {
        reduced
    })
}

fn finite_field_sort_modulus(expression: &SExpr) -> Option<u64> {
    let SExpr::List(values) = expression else {
        return None;
    };
    match values.as_slice() {
        [SExpr::Atom(head), SExpr::Atom(sort), SExpr::Atom(modulus)]
            if head == "_" && sort == "FiniteField" =>
        {
            modulus.parse().ok()
        }
        _ => None,
    }
}

fn parse_field_value(expression: &SExpr, modulus: u64) -> Option<u64> {
    match expression {
        SExpr::Atom(atom) if atom.starts_with("#f") => {
            let (value, encoded_modulus) = atom.strip_prefix("#f")?.rsplit_once('m')?;
            if encoded_modulus.parse::<u64>().ok()? != modulus {
                return None;
            }
            signed_decimal_mod(value, modulus)
        }
        SExpr::Atom(atom) if atom.starts_with("ff") => {
            signed_decimal_mod(atom.strip_prefix("ff")?, modulus)
        }
        SExpr::List(values) if values.len() == 3 => match values.as_slice() {
            [SExpr::Atom(head), SExpr::Atom(value), sort] if head == "as" => {
                let sort_matches = matches!(sort, SExpr::Atom(alias) if alias == "F")
                    || finite_field_sort_modulus(sort) == Some(modulus);
                if !sort_matches {
                    return None;
                }
                signed_decimal_mod(value.strip_prefix("ff")?, modulus)
            }
            _ => None,
        },
        _ => None,
    }
}

fn parse_bool_value(expression: &SExpr) -> Option<bool> {
    match expression {
        SExpr::Atom(value) if value == "true" => Some(true),
        SExpr::Atom(value) if value == "false" => Some(false),
        _ => None,
    }
}

fn insert_unique<T: Copy + Eq>(
    values: &mut BTreeMap<String, T>,
    name: &str,
    value: T,
) -> Result<(), String> {
    if values
        .insert(name.into(), value)
        .is_some_and(|old| old != value)
    {
        return Err(format!("conflicting assignments for {name}"));
    }
    Ok(())
}

fn collect_assignments(
    expression: &SExpr,
    modulus: u64,
    booleans: &mut BTreeMap<String, bool>,
    fields: &mut BTreeMap<String, u64>,
) -> Result<(), String> {
    const BOOLEAN_NAMES: [&str; 6] = ["r0i", "r1i", "r2i", "r3i", "ui", "vi"];
    const FIELD_NAMES: [&str; 6] = ["r0x", "r1x", "r2x", "r3x", "ux", "vx"];
    let SExpr::List(values) = expression else {
        return Ok(());
    };
    if let [SExpr::Atom(name), value] = values.as_slice() {
        if BOOLEAN_NAMES.contains(&name.as_str()) {
            let parsed = parse_bool_value(value)
                .ok_or_else(|| format!("unsupported Boolean value for {name}"))?;
            insert_unique(booleans, name, parsed)?;
            return Ok(());
        }
        if FIELD_NAMES.contains(&name.as_str()) {
            let parsed = parse_field_value(value, modulus)
                .ok_or_else(|| format!("unsupported finite-field value for {name}"))?;
            insert_unique(fields, name, parsed)?;
            return Ok(());
        }
    }
    for value in values {
        collect_assignments(value, modulus, booleans, fields)?;
    }
    Ok(())
}

fn named_bool(values: &BTreeMap<String, bool>, name: &str) -> Result<bool, String> {
    values
        .get(name)
        .copied()
        .ok_or_else(|| format!("SAT output omitted {name}"))
}

fn named_field(values: &BTreeMap<String, u64>, name: &str) -> Result<u64, String> {
    values
        .get(name)
        .copied()
        .ok_or_else(|| format!("SAT output omitted {name}"))
}

fn state_well_formed(state: KummerState, modulus: u64) -> bool {
    state.x < modulus && (!state.infinity || state.x == 0)
}

fn kummer_add_holds(
    relation: &RelationSpec,
    left: KummerState,
    right: KummerState,
    parent: KummerState,
) -> bool {
    if !state_well_formed(left, relation.curve.p)
        || !state_well_formed(right, relation.curve.p)
        || !state_well_formed(parent, relation.curve.p)
    {
        return false;
    }
    match (left.infinity, right.infinity, parent.infinity) {
        (true, true, true) => true,
        (true, false, false) => right.x == parent.x,
        (false, true, false) => left.x == parent.x,
        (false, false, true) => left.x == right.x,
        (false, false, false) => semaev_s3(relation.curve, left.x, right.x, parent.x) == 0,
        _ => false,
    }
}

impl PairQfffQuery {
    pub fn parse_solver_output(&self, output: &str) -> Result<PairQfffParsedOutput, String> {
        let expressions = parse_all(output)?;
        let statuses = expressions
            .iter()
            .filter_map(|expression| match expression {
                SExpr::Atom(atom) if matches!(atom.as_str(), "sat" | "unsat" | "unknown") => {
                    Some(atom.as_str())
                }
                _ => None,
            })
            .collect::<Vec<_>>();
        if statuses.len() != 1 {
            return Err(format!(
                "SMT output must contain exactly one terminal status, found {}",
                statuses.len()
            ));
        }
        match statuses[0] {
            "unsat" => return Ok(PairQfffParsedOutput::Unsat),
            "unknown" => return Ok(PairQfffParsedOutput::Unknown),
            "sat" => {}
            _ => unreachable!("status filter admits only three values"),
        }

        let mut booleans = BTreeMap::new();
        let mut fields = BTreeMap::new();
        for expression in &expressions {
            collect_assignments(
                expression,
                self.receipt.field_modulus,
                &mut booleans,
                &mut fields,
            )?;
        }

        let mut pair_states = [KummerState::infinity(); 4];
        let mut selected_entries = [0usize; 4];
        for pair in 0..4 {
            let infinity = named_bool(&booleans, &format!("r{pair}i"))?;
            let x = named_field(&fields, &format!("r{pair}x"))?;
            let state = KummerState { infinity, x };
            pair_states[pair] = state;
            selected_entries[pair] = self.domains.domains[pair]
                .entries
                .iter()
                .position(|entry| entry.state == state)
                .ok_or_else(|| format!("SAT model state r{pair} is outside its pair domain"))?;
        }
        let hidden_states = [
            KummerState {
                infinity: named_bool(&booleans, "ui")?,
                x: named_field(&fields, "ux")?,
            },
            KummerState {
                infinity: named_bool(&booleans, "vi")?,
                x: named_field(&fields, "vx")?,
            },
        ];
        Ok(PairQfffParsedOutput::Sat {
            model: PairQfffModel {
                pair_states,
                hidden_states,
                selected_entries,
            },
        })
    }

    pub fn check_model(
        &self,
        relation: &RelationSpec,
        model: &PairQfffModel,
    ) -> Result<PairQfffModelCheck, String> {
        self.validate_relation(relation)?;
        let domain_membership = (0..4).all(|pair| {
            self.domains.domains[pair]
                .entries
                .get(model.selected_entries[pair])
                .is_some_and(|entry| entry.state == model.pair_states[pair])
        });
        let target = KummerState::finite(relation.target.x);
        let kummer_relations = model
            .pair_states
            .iter()
            .chain(model.hidden_states.iter())
            .copied()
            .all(|state| state_well_formed(state, relation.curve.p))
            && kummer_add_holds(
                relation,
                model.pair_states[0],
                model.pair_states[1],
                model.hidden_states[0],
            )
            && kummer_add_holds(
                relation,
                model.pair_states[2],
                model.pair_states[3],
                model.hidden_states[1],
            )
            && kummer_add_holds(
                relation,
                model.hidden_states[0],
                model.hidden_states[1],
                target,
            );
        let recovery = if domain_membership {
            self.domains.recover(relation, model.selected_entries)?
        } else {
            None
        };
        let affine_replay = recovery.as_ref().is_some_and(|recovery| {
            relation.replay(&recovery.indices, &recovery.signs) == Some(relation.target)
        });
        Ok(PairQfffModelCheck {
            domain_membership,
            kummer_relations,
            affine_replay,
            recovery,
        })
    }

    pub fn evaluate_solver_output(
        &self,
        relation: &RelationSpec,
        solver_stdout: &str,
    ) -> Result<PairQfffRunResult, String> {
        self.validate_relation(relation)?;
        let parsed = self.parse_solver_output(solver_stdout)?;
        let (status, model, check) = match parsed {
            PairQfffParsedOutput::Sat { model } => {
                let check = self.check_model(relation, &model)?;
                ("sat", Some(model), Some(check))
            }
            PairQfffParsedOutput::Unsat => ("unsat", None, None),
            PairQfffParsedOutput::Unknown => ("unknown", None, None),
        };
        Ok(PairQfffRunResult {
            schema: PAIR_QFFF_RUN_SCHEMA.into(),
            source_commit: self.receipt.source_commit.clone(),
            arm: self.receipt.arm.clone(),
            encoding: self.receipt.encoding,
            case_id: self.receipt.case_id.clone(),
            target_kind: self.receipt.target_kind.clone(),
            target_index: self.receipt.target_index,
            public_target: self.receipt.public_target,
            base_size: self.receipt.base_size,
            formula_sha256: self.formula_sha256(),
            solver_stdout_sha256: hex_digest(solver_stdout.as_bytes()),
            status: status.into(),
            model,
            recovery: check.as_ref().and_then(|check| check.recovery.clone()),
            candidate_domain_membership: check.as_ref().map(|check| check.domain_membership),
            candidate_kummer_relations: check.as_ref().map(|check| check.kummer_relations),
            candidate_affine_replay: check.as_ref().map(|check| check.affine_replay),
            statistics: self.receipt.statistics.clone(),
            forbidden: self.receipt.statistics.forbidden.clone(),
            pcc: "unverified".into(),
        })
    }
}
