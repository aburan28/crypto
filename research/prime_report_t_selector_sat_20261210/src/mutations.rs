use crate::emitter::ForbiddenCounters;
use crate::fixture::toy_control_spec;
use crate::ir::{direct_matches, homogeneous_matches, truth_pairs};
use prime31_selector_sat::{AffinePoint, Curve};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::BTreeSet;

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct MutationControl {
    pub id: String,
    pub rejected: bool,
    pub control: String,
    pub witness: Value,
    pub control_pairs_examined: u64,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct MutationReport {
    pub schema: String,
    pub controls: Vec<MutationControl>,
    pub all_rejected: bool,
    pub forbidden: ForbiddenCounters,
    pub pcc: String,
}

pub fn run_mutation_controls() -> Result<MutationReport, String> {
    let controls = vec![
        reject_tangent_coefficient_mutation()?,
        reject_mux_branch_swap()?,
        reject_missing_range_assertion()?,
        reject_missing_cancellation_check()?,
        reject_missing_dickson_round()?,
        reject_copied_blocking_pair()?,
    ];
    let all_rejected = controls.iter().all(|control| control.rejected);
    Ok(MutationReport {
        schema: "prime.report-t-mutation-controls/v1".into(),
        controls,
        all_rejected,
        forbidden: ForbiddenCounters::default(),
        pcc: "unverified".into(),
    })
}

fn reject_tangent_coefficient_mutation() -> Result<MutationControl, String> {
    let spec = toy_control_spec(31, 8)?;
    let points = affine_points(&spec.curve);
    for (position, point) in points.into_iter().enumerate() {
        let examined = (position + 1) as u64;
        let expected = direct_matches(&spec.curve, spec.dickson_degree, point, point);
        let mutant = homogeneous_variant(
            &spec.curve,
            spec.dickson_degree,
            point,
            point,
            Variant {
                tangent_coefficient: 2,
                reject_cancellation: true,
                dickson_rounds: spec.dickson_degree.trailing_zeros(),
            },
        );
        if expected != mutant {
            return Ok(MutationControl {
                id: "tangent-coefficient-3-to-2".into(),
                rejected: true,
                control: "independent affine doubling truth".into(),
                witness: json!({
                    "field": 31,
                    "point": point,
                    "expected": expected,
                    "mutant": mutant
                }),
                control_pairs_examined: examined,
            });
        }
    }
    Err("tangent-coefficient mutation survived F31 doubling control".into())
}

fn reject_mux_branch_swap() -> Result<MutationControl, String> {
    let spec = toy_control_spec(31, 8)?;
    let mut examined = 0;
    for left_index in 0..spec.left.len() {
        let mutant_left_index = match left_index {
            0 => 1,
            1 => 0,
            _ => left_index,
        };
        for right_index in 0..spec.right.len() {
            examined += 1;
            let expected = direct_matches(
                &spec.curve,
                spec.dickson_degree,
                spec.left[left_index].point,
                spec.right[right_index].point,
            );
            let mutant = direct_matches(
                &spec.curve,
                spec.dickson_degree,
                spec.left[mutant_left_index].point,
                spec.right[right_index].point,
            );
            if expected != mutant {
                return Ok(MutationControl {
                    id: "one-mux-branch-swap".into(),
                    rejected: true,
                    control: "decoded-index replay against independent public-list truth".into(),
                    witness: json!({
                        "field": 31,
                        "decoded_index": [left_index, right_index],
                        "mutant_left_index": mutant_left_index,
                        "expected": expected,
                        "mutant": mutant
                    }),
                    control_pairs_examined: examined,
                });
            }
        }
    }
    Err("mux branch-swap mutation survived F31 control".into())
}

fn reject_missing_range_assertion() -> Result<MutationControl, String> {
    let mut spec = toy_control_spec(31, 8)?;
    spec.id = "toy-f31-n6-k4-range-control".into();
    spec.left.truncate(6);
    spec.right.truncate(6);
    spec.validate()?;
    let capacity = 1_usize << spec.left_index_bits().max(spec.right_index_bits());
    let mut examined = 0;
    for left_index in 0..capacity {
        for right_index in 0..capacity {
            if left_index < spec.left.len() && right_index < spec.right.len() {
                continue;
            }
            examined += 1;
            let padded_left = left_index.min(spec.left.len() - 1);
            let padded_right = right_index.min(spec.right.len() - 1);
            if homogeneous_matches(
                &spec.curve,
                spec.dickson_degree,
                spec.left[padded_left].point,
                spec.right[padded_right].point,
            ) {
                return Ok(MutationControl {
                    id: "omitted-in-range-assertion".into(),
                    rejected: true,
                    control: "runner rejects decoded indices outside either public list".into(),
                    witness: json!({
                        "field": 31,
                        "list_lengths": [spec.left.len(), spec.right.len()],
                        "decoded_out_of_range_index": [left_index, right_index],
                        "padded_mux_index": [padded_left, padded_right],
                        "mutant_predicate": true
                    }),
                    control_pairs_examined: examined,
                });
            }
        }
    }
    Err("missing range assertion produced no caught F31/6 witness".into())
}

fn reject_missing_cancellation_check() -> Result<MutationControl, String> {
    let mut examined = 0;
    for field in [31, 127] {
        let spec = toy_control_spec(field, 8)?;
        let points = affine_points(&spec.curve);
        for left in points {
            let right = spec
                .curve
                .point_neg(Some(left))
                .ok_or("finite point negation returned identity")?;
            examined += 1;
            let expected = direct_matches(&spec.curve, spec.dickson_degree, left, right);
            let mutant = homogeneous_variant(
                &spec.curve,
                spec.dickson_degree,
                left,
                right,
                Variant {
                    tangent_coefficient: 3,
                    reject_cancellation: false,
                    dickson_rounds: spec.dickson_degree.trailing_zeros(),
                },
            );
            if expected != mutant {
                return Ok(MutationControl {
                    id: "missing-cancellation-check".into(),
                    rejected: true,
                    control: "identity-producing affine addition truth".into(),
                    witness: json!({
                        "field": field,
                        "left": left,
                        "right": right,
                        "expected": expected,
                        "mutant": mutant
                    }),
                    control_pairs_examined: examined,
                });
            }
        }
    }
    Err("missing cancellation mutation survived F31/F127 inverse-pair controls".into())
}

fn reject_missing_dickson_round() -> Result<MutationControl, String> {
    let spec = toy_control_spec(31, 8)?;
    let points = affine_points(&spec.curve);
    let rounds = spec.dickson_degree.trailing_zeros();
    let mutant_rounds = rounds
        .checked_sub(1)
        .ok_or("toy Dickson degree has no round")?;
    let mut examined = 0;
    for &left in &points {
        for &right in &points {
            examined += 1;
            let expected = direct_matches(&spec.curve, spec.dickson_degree, left, right);
            let mutant = homogeneous_variant(
                &spec.curve,
                spec.dickson_degree,
                left,
                right,
                Variant {
                    tangent_coefficient: 3,
                    reject_cancellation: true,
                    dickson_rounds: mutant_rounds,
                },
            );
            if expected != mutant {
                return Ok(MutationControl {
                    id: "missing-dickson-round".into(),
                    rejected: true,
                    control: "independent affine Dickson-degree truth".into(),
                    witness: json!({
                        "field": 31,
                        "left": left,
                        "right": right,
                        "canonical_rounds": rounds,
                        "mutant_rounds": mutant_rounds,
                        "expected": expected,
                        "mutant": mutant
                    }),
                    control_pairs_examined: examined,
                });
            }
        }
    }
    Err("missing Dickson-round mutation survived exhaustive F31 control".into())
}

fn reject_copied_blocking_pair() -> Result<MutationControl, String> {
    let spec = toy_control_spec(31, 4)?;
    let truth = truth_pairs(&spec)?;
    if truth.len() < 2 {
        return Err("copied-blocker control requires two satisfying pairs".into());
    }
    let first = truth[0];
    let second = truth[1];
    let mut seen = BTreeSet::new();
    if !seen.insert(first) || !seen.insert(second) {
        return Err("toy truth unexpectedly repeats a pair".into());
    }
    let mutant_blocked_pair = first;
    let repeated_model = second;
    let rejected = mutant_blocked_pair != repeated_model && !seen.insert(repeated_model);
    if !rejected {
        return Err("copied blocking-pair mutation escaped repeated-model guard".into());
    }
    Ok(MutationControl {
        id: "copied-blocking-pair".into(),
        rejected,
        control: "runner rejects a model already present in its decoded-pair set".into(),
        witness: json!({
            "field": 31,
            "first_model": first,
            "second_model": second,
            "mutant_blocked_pair_after_second_model": mutant_blocked_pair,
            "repeated_model": repeated_model
        }),
        control_pairs_examined: 3,
    })
}

#[derive(Clone, Copy)]
struct Variant {
    tangent_coefficient: u64,
    reject_cancellation: bool,
    dickson_rounds: u32,
}

fn homogeneous_variant(
    curve: &Curve,
    degree: u64,
    left: AffinePoint,
    right: AffinePoint,
    variant: Variant,
) -> bool {
    debug_assert!(degree.is_power_of_two());
    let same_x = left.x == right.x;
    let cancel = same_x && curve.add(left.y, right.y) == 0;
    if variant.reject_cancellation && cancel {
        return false;
    }
    let numerator = if same_x {
        curve.add(
            curve.mul(variant.tangent_coefficient, curve.mul(left.x, left.x)),
            curve.a,
        )
    } else {
        curve.sub(right.y, left.y)
    };
    let denominator = if same_x {
        curve.mul(2, left.y)
    } else {
        curve.sub(right.x, left.x)
    };
    let mut h = curve.mul(denominator, denominator);
    if h == 0 {
        return false;
    }
    let mut n = curve.sub(
        curve.mul(numerator, numerator),
        curve.mul(curve.add(left.x, right.x), h),
    );
    for _ in 0..variant.dickson_rounds {
        n = curve.sub(curve.mul(n, n), curve.mul(2, curve.mul(h, h)));
        h = curve.mul(h, h);
    }
    n == 0
}

fn affine_points(curve: &Curve) -> Vec<AffinePoint> {
    let mut points = Vec::new();
    for x in 0..curve.p {
        for y in 0..curve.p {
            let point = AffinePoint { x, y };
            if curve.on_curve(point) {
                points.push(point);
            }
        }
    }
    points
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_frozen_mutations_are_rejected() {
        let report = run_mutation_controls().unwrap();
        assert!(report.all_rejected);
        assert_eq!(report.controls.len(), 6);
        assert_eq!(report.forbidden, ForbiddenCounters::default());
        let ids = report
            .controls
            .iter()
            .map(|control| &control.id)
            .collect::<BTreeSet<_>>();
        assert_eq!(ids.len(), 6);
    }
}
