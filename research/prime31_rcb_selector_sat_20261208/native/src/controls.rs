//! Native correctness controls that precede every structural or solver result.

use crate::formula::PinnedFormulae;
use crate::native::{add_full, add_mixed, evaluate_tree, independent_affine_sum, ProjectivePoint};
use crate::seed::{sampled_b2_assignment, validate_f127_seed_set};
use crate::topology::ordered_eight_leaf_trees;
use prime31_selector_sat::{AffinePoint, Curve, W8_ODD_WEIGHTS};
use serde::Serialize;

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct CurvePairControl {
    pub field_modulus: u64,
    pub finite_points: usize,
    pub full_pairs_checked: u64,
    pub mixed_pairs_checked: u64,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct TopologyControl {
    pub field_modulus: u64,
    pub base_size: usize,
    pub assignments_checked: u64,
    pub topologies_per_assignment: usize,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct NativeControlReport {
    pub schema: String,
    pub formula_pair_controls: Vec<CurvePairControl>,
    pub topology_controls: Vec<TopologyControl>,
    pub candidate_solver_invocations: u64,
}

pub fn toy_curve(modulus: u64) -> Curve {
    Curve {
        p: modulus,
        a: 2,
        b: 3,
        order: None,
    }
}

/// Deterministic prime-order replacement for the inadmissible frozen toy
/// curves.  These values are not used by an experiment unless a protocol
/// amendment admits them.
pub fn prime_order_control_curve(modulus: u64) -> Result<Curve, String> {
    let (b, order) = match modulus {
        31 => (3, 41),
        127 => (7, 109),
        8_191 => (5, 8_053),
        131_071 => (25, 131_101),
        524_287 => (9, 524_369),
        _ => {
            return Err(format!(
                "no frozen prime-order control curve for F_{modulus}"
            ))
        }
    };
    Ok(Curve {
        p: modulus,
        a: 1,
        b,
        order: Some(order),
    })
}

pub fn all_affine_points(curve: &Curve) -> Result<Vec<AffinePoint>, String> {
    curve.validate()?;
    let mut points = Vec::new();
    for x in 0..curve.p {
        let Some(y) = curve.sqrt(curve.rhs(x)) else {
            continue;
        };
        points.push(AffinePoint { x, y });
        let negative = curve.neg(y);
        if negative != y {
            points.push(AffinePoint { x, y: negative });
        }
    }
    points.sort_by_key(|point| (point.x, point.y));
    Ok(points)
}

pub fn check_curve_pairs(
    curve: &Curve,
    formulae: &PinnedFormulae,
) -> Result<CurvePairControl, String> {
    let points = all_affine_points(curve)?;
    let mut extended = Vec::with_capacity(points.len() + 1);
    extended.push(None);
    extended.extend(points.iter().copied().map(Some));
    let mut full_pairs_checked = 0u64;
    for left in &extended {
        for right in &extended {
            let left_projective =
                left.map_or(ProjectivePoint::identity(), ProjectivePoint::from_affine);
            let right_projective =
                right.map_or(ProjectivePoint::identity(), ProjectivePoint::from_affine);
            let actual = add_full(&formulae.full, curve, left_projective, right_projective)?;
            let expected = curve.point_add(*left, *right);
            if !actual.on_curve(curve) || actual.to_affine(curve) != expected {
                return Err(format!(
                    "full RCB mismatch over F_{} for {left:?} + {right:?}",
                    curve.p
                ));
            }
            full_pairs_checked += 1;
        }
    }
    let mut mixed_pairs_checked = 0u64;
    for left in &extended {
        for right in &points {
            let left_projective =
                left.map_or(ProjectivePoint::identity(), ProjectivePoint::from_affine);
            let actual = add_mixed(&formulae.mixed, curve, left_projective, *right)?;
            let expected = curve.point_add(*left, Some(*right));
            if !actual.on_curve(curve) || actual.to_affine(curve) != expected {
                return Err(format!(
                    "mixed RCB mismatch over F_{} for {left:?} + {right:?}",
                    curve.p
                ));
            }
            mixed_pairs_checked += 1;
        }
    }
    Ok(CurvePairControl {
        field_modulus: curve.p,
        finite_points: points.len(),
        full_pairs_checked,
        mixed_pairs_checked,
    })
}

pub fn check_topology_assignments<I>(
    curve: &Curve,
    base_size: usize,
    assignments: I,
    formulae: &PinnedFormulae,
) -> Result<TopologyControl, String>
where
    I: IntoIterator<Item = u16>,
{
    if !matches!(base_size, 1 | 2) {
        return Err("native toy topology control supports only B1 or B2".into());
    }
    let slots = toy_weighted_slots(curve, base_size)?;
    let trees = ordered_eight_leaf_trees();
    let mut assignments_checked = 0u64;
    for assignment in assignments {
        let leaves = decode_assignment(curve, &slots, base_size, assignment);
        let expected = independent_affine_sum(curve, &leaves);
        let mut reference = None;
        for (tree_index, tree) in trees.iter().enumerate() {
            let actual = evaluate_tree(tree, &leaves, curve, formulae)?;
            if !actual.on_curve(curve) || actual.to_affine(curve) != expected {
                return Err(format!(
                    "topology {tree_index} disagrees over F_{} B{base_size} assignment {assignment}",
                    curve.p
                ));
            }
            if let Some(first) = reference {
                if !actual.equivalent(first, curve) {
                    return Err(format!(
                        "topology {tree_index} is not projectively equal over F_{} B{base_size} assignment {assignment}",
                        curve.p
                    ));
                }
            } else {
                reference = Some(actual);
            }
        }
        assignments_checked += 1;
    }
    Ok(TopologyControl {
        field_modulus: curve.p,
        base_size,
        assignments_checked,
        topologies_per_assignment: trees.len(),
    })
}

pub fn dry_run_native_controls() -> Result<NativeControlReport, String> {
    let formulae = PinnedFormulae::load()?;
    validate_f127_seed_set()?;
    let pair31 = check_curve_pairs(&toy_curve(31), &formulae)?;
    let pair127 = check_curve_pairs(&toy_curve(127), &formulae)?;
    let b1 = check_topology_assignments(&toy_curve(31), 1, 0u16..=255, &formulae)?;
    let b2_smoke =
        check_topology_assignments(&toy_curve(31), 2, [0, 1, 0x00ff, 0x5aa5, 0xffff], &formulae)?;
    let f127_smoke = check_topology_assignments(
        &toy_curve(127),
        2,
        (0..16)
            .map(sampled_b2_assignment)
            .collect::<Result<Vec<_>, _>>()?,
        &formulae,
    )?;
    Ok(NativeControlReport {
        schema: "prime31.rcb-selector-native-control/v1".into(),
        formula_pair_controls: vec![pair31, pair127],
        topology_controls: vec![b1, b2_smoke, f127_smoke],
        candidate_solver_invocations: 0,
    })
}

pub fn full_native_controls() -> Result<NativeControlReport, String> {
    let formulae = PinnedFormulae::load()?;
    validate_f127_seed_set()?;
    let pair31 = check_curve_pairs(&toy_curve(31), &formulae)?;
    let pair127 = check_curve_pairs(&toy_curve(127), &formulae)?;
    let b1 = check_topology_assignments(&toy_curve(31), 1, 0u16..=255, &formulae)?;
    let b2 = check_topology_assignments(&toy_curve(31), 2, 0u16..=u16::MAX, &formulae)?;
    let f127 = check_topology_assignments(
        &toy_curve(127),
        2,
        (0..4096)
            .map(sampled_b2_assignment)
            .collect::<Result<Vec<_>, _>>()?,
        &formulae,
    )?;
    Ok(NativeControlReport {
        schema: "prime31.rcb-selector-native-control/v1".into(),
        formula_pair_controls: vec![pair31, pair127],
        topology_controls: vec![b1, b2, f127],
        candidate_solver_invocations: 0,
    })
}

fn toy_weighted_slots(curve: &Curve, base_size: usize) -> Result<Vec<Vec<AffinePoint>>, String> {
    let base = curve.canonical_base(base_size)?;
    W8_ODD_WEIGHTS
        .iter()
        .enumerate()
        .map(|(slot, weight)| {
            base.iter()
                .map(|point| {
                    curve.scalar_mul(*weight, *point).ok_or_else(|| {
                        format!(
                            "toy F_{} slot {slot} weight {weight} reached identity",
                            curve.p
                        )
                    })
                })
                .collect()
        })
        .collect()
}

fn decode_assignment(
    curve: &Curve,
    slots: &[Vec<AffinePoint>],
    base_size: usize,
    assignment: u16,
) -> [AffinePoint; 8] {
    let bits_per_slot = if base_size == 1 { 1 } else { 2 };
    std::array::from_fn(|slot| {
        let offset = slot * bits_per_slot;
        let index = if base_size == 1 {
            0
        } else {
            usize::from((assignment >> offset) & 1)
        };
        let sign_bit = offset + usize::from(base_size == 2);
        let point = slots[slot][index];
        if (assignment >> sign_bit) & 1 != 0 {
            curve.point_neg(Some(point)).expect("finite point")
        } else {
            point
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frozen_protocol_fixture_exposes_two_torsion_blocker() {
        let curve = toy_curve(31);
        let torsion = all_affine_points(&curve)
            .unwrap()
            .into_iter()
            .find(|point| point.y == 0)
            .expect("the frozen fixture has rational two-torsion");
        let formulae = PinnedFormulae::load().unwrap();
        let output = add_full(
            &formulae.full,
            &curve,
            ProjectivePoint::identity(),
            ProjectivePoint::from_affine(torsion),
        )
        .unwrap();
        assert_eq!(output, ProjectivePoint { x: 0, y: 0, z: 0 });
        assert!(check_curve_pairs(&curve, &formulae)
            .unwrap_err()
            .contains("full RCB mismatch"));
    }

    #[test]
    fn complete_formula_matches_every_prime_order_f31_curve_pair() {
        let formulae = PinnedFormulae::load().unwrap();
        let report = check_curve_pairs(&prime_order_control_curve(31).unwrap(), &formulae).unwrap();
        assert!(report.finite_points > 0);
        assert_eq!(
            report.full_pairs_checked,
            (report.finite_points as u64 + 1).pow(2)
        );
    }

    #[test]
    fn topology_smoke_spans_all_429_trees() {
        let formulae = PinnedFormulae::load().unwrap();
        let report = check_topology_assignments(
            &prime_order_control_curve(31).unwrap(),
            2,
            [0, 0x5aa5, 0xffff],
            &formulae,
        )
        .unwrap();
        assert_eq!(report.assignments_checked, 3);
        assert_eq!(report.topologies_per_assignment, 429);
    }
}
