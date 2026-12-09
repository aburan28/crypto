//! Native finite-field interpretation of the exact parsed EFD programs.

use crate::formula::{PinnedFormulae, Program, ProgramBackend};
use crate::topology::Tree;
use prime31_selector_sat::{AffinePoint, Curve};
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct ProjectivePoint {
    pub x: u64,
    pub y: u64,
    pub z: u64,
}

impl ProjectivePoint {
    pub const fn identity() -> Self {
        Self { x: 0, y: 1, z: 0 }
    }

    pub const fn from_affine(point: AffinePoint) -> Self {
        Self {
            x: point.x,
            y: point.y,
            z: 1,
        }
    }

    pub fn negate(self, curve: &Curve) -> Self {
        Self {
            x: self.x,
            y: curve.neg(self.y),
            z: self.z,
        }
    }

    pub fn is_valid_identity(self) -> bool {
        self.z == 0 && self.x == 0 && self.y != 0
    }

    pub fn on_curve(self, curve: &Curve) -> bool {
        let y2z = curve.mul(curve.mul(self.y, self.y), self.z);
        let x3 = curve.mul(curve.mul(self.x, self.x), self.x);
        let axz2 = curve.mul(curve.a, curve.mul(self.x, curve.mul(self.z, self.z)));
        let bz3 = curve.mul(curve.b, curve.mul(curve.mul(self.z, self.z), self.z));
        y2z == curve.add(curve.add(x3, axz2), bz3) && (self.z != 0 || self.is_valid_identity())
    }

    pub fn to_affine(self, curve: &Curve) -> Option<AffinePoint> {
        let inverse = curve.inverse(self.z)?;
        Some(AffinePoint {
            x: curve.mul(self.x, inverse),
            y: curve.mul(self.y, inverse),
        })
    }

    pub fn equivalent(self, other: Self, curve: &Curve) -> bool {
        match (self.z == 0, other.z == 0) {
            (true, true) => self.is_valid_identity() && other.is_valid_identity(),
            (true, false) | (false, true) => false,
            (false, false) => {
                curve.mul(self.x, other.z) == curve.mul(other.x, self.z)
                    && curve.mul(self.y, other.z) == curve.mul(other.y, self.z)
            }
        }
    }
}

struct NativeBackend<'a> {
    curve: &'a Curve,
}

impl ProgramBackend for NativeBackend<'_> {
    type Value = u64;

    fn constant(&mut self, value: u64) -> Result<Self::Value, String> {
        Ok(value % self.curve.p)
    }

    fn add(&mut self, left: &u64, right: &u64) -> Result<u64, String> {
        Ok(self.curve.add(*left, *right))
    }

    fn subtract(&mut self, left: &u64, right: &u64) -> Result<u64, String> {
        Ok(self.curve.sub(*left, *right))
    }

    fn multiply(&mut self, left: &u64, right: &u64) -> Result<u64, String> {
        Ok(self.curve.mul(*left, *right))
    }
}

pub fn add_full(
    formula: &Program,
    curve: &Curve,
    left: ProjectivePoint,
    right: ProjectivePoint,
) -> Result<ProjectivePoint, String> {
    evaluate_formula(formula, curve, left, right)
}

pub fn add_mixed(
    formula: &Program,
    curve: &Curve,
    left: ProjectivePoint,
    right: AffinePoint,
) -> Result<ProjectivePoint, String> {
    evaluate_formula(formula, curve, left, ProjectivePoint::from_affine(right))
}

fn evaluate_formula(
    formula: &Program,
    curve: &Curve,
    left: ProjectivePoint,
    right: ProjectivePoint,
) -> Result<ProjectivePoint, String> {
    let mut inputs = BTreeMap::from([
        ("X1".into(), left.x),
        ("Y1".into(), left.y),
        ("Z1".into(), left.z),
        ("X2".into(), right.x),
        ("Y2".into(), right.y),
        ("Z2".into(), right.z),
        ("a".into(), curve.a),
        ("b3".into(), curve.mul(3, curve.b)),
    ]);
    let mut backend = NativeBackend { curve };
    inputs = formula.evaluate(&mut backend, inputs)?;
    Ok(ProjectivePoint {
        x: output(&inputs, "X3")?,
        y: output(&inputs, "Y3")?,
        z: output(&inputs, "Z3")?,
    })
}

fn output(values: &BTreeMap<String, u64>, name: &str) -> Result<u64, String> {
    values
        .get(name)
        .copied()
        .ok_or_else(|| format!("EFD program did not assign {name}"))
}

pub fn evaluate_tree(
    tree: &Tree,
    leaves: &[AffinePoint; 8],
    curve: &Curve,
    formulae: &PinnedFormulae,
) -> Result<ProjectivePoint, String> {
    Ok(evaluate_node(tree, leaves, curve, formulae)?.0)
}

fn evaluate_node(
    tree: &Tree,
    leaves: &[AffinePoint; 8],
    curve: &Curve,
    formulae: &PinnedFormulae,
) -> Result<(ProjectivePoint, bool), String> {
    match tree {
        Tree::Leaf(slot) => Ok((ProjectivePoint::from_affine(leaves[*slot as usize]), true)),
        Tree::Node(left_tree, right_tree) => {
            let (left, left_is_leaf) = evaluate_node(left_tree, leaves, curve, formulae)?;
            let (right, right_is_leaf) = evaluate_node(right_tree, leaves, curve, formulae)?;
            let result = match (left_is_leaf, right_is_leaf) {
                (true, true) | (false, true) => add_mixed(
                    &formulae.mixed,
                    curve,
                    left,
                    right
                        .to_affine(curve)
                        .ok_or("tree leaf unexpectedly encoded identity")?,
                )?,
                (true, false) => add_mixed(
                    &formulae.mixed,
                    curve,
                    right,
                    left.to_affine(curve)
                        .ok_or("tree leaf unexpectedly encoded identity")?,
                )?,
                (false, false) => add_full(&formulae.full, curve, left, right)?,
            };
            Ok((result, false))
        }
    }
}

pub fn independent_affine_sum(curve: &Curve, leaves: &[AffinePoint; 8]) -> Option<AffinePoint> {
    leaves
        .iter()
        .copied()
        .fold(None, |sum, point| curve.point_add(sum, Some(point)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::topology::{left_sequential_tree, ordered_eight_leaf_trees};

    fn toy_curve() -> Curve {
        Curve {
            p: 31,
            a: 1,
            b: 3,
            order: Some(41),
        }
    }

    #[test]
    fn parsed_formula_handles_identity_doubling_and_cancellation() {
        let curve = toy_curve();
        let formulae = PinnedFormulae::load().unwrap();
        let point = curve.canonical_base(1).unwrap()[0];
        let projective = ProjectivePoint::from_affine(point);
        for (left, right) in [
            (ProjectivePoint::identity(), projective),
            (projective, ProjectivePoint::identity()),
            (projective, projective),
            (projective, projective.negate(&curve)),
        ] {
            let actual = add_full(&formulae.full, &curve, left, right).unwrap();
            let expected = curve.point_add(left.to_affine(&curve), right.to_affine(&curve));
            assert!(actual.on_curve(&curve));
            assert_eq!(actual.to_affine(&curve), expected);
        }
    }

    #[test]
    fn every_tree_agrees_on_one_weighted_word() {
        let curve = toy_curve();
        let formulae = PinnedFormulae::load().unwrap();
        let base = curve.canonical_base(2).unwrap();
        let weights = [1, 3, 5, 7, 11, 13, 17, 19];
        let leaves =
            std::array::from_fn(|slot| curve.scalar_mul(weights[slot], base[slot & 1]).unwrap());
        let expected = independent_affine_sum(&curve, &leaves);
        for tree in ordered_eight_leaf_trees() {
            let actual = evaluate_tree(&tree, &leaves, &curve, &formulae).unwrap();
            assert!(actual.on_curve(&curve));
            assert_eq!(actual.to_affine(&curve), expected);
        }
        assert_eq!(left_sequential_tree().leaves(), (0..8).collect::<Vec<_>>());
    }
}
