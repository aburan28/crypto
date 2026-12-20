use prime31_selector_sat::{AffinePoint, Curve};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct PublicPoint {
    pub label: String,
    pub point: AffinePoint,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ReportTSpec {
    pub id: String,
    pub curve: Curve,
    pub dickson_degree: u64,
    pub left: Vec<PublicPoint>,
    pub right: Vec<PublicPoint>,
}

impl ReportTSpec {
    pub fn validate(&self) -> Result<(), String> {
        self.curve.validate()?;
        if self.curve.a != self.curve.p - 3 {
            return Err("homogeneous secant protocol requires a = -3".into());
        }
        if self.dickson_degree == 0 || !self.dickson_degree.is_power_of_two() {
            return Err("Dickson degree must be a positive power of two".into());
        }
        for (side, points) in [("left", &self.left), ("right", &self.right)] {
            if points.is_empty() {
                return Err(format!("{side} public list is empty"));
            }
            for (position, item) in points.iter().enumerate() {
                if item.label.is_empty() {
                    return Err(format!("{side}[{position}] has an empty label"));
                }
                if !self.curve.on_curve(item.point) {
                    return Err(format!("{side}[{position}] is off curve"));
                }
            }
        }
        Ok(())
    }

    pub fn left_index_bits(&self) -> usize {
        index_bits(self.left.len())
    }

    pub fn right_index_bits(&self) -> usize {
        index_bits(self.right.len())
    }
}

pub fn index_bits(length: usize) -> usize {
    usize::BITS as usize - (length.saturating_sub(1)).leading_zeros() as usize
}

fn dickson_zero(curve: &Curve, mut x: u64, degree: u64) -> bool {
    for _ in 0..degree.trailing_zeros() {
        x = curve.sub(curve.mul(x, x), 2 % curve.p);
    }
    x == 0
}

pub fn direct_matches(curve: &Curve, degree: u64, left: AffinePoint, right: AffinePoint) -> bool {
    curve
        .point_add(Some(left), Some(right))
        .is_some_and(|sum| dickson_zero(curve, sum.x, degree))
}

/// Independent explicit truth boundary. Candidate emitters must not call this.
pub fn truth_pairs(spec: &ReportTSpec) -> Result<Vec<(usize, usize)>, String> {
    spec.validate()?;
    let mut pairs = Vec::new();
    for (i, left) in spec.left.iter().enumerate() {
        for (j, right) in spec.right.iter().enumerate() {
            if direct_matches(&spec.curve, spec.dickson_degree, left.point, right.point) {
                pairs.push((i, j));
            }
        }
    }
    Ok(pairs)
}

/// Native replay of the amended homogeneous candidate predicate.
pub fn homogeneous_matches(
    curve: &Curve,
    degree: u64,
    left: AffinePoint,
    right: AffinePoint,
) -> bool {
    let same_x = left.x == right.x;
    let cancel = same_x && curve.add(left.y, right.y) == 0;
    if cancel {
        return false;
    }
    let numerator = if same_x {
        curve.add(curve.mul(3, curve.mul(left.x, left.x)), curve.a)
    } else {
        curve.sub(right.y, left.y)
    };
    let denominator = if same_x {
        curve.mul(2, left.y)
    } else {
        curve.sub(right.x, left.x)
    };
    let mut homogeneous_denominator = curve.mul(denominator, denominator);
    if homogeneous_denominator == 0 {
        return false;
    }
    let mut homogeneous_numerator = curve.sub(
        curve.mul(numerator, numerator),
        curve.mul(curve.add(left.x, right.x), homogeneous_denominator),
    );
    for _ in 0..degree.trailing_zeros() {
        let n_square = curve.mul(homogeneous_numerator, homogeneous_numerator);
        let h_square = curve.mul(homogeneous_denominator, homogeneous_denominator);
        homogeneous_numerator = curve.sub(n_square, curve.mul(2, h_square));
        homogeneous_denominator = h_square;
    }
    homogeneous_numerator == 0
}

#[cfg(test)]
mod tests {
    use super::*;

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

    #[test]
    fn homogeneous_predicate_matches_affine_truth_exhaustively() {
        for (p, b, degree) in [(31, 9, 4), (127, 40, 8)] {
            let curve = Curve {
                p,
                a: p - 3,
                b,
                order: None,
            };
            curve.validate().unwrap();
            let points = affine_points(&curve);
            for &left in &points {
                for &right in &points {
                    assert_eq!(
                        homogeneous_matches(&curve, degree, left, right),
                        direct_matches(&curve, degree, left, right),
                        "p={p}, left={left:?}, right={right:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn index_width_is_minimal_and_nonzero() {
        assert_eq!(index_bits(1), 0);
        assert_eq!(index_bits(2), 1);
        assert_eq!(index_bits(3), 2);
        assert_eq!(index_bits(24), 5);
    }
}
