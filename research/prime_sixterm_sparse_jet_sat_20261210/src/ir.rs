use prime31_selector_sat::{AffinePoint, Curve};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

pub const ARITY: usize = 6;
pub const JET_DIMENSION: usize = 7;

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(transparent)]
pub struct JetRow(pub [u64; JET_DIMENSION]);

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum QueryClass {
    Positive,
    PredictedMiss,
    TinyExhaustive,
    RandomMatroid,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SparseJetQuery {
    pub id: String,
    pub curve: Curve,
    pub base: Vec<AffinePoint>,
    pub residual: AffinePoint,
    pub class: QueryClass,
}

impl SparseJetQuery {
    pub fn validate(&self) -> Result<(), String> {
        self.curve.validate()?;
        if self.curve.p <= 7 {
            return Err("seven-jet protocol requires characteristic greater than seven".into());
        }
        if self.id.is_empty() {
            return Err("query id is empty".into());
        }
        if self.base.len() < ARITY {
            return Err("query base has fewer than six points".into());
        }
        if !self.curve.on_curve(self.residual) {
            return Err("query residual is off curve".into());
        }
        let mut distinct = BTreeSet::new();
        let negative_residual = self
            .curve
            .point_neg(Some(self.residual))
            .ok_or("finite residual negated to infinity")?;
        for (index, point) in self.base.iter().copied().enumerate() {
            if !self.curve.on_curve(point) {
                return Err(format!("base[{index}] is off curve"));
            }
            if !distinct.insert((point.x, point.y)) {
                return Err(format!("base[{index}] duplicates an earlier point"));
            }
            if point == negative_residual {
                return Err(format!("base[{index}] equals the negative residual"));
            }
        }
        Ok(())
    }
}

/// Column-scaled `[1, wp, wp', ..., wp^(5)]` evaluation row.
pub fn jet_row(curve: &Curve, point: AffinePoint) -> JetRow {
    debug_assert!(curve.on_curve(point));
    let x2 = curve.mul(point.x, point.x);
    let x3 = curve.mul(x2, point.x);
    let three_x2_plus_a = curve.add(curve.mul(3, x2), curve.a);
    let five_x2_plus_a = curve.add(curve.mul(5, x2), curve.a);
    JetRow([
        1,
        point.x,
        point.y,
        three_x2_plus_a,
        curve.mul(point.x, point.y),
        curve.add(
            curve.add(curve.mul(5, x3), curve.mul(3, curve.mul(curve.a, point.x))),
            curve.mul(2, curve.b),
        ),
        curve.mul(point.y, five_x2_plus_a),
    ])
}

/// Unscaled derivative-basis row, used only by the independent formula test.
pub fn unscaled_jet_row(curve: &Curve, point: AffinePoint) -> JetRow {
    let x2 = curve.mul(point.x, point.x);
    let x3 = curve.mul(x2, point.x);
    JetRow([
        1,
        point.x,
        curve.mul(2, point.y),
        curve.add(curve.mul(6, x2), curve.mul(2, curve.a)),
        curve.mul(24, curve.mul(point.x, point.y)),
        curve.add(
            curve.add(
                curve.mul(120, x3),
                curve.mul(72, curve.mul(curve.a, point.x)),
            ),
            curve.mul(48, curve.b),
        ),
        curve.mul(
            point.y,
            curve.add(curve.mul(720, x2), curve.mul(144, curve.a)),
        ),
    ])
}

pub fn support_sum(
    query: &SparseJetQuery,
    support: &[usize; ARITY],
) -> Result<Option<AffinePoint>, String> {
    validate_support(query.base.len(), support)?;
    let mut sum = None;
    for &index in support {
        sum = query.curve.point_add(sum, Some(query.base[index]));
    }
    Ok(sum)
}

pub fn direct_support_matches(
    query: &SparseJetQuery,
    support: &[usize; ARITY],
) -> Result<bool, String> {
    query.validate()?;
    Ok(support_sum(query, support)? == Some(query.residual))
}

pub fn truth_supports(query: &SparseJetQuery) -> Result<Vec<[usize; ARITY]>, String> {
    query.validate()?;
    let mut result = Vec::new();
    for_each_support(query.base.len(), |support| {
        if support_sum(query, support).expect("generated support is valid") == Some(query.residual)
        {
            result.push(*support);
        }
    });
    Ok(result)
}

pub fn for_each_support(size: usize, mut visit: impl FnMut(&[usize; ARITY])) {
    if size < ARITY {
        return;
    }
    let mut support = [0, 1, 2, 3, 4, 5];
    loop {
        visit(&support);
        let mut advanced = false;
        for position in (0..ARITY).rev() {
            if support[position] != size - ARITY + position {
                support[position] += 1;
                for next in position + 1..ARITY {
                    support[next] = support[next - 1] + 1;
                }
                advanced = true;
                break;
            }
        }
        if !advanced {
            break;
        }
    }
}

pub fn validate_support(size: usize, support: &[usize; ARITY]) -> Result<(), String> {
    for (position, &index) in support.iter().enumerate() {
        if index >= size {
            return Err(format!(
                "support[{position}]={index} is outside base size {size}"
            ));
        }
        if position != 0 && support[position - 1] >= index {
            return Err("support indices are not strictly increasing".into());
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn support_iterator_counts_binomial_coefficients() {
        for (size, expected) in [(6, 1), (8, 28), (10, 210), (12, 924), (31, 736_281)] {
            let mut count = 0_usize;
            for_each_support(size, |_| count += 1);
            assert_eq!(count, expected, "size={size}");
        }
    }
}
