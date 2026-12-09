use crate::algebra::{AffinePoint, Curve};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

pub const RELATION_SCHEMA: &str = "e40.m3-projected-relation/v1";
pub const SLOTS: usize = 3;

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct RelationSpec {
    pub schema: String,
    pub case_id: String,
    pub curve: Curve,
    pub subgroup_order: u64,
    pub cofactor: u64,
    pub target: AffinePoint,
    pub points: Vec<AffinePoint>,
}

impl RelationSpec {
    pub fn new(
        case_id: impl Into<String>,
        curve: Curve,
        subgroup_order: u64,
        cofactor: u64,
        target: AffinePoint,
        points: Vec<AffinePoint>,
    ) -> Result<Self, String> {
        let relation = Self {
            schema: RELATION_SCHEMA.into(),
            case_id: case_id.into(),
            curve,
            subgroup_order,
            cofactor,
            target,
            points,
        };
        relation.validate()?;
        Ok(relation)
    }

    pub fn validate(&self) -> Result<(), String> {
        if self.schema != RELATION_SCHEMA {
            return Err(format!("schema must be {RELATION_SCHEMA}"));
        }
        self.curve.validate()?;
        let p_plus_one = self
            .curve
            .p
            .checked_add(1)
            .ok_or("field modulus overflow")?;
        if !p_plus_one.is_power_of_two() {
            return Err("candidate requires a Mersenne-prime field width".into());
        }
        if self.subgroup_order < 3 || self.cofactor == 0 {
            return Err("invalid subgroup parameters".into());
        }
        let declared_order = self
            .subgroup_order
            .checked_mul(self.cofactor)
            .ok_or("declared group order overflow")?;
        if self.curve.order != Some(declared_order) {
            return Err("curve order does not equal cofactor times subgroup order".into());
        }
        if self.points.len() < SLOTS {
            return Err("fewer than three factor-base points".into());
        }
        if !self.curve.on_curve(self.target) {
            return Err("target is off curve".into());
        }
        if self
            .curve
            .scalar_mul(self.subgroup_order, self.target)
            .is_some()
        {
            return Err("target is outside the declared subgroup".into());
        }
        let mut x_coordinates = BTreeSet::new();
        for (index, point) in self.points.iter().copied().enumerate() {
            if !self.curve.on_curve(point) {
                return Err(format!("factor-base point {index} is off curve"));
            }
            if point.y > self.curve.neg(point.y) {
                return Err(format!("factor-base point {index} has noncanonical sign"));
            }
            if !x_coordinates.insert(point.x) {
                return Err(format!("factor-base point {index} repeats a signed class"));
            }
            if self.curve.scalar_mul(self.subgroup_order, point).is_some() {
                return Err(format!(
                    "factor-base point {index} is outside the declared subgroup"
                ));
            }
        }
        Ok(())
    }

    pub fn replay(&self, indices: &[usize; SLOTS], signs: &[bool; SLOTS]) -> Option<AffinePoint> {
        if indices.windows(2).any(|pair| pair[0] >= pair[1]) {
            return None;
        }
        let first = *self.points.get(indices[0])?;
        let mut sum = if signs[0] {
            self.curve.point_neg(Some(first))
        } else {
            Some(first)
        };
        for slot in 1..SLOTS {
            let point = *self.points.get(indices[slot])?;
            let term = if signs[slot] {
                self.curve.point_neg(Some(point))
            } else {
                Some(point)
            };
            sum = self.curve.point_add(sum, term);
        }
        sum
    }

    pub fn semantic_assignment_count(&self) -> Result<u64, String> {
        let b = u64::try_from(self.points.len()).map_err(|_| "base size overflow")?;
        let combinations = b
            .checked_mul(b.checked_sub(1).ok_or("base too small")?)
            .and_then(|value| value.checked_mul(b - 2))
            .and_then(|value| value.checked_div(6))
            .ok_or("combination count overflow")?;
        combinations
            .checked_mul(1 << SLOTS)
            .ok_or_else(|| "signed assignment count overflow".into())
    }
}
