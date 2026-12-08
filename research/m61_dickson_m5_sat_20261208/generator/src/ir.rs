use crate::algebra::{AffinePoint, Curve};
use serde::{Deserialize, Serialize};

pub const RELATION_SCHEMA: &str = "e40.m5-selector-relation/v1";
pub const SLOTS: usize = 5;

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct RelationSpec {
    pub schema: String,
    pub case_id: String,
    pub curve: Curve,
    pub dickson_degree: u64,
    pub target: AffinePoint,
    pub points: Vec<AffinePoint>,
}

impl RelationSpec {
    pub fn frozen(p: u64, degree: u64, r: u64, s: u64) -> Result<Self, String> {
        let curve = Curve {
            p,
            a: p.checked_sub(3).ok_or("field is too small for a=-3")?,
            b: 40 % p,
            order: None,
        };
        curve.validate()?;
        let relation = Self {
            schema: RELATION_SCHEMA.into(),
            case_id: format!("e40-p{p}-b{degree}-r{r}-s{s}"),
            curve,
            dickson_degree: degree,
            target: AffinePoint { x: r, y: s },
            points: curve.dickson_columns(degree)?,
        };
        relation.validate()?;
        Ok(relation)
    }

    pub fn validate(&self) -> Result<(), String> {
        if self.schema != RELATION_SCHEMA {
            return Err(format!("schema must be {RELATION_SCHEMA}"));
        }
        self.curve.validate()?;
        if self.dickson_degree < 8 || !self.dickson_degree.is_power_of_two() {
            return Err("Dickson degree must be dyadic and at least eight".into());
        }
        if !self.curve.on_curve(self.target) {
            return Err("public target is not on E40".into());
        }
        if self.curve.dickson(self.target.x, self.dickson_degree)? == 0 {
            return Err("public target lies in the Dickson base".into());
        }
        if self.points.len() < SLOTS {
            return Err("fewer than five rational Dickson columns".into());
        }
        let mut prior = None;
        for (index, point) in self.points.iter().copied().enumerate() {
            if !self.curve.on_curve(point) {
                return Err(format!("public point {index} is off curve"));
            }
            if prior.is_some_and(|x| point.x <= x) {
                return Err("public columns are not strictly x-sorted".into());
            }
            if point.y > self.curve.neg(point.y) {
                return Err(format!("public point {index} does not use canonical y"));
            }
            if self.curve.dickson(point.x, self.dickson_degree)? != 0 {
                return Err(format!("public point {index} is outside the Dickson base"));
            }
            prior = Some(point.x);
        }
        if self.points != self.curve.dickson_columns(self.dickson_degree)? {
            return Err("public column list is incomplete or altered".into());
        }
        Ok(())
    }

    pub fn replay(&self, indices: &[usize; SLOTS], signs: &[bool; SLOTS]) -> Option<AffinePoint> {
        if indices.windows(2).any(|pair| pair[0] >= pair[1]) {
            return None;
        }
        let mut sum = None;
        for slot in 0..SLOTS {
            let point = *self.points.get(indices[slot])?;
            let signed = if signs[slot] {
                self.curve.point_neg(Some(point))
            } else {
                Some(point)
            };
            sum = self.curve.point_add(sum, signed);
        }
        sum
    }

    pub fn semantic_assignment_count(&self) -> Result<u64, String> {
        let l = u64::try_from(self.points.len()).map_err(|_| "column count overflow")?;
        let combinations = (0..SLOTS as u64).try_fold(1_u64, |value, i| {
            value
                .checked_mul(l - i)
                .and_then(|next| next.checked_div(i + 1))
                .ok_or_else(|| "combination count overflow".to_owned())
        })?;
        combinations
            .checked_mul(1 << SLOTS)
            .ok_or_else(|| "signed assignment count overflow".into())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn any_relation(relation: &RelationSpec) -> bool {
        fn choose(
            relation: &RelationSpec,
            slot: usize,
            start: usize,
            indices: &mut [usize; SLOTS],
        ) -> bool {
            if slot == SLOTS {
                return (0_u32..1 << SLOTS).any(|mask| {
                    let signs = std::array::from_fn(|bit| mask & (1 << bit) != 0);
                    relation.replay(indices, &signs) == Some(relation.target)
                });
            }
            let remaining = SLOTS - slot;
            for index in start..=relation.points.len() - remaining {
                indices[slot] = index;
                if choose(relation, slot + 1, index + 1, indices) {
                    return true;
                }
            }
            false
        }

        choose(relation, 0, 0, &mut [0; SLOTS])
    }

    #[test]
    fn frozen_public_cases_have_declared_domains() {
        for &(p, degree, r, s, columns, assignments) in &[
            (8191, 8, 7706, 1806, 5, 32),
            (8191, 16, 1283, 3333, 9, 4032),
            (131071, 16, 79498, 55590, 8, 1792),
            (131071, 32, 48707, 113968, 11, 14784),
        ] {
            let relation = RelationSpec::frozen(p, degree, r, s).unwrap();
            assert_eq!(relation.points.len(), columns);
            assert_eq!(relation.semantic_assignment_count().unwrap(), assignments);
        }
    }

    #[test]
    fn replay_refuses_repeated_and_unordered_columns() {
        let relation = RelationSpec::frozen(8191, 8, 7706, 1806).unwrap();
        let signs = [false; SLOTS];
        assert!(relation.replay(&[0, 1, 2, 3, 4], &signs).is_some());
        assert_eq!(relation.replay(&[0, 1, 1, 3, 4], &signs), None);
        assert_eq!(relation.replay(&[1, 0, 2, 3, 4], &signs), None);
        assert_eq!(relation.replay(&[0, 1, 2, 3, 5], &signs), None);
    }

    #[test]
    fn frozen_truth_controls_are_reproduced_without_witness_input() {
        for &(p, degree, planted, absent) in &[
            (8191, 8, (7706, 1806), (0, 2791)),
            (8191, 16, (1283, 3333), (1, 1857)),
            (131071, 16, (79498, 55590), (0, 81538)),
            (131071, 32, (48707, 113968), (0, 81538)),
        ] {
            let planted = RelationSpec::frozen(p, degree, planted.0, planted.1).unwrap();
            let absent = RelationSpec::frozen(p, degree, absent.0, absent.1).unwrap();
            assert!(any_relation(&planted), "{} planted", planted.case_id);
            assert!(!any_relation(&absent), "{} absent", absent.case_id);
        }
    }
}
