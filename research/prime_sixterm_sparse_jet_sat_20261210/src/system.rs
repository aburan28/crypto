use crate::ir::{jet_row, JetRow, SparseJetQuery, ARITY, JET_DIMENSION};
use crate::linear::solve_rows;
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SparseSystem {
    pub id: String,
    pub p: u64,
    pub rows: Vec<JetRow>,
    pub target: JetRow,
}

impl SparseSystem {
    pub fn validate(&self) -> Result<(), String> {
        if self.id.is_empty() {
            return Err("sparse system id is empty".into());
        }
        if self.p <= 7 || self.p & 1 == 0 {
            return Err("sparse system modulus must be odd and greater than seven".into());
        }
        if self.rows.len() < ARITY {
            return Err("sparse system has fewer than six rows".into());
        }
        for (row_index, row) in self.rows.iter().enumerate() {
            for (column, &value) in row.0.iter().enumerate() {
                if value >= self.p {
                    return Err(format!("row {row_index} column {column} is not canonical"));
                }
            }
        }
        if self.target.0.iter().any(|&value| value >= self.p) {
            return Err("target row is not canonical".into());
        }
        Ok(())
    }
}

pub fn system_from_query(query: &SparseJetQuery) -> Result<SparseSystem, String> {
    query.validate()?;
    let negative = query
        .curve
        .point_neg(Some(query.residual))
        .ok_or("finite residual negated to infinity")?;
    let system = SparseSystem {
        id: query.id.clone(),
        p: query.curve.p,
        rows: query
            .base
            .iter()
            .copied()
            .map(|point| jet_row(&query.curve, point))
            .collect(),
        target: jet_row(&query.curve, negative),
    };
    system.validate()?;
    Ok(system)
}

pub fn random_matroid_system(p: u64, size: usize, seed: u64) -> Result<SparseSystem, String> {
    if p <= 7 || p & 1 == 0 || size < ARITY {
        return Err("invalid random-matroid dimensions".into());
    }
    let mut state = seed;
    let mut next = || {
        state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut value = state;
        value = (value ^ (value >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        value = (value ^ (value >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        (value ^ (value >> 31)) % p
    };
    let rows = (0..size)
        .map(|_| JetRow(std::array::from_fn(|_| next())))
        .collect::<Vec<_>>();
    let support = [0, 1, 2, size / 2, size - 2, size - 1];
    let coefficients = std::array::from_fn::<_, ARITY, _>(|_| {
        let value = next();
        if value == 0 {
            1
        } else {
            value
        }
    });
    let mut target = [0_u64; JET_DIMENSION];
    for column in 0..JET_DIMENSION {
        let mut value = 0_u128;
        for position in 0..ARITY {
            value +=
                u128::from(coefficients[position]) * u128::from(rows[support[position]].0[column]);
        }
        target[column] = (value % u128::from(p)) as u64;
    }
    let system = SparseSystem {
        id: format!("random-matroid-p{p}-b{size}-seed{seed}"),
        p,
        rows,
        target: JetRow(target),
    };
    system.validate()?;
    let selected = std::array::from_fn(|position| system.rows[support[position]]);
    if solve_rows(
        &prime31_selector_sat::Curve {
            p,
            a: 0,
            b: 1,
            order: None,
        },
        &selected,
        system.target,
    )
    .is_none()
    {
        return Err("planted random-matroid support is not solvable".into());
    }
    Ok(system)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fixture::prime31_query;
    use crate::ir::{QueryClass, ARITY};

    #[test]
    fn query_and_random_controls_lower_to_the_same_ir() {
        let query = prime31_query(8, QueryClass::Positive).unwrap();
        let system = system_from_query(&query).unwrap();
        assert_eq!(system.rows.len(), 8);
        assert_eq!(system.p, query.curve.p);

        let random = random_matroid_system(query.curve.p, 8, 20_261_210).unwrap();
        let selected = std::array::from_fn::<_, ARITY, _>(|position| {
            random.rows[[0, 1, 2, 4, 6, 7][position]]
        });
        assert!(solve_rows(&query.curve, &selected, random.target).is_some());
    }
}
