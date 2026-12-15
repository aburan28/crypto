use crate::ir::{jet_row, JetRow, SparseJetQuery, ARITY, JET_DIMENSION};
use prime31_selector_sat::Curve;

pub fn determinant(curve: &Curve, mut matrix: [[u64; JET_DIMENSION]; JET_DIMENSION]) -> u64 {
    let mut result = 1_u64;
    for column in 0..JET_DIMENSION {
        let Some(pivot) = (column..JET_DIMENSION).find(|&row| matrix[row][column] != 0) else {
            return 0;
        };
        if pivot != column {
            matrix.swap(pivot, column);
            result = curve.neg(result);
        }
        let pivot_value = matrix[column][column];
        result = curve.mul(result, pivot_value);
        let inverse = curve
            .inverse(pivot_value)
            .expect("nonzero pivot is invertible");
        for row in column + 1..JET_DIMENSION {
            if matrix[row][column] == 0 {
                continue;
            }
            let factor = curve.mul(matrix[row][column], inverse);
            for entry in column..JET_DIMENSION {
                matrix[row][entry] =
                    curve.sub(matrix[row][entry], curve.mul(factor, matrix[column][entry]));
            }
        }
    }
    result
}

pub fn support_determinant(
    query: &SparseJetQuery,
    support: &[usize; ARITY],
) -> Result<u64, String> {
    crate::ir::validate_support(query.base.len(), support)?;
    let negative = query
        .curve
        .point_neg(Some(query.residual))
        .ok_or("finite residual negated to infinity")?;
    let mut matrix = [[0_u64; JET_DIMENSION]; JET_DIMENSION];
    for (row, &index) in support.iter().enumerate() {
        matrix[row] = jet_row(&query.curve, query.base[index]).0;
    }
    matrix[ARITY] = jet_row(&query.curve, negative).0;
    Ok(determinant(&query.curve, matrix))
}

/// Solve `sum_i coefficient_i * base_row_i = target_row`.
///
/// Returns `None` unless the six base rows have full column rank and the
/// seven equations are consistent.
pub fn solve_rows(
    curve: &Curve,
    base_rows: &[JetRow; ARITY],
    target: JetRow,
) -> Option<[u64; ARITY]> {
    let mut augmented = [[0_u64; ARITY + 1]; JET_DIMENSION];
    for equation in 0..JET_DIMENSION {
        for variable in 0..ARITY {
            augmented[equation][variable] = base_rows[variable].0[equation];
        }
        augmented[equation][ARITY] = target.0[equation];
    }

    let mut pivot_rows = [usize::MAX; ARITY];
    let mut rank = 0_usize;
    for column in 0..ARITY {
        let pivot = (rank..JET_DIMENSION).find(|&row| augmented[row][column] != 0)?;
        augmented.swap(rank, pivot);
        let inverse = curve.inverse(augmented[rank][column])?;
        for entry in augmented[rank].iter_mut().take(ARITY + 1).skip(column) {
            *entry = curve.mul(*entry, inverse);
        }
        for row in 0..JET_DIMENSION {
            if row == rank || augmented[row][column] == 0 {
                continue;
            }
            let factor = augmented[row][column];
            for entry in column..=ARITY {
                augmented[row][entry] = curve.sub(
                    augmented[row][entry],
                    curve.mul(factor, augmented[rank][entry]),
                );
            }
        }
        pivot_rows[column] = rank;
        rank += 1;
    }
    for row in augmented.iter().take(JET_DIMENSION).skip(rank) {
        if row[..ARITY].iter().all(|&entry| entry == 0) && row[ARITY] != 0 {
            return None;
        }
    }
    let mut solution = [0_u64; ARITY];
    for column in 0..ARITY {
        solution[column] = augmented[pivot_rows[column]][ARITY];
    }
    Some(solution)
}

pub fn solve_sparse_span(
    query: &SparseJetQuery,
    support: &[usize; ARITY],
) -> Result<Option<[u64; ARITY]>, String> {
    crate::ir::validate_support(query.base.len(), support)?;
    let rows = std::array::from_fn(|position| jet_row(&query.curve, query.base[support[position]]));
    let negative = query
        .curve
        .point_neg(Some(query.residual))
        .ok_or("finite residual negated to infinity")?;
    Ok(
        solve_rows(&query.curve, &rows, jet_row(&query.curve, negative))
            .filter(|solution| solution.iter().all(|&coefficient| coefficient != 0)),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fixture::toy_curve;

    #[test]
    fn determinant_handles_identity_and_singular_matrices() {
        let curve = toy_curve(31).unwrap();
        let mut identity = [[0_u64; JET_DIMENSION]; JET_DIMENSION];
        for (index, row) in identity.iter_mut().enumerate() {
            row[index] = 1;
        }
        assert_eq!(determinant(&curve, identity), 1);
        identity[6] = identity[5];
        assert_eq!(determinant(&curve, identity), 0);
    }
}
