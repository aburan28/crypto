use crate::fixture::eligible_toy_queries;
use crate::ir::{
    direct_support_matches, for_each_support, jet_row, truth_supports, JetRow, SparseJetQuery,
    ARITY, JET_DIMENSION,
};
use prime31_selector_sat::{AffinePoint, Curve};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct MutationWitness {
    pub field: u64,
    pub query_id: String,
    pub selected_indices: Vec<usize>,
    pub coefficients: Vec<u64>,
    pub canonical_accepts: bool,
    pub mutated_accepts: bool,
    pub detail: String,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct MutationControl {
    pub name: String,
    pub status: String,
    pub analysis: String,
    pub solver_confirmation_required: bool,
    pub queries_examined: usize,
    pub assignments_examined: usize,
    pub witness: Option<MutationWitness>,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct MutationCensus {
    pub schema: String,
    pub controls: Vec<MutationControl>,
    pub algebraic_controls_rejected: usize,
    pub algebraic_controls_indeterminate: usize,
    pub duplicate_block_control_status: String,
    pub pcc: String,
}

pub fn mutation_census() -> Result<MutationCensus, String> {
    let queries = [31_u64, 127]
        .into_iter()
        .map(eligible_toy_queries)
        .collect::<Result<Vec<_>, _>>()?
        .into_iter()
        .flatten()
        .collect::<Vec<_>>();
    let mut final_coefficient = six_support_mutation(
        "final-jet-coefficient-5-to-4",
        &queries,
        mutated_final_coefficient_system,
    )?;
    if final_coefficient.status == "indeterminate" {
        final_coefficient.analysis = "no mismatch exists on these fields: the mutated last column equals (4/5) times the canonical last column plus (a/5) times the y column, an invertible basis change".into();
    }
    let mut controls = vec![
        final_coefficient,
        six_support_mutation("target-sign", &queries, |query| {
            let rows = query
                .base
                .iter()
                .copied()
                .map(|point| jet_row(&query.curve, point))
                .collect();
            Ok((rows, jet_row(&query.curve, query.residual)))
        })?,
        six_support_mutation("omit-final-jet-column", &queries, |query| {
            let (mut rows, mut target) = canonical_system(query)?;
            for row in &mut rows {
                row.0[JET_DIMENSION - 1] = 0;
            }
            target.0[JET_DIMENSION - 1] = 0;
            Ok((rows, target))
        })?,
        allow_zero_coefficient_mutation(&queries)?,
        lower_weight_mutation("at-most-six", &queries, false)?,
        lower_weight_mutation("repeated-ordered-selector", &queries, true)?,
        six_support_mutation("swap-one-public-mux-leaf", &queries, |query| {
            let (mut rows, target) = canonical_system(query)?;
            let left = rows[0].0[JET_DIMENSION - 1];
            rows[0].0[JET_DIMENSION - 1] = rows[1].0[JET_DIMENSION - 1];
            rows[1].0[JET_DIMENSION - 1] = left;
            Ok((rows, target))
        })?,
    ];
    controls.push(duplicate_block_witness(&queries)?);
    let algebraic_controls_rejected = controls[..7]
        .iter()
        .filter(|control| control.status == "rejected")
        .count();
    let algebraic_controls_indeterminate = 7 - algebraic_controls_rejected;
    Ok(MutationCensus {
        schema: "prime.sixterm-sparse-jet-mutation-census/v1".into(),
        duplicate_block_control_status: controls[7].status.clone(),
        controls,
        algebraic_controls_rejected,
        algebraic_controls_indeterminate,
        pcc: "unverified".into(),
    })
}

fn six_support_mutation(
    name: &str,
    queries: &[SparseJetQuery],
    mutate: impl Fn(&SparseJetQuery) -> Result<(Vec<JetRow>, JetRow), String>,
) -> Result<MutationControl, String> {
    let mut assignments_examined = 0;
    for (query_index, query) in queries.iter().enumerate() {
        let (rows, target) = mutate(query)?;
        let mut witness = None;
        for_each_support(query.base.len(), |support| {
            if witness.is_some() {
                return;
            }
            assignments_examined += 1;
            let selected = support.iter().map(|&index| rows[index]).collect::<Vec<_>>();
            let solution = span_solution(&query.curve, &selected, target);
            let mutated_accepts = solution
                .as_ref()
                .is_some_and(|values| values.iter().all(|&value| value != 0));
            let canonical_accepts =
                direct_support_matches(query, support).expect("generated tiny support is valid");
            if canonical_accepts != mutated_accepts {
                witness = Some(MutationWitness {
                    field: query.curve.p,
                    query_id: query.id.clone(),
                    selected_indices: support.to_vec(),
                    coefficients: solution.unwrap_or_default(),
                    canonical_accepts,
                    mutated_accepts,
                    detail: "canonical EC truth differs from the mutated sparse-span predicate"
                        .into(),
                });
            }
        });
        if witness.is_some() {
            return Ok(control(
                name,
                query_index + 1,
                assignments_examined,
                witness,
            ));
        }
    }
    Ok(control(name, queries.len(), assignments_examined, None))
}

fn allow_zero_coefficient_mutation(queries: &[SparseJetQuery]) -> Result<MutationControl, String> {
    let mut assignments_examined = 0;
    for (query_index, query) in queries.iter().enumerate() {
        let (rows, target) = canonical_system(query)?;
        let mut witness = None;
        for_each_support(query.base.len(), |support| {
            if witness.is_some() {
                return;
            }
            assignments_examined += 1;
            let selected = support.iter().map(|&index| rows[index]).collect::<Vec<_>>();
            let solution = span_solution(&query.curve, &selected, target);
            let mutated_accepts = solution.is_some();
            let canonical_accepts = solution
                .as_ref()
                .is_some_and(|values| values.iter().all(|&value| value != 0));
            if canonical_accepts != mutated_accepts {
                witness = Some(MutationWitness {
                    field: query.curve.p,
                    query_id: query.id.clone(),
                    selected_indices: support.to_vec(),
                    coefficients: solution.unwrap_or_default(),
                    canonical_accepts,
                    mutated_accepts,
                    detail: "the mutated ordered encoding admits a zero selected coefficient"
                        .into(),
                });
            }
        });
        if witness.is_some() {
            return Ok(control(
                "allow-zero-selected-coefficient",
                query_index + 1,
                assignments_examined,
                witness,
            ));
        }
    }
    let random_witness = random_allow_zero_witness()?;
    Ok(control(
        "allow-zero-selected-coefficient",
        queries.len() + 1,
        assignments_examined + 1,
        Some(random_witness),
    ))
}

fn lower_weight_mutation(
    name: &str,
    queries: &[SparseJetQuery],
    expand_to_repeated_six: bool,
) -> Result<MutationControl, String> {
    let mut assignments_examined = 0;
    for (query_index, query) in queries.iter().enumerate() {
        let (rows, target) = canonical_system(query)?;
        for width in 1..ARITY {
            let mut witness = None;
            for_each_combination(query.base.len(), width, |support| {
                if witness.is_some() {
                    return;
                }
                assignments_examined += 1;
                let selected = support.iter().map(|&index| rows[index]).collect::<Vec<_>>();
                let Some(coefficients) = span_solution(&query.curve, &selected, target) else {
                    return;
                };
                if coefficients.contains(&0) {
                    return;
                }
                let (indices, coefficients, detail) = if expand_to_repeated_six {
                    let (indices, coefficients) =
                        expand_with_repetitions(query.curve.p, support.to_vec(), coefficients);
                    (
                        indices,
                        coefficients,
                        "six nonzero selector coefficients with repeated adjacent indices collapse to this lower-weight span".into(),
                    )
                } else {
                    (
                        support.to_vec(),
                        coefficients,
                        "the at-most-six mutation admits a nonzero lower-weight span".into(),
                    )
                };
                witness = Some(MutationWitness {
                    field: query.curve.p,
                    query_id: query.id.clone(),
                    selected_indices: indices,
                    coefficients,
                    canonical_accepts: false,
                    mutated_accepts: true,
                    detail,
                });
            });
            if witness.is_some() {
                return Ok(control(
                    name,
                    query_index + 1,
                    assignments_examined,
                    witness,
                ));
            }
        }
    }
    let random_witness = random_lower_weight_witness(expand_to_repeated_six)?;
    Ok(control(
        name,
        queries.len() + 1,
        assignments_examined + 1,
        Some(random_witness),
    ))
}

fn duplicate_block_witness(queries: &[SparseJetQuery]) -> Result<MutationControl, String> {
    for (query_index, query) in queries.iter().enumerate() {
        let truth = truth_supports(query)?;
        if truth.len() == 2 {
            return Ok(MutationControl {
                name: "repeat-first-block-after-second-model".into(),
                status: "witness-ready".into(),
                analysis: "an exact two-output toy query makes the unblocked second support the only possible third model".into(),
                solver_confirmation_required: true,
                queries_examined: query_index + 1,
                assignments_examined: 0,
                witness: Some(MutationWitness {
                    field: query.curve.p,
                    query_id: query.id.clone(),
                    selected_indices: truth[1].to_vec(),
                    coefficients: Vec::new(),
                    canonical_accepts: false,
                    mutated_accepts: true,
                    detail: format!(
                        "after blocking {:?}, decode {:?}; copying the first block leaves the second support unblocked",
                        truth[0], truth[1]
                    ),
                }),
            });
        }
    }
    Ok(MutationControl {
        name: "repeat-first-block-after-second-model".into(),
        status: "indeterminate".into(),
        analysis: "the exhaustive toy census supplied no exact two-output query".into(),
        solver_confirmation_required: true,
        queries_examined: queries.len(),
        assignments_examined: 0,
        witness: None,
    })
}

fn control(
    name: &str,
    queries_examined: usize,
    assignments_examined: usize,
    witness: Option<MutationWitness>,
) -> MutationControl {
    MutationControl {
        name: name.into(),
        status: if witness.is_some() {
            "rejected".into()
        } else {
            "indeterminate".into()
        },
        analysis: if witness.is_some() {
            "concrete canonical-versus-mutated assignment mismatch found".into()
        } else {
            "no distinguishing assignment found on the complete F31/F127 toy domain".into()
        },
        solver_confirmation_required: false,
        queries_examined,
        assignments_examined,
        witness,
    }
}

fn random_lower_weight_witness(repeat_to_six: bool) -> Result<MutationWitness, String> {
    let p = 2_147_483_647_u64;
    for seed in 0..1_000_u64 {
        let system = crate::system::random_matroid_system(p, 8, seed)?;
        let indices = vec![0, 1, 2, 3, 4];
        let coefficients = vec![1, 2, 3, 4, 5];
        let target = linear_combination(p, &system.rows, &indices, &coefficients);
        let six_rows = system.rows[..ARITY].to_vec();
        let Some(six_solution) = span_solution(
            &Curve {
                p,
                a: 0,
                b: 1,
                order: None,
            },
            &six_rows,
            target,
        ) else {
            continue;
        };
        if six_solution[..5] != coefficients || six_solution[5] != 0 {
            continue;
        }
        let (selected_indices, coefficients, detail) = if repeat_to_six {
            let (indices, coefficients) = expand_with_repetitions(p, indices, coefficients);
            (
                indices,
                coefficients,
                "deterministic random-matroid control: repeated nonzero selectors collapse to a planted weight-five span".into(),
            )
        } else {
            (
                indices,
                coefficients,
                "deterministic random-matroid control: the at-most-six predicate admits a planted nonzero weight-five span".into(),
            )
        };
        return Ok(MutationWitness {
            field: p,
            query_id: format!("random-matroid-weight-five-seed{seed}"),
            selected_indices,
            coefficients,
            canonical_accepts: false,
            mutated_accepts: true,
            detail,
        });
    }
    Err("failed to construct deterministic lower-weight random-matroid witness".into())
}

fn random_allow_zero_witness() -> Result<MutationWitness, String> {
    let p = 2_147_483_647_u64;
    for seed in 0..1_000_u64 {
        let system = crate::system::random_matroid_system(p, 8, seed)?;
        let indices = vec![0, 1, 2, 3, 4];
        let coefficients = vec![1, 2, 3, 4, 5];
        let target = linear_combination(p, &system.rows, &indices, &coefficients);
        let six_rows = system.rows[..ARITY].to_vec();
        let Some(six_solution) = span_solution(
            &Curve {
                p,
                a: 0,
                b: 1,
                order: None,
            },
            &six_rows,
            target,
        ) else {
            continue;
        };
        if six_solution[..5] == coefficients && six_solution[5] == 0 {
            return Ok(MutationWitness {
                field: p,
                query_id: format!("random-matroid-weight-five-seed{seed}"),
                selected_indices: (0..ARITY).collect(),
                coefficients: six_solution,
                canonical_accepts: false,
                mutated_accepts: true,
                detail: "deterministic random-matroid control: a six-row solution has a zero sixth coefficient because the target was planted at weight five".into(),
            });
        }
    }
    Err("failed to construct deterministic allow-zero random-matroid witness".into())
}

fn linear_combination(p: u64, rows: &[JetRow], indices: &[usize], coefficients: &[u64]) -> JetRow {
    JetRow(
        std::array::from_fn(|column| {
            indices
                .iter()
                .zip(coefficients)
                .fold(0_u128, |sum, (&index, &coefficient)| {
                    sum + u128::from(coefficient) * u128::from(rows[index].0[column])
                })
                % u128::from(p)
        })
        .map(|value| value as u64),
    )
}

fn canonical_system(query: &SparseJetQuery) -> Result<(Vec<JetRow>, JetRow), String> {
    let negative = query
        .curve
        .point_neg(Some(query.residual))
        .ok_or("finite residual negated to infinity")?;
    Ok((
        query
            .base
            .iter()
            .copied()
            .map(|point| jet_row(&query.curve, point))
            .collect(),
        jet_row(&query.curve, negative),
    ))
}

fn mutated_final_coefficient_system(
    query: &SparseJetQuery,
) -> Result<(Vec<JetRow>, JetRow), String> {
    let negative = query
        .curve
        .point_neg(Some(query.residual))
        .ok_or("finite residual negated to infinity")?;
    Ok((
        query
            .base
            .iter()
            .copied()
            .map(|point| final_four_jet_row(&query.curve, point))
            .collect(),
        final_four_jet_row(&query.curve, negative),
    ))
}

fn final_four_jet_row(curve: &Curve, point: AffinePoint) -> JetRow {
    let mut row = jet_row(curve, point);
    let x2 = curve.mul(point.x, point.x);
    row.0[JET_DIMENSION - 1] = curve.mul(point.y, curve.add(curve.mul(4, x2), curve.a));
    row
}

fn span_solution(curve: &Curve, rows: &[JetRow], target: JetRow) -> Option<Vec<u64>> {
    let variables = rows.len();
    let mut augmented = vec![vec![0_u64; variables + 1]; JET_DIMENSION];
    for equation in 0..JET_DIMENSION {
        for variable in 0..variables {
            augmented[equation][variable] = rows[variable].0[equation];
        }
        augmented[equation][variables] = target.0[equation];
    }
    let mut pivot_rows = vec![usize::MAX; variables];
    let mut rank = 0;
    for column in 0..variables {
        let pivot = (rank..JET_DIMENSION).find(|&row| augmented[row][column] != 0)?;
        augmented.swap(rank, pivot);
        let inverse = curve.inverse(augmented[rank][column])?;
        for value in augmented[rank].iter_mut().take(variables + 1).skip(column) {
            *value = curve.mul(*value, inverse);
        }
        for row in 0..JET_DIMENSION {
            if row == rank || augmented[row][column] == 0 {
                continue;
            }
            let factor = augmented[row][column];
            for entry in column..=variables {
                augmented[row][entry] = curve.sub(
                    augmented[row][entry],
                    curve.mul(factor, augmented[rank][entry]),
                );
            }
        }
        pivot_rows[column] = rank;
        rank += 1;
    }
    for row in augmented.iter().skip(rank) {
        if row[..variables].iter().all(|&entry| entry == 0) && row[variables] != 0 {
            return None;
        }
    }
    Some(
        pivot_rows
            .into_iter()
            .map(|row| augmented[row][variables])
            .collect(),
    )
}

fn for_each_combination(size: usize, width: usize, mut visit: impl FnMut(&[usize])) {
    fn recurse(
        size: usize,
        width: usize,
        start: usize,
        current: &mut Vec<usize>,
        visit: &mut impl FnMut(&[usize]),
    ) {
        if current.len() == width {
            visit(current);
            return;
        }
        let needed = width - current.len();
        for index in start..=size - needed {
            current.push(index);
            recurse(size, width, index + 1, current, visit);
            current.pop();
        }
    }
    let mut current = Vec::with_capacity(width);
    recurse(size, width, 0, &mut current, &mut visit);
}

fn expand_with_repetitions(
    p: u64,
    mut indices: Vec<usize>,
    mut coefficients: Vec<u64>,
) -> (Vec<usize>, Vec<u64>) {
    while indices.len() < ARITY {
        let value = coefficients[0];
        let left = if value == 1 { 2 } else { 1 };
        let right = (value + p - left) % p;
        debug_assert!(left != 0 && right != 0);
        indices.insert(0, indices[0]);
        coefficients[0] = left;
        coefficients.insert(1, right);
    }
    (indices, coefficients)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixed_mutations_have_tiny_witnesses() {
        let census = mutation_census().unwrap();
        assert_eq!(census.algebraic_controls_rejected, 6);
        assert_eq!(census.algebraic_controls_indeterminate, 1);
        assert_eq!(census.controls[0].status, "indeterminate");
        assert_eq!(census.duplicate_block_control_status, "witness-ready");
    }
}
