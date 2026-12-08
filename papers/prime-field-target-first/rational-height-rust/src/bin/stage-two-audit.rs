//! Frozen stage-two audit over the preregistered 48 coordinate targets.
//! The bounded search is diagnostic: incomplete LLL or pair search is reported,
//! never promoted to a dimension or absence assertion.

use std::collections::BTreeSet;

use interval_hint_decoder::curve::{field_multiplication_count, Curve, Point};
use num_bigint::BigInt;
use num_traits::Zero;
use rational_height_relations::factor_base;
use rational_height_relations::rational::ArithmeticStats;
use rational_height_relations::stage_two_solver::{
    solve_stage_two, verify_resultant_witness, verify_stage_two_pair, BiQuartic,
    ProjectionDirection, StageTwoReport, StageTwoStatus, MAX_LLL_STEPS, MAX_PAIR_TESTS,
};

fn negate(point: Point, prime: u64) -> Point {
    match point {
        Point::Infinity => Point::Infinity,
        Point::Affine { x, y } => Point::Affine {
            x,
            y: if y == 0 { 0 } else { prime - y },
        },
    }
}

fn convolution(values: [i64; 9]) -> BiQuartic {
    let mut coefficients: [BigInt; 25] = std::array::from_fn(|_| BigInt::zero());
    for first_i in 0..3 {
        for first_j in 0..3 {
            for second_i in 0..3 {
                for second_j in 0..3 {
                    coefficients[(first_i + second_i) * 5 + first_j + second_j] +=
                        BigInt::from(values[first_i * 3 + first_j])
                            * BigInt::from(values[second_i * 3 + second_j]);
                }
            }
        }
    }
    BiQuartic { coefficients }
}

fn verify_relations(
    curve: &Curve,
    base_points: &BTreeSet<Point>,
    target: Point,
    relations: &[Vec<Point>],
) -> Result<(), String> {
    for relation in relations {
        if relation.len() != 2
            || !base_points.contains(&relation[0])
            || !base_points.contains(&relation[1])
            || curve.add(relation[0], relation[1]) != target
        {
            return Err(
                "returned pair failed independent base-membership or oriented-sum verification"
                    .into(),
            );
        }
    }
    Ok(())
}

fn replay_resultant_witnesses(report: &StageTwoReport) -> Result<(), String> {
    for pair in &report.tested_pairs {
        if pair.first == pair.second {
            return Err("resultant pair repeats one polynomial".into());
        }
        let first = report
            .certified_polynomials
            .get(pair.first)
            .ok_or("resultant witness first index is out of range")?;
        let second = report
            .certified_polynomials
            .get(pair.second)
            .ok_or("resultant witness second index is out of range")?;
        if let Some(witness) = &pair.first_projection {
            if witness.direction != ProjectionDirection::EliminateFirst {
                return Err("first projection slot has the wrong direction".into());
            }
            verify_resultant_witness(first, second, witness)?;
        }
        if let Some(witness) = &pair.second_projection {
            if witness.direction != ProjectionDirection::EliminateSecond {
                return Err("second projection slot has the wrong direction".into());
            }
            verify_resultant_witness(first, second, witness)?;
        }
    }
    if let Some((first, second)) = report.finite_pair {
        if !report.tested_pairs.iter().any(|pair| {
            pair.first == first
                && pair.second == second
                && pair.first_projection.is_some()
                && pair.second_projection.is_some()
        }) {
            return Err("selected finite pair lacks replayed projection certificates".into());
        }
    }
    Ok(())
}

fn positive_control() -> Result<(), String> {
    let constructor_started = field_multiplication_count();
    let curve = Curve::new(101, 6, 9, 83, Point::Affine { x: 0, y: 3 })?;
    let constructor_muls = field_multiplication_count() - constructor_started;
    let setup_started = field_multiplication_count();
    let mut setup_work = ArithmeticStats::default();
    let base = factor_base::build(&curve, 6, 9, 1, &mut setup_work)?;
    let setup_muls = field_multiplication_count() - setup_started;
    let target_started = field_multiplication_count();
    let target = curve.mul(2, curve.generator());
    let target_muls = field_multiplication_count() - target_started;
    let polynomials = [
        convolution([0, 5, 2, 5, -28, -4, 2, -4, 2]),
        convolution([0, 15, 6, 15, 17, -12, 6, -12, 6]),
    ];
    let solver_started = field_multiplication_count();
    let report = verify_stage_two_pair(&curve, 6, 9, &base, target, &polynomials, 1)?;
    let solver_muls = field_multiplication_count() - solver_started;
    let base_points: BTreeSet<_> = base.points.iter().map(|entry| entry.point).collect();
    let witness_started = field_multiplication_count();
    replay_resultant_witnesses(&report)?;
    verify_relations(&curve, &base_points, target, &report.recovered_relations)?;
    let generator_pair = vec![curve.generator(), curve.generator()];
    if report.finite_pair != Some((0, 1))
        || report.tested_pairs.len() != 1
        || report.tested_pairs[0].first_projection.is_none()
        || report.tested_pairs[0].second_projection.is_none()
        || report
            .candidate_weighted_l1_norms
            .iter()
            .any(|norm| norm >= &BigInt::from(101_u64).pow(2))
        || !report.recovered_relations.contains(&generator_pair)
    {
        return Err(
            "stage-two positive control failed norm, finite-witness, or G+G recovery".into(),
        );
    }
    let witness_muls = field_multiplication_count() - witness_started;
    println!("positive_control field=101 H=1 target=2G construction=integer_bivariate_self_convolution input_vectors=[[0,5,2,5,-28,-4,2,-4,2],[0,15,6,15,17,-12,6,-12,6]] grade=4 coefficients=25 strict_norm_bound=p_squared norms={:?} finite_pair={:?} tested_pairs={:?} recovered={:?}", report.candidate_weighted_l1_norms, report.finite_pair, report.tested_pairs, report.recovered_relations);
    println!("positive_work constructor_curve_field_muls={constructor_muls} target_generation_curve_field_muls={target_muls} setup_curve_field_muls={setup_muls} solver_curve_field_muls={solver_muls} witness_check_curve_field_muls={witness_muls} setup_arithmetic={setup_work:?} module={:?} solver={:?}", report.module_work, report.work);
    Ok(())
}

fn run() -> Result<(), String> {
    println!("scope=frozen_stage_two_audit solver_speedup_claim=false fields=101,509,1009 heights=1,2 targets=floor_i_n_over_9 cases=48 max_lll_steps={MAX_LLL_STEPS} max_pair_tests={MAX_PAIR_TESTS}");
    println!("certificate=grade_4_4_stage_two_H8_l1_strictly_less_than_p_squared finite_pair=two_modular_resultant_witnesses status_without_witness_is_not_dimension_assertion integer_and_lll_work_is_partial_ledger returned_reduced_basis_is_not_exhaustive_short_polynomial_set corpus_tuning=false");
    positive_control()?;
    let fixtures = [
        (101, 6, 9, 83, 0, 3),
        (509, 2, 10, 479, 3, 68),
        (1009, 4, 10, 1069, 0, 162),
    ];
    let mut cases = 0_u64;
    let mut nonempty_truth = 0_u64;
    let mut recovery_cases = 0_u64;
    let mut finite_witness_cases = 0_u64;
    let mut partial_lll_cases = 0_u64;
    let mut partial_pair_search_cases = 0_u64;
    let mut pair_cap_cases = 0_u64;
    let mut no_certified = 0_u64;
    let mut too_few = 0_u64;
    let mut no_finite_witness = 0_u64;
    let mut exhausted_grid = 0_u64;
    let mut extracted = 0_u64;

    for (p, a, b, n, gx, gy) in fixtures {
        let fixture_started = field_multiplication_count();
        let curve = Curve::new(p, a, b, n, Point::Affine { x: gx, y: gy })?;
        println!(
            "fixture field={p} a={a} b={b} order={n} constructor_curve_field_muls={}",
            field_multiplication_count() - fixture_started
        );
        for height in [1_u64, 2] {
            let setup_started = field_multiplication_count();
            let mut setup_work = ArithmeticStats::default();
            let base = factor_base::build(&curve, a, b, height, &mut setup_work)?;
            let setup_muls = field_multiplication_count() - setup_started;
            let base_points: BTreeSet<_> = base.points.iter().map(|entry| entry.point).collect();
            println!("base field={p} H={height} raw_residues={} columns={} signed_points={} setup_curve_field_muls={setup_muls} setup_arithmetic={setup_work:?}", base.raw_residue_count, base.abscissas.len(), base.points.len());
            for index in 1..=8 {
                let scalar = index * n / 9;
                let target_started = field_multiplication_count();
                let target = curve.mul(scalar, curve.generator());
                let target_muls = field_multiplication_count() - target_started;
                let truth_started = field_multiplication_count();
                let mut truth = Vec::new();
                for first in &base.points {
                    let second = curve.add(target, negate(first.point, p));
                    if base_points.contains(&second) {
                        truth.push(vec![first.point, second]);
                    }
                }
                let truth_muls = field_multiplication_count() - truth_started;
                let solver_started = field_multiplication_count();
                let report =
                    solve_stage_two(&curve, a, b, &base, target, MAX_LLL_STEPS, MAX_PAIR_TESTS)?;
                let solver_muls = field_multiplication_count() - solver_started;
                if !report.transform_verified
                    || !report.module_triangular_verified
                    || !report.module_containments_verified
                {
                    return Err("stage-two transform or module verification failed".into());
                }
                let witness_started = field_multiplication_count();
                replay_resultant_witnesses(&report)?;
                verify_relations(&curve, &base_points, target, &report.recovered_relations)?;
                let truth_set: BTreeSet<_> = truth.iter().cloned().collect();
                let recovered_set: BTreeSet<_> =
                    report.recovered_relations.iter().cloned().collect();
                if report
                    .recovered_relations
                    .iter()
                    .any(|pair| !truth_set.contains(pair))
                {
                    return Err("stage-two solver produced a false-positive ordered pair".into());
                }
                if report.finite_pair.is_some()
                    && (report.recovered_relations.len() != truth.len()
                        || recovered_set != truth_set)
                {
                    return Err(format!("finite witnessed pair did not recover full bounded coordinate truth at field={p},H={height},target={scalar}"));
                }
                let witness_muls = field_multiplication_count() - witness_started;

                cases += 1;
                nonempty_truth += u64::from(!truth.is_empty());
                recovery_cases += u64::from(!report.recovered_relations.is_empty());
                finite_witness_cases += u64::from(report.finite_pair.is_some());
                partial_lll_cases += u64::from(!report.lll_complete);
                partial_pair_search_cases += u64::from(!report.pair_search_complete);
                pair_cap_cases +=
                    u64::from(!report.pair_search_complete && report.finite_pair.is_none());
                match report.status {
                    StageTwoStatus::TargetInfinity => {
                        return Err("frozen target unexpectedly reached infinity".into())
                    }
                    StageTwoStatus::NoCertifiedPolynomial => no_certified += 1,
                    StageTwoStatus::TooFewCertificates => too_few += 1,
                    StageTwoStatus::NoFinitePairWitnessFound => no_finite_witness += 1,
                    StageTwoStatus::ExhaustedBoundedGrid => exhausted_grid += 1,
                    StageTwoStatus::ExtractedRelation => extracted += 1,
                }
                println!("case field={p} H={height} target={scalar} truth_relations={} status={:?} lll_complete={} lll_reduced={} pair_search_complete={} certified_polynomials={} tested_pairs={} finite_pair={:?} recovered_relations={} first_witness={:?}", truth.len(), report.status, report.lll_complete, report.lll_reduced, report.pair_search_complete, report.certified_polynomials.len(), report.tested_pairs.len(), report.finite_pair, report.verified_relations, report.first_witness);
                println!("module field={p} H={height} target={scalar} source_coefficients={:?} triangular_basis={:?} scaled_basis={:?} exponents={:?} triangular_verified={} containments_verified={}", report.source_coefficients, report.triangular_basis, report.scaled_module_basis, report.module_exponents, report.module_triangular_verified, report.module_containments_verified);
                println!("lattice field={p} H={height} target={scalar} input={:?} reduced={:?} transformation={:?}", report.input_basis, report.reduced_basis, report.transformation);
                println!("certificates field={p} H={height} target={scalar} weighted_l1_norms={:?} polynomials={:?}", report.candidate_weighted_l1_norms, report.certified_polynomials);
                println!("resultant_witnesses field={p} H={height} target={scalar} first_and_all_ordered_pairs={:?}", report.tested_pairs);
                println!(
                    "recovery field={p} H={height} target={scalar} all_ordered_pairs={:?}",
                    report.recovered_relations
                );
                println!("work field={p} H={height} target={scalar} target_generation_curve_field_muls={target_muls} setup_curve_field_muls={setup_muls} truth_curve_field_muls={truth_muls} solver_curve_field_muls={solver_muls} witness_check_curve_field_muls={witness_muls} truth_group_subtractions={} lll_partial_ledger={:?} bigint_partial_module_ledger={:?} bigint_partial_solver_ledger={:?}", base.points.len(), report.lll_work, report.module_work, report.work);
            }
        }
    }
    if cases != 48 {
        return Err(format!("frozen corpus case count changed: {cases}"));
    }
    println!("summary cases={cases} nonempty_truth={nonempty_truth} recovery_cases={recovery_cases} finite_witness_cases={finite_witness_cases} partial_lll_cases={partial_lll_cases} partial_pair_search_cases={partial_pair_search_cases} pair_cap_without_witness_cases={pair_cap_cases} status_no_certified={no_certified} status_too_few={too_few} status_no_finite_witness={no_finite_witness} status_exhausted_grid={exhausted_grid} status_extracted={extracted}");
    Ok(())
}

fn main() {
    if std::env::args().len() != 1 {
        eprintln!("usage: stage-two-audit");
        std::process::exit(2);
    }
    if let Err(error) = run() {
        eprintln!("stage-two audit failed: {error}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn old_nine_vector_squares_verify_and_recover_g_plus_g() {
        super::positive_control().unwrap();
    }
}
