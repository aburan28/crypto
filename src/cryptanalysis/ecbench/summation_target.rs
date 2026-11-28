//! Matched full/folded target search for prime-field summation roots.
//!
//! The signed binary basis is deliberately target-complete. This is a table
//! layout diagnostic with replayable certificates, not an ECDLP complexity
//! claim.

use std::collections::BTreeMap;
use std::time::Instant;

use serde_json::json;

use super::exact_scalar::ExactScalar;
use super::methods::{
    unpriced_of, ParamDecl, PhaseRecord, ResolvedMethod, SolveReport, SolverStats,
};
use crate::cryptanalysis::ic_boundary::{CountedGroup, GroupOps, PrimeInstance, PrimePoint};
use crate::cryptanalysis::ic_measurement::{self as measurement, Phase};
use crate::cryptanalysis::prime_fast::FastCurve;
use crate::cryptanalysis::prime_summation_roots::{
    prepare_target_search, query_prepared_target, verify_target_query, SummationRootWorkspace,
    TargetSearchConfig, TargetTableMode,
};

pub const ID: &str = "ic.summation_target_v1";

pub const PARAMS: &[ParamDecl] = &[
    ParamDecl {
        name: "table_mode",
        default: None,
        help: "full or negation_folded; changes only the right-table representation",
    },
    ParamDecl {
        name: "left_bits",
        default: None,
        help: "fixed number of variable sign bits enumerated on the left",
    },
    ParamDecl {
        name: "max_states",
        default: None,
        help: "hard bound on left plus enumerated right states",
    },
];

fn table_mode(method: &ResolvedMethod) -> Result<TargetTableMode, String> {
    match method.params["table_mode"].as_str() {
        "full" => Ok(TargetTableMode::Full),
        "negation_folded" => Ok(TargetTableMode::NegationFolded),
        other => Err(format!(
            "summation target table_mode must be full or negation_folded, not `{other}`"
        )),
    }
}

fn parameter_usize(method: &ResolvedMethod, name: &str) -> Result<usize, String> {
    method.params[name]
        .parse::<usize>()
        .map_err(|_| format!("summation target parameter `{name}` is not an integer"))
}

/// The number of points in the target-complete signed binary basis.
pub fn basis_bits(r: u64) -> Result<usize, String> {
    if r < 3 || r.is_multiple_of(2) {
        return Err("summation target search needs an odd subgroup order at least 3".into());
    }
    Ok((u64::BITS - (r - 1).leading_zeros()) as usize)
}

pub fn applicable(method: &ResolvedMethod, instance: &PrimeInstance) -> Result<(), String> {
    let mode = table_mode(method)?;
    let bits = basis_bits(instance.r)?;
    let sign_bits = bits - 1;
    let left_bits = parameter_usize(method, "left_bits")?;
    let max_states = parameter_usize(method, "max_states")?;
    if left_bits > sign_bits {
        return Err(format!(
            "summation target left_bits={left_bits} exceeds {sign_bits} sign bits"
        ));
    }
    if max_states == 0 {
        return Err("summation target max_states must be positive".into());
    }
    let right_bits = sign_bits - left_bits;
    let right_enumerated_bits = match mode {
        TargetTableMode::Full => right_bits,
        TargetTableMode::NegationFolded => right_bits.saturating_sub(1),
    };
    let left = 1usize
        .checked_shl(left_bits as u32)
        .ok_or("summation target left state count overflows usize")?;
    let right = 1usize
        .checked_shl(right_enumerated_bits as u32)
        .ok_or("summation target right state count overflows usize")?;
    let states = left
        .checked_add(right)
        .ok_or("summation target total state count overflows usize")?;
    if states > max_states {
        return Err(format!(
            "summation target needs {states} states, above max_states={max_states}"
        ));
    }
    Ok(())
}

fn phase(name: &str, wall_ns: u64, native: BTreeMap<String, u64>) -> PhaseRecord {
    PhaseRecord {
        name: name.into(),
        wall_ns: Some(wall_ns),
        native,
        ..Default::default()
    }
}

pub fn solve(
    method: &ResolvedMethod,
    instance: &PrimeInstance,
    target: PrimePoint,
) -> Result<SolveReport, String> {
    applicable(method, instance)?;
    if target.infinity {
        return Err("summation target diagnostic requires an affine target".into());
    }
    let mode = table_mode(method)?;
    let left_bits = parameter_usize(method, "left_bits")?;
    let max_states = parameter_usize(method, "max_states")?;
    let bits = basis_bits(instance.r)?;

    let solve_started = Instant::now();
    let setup_started = Instant::now();
    let curve = FastCurve::new(
        "ecbench-summation-target",
        instance.curve.p,
        instance.curve.a,
        instance.curve.b,
        instance.r,
    );
    let generator = curve.point(instance.generator.0, instance.generator.1);
    let mut powers = Vec::with_capacity(bits);
    let mut power = generator;
    powers.push(power);
    for _ in 1..bits {
        power = curve
            .double(power)
            .ok_or("a binary-basis point unexpectedly doubled to infinity")?;
        powers.push(power);
    }
    // P0 is fixed positive at the high bit; the sign mask addresses the low
    // powers in ascending order. Every signed scalar is 1 + 2*mask.
    let mut points = Vec::with_capacity(bits);
    points.push(powers[bits - 1]);
    points.extend_from_slice(&powers[..bits - 1]);
    let prepared = prepare_target_search(
        &curve,
        &points,
        1,
        max_states,
        TargetSearchConfig {
            table_mode: mode,
            left_bits: Some(left_bits),
        },
    )
    .map_err(|error| error.to_string())?;
    let setup_wall_ns = setup_started.elapsed().as_nanos() as u64;

    let mut workspace = SummationRootWorkspace::default();
    measurement::begin_online(Phase::TargetQuery);
    let query_started = Instant::now();
    let query = query_prepared_target(&curve, &prepared, &[target.x], &mut workspace)
        .map_err(|error| error.to_string())?;
    let query_wall_ns = query_started.elapsed().as_nanos() as u64;

    measurement::mark(Phase::TargetRelationCheck);
    let verification_started = Instant::now();
    let sum = verify_target_query(&curve, &prepared, &query)
        .map_err(|error| error.to_string())?
        .ok_or("target-complete summation basis returned no certificate")?;
    let mask = query
        .sign_mask
        .ok_or("summation target hit omitted its sign mask")?;

    measurement::mark(Phase::TargetDescent);
    let represented = ((1u128 + 2 * u128::from(mask)) % u128::from(instance.r)) as u64;
    let recovered = if sum.y == target.y {
        represented
    } else if sum.y == (instance.curve.p - target.y) % instance.curve.p {
        if represented == 0 {
            0
        } else {
            instance.r - represented
        }
    } else {
        return Err("summation certificate x matched but its y orientation did not".into());
    };

    measurement::mark(Phase::RecoveryCheck);
    let mut check_ops = GroupOps::default();
    if instance
        .curve
        .mul(&mut check_ops, instance.generator_point(), recovered)
        != target
    {
        return Err("summation certificate recovered a scalar that does not reproduce Q".into());
    }
    measurement::end_online();
    let verification_wall_ns = verification_started.elapsed().as_nanos() as u64;

    let right_initial_adds = match mode {
        TargetTableMode::Full => prepared.right_bits(),
        TargetTableMode::NegationFolded => prepared.right_bits().saturating_sub(1),
    };
    let setup_adds = left_bits
        .saturating_add(prepared.left_count().saturating_sub(1))
        .saturating_add(right_initial_adds)
        .saturating_add(prepared.right_enumerated_count().saturating_sub(1));
    let mut counters = BTreeMap::from([
        ("basis_points".into(), bits as u64),
        ("left_states".into(), prepared.left_count() as u64),
        (
            "right_signed_states".into(),
            prepared.right_signed_count() as u64,
        ),
        (
            "right_enumerated_states".into(),
            prepared.right_enumerated_count() as u64,
        ),
        (
            "right_unique_keys".into(),
            prepared.right_unique_count() as u64,
        ),
        (
            "basis_doublings_uncharged".into(),
            bits.saturating_sub(1) as u64,
        ),
        ("table_additions_uncharged".into(), setup_adds as u64),
        (
            "query_batched_additions_uncharged".into(),
            query
                .signed_targets_examined
                .saturating_mul(prepared.left_count()) as u64,
        ),
        (
            "query_table_lookups_uncharged".into(),
            query.table_lookups as u64,
        ),
        (
            "certificate_replay_additions_uncharged".into(),
            bits.saturating_sub(1) as u64,
        ),
    ]);
    counters.retain(|_, count| *count > 0);
    let unpriced = unpriced_of(&counters);
    let phases = vec![
        phase(
            "setup",
            setup_wall_ns,
            BTreeMap::from([
                ("left_states".into(), prepared.left_count() as u64),
                (
                    "right_enumerated_states".into(),
                    prepared.right_enumerated_count() as u64,
                ),
                (
                    "right_unique_keys".into(),
                    prepared.right_unique_count() as u64,
                ),
            ]),
        ),
        phase(
            "search",
            query_wall_ns,
            BTreeMap::from([
                (
                    "signed_targets_examined".into(),
                    query.signed_targets_examined as u64,
                ),
                ("table_lookups".into(), query.table_lookups as u64),
            ]),
        ),
        PhaseRecord {
            name: "internal_verification".into(),
            adds: check_ops.adds,
            doubles: check_ops.doubles,
            scalar_mults: check_ops.scalar_mults,
            gae: check_ops.gae(),
            wall_ns: Some(verification_wall_ns),
            native: BTreeMap::from([("certificate_replays".into(), 1)]),
            work_native: BTreeMap::new(),
        },
    ];

    Ok(SolveReport {
        recovered: Some(ExactScalar::from(recovered)),
        exhausted: false,
        total_gae: check_ops.gae(),
        automorphisms_used: u32::from(mode == TargetTableMode::NegationFolded) + 1,
        phases,
        counters,
        unpriced,
        deterministic: true,
        nondeterminism: Vec::new(),
        solve_wall_ns: solve_started.elapsed().as_nanos() as u64,
        factor_base: None,
        detail: json!({
            "diagnostic": "prime-field point-origin summation target search",
            "claim_scope": "matched right-table layout only; not an ECDLP complexity claim",
            "table_mode": method.params["table_mode"],
            "left_bits": prepared.left_bits(),
            "right_bits": prepared.right_bits(),
            "target": {"x": target.x, "y": target.y},
            "certificate": {"sign_mask": mask, "sum": {"x": sum.x, "y": sum.y}},
            "scalar_orientation": if sum.y == target.y { "Q" } else { "-Q" },
        }),
        online: None,
        online_error: None,
        solver: Some(SolverStats::relation_block(
            "signed-sum-table",
            "table-enumeration",
            None,
            None,
            Some(prepared.right_unique_count() as u64),
            None,
        )),
        field_ops: None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::ecbench::methods::{resolve, MethodSpec};
    use crate::cryptanalysis::ic_boundary::roster_prime_instance;

    fn method(mode: &str, left_bits: usize, max_states: usize) -> ResolvedMethod {
        resolve(&MethodSpec {
            id: ID.into(),
            params: [
                ("table_mode".into(), mode.into()),
                ("left_bits".into(), left_bits.to_string()),
                ("max_states".into(), max_states.to_string()),
            ]
            .into_iter()
            .collect(),
        })
        .unwrap()
    }

    #[test]
    fn full_and_folded_recover_the_same_public_target() {
        let instance = roster_prime_instance(14).unwrap();
        let mut ops = GroupOps::default();
        let target = instance
            .curve
            .mul(&mut ops, instance.generator_point(), 5_123 % instance.r);
        let bits = basis_bits(instance.r).unwrap();
        let left_bits = (bits - 1) / 2;
        let full = solve(&method("full", left_bits, 1 << 12), &instance, target).unwrap();
        let folded = solve(
            &method("negation_folded", left_bits, 1 << 12),
            &instance,
            target,
        )
        .unwrap();
        assert_eq!(full.recovered, folded.recovered);
        assert_eq!(full.recovered, Some(ExactScalar::from(5_123 % instance.r)));
        assert_eq!(
            full.counters["right_enumerated_states"],
            2 * folded.counters["right_enumerated_states"]
        );
    }
}
