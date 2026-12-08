//! Independent inventory reconstruction and point-witness replay. Does not rerun F4.
use super::{
    engine,
    model::{read, Request, Result},
    polynomials, shapes,
};
use crypto_lib::cryptanalysis::{
    ecbench::{
        canonical::{derive_u64, sha256_hex},
        methods::{dump_factor_base, FactorBaseDump},
        workload::Instance,
    },
    ic_boundary::{BinaryGroup, CountedGroup, GroupOps, IncrementalGauss, PrimePoint},
    koblitz_fast::FastPoint,
};
use serde_json::{json, Value};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::Path,
};
fn number(s: &str) -> Result<u64> {
    u64::from_str_radix(s.strip_prefix("0x").unwrap_or(s), 16).map_err(|e| e.to_string())
}
pub fn replay(dir: &Path, req: &Request) -> Result<usize> {
    let deriv: Value = read(&dir.join("derivation.json"))?;
    let spec = deriv["constructor"].as_str().ok_or("missing constructor")?;
    let inst = req.candidate.curve.build()?;
    if let Some(original) = &req.candidate.factor_base {
        if original != spec {
            return Err("constructor does not match candidate request".into());
        }
    }
    if let Some(shape) = &req.candidate.shape {
        let Instance::Binary(i) = &inst else {
            return Err("binary shape bound to a different field".into());
        };
        let b = shapes::basis(i, shape, req.candidate.dimension, req.candidate.seed)?;
        if deriv["basis_words"] != json!(b) {
            return Err("recorded derivation basis does not reproduce".into());
        }
        let expected = format!(
            "binary-subspace:dimension={},basis={}",
            b.len(),
            b.iter()
                .map(|v| format!("0x{v:x}"))
                .collect::<Vec<_>>()
                .join(";")
        );
        if expected != spec {
            return Err("recorded constructor differs from generated basis".into());
        }
    }
    let dump: FactorBaseDump = read(&dir.join("base.json"))?;
    if dump_factor_base(&req.candidate.curve, spec)? != dump {
        return Err("native factor-base reconstruction differs".into());
    }
    if deriv["measurement_identity"]
        != json!(engine::measurement_identity(
            &dump,
            spec,
            req.plan.max_degree
        )?)
    {
        return Err("measurement identity does not reproduce".into());
    }
    if deriv["order_merkle_root"] != json!(engine::root_order(&dump)?) {
        return Err("order commitment mismatch".into());
    }
    let expected: BTreeMap<_, _> = dump
        .points
        .iter()
        .map(|p| {
            (
                format!("{}:{}", p.x, p.y),
                json!({"column":p.col,"coefficient":p.coef}),
            )
        })
        .collect();
    let lookup: BTreeMap<String, Value> = read(&dir.join("lookup.json"))?;
    if expected != lookup || lookup.len() != dump.points.len() {
        return Err("signed lookup differs from inventory".into());
    }
    let record: Value = read(&dir.join("result.json"))?;
    if record["candidate"] != json!(req.candidate)
        || record["fb_id"] != json!(dump.factor_base.fb_id)
    {
        return Err("result identity differs from request/inventory".into());
    }
    if record["certified_degree_of_regularity"] != Value::Null
        || record["total_cost_winner"] != Value::Null
        || record["full_pipeline_speedup"] != Value::Null
    {
        return Err("unsupported promoted claim".into());
    }
    match inst {
        Instance::Prime(i) => {
            let pts = dump
                .points
                .iter()
                .map(|p| Ok(PrimePoint::affine(number(&p.x)?, number(&p.y)?)))
                .collect::<Result<Vec<_>>>()?;
            if pts.iter().any(|p| !i.curve.is_on_curve(*p)) {
                return Err("off-curve inventory".into());
            }
            let xs = pts
                .iter()
                .map(|p| p.x)
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect::<Vec<_>>();
            trials(
                dir,
                req,
                &dump,
                &record,
                &i.curve,
                i.generator_point(),
                i.r,
                i.cofactor,
                &pts,
                |p| [p.x, p.y],
                |x| polynomials::prime(&i.curve, x, &xs),
            )
        }
        Instance::Binary(i) => {
            let pts = dump
                .points
                .iter()
                .map(|p| Ok(FastPoint::affine(number(&p.x)?, number(&p.y)?)))
                .collect::<Result<Vec<_>>>()?;
            if pts.iter().any(|p| !i.fast.is_on_curve(*p)) {
                return Err("off-curve inventory".into());
            }
            let b = shapes::recipe_basis(
                &dump.factor_base.params,
                dump.factor_base.dimension.ok_or("missing dimension")?,
            )?;
            if deriv["basis_words"] != json!(b) {
                return Err("derivation basis differs from native constructor parameters".into());
            }
            let v = shapes::subspace(&i, &b);
            let group = BinaryGroup(&i.fast);
            trials(
                dir,
                req,
                &dump,
                &record,
                &group,
                i.generator,
                i.r,
                i.cofactor,
                &pts,
                |p| [p.x, p.y],
                |x| polynomials::binary(&i, &v, x),
            )
        }
        _ => Err("unsupported replay family".into()),
    }
}
#[allow(clippy::too_many_arguments)]
fn trials<G: CountedGroup>(
    dir: &Path,
    req: &Request,
    dump: &FactorBaseDump,
    result: &Value,
    group: &G,
    generator: G::Elt,
    r: u64,
    h: u64,
    points: &[G::Elt],
    xy: impl Fn(G::Elt) -> [u64; 2],
    encode: impl Fn(u64) -> Vec<crypto_lib::cryptanalysis::f4_fp::Poly>,
) -> Result<usize> {
    let trials = result["trials"].as_array().ok_or("missing trials")?;
    if trials.len() != 1 + (req.plan.train + req.plan.holdout) as usize {
        return Err("completed candidate omitted requested probes".into());
    }
    let mut unique = BTreeSet::new();
    let mut matrix = IncrementalGauss::new(dump.factor_base.columns as usize, r);
    let mut witnesses = 0;
    let mut counts: BTreeMap<&str, [u64; 4]> = BTreeMap::new();
    let mut best_degree: Option<u64> = None;
    let mut decomposition_attempts = 0u64;
    let mut decomposition_successes = 0u64;
    let mut matrix_events = 0u64;
    let mut matrix_nonzeros = 0u64;
    let mut training_solver_work = 0u64;
    let mut phase_charged_work: BTreeMap<&str, u64> = BTreeMap::new();
    let mut training_system_construction = 0u64;
    let mut training_root_extraction = 0u64;
    let mut training_inventory_lookups = 0u64;
    let mut training_root_verification = 0u64;
    let mut training_verification_adds = 0u64;
    let mut training_verification_doubles = 0u64;
    let mut training_verification_scalar_mults = 0u64;
    let mut rank_gains = Vec::new();
    for v in trials {
        let phase = v["phase"].as_str().ok_or("missing phase")?;
        let j = v["trial"].as_u64().ok_or("missing trial")?;
        let cap = match phase {
            "positive_control" => 1,
            "train" => req.plan.train,
            "holdout" => req.plan.holdout,
            _ => return Err("unknown trial phase".into()),
        };
        let status = v["status"].as_str().ok_or("missing trial status")?;
        if !matches!(
            status,
            "verified_decomposition" | "refuted" | "exhausted" | "no_point_decomposition"
        ) {
            return Err("unknown trial verdict".into());
        }
        let count = counts.entry(phase).or_default();
        count[0] += 1;
        count[1] += u64::from(status == "verified_decomposition");
        count[2] += u64::from(status == "exhausted");
        count[3] += u64::from(status == "refuted");
        if phase != "positive_control" {
            decomposition_attempts += 1;
            decomposition_successes += u64::from(status == "verified_decomposition");
        }
        if phase == "train" {
            training_solver_work = training_solver_work
                .saturating_add(v["field_reduction_multiplications"].as_u64().unwrap_or(0));
        }
        let cost = &v["cost_accounting"];
        if cost["schema"] != "factor_base_sweep.trial_cost/v1"
            || cost["unit"] != "wall_nanoseconds_operational"
        {
            return Err("missing or unsupported trial cost accounting".into());
        }
        let solver = &cost["solver"];
        let solver_total = [
            "f4",
            "root_extraction",
            "specialization",
            "traversal",
            "final_filter",
        ]
        .into_iter()
        .try_fold(0u64, |sum, key| {
            solver[key]
                .as_u64()
                .map(|value| sum.saturating_add(value))
                .ok_or_else(|| format!("missing solver cost component {key}"))
        })?;
        if solver["total"] != json!(solver_total) {
            return Err("solver cost components do not sum to their total".into());
        }
        let total = [
            "target_generation",
            "independent_truth_census",
            "system_construction",
            "witness_processing",
            "relation_matrix",
        ]
        .into_iter()
        .try_fold(solver_total, |sum, key| {
            cost[key]
                .as_u64()
                .map(|value| sum.saturating_add(value))
                .ok_or_else(|| format!("missing trial cost component {key}"))
        })?;
        if cost["total_charged_work"] != json!(total) {
            return Err("exclusive trial costs do not sum to charged work".into());
        }
        let phase_total = phase_charged_work.entry(phase).or_default();
        *phase_total = phase_total.saturating_add(total);
        if phase == "train" {
            training_system_construction = training_system_construction.saturating_add(
                cost["system_construction"]
                    .as_u64()
                    .ok_or("missing construction cost")?,
            );
            training_root_extraction = training_root_extraction.saturating_add(
                solver["root_extraction"]
                    .as_u64()
                    .ok_or("missing root extraction cost")?,
            );
            training_inventory_lookups = training_inventory_lookups.saturating_add(
                cost["inventory_coordinate_comparisons"]
                    .as_u64()
                    .ok_or("missing inventory lookup count")?,
            );
            training_root_verification = training_root_verification.saturating_add(
                cost["root_verification_field_multiplications"]
                    .as_u64()
                    .ok_or("missing root verification count")?,
            );
            training_verification_adds = training_verification_adds
                .saturating_add(v["verification_ops"]["adds"].as_u64().unwrap_or(0));
            training_verification_doubles = training_verification_doubles
                .saturating_add(v["verification_ops"]["doubles"].as_u64().unwrap_or(0));
            training_verification_scalar_mults = training_verification_scalar_mults
                .saturating_add(v["verification_ops"]["scalar_mults"].as_u64().unwrap_or(0));
        }
        let trial_matrix_events = v["f4_matrix_work"]["matrix_events"]
            .as_u64()
            .ok_or("missing F4 matrix event count")?;
        matrix_events = matrix_events.saturating_add(trial_matrix_events);
        if trial_matrix_events > 0 {
            matrix_nonzeros = matrix_nonzeros.saturating_add(
                v["f4_matrix_work"]["nonzeros_across_matrix_events"]
                    .as_u64()
                    .ok_or("missing F4 matrix nonzero count")?,
            );
        } else if !v["f4_matrix_work"]["nonzeros_across_matrix_events"].is_null() {
            return Err("F4 nonzero count present without a matrix event".into());
        }
        if v["f4_matrix_work"]["elimination_field_multiplications"]
            != v["field_reduction_multiplications"]
            || !v["f4_matrix_work"]["peak_memory_bytes"].is_null()
            || !v["raw_decomposition_count"].is_null()
        {
            return Err("solver work or unavailable measurement sentinel is inconsistent".into());
        }
        if phase == "train" && status == "verified_decomposition" {
            if let Some(d) = v["observed_solving_degree"].as_u64() {
                best_degree = Some(best_degree.map_or(d, |old| old.min(d)));
            }
        }
        if j >= u64::from(cap) || !unique.insert((phase, j)) {
            return Err("duplicate or out-of-range trial".into());
        }
        let saved: Value = read(&dir.join(format!("{phase}-{j:04}.result.json")))?;
        if saved != *v {
            return Err("aggregate and individual trial records differ".into());
        }
        let system: Value = read(&dir.join(format!("{phase}-{j:04}.system.json")))?;
        if v["system_sha256"]
            != json!(sha256_hex(
                &serde_json::to_vec(&system).map_err(|e| e.to_string())?
            ))
        {
            return Err("system hash mismatch".into());
        }
        let target_xy: [u64; 2] =
            serde_json::from_value(v["target"].clone()).map_err(|e| e.to_string())?;
        let equations = encode(target_xy[0]);
        let support = polynomials::support_observation(
            &equations,
            system["coefficient_modulus"].as_u64() == Some(2),
        );
        if system["target"] != v["target"]
            || system["equations"] != json!(equations)
            || system["polynomial_support"] != support
            || v["polynomial_support"] != support
        {
            return Err("polynomial system is not the declared target/base system".into());
        }
        let mut ops = GroupOps::default();
        let scalar = 1 + derive_u64(
            &format!("factor-base-sweep/{phase}/v1"),
            &[req.plan.seed, j],
        ) % (r - 1);
        let target = if phase != "positive_control" {
            let q = group.mul(&mut ops, generator, scalar);
            if xy(q) != target_xy || v["public_control_scalar"] != json!(scalar) {
                return Err("target is not the matched seeded fixture".into());
            }
            Some(q)
        } else {
            None
        };
        let mut matched = None;
        if !v["witness_inventory_indices"].is_null() {
            let indices: [usize; 2] =
                serde_json::from_value(v["witness_inventory_indices"].clone())
                    .map_err(|e| e.to_string())?;
            if indices.iter().any(|k| *k >= points.len()) {
                return Err("witness outside inventory".into());
            }
            let q = group.add(&mut ops, points[indices[0]], points[indices[1]]);
            if group.is_identity(&q) || xy(q) != target_xy {
                return Err("point witness fails independent group addition".into());
            }
            if v["witness_verified"] != true || v["status"] != "verified_decomposition" {
                return Err("inconsistent witness status".into());
            }
            matched = Some(q);
            witnesses += 1;
            if phase == "train" {
                let mut row = vec![0u64; dump.factor_base.columns as usize];
                for k in indices {
                    let pt = &dump.points[k];
                    row[pt.col as usize] = (row[pt.col as usize] + pt.coef) % r;
                }
                let rhs = (scalar as u128 * h as u128 % r as u128) as u64;
                let before = matrix.rank();
                matrix.add_row(row.clone(), rhs);
                let delta = matrix.rank() - before;
                if v["relation"]
                    != json!({"row":row,"rhs":rhs,"cofactor_projection":h,"rank_gain":delta})
                    || matrix.inconsistent != 0
                {
                    return Err("relation coefficients or independence do not replay".into());
                }
                if v["relation_rank_before"] != json!(before)
                    || v["relation_rank_after"] != json!(matrix.rank())
                    || v["incremental_relation_rank"] != json!(delta)
                {
                    return Err("incremental relation rank does not replay".into());
                }
                rank_gains.push(json!({
                    "trial": j,
                    "rank_before": before,
                    "rank_after": matrix.rank(),
                    "delta": delta,
                }));
            } else if !v["relation"].is_null() {
                return Err("control/holdout was counted as a training relation".into());
            }
        } else if v["witness_verified"] != false
            || !v["relation"].is_null()
            || status == "verified_decomposition"
        {
            return Err("unverified relation was promoted".into());
        }
        if !(phase == "train" && status == "verified_decomposition")
            && (!v["relation_rank_before"].is_null()
                || !v["relation_rank_after"].is_null()
                || !v["incremental_relation_rank"].is_null())
        {
            return Err("relation rank was synthesized for a non-admitted row".into());
        }
        let q = target
            .or(matched)
            .ok_or("positive control lacks a verified point witness")?;
        let truth = points
            .iter()
            .any(|&a| points.iter().any(|&b| group.add(&mut ops, a, b) == q));
        if v["ground_truth_decomposable"] != json!(truth) || (v["status"] == "refuted" && truth) {
            return Err("independent finite inventory census contradicts trial".into());
        }
    }
    if result["training_independent_rank"] != json!(matrix.rank()) {
        return Err("reported rank differs from relation replay".into());
    }
    for (phase, count) in counts {
        let s = &result["phase_summary"][phase];
        if s["trials"] != count[0]
            || s["verified"] != count[1]
            || s["success_probability"]
                != json!((count[0] > 0).then_some(count[1] as f64 / count[0] as f64))
            || !s["raw_decomposition_count"].is_null()
            || s["exhausted"] != count[2]
            || s["refuted"] != count[3]
        {
            return Err("phase totals do not match replayed trials".into());
        }
    }
    if result["best_observed_successful_solving_degree"] != json!(best_degree) {
        return Err("training degree selection does not match recorded successful probes".into());
    }
    if result["decomposition"]
        != json!({
            "attempts": decomposition_attempts,
            "successes": decomposition_successes,
            "success_probability": (decomposition_attempts > 0).then_some(decomposition_successes as f64 / decomposition_attempts as f64),
            "raw_decomposition_count": null,
            "raw_decomposition_count_status": "not measured; the engine stops after the first verified point witness",
            "scope": "training plus holdout probes; positive control excluded",
        })
    {
        return Err("decomposition success summary does not replay".into());
    }
    if result["f4_matrix_work"]["matrix_events"] != json!(matrix_events)
        || result["f4_matrix_work"]["nonzeros_across_matrix_events"]
            != json!((matrix_events > 0).then_some(matrix_nonzeros))
        || !result["f4_matrix_work"]["peak_memory_bytes"].is_null()
    {
        return Err("aggregate F4 matrix work does not replay".into());
    }
    let partial_work = training_solver_work.saturating_add(matrix.row_ops);
    let partial_rate = (partial_work > 0).then_some(matrix.rank() as f64 / partial_work as f64);
    let cold_setup = result["relation_phase_work"]["cold_setup"]
        .as_u64()
        .ok_or("missing cold setup cost")?;
    let positive_control_work = phase_charged_work
        .get("positive_control")
        .copied()
        .unwrap_or(0);
    let training_work = phase_charged_work.get("train").copied().unwrap_or(0);
    let holdout_work = phase_charged_work.get("holdout").copied().unwrap_or(0);
    let total_work = cold_setup
        .saturating_add(positive_control_work)
        .saturating_add(training_work);
    let total_rate = (total_work > 0).then_some(matrix.rank() as f64 / total_work as f64);
    if result["incremental_relation_rank_gains"] != json!(rank_gains)
        || result["relation_phase_work"]["solver_field_reduction_multiplications"]
            != json!(training_solver_work)
        || result["relation_phase_work"]["relation_matrix_row_operations"] != json!(matrix.row_ops)
        || result["relation_phase_work"]["charged_work_unit"]
            != "wall_nanoseconds_operational"
        || result["relation_phase_work"]["positive_control"] != json!(positive_control_work)
        || result["relation_phase_work"]["training"] != json!(training_work)
        || result["relation_phase_work"]["holdout_reported_not_charged"]
            != json!(holdout_work)
        || result["relation_phase_work"]["system_construction"]
            != json!(training_system_construction)
        || result["relation_phase_work"]["root_extraction"]
            != json!(training_root_extraction)
        || result["relation_phase_work"]["inventory_lookups"]
            != json!({"unit":"point_coordinate_comparisons","value":training_inventory_lookups})
        || result["relation_phase_work"]["verification_overhead"]
            != json!({"group_operations":{"adds":training_verification_adds,"doubles":training_verification_doubles,"scalar_mults":training_verification_scalar_mults},"root_evaluation_field_multiplications":training_root_verification})
        || result["relation_phase_work"]["total_charged_work"] != json!(total_work)
        || result["relation_phase_work"]["incremental_relation_rank_per_charged_work"]
            != json!(total_rate)
        || result["relation_phase_work"]["observed_rank_per_solver_plus_relation_matrix_work"]
            != json!(partial_rate)
        || result["relation_phase_work"]["complete"] != true
        || result["unpriced_native_operations_complete"] != false
        || result["promotion_rule"]
            != "complete-DLP promotion requires total verified cost; degree, sparsity, decomposition count, success probability and relation rank are diagnostics only"
    {
        return Err("relation work or rank-efficiency summary does not replay".into());
    }
    Ok(witnesses)
}
