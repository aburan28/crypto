//! One cold PKM/Semaev F4 attempt per process. See PROTOCOL.md.
use crypto_lib::cryptanalysis::{
    challenge_ladder::is_prime_u64,
    ic_boundary::{CountedGroup, GroupOps, OracleCounters, PrimeCurve, PrimeInstance, PrimePoint},
    ic_framework::{
        pkm_semaev::{decomposable_points, PkmSemaevOracle},
        prime_tower::PrimeKummerBase,
        stages::{DecompositionOracle, FactorBaseBuilder, InstanceCtx, Params},
    },
};
use serde_json::{json, Value};
use std::{
    env, fs,
    time::{Duration, Instant},
};

fn peak_rss_kib() -> Option<u64> {
    fs::read_to_string("/proc/self/status")
        .ok()?
        .lines()
        .find_map(|line| {
            line.strip_prefix("VmHWM:")?
                .split_whitespace()
                .next()?
                .parse()
                .ok()
        })
}

fn fixture(p: u64) -> Result<PrimeInstance, String> {
    let (a, b, r) = match p {
        769 => (2, 5, 751),
        12_289 => (2, 28, 12_373),
        _ => return Err("p is outside the frozen panel".into()),
    };
    if !is_prime_u64(p) || !is_prime_u64(r) {
        return Err("fixture primality check failed".into());
    }
    let curve = PrimeCurve { p, a, b };
    let mut order = 1u64;
    for x in 0..p {
        order += match curve.rhs(x) {
            0 => 1,
            rhs if curve.legendre(rhs) == 1 => 2,
            _ => 0,
        };
    }
    if order != r {
        return Err(format!("fixture order {order} != {r}"));
    }
    let generator = (0..p)
        .find_map(|x| curve.sqrt(curve.rhs(x)).filter(|&y| y != 0).map(|y| (x, y)))
        .ok_or("fixture has no generator")?;
    let inst = PrimeInstance {
        name: format!("projective-cold-p{p}"),
        curve,
        group_order: r,
        r,
        cofactor: 1,
        generator,
        representation: None,
    };
    if !inst
        .curve
        .mul(&mut GroupOps::default(), inst.generator_point(), r)
        .infinity
    {
        return Err("generator does not have order r".into());
    }
    Ok(inst)
}

fn context(inst: &PrimeInstance, target: PrimePoint) -> InstanceCtx<'_, PrimeCurve> {
    InstanceCtx {
        group: &inst.curve,
        generator: inst.generator_point(),
        target,
        r: inst.r,
        cofactor: 1,
        group_order: inst.group_order,
        name: inst.name.clone(),
        field_degree: None,
    }
}

fn parse_u64(s: &str, label: &str) -> Result<u64, String> {
    s.parse().map_err(|e| format!("{label}: {e}"))
}

fn run(args: &[String]) -> Result<Value, String> {
    if !matches!(args.len(), 6 | 7 | 8) {
        return Err(
            "usage: projective_chain_f4_cold P T M chain|projective cancel|scalar|rank K [DEGREE] [trace]"
                .into(),
        );
    }
    let (p, t, m) = (
        parse_u64(&args[0], "p")?,
        parse_u64(&args[1], "t")? as u32,
        parse_u64(&args[2], "m")? as u32,
    );
    let (mode, kind, k) = (&args[3], &args[4], parse_u64(&args[5], "k")?);
    let degree = if args.len() >= 7 {
        parse_u64(&args[6], "degree")?
    } else {
        5
    };
    let trace = args.len() == 8 && args[7] == "trace";
    if args.len() == 8
        && (!trace
            || p != 769
            || m != 4
            || kind == "rank"
            || !((t == 3 && degree == 12)
                || (t == 2 && degree == 8 && mode == "projective" && kind == "cancel")))
    {
        return Err("trace case is outside the frozen diagnostic".into());
    }
    if ![2, 3].contains(&t) || !(4..=7).contains(&m) {
        return Err("t or m is outside the frozen panel".into());
    }
    if !matches!(mode.as_str(), "chain" | "projective") {
        return Err("mode must be chain or projective".into());
    }
    if !matches!(kind.as_str(), "cancel" | "scalar" | "rank") {
        return Err("target kind must be cancel, scalar or rank".into());
    }
    if kind != "rank" && k != 0 {
        return Err("cancel and scalar cases use k=0".into());
    }
    if kind == "rank"
        && (p != 769 || t != 3 || m != 4 || mode != "projective" || !(1..=64).contains(&k))
    {
        return Err("rank case is outside the frozen panel".into());
    }
    if args.len() >= 7
        && (p != 769 || m != 4 || kind == "rank" || ![6, 8, 10, 12].contains(&degree))
    {
        return Err("degree case is outside the frozen extension".into());
    }
    let fixture_started = Instant::now();
    let inst = fixture(p)?;
    let fixture_ns = fixture_started.elapsed().as_nanos();
    let curve = &inst.curve;
    let (_, base_params) = Params::parse_spec(&format!("prime-kummer:t={t},g=1"))?;
    let builder = PrimeKummerBase { instance: &inst };
    let mut base_ops = GroupOps::default();
    let base_started = Instant::now();
    let base = builder.build(
        &context(&inst, inst.generator_point()),
        &base_params,
        &mut base_ops,
    )?;
    let base_ns = base_started.elapsed().as_nanos();
    if base.points.is_empty() {
        return Ok(
            json!({"schema":"projective-chain-f4-cold/v1","p":p,"t":t,"m":m,
            "mode":mode,"kind":kind,"k":k,"degree_cap":degree,
            "status":"empty_base","fixture_ns":fixture_ns,
            "base_ns":base_ns,"base_cost":base.cost}),
        );
    }
    let scalar = if kind == "scalar" {
        20261129 % (inst.r - 1) + 1
    } else {
        k
    };
    let mut target_ops = GroupOps::default();
    let target = if kind == "cancel" {
        curve.mul(&mut target_ops, base.points[0], u64::from(m - 2))
    } else {
        curve.mul(&mut target_ops, inst.generator_point(), scalar)
    };
    if target.infinity {
        return Err("frozen target is the identity".into());
    }
    let ctx = context(&inst, target);
    let (_, oracle_params) = Params::parse_spec(&format!(
        "pkm-semaev:m={m},mode={mode},engine=f4,descent=1,grid_crossover=0,degree={degree},max_nnz=1000000"
    ))?;
    let mut oracle = PkmSemaevOracle::new(m, t, 1).with_budget(Some(Duration::from_millis(250)));
    if trace {
        oracle.enable_dataset_trace();
    }
    let mut prepare_ops = GroupOps::default();
    let prepare_started = Instant::now();
    oracle.prepare(&ctx, &base, &oracle_params, &mut prepare_ops)?;
    let prepare_ns = prepare_started.elapsed().as_nanos();
    let setup_native = oracle.setup_native();
    let (mut solve_ops, mut counters) = (GroupOps::default(), OracleCounters::default());
    let solve_started = Instant::now();
    let witness = oracle.decompose(&ctx, &base, &mut solve_ops, &mut counters, target);
    let solve_ns = solve_started.elapsed().as_nanos();
    let mut check_ops = GroupOps::default();
    let witness_sum = witness.as_ref().map(|indices| {
        indices.iter().fold(curve.identity(), |acc, &i| {
            curve.add(&mut check_ops, acc, base.points[i])
        })
    });
    let witness_ok = witness_sum.is_none_or(|sum| sum == target);
    let mut reference_ops = GroupOps::default();
    let reference_started = Instant::now();
    let truth =
        decomposable_points(curve, &base, m, &mut reference_ops).contains(&curve.key(&target));
    let reference_ns = reference_started.elapsed().as_nanos();
    let solver = oracle.solver_totals().ok_or("missing solver totals")?;
    let stop_flags = if trace {
        let report = oracle
            .dataset_artifact()
            .and_then(|a| a.get("f4_report"))
            .ok_or("trace omitted f4_report")?;
        let mut flags = serde_json::Map::new();
        for key in [
            "inconsistent",
            "timed_out",
            "oversize",
            "degree_reached",
            "observed_productive_degree_max",
            "pairs_above_bound",
            "max_rows",
            "max_cols",
            "max_nnz",
            "critical_pairs_reduced",
            "full_exposed_native_report_debug",
        ] {
            flags.insert(
                key.to_string(),
                report.get(key).cloned().ok_or("trace flag missing")?,
            );
        }
        Some(Value::Object(flags))
    } else {
        None
    };
    let status = if !witness_ok || witness.is_some() != truth {
        "mismatch"
    } else if solver.budget_exceeded > 0 {
        "exact_with_solver_censoring"
    } else {
        "exact"
    };
    let mut rank_coefficients = None;
    if kind != "cancel" {
        if let Some(indices) = &witness {
            let mut row = vec![0u64; base.columns];
            for &i in indices {
                let col = base.col_of[i];
                row[col] = (row[col] + base.coef_of[i]) % inst.r;
            }
            rank_coefficients = Some(row);
        }
    }
    Ok(
        json!({"schema":"projective-chain-f4-cold/v1","p":p,"a":curve.a,"b":curve.b,
        "r":inst.r,"t":t,"m":m,"mode":mode,"kind":kind,"k":scalar,
        "degree_cap":degree,
        "target":[target.x,target.y],"status":status,"truth":truth,"witness":witness,
        "witness_ok":witness_ok,"rank_coefficients":rank_coefficients,
        "base_columns":base.columns,"base_points":base.points.len(),"base_cost":base.cost,
        "fixture_ns":fixture_ns,"base_ns":base_ns,"prepare_ns":prepare_ns,
        "solve_ns":solve_ns,"reference_ns":reference_ns,
        "base_ops":{"adds":base_ops.adds,"doubles":base_ops.doubles},
        "target_ops":{"adds":target_ops.adds,"doubles":target_ops.doubles},
        "prepare_ops":{"adds":prepare_ops.adds,"doubles":prepare_ops.doubles},
        "solve_ops":{"adds":solve_ops.adds,"doubles":solve_ops.doubles},
        "check_ops":{"adds":check_ops.adds,"doubles":check_ops.doubles},
        "reference_ops":{"adds":reference_ops.adds,"doubles":reference_ops.doubles},
        "setup_native":setup_native,"relation_native":oracle.relation_counters(),
        "shape":oracle.last_system(),"solver":solver,"stop_flags":stop_flags}),
    )
}

fn main() {
    let started = Instant::now();
    let args: Vec<String> = env::args().skip(1).collect();
    let result = run(&args);
    let ok = result.is_ok();
    let mut record = result.unwrap_or_else(|error| json!({"status":"error","error":error}));
    record["process_ns"] = json!(started.elapsed().as_nanos());
    record["peak_rss_kib"] = json!(peak_rss_kib());
    println!("{record}");
    if !ok {
        std::process::exit(1);
    }
}
