//! One cold pkm-semaev attempt per process, explicit or implicit Kummer base.
//! See PROTOCOL.md (frozen 2026-12-03). [pcc:unverified]
use crypto_lib::cryptanalysis::{
    challenge_ladder::is_prime_u64,
    ic_boundary::{
        CountedGroup, FactorBase, GroupOps, OracleCounters, PrimeCurve, PrimeInstance, PrimePoint,
    },
    ic_framework::{
        pkm_semaev::{decomposable_points, PkmSemaevOracle},
        prime_tower::{primitive_two_power_root, PrimeKummerBase},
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
        .find_map(|l| {
            l.strip_prefix("VmHWM:")?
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
        65_537 => (2, 25, 65_371),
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
        name: format!("pdp-implicit-cold-p{p}"),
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

/// Independent label of a signed point: `j` with `x = ζ^j` (g = 1) by a
/// linear search, and the sign bit (0 for the smaller ordinate).  Not the
/// decoder under test.
fn reference_label(p: u64, zeta: u64, n: u64, pt: &PrimePoint) -> Option<u64> {
    let mut z = 1u64;
    for j in 0..n {
        if z == pt.x {
            let s = u64::from(pt.y != 0 && pt.y > p - pt.y);
            return Some(2 * j + s);
        }
        z = ((z as u128 * zeta as u128) % p as u128) as u64;
    }
    None
}

fn run(args: &[String]) -> Result<Value, String> {
    if args.len() != 7 {
        return Err("usage: pdp_implicit_base_cold P T M chain|balanced explicit|implicit setup|scalar|fixed K".into());
    }
    let (p, t, m) = (
        parse_u64(&args[0], "p")?,
        parse_u64(&args[1], "t")? as u32,
        parse_u64(&args[2], "m")? as u32,
    );
    let (mode, arm, kind, k) = (&args[3], &args[4], &args[5], parse_u64(&args[6], "k")?);
    let ok_cell = match (mode.as_str(), kind.as_str()) {
        ("balanced", "setup") => {
            m == 4
                && ((p == 769 && (2..=8).contains(&t))
                    || (p == 12_289 && (2..=12).contains(&t))
                    || (p == 65_537 && (2..=16).contains(&t)))
        }
        ("balanced", "scalar" | "fixed") => {
            m == 4 && [769, 12_289].contains(&p) && [2, 3].contains(&t)
        }
        ("chain", "scalar") => {
            (m == 2 && p == 12_289 && (2..=8).contains(&t))
                || (m == 3 && p == 769 && (2..=4).contains(&t))
        }
        _ => false,
    };
    if !ok_cell || !matches!(arm.as_str(), "explicit" | "implicit") {
        return Err("cell is outside the frozen panel".into());
    }
    let k_ok = match (mode.as_str(), kind.as_str()) {
        (_, "setup" | "fixed") => k == 0,
        ("balanced", _) => (1..=32).contains(&k),
        _ => (1..=16).contains(&k),
    };
    if !k_ok {
        return Err("k is outside the frozen panel".into());
    }
    let implicit = arm == "implicit";
    let degree = if mode == "balanced" {
        if t == 2 {
            8
        } else {
            12
        }
    } else {
        12
    };
    let inst = fixture(p)?;
    let curve = &inst.curve;
    let scalar = if kind == "fixed" {
        20_261_129 % (inst.r - 1) + 1
    } else {
        k.max(1)
    };
    let mut target_ops = GroupOps::default();
    let target = curve.mul(&mut target_ops, inst.generator_point(), scalar);
    if target.infinity {
        return Err("frozen target is the identity".into());
    }
    let ctx = context(&inst, target);

    // ---- the cold attempt: base (E only), prepare, decompose ----
    let cold_started = Instant::now();
    let mut base_ops = GroupOps::default();
    let base_started = Instant::now();
    let base = if implicit {
        FactorBase::empty("implicit Kummer stub: no list".into())
    } else {
        let (_, bp) = Params::parse_spec(&format!("prime-kummer:t={t},g=1"))?;
        PrimeKummerBase { instance: &inst }.build(&ctx, &bp, &mut base_ops)?
    };
    let base_ns = base_started.elapsed().as_nanos();
    let tree = if mode == "balanced" {
        ",mode=projective,tree=balanced"
    } else {
        ",mode=chain"
    };
    let arm_param = if implicit { ",base=implicit" } else { "" };
    let (_, oracle_params) = Params::parse_spec(&format!(
        "pkm-semaev:m={m}{tree},engine=f4,descent=1,grid_crossover=0,degree={degree},max_nnz=1000000{arm_param}"
    ))?;
    let mut oracle = PkmSemaevOracle::new(m, t, 1).with_budget(Some(Duration::from_millis(250)));
    oracle.enable_dataset_trace();
    let mut prepare_ops = GroupOps::default();
    let prepare_started = Instant::now();
    oracle.prepare(&ctx, &base, &oracle_params, &mut prepare_ops)?;
    let prepare_ns = prepare_started.elapsed().as_nanos();
    let setup_native = oracle.setup_native();
    let mut out = json!({"schema":"pdp-implicit-base-cold/v1","p":p,"a":curve.a,"b":curve.b,
        "r":inst.r,"t":t,"m":m,"mode":mode,"arm":arm,"kind":kind,"k":scalar,"degree_cap":degree,
        "target":[target.x,target.y],"base_points":base.points.len(),"base_columns":base.columns,
        "base_abscissae":base.abscissa_list.len(),"base_cost":base.cost,"base_ns":base_ns,
        "prepare_ns":prepare_ns,"setup_native":setup_native,
        "base_ops":{"adds":base_ops.adds,"doubles":base_ops.doubles},
        "prepare_ops":{"adds":prepare_ops.adds,"doubles":prepare_ops.doubles}});
    if kind == "setup" {
        out["cold_setup_ns"] = json!(cold_started.elapsed().as_nanos());
        out["status"] = json!("setup_only");
        return Ok(out);
    }
    let (mut solve_ops, mut counters) = (GroupOps::default(), OracleCounters::default());
    let solve_started = Instant::now();
    let witness = oracle.decompose(&ctx, &base, &mut solve_ops, &mut counters, target);
    let solve_ns = solve_started.elapsed().as_nanos();
    let cold_ns = cold_started.elapsed().as_nanos();
    let relation_native = oracle.relation_counters();
    let solver = oracle.solver_totals().ok_or("missing solver totals")?;

    // ---- reference only (outside the cold attempt) ----
    let mut ref_ops = GroupOps::default();
    let ref_base = if implicit {
        let (_, bp) = Params::parse_spec(&format!("prime-kummer:t={t},g=1"))?;
        PrimeKummerBase { instance: &inst }.build(&ctx, &bp, &mut ref_ops)?
    } else {
        base.clone()
    };
    let truth =
        decomposable_points(curve, &ref_base, m, &mut ref_ops).contains(&curve.key(&target));
    let zeta = primitive_two_power_root(p, t).ok_or("no root")?;
    let n = 1u64 << t;
    // Signed points and reference labels of the witness, per arm.
    let points: Option<Vec<PrimePoint>> = witness.as_ref().map(|w| {
        if implicit {
            w.iter()
                .map(|&lab| {
                    let j = (lab / 2) as u64;
                    let mut x = 1u64;
                    for _ in 0..j {
                        x = ((x as u128 * zeta as u128) % p as u128) as u64;
                    }
                    let y = curve.sqrt(curve.rhs(x)).unwrap_or(0);
                    let y0 = if y == 0 { 0 } else { y.min(p - y) };
                    PrimePoint::affine(x, if lab % 2 == 0 { y0 } else { p - y0 })
                })
                .collect()
        } else {
            w.iter().map(|&i| base.points[i]).collect()
        }
    });
    let mut check_ops = GroupOps::default();
    let witness_ok = points.as_ref().is_none_or(|pts| {
        pts.iter().all(|q| curve.is_on_curve(*q))
            && pts.iter().fold(curve.identity(), |acc, &q| {
                curve.add(&mut check_ops, acc, q)
            }) == target
    });
    let labels: Option<Vec<Option<u64>>> = points
        .as_ref()
        .map(|pts| pts.iter().map(|q| reference_label(p, zeta, n, q)).collect());
    let stop_flags = oracle
        .dataset_artifact()
        .and_then(|a| a.get("f4_report"))
        .map(|r| {
            let mut f = serde_json::Map::new();
            for key in [
                "inconsistent",
                "timed_out",
                "oversize",
                "degree_reached",
                "max_nnz",
                "stopped_step",
            ] {
                f.insert(key.into(), r.get(key).cloned().unwrap_or(Value::Null));
            }
            Value::Object(f)
        });
    out["status"] = json!(if witness_ok {
        "checked"
    } else {
        "witness_mismatch"
    });
    out["witness"] = json!(witness);
    out["witness_points"] = json!(points.map(|v| v.iter().map(|q| [q.x, q.y]).collect::<Vec<_>>()));
    out["reference_labels"] = json!(labels);
    out["witness_ok"] = json!(witness_ok);
    out["truth"] = json!(truth);
    out["solve_ns"] = json!(solve_ns);
    out["cold_ns"] = json!(cold_ns);
    out["solve_ops"] = json!({"adds":solve_ops.adds,"doubles":solve_ops.doubles});
    out["relation_native"] = json!(relation_native);
    out["solver"] = json!(solver);
    out["stop_flags"] = json!(stop_flags);
    out["counters"] = json!({"lift_failures":counters.lift_failures,"unliftable_systems":counters.unliftable_systems});
    Ok(out)
}

fn main() {
    let started = Instant::now();
    let args: Vec<String> = env::args().skip(1).collect();
    let result = run(&args);
    let ok = result.is_ok();
    let mut record = result.unwrap_or_else(|e| json!({"status":"error","error":e}));
    record["process_ns"] = json!(started.elapsed().as_nanos());
    record["peak_rss_kib"] = json!(peak_rss_kib());
    println!("{record}");
    if !ok {
        std::process::exit(1);
    }
}
