// Endpoint measurements use the qualified compact representation through Pi.
// Core arithmetic is explicitly PrimeMont4 on E, never mislabeled as native C.
use crate::miller_core::{CompactContext, CompactPoint};
fn decimal_point(g: &PrimeMont4, p: Point) -> Option<[String; 2]> {
    g.encode(p).map(|v| {
        v.map(|s| {
            BigUint::parse_bytes(s.strip_prefix("0x").expect("hex point").as_bytes(), 16)
                .unwrap()
                .to_string()
        })
    })
}
fn hex_point(p: &[String; 2]) -> Value {
    json!(p
        .each_ref()
        .map(|s| format!("0x{:x}", BigUint::parse_bytes(s.as_bytes(), 10).unwrap())))
}
fn compact_numeric(p: &CompactPoint) -> Value {
    match p {
        CompactPoint::Origin => json!([0]),
        CompactPoint::Finite { coordinates } => json!(coordinates
            .each_ref()
            .map(|s| number(&BigUint::parse_bytes(s.as_bytes(), 10).unwrap()))),
    }
}
pub fn compact_prepare(fixture: &str, out: &str) {
    fs::create_dir(out).expect("fresh compact fixture directory");
    let saved = read(fixture);
    let params = &saved["cases"][64]["parameters"];
    let ctx = CompactContext::new(params).unwrap();
    let hpoint: CompactPoint =
        serde_json::from_value(saved["cases"][64]["points"][1].clone()).unwrap();
    let rg = ctx.validate_and_project(&hpoint).unwrap().unwrap();
    let old = read("/workspace/recovery-tools/miller-cover-runs/compact80-a/native-result.json");
    let original = old["images"][0]["source_point"].clone();
    let coeff = &params["source"];
    let models = json!([
      {"tag":"source_E","a":coeff[0],"b":coeff[1],"generator":original,"object_uid":ctx.source_object_uid,"arithmetic_object_uid":ctx.source_object_uid},
      {"tag":"compact_C_via_Pi","a":coeff[0],"b":coeff[1],"generator":rg,"compact_generator":hpoint,"object_uid":ctx.cover_object_uid,"arithmetic_object_uid":ctx.source_object_uid,"representation":"C coordinates; arithmetic transported by explicit Pi to E"},
      {"tag":"E_projected_generator_control","a":coeff[0],"b":coeff[1],"generator":rg,"object_uid":ctx.source_object_uid,"arithmetic_object_uid":ctx.source_object_uid}
    ]);
    let mut data = json!({"schema":"conductor.compact-endpoint-inputs/v1","parameters":params,"p":params["p"],"N":params["source_group_order"],"r":params["subgroup_order"].as_str().unwrap().parse::<u64>().unwrap(),"ell":params["ell"],"models":models});
    let curves: Vec<_> = data["models"]
        .as_array()
        .unwrap()
        .iter()
        .map(|m| build(&data, m))
        .collect();
    let mut rng = StdRng::seed_from_u64(0x2026_1130_80cc_0001);
    let mut seen = BTreeSet::new();
    let mut answers = Vec::new();
    while answers.len() < 32 {
        let k = rng.gen_range(1..curves[0].r);
        if seen.insert(k) {
            answers.push(k);
        }
    }
    let mut pts = [Vec::new(), Vec::new(), Vec::new()];
    for &k in &answers {
        let e = curves[0].mul(&mut GroupOps::default(), curves[0].generator, k);
        let r = curves[2].mul(&mut GroupOps::default(), curves[2].generator, k);
        let cp = ctx
            .lift_projection(decimal_point(&curves[2], r).as_ref())
            .unwrap();
        assert_eq!(
            ctx.validate_and_project(&cp).unwrap(),
            decimal_point(&curves[2], r)
        );
        pts[0].push(json!(curves[0].encode(e).unwrap()));
        pts[1].push(json!(cp));
        pts[2].push(json!(curves[2].encode(r).unwrap()));
    }
    data["points"] = json!(pts);
    data["scalar_values"] = json!([1, 2, 3, 17, 65537, 1073741823, curves[0].r - 1]);
    data["scalar_batch_repetitions"] = json!(64);
    data["warmup_rounds"] = json!(1);
    data["measured_rounds"] = json!(6);
    data["solver_seed"] = json!(0x80cd_2026_1130_aabbu64);
    data["IC_factor_base_size"] = json!(32);
    data["IC_trial_cap"] = json!(10000);
    write(Path::new(out).join("cases.json"), &data);
    write(Path::new(out).join("answers.gpvec"), &json!(answers));
    write(
        Path::new(out).join("answers.json"),
        &json!({"scope":"synthetic known answers; never read by compact-bench","scalars":answers}),
    );
}
struct ColdEndpoint {
    g: PrimeMont4,
    q: Point,
    ctx: Option<CompactContext>,
    expected: Option<CompactPoint>,
    setup_counts: Value,
    map_validation_counts: Value,
    group_validation_counts: GroupOps,
}
fn cold_endpoint(data: &Value, m: usize, t: usize) -> ColdEndpoint {
    let mut model = data["models"][m].clone();
    let mut ctx = None;
    let mut expected = None;
    let mut setup_counts = Value::Null;
    let mut map_validation_counts = Value::Null;
    let target = if m == 1 {
        let c = CompactContext::new(&data["parameters"]).unwrap();
        setup_counts = c.cumulative_counts();
        let mark = c.mark();
        let cg: CompactPoint = serde_json::from_value(model["compact_generator"].clone()).unwrap();
        let cq: CompactPoint = serde_json::from_value(data["points"][m][t].clone()).unwrap();
        let gg = c.validate_and_project(&cg).unwrap().unwrap();
        let qq = c.validate_and_project(&cq).unwrap().unwrap();
        assert_eq!(
            json!(gg),
            model["generator"],
            "declared projected generator"
        );
        model["generator"] = json!(gg);
        map_validation_counts = c.counts_since(mark);
        ctx = Some(c);
        expected = Some(cq);
        hex_point(&qq)
    } else {
        data["points"][m][t].clone()
    };
    let g = build(data, &model);
    let q = point(&g, &target);
    let mut ops = GroupOps::default();
    assert!(!g.is_identity(&q));
    assert!(g.is_identity(&g.mul(&mut ops, g.generator, g.r)));
    assert!(g.is_identity(&g.mul(&mut ops, q, g.r)));
    ColdEndpoint {
        g,
        q,
        ctx,
        expected,
        setup_counts,
        map_validation_counts,
        group_validation_counts: ops,
    }
}
fn cold_solve(data: &Value, m: usize, t: usize, method: &str, seed: u64) -> Value {
    let clock = Instant::now();
    let endpoint = cold_endpoint(data, m, t);
    let setup_ns = clock.elapsed().as_nanos() as u64;
    let mut result = solve(&endpoint.g, endpoint.q, method, seed, 32, 10000);
    let core_ns = result["wall_ns"].as_u64().unwrap();
    let recovery_clock = Instant::now();
    let mut recovery_ops = GroupOps::default();
    let mut map_recovery_counts = Value::Null;
    if let Some(k) = result["recovered"].as_u64() {
        let rr = endpoint.g.mul(&mut recovery_ops, endpoint.g.generator, k);
        assert_eq!(endpoint.g.encode(rr), endpoint.g.encode(endpoint.q));
        if let Some(c) = &endpoint.ctx {
            let mark = c.mark();
            let cp = c
                .lift_projection(decimal_point(&endpoint.g, rr).as_ref())
                .unwrap();
            map_recovery_counts = c.counts_since(mark);
            assert_eq!(
                Some(cp),
                endpoint.expected,
                "recovered scalar must reproduce input compact coordinates"
            );
        }
    }
    let recovery_ns = recovery_clock.elapsed().as_nanos() as u64;
    let total = clock.elapsed().as_nanos() as u64;
    result["endpoint_costs"] = json!({"cold_total_wall_ns":total,"setup_and_input_validation_wall_ns":setup_ns,"core_wall_ns":core_ns,"recovery_wall_ns":recovery_ns,"map_class_setup_counts":endpoint.setup_counts,"map_membership_projection_counts":endpoint.map_validation_counts,"map_recovery_counts":map_recovery_counts,"group_input_validation_counts":endpoint.group_validation_counts,"group_recovery_counts":recovery_ops,"teardown_and_serialization_excluded":true,"biguint_counters_overlap_unpriced":true});
    result
}
fn pure_core(result: &Value) -> Value {
    let mut v = result.clone();
    v.as_object_mut().unwrap().remove("endpoint_costs");
    without_clocks(&mut v);
    v
}
fn cold_scalar(data: &Value, m: usize, t: usize, k: u64) -> Value {
    let clock = Instant::now();
    let e = cold_endpoint(data, m, t);
    let setup_ns = clock.elapsed().as_nanos() as u64;
    let mut ops = GroupOps::default();
    let mut last = e.g.identity();
    let mut compact_last = None;
    let mut first_compact = None;
    let mut core_ns = 0u64;
    let mut lift_ns = 0u64;
    let mark = e.ctx.as_ref().map(|c| c.mark());
    for _ in 0..64 {
        let c = Instant::now();
        last = std::hint::black_box(e.g.mul(
            &mut ops,
            std::hint::black_box(e.q),
            std::hint::black_box(k),
        ));
        core_ns += c.elapsed().as_nanos() as u64;
        if let Some(ctx) = &e.ctx {
            let c = Instant::now();
            let cp = std::hint::black_box(
                ctx.lift_projection(decimal_point(&e.g, last).as_ref())
                    .unwrap(),
            );
            lift_ns += c.elapsed().as_nanos() as u64;
            if let Some(first) = &first_compact {
                assert_eq!(&cp, first);
            } else {
                first_compact = Some(cp.clone());
            }
            compact_last = Some(cp);
        }
    }
    let lift_counts = match (&e.ctx, mark) {
        (Some(c), Some(mark)) => c.counts_since(mark),
        _ => Value::Null,
    };
    let total = clock.elapsed().as_nanos() as u64;
    json!({"wall_ns":total,"cold_total_wall_ns":total,"setup_and_input_validation_wall_ns":setup_ns,"scalar_core_wall_ns":core_ns,"lift_wall_ns":lift_ns,"repetitions":64,"scalar":k,"output":e.g.encode(last),"compact_output":compact_last,"lift_evaluations":if m==1{64}else{0},"group_ops":ops,"field_ops":ops.field_ops,"map_class_setup_counts":e.setup_counts,"map_membership_projection_counts":e.map_validation_counts,"map_lift_counts":lift_counts,"group_input_validation_counts":e.group_validation_counts,"teardown_and_serialization_excluded":true,"biguint_counters_overlap_unpriced":true})
}
pub fn compact_benchmark(input: &str, out: &str) {
    compact_run(input, out, None);
}
fn compact_run(input: &str, out: &str, predecessor: Option<&str>) {
    fs::create_dir(out).expect("fresh endpoint output");
    let data = read(input);
    assert_eq!(data["schema"], "conductor.compact-endpoint-inputs/v1");
    assert_eq!(data["models"].as_array().unwrap().len(), 3);
    assert_eq!(data["points"][0].as_array().unwrap().len(), 32);
    assert_eq!(data["measured_rounds"], 6);
    assert_eq!(data["warmup_rounds"], 1);
    assert_eq!(data["scalar_batch_repetitions"], 64);
    if data["resume_control_only"] == true {
        assert_eq!(data["p"], "43");
        assert_eq!(data["r"], 43);
        assert_eq!(data["IC_factor_base_size"], 8);
    } else {
        assert_eq!(data["IC_factor_base_size"], 32);
    }
    assert_eq!(data["IC_trial_cap"], 10000);
    // Process-level control selection; actual cold entry/timer remains exact v3.
    let solve_panel: fn(&Value, usize, usize, &str, u64) -> Value =
        if data["resume_control_only"] == true {
            cold_solve_p43_control
        } else {
            cold_solve
        };
    crate::signals::install();
    let _lock =
        crate::isolation::BenchLock::acquire(crate::isolation::DEFAULT_LOCK, false).unwrap();
    write(
        Path::new(out).join("conditions-before.json"),
        &json!({"earned_level":"L0","wall_clock_admitted":false,"affinity_readback":crate::isolation::own_affinity(),"conditions":crate::isolation::conditions(&[]),"scope":"cold endpoint diagnostics, no high-fidelity timing admission"}),
    );
    let master = data["solver_seed"].as_u64().unwrap();
    let mut raw = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(Path::new(out).join("records.jsonl"))
        .unwrap();
    let mut solved = Vec::new();
    let mut scalar_replay = Vec::new();
    let mut ic_replay = Vec::new();
    let mut compact_outputs = Vec::new();
    let mut rows = 0u64;
    let mut core_controls = 0u64;
    let prefix = predecessor.map(|p| read_retained_prefix(input, &data, p));
    let first_round = prefix.as_ref().map(|p| p.first_missing_round).unwrap_or(0);
    let prefix_provenance = prefix.as_ref().map(|p| p.provenance.clone());
    if let Some(prefix) = prefix {
        write(
            Path::new(out).join("retained-prefix.json"),
            &prefix.provenance,
        );
        core_controls = prefix.core_comparisons;
        for (line, row) in prefix.rows {
            let m = row["model"].as_u64().unwrap() as usize;
            let t = row["target"].as_u64().unwrap() as usize;
            let round = row["round"].as_u64().unwrap() as usize;
            let result = &row["result"];
            if row["kind"] == "solve" {
                let mi = METHODS
                    .iter()
                    .position(|&s| Some(s) == row["method"].as_str())
                    .unwrap();
                collect_replay(
                    result,
                    m,
                    t,
                    mi,
                    round,
                    if row["role"] == "AA" { 1 } else { 0 },
                    &mut solved,
                    &mut ic_replay,
                );
            } else {
                let k = result["scalar"].as_u64().unwrap();
                scalar_replay.push(json!([
                    m,
                    t,
                    k,
                    point_number(&result["output"]),
                    round,
                    0,
                    64
                ]));
                if m == 1 {
                    let p: CompactPoint =
                        serde_json::from_value(result["compact_output"].clone()).unwrap();
                    compact_outputs.push(json!([t, k, compact_numeric(&p), round, 64]));
                }
            }
            writeln!(raw, "{line}").unwrap();
            raw.flush().unwrap();
            rows += 1;
        }
    }
    let mut emit = |v: Value| {
        writeln!(raw, "{v}").unwrap();
        raw.flush().unwrap();
        rows += 1;
    };
    for round in first_round..7usize {
        let warmup = round == 0;
        for (mi, method) in METHODS.iter().enumerate() {
            let seed = crate::canonical::splitmix64(master ^ (round as u64) << 32 ^ mi as u64);
            let mut previous = None;
            for repeat in 0..2 {
                let result = solve_panel(&data, 0, 0, method, seed);
                let pure = pure_core(&result);
                if let Some(p) = previous {
                    assert_eq!(p, pure, "A/A core drift");
                }
                previous = Some(pure);
                collect_replay(&result, 0, 0, mi, round, 1, &mut solved, &mut ic_replay);
                emit(
                    json!({"kind":"solve","role":"AA","round":round,"warmup":warmup,"target":0,"model":0,"repeat":repeat,"method":method,"seed":seed,"result":result}),
                );
            }
        }
        for t in 0..32usize {
            for (mi, method) in METHODS.iter().enumerate() {
                let seed = crate::canonical::splitmix64(
                    master ^ (round as u64) << 32 ^ (t as u64) << 8 ^ mi as u64,
                );
                let mut paired = None;
                for turn in 0..3usize {
                    assert!(crate::signals::interrupted().is_none(), "interrupted");
                    let m = (turn + round + t + mi) % 3;
                    let result = solve_panel(&data, m, t, method, seed);
                    if m != 0 {
                        let p = pure_core(&result);
                        if let Some(previous) = &paired {
                            assert_eq!(&p, previous, "compact/projected-generator core mismatch");
                            core_controls += 1;
                        }
                        paired = Some(p);
                    }
                    assert!(result["recovered"].is_null() || result["verified"] == true);
                    collect_replay(&result, m, t, mi, round, 0, &mut solved, &mut ic_replay);
                    emit(
                        json!({"kind":"solve","role":"main","round":round,"warmup":warmup,"target":t,"model":m,"method":method,"seed":seed,"result":result}),
                    );
                }
            }
            for value in data["scalar_values"].as_array().unwrap() {
                let k = value.as_u64().unwrap();
                let mut paired = None;
                for turn in 0..3usize {
                    let m = (turn + round + t) % 3;
                    let result = cold_scalar(&data, m, t, k);
                    if m != 0 {
                        let p = json!([result["output"], result["group_ops"], result["field_ops"]]);
                        if let Some(previous) = &paired {
                            assert_eq!(&p, previous, "compact/control scalar core mismatch");
                            core_controls += 1;
                        }
                        paired = Some(p);
                    }
                    scalar_replay.push(json!([
                        m,
                        t,
                        k,
                        point_number(&result["output"]),
                        round,
                        0,
                        64
                    ]));
                    if m == 1 {
                        let p: CompactPoint =
                            serde_json::from_value(result["compact_output"].clone()).unwrap();
                        compact_outputs.push(json!([t, k, compact_numeric(&p), round, 64]));
                    }
                    emit(
                        json!({"kind":"scalar","role":"main","round":round,"warmup":warmup,"target":t,"model":m,"result":result}),
                    );
                }
            }
        }
    }
    let models: Vec<_> = data["models"]
        .as_array()
        .unwrap()
        .iter()
        .map(|m| {
            json!([
                number(&big(&m["a"])),
                number(&big(&m["b"])),
                point_number(&m["generator"])
            ])
        })
        .collect();
    let mut points = Vec::new();
    for m in 0..3 {
        let mut v = Vec::new();
        for t in 0..32 {
            let e = cold_endpoint(&data, m, t);
            v.push(point_number(&json!(e.g.encode(e.q))));
        }
        points.push(v);
    }
    write(
        Path::new(out).join("replay.gpvec"),
        &json!([
            number(&big(&data["p"])),
            number(&big(&data["N"])),
            data["r"],
            models,
            points,
            solved,
            scalar_replay,
            ic_replay
        ]),
    );
    let cg: CompactPoint =
        serde_json::from_value(data["models"][1]["compact_generator"].clone()).unwrap();
    let cp: Vec<_> = data["points"][1]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| compact_numeric(&serde_json::from_value::<CompactPoint>(v.clone()).unwrap()))
        .collect();
    write(
        Path::new(out).join("compact-replay.gpvec"),
        &json!([compact_numeric(&cg), cp, compact_outputs]),
    );
    write(
        Path::new(out).join("conditions-after.json"),
        &json!(crate::isolation::conditions(&[])),
    );
    write(
        Path::new(out).join("completed.json"),
        &json!({"execution_complete":true,"resume_prefix":prefix_provenance,"raw_rows":rows,"targets":32,"models":3,"warmup_rounds":1,"measured_rounds":6,"scalar_values":7,"scalar_batch_repetitions":64,"compact_control_core_comparisons":core_controls,"isolation_level":"L0","wall_clock_admitted":false,"arithmetic":"all cores PrimeMont4 on E; compact point costs separately charged","setup":"per cold solver and per scalar batch","compact_scalar_lifts":"one actual canonical lift per repetition,64per batch","scope":"input file read/synthetic target creation/external GP replay/serialization/teardown excluded; map/context/input validation/core/recovery included","global_geometry_certified":false,"target_End_conductor_certified":false,"original80bit_goal_complete":false}),
    );
}

include!("resume_api-v6.rs");
