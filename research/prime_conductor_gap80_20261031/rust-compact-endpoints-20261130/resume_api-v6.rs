// Whole-round restart of a genuinely resource-censored predecessor. Algorithms,
// coordinate-only cold_solve and per-repetition scalar lifts are unchanged.
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;
struct RetainedPrefix {
    rows: Vec<(String, Value)>,
    first_missing_round: usize,
    core_comparisons: u64,
    provenance: Value,
}
fn raw_key(v: &Value, data: &Value) -> String {
    let r = v["round"].as_u64().expect("round");
    let t = v["target"].as_u64().expect("target");
    let m = v["model"].as_u64().expect("model");
    assert!(r < 7 && t < 32 && m < 3);
    assert_eq!(v["warmup"], r == 0);
    match v["kind"].as_str().unwrap() {
        "solve" => {
            let method = v["method"].as_str().unwrap();
            let mi = METHODS
                .iter()
                .position(|&s| s == method)
                .expect("known method");
            let master = data["solver_seed"].as_u64().unwrap();
            let role = v["role"].as_str().unwrap();
            let seed = if role == "AA" {
                assert_eq!((t, m), (0, 0));
                assert!(v["repeat"] == 0 || v["repeat"] == 1);
                crate::canonical::splitmix64(master ^ r << 32 ^ mi as u64)
            } else {
                assert_eq!(role, "main");
                assert!(v.get("repeat").is_none());
                crate::canonical::splitmix64(master ^ r << 32 ^ t << 8 ^ mi as u64)
            };
            assert_eq!(v["seed"], seed);
            if !v["result"]["recovered"].is_null() {
                assert_eq!(v["result"]["verified"], true);
            }
            format!(
                "s:{r}:{t}:{m}:{mi}:{role}:{}",
                v.get("repeat").unwrap_or(&Value::Null)
            )
        }
        "scalar" => {
            assert_eq!(v["role"], "main");
            let k = v["result"]["scalar"].as_u64().unwrap();
            assert!(data["scalar_values"]
                .as_array()
                .unwrap()
                .iter()
                .any(|s| s.as_u64() == Some(k)));
            assert_eq!(v["result"]["repetitions"], 64);
            assert_eq!(v["result"]["lift_evaluations"], if m == 1 { 64 } else { 0 });
            format!("m:{r}:{t}:{m}:{k}")
        }
        _ => panic!("unknown predecessor row kind"),
    }
}
fn read_retained_prefix(input: &str, data: &Value, stage: &str) -> RetainedPrefix {
    use std::io::{BufRead, BufReader};
    let stage = Path::new(stage);
    let exit = fs::read_to_string(stage.join("native.exit")).unwrap();
    assert!(
        matches!(exit.trim(), "124" | "137"),
        "restart requires resource censoring, not arithmetic failure"
    );
    assert!(
        !stage.join("native/completed.json").exists(),
        "completed native stage needs replay repair, not restart"
    );
    assert_eq!(
        fs::read(input).unwrap(),
        fs::read(stage.join("inputs/cases.json")).unwrap(),
        "restart input bytes differ"
    );
    let rawpath = stage.join("native/records.jsonl");
    let mut rows = Vec::new();
    let mut keys: [BTreeSet<String>; 7] = Default::default();
    let mut previous = 0usize;
    for line in BufReader::new(fs::File::open(&rawpath).unwrap()).lines() {
        let line = line.unwrap();
        let row: Value = serde_json::from_str(&line).expect("complete flushed JSON row");
        let r = row["round"].as_u64().unwrap() as usize;
        assert!(r >= previous && r < 7, "ordered predecessor rounds");
        previous = r;
        let key = raw_key(&row, data);
        assert!(keys[r].insert(key), "duplicate predecessor row");
        rows.push((line, row));
    }
    let start = (0..7)
        .find(|&r| keys[r].len() != 966)
        .expect("all seven rounds present; replay predecessor instead");
    assert!(start > 0, "no complete round to retain");
    for r in 0..start {
        let mut expected = BTreeSet::new();
        for mi in 0..3 {
            for repeat in 0..2 {
                expected.insert(format!("s:{r}:0:0:{mi}:AA:{repeat}"));
            }
        }
        for t in 0..32 {
            for m in 0..3 {
                for mi in 0..3 {
                    expected.insert(format!("s:{r}:{t}:{m}:{mi}:main:null"));
                }
                for k in data["scalar_values"].as_array().unwrap() {
                    expected.insert(format!("m:{r}:{t}:{m}:{}", k.as_u64().unwrap()));
                }
            }
        }
        assert_eq!(
            keys[r], expected,
            "predecessor round is not complete fixed cohort"
        );
    }
    for r in start + 1..7 {
        assert!(
            keys[r].is_empty(),
            "later rounds after incomplete predecessor round"
        );
    }
    let original_rows = rows.len();
    rows.retain(|(_, v)| v["round"].as_u64().unwrap() < (start as u64));
    let mut pairs: BTreeMap<String, [Option<Value>; 2]> = BTreeMap::new();
    let mut aa: BTreeMap<String, [Option<Value>; 2]> = BTreeMap::new();
    for (_, v) in &rows {
        let m = v["model"].as_u64().unwrap();
        let r = v["round"].as_u64().unwrap();
        let t = v["target"].as_u64().unwrap();
        let result = &v["result"];
        if v["kind"] == "solve" && v["role"] == "AA" {
            let pair = aa.entry(format!("{r}:{}", v["method"])).or_default();
            let repeat = v["repeat"].as_u64().unwrap() as usize;
            assert!(pair[repeat].is_none());
            pair[repeat] = Some(pure_core(result));
        }
        if m == 0 || v["role"] != "main" {
            continue;
        }
        let (key, value) = if v["kind"] == "solve" {
            (format!("s:{r}:{t}:{}", v["method"]), pure_core(result))
        } else {
            (
                format!("m:{r}:{t}:{}", result["scalar"]),
                json!([result["output"], result["group_ops"], result["field_ops"]]),
            )
        };
        let pair = pairs.entry(key).or_default();
        assert!(pair[(m - 1) as usize].is_none());
        pair[(m - 1) as usize] = Some(value);
    }
    assert_eq!(pairs.len(), start * 320);
    assert_eq!(aa.len(), start * 3);
    for pair in pairs.values().chain(aa.values()) {
        assert!(pair[0].is_some() && pair[1].is_some());
        assert_eq!(pair[0], pair[1], "retained paired/A-A core drift");
    }
    let provenance = json!({"schema":"conductor.endpoint-whole-round-prefix/v1","predecessor_stage":stage.to_string_lossy(),"predecessor_checkpoint":fs::read_to_string(stage.join("checkpoint.txt")).unwrap(),"predecessor_native_exit":exit.trim(),"predecessor_raw_sha256":format!("{:x}",Sha256::digest(fs::read(&rawpath).unwrap())),"input_sha256":format!("{:x}",Sha256::digest(fs::read(input).unwrap())),"retained_rows":rows.len(),"predecessor_partial_rows_not_reused_but_preserved":original_rows-rows.len(),"first_missing_round":start,"completed_rounds_retained":(0..start).collect::<Vec<_>>(),"scope":"separate processes; cold calls unchanged; L0 clocks unadmitted; old partial trial remains whole"});
    RetainedPrefix {
        rows,
        first_missing_round: start,
        core_comparisons: pairs.len() as u64,
        provenance,
    }
}
pub fn compact_resume(input: &str, predecessor: &str, out: &str) {
    compact_run(input, out, Some(predecessor));
}

// Anomalous p=43 geometry control only: never a security or timing comparison.
pub fn prepare_resume_control(out: &str) {
    fs::create_dir(out).unwrap();
    let saved =
        read("/workspace/recovery-tools/compact-point-runs/qualify-v2-b/fixtures/fixture.json");
    let params = &saved["cases"][0]["parameters"];
    let old = read("/workspace/recovery-tools/miller-cover-runs/replay-a/result-line1.json");
    let ctx = CompactContext::new(params).unwrap();
    let cg: CompactPoint = serde_json::from_value(saved["cases"][0]["points"][1].clone()).unwrap();
    let rg = ctx.validate_and_project(&cg).unwrap().unwrap();
    let models = json!([
       {"tag":"source_E","a":params["source"][0],"b":params["source"][1],"generator":old["images"][0]["source_point"]},
       {"tag":"compact_C_via_Pi","a":params["source"][0],"b":params["source"][1],"generator":rg,"compact_generator":cg},
       {"tag":"E_projected_generator_control","a":params["source"][0],"b":params["source"][1],"generator":rg}
    ]);
    let q = params["subgroup_order"]
        .as_str()
        .unwrap()
        .parse::<u64>()
        .unwrap();
    let control_data = json!({"p":params["p"],"N":params["source_group_order"],"r":q});
    let source_group = build(&control_data, &models[0]);
    let mut answers = Vec::new();
    let mut points = [Vec::new(), Vec::new(), Vec::new()];
    for i in 0..32 {
        let source: [String; 2] =
            serde_json::from_value(old["images"][i]["source_point"].clone()).unwrap();
        let cp: CompactPoint =
            serde_json::from_value(saved["cases"][0]["points"][i + 1].clone()).unwrap();
        let projection = ctx.validate_and_project(&cp).unwrap().unwrap();
        let expected = hex_point(&source);
        let answer = (1..q)
            .find(|&k| {
                json!(source_group
                    .encode(source_group.mul(&mut GroupOps::default(), source_group.generator, k))
                    .unwrap())
                    == expected
            })
            .expect("finite control point logarithm");
        answers.push(answer);
        points[0].push(hex_point(&source));
        points[1].push(json!(cp));
        points[2].push(hex_point(&projection));
    }
    let q = params["subgroup_order"]
        .as_str()
        .unwrap()
        .parse::<u64>()
        .unwrap();
    write(
        Path::new(out).join("cases.json"),
        &json!({"schema":"conductor.compact-endpoint-inputs/v1","parameters":params,"p":params["p"],"N":params["source_group_order"],"r":q,"ell":params["ell"],"models":models,"points":points,"scalar_values":[1,2,3,17,65537,1073741823,q-1],"scalar_batch_repetitions":64,"warmup_rounds":1,"measured_rounds":6,"solver_seed":0x80cd_2026_1130_aabbu64,"IC_factor_base_size":8,"resume_control_only":true,"IC_trial_cap":10000,"scope":"p43 anomalous geometry/restart control only, not security or performance"}),
    );
    assert_eq!(answers.iter().copied().collect::<BTreeSet<_>>().len(), 32);
    write(Path::new(out).join("answers.gpvec"), &json!(answers));
}
pub fn make_resume_control_prefix(full: &str, input: &str, out: &str) {
    use std::io::{BufRead, BufReader};
    let full = Path::new(full);
    assert_eq!(
        read(full.join("completed.json").to_str().unwrap())["raw_rows"],
        6762
    );
    let lines: Vec<String> = BufReader::new(fs::File::open(full.join("records.jsonl")).unwrap())
        .lines()
        .map(Result::unwrap)
        .collect();
    assert_eq!(lines.len(), 6762);
    let root = Path::new(out);
    fs::create_dir(root).unwrap();
    for name in [
        "positive",
        "nonresource",
        "changed-input",
        "missing-row",
        "changed-seed",
        "paired-counter",
    ] {
        let dir = root.join(name);
        fs::create_dir(&dir).unwrap();
        fs::create_dir(dir.join("native")).unwrap();
        fs::create_dir(dir.join("inputs")).unwrap();
        fs::copy(input, dir.join("inputs/cases.json")).unwrap();
        if name == "changed-input" {
            use std::io::Write;
            writeln!(fs::OpenOptions::new()
                .append(true)
                .open(dir.join("inputs/cases.json"))
                .unwrap())
            .unwrap();
        }
        fs::write(
            dir.join("native.exit"),
            if name == "nonresource" {
                "101\n"
            } else {
                "124\n"
            },
        )
        .unwrap();
        fs::write(dir.join("checkpoint.txt"),"SYNTHETIC FAULT INJECTION: expected status fixture, not an observed timeout; generated from a completed p43 geometry control\n").unwrap();
        let mut file = fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(dir.join("native/records.jsonl"))
            .unwrap();
        let mut changed = false;
        for (i, line) in lines.iter().take(1939).enumerate() {
            if name == "missing-row" && i == 120 {
                continue;
            }
            let mut row: Value = serde_json::from_str(line).unwrap();
            if name == "changed-seed" && i == 6 {
                assert_ne!(row["seed"], 0);
                row["seed"] = json!(0);
                changed = true;
            }
            if name == "paired-counter"
                && !changed
                && row["kind"] == "solve"
                && row["role"] == "main"
                && row["model"] == 1
            {
                let adds = row["result"]["group_ops"]["adds"].as_u64().unwrap();
                row["result"]["group_ops"]["adds"] = json!(adds + 1);
                changed = true;
            }
            if changed
                && (name == "changed-seed" && i == 6
                    || name == "paired-counter"
                        && row["kind"] == "solve"
                        && row["role"] == "main"
                        && row["model"] == 1)
            {
                writeln!(file, "{row}").unwrap();
            } else {
                writeln!(file, "{line}").unwrap();
            }
        }
        assert!(changed || !matches!(name, "changed-seed" | "paired-counter"));
    }
    write(
        root.join("synthetic-control.json"),
        &json!({"scope":"explicit synthetic fault-injection fixtures; statuses are expected test inputs, never observed benchmark exit claims","complete_round_rows":1932,"partial_round_rows":7,"source_full_raw":full.join("records.jsonl").to_string_lossy(),"negative_cases":["nonresource","changed-input","missing-row","changed-seed","paired-counter"]}),
    );
}
fn remove_diagnostic_clocks(v: &mut Value) {
    match v {
        Value::Object(m) => {
            m.retain(|k, _| !k.ends_with("wall_ns"));
            for value in m.values_mut() {
                remove_diagnostic_clocks(value);
            }
        }
        Value::Array(a) => {
            for value in a {
                remove_diagnostic_clocks(value);
            }
        }
        _ => {}
    }
}
pub fn check_resume_control(full: &str, resumed: &str, prefix: &str, out: &str) {
    use std::io::{BufRead, BufReader};
    let full = Path::new(full);
    let resumed = Path::new(resumed);
    let prefix = Path::new(prefix);
    fs::create_dir(out).unwrap();
    let summary = read(resumed.join("completed.json").to_str().unwrap());
    assert_eq!(summary["raw_rows"], 6762);
    assert_eq!(summary["compact_control_core_comparisons"], 2240);
    assert_eq!(summary["resume_prefix"]["first_missing_round"], 2);
    assert_eq!(summary["resume_prefix"]["retained_rows"], 1932);
    assert_eq!(
        summary["resume_prefix"]["predecessor_partial_rows_not_reused_but_preserved"],
        7
    );
    for name in ["replay.gpvec", "compact-replay.gpvec"] {
        assert_eq!(
            fs::read(full.join(name)).unwrap(),
            fs::read(resumed.join(name)).unwrap(),
            "all replay vectors must match uninterrupted control exactly"
        );
    }
    let original = fs::read(prefix.join("native/records.jsonl")).unwrap();
    let mut cutoff = 0usize;
    let mut count = 0;
    for (i, &b) in original.iter().enumerate() {
        if b == b'\n' {
            count += 1;
            if count == 1932 {
                cutoff = i + 1;
                break;
            }
        }
    }
    assert!(cutoff > 0);
    let actual = fs::read(resumed.join("records.jsonl")).unwrap();
    assert!(
        actual.starts_with(&original[..cutoff]),
        "retained prefix bytes differ"
    );
    let load = |p: &Path| {
        BufReader::new(fs::File::open(p.join("records.jsonl")).unwrap())
            .lines()
            .map(|l| serde_json::from_str::<Value>(&l.unwrap()).unwrap())
            .collect::<Vec<_>>()
    };
    let a = load(full);
    let b = load(resumed);
    assert_eq!(a.len(), 6762);
    assert_eq!(b.len(), 6762);
    for (mut a, mut b) in a.into_iter().zip(b) {
        remove_diagnostic_clocks(&mut a);
        remove_diagnostic_clocks(&mut b);
        assert_eq!(
            a, b,
            "restart altered a non-clock output/counter or ordering"
        );
    }
    write(
        Path::new(out).join("resume-control-certificate.json"),
        &json!({"schema":"conductor.resume-control-certificate/v1","scope":"p43 anomalous geometry control with explicit synthetic fault injection, not a security/timing claim","full_rows_compared":6762,"retained_prefix_rows_byte_identical":1932,"partial_rows_not_reused":7,"first_resumed_round":2,"paired_core_comparisons":2240,"replay_vectors_byte_identical":true}),
    );
    println!("PASS restart control:6762 non-clock rows/counters/order match uninterrupted control;1932prefix rows byte-identical;7partial rows preserved;both replay vectors byte-identical");
}

// Only the explicitly tagged anomalous p43 qualification uses B8.
fn cold_solve_p43_control(data: &Value, m: usize, t: usize, method: &str, seed: u64) -> Value {
    let clock = Instant::now();
    let endpoint = cold_endpoint(data, m, t);
    let setup_ns = clock.elapsed().as_nanos() as u64;
    let mut result = solve(&endpoint.g, endpoint.q, method, seed, 8, 10000);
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
