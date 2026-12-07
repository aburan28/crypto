//! Independent custody and result analysis for the source-frozen Rust panel.
//! Partial F4 row-reduction counters are never promoted to complete solve cost.

use crate::shared::{self, CONTROLS, FIXTURES};
use serde_json::{json, Map, Value};
use std::collections::BTreeMap;
use std::fs;
use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};

fn fail<T>(message: impl Into<String>) -> Result<T, String> {
    Err(message.into())
}

fn check(condition: bool, message: impl Into<String>) -> Result<(), String> {
    if condition {
        Ok(())
    } else {
        fail(message)
    }
}

fn object(path: &Path, schema: Option<&str>) -> Result<Value, String> {
    let bytes = fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let value: Value =
        serde_json::from_slice(&bytes).map_err(|e| format!("{}: {e}", path.display()))?;
    check(
        value.is_object(),
        format!("{}: JSON object required", path.display()),
    )?;
    if let Some(name) = schema {
        check(
            value["schema"] == name,
            format!("{}: wrong schema", path.display()),
        )?;
    }
    Ok(value)
}

fn string<'a>(value: &'a Value, field: &str) -> Result<&'a str, String> {
    value[field]
        .as_str()
        .ok_or_else(|| format!("{field}: string required"))
}

fn array<'a>(value: &'a Value, field: &str) -> Result<&'a Vec<Value>, String> {
    value[field]
        .as_array()
        .ok_or_else(|| format!("{field}: array required"))
}

fn natural(value: &Value, label: &str) -> Result<u64, String> {
    value
        .as_u64()
        .or_else(|| {
            value.as_str().and_then(|s| {
                (!s.is_empty() && s.bytes().all(|c| c.is_ascii_digit()))
                    .then(|| s.parse().ok())
                    .flatten()
            })
        })
        .ok_or_else(|| format!("{label}: nonnegative integer required"))
}

fn optional_natural(value: &Value, label: &str) -> Result<(), String> {
    if value.is_null() {
        Ok(())
    } else {
        natural(value, label).map(|_| ())
    }
}

fn strings(values: &[&str]) -> Value {
    json!(values)
}

fn path_field(value: &Value, name: &str) -> Result<PathBuf, String> {
    Ok(PathBuf::from(string(value, name)?))
}

fn call_receipt(prefix: &Path, stated: &Value, cap: Option<bool>) -> Result<Value, String> {
    let receipt = object(
        &shared::suffix(prefix, "call.json"),
        Some("m61-dickson-y-external-call/v1"),
    )?;
    check(
        &receipt == stated,
        format!("{}: call differs from summary", prefix.display()),
    )?;
    for suffix in ["stdout", "stderr"] {
        let path = shared::suffix(prefix, suffix);
        check(
            path.is_file(),
            format!("{}: raw output missing", path.display()),
        )?;
        check(
            receipt[format!("{suffix}_sha256")] == shared::sha256(&path)?,
            format!("{}: raw hash mismatch", path.display()),
        )?;
    }
    check(
        natural(&receipt["deadline_seconds"], "deadline_seconds")? > 0,
        format!("{}: invalid deadline", prefix.display()),
    )?;
    if let Some(capped) = cap {
        let expected = if capped {
            json!(shared::AS_LIMIT)
        } else {
            Value::Null
        };
        check(
            receipt["rlimit_as_bytes"] == expected,
            format!("{}: wrong address-space cap", prefix.display()),
        )?;
    }
    check(
        receipt["thread_env"] == json!({"RAYON_NUM_THREADS":"1", "OMP_NUM_THREADS":"1"}),
        format!("{}: thread environment changed", prefix.display()),
    )?;
    for field in ["wall_ns", "user_cpu_ns", "system_cpu_ns", "peak_rss_kib"] {
        optional_natural(&receipt[field], field)?;
    }
    check(
        receipt["timed_out"].is_boolean(),
        format!("{}: timeout Boolean missing", prefix.display()),
    )?;
    Ok(receipt)
}

fn controls(panel: &Path, summary: &Value) -> Result<(), String> {
    check(
        summary["control_order"] == strings(&CONTROLS),
        "control order changed",
    )?;
    let listed = array(summary, "controls")?;
    check(listed.len() == CONTROLS.len(), "producer controls missing")?;
    for (item, name) in listed.iter().zip(CONTROLS) {
        check(item["name"] == name, format!("{name}: reordered control"))?;
        let prefix = panel.join("controls").join(name);
        let call = call_receipt(&prefix, &item["call"], Some(true))?;
        check(
            call["command"]
                == json!([
                    summary["producer_binary"],
                    "--control",
                    name,
                    prefix.to_string_lossy()
                ]),
            format!("{name}: producer command changed"),
        )?;
        check(
            call["deadline_seconds"] == 120
                && call["returncode"] == 0
                && call["timed_out"] == false
                && item["passed"] == true,
            format!("{name}: producer control failed"),
        )?;
        for suffix in ["json", "tsv"] {
            let path = shared::suffix(&prefix, suffix);
            check(
                path.is_file()
                    && item[format!("producer_{suffix}_sha256")] == shared::sha256(&path)?,
                format!("{name}: output absent or hash mismatch"),
            )?;
        }
        let producer = object(&shared::suffix(&prefix, "json"), None)?;
        check(
            producer["control_id"] == name
                && producer["passed"] == true
                && producer["source_sha256"] == summary["producer_source_sha256"],
            format!("{name}: producer identity/status mismatch"),
        )?;
    }
    Ok(())
}

fn checks(panel: &Path, summary: &Value) -> Result<BTreeMap<String, Value>, String> {
    let expected = [
        "fixed_controls",
        "producer_control_files",
        "p8191_b8_pair",
        "p131071_b8_pair",
        "full_panel",
    ];
    let listed = array(summary, "verifications")?;
    check(
        listed.len() == expected.len(),
        "verification receipts missing",
    )?;
    let mut by_name = BTreeMap::new();
    for (item, name) in listed.iter().zip(expected) {
        check(
            item["name"] == name,
            format!("{name}: verification order changed"),
        )?;
        let call = call_receipt(&panel.join("checks").join(name), &item["call"], Some(false))?;
        let deadline = if name == "full_panel" {
            shared::VERIFIER_FULL_LIMIT
        } else {
            shared::VERIFIER_PARTIAL_LIMIT
        };
        check(
            call["deadline_seconds"] == deadline,
            format!("{name}: verifier deadline changed"),
        )?;
        let passed = call["returncode"] == 0 && call["timed_out"] == false;
        check(
            item["passed"] == passed,
            format!("{name}: process/status mismatch"),
        )?;
        if ["fixed_controls", "producer_control_files", "full_panel"].contains(&name) {
            check(passed, format!("{name}: independent replay failed"))?;
        }
        by_name.insert(name.to_owned(), item.clone());
    }
    Ok(by_name)
}

fn case(
    panel: &Path,
    item: &Value,
    producer_binary: &str,
    producer_hash: &str,
) -> Result<(Value, Value, Option<Value>), String> {
    let id = string(item, "fixture_id")?;
    let fixture = shared::fixture(id).ok_or_else(|| format!("{id}: unlisted fixture"))?;
    let prefix = panel.join(id);
    let call = call_receipt(&prefix, &item["call"], Some(true))?;
    check(
        call["deadline_seconds"] == fixture.deadline,
        format!("{id}: wall cap changed"),
    )?;
    let mut command = vec![
        producer_binary.to_owned(),
        "--fixture".into(),
        id.into(),
        fixture.p.to_string(),
        fixture.b.to_string(),
        fixture.x.to_string(),
        fixture.y.to_string(),
        fixture.deadline.to_string(),
        "32".into(),
        prefix.to_string_lossy().into_owned(),
    ];
    let construction = item["mode"] == "construction_only";
    if construction {
        command.push("--construction-only".into());
    }
    check(
        item["mode"] == "search_or_geometry" || construction,
        format!("{id}: unknown mode"),
    )?;
    check(
        call["command"] == json!(command),
        format!("{id}: coordinate command changed"),
    )?;
    let external = string(item, "external_status")?;
    check(
        ["completed_process", "external_censor"].contains(&external),
        format!("{id}: external status missing"),
    )?;
    let tsv = shared::suffix(&prefix, "tsv");
    let cost = shared::suffix(&prefix, "json");
    for (path, path_key, hash_key) in [
        (&tsv, "producer_tsv_path", "producer_tsv_sha256"),
        (&cost, "producer_json_path", "producer_json_sha256"),
    ] {
        if path.exists() {
            check(
                item[path_key].as_str() == path.to_str() && item[hash_key] == shared::sha256(path)?,
                format!("{id}: native output identity/hash mismatch"),
            )?;
        } else {
            check(
                item[path_key].is_null() && item[hash_key].is_null(),
                format!("{id}: missing native output has nonnull hash"),
            )?;
        }
    }
    let selected = path_field(item, "selected_tsv_path")?;
    check(
        selected
            == if external == "completed_process" {
                tsv.clone()
            } else {
                panel.join("external_censors").join(format!("{id}.tsv"))
            },
        format!("{id}: selected TSV path changed"),
    )?;
    check(
        selected.is_file() && item["selected_tsv_sha256"] == shared::sha256(&selected)?,
        format!("{id}: selected TSV hash mismatch"),
    )?;
    let row = shared::parse_case(&selected, id)
        .ok_or_else(|| format!("{id}: selected case malformed"))?;
    check(
        item["selected_case"] == row,
        format!("{id}: selected case differs"),
    )?;
    let producer = if cost.is_file() {
        Some(object(&cost, Some("m61-dickson-y-matrix-producer/v1"))?)
    } else {
        None
    };
    if external == "completed_process" {
        check(
            call["returncode"] == 0
                && call["timed_out"] == false
                && item["censor"].is_null()
                && tsv.is_file()
                && producer.is_some(),
            format!("{id}: completed status despite process/output failure"),
        )?;
        let p = producer.as_ref().unwrap();
        check(
            p["fixture_id"] == id
                && p["p"] == fixture.p
                && p["b"] == fixture.b
                && p["target"] == json!({"x":fixture.x,"y":fixture.y})
                && p["verdict"] == row["verdict"]
                && p["complete"] == row["complete"]
                && p["candidate_count"] == row["candidate_count"]
                && p["source_sha256"] == producer_hash,
            format!("{id}: producer cost identity/status mismatch"),
        )?;
    } else {
        check(
            item["censor"]["kind"] == "external_censor"
                && item["censor"]["reason"]
                    .as_str()
                    .is_some_and(|s| !s.is_empty()),
            format!("{id}: external censor reason missing"),
        )?;
        check(
            row == json!({"verdict":"undetermined", "candidate_count":0,"complete":false}),
            format!("{id}: external censor converted to decision"),
        )?;
    }
    if construction {
        check(
            (row["verdict"] == "construction_only" || row["verdict"] == "undetermined")
                && row["complete"] == false,
            format!("{id}: ungated search claimed complete"),
        )?;
    }
    Ok((row, call, producer))
}

fn gate_checks(
    summary: &Value,
    cases: &BTreeMap<String, (Value, Value, Value, Option<Value>)>,
    verifies: &BTreeMap<String, Value>,
) -> Result<(), String> {
    let gates = summary["gates"].as_object().ok_or("B16 gates missing")?;
    check(
        gates.len() == 2 && gates.contains_key("8191") && gates.contains_key("131071"),
        "B16 gates changed",
    )?;
    for prime in [8191, 131071] {
        let pos = &cases[&format!("p{prime}_b8_pos")];
        let miss = &cases[&format!("p{prime}_b8_miss")];
        let pair = pos.0["external_status"] == "completed_process"
            && miss.0["external_status"] == "completed_process"
            && pos.1["verdict"] == "solutions"
            && pos.1["complete"] == true
            && miss.1["verdict"] == "miss"
            && miss.1["complete"] == true;
        let passed = verifies[&format!("p{prime}_b8_pair")]["passed"] == true;
        let gate = &gates[&prime.to_string()];
        check(
            gate["prime"] == prime
                && gate["b8_pair_complete"] == pair
                && gate["partial_verifier_passed"] == passed
                && gate["allow_b16_search"] == (pair && passed),
            format!("p{prime}: gate disagrees with pair"),
        )?;
        for label in ["pos", "miss"] {
            let mode = &cases[&format!("p{prime}_b16_{label}")].0["mode"];
            check(
                mode == if pair && passed {
                    "search_or_geometry"
                } else {
                    "construction_only"
                },
                format!("p{prime}: B16 mode contradicts gate"),
            )?;
        }
    }
    Ok(())
}

fn verifier_inputs(
    panel: &Path,
    summary: &Value,
    cases: &BTreeMap<String, (Value, Value, Value, Option<Value>)>,
    verifies: &BTreeMap<String, Value>,
) -> Result<(), String> {
    let binary = string(summary, "verifier_binary")?;
    check(
        verifies["fixed_controls"]["call"]["command"] == json!([binary, "--controls"]),
        "fixed verifier command changed",
    )?;
    let control_paths: Vec<_> = CONTROLS
        .iter()
        .map(|name| {
            panel
                .join("controls")
                .join(format!("{name}.tsv"))
                .to_string_lossy()
                .into_owned()
        })
        .collect();
    let mut expected = vec![binary.to_owned(), "--control-file".into()];
    expected.extend(control_paths.clone());
    check(
        verifies["producer_control_files"]["case_paths"] == json!(control_paths)
            && verifies["producer_control_files"]["call"]["command"] == json!(expected),
        "producer controls not all independently replayed",
    )?;
    for prime in [8191, 131071] {
        let name = format!("p{prime}_b8_pair");
        let mut command = vec![binary.to_owned(), "--partial".into()];
        for label in ["pos", "miss"] {
            command.push(
                string(
                    &cases[&format!("p{prime}_b8_{label}")].0,
                    "selected_tsv_path",
                )?
                .into(),
            );
        }
        check(
            verifies[&name]["call"]["command"] == json!(command),
            format!("{name}: verifier inputs changed"),
        )?;
    }
    let mut full = vec![binary.to_owned()];
    for fixture in FIXTURES {
        full.push(string(&cases[fixture.id].0, "selected_tsv_path")?.into());
    }
    check(
        verifies["full_panel"]["call"]["command"] == json!(full),
        "full verifier did not read all selected cases",
    )?;
    Ok(())
}

fn mutations(
    panel: &Path,
    summary: &Value,
    cases: &BTreeMap<String, (Value, Value, Value, Option<Value>)>,
) -> Result<(), String> {
    let listed = array(summary, "mutations")?;
    let names = ["target_x", "verdict", "guard_discriminant", "witness_x"];
    check(listed.len() == names.len(), "mutation set missing")?;
    let case_source = path_field(&cases["p367_b4_pos"].0, "selected_tsv_path")?;
    let control_source = panel.join("controls/planted.tsv");
    for (item, name) in listed.iter().zip(names) {
        check(
            item["name"] == name,
            format!("{name}: mutation order changed"),
        )?;
        let control_file = ["guard_discriminant", "witness_x"].contains(&name);
        let source = if control_file {
            &control_source
        } else {
            &case_source
        };
        let mutated = panel.join("mutations").join(format!("{name}.tsv"));
        check(
            item["source"].as_str() == source.to_str()
                && item["mutated_path"].as_str() == mutated.to_str()
                && mutated.is_file(),
            format!("{name}: mutation source/path changed"),
        )?;
        let source_text =
            fs::read_to_string(source).map_err(|e| format!("{}: {e}", source.display()))?;
        let changed_text =
            fs::read_to_string(&mutated).map_err(|e| format!("{}: {e}", mutated.display()))?;
        let original: Vec<Vec<_>> = source_text
            .lines()
            .map(|line| line.split('\t').collect())
            .collect();
        let edited: Vec<Vec<_>> = changed_text
            .lines()
            .map(|line| line.split('\t').collect())
            .collect();
        check(
            original.len() == edited.len(),
            format!("{name}: mutation shape changed"),
        )?;
        let mut differences = Vec::new();
        for (i, (a, b)) in original.iter().zip(&edited).enumerate() {
            check(
                a.len() == b.len(),
                format!("{name}: mutation field count changed"),
            )?;
            for (j, (old, new)) in a.iter().zip(b).enumerate() {
                if old != new {
                    differences.push((i, j, *old, *new));
                }
            }
        }
        check(
            differences.len() == 1,
            format!("{name}: mutation changed multiple fields"),
        )?;
        let (line, field, old, new) = differences[0];
        check(
            item["line"] == line
                && item["field"] == field
                && item["old"] == old
                && item["new"] == new,
            format!("{name}: mutation receipt differs"),
        )?;
        let verification = &item["verification"];
        let label = format!("mutation_{name}");
        check(
            verification["name"] == label
                && verification["case_paths"] == json!([mutated.to_string_lossy()]),
            format!("{name}: verifier receipt/path missing"),
        )?;
        let call = call_receipt(
            &panel.join("checks").join(&label),
            &verification["call"],
            Some(false),
        )?;
        let flag = if control_file {
            "--control-file"
        } else {
            "--partial"
        };
        check(
            call["command"] == json!([summary["verifier_binary"], flag, mutated.to_string_lossy()])
                && natural(&call["deadline_seconds"], "mutation deadline")?
                    == shared::VERIFIER_PARTIAL_LIMIT
                && call["returncode"].as_i64().is_some_and(|n| n != 0)
                && call["timed_out"] == false
                && call["error"].is_null()
                && verification["passed"] == false
                && item["rejected"] == true,
            format!("{name}: independent verifier did not reject mutation"),
        )?;
    }
    Ok(())
}

fn comparator(study: &Path, id: &str) -> Result<Value, String> {
    let parent = study
        .parent()
        .ok_or("study parent missing")?
        .join("m61_dickson_quartic_solver_20261203/evidence");
    let native = object(
        &parent.join("native_panel").join(format!("{id}.json")),
        Some("m61-dickson-quartic-producer/v1"),
    )?;
    let baseline = object(
        &parent.join("baseline_panel").join(format!("{id}.json")),
        Some("m61-dickson-quartic-2plus2/v1"),
    )?;
    let fixture = shared::fixture(id).ok_or("unknown fixture")?;
    for item in [&native, &baseline] {
        check(
            item["fixture_id"] == id
                && item["p"] == fixture.p
                && item["b"] == fixture.b
                && item["target"] == json!({"x":fixture.x,"y":fixture.y}),
            format!("{id}: parent comparator target changed"),
        )?;
    }
    let mut muls = 0;
    let mut tq = 0;
    let mut inversions = 0;
    for phase in ["setup", "table", "query", "replay"] {
        let value = natural(
            &baseline[phase]["field_muls"],
            &format!("{id}.{phase}.field_muls"),
        )?;
        muls += value;
        if ["table", "query"].contains(&phase) {
            tq += value;
        }
        inversions += natural(
            &baseline[phase]["field_inversions"],
            &format!("{id}.{phase}.inversions"),
        )?;
    }
    Ok(json!({
        "parent_expanded_input_terms":native["symbolic"]["input_terms"],
        "parent_expanded_symbolic_muls":native["symbolic"]["muls"],
        "parent_f4_row_reduction_muls_partial":native["f4"]["row_reduction_muls"],
        "baseline_2plus2_field_muls":muls,
        "baseline_2plus2_table_query_muls":tq,
        "baseline_2plus2_field_inversions":inversions,
        "baseline_2plus2_witnesses":baseline["distinct_witnesses"],
    }))
}

fn custody(panel: &Path, summary: &Value) -> Result<(), String> {
    let build_path = panel.join("custody/build_manifest.json");
    let pre_path = panel.join("custody/pre_call_manifest.json");
    let post_path = panel.join("custody/post_call_manifest.json");
    let qualifier_path = panel.join("qualifier/verifier");
    for (field, path) in [
        ("build_manifest_path", &build_path),
        ("pre_call_manifest_path", &pre_path),
        ("post_call_manifest_path", &post_path),
        ("qualifier_binary", &qualifier_path),
    ] {
        check(
            summary[field].as_str() == path.to_str(),
            format!("{field}: custody path changed"),
        )?;
    }
    let build = object(&build_path, Some("m61-dickson-y-build-manifest/v1"))?;
    let pre = object(&pre_path, Some("m61-dickson-y-pre-call-manifest/v1"))?;
    let post = object(&post_path, Some("m61-dickson-y-post-call-manifest/v1"))?;
    let build_hash = shared::sha256(&build_path)?;
    let pre_hash = shared::sha256(&pre_path)?;
    let qualifier_hash = shared::sha256(&qualifier_path)?;
    let template_path = path_field(summary, "verifier_template_binary")?;
    let producer_path = path_field(summary, "producer_binary")?;
    let producer_hash = shared::sha256(&producer_path)?;
    let template_hash = shared::sha256(&template_path)?;
    let summary_hash = shared::sha256(&panel.join("panel_summary.json"))?;
    for path in [&build_path, &pre_path, &post_path] {
        let mode = fs::metadata(path)
            .map_err(|e| format!("{}: {e}", path.display()))?
            .permissions()
            .mode()
            & 0o777;
        check(
            mode == 0o444,
            format!("{}: manifest mode changed", path.display()),
        )?;
    }
    let qualifier_mode = fs::metadata(&qualifier_path)
        .map_err(|e| format!("{}: {e}", qualifier_path.display()))?
        .permissions()
        .mode()
        & 0o777;
    check(qualifier_mode == 0o555, "copied qualifier mode changed")?;
    check(
        build["phase"] == "build" && pre["phase"] == "pre_call" && post["phase"] == "post_call",
        "custody phase changed",
    )?;
    for manifest in [&build, &pre, &post] {
        check(
            manifest["source_head"] == summary["source_head"]
                && manifest["recorded_utc"]
                    .as_str()
                    .is_some_and(|s| !s.is_empty()),
            "custody source head/time mismatch",
        )?;
    }
    check(
        summary["build_manifest_sha256"] == build_hash
            && summary["pre_call_manifest_sha256"] == pre_hash
            && summary["qualifier_binary_sha256"] == qualifier_hash
            && summary["verifier_binary"] == summary["qualifier_binary"]
            && summary["verifier_binary_sha256"] == qualifier_hash
            && summary["verifier_template_binary_sha256"] == template_hash
            && summary["producer_binary_sha256"] == producer_hash,
        "summary custody hash/identity mismatch",
    )?;
    check(
        build["protocol_sha256"] == summary["protocol_sha256"]
            && build["native_panel_source_sha256"] == summary["native_panel_source_sha256"]
            && build["producer_source_sha256"] == summary["producer_source_sha256"]
            && build["verifier_source_sha256"] == summary["verifier_source_sha256"]
            && build["producer_binary"] == summary["producer_binary"]
            && build["producer_binary_sha256"] == producer_hash
            && build["verifier_template_binary"] == summary["verifier_template_binary"]
            && build["verifier_template_binary_sha256"] == template_hash,
        "build manifest differs from frozen sources/binaries",
    )?;
    check(
        pre["build_manifest_path"].as_str() == build_path.to_str()
            && pre["build_manifest_sha256"] == build_hash
            && pre["qualifier_binary"].as_str() == qualifier_path.to_str()
            && pre["qualifier_binary_sha256"] == qualifier_hash
            && pre["qualifier_mode"] == "0555"
            && pre["producer_binary_sha256"] == producer_hash
            && pre["verifier_template_binary_sha256"] == template_hash,
        "pre-call qualifier/build manifest mismatch",
    )?;
    check(
        post["status"] == summary["status"]
            && post["summary_path"].as_str() == panel.join("panel_summary.json").to_str()
            && post["summary_sha256"] == summary_hash
            && post["build_manifest_sha256"] == build_hash
            && post["pre_call_manifest_sha256"] == pre_hash
            && post["producer_binary_sha256"] == producer_hash
            && post["verifier_template_binary_sha256"] == template_hash
            && post["qualifier_binary_sha256"] == qualifier_hash,
        "post-call manifest differs from panel/custody",
    )?;
    Ok(())
}

fn analyze(panel: &Path) -> Result<Value, String> {
    let study = shared::study_dir();
    let summary = object(
        &panel.join("panel_summary.json"),
        Some("m61-dickson-y-panel/v2"),
    )?;
    check(summary["complete"] == true, "panel did not finish")?;
    let order: Vec<_> = FIXTURES.iter().map(|f| f.id).collect();
    check(
        summary["manifest_order"] == strings(&order),
        "coordinate manifest/order changed",
    )?;
    let native_hash = shared::native_source_sha256(&study)?;
    check(
        summary["protocol_sha256"] == shared::sha256(&study.join("PROTOCOL.md"))?
            && summary["runner_sha256"] == native_hash
            && summary["native_panel_source_sha256"] == native_hash
            && summary["analyzer_sha256"]
                == shared::sha256(&study.join("native_panel/src/analyzer.rs"))?
            && summary["runner_language"] == "rust"
            && summary["native_panel_source_hash_format"] ==
                "SHA256(src/main.rs || NUL || src/runner.rs || NUL || src/shared.rs || NUL || src/analyzer.rs || NUL || Cargo.toml || NUL || Cargo.lock || NUL)"
            && summary["producer_source_sha256"] == shared::producer_source_sha256(&study)?
            && summary["verifier_source_sha256"]
                == shared::sha256(&study.join("verifier/verify.rs"))?,
        "frozen protocol/native source/runner/analyzer hash mismatch",
    )?;
    check(summary["producer_source_hash_format"] ==
        "SHA256(src/main.rs || NUL || Cargo.toml || NUL || Cargo.lock); only src/main.rs allowed",
        "producer source hash convention changed")?;
    custody(panel, &summary)?;
    controls(panel, &summary)?;
    let verifies = checks(panel, &summary)?;
    let listed = array(&summary, "cases")?;
    check(listed.len() == FIXTURES.len(), "panel cases missing")?;
    let binary = string(&summary, "producer_binary")?;
    let producer_hash = string(&summary, "producer_source_sha256")?;
    let mut cases = BTreeMap::new();
    for (item, fixture) in listed.iter().zip(FIXTURES) {
        check(
            item["fixture_id"] == fixture.id,
            format!("{}: cases reordered", fixture.id),
        )?;
        let (row, call, producer) = case(panel, item, binary, producer_hash)?;
        cases.insert(fixture.id.to_owned(), (item.clone(), row, call, producer));
    }
    gate_checks(&summary, &cases, &verifies)?;
    verifier_inputs(panel, &summary, &cases, &verifies)?;
    mutations(panel, &summary, &cases)?;
    let censored = FIXTURES
        .iter()
        .filter(|f| cases[f.id].1["complete"] == false)
        .count();
    let external = FIXTURES
        .iter()
        .filter(|f| cases[f.id].0["external_status"] == "external_censor")
        .count();
    check(
        summary["censored_cases"] == censored && summary["external_censors"] == external,
        "censor totals differ from case records",
    )?;
    let status = if censored > 0 {
        "verified_with_censors"
    } else {
        "verified_complete"
    };
    check(
        summary["status"] == status,
        "panel status disagrees with replay/censors",
    )?;
    let mut rows = Vec::new();
    for fixture in FIXTURES {
        let (item, row, call, producer) = &cases[fixture.id];
        let p = producer.as_ref().unwrap_or(&Value::Null);
        let reason = if item["censor"]["reason"].is_string() {
            item["censor"]["reason"].clone()
        } else {
            p["censor_reason"].clone()
        };
        rows.push(json!({
            "id":fixture.id,"p":fixture.p,"B":fixture.b,
            "y_verdict":row["verdict"],"y_complete":row["complete"],
            "y_candidate_count":row["candidate_count"],"y_censor_reason":reason,
            "y_external_wall_ns":call["wall_ns"],
            "y_external_user_cpu_ns":call["user_cpu_ns"],
            "y_external_system_cpu_ns":call["system_cpu_ns"],
            "y_external_peak_rss_kib":call["peak_rss_kib"],
            "y_construction":p["construction"],"y_f4_partial":p["f4"],
            "y_given_triple":p["given_triple"],"y_setup":p["setup"],
            "parent":comparator(&study, fixture.id)?,
        }));
    }
    Ok(json!({
        "schema":"m61-dickson-y-receipt-analysis/v2",
        "source_head":summary["source_head"],
        "status":status,"censored_cases":censored,"external_censors":external,
        "cost_limit":"Y F4 counters are partial row-reduction equivalents. Complete F4 preprocessing, root extraction, candidate filtering, setup/rank/descent and matched rho are not derived here.",
        "cases":rows,
    }))
}

fn flatten(value: &Value, prefix: &str, output: &mut Map<String, Value>) {
    if let Some(map) = value.as_object() {
        for (key, child) in map {
            let label = if prefix.is_empty() {
                key.clone()
            } else {
                format!("{prefix}_{key}")
            };
            flatten(child, &label, output);
        }
    } else {
        output.insert(prefix.into(), value.clone());
    }
}

pub fn run_cli(args: &[String]) -> Result<(), String> {
    if args.is_empty() || args.len() > 3 || (args.len() == 3 && args[1] != "--format") {
        return fail("usage: analyze PANEL [--format json|tsv]");
    }
    let format = if args.len() == 3 {
        args[2].as_str()
    } else {
        "json"
    };
    check(
        ["json", "tsv"].contains(&format),
        "analyze format must be json or tsv",
    )?;
    let panel = fs::canonicalize(&args[0]).map_err(|e| format!("{}: {e}", args[0]))?;
    let result = analyze(&panel)?;
    if format == "json" {
        println!(
            "{}",
            serde_json::to_string(&result).map_err(|e| e.to_string())?
        );
    } else {
        let mut rows = Vec::new();
        let mut fields = Vec::<String>::new();
        for row in array(&result, "cases")? {
            let mut flat = Map::new();
            flatten(row, "", &mut flat);
            for key in flat.keys() {
                if !fields.contains(key) {
                    fields.push(key.clone());
                }
            }
            rows.push(flat);
        }
        println!("{}", fields.join("\t"));
        for row in rows {
            let cells: Vec<_> = fields
                .iter()
                .map(|field| match row.get(field).unwrap_or(&Value::Null) {
                    Value::Null => String::new(),
                    Value::String(s) => s.clone(),
                    other => other.to_string(),
                })
                .collect();
            println!("{}", cells.join("\t"));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn external_receipt_rejects_changed_raw_bytes() {
        let dir = std::env::temp_dir().join(format!("m61-y-analyzer-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let prefix = dir.join("probe");
        fs::write(shared::suffix(&prefix, "stdout"), b"original").unwrap();
        fs::write(shared::suffix(&prefix, "stderr"), b"").unwrap();
        let receipt = json!({
            "schema":"m61-dickson-y-external-call/v1",
            "command":["/bin/true"],"deadline_seconds":2,
            "rlimit_as_bytes":shared::AS_LIMIT,
            "thread_env":{"RAYON_NUM_THREADS":"1","OMP_NUM_THREADS":"1"},
            "wall_ns":10,"user_cpu_ns":0,"system_cpu_ns":0,"peak_rss_kib":1,
            "timed_out":false,"returncode":0,"error":null,
            "stdout_sha256":shared::sha256(&shared::suffix(&prefix, "stdout")).unwrap(),
            "stderr_sha256":shared::sha256(&shared::suffix(&prefix, "stderr")).unwrap(),
        });
        shared::atomic_json(&shared::suffix(&prefix, "call.json"), &receipt).unwrap();
        assert!(call_receipt(&prefix, &receipt, Some(true)).is_ok());
        fs::write(shared::suffix(&prefix, "stdout"), b"changed").unwrap();
        assert!(call_receipt(&prefix, &receipt, Some(true)).is_err());
        fs::remove_dir_all(dir).unwrap();
    }
}
