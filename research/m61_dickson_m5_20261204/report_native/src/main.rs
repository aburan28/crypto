//! Native, read-only analysis of the frozen m5 control and coordinate panels.
//! No arithmetic result is inferred from a solver flag without its native
//! independent qualifier receipt; F4 field work remains explicitly partial.

use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::fs::{self, File, OpenOptions};
use std::io::{Read, Write};
use std::path::{Component, Path, PathBuf};

const AS_LIMIT: u64 = 2 * 1024 * 1024 * 1024;

#[derive(Clone, Copy)]
struct Case {
    id: &'static str,
    p: u64,
    b: u64,
    r: u64,
    s: u64,
    expected: &'static str,
    columns: u64,
    tuples: u64,
    triples: u64,
    pairs: u64,
}

const CASES: [Case; 8] = [
    Case { id: "p8191_b8_pos", p: 8191, b: 8, r: 7706, s: 1806,
        expected: "relation", columns: 5, tuples: 32, triples: 80, pairs: 40 },
    Case { id: "p8191_b8_miss", p: 8191, b: 8, r: 0, s: 2791,
        expected: "miss", columns: 5, tuples: 32, triples: 80, pairs: 40 },
    Case { id: "p8191_b16_pos", p: 8191, b: 16, r: 1283, s: 3333,
        expected: "relation", columns: 9, tuples: 4032, triples: 672, pairs: 144 },
    Case { id: "p8191_b16_miss", p: 8191, b: 16, r: 1, s: 1857,
        expected: "miss", columns: 9, tuples: 4032, triples: 672, pairs: 144 },
    Case { id: "p131071_b16_pos", p: 131071, b: 16, r: 79498, s: 55590,
        expected: "relation", columns: 8, tuples: 1792, triples: 448, pairs: 112 },
    Case { id: "p131071_b16_miss", p: 131071, b: 16, r: 0, s: 81538,
        expected: "miss", columns: 8, tuples: 1792, triples: 448, pairs: 112 },
    Case { id: "p131071_b32_pos", p: 131071, b: 32, r: 48707, s: 113968,
        expected: "relation", columns: 11, tuples: 14784, triples: 1320, pairs: 220 },
    Case { id: "p131071_b32_miss", p: 131071, b: 32, r: 0, s: 81538,
        expected: "miss", columns: 11, tuples: 14784, triples: 1320, pairs: 220 },
];

type R<T> = Result<T, String>;

fn hash(path: &Path) -> R<String> {
    let mut file = File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut digest = Sha256::new();
    let mut buf = [0_u8; 65536];
    loop {
        let n = file.read(&mut buf).map_err(|e| e.to_string())?;
        if n == 0 { break; }
        digest.update(&buf[..n]);
    }
    Ok(format!("{:x}", digest.finalize()))
}

fn read_json(path: &Path) -> R<Value> {
    let bytes = fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    serde_json::from_slice(&bytes).map_err(|e| format!("{}: {e}", path.display()))
}

fn value_str<'a>(v: &'a Value, key: &str) -> R<&'a str> {
    v.get(key).and_then(Value::as_str).ok_or_else(|| format!("missing string {key}"))
}
fn value_u64(v: &Value, key: &str) -> R<u64> {
    v.get(key).and_then(Value::as_u64).ok_or_else(|| format!("missing u64 {key}"))
}
fn value_bool(v: &Value, key: &str) -> R<bool> {
    v.get(key).and_then(Value::as_bool).ok_or_else(|| format!("missing bool {key}"))
}
fn as_u128(v: &Value) -> R<u128> {
    if let Some(s) = v.as_str() { return s.parse().map_err(|e| format!("invalid count {s}: {e}")); }
    v.as_u64().map(u128::from).ok_or_else(|| "invalid count".to_owned())
}
fn get_u128(v: &Value, path: &[&str]) -> R<u128> {
    let mut current = v;
    for key in path { current = current.get(key).ok_or_else(|| format!("missing {}", path.join(".")))?; }
    as_u128(current)
}
fn maybe_u128(v: &Value, path: &[&str]) -> R<u128> {
    let mut current = v;
    for key in path {
        let Some(next) = current.get(key) else { return Ok(0); };
        if next.is_null() { return Ok(0); }
        current = next;
    }
    as_u128(current)
}
fn require(condition: bool, what: impl AsRef<str>) -> R<()> {
    if condition { Ok(()) } else { Err(what.as_ref().to_owned()) }
}
fn public_id(case: Case) -> String {
    let material = format!("m5-input/v1|{}|{}|{}|{}", case.p, case.b, case.r, case.s);
    let digest = format!("{:x}", Sha256::digest(material.as_bytes()));
    format!("q{}", &digest[..16])
}
fn safe_relative(root: &Path, name: &str) -> R<PathBuf> {
    let path = Path::new(name);
    require(path.components().all(|c| matches!(c, Component::Normal(_))),
        format!("unsafe relative path: {name}"))?;
    Ok(root.join(path))
}
fn checked_hash(path: &Path, expected: &str) -> R<()> {
    require(hash(path)? == expected, format!("raw hash mismatch: {}", path.display()))
}
fn verify_raw_manifest(root: &Path, manifest: &Value) -> R<usize> {
    let files = manifest["raw_file_hashes"].as_object()
        .ok_or("post-call raw hash manifest missing")?;
    require(!files.is_empty(), "empty post-call raw hash manifest")?;
    for (name, entry) in files {
        let path = safe_relative(root, name)?;
        checked_hash(&path, value_str(entry,"sha256")?)?;
        require(fs::metadata(&path).map_err(|e| e.to_string())?.len()
            == value_u64(entry,"bytes")?,
            format!("raw byte count mismatch: {name}"))?;
    }
    Ok(files.len())
}
fn checked_call(call: &Value, output_prefix: &Path, cap: u64, must_succeed: bool) -> R<()> {
    require(value_u64(call, "rlimit_as_bytes")? == AS_LIMIT, "child address cap mismatch")?;
    require(value_u64(call, "deadline_seconds")? == cap, "child deadline mismatch")?;
    let out = output_prefix.with_extension("stdout");
    let err = output_prefix.with_extension("stderr");
    checked_hash(&out, value_str(call, "stdout_sha256")?)?;
    checked_hash(&err, value_str(call, "stderr_sha256")?)?;
    if must_succeed {
        require(call["returncode"] == 0 && call["timed_out"] == false
            && call["error"].is_null(), "successful process receipt mismatch")?;
    }
    Ok(())
}

fn parse_control_tsv(path: &Path, case: Case) -> R<Value> {
    let text = fs::read_to_string(path).map_err(|e| e.to_string())?;
    let lines: Vec<&str> = text.lines().collect();
    require(lines.len() == 2, format!("{} not two TSV lines", path.display()))?;
    let head: Vec<&str> = lines[0].split('\t').collect();
    let row: Vec<&str> = lines[1].split('\t').collect();
    require(head.len() == 38 && row.len() == 38, "control TSV field count")?;
    let field = |name: &str| -> R<&str> {
        let i = head.iter().position(|x| *x == name).ok_or_else(|| format!("missing TSV {name}"))?;
        Ok(row[i])
    };
    let num = |name: &str| -> R<u64> {
        field(name)?.parse().map_err(|e| format!("bad TSV {name}: {e}"))
    };
    require(field("schema")? == "m5-section/v1" && field("id")? == case.id,
        "control TSV schema/id mismatch")?;
    require(num("p")? == case.p && num("B")? == case.b
        && num("r")? == case.r && num("s")? == case.s,
        "control TSV coordinate mismatch")?;
    require(num("L")? == case.columns && num("tuples_checked")? == case.tuples,
        "control TSV census mismatch")?;
    let positive = case.expected == "relation";
    require(field("verdict")? == if positive { "planted" } else { "absent" }
        && num("truth_count")? == if positive { 1 } else { 0 },
        "control TSV truth mismatch")?;
    Ok(json!({
        "id":case.id,"p":case.p,"B":case.b,"target":[case.r,case.s],
        "truth_count":num("truth_count")?,"tuples_checked":case.tuples,
        "root_setup_fmul":num("root_mul")?,"truth_validation_fmul":num("truth_mul")?,
        "given_section_fmul":num("section_mul")?,"given_quintic_fmul":num("quotient_mul")?,
        "truth_group_calls":num("truth_group_calls")?
    }))
}

fn analyze_controls(root: &Path) -> R<Value> {
    let panel_path = root.join("panel_summary.json");
    let panel = read_json(&panel_path)?;
    let pre_path = root.join("pre_call_manifest.json");
    let pre = read_json(&pre_path)?;
    let _build = read_json(&root.join("build_manifest.json"))?;
    let post = read_json(&root.join("post_call_manifest.json"))?;
    require(value_str(&panel, "schema")? == "m5-section-control-panel/v1"
        && value_str(&panel, "runner_lang")? == "rust"
        && value_str(&panel, "status")? == "verified", "native controls not verified")?;
    require(value_str(&panel, "source_head")? == value_str(&pre, "source_head")?,
        "control source head mismatch")?;
    checked_hash(&pre_path, value_str(&panel, "pre_call_manifest_sha256")?)?;
    checked_hash(&root.join("post_call_manifest.json"),
        value_str(&panel,"post_call_manifest_sha256")?)?;
    require(value_str(&post,"schema")? == "m5-section-native-post-call/v1"
        && value_str(&post,"status")? == "verified"
        && value_str(&post,"source_head")? == value_str(&panel,"source_head")?,
        "control post-call status/source mismatch")?;
    checked_hash(&root.join("build_manifest.json"),
        value_str(&post,"build_manifest_sha256")?)?;
    checked_hash(&pre_path,value_str(&post,"pre_call_manifest_sha256")?)?;
    let raw_files = verify_raw_manifest(root,&post)?;
    let rows = panel["cases"].as_array().ok_or("control case array missing")?;
    require(rows.len() == 10, "control case count mismatch")?;
    let checks = root.join("checks");
    for (i, name) in ["producer_controls", "verifier_controls"].iter().enumerate() {
        require(value_str(&rows[i], "id")? == *name && value_bool(&rows[i], "complete")?,
            "control self-check incomplete")?;
        checked_call(&rows[i]["call"], &checks.join(name), 600, true)?;
    }
    let mut controls = Vec::new();
    for (i, case) in CASES.iter().copied().enumerate() {
        let row = &rows[i+2];
        require(value_str(row, "id")? == case.id && value_bool(row, "complete")?
            && value_bool(row, "verifier_complete")?,
            "control cell not independently verified")?;
        let deadline = if case.b == 32 { 180 } else { 120 };
        checked_call(&row["producer_call"], &root.join(case.id), deadline, true)?;
        checked_call(&row["verifier_call"], &checks.join(format!("verify_{}", case.id)), 600, true)?;
        let tsv = root.join(format!("{}.tsv", case.id));
        checked_hash(&tsv, value_str(row, "tsv_sha256")?)?;
        controls.push(parse_control_tsv(&tsv, case)?);
    }
    let mutations = panel["mutations"].as_array().ok_or("control mutations missing")?;
    require(mutations.len() == 5, "control mutation count mismatch")?;
    for (i, name) in ["target_x", "verdict", "section_b", "quintic_q0", "witness_x"]
        .iter().enumerate() {
        let row = &mutations[i];
        require(value_str(row, "name")? == *name && value_bool(row, "rejected")?,
            "control mutation not rejected")?;
        checked_call(&row["call"], &checks.join(format!("mutation_{name}")), 600, false)?;
        require(row["call"]["returncode"] == 1 && row["call"]["timed_out"] == false,
            "control mutation exit mismatch")?;
        let stderr = fs::read_to_string(checks.join(format!("mutation_{name}.stderr")))
            .map_err(|e| e.to_string())?;
        require(stderr.contains(value_str(row, "expected_reason")?),
            "control mutation substantive reason mismatch")?;
        checked_hash(&root.join(format!("mutation_{name}.tsv")),
            value_str(row, "tsv_sha256")?)?;
    }
    Ok(json!({
        "status":"verified","source_head":value_str(&panel,"source_head")?,
        "panel_sha256":hash(&panel_path)?,"pre_call_sha256":hash(&pre_path)?,
        "build_manifest_sha256":hash(&root.join("build_manifest.json"))?,
        "post_call_sha256":hash(&root.join("post_call_manifest.json"))?,
        "runner_lang":"rust","cases":controls,"mutations_rejected":5,
        "raw_files_verified":raw_files,
        "cost_scope":"Supplied-section and exhaustive toy truth controls only; not coordinate search."
    }))
}

fn one_json_line(path: &Path) -> R<Value> {
    let text = fs::read_to_string(path).map_err(|e| e.to_string())?;
    require(text.lines().filter(|x| !x.trim().is_empty()).count() == 1,
        format!("expected one JSON line: {}", path.display()))?;
    serde_json::from_str(text.trim()).map_err(|e| format!("{}: {e}", path.display()))
}

fn analyze_paired(root: &Path) -> R<Value> {
    let post_path = root.join("post_call_manifest.json");
    let pre_path = root.join("pre_call_manifest.json");
    let post = read_json(&post_path)?;
    let pre = read_json(&pre_path)?;
    let build = read_json(&root.join("build_manifest.json"))?;
    require(value_str(&post, "schema")? == "m5-search-paired-panel/v1",
        "paired post-call schema mismatch")?;
    require(value_str(&pre, "schema")? == "m5-search-pre-call/v1",
        "paired pre-call schema mismatch")?;
    require(value_str(&post, "source_head")? == value_str(&pre, "source_head")?
        && value_str(&post, "candidate_sha256")? == value_str(&pre, "candidate_sha256")?
        && value_str(&post, "baseline_sha256")? == value_str(&pre, "baseline_sha256")?,
        "paired source/binary provenance mismatch")?;
    require(value_str(&build,"schema")? == "m5-search-build/v1"
        && value_str(&build,"source_head")? == value_str(&post,"source_head")?
        && value_str(&build,"candidate_sha256")? == value_str(&post,"candidate_sha256")?
        && value_str(&build,"baseline_sha256")? == value_str(&post,"baseline_sha256")?,
        "paired build provenance mismatch")?;
    checked_hash(&root.join("build_manifest.json"),
        value_str(&post,"build_manifest_sha256")?)?;
    checked_hash(&pre_path,value_str(&post,"pre_call_manifest_sha256")?)?;
    require(value_bool(&post["post_call_custody"],"all_unchanged")?,
        "paired post-call source/binary custody changed")?;
    let raw_files = verify_raw_manifest(root,&post)?;
    require(value_u64(&post, "rlimit_as_bytes")? == AS_LIMIT,
        "paired address-space cap mismatch")?;
    checked_call(&post["qualifier_self_check_call"],
        &root.join("qualifier/self_check/process"),30,true)?;
    let rows = post["cases"].as_array().ok_or("paired cases missing")?;
    require(rows.len() == 8, "paired case count mismatch")?;
    let pre_rows = pre["cases"].as_array().ok_or("paired pre-call cases missing")?;
    require(pre_rows.len() == 8,"paired pre-call count mismatch")?;
    let mut output = Vec::new();
    let mut complete = 0;
    let mut censored = 0;
    for (i, case) in CASES.iter().copied().enumerate() {
        let row = &rows[i];
        let id = public_id(case);
        let pre_row = &pre_rows[i];
        require(value_str(pre_row,"public_input_id")? == id
            && value_u64(pre_row,"p")? == case.p
            && value_u64(pre_row,"B")? == case.b
            && pre_row["target"] == json!([case.r,case.s])
            && pre_row.get("expected_truth").is_none()
            && pre_row.get("fixture_id").is_none(),
            "paired pre-call public-input neutrality mismatch")?;
        require(value_str(row, "fixture_id")? == case.id
            && value_str(row, "public_input_id")? == id
            && value_u64(row, "p")? == case.p && value_u64(row, "B")? == case.b
            && row["target"] == json!([case.r, case.s])
            && value_str(row,"expected_truth")? == case.expected,
            "paired frozen identity mismatch")?;
        let deadline = if case.b == 32 { 180 } else { 120 };
        require(value_u64(row,"wall_cap_seconds")? == deadline,
            "paired wall cap mismatch")?;
        let base_prefix = root.join("baseline").join(&id).join("process");
        let cand_prefix = root.join("candidate").join(&id).join("process");
        let qualifier_prefix = root.join("qualifier").join(&id).join("process");
        checked_call(&row["baseline_call"], &base_prefix, deadline, true)?;
        checked_call(&row["candidate_call"], &cand_prefix, deadline, false)?;
        checked_call(&row["qualifier_call"], &qualifier_prefix, 30, true)?;
        require(value_bool(row, "baseline_verified")?, "paired baseline not qualified")?;
        checked_hash(&base_prefix.with_extension("stdout"),
            value_str(row, "baseline_stdout_sha256")?)?;
        let qualifier_path = safe_relative(root,value_str(row,"qualifier_receipt_path")?)?;
        checked_hash(&qualifier_path,value_str(row,"qualifier_receipt_sha256")?)?;
        let qualification = read_json(&qualifier_path)?;
        require(value_str(&qualification,"schema")? == "m5-search-native-qualification/v1"
            && value_str(&qualification,"fixture_id")? == case.id
            && value_str(&qualification,"public_input_id")? == id
            && value_bool(&qualification,"baseline_verified")?
            && qualification["candidate_state"] == row["candidate_state"]
            && qualification["candidate_reason"] == row["candidate_reason"]
            && value_str(&qualification,"baseline_stdout_sha256")?
                == value_str(row,"baseline_stdout_sha256")?,
            "paired immutable qualifier receipt mismatch")?;
        let baseline = one_json_line(&base_prefix.with_extension("stdout"))?;
        require(value_str(&baseline, "schema")? == "m5-2plus3/v1"
            && value_u64(&baseline, "p")? == case.p
            && value_u64(&baseline, "B")? == case.b
            && baseline["target"] == json!([case.r,case.s])
            && value_u64(&baseline, "L")? == case.columns
            && value_u64(&baseline, "triple_entries")? == case.triples
            && value_u64(&baseline, "pair_probes_full")? == case.pairs,
            "paired baseline content mismatch")?;
        require(value_str(&baseline, "verdict")? == if case.expected == "relation" {
            "solutions" } else { "miss" }, "baseline verdict mismatch")?;
        let baseline_query_fmul = if case.expected == "relation" {
            get_u128(&baseline, &["query_first_ops","muls"])?
        } else { get_u128(&baseline, &["query_full_ops","muls"])? };
        let state = value_str(row, "candidate_state")?;
        require(state == "complete" || state == "censored", "candidate state invalid")?;
        let mut candidate_status = "unavailable".to_owned();
        let mut candidate_row_fmul = 0;
        let mut candidate_symbolic_fmul = 0;
        let mut candidate_input_terms = None;
        let mut candidate_receipt_parse_error: Option<String> = None;
        if let Some(rel) = row["candidate_receipt_path"].as_str() {
            let path = safe_relative(root, rel)?;
            checked_hash(&path, value_str(row,"candidate_receipt_sha256")?)?;
            require(value_str(&qualification,"candidate_receipt_sha256")?
                == value_str(row,"candidate_receipt_sha256")?,
                "paired qualifier candidate hash mismatch")?;
            let extracted = (|| -> R<(String,u128,u128,Option<u64>)> {
                let receipt = read_json(&path)?;
                require(value_str(&receipt,"schema")? == "m5-coordinate-solver/v1"
                    && value_str(&receipt,"id")? == id
                    && value_u64(&receipt,"p")? == case.p
                    && value_u64(&receipt,"B")? == case.b
                    && receipt["target"] == json!([case.r,case.s]),
                    "candidate receipt public input mismatch")?;
                let status = value_str(&receipt,"status")?.to_owned();
                if state == "complete" {
                    require(value_bool(&receipt,"complete")? && status == case.expected,
                        "complete candidate verdict differs from frozen truth")?;
                }
                Ok((status,
                    maybe_u128(&receipt,&["f4_preflight","row_reduction_muls_partial"])?
                        + maybe_u128(&receipt,&["solve","row_reduction_muls_partial"])?,
                    maybe_u128(&receipt,&["symbolic_prefix","muls"])?,
                    receipt["construction"]["input_terms"].as_u64()))
            })();
            match extracted {
                Ok((status,row_count,symbolic,input_terms)) => {
                    candidate_status = status;
                    candidate_row_fmul = row_count;
                    candidate_symbolic_fmul = symbolic;
                    candidate_input_terms = input_terms;
                }
                Err(error) if state == "censored" => {
                    candidate_status = "unparseable_censored_receipt".into();
                    candidate_receipt_parse_error = Some(error);
                }
                Err(error) => return Err(error),
            }
        } else { require(state == "censored", "complete candidate missing receipt")?; }
        if state == "complete" { complete += 1; } else { censored += 1; }
        output.push(json!({
            "id":case.id,"public_input_id":id,"p":case.p,"B":case.b,
            "expected_truth":case.expected,"candidate_state":state,
            "candidate_status":candidate_status,"candidate_reason":row["candidate_reason"],
            "candidate_receipt_parse_error":candidate_receipt_parse_error,
            "candidate_input_terms":candidate_input_terms,
            "candidate_f4_row_fmul_partial":candidate_row_fmul.to_string(),
            "candidate_symbolic_fmul_counted":candidate_symbolic_fmul.to_string(),
            "baseline_query_fmul_complete":baseline_query_fmul.to_string(),
            "baseline_root_fmul_complete":get_u128(&baseline,&["root_setup_ops","muls"])?.to_string(),
            "baseline_triple_setup_fmul_complete":get_u128(&baseline,&["triple_setup_ops","muls"])?.to_string(),
            "baseline_pair_probes_first":value_u64(&baseline,"pair_probes_first")?,
            "baseline_pair_probes_full":case.pairs,
            "baseline_query_group_calls":if case.expected == "relation" {
                get_u128(&baseline,&["query_first_ops","group_calls"])?
            } else { get_u128(&baseline,&["query_full_ops","group_calls"])? }.to_string(),
            "candidate_wall_ns":row["candidate_call"]["wall_ns"],
            "baseline_wall_ns":row["baseline_call"]["wall_ns"]
        }));
    }
    require(value_u64(&post,"complete_coordinate_cases")? == complete
        && value_u64(&post,"censored_coordinate_cases")? == censored,
        "paired completion totals mismatch")?;
    require(value_u64(&post,"candidate_replay_rejections")? == 0,
        "independent candidate replay rejected")?;
    require(["verified", "verified_with_censors"].contains(&value_str(&post,"status")?),
        "paired panel status invalid")?;
    Ok(json!({
        "status":value_str(&post,"status")?,"source_head":value_str(&post,"source_head")?,
        "pre_call_sha256":hash(&pre_path)?,"post_call_sha256":hash(&post_path)?,
        "build_manifest_sha256":hash(&root.join("build_manifest.json"))?,
        "candidate_sha256":value_str(&post,"candidate_sha256")?,
        "baseline_sha256":value_str(&post,"baseline_sha256")?,
        "complete_coordinate_cases":complete,"censored_coordinate_cases":censored,
        "raw_files_verified":raw_files,
        "cases":output,
        "cost_scope":"F4 row-reduction counts are a subset, not complete candidate field work; no matched ratio or O(B) result follows."
    }))
}

fn svg_panel(rows: &[Value], field: &str, title: &str, caption: &str,
             x0: f64, color: &str, censored_gray: bool) -> R<String> {
    let mut values = Vec::new();
    for row in rows {
        values.push(get_u128(row, &[field])? as f64);
    }
    let max = values.iter().copied().fold(1_f64, f64::max);
    let scale = (max + 1.0).log10().max(1.0);
    let mut s = String::new();
    s.push_str(&format!("<text x='{x0:.0}' y='104' class='panel'>{title}</text>\n"));
    s.push_str(&format!("<text x='{x0:.0}' y='128' class='sub'>{caption}</text>\n"));
    let left = x0 + 58.0;
    let top = 170.0;
    let bottom = 520.0;
    s.push_str(&format!("<line x1='{left}' x2='{}' y1='{bottom}' y2='{bottom}' class='axis'/>\n",
        left + 8.0*67.0));
    s.push_str(&format!("<line x1='{left}' x2='{left}' y1='{top}' y2='{bottom}' class='axis'/>\n"));
    for j in 0..=4 {
        let y = bottom - j as f64 * (bottom-top) / 4.0;
        let threshold = 10_f64.powf(j as f64 * scale / 4.0) - 1.0;
        s.push_str(&format!("<line x1='{left}' x2='{}' y1='{y:.1}' y2='{y:.1}' class='grid'/>\n",
            left + 8.0*67.0));
        s.push_str(&format!("<text x='{}' y='{:.1}' class='tick' text-anchor='end'>{:.0e}</text>\n",
            left - 7.0, y + 4.0, threshold.max(0.0)));
    }
    for (i, row) in rows.iter().enumerate() {
        let value = values[i];
        let height = if value == 0.0 { 0.0 } else {
            ((value+1.0).log10()/scale*(bottom-top)).max(2.0)
        };
        let x = left + i as f64 * 67.0 + 12.0;
        let y = bottom - height;
        let is_censored = censored_gray && row["candidate_state"] == "censored";
        let fill = if is_censored { "#94a3b8" } else { color };
        if height > 0.0 {
            s.push_str(&format!("<rect x='{x:.1}' y='{y:.1}' width='39' height='{height:.1}' fill='{fill}'/>\n"));
        } else {
            s.push_str(&format!("<text x='{:.1}' y='500' class='zero'>0</text>\n", x+14.0));
        }
        let p = value_u64(row,"p")?;
        let b = value_u64(row,"B")?;
        let sign = if value_str(row,"expected_truth")? == "relation" { "+" } else { "−" };
        s.push_str(&format!("<text x='{:.1}' y='540' class='case' text-anchor='middle'>{p}</text>\n",
            x + 19.5));
        s.push_str(&format!("<text x='{:.1}' y='558' class='case' text-anchor='middle'>B{b} {sign}</text>\n",
            x + 19.5));
        if is_censored {
            s.push_str(&format!("<text x='{:.1}' y='578' class='censor' text-anchor='middle'>censored</text>\n",
                x+19.5));
        }
    }
    Ok(s)
}

fn render_svg(paired: &Value) -> R<String> {
    let rows = paired["cases"].as_array().ok_or("paired analysis cases missing")?;
    let mut out = String::from("<?xml version='1.0' encoding='UTF-8'?>\n");
    out.push_str("<svg xmlns='http://www.w3.org/2000/svg' width='1450' height='690' viewBox='0 0 1450 690'>\n");
    out.push_str("<style>text{font-family:DejaVu Sans,Arial,sans-serif;fill:#172435}.title{font-size:29px;font-weight:bold}.panel{font-size:18px;font-weight:bold}.sub{font-size:13px}.axis{stroke:#344054;stroke-width:1.5}.grid{stroke:#d4d9e0;stroke-width:1}.tick{font-size:11px}.case{font-size:11px}.censor{font-size:10px;fill:#6b7280}.zero{font-size:12px;fill:#6b7280}.note{font-size:13px}</style>\n");
    out.push_str("<rect width='1450' height='690' fill='white'/>\n");
    out.push_str("<text x='58' y='54' class='title'>Five-column coordinate search: counted work only</text>\n");
    out.push_str(&svg_panel(rows,"candidate_f4_row_fmul_partial",
        "F4 candidate: row reduction subset", "Fp multiplication equivalents; missing F4 work is unpriced",
        54.0,"#c2413a",true)?);
    out.push_str(&svg_panel(rows,"baseline_query_fmul_complete",
        "Exact 2+3 comparator: query", "Full counted Fp multiplications; triple setup is separate",
        755.0,"#277da1",false)?);
    out.push_str("<text x='58' y='621' class='note'>+ planted relation, − exact absent truth. Gray candidate bars are incomplete or capped prefixes.</text>\n");
    out.push_str("<text x='58' y='646' class='note'>The panels show different cost scopes. No F4/2+3 ratio, asymptotic slope or ECDLP speed claim is inferred.</text>\n");
    out.push_str("</svg>\n");
    Ok(out)
}

fn write_new(path: &Path, bytes: &[u8]) -> R<()> {
    let mut file = OpenOptions::new().write(true).create_new(true).open(path)
        .map_err(|e| format!("{}: {e}", path.display()))?;
    file.write_all(bytes).map_err(|e| e.to_string())
}
fn output_dir(path: &Path) -> R<PathBuf> {
    require(!path.exists(), "analysis output directory already exists")?;
    let parent = path.parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or(Path::new("."));
    let parent = fs::canonicalize(parent).map_err(|e| e.to_string())?;
    let leaf = path.file_name().ok_or("analysis output needs leaf name")?;
    let created = parent.join(leaf);
    fs::create_dir(&created).map_err(|e| e.to_string())?;
    Ok(created)
}

fn run(args: &[String]) -> R<()> {
    if args.len() == 3 && args[1] == "--check-controls" {
        let controls = analyze_controls(Path::new(&args[2]))?;
        println!("native controls: {} cells, {} mutations", controls["cases"].as_array().map_or(0,Vec::len),
            controls["mutations_rejected"]);
        return Ok(());
    }
    if args.len() != 4 {
        return Err("usage: m5-native-report CONTROL_DIR PAIRED_DIR NEW_OUTPUT_DIR; or --check-controls CONTROL_DIR".into());
    }
    let controls = analyze_controls(Path::new(&args[1]))?;
    let paired = analyze_paired(Path::new(&args[2]))?;
    let out = output_dir(Path::new(&args[3]))?;
    let program = std::env::current_exe().map_err(|e| e.to_string())?;
    let source = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let analysis = json!({
        "schema":"m5-native-analysis/v1",
        "analyzer_binary_sha256":hash(&program)?,
        "analyzer_source_sha256":hash(&source.join("src/main.rs"))?,
        "controls":controls,"paired":paired,
        "decision":"The tested F4 candidate has exact toy outcomes only where complete; incomplete cells remain censored. Complete F4 field work is unavailable, so the O(B) query, rank, descent, and matched-rho gates are not cleared."
    });
    let mut data = serde_json::to_vec_pretty(&analysis).map_err(|e| e.to_string())?;
    data.push(b'\n');
    let svg = render_svg(&analysis["paired"])?;
    write_new(&out.join("analysis.json"), &data)?;
    write_new(&out.join("costs.svg"), svg.as_bytes())?;
    println!("native analysis: {} complete, {} censored; {}",
        analysis["paired"]["complete_coordinate_cases"],
        analysis["paired"]["censored_coordinate_cases"], out.display());
    Ok(())
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if let Err(error) = run(&args) {
        eprintln!("m5-native-report refused: {error}");
        std::process::exit(1);
    }
}
