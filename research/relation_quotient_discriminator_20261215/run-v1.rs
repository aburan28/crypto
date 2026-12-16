//! Full coupled constructor discriminator; no clocks or profile promotion.
use certified_relations::{
    quotient_discriminator::{collect, Mode},
    replay::NativeKernels,
    System,
};
use relation_replay_checker::packed as checker;
use serde_json::{json, Value};
use std::{error::Error, fs, io::Write, path::Path};
type Result<T> = std::result::Result<T, Box<dyn Error>>;
const REFERENCE: &str = "/workspace/relation-p53-native-lazy-20261209";
const ARMS: [(&str, Mode); 4] = [
    ("dense-AA1", Mode::Dense),
    ("dense-AA2", Mode::Dense),
    ("dense-skip", Mode::DenseSkip),
    ("incremental-skip", Mode::IncrementalSkip),
];
fn save(p: &Path, b: &[u8]) -> Result<()> {
    fs::File::create_new(p)?.write_all(b)?;
    Ok(())
}
fn read(p: &Path) -> Result<Value> {
    Ok(serde_json::from_slice(&fs::read(p)?)?)
}
fn checks(input: &[u8], wire: &[u8], dag: bool) -> Result<Value> {
    let functions = if dag {
        [
            checker::verify_dag_json,
            checker::verify_dag_json_heap,
            checker::verify_dag_json_lazy,
        ]
    } else {
        [
            checker::verify_json,
            checker::verify_json_heap,
            checker::verify_json_lazy,
        ]
    };
    let results: Vec<_> = functions
        .iter()
        .map(|f| f(input, wire).map(|v| serde_json::to_value(v).unwrap()))
        .collect::<std::result::Result<_, _>>()?;
    if results.windows(2).any(|w| w[0] != w[1]) {
        return Err("Tree/Heap/Lazy basis or Stats mismatch".into());
    }
    let mut bad_input: Value = serde_json::from_slice(input)?;
    let p = bad_input["prime"].as_u64().ok_or("prime missing")?;
    let c = bad_input["polynomials"][0][0]["coefficient"]
        .as_i64()
        .ok_or("coefficient missing")?;
    bad_input["polynomials"][0][0]["coefficient"] = json!((c + 1).rem_euclid(p as i64));
    let bad_input = serde_json::to_vec(&bad_input)?;
    let mut missing_proof: Value = serde_json::from_slice(wire)?;
    missing_proof["basis"][0]["proof"] = json!([]);
    let mut missing_row: Value = serde_json::from_slice(wire)?;
    missing_row["basis"]
        .as_array_mut()
        .ok_or("basis missing")?
        .pop()
        .ok_or("empty basis")?;
    let bad_proof = serde_json::to_vec(&missing_proof)?;
    let bad_row = serde_json::to_vec(&missing_row)?;
    for f in functions {
        for (i, w) in [
            (&bad_input[..], wire),
            (input, &bad_proof[..]),
            (input, &bad_row[..]),
        ] {
            if f(i, w).is_ok() {
                return Err("semantic refusal failed".into());
            }
        }
    }
    Ok(json!({"checked":results[0],"actual_replays":3,"actual_semantic_refusals":9}))
}
fn semantic(trace: &Value) -> Value {
    Value::Array(trace.as_array().unwrap().iter().map(|q| json!({"vector":q["vector"],"columns":q["columns"],"coefficients":q["coefficients"]})).collect())
}
fn each(
    mut work: impl FnMut(u64, usize, &str, bool, u16, NativeKernels, &str) -> Result<()>,
) -> Result<()> {
    for p in [2147483647, 9007199254740881] {
        for n in [3, 4, 6] {
            for backend in ["packed", "flat"] {
                for dag in [false, true] {
                    for (bits, kernel, suffix) in [
                        (103, NativeKernels::BothUpdatesFrontier, "frontier103"),
                        (231, NativeKernels::FrontierPackedProducts, "products231"),
                        (487, NativeKernels::FrontierPackedBatch, "batch487"),
                    ] {
                        work(p, n, backend, dag, bits, kernel, suffix)?;
                    }
                }
            }
        }
    }
    Ok(())
}
fn key(p: u64, n: usize, backend: &str, dag: bool, suffix: &str) -> String {
    format!(
        "p{p}-n{n}-{backend}-{}-{suffix}",
        if dag { "dag" } else { "sparse" }
    )
}
fn run(out: &Path) -> Result<()> {
    fs::create_dir(out)?;
    each(|p, n, backend, dag, bits, kernel, suffix| {
        let id = key(p, n, backend, dag, suffix);
        let old = Path::new(REFERENCE).join(format!("{id}-exhaustive"));
        let input = fs::read(old.join("original.json"))?;
        let system: System = serde_json::from_slice(&input)?;
        if system.prime != p || system.variables.len() != n {
            return Err("fixed input identity".into());
        }
        let common = Path::new(REFERENCE).join(format!(
            "p{p}-n{n}-packed-sparse-frontier103-exhaustive/original.json"
        ));
        if input != fs::read(common)? {
            return Err("different fixed input across cells".into());
        }
        let expected = fs::read(old.join("proof.json"))?;
        let dir = out.join(&id);
        fs::create_dir(&dir)?;
        save(&dir.join("original.json"), &input)?;
        let mut baseline: Option<Value> = None;
        for (arm, mode) in ARMS {
            certified_relations::reset_counters();
            let (produced, trace) = collect(mode, || match (backend, dag) {
                ("packed", false) => {
                    certified_relations::packed_constructor::produce_sparse(&system, kernel)
                }
                ("packed", true) => {
                    certified_relations::packed_constructor::produce_dag(&system, kernel)
                }
                ("flat", false) => {
                    certified_relations::flat_constructor::produce_sparse(&system, kernel)
                }
                ("flat", true) => {
                    certified_relations::flat_constructor::produce_dag(&system, kernel)
                }
                _ => unreachable!(),
            });
            let counts = certified_relations::counters();
            let (wire, metadata) = produced?;
            if trace.is_empty() {
                return Err("constructor did not reach observed quotient path".into());
            }
            if wire != expected {
                return Err(format!("historical full wire changed {id}/{arm}").into());
            }
            let checked = checks(&input, &wire, dag)?;
            let record = json!({"id":id,"arm":arm,"prime":p,"variables":n,"kernel_bits":bits,"backend":backend,"dag":dag,"complete_constructor_field_work":counts,"metadata":metadata,"queries":trace,"verification":checked,"comparison_clocks":0,"Root_qualified":false,"performance_admitted":false});
            if let Some(base) = &baseline {
                if record["metadata"] != base["metadata"]
                    || record["verification"] != base["verification"]
                    || semantic(&record["queries"]) != semantic(&base["queries"])
                {
                    return Err("metadata/checker/query semantics changed".into());
                }
                if arm == "dense-AA2"
                    && (record["complete_constructor_field_work"]
                        != base["complete_constructor_field_work"]
                        || record["queries"] != base["queries"])
                {
                    return Err("A/A counters or trace mismatch".into());
                }
            } else {
                baseline = Some(record.clone());
            }
            let arm_dir = dir.join(arm);
            fs::create_dir(&arm_dir)?;
            save(&arm_dir.join("proof.json"), &wire)?;
            save(&arm_dir.join("record.json"), &serde_json::to_vec(&record)?)?;
        }
        Ok(())
    })?;
    println!("288 complete coupled-crate constructors; 864 independent replays; 2592 semantic refusals; zero comparison clocks. Root full-call gates pending.");
    Ok(())
}
fn analyze(out: &Path) -> Result<()> {
    let mut rows = Vec::new();
    let mut all_no_worse = true;
    let mut any_strict = false;
    each(|p, n, backend, dag, _, _, suffix| {
        let id = key(p, n, backend, dag, suffix);
        let dir = out.join(&id);
        let input = fs::read(dir.join("original.json"))?;
        let old = Path::new(REFERENCE).join(format!("{id}-exhaustive"));
        if input != fs::read(old.join("original.json"))? {
            return Err("stored input mismatch".into());
        }
        let expected = fs::read(old.join("proof.json"))?;
        let mut reports = Vec::new();
        for (arm, _) in ARMS {
            let a = dir.join(arm);
            let wire = fs::read(a.join("proof.json"))?;
            if wire != expected {
                return Err("stored wire mismatch".into());
            }
            let record = read(&a.join("record.json"))?;
            if record["id"] != id
                || record["arm"] != arm
                || record["comparison_clocks"] != 0
                || record["Root_qualified"] != false
                || record["performance_admitted"] != false
                || checks(&input, &wire, dag)? != record["verification"]
            {
                return Err("stored identity/replay mismatch".into());
            }
            if let Some(base) = reports.first() {
                let base: &Value = base;
                if record["metadata"] != base["metadata"]
                    || semantic(&record["queries"]) != semantic(&base["queries"])
                {
                    return Err("stored query/metadata disagreement".into());
                }
                if arm == "dense-AA2"
                    && (record["complete_constructor_field_work"]
                        != base["complete_constructor_field_work"]
                        || record["queries"] != base["queries"])
                {
                    return Err("stored A/A mismatch".into());
                }
            }
            reports.push(record);
        }
        let mut costs = Vec::new();
        for r in &reports {
            let qs = r["queries"].as_array().ok_or("query list")?;
            let mut products = 0u64;
            let mut inversions = 0u64;
            for q in qs {
                products += q["modular_products"].as_u64().ok_or("products")?;
                inversions += q["nontrivial_inversions"].as_u64().ok_or("inversions")?;
            }
            costs.push(json!({"arm":r["arm"],"complete_constructor":r["complete_constructor_field_work"],"query_products":products,"query_inversions":inversions,"queries":qs.len(),"dimension":qs[0]["vector"].as_array().unwrap().len()}));
        }
        for field in ["modular_products", "nontrivial_inversions"] {
            let a = costs[3]["complete_constructor"][field]
                .as_u64()
                .ok_or("cost field")?;
            let b = costs[2]["complete_constructor"][field]
                .as_u64()
                .ok_or("cost field")?;
            all_no_worse &= a <= b;
            any_strict |= a < b;
        }
        rows.push(json!({"id":id,"costs":costs}));
        Ok(())
    })?;
    save(
        &out.join("ANALYSIS_V1.json"),
        &serde_json::to_vec_pretty(
            &json!({"configurations":rows,"actual_constructors":288,"actual_replays_in_original_run":864,"actual_refusals_in_original_run":2592,"additional_reader_replays":864,"additional_reader_refusals":2592,"historical_wire_bytes_equal":true,"AA_equal":true,"candidate_no_worse_than_dense_skip_all_cells":all_no_worse,"candidate_strict_some_cell":any_strict,"arithmetic_lead_criterion":all_no_worse&&any_strict,"comparison_clocks":0,"runtime_speedup":null,"Root_qualified":false,"degree_claim":false,"original15x_achieved":false}),
        )?,
    )?;
    println!(
        "72 complete records independently reread/replayed; arithmetic lead criterion={}",
        all_no_worse && any_strict
    );
    Ok(())
}
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args_os().collect();
    if args.len() != 3 {
        return Err("only --qualify-no-clocks NEW_OUT or --analyze-no-clocks EXISTING_OUT admitted; no performance profile".into());
    }
    let out = Path::new(&args[2]);
    match args[1].to_str() {
        Some("--qualify-no-clocks") => run(out),
        Some("--analyze-no-clocks") => analyze(out),
        _ => Err("performance/profile/timing entry refused before output".into()),
    }
}
