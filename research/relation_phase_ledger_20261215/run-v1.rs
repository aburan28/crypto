//! Exact field-work partitions and a source-backed Root lead. No clocks.
use certified_relations::{
    quotient_discriminator::{collect, Mode},
    replay::NativeKernels,
    System,
};
use relation_replay_checker::packed as checker;
use serde_json::{json, Value};
use std::{collections::BTreeMap, error::Error, fs, io::Write, path::Path};
type Result<T> = std::result::Result<T, Box<dyn Error>>;
const OLD: &str = "/workspace/relation-p53-native-lazy-20261209";
const QUOTIENT:&str="/dev/shm/relation-native-symbolic-inventory-Root-20261215-v2/quotient-discriminator-v1/observations";
const ROOT: &str = "/dev/shm/relation-native-symbolic-inventory-Root-20261215-v2/census-results-v1";
const ARMS: [(&str, Mode); 4] = [
    ("dense-AA1", Mode::Dense),
    ("dense-AA2", Mode::Dense),
    ("dense-skip", Mode::DenseSkip),
    ("incremental-skip", Mode::IncrementalSkip),
];
fn need(b: bool, message: &str) -> Result<()> {
    if b {
        Ok(())
    } else {
        Err(message.into())
    }
}
fn save(p: &Path, b: &[u8]) -> Result<()> {
    fs::File::create_new(p)?.write_all(b)?;
    Ok(())
}
fn read(p: &Path) -> Result<Value> {
    Ok(serde_json::from_slice(&fs::read(p)?)?)
}
fn counts(v: &Value) -> Result<[u64; 4]> {
    let a = v.as_array().ok_or("count array")?;
    need(a.len() == 4, "count arity")?;
    Ok([
        a[0].as_u64().ok_or("count")?,
        a[1].as_u64().ok_or("count")?,
        a[2].as_u64().ok_or("count")?,
        a[3].as_u64().ok_or("count")?,
    ])
}
fn partition(v: &Value) -> Result<()> {
    need(
        v["valid"] == true && v["fault"].is_null() && v["open_frames"] == 0,
        "invalid partition",
    )?;
    let events = v["events"].as_array().ok_or("events")?;
    need(!events.is_empty(), "missing root event")?;
    let mut children = vec![[0u64; 4]; events.len()];
    let mut sum = [0u64; 4];
    for (i, e) in events.iter().enumerate() {
        need(e["id"] == i, "noncanonical event id")?;
        need(
            e["name"].as_str().is_some_and(|s| !s.is_empty()),
            "phase name",
        )?;
        let inc = counts(&e["inclusive"])?;
        let exc = counts(&e["exclusive"])?;
        for j in 0..4 {
            sum[j] = sum[j].checked_add(exc[j]).ok_or("sum overflow")?;
        }
        if i == 0 {
            need(
                e["parent"].is_null() && e["name"] == "complete",
                "root identity",
            )?;
        } else {
            let parent = e["parent"].as_u64().ok_or("parent")? as usize;
            need(parent < i, "phase cycle")?;
            for j in 0..4 {
                children[parent][j] = children[parent][j]
                    .checked_add(inc[j])
                    .ok_or("child overflow")?;
            }
        }
    }
    for (e, child) in events.iter().zip(children) {
        let inc = counts(&e["inclusive"])?;
        let exc = counts(&e["exclusive"])?;
        for j in 0..4 {
            need(
                exc[j].checked_add(child[j]) == Some(inc[j]),
                "exclusive reconciliation defect",
            )?;
        }
    }
    need(
        sum == counts(&v["totals"])? && sum == counts(&events[0]["inclusive"])?,
        "root reconciliation defect",
    )
}
fn producer_read() -> [u64; 4] {
    let c = certified_relations::counters();
    [
        c.modular_products,
        c.nontrivial_inversions,
        c.coefficient_updates,
        0,
    ]
}
fn p_snapshot(s: &certified_relations::phase_ledger::Snapshot) -> Value {
    json!({"valid":s.valid,"fault":s.fault,"totals":s.totals,"open_frames":s.open_frames,"events":s.events.iter().map(|e|json!({"id":e.id,"parent":e.parent,"name":e.name,"inclusive":e.inclusive,"exclusive":e.exclusive})).collect::<Vec<_>>()})
}
fn c_snapshot(s: &relation_replay_checker::phase_ledger::Snapshot) -> Value {
    json!({"valid":s.valid,"fault":s.fault,"totals":s.totals,"open_frames":s.open_frames,"events":s.events.iter().map(|e|json!({"id":e.id,"parent":e.parent,"name":e.name,"inclusive":e.inclusive,"exclusive":e.exclusive})).collect::<Vec<_>>()})
}
fn produce(
    system: &System,
    backend: &str,
    dag: bool,
    k: NativeKernels,
    mode: Mode,
    active: bool,
) -> Result<(Vec<u8>, Value)> {
    certified_relations::reset_counters();
    let work = || {
        collect(mode, || match (backend, dag) {
            ("packed", false) => certified_relations::packed_constructor::produce_sparse(system, k),
            ("packed", true) => certified_relations::packed_constructor::produce_dag(system, k),
            ("flat", false) => certified_relations::flat_constructor::produce_sparse(system, k),
            ("flat", true) => certified_relations::flat_constructor::produce_dag(system, k),
            _ => unreachable!(),
        })
    };
    let ((result, queries), phase) = if active {
        let (r, s) = certified_relations::phase_ledger::collect(producer_read, work);
        (r, p_snapshot(&s))
    } else {
        (work(), Value::Null)
    };
    let c = producer_read();
    let (wire, metadata) = result?;
    if active {
        partition(&phase)?;
        need(counts(&phase["totals"])? == c, "producer counter boundary")?;
    }
    Ok((
        wire,
        json!({"counters":c,"metadata":metadata,"queries":queries,"phase":phase}),
    ))
}
type Verify = fn(&[u8], &[u8]) -> std::result::Result<relation_replay_checker::Checked, String>;
fn functions(dag: bool) -> [Verify; 3] {
    if dag {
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
    }
}
fn negatives(input: &[u8], wire: &[u8], dag: bool) -> Result<Vec<String>> {
    let mut a: Value = serde_json::from_slice(input)?;
    let p = a["prime"].as_u64().ok_or("prime")? as i64;
    let c = a["polynomials"][0][0]["coefficient"]
        .as_i64()
        .ok_or("coefficient")?;
    a["polynomials"][0][0]["coefficient"] = json!((c + 1).rem_euclid(p));
    let a = serde_json::to_vec(&a)?;
    let mut b: Value = serde_json::from_slice(wire)?;
    b["basis"][0]["proof"] = json!([]);
    let b = serde_json::to_vec(&b)?;
    let mut c: Value = serde_json::from_slice(wire)?;
    c["basis"]
        .as_array_mut()
        .ok_or("basis")?
        .pop()
        .ok_or("empty basis")?;
    let c = serde_json::to_vec(&c)?;
    let mut errors = Vec::new();
    for f in functions(dag) {
        for (i, w) in [(&a[..], wire), (input, &b[..]), (input, &c[..])] {
            match f(i, w) {
                Ok(_) => return Err("semantic refusal failed".into()),
                Err(e) => errors.push(e),
            }
        }
    }
    Ok(errors)
}
fn check_pair(input: &[u8], wire: &[u8], dag: bool) -> Result<Value> {
    let mut entries = Vec::new();
    let mut canonical = None;
    for (name, f) in ["tree", "heap", "lazy"].into_iter().zip(functions(dag)) {
        relation_replay_checker::phase_work::reset();
        let base = serde_json::to_value(f(input, wire)?)?;
        let before = relation_replay_checker::phase_work::read();
        relation_replay_checker::phase_work::reset();
        let (result, s) = relation_replay_checker::phase_ledger::collect(
            relation_replay_checker::phase_work::read,
            || f(input, wire),
        );
        let checked = serde_json::to_value(result?)?;
        let phase = c_snapshot(&s);
        partition(&phase)?;
        need(
            base == checked
                && before == s.totals
                && s.totals == relation_replay_checker::phase_work::read(),
            "checker observation changed output/counter",
        )?;
        need(
            checked["stats"]["referenced_term_products"] == s.totals[0],
            "actual products differ from logical products",
        )?;
        if let Some(v) = &canonical {
            need(*v == checked, "checker basis/Stats mismatch")?;
        } else {
            canonical = Some(checked.clone());
        }
        entries.push(json!({"verifier":name,"inactive_counts":before,"phase":phase}));
    }
    Ok(
        json!({"checked":canonical.unwrap(),"verifiers":entries,"actual_positive_replays":6,"semantic_errors":negatives(input,wire,dag)?,"actual_semantic_refusals":9}),
    )
}
fn each(
    mut work: impl FnMut(u64, usize, &str, bool, u16, NativeKernels, &str) -> Result<()>,
) -> Result<()> {
    for p in [2147483647, 9007199254740881] {
        for n in [3, 4, 6] {
            for b in ["packed", "flat"] {
                for dag in [false, true] {
                    for (bits, k, suffix) in [
                        (103, NativeKernels::BothUpdatesFrontier, "frontier103"),
                        (231, NativeKernels::FrontierPackedProducts, "products231"),
                        (487, NativeKernels::FrontierPackedBatch, "batch487"),
                    ] {
                        work(p, n, b, dag, bits, k, suffix)?;
                    }
                }
            }
        }
    }
    Ok(())
}
fn key(p: u64, n: usize, b: &str, dag: bool, k: &str) -> String {
    format!("p{p}-n{n}-{b}-{}-{k}", if dag { "dag" } else { "sparse" })
}
fn run(out: &Path) -> Result<()> {
    fs::create_dir(out)?;
    each(|p, n, b, dag, bits, k, suffix| {
        let id = key(p, n, b, dag, suffix);
        let old = Path::new(OLD).join(format!("{id}-exhaustive"));
        let input = fs::read(old.join("original.json"))?;
        let system: System = serde_json::from_slice(&input)?;
        need(
            system.prime == p && system.variables.len() == n,
            "fixed input",
        )?;
        let expected = fs::read(old.join("proof.json"))?;
        let dir = out.join(&id);
        fs::create_dir(&dir)?;
        save(&dir.join("original.json"), &input)?;
        let mut aa: Option<Value> = None;
        for (arm, mode) in ARMS {
            let (w0, inactive) = produce(&system, b, dag, k, mode, false)?;
            let (w1, active) = produce(&system, b, dag, k, mode, true)?;
            need(
                w0 == expected && w1 == expected,
                "historical complete wire changed",
            )?;
            for field in ["counters", "metadata", "queries"] {
                need(
                    inactive[field] == active[field],
                    "phase observation changed constructor",
                )?;
            }
            let old = read(&Path::new(QUOTIENT).join(&id).join(arm).join("record.json"))?;
            let oldc = &old["complete_constructor_field_work"];
            need(
                active["counters"]
                    == json!([
                        oldc["modular_products"],
                        oldc["nontrivial_inversions"],
                        oldc["coefficient_updates"],
                        0
                    ]),
                "frozen8411 counters changed",
            )?;
            need(
                active["metadata"] == old["metadata"] && active["queries"] == old["queries"],
                "frozen8411 metadata/query changed",
            )?;
            let verification = check_pair(&input, &w1, dag)?;
            let joined = json!({"id":id,"arm":arm,"prime":p,"variables":n,"kernel_bits":bits,"backend":b,"dag":dag,"inactive":inactive,"active":active,"verification":verification,"comparison_clocks":0,"full_application_work_accounted":false,"Root_candidate_qualified":false,"original15x_achieved":false});
            if arm == "dense-AA1" {
                aa = Some(joined.clone());
            } else if arm == "dense-AA2" {
                let aa = aa.as_ref().unwrap();
                need(
                    joined["inactive"] == aa["inactive"]
                        && joined["active"] == aa["active"]
                        && joined["verification"] == aa["verification"],
                    "phase AA mismatch",
                )?;
            }
            let d = dir.join(arm);
            fs::create_dir(&d)?;
            save(&d.join("proof-inactive.json"), &w0)?;
            save(&d.join("proof-active.json"), &w1)?;
            save(&d.join("record.json"), &serde_json::to_vec(&joined)?)?;
        }
        Ok(())
    })?;
    println!("576 complete constructors;1728 paired positive checker calls;2592 semantic refusals. Phases reconcile; full application coverage remains false.");
    Ok(())
}
fn aggregate(v: &Value) -> Result<Value> {
    partition(v)?;
    let mut map = BTreeMap::<String, [u64; 4]>::new();
    for e in v["events"].as_array().unwrap() {
        let a = map
            .entry(e["name"].as_str().ok_or("phase name")?.into())
            .or_default();
        for (i, c) in counts(&e["exclusive"])?.into_iter().enumerate() {
            a[i] = a[i].checked_add(c).ok_or("aggregate overflow")?;
        }
    }
    Ok(serde_json::to_value(map)?)
}
fn mono_cmp(a: &[usize], b: &[usize]) -> std::cmp::Ordering {
    a.iter()
        .sum::<usize>()
        .cmp(&b.iter().sum::<usize>())
        .then_with(|| b.iter().rev().cmp(a.iter().rev()))
}
fn root_baseline() -> Result<Value> {
    let mut rows = Vec::new();
    for p in [2147483647, 9007199254740881] {
        for n in [3, 4, 6] {
            for kind in ["root-exhaustive", "root-pairgraph"] {
                for (form, dag) in [
                    ("compact-sparse", false),
                    ("compact-dag", true),
                    ("packed-sparse", false),
                    ("packed-dag", true),
                    ("flat-sparse", false),
                    ("flat-dag", true),
                ] {
                    for k in ["frontier103", "products231", "batch487"] {
                        for v in ["tree", "heap", "lazy"] {
                            let id = format!("p{p}-n{n}-{kind}-{form}-{k}-{v}");
                            let dir = Path::new(ROOT).join(&id);
                            let input = fs::read(dir.join("original.json"))?;
                            let wire = fs::read(dir.join("proof.json"))?;
                            let mut checked = None;
                            for f in functions(dag) {
                                let c = serde_json::to_value(f(&input, &wire)?)?;
                                if let Some(b) = &checked {
                                    need(*b == c, "old Root proof checker disagreement")?;
                                } else {
                                    checked = Some(c);
                                }
                            }
                            let checked = checked.unwrap();
                            need(
                                checked["stats"] == read(&dir.join("replay-stats.json"))?,
                                "old Root replay Stats changed",
                            )?;
                            let native: Vec<Vec<(Vec<usize>, u64)>> =
                                serde_json::from_slice(&fs::read(dir.join("basis.json"))?)?;
                            let mut sorted = native.clone();
                            for poly in &mut sorted {
                                poly.sort();
                            }
                            need(
                                serde_json::to_value(&sorted)? == checked["basis"],
                                "old Root native basis mismatch",
                            )?;
                            let system: System = serde_json::from_slice(&input)?;
                            need(
                                system.prime == p && system.variables.len() == n,
                                "old Root identity",
                            )?;
                            let decoded = system.decode()?;
                            let input_units = decoded
                                .iter()
                                .filter(|f| {
                                    f.iter()
                                        .max_by(|(a, _), (b, _)| mono_cmp(a, b))
                                        .is_some_and(|(_, c)| *c == 1)
                                })
                                .count();
                            let output_units = native
                                .iter()
                                .filter(|f| f.first().is_some_and(|(_, c)| *c == 1))
                                .count();
                            need(output_units == native.len(), "old native nonmonic")?;
                            rows.push(json!({"id":id,"prime":p,"variables":n,"native_kind":kind,"form":form,"kernel":k,"verifier":v,"source_derived_unit_input_normalizations":input_units,"source_derived_unit_output_normalizations":output_units,"input_normalizations":decoded.len(),"output_normalizations":native.len(),"native_tail_multiplications":read(&dir.join("native-stats.json"))?["certification_multiplications"],"Root_fastpath_executed":false,"new_Root_calls":0}));
                        }
                    }
                }
            }
        }
    }
    need(rows.len() == 648, "old Root roster incomplete")?;
    Ok(
        json!({"records":rows,"old_records_independently_replayed":648,"actual_checker_replays":1944,"Root_source":"abde73acb606dab2fc27e70a1c0bc50a6e2e6381","Root_fastpath_executed":false,"source_derived_opportunities_only":true,"runtime_savings":null,"full_application_work_accounted":false}),
    )
}
fn analyze(out: &Path) -> Result<()> {
    let mut rows = Vec::new();
    let mut canary = false;
    each(|p, n, b, dag, _, _, suffix| {
        let id = key(p, n, b, dag, suffix);
        let dir = out.join(&id);
        let input = fs::read(dir.join("original.json"))?;
        let old = Path::new(OLD).join(format!("{id}-exhaustive"));
        need(
            input == fs::read(old.join("original.json"))?,
            "stored input changed",
        )?;
        let expected = fs::read(old.join("proof.json"))?;
        let mut aa: Option<Value> = None;
        let mut arms = Vec::new();
        for (arm, _) in ARMS {
            let d = dir.join(arm);
            let r = read(&d.join("record.json"))?;
            need(
                r["id"] == id
                    && r["arm"] == arm
                    && r["comparison_clocks"] == 0
                    && r["full_application_work_accounted"] == false
                    && r["Root_candidate_qualified"] == false,
                "stored identity/scope",
            )?;
            for name in ["proof-inactive.json", "proof-active.json"] {
                let wire = fs::read(d.join(name))?;
                need(wire == expected, "stored full wire changed")?;
                for f in functions(dag) {
                    need(
                        serde_json::to_value(f(&input, &wire)?)? == r["verification"]["checked"],
                        "stored complete replay",
                    )?;
                }
            }
            need(
                negatives(&input, &expected, dag)?
                    == serde_json::from_value::<Vec<String>>(
                        r["verification"]["semantic_errors"].clone(),
                    )?,
                "stored semantic refusal disagreement",
            )?;
            let producer = &r["active"]["phase"];
            partition(producer)?;
            need(
                producer["totals"] == r["active"]["counters"],
                "stored producer total",
            )?;
            for f in ["counters", "metadata", "queries"] {
                need(
                    r["active"][f] == r["inactive"][f],
                    "stored constructor observation disagreement",
                )?;
            }
            if arm == "dense-AA1" {
                aa = Some(r.clone());
            } else if arm == "dense-AA2" {
                let a = aa.as_ref().unwrap();
                need(
                    r["inactive"] == a["inactive"]
                        && r["active"] == a["active"]
                        && r["verification"] == a["verification"],
                    "stored AA disagreement",
                )?;
            }
            let mut checker_rows = Vec::new();
            for c in r["verification"]["verifiers"]
                .as_array()
                .ok_or("checker phases")?
            {
                partition(&c["phase"])?;
                need(
                    c["inactive_counts"] == c["phase"]["totals"]
                        && c["phase"]["totals"][0]
                            == r["verification"]["checked"]["stats"]["referenced_term_products"],
                    "stored checker counters",
                )?;
                checker_rows.push(json!({"verifier":c["verifier"],"counts":c["phase"]["totals"],"exclusive_by_phase":aggregate(&c["phase"])?}));
            }
            if !canary {
                let mut bad = producer.clone();
                let v = bad["events"][0]["exclusive"][0]
                    .as_u64()
                    .ok_or("canary field")?;
                bad["events"][0]["exclusive"][0] = json!(v + 1);
                need(
                    partition(&bad)
                        .is_err_and(|e| e.to_string() == "exclusive reconciliation defect"),
                    "partition canary not specifically rejected",
                )?;
                canary = true;
            }
            arms.push(json!({"arm":arm,"producer_counters":producer["totals"],"producer_exclusive_by_phase":aggregate(producer)?,"checker":checker_rows}));
        }
        rows.push(json!({"id":id,"arms":arms}));
        Ok(())
    })?;
    let root = root_baseline()?;
    save(
        &out.join("ANALYSIS_V1.json"),
        &serde_json::to_vec_pretty(
            &json!({"configurations":rows,"configuration_count":72,"constructor_records":576,"original_positive_checker_calls":1728,"original_semantic_refusals":2592,"reader_stored_new_wire_replays":1728,"reader_semantic_refusals":2592,"old_Root_baseline":root,"partition_tamper_canary_rejected":canary,"producer_units":["modular_products","nontrivial_inversions","coefficient_updates","reserved0"],"checker_units":["scalar_term_products","product_or_group_modular_reductions","put_additions","heap_accumulator_additions"],"units_or_origins_combined":false,"comparison_clocks":0,"full_application_work_accounted":false,"Root_fastpath_executed":false,"original15x_achieved":false}),
        )?,
    )?;
    println!("72 configurations/576 constructor records;1728 stored new-wire replays;2592 refusals;648 old Root records/1944 more replays. Partition canary rejected; no Root fastpath execution or full-application total.");
    Ok(())
}
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args_os().collect();
    if args.len() != 3 {
        return Err(
            "only --qualify-no-clocks NEW_OUT or --analyze-no-clocks EXISTING_OUT admitted".into(),
        );
    }
    let out = Path::new(&args[2]);
    match args[1].to_str() {
        Some("--qualify-no-clocks") => run(out),
        Some("--analyze-no-clocks") => analyze(out),
        _ => Err("timing/profile entry refused before output".into()),
    }
}
