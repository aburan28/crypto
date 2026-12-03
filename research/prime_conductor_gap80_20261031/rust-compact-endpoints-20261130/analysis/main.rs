//! Actual endpoint statistics only: never run concurrently with the panel.
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    io::{BufRead, BufReader},
    path::Path,
};
fn read(p: impl AsRef<Path>) -> Value {
    serde_json::from_slice(&fs::read(p).unwrap()).unwrap()
}
fn write(p: impl AsRef<Path>, v: &Value) {
    let mut f = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(p)
        .unwrap();
    use std::io::Write;
    serde_json::to_writer_pretty(&mut f, v).unwrap();
    writeln!(f).unwrap();
}
fn u(v: &Value) -> u64 {
    v.as_u64().unwrap()
}
fn clocks(v: &mut Value) {
    match v {
        Value::Object(m) => {
            m.remove("wall_ns");
            for x in m.values_mut() {
                clocks(x);
            }
        }
        Value::Array(a) => {
            for x in a {
                clocks(x);
            }
        }
        _ => {}
    }
}
fn core(v: &Value) -> Value {
    let mut r = v.clone();
    r.as_object_mut().unwrap().remove("endpoint_costs");
    clocks(&mut r);
    r
}
fn quantile(v: &[f64], p: f64) -> f64 {
    assert!(!v.is_empty());
    let z = (v.len() - 1) as f64 * p;
    let lo = z.floor() as usize;
    let hi = z.ceil() as usize;
    v[lo] + (v[hi] - v[lo]) * (z - lo as f64)
}
fn summary(values: Vec<u64>, scale: f64) -> Value {
    let mut v: Vec<_> = values.into_iter().map(|x| x as f64 / scale).collect();
    v.sort_by(f64::total_cmp);
    json!({"n":v.len(),"min":v[0],"q25":quantile(&v,0.25),"median":quantile(&v,0.5),"q75":quantile(&v,0.75),"max":v[v.len()-1]})
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(a.len(), 3, "analysis completed-stage new-output-dir");
    let base = Path::new(&a[1]);
    let out = Path::new(&a[2]);
    assert_eq!(fs::read_to_string(base.join("exit")).unwrap().trim(), "0");
    let completed = read(base.join("native/completed.json"));
    assert_eq!(completed["execution_complete"], true);
    assert_eq!(completed["raw_rows"], 6762);
    assert_eq!(completed["compact_control_core_comparisons"], 2240);
    for (name, prefix) in [
        ("endpoint-check", "PASS independent endpoint replay:"),
        ("compact-check", "PASS independent compact endpoint replay:"),
    ] {
        assert_eq!(
            fs::read_to_string(base.join(format!("{name}.exit")))
                .unwrap()
                .trim(),
            "0"
        );
        assert!(fs::read_to_string(base.join(format!("{name}.stdout")))
            .unwrap()
            .starts_with(prefix));
        assert!(fs::read(base.join(format!("{name}.stderr")))
            .unwrap()
            .is_empty());
    }
    fs::create_dir(out).unwrap();
    let input = read(base.join("inputs/cases.json"));
    let mut all = Vec::new();
    let mut seen = BTreeSet::new();
    let mut paired: BTreeMap<(u64, u64, String), [Option<Value>; 2]> = BTreeMap::new();
    let mut scalar_paired: BTreeMap<(u64, u64, u64), [Option<Value>; 2]> = BTreeMap::new();
    let mut scalar_calls = 0u64;
    let mut lifts = 0u64;
    let mut recovered_all = 0u64;
    for line in BufReader::new(fs::File::open(base.join("native/records.jsonl")).unwrap()).lines() {
        let v: Value = serde_json::from_str(&line.unwrap()).unwrap();
        let m = u(&v["model"]);
        let r = u(&v["round"]);
        let t = u(&v["target"]);
        assert!(m < 3 && r < 7 && t < 32);
        assert_eq!(v["warmup"], r == 0);
        let k = v["kind"].as_str().unwrap();
        let result = &v["result"];
        let id = if k == "solve" {
            if !result["recovered"].is_null() {
                assert_eq!(result["verified"], true);
                recovered_all += 1;
            }
            let method = v["method"].as_str().unwrap().to_string();
            if v["role"] == "main" && m != 0 {
                let row = paired.entry((r, t, method.clone())).or_default();
                assert!(row[(m - 1) as usize].is_none());
                row[(m - 1) as usize] = Some(core(result));
            }
            format!(
                "s:{r}:{t}:{m}:{method}:{}:{}",
                v["role"],
                v.get("repeat").unwrap_or(&Value::Null)
            )
        } else {
            assert_eq!(k, "scalar");
            assert_eq!(result["repetitions"], 64);
            let n = u(&result["lift_evaluations"]);
            assert_eq!(n, if m == 1 { 64 } else { 0 });
            scalar_calls += 64;
            lifts += n;
            let scalar = u(&result["scalar"]);
            if m != 0 {
                let row = scalar_paired.entry((r, t, scalar)).or_default();
                assert!(row[(m - 1) as usize].is_none());
                row[(m - 1) as usize] = Some(json!([
                    result["output"],
                    result["group_ops"],
                    result["field_ops"]
                ]));
            }
            format!("m:{r}:{t}:{m}:{scalar}")
        };
        assert!(seen.insert(id), "duplicate raw row");
        all.push(v);
    }
    assert_eq!(all.len(), 6762);
    assert_eq!(paired.len(), 672);
    assert_eq!(scalar_paired.len(), 1568);
    for row in paired.values().chain(scalar_paired.values()) {
        assert!(row[0].is_some());
        assert_eq!(row[0], row[1], "paired projected core drift");
    }
    let methods = [
        "rho.negation",
        "bsgs.prime_mont4_v1",
        "ic.generic_signed_2sum_bigcofactor_v2",
    ];
    let mut solvers = Vec::new();
    let mut scalars = Vec::new();
    for m in 0..3u64 {
        for method in methods {
            let rows: Vec<_> = all
                .iter()
                .filter(|v| {
                    v["kind"] == "solve"
                        && v["role"] == "main"
                        && v["warmup"] == false
                        && v["model"] == m
                        && v["method"] == method
                })
                .collect();
            assert_eq!(rows.len(), 192);
            let recovered = rows
                .iter()
                .filter(|v| !v["result"]["recovered"].is_null())
                .count();
            let metric = |path: &[&str]| {
                rows.iter()
                    .map(|v| {
                        let mut r = &v["result"];
                        for k in path {
                            r = &r[*k];
                        }
                        u(r)
                    })
                    .collect::<Vec<_>>()
            };
            let mut target_medians = Vec::new();
            for t in 0..32u64 {
                let mut x: Vec<_> = rows
                    .iter()
                    .filter(|v| v["target"] == t)
                    .map(|v| u(&v["result"]["endpoint_costs"]["cold_total_wall_ns"]))
                    .collect();
                assert_eq!(x.len(), 6);
                x.sort();
                target_medians.push(
                    json!({"target":t,"six_round_cold_median_ms":(x[2] as f64+x[3] as f64)/2e6}),
                );
            }
            solvers.push(json!({"model":m,"tag":input["models"][m as usize]["tag"],"method":method,"attempts":rows.len(),"recovered":recovered,"unsolved":rows.len()-recovered,"core_ms":summary(metric(&["wall_ns"]),1e6),"cold_total_ms":summary(metric(&["endpoint_costs","cold_total_wall_ns"]),1e6),"setup_validation_ms":summary(metric(&["endpoint_costs","setup_and_input_validation_wall_ns"]),1e6),"recovery_ms":summary(metric(&["endpoint_costs","recovery_wall_ns"]),1e6),"target_medians":target_medians}));
        }
        for k in input["scalar_values"].as_array().unwrap() {
            let rows: Vec<_> = all
                .iter()
                .filter(|v| {
                    v["kind"] == "scalar"
                        && v["warmup"] == false
                        && v["model"] == m
                        && v["result"]["scalar"] == *k
                })
                .collect();
            assert_eq!(rows.len(), 192);
            let metric = |key: &str| {
                rows.iter()
                    .map(|v| u(&v["result"][key]))
                    .collect::<Vec<_>>()
            };
            scalars.push(json!({"model":m,"tag":input["models"][m as usize]["tag"],"scalar":k,"batches":rows.len(),"calls_per_batch":64,"whole_batch_ms":summary(metric("cold_total_wall_ns"),1e6),"core_sum_per_batch_ms":summary(metric("scalar_core_wall_ns"),1e6),"lift_sum_per_batch_ms":summary(metric("lift_wall_ns"),1e6),"setup_validation_per_batch_ms":summary(metric("setup_and_input_validation_wall_ns"),1e6)}));
        }
    }
    let result = json!({"schema":"conductor.compact-endpoint-analysis/v1","scope":"completed frozen panel; descriptive L0 diagnostics only","raw_sha256":format!("{:x}",Sha256::digest(fs::read(base.join("native/records.jsonl")).unwrap())),"raw_rows":all.len(),"recovered_all_including_warmup_AA":recovered_all,"scalar_calls_including_warmup":scalar_calls,"compact_scalar_lifts_including_warmup":lifts,"independent_paired_solver_core_comparisons":paired.len(),"independent_paired_scalar_core_comparisons":scalar_paired.len(),"quantiles":"linear interpolation at (n-1)*p; descriptive observations, no confidence interval or independent-sample assumption","solvers":solvers,"scalars":scalars,"isolation_level":"L0","wall_clock_admitted":false,"full_bit_cost_complete":false,"global_End_certified":false,"original80bit_goal_complete":false});
    write(out.join("analysis.json"), &result);
    println!("PASS actual completed panel analysis:6762rows/2240paired core checks; scalar_calls={scalar_calls} compact_lifts={lifts} recoveries={recovered_all}; L0 only");
}
