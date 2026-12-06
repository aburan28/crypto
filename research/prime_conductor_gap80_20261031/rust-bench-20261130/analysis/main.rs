use serde_json::{json, Value};
pub mod binary_ecc {
    #[derive(Clone, Debug)]
    pub struct IrreduciblePoly {
        pub degree: u32,
        pub low_terms: Vec<u32>,
    }
}
pub mod hash {
    pub mod sha256 {
        use sha2::Digest;
        pub fn sha256(v: &[u8]) -> [u8; 32] {
            sha2::Sha256::digest(v).into()
        }
    }
}
#[allow(dead_code)]
#[path = "../../../../src/cryptanalysis/curve_id.rs"]
mod curve_id;
use std::{
    collections::BTreeMap,
    fs,
    io::{BufRead, BufReader, Write},
    path::Path,
};
fn u(v: &Value) -> u64 {
    v.as_u64().expect("integer raw metric")
}
fn distribution(mut a: Vec<f64>) -> Value {
    assert!(!a.is_empty());
    assert!(a.iter().all(|x| x.is_finite()));
    a.sort_by(f64::total_cmp);
    let q = |p: f64| {
        let x = p * (a.len() - 1) as f64;
        let i = x.floor() as usize;
        let j = x.ceil() as usize;
        a[i] + (a[j] - a[i]) * (x - i as f64)
    };
    json!({"n":a.len(),"min":a[0],"q1":q(0.25),"median":q(0.5),"q3":q(0.75),"max":a[a.len()-1]})
}
fn write(path: impl AsRef<Path>, v: &Value) {
    let mut f = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .unwrap();
    serde_json::to_writer_pretty(&mut f, v).unwrap();
    f.write_all(b"\n").unwrap();
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert_eq!(args.len(), 4);
    let out = Path::new(&args[3]);
    fs::create_dir(out).unwrap();
    let fixture: Value = serde_json::from_slice(&fs::read(&args[2]).unwrap()).unwrap();
    let big =
        |v: &Value| num_bigint::BigUint::parse_bytes(v.as_str().unwrap().as_bytes(), 10).unwrap();
    let p = big(&fixture["p"]);
    let n = big(&fixture["N"]);
    let identities:Vec<_>=fixture["models"].as_array().unwrap().iter().map(|m|{let id=curve_id::prime(&p,&big(&m["a"]),&big(&m["b"]),&n).unwrap();json!({"tag":m["tag"],"icv1":id.icv1,"slug":id.slug,"model_json":id.model_json,"End_conductor_from_companion_certificate":m["End_conductor"]})}).collect();
    write(out.join("curve-identities.json"), &json!(identities));
    let input = BufReader::new(fs::File::open(&args[1]).unwrap());
    let rows: Vec<Value> = input
        .lines()
        .map(|l| serde_json::from_str(&l.unwrap()).unwrap())
        .collect();
    assert_eq!(rows.len(), 6762);
    let main: Vec<_> = rows
        .iter()
        .filter(|r| r["role"] == "main" && r["warmup"] == false)
        .collect();
    assert_eq!(main.len(), 5760);
    let mut groups: BTreeMap<String, Vec<&Value>> = BTreeMap::new();
    for r in &main {
        let key = if r["kind"] == "solve" {
            format!(
                "solve/{}/model{}",
                r["method"].as_str().unwrap(),
                u(&r["model"])
            )
        } else {
            format!(
                "scalar/{}/model{}",
                u(&r["result"]["scalar"]),
                u(&r["model"])
            )
        };
        groups.entry(key).or_default().push(r);
    }
    let mut summaries = Vec::new();
    let mut csv = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out.join("summary.csv"))
        .unwrap();
    writeln!(
        csv,
        "key,n,recovered,wall_ms_q1,wall_ms_median,wall_ms_q3,group_add_double_median"
    )
    .unwrap();
    for (key, rs) in &groups {
        assert_eq!(rs.len(), 192);
        let scalar = key.starts_with("scalar");
        let divisor = if scalar { 64.0 } else { 1.0 };
        let wall = distribution(
            rs.iter()
                .map(|r| u(&r["result"]["wall_ns"]) as f64 / 1e6 / divisor)
                .collect(),
        );
        let ops = distribution(
            rs.iter()
                .map(|r| {
                    let c = &r["result"]["group_ops"];
                    (u(&c["adds"]) + u(&c["doubles"])) as f64 / divisor
                })
                .collect(),
        );
        let recovered = rs
            .iter()
            .filter(|r| r["result"]["verified"] == true)
            .count();
        let mut reasons: BTreeMap<String, u64> = BTreeMap::new();
        for r in rs {
            if let Some(s) = r["result"]["detail"]["reason"].as_str() {
                *reasons.entry(s.to_owned()).or_default() += 1;
            }
        }
        let mut entry = json!({"key":key,"n":rs.len(),"recovered":if scalar {Value::Null}else{json!(recovered)},"wall_ms_L0_unadmitted":wall,"native_group_additions_plus_doublings":ops,"reasons":reasons,"native_field_ops_per_scalar_or_solve":{}});
        for field in ["muls", "sqrs", "invs"] {
            entry["native_field_ops_per_scalar_or_solve"][field] = distribution(
                rs.iter()
                    .map(|r| u(&r["result"]["field_ops"][field]) as f64 / divisor)
                    .collect(),
            );
        }
        if key.contains("ic.") {
            for name in ["trials", "relations", "rank", "factor_base_size"] {
                entry[name] = distribution(
                    rs.iter()
                        .map(|r| u(&r["result"]["detail"][name]) as f64)
                        .collect(),
                );
            }
        }
        writeln!(
            csv,
            "{key},{},{recovered},{},{},{},{}",
            rs.len(),
            wall["q1"],
            wall["median"],
            wall["q3"],
            ops["median"]
        )
        .unwrap();
        summaries.push(entry);
    }
    // Pair only the same round/target/method or scalar. Include exhausted IC calls.
    type PairedRows<'a> = BTreeMap<String, BTreeMap<(u64, u64), [Option<&'a Value>; 3]>>;
    let mut paired: PairedRows<'_> = BTreeMap::new();
    for r in &main {
        let key = if r["kind"] == "solve" {
            format!("solve/{}", r["method"].as_str().unwrap())
        } else {
            format!("scalar/{}", u(&r["result"]["scalar"]))
        };
        paired
            .entry(key)
            .or_default()
            .entry((u(&r["round"]), u(&r["target"])))
            .or_insert([None; 3])[u(&r["model"]) as usize] = Some(r);
    }
    let mut ratios = Vec::new();
    for (key, pairs) in paired {
        assert_eq!(pairs.len(), 192);
        for other in [1, 2] {
            let mut times = Vec::new();
            let mut operations = Vec::new();
            for rs in pairs.values() {
                let a = rs[0].unwrap();
                let b = rs[other].unwrap();
                times.push(u(&b["result"]["wall_ns"]) as f64 / u(&a["result"]["wall_ns"]) as f64);
                let count = |r: &Value| {
                    let c = &r["result"]["group_ops"];
                    u(&c["adds"]) + u(&c["doubles"])
                };
                if count(a) > 0 {
                    operations.push(count(b) as f64 / count(a) as f64);
                } else {
                    assert_eq!(count(b), 0);
                }
            }
            ratios.push(json!({"key":key,"numerator_model":other,"denominator_model":0,"wall_ratio_L0_unadmitted":distribution(times),"native_group_count_ratio":if operations.is_empty(){Value::Null}else{distribution(operations)},"zero_denominator_group_count_note":"Ratios of zero native group counts are undefined; absolute counts remain in groups"}));
        }
    }
    let solves: Vec<_> = rows.iter().filter(|r| r["kind"] == "solve").collect();
    let recovered = solves
        .iter()
        .filter(|r| r["result"]["verified"] == true)
        .count();
    let scalar_batches = rows.iter().filter(|r| r["kind"] == "scalar").count();
    write(
        out.join("summary.json"),
        &json!({"schema":"conductor.endpoint-analysis/v1","scope":"descriptive L0 observations; no high-fidelity timing, complete bit-work or conductor-causal speed claim","raw_rows":rows.len(),"main_measured_rows":main.len(),"total_solver_calls_including_warmup_AA":solves.len(),"native_recovered_including_warmup_AA":recovered,"scalar_batches_including_warmup":scalar_batches,"scalar_multiplications_including_warmup":scalar_batches*64,"quantiles":"linear interpolation at p*(n-1); main rounds1..6 only; warmup and AA excluded","models":["maximal","nonmaximal","maximal_iso2"],"groups":summaries,"paired_ratios":ratios}),
    );
}
