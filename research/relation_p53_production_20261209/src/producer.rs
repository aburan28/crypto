//! Execute both complete producers; no imported answer is used to construct rows.
use serde_json::{json, Value};
use std::{collections::BTreeMap, fs, io::Write, path::Path};

const FORMS: [&str; 6] = [
    "compact-sparse",
    "compact-dag",
    "packed-sparse",
    "packed-dag",
    "flat-sparse",
    "flat-dag",
];
const KERNELS: [&str; 3] = ["frontier103", "products231", "batch487"];

pub struct Compared {
    pub wires: BTreeMap<String, Vec<u8>>,
    pub records: Vec<Value>,
}

pub fn config_key(c: &Value) -> Result<String, String> {
    let p = c["prime"].as_u64().ok_or("producer prime")?;
    let n = c["n"].as_u64().ok_or("producer n")?;
    let form = c["form"].as_str().ok_or("producer form")?;
    let kernel = c["kernel"].as_str().ok_or("producer kernel")?;
    if ![2147483647, 9007199254740881].contains(&p)
        || ![3, 4, 6].contains(&n)
        || !FORMS.contains(&form)
        || !KERNELS.contains(&kernel)
    {
        return Err("producer roster".into());
    }
    Ok(format!("p{p}-n{n}-{form}-{kernel}"))
}

macro_rules! produce {
    ($producer:ident, $input:expr, $form:expr, $kernel:expr) => {{
        let system: $producer::System =
            serde_json::from_slice($input).map_err(|e| e.to_string())?;
        let kernel = match $kernel {
            "frontier103" => $producer::replay::NativeKernels::BothUpdatesFrontier,
            "products231" => $producer::replay::NativeKernels::FrontierPackedProducts,
            "batch487" => $producer::replay::NativeKernels::FrontierPackedBatch,
            _ => return Err("producer kernel".into()),
        };
        $producer::reset_counters();
        let result = match $form {
            "compact-sparse" => {
                $producer::replay::produce_native_for_packed(&system, "compact-sparse", kernel)
            }
            "compact-dag" => $producer::replay::produce_compact_dag_for_packed(&system, kernel),
            "packed-sparse" => $producer::packed_constructor::produce_sparse(&system, kernel),
            "packed-dag" => $producer::packed_constructor::produce_dag(&system, kernel),
            "flat-sparse" => $producer::flat_constructor::produce_sparse(&system, kernel),
            "flat-dag" => $producer::flat_constructor::produce_dag(&system, kernel),
            _ => return Err("producer form".into()),
        };
        let counters = serde_json::to_value($producer::counters()).map_err(|e| e.to_string())?;
        let (wire, constructor) = result?;
        (wire, constructor, counters)
    }};
}

fn artifact(root: &Path, name: &str, bytes: &[u8]) -> Result<(), String> {
    if bytes.len() > 16 * 1024 * 1024 {
        return Err("artifact byte cap".into());
    }
    let mut f = fs::OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(root.join(name))
        .map_err(|e| e.to_string())?;
    f.write_all(bytes)
        .and_then(|_| f.sync_all())
        .map_err(|e| e.to_string())
}

pub fn compare_all(study: &Path, cases: &[Value]) -> Result<Compared, String> {
    let corpus = Path::new("research/relation_lazy_reduction_20261209/inputs");
    let mut configurations = BTreeMap::new();
    for c in cases {
        let key = config_key(c)?;
        let input = super::read(
            &corpus
                .join(c["id"].as_str().ok_or("id")?)
                .join("original.json"),
        )?;
        if Some(super::hash(&input).as_str()) != c["files"]["original.json"].as_str() {
            return Err("producer input pin".into());
        }
        if let Some((_, previous)) = configurations.insert(key, (c, input.clone())) {
            if previous != input {
                return Err("producer input consistency".into());
            }
        }
    }
    if configurations.len() != 108 {
        return Err("producer configuration count".into());
    }
    let mut wires = BTreeMap::new();
    let mut records = vec![];
    for (key, (c, input)) in configurations {
        let form = c["form"].as_str().ok_or("form")?;
        let kernel = c["kernel"].as_str().ok_or("kernel")?;
        let old = produce!(baseline_producer, &input, form, kernel);
        let new = produce!(candidate_producer, &input, form, kernel);
        let actual = produce!(production_producer, &input, form, kernel);
        if old != new || old != actual {
            return Err(format!("{key}: full wire/constructor/counter mismatch"));
        }
        if old.2["modular_products"].as_u64().unwrap_or(0) == 0 {
            return Err("missing actual product accounting".into());
        }
        let dir = study
            .join("data")
            .join(if cfg!(feature = "production-p53") {
                "on"
            } else {
                "off"
            })
            .join(&key);
        fs::create_dir(&dir).map_err(|e| e.to_string())?;
        artifact(&dir, "original.json", &input)?;
        artifact(&dir, "baseline-proof.json", &old.0)?;
        artifact(&dir, "candidate-proof.json", &new.0)?;
        artifact(
            &dir,
            "baseline-constructor.json",
            &serde_json::to_vec(&old.1).unwrap(),
        )?;
        artifact(
            &dir,
            "candidate-constructor.json",
            &serde_json::to_vec(&new.1).unwrap(),
        )?;
        artifact(
            &dir,
            "baseline-counters.json",
            &serde_json::to_vec(&old.2).unwrap(),
        )?;
        artifact(
            &dir,
            "candidate-counters.json",
            &serde_json::to_vec(&new.2).unwrap(),
        )?;
        records.push(json!({"configuration":key,"input_sha256":super::hash(&input),"proof_sha256":super::hash(&new.0),"complete_wire_constructor_and_all_counters_equal":true,"counters":new.2,"native_root_check_executed":false}));
        artifact(&dir, "production-proof.json", &actual.0)?;
        artifact(
            &dir,
            "production-constructor.json",
            &serde_json::to_vec(&actual.1).unwrap(),
        )?;
        artifact(
            &dir,
            "production-counters.json",
            &serde_json::to_vec(&actual.2).unwrap(),
        )?;
        wires.insert(key, actual.0);
    }
    Ok(Compared { wires, records })
}
