//! Analyze one predeclared local paired timing panel only after isolation checks.
use serde_json::Value;
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::Path,
};
const FIXTURE_HASH: &str = "b2a3266f5fd866ae0a6e1452f7810c5944e882c24940ea120b0d44ddfbbb4012";
const REFERENCE_HASH: &str = "24ec3c767e5c76fc183df1ea7295da24c5b74159e48005a0b16378c7fae4eef4";
const BINARY_HASH: &str = "0823a1e66bd84e16c94551f713c16ed53d81b244028fae3fec9dd16ff073e305";
const AXIS_FIXTURE_HASH: &str = "f524523846a82d694c4f9b743924353fc869b8fc48f9531eb4a198f4e13c48ff";
const AXIS_REFERENCE_HASH: &str =
    "dbcb7f43adf6252045f0766ce20dc97e4f3f6395ec1061278fbdfbbeb1fa885e";
const AXIS_BINARY_HASH: &str = "97b3fdd5817b69db9e7022f5ff887c48cddf76cc03fc626fb8545b93e1b39387";
struct Pins<'a> {
    fixture: &'a str,
    reference: &'a str,
    binary: &'a str,
}
#[derive(Clone, Debug, PartialEq, Eq)]
struct Basis {
    points: String,
    digest: String,
}
#[derive(Default)]
struct Run {
    verified: BTreeMap<String, Basis>,
    samples: BTreeMap<(String, u32, String), u128>,
}
fn hash(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}
fn parse_csv(data: &str, names: [&str; 2], with_samples: bool) -> Result<Run, String> {
    let mut lines = data.lines();
    if lines.next() != Some("kind,seed,trial,solver,wall_ns,points,basis_sha256") {
        return Err("CSV header".into());
    }
    let mut out = Run::default();
    let mut sample_basis = BTreeMap::new();
    for line in lines {
        let f: Vec<_> = line.split(',').collect();
        if f.len() != 7 {
            return Err("CSV columns".into());
        }
        if f[6].len() != 64 || !f[6].bytes().all(|b| b.is_ascii_hexdigit()) {
            return Err("digest format".into());
        }
        f[1].parse::<u64>().map_err(|_| "seed")?;
        f[5].parse::<usize>().map_err(|_| "point count")?;
        let basis = Basis {
            points: f[5].into(),
            digest: f[6].into(),
        };
        match f[0] {
            "verified" => {
                if f[2] != "0"
                    || f[3] != "both"
                    || f[4] != "0"
                    || out.verified.insert(f[1].into(), basis).is_some()
                {
                    return Err("verified row".into());
                }
            }
            "sample" if with_samples => {
                let trial: u32 = f[2].parse().map_err(|_| "trial")?;
                let ns: u128 = f[4].parse().map_err(|_| "wall ns")?;
                if trial > 9 || ns == 0 || !names.contains(&f[3]) {
                    return Err("sample value".into());
                }
                let key = (f[1].to_owned(), trial, f[3].to_owned());
                if out.samples.insert(key.clone(), ns).is_some() {
                    return Err("duplicate sample".into());
                }
                sample_basis.insert(key, basis);
            }
            _ => return Err("unexpected row".into()),
        }
    }
    if out.verified.len() != 20 {
        return Err("verified case count".into());
    }
    if with_samples {
        if out.samples.len() != 400 {
            return Err("sample count".into());
        }
        for (seed, basis) in &out.verified {
            for trial in 0..=9 {
                for arm in names {
                    let key = (seed.clone(), trial, arm.to_owned());
                    if sample_basis.get(&key) != Some(basis) {
                        return Err("missing sample or changed basis".into());
                    }
                }
            }
        }
    } else if !out.samples.is_empty() {
        return Err("reference samples".into());
    }
    Ok(out)
}
fn parse_isolation(data: &str, arm: &str, fixture: &str) -> Result<(Value, String), String> {
    let mut lines = data.lines();
    let line = lines.next().ok_or("empty isolation")?;
    if lines.next().is_some() {
        return Err("expected one isolation record".into());
    }
    let v: Value = serde_json::from_str(line).map_err(|_| "isolation JSON")?;
    if v["schema"] != "isolated-bench/1"
        || v["mode"] != "run"
        || v["run"]["exit_status"] != 0
        || v["run"]["contended"] != false
    {
        return Err("isolation failed or contended".into());
    }
    let settle = v["preflight"]["settle"]["seconds"]
        .as_f64()
        .ok_or("settle duration")?;
    let pre_other = v["preflight"]["settle"]["other_cpu_seconds"]
        .as_f64()
        .ok_or("preflight load")?;
    let wall = v["run"]["wall_seconds"].as_f64().ok_or("run duration")?;
    let run_other = v["run"]["other_cpu_seconds"].as_f64().ok_or("run load")?;
    if settle < 3.0
        || pre_other < 0.0
        || pre_other > 0.1 * settle
        || wall <= 0.0
        || run_other < 0.0
        || run_other > 0.1 * wall
    {
        return Err("isolation load outside protocol".into());
    }
    for stage in [
        &v["preflight"]["conditions"],
        &v["run"]["before"],
        &v["run"]["after"],
    ] {
        for resource in ["psi_cpu", "psi_memory"] {
            let value = stage[resource]["some"]["avg10"]
                .as_f64()
                .ok_or("missing PSI")?;
            if !(0.0..=5.0).contains(&value) {
                return Err("PSI outside protocol".into());
            }
        }
    }
    if v["host"]["cpu_model"]
        .as_str()
        .filter(|s| !s.is_empty())
        .is_none()
    {
        return Err("missing host identity".into());
    }
    if !v["left_on_reserved"]["user_threads"]
        .as_array()
        .ok_or("user thread evidence")?
        .is_empty()
    {
        return Err("user thread left on reserved CPUs".into());
    }
    let cpus = v["reserved_cpus"].as_array().ok_or("reserved CPUs")?;
    if cpus != &[Value::from(20), Value::from(52)] || v["run"]["cpus"] != v["reserved_cpus"] {
        return Err("CPU reservation mismatch".into());
    }
    let cmd = v["run"]["command"].as_array().ok_or("command")?;
    if cmd.len() != 5
        || cmd[0] != "env"
        || cmd[1] != "RAYON_NUM_THREADS=1"
        || cmd[3] != arm
        || cmd[4] != fixture
    {
        return Err("unexpected command".into());
    }
    let bin = cmd[2].as_str().ok_or("binary")?.to_owned();
    if !Path::new(&bin).is_absolute() {
        return Err("binary path is not absolute".into());
    }
    Ok((v, bin))
}
fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    assert!(!v.is_empty() && v.len() % 2 == 1);
    v[v.len() / 2]
}
fn sample(run: &Run, seed: &str, trial: u32, arm: &str) -> u128 {
    *run.samples
        .get(&(seed.to_owned(), trial, arm.to_owned()))
        .unwrap()
}
fn analyze(
    fixture_path: &str,
    reference_path: &str,
    dir: &Path,
    axis: bool,
) -> Result<String, String> {
    let pins = if axis {
        Pins {
            fixture: AXIS_FIXTURE_HASH,
            reference: AXIS_REFERENCE_HASH,
            binary: AXIS_BINARY_HASH,
        }
    } else {
        Pins {
            fixture: FIXTURE_HASH,
            reference: REFERENCE_HASH,
            binary: BINARY_HASH,
        }
    };
    analyze_with_pins(fixture_path, reference_path, dir, &pins)
}
fn analyze_with_pins(
    fixture_path: &str,
    reference_path: &str,
    dir: &Path,
    pins: &Pins<'_>,
) -> Result<String, String> {
    let fixture = fs::read(fixture_path).map_err(|e| e.to_string())?;
    let fixture_hash = hash(&fixture);
    if fixture_hash != pins.fixture {
        return Err("fixture is not the frozen panel".into());
    }
    let fixture_text = std::str::from_utf8(&fixture).map_err(|_| "fixture utf8")?;
    let mut specs = BTreeMap::new();
    for line in fixture_text.lines() {
        let f: Vec<_> = line.split('\t').collect();
        if f.len() != 5 {
            return Err("fixture columns".into());
        }
        f[0].parse::<u64>().map_err(|_| "fixture seed")?;
        f[2].parse::<u64>().map_err(|_| "fixture prime")?;
        let widths = f[3]
            .split(';')
            .map(|s| s.split(',').count().to_string())
            .collect::<Vec<_>>()
            .join("x");
        if specs
            .insert(f[0].to_owned(), (f[2].to_owned(), widths))
            .is_some()
        {
            return Err("duplicate fixture".into());
        }
    }
    if specs.len() != 20 {
        return Err("fixture count".into());
    }
    let reference_data = fs::read(reference_path).map_err(|e| e.to_string())?;
    if hash(&reference_data) != pins.reference {
        return Err("reference digest file changed".into());
    }
    let reference = parse_csv(
        std::str::from_utf8(&reference_data).map_err(|_| "reference UTF-8")?,
        ["baseline", "candidate"],
        false,
    )?;
    if specs.keys().collect::<BTreeSet<_>>() != reference.verified.keys().collect::<BTreeSet<_>>() {
        return Err("reference seed mismatch".into());
    }
    let mut runs = Vec::new();
    let mut binary = None;
    let mut host = None;
    let mut cpus = None;
    let mut last_start = 0.0;
    for (name, arg, names) in [
        ("before", "--aa", ["baseline", "baseline_aa"]),
        ("ab", "9", ["baseline", "candidate"]),
        ("after", "--aa", ["baseline", "baseline_aa"]),
    ] {
        let isolation = fs::read_to_string(dir.join(format!("{name}.isolation.jsonl")))
            .map_err(|e| e.to_string())?;
        let (iso, bin) = parse_isolation(&isolation, arg, fixture_path)?;
        let start = iso["preflight"]["conditions"]["unix_time"]
            .as_f64()
            .ok_or("preflight time")?;
        if start <= last_start {
            return Err("runs are out of order".into());
        }
        last_start = start;
        if let Some(old) = &binary {
            if old != &bin {
                return Err("different binary paths".into());
            }
        } else {
            binary = Some(bin);
        }
        if let Some(old) = &host {
            if old != &iso["host"] {
                return Err("different hosts".into());
            }
        } else {
            host = Some(iso["host"].clone());
        }
        if let Some(old) = &cpus {
            if old != &iso["reserved_cpus"] {
                return Err("different CPUs".into());
            }
        } else {
            cpus = Some(iso["reserved_cpus"].clone());
        }
        let log = fs::read_to_string(dir.join(format!("{name}.log"))).map_err(|e| e.to_string())?;
        if log
            .lines()
            .filter(|line| line.starts_with("fixture_sha256="))
            .collect::<Vec<_>>()
            != vec![format!("fixture_sha256={fixture_hash}")]
        {
            return Err("fixture hash in log".into());
        }
        let data =
            fs::read_to_string(dir.join(format!("{name}.csv"))).map_err(|e| e.to_string())?;
        let run = parse_csv(&data, names, true)?;
        if run.verified != reference.verified {
            return Err("basis digest mismatch".into());
        }
        runs.push(run);
    }
    let binary = binary.ok_or("binary")?;
    let binary_hash = hash(&fs::read(binary).map_err(|e| e.to_string())?);
    if binary_hash != pins.binary {
        return Err("benchmark binary changed".into());
    }
    for name in ["binary-before.sha256", "binary-after.sha256"] {
        if fs::read_to_string(dir.join(name))
            .map_err(|e| e.to_string())?
            .trim()
            != pins.binary
        {
            return Err("missing or mismatched binary pin".into());
        }
    }
    let mut out=format!("# fixture_sha256={fixture_hash},binary_sha256={binary_hash}\nseed,prime,widths,points,baseline_median_ns,baseline_min_ns,candidate_median_ns,candidate_min_ns,paired_candidate_over_baseline_median,aa_ratio_min,aa_ratio_max,within_observed_aa_range\n");
    for (seed, (p, width)) in specs {
        let mut base = Vec::new();
        let mut cand = Vec::new();
        let mut ratios = Vec::new();
        let mut aa = Vec::new();
        for trial in 1..=9 {
            let b = sample(&runs[1], &seed, trial, "baseline");
            let c = sample(&runs[1], &seed, trial, "candidate");
            base.push(b);
            cand.push(c);
            ratios.push(c as f64 / b as f64);
            for i in [0, 2] {
                aa.push(
                    sample(&runs[i], &seed, trial, "baseline_aa") as f64
                        / sample(&runs[i], &seed, trial, "baseline") as f64,
                );
            }
        }
        base.sort();
        cand.sort();
        aa.sort_by(f64::total_cmp);
        let med = median(ratios);
        let lo = aa[0];
        let hi = *aa.last().unwrap();
        out.push_str(&format!(
            "{seed},{p},{width},{},{},{},{},{},{med:.9},{lo:.9},{hi:.9},{}\n",
            reference.verified[&seed].points,
            base[4],
            base[0],
            cand[4],
            cand[0],
            med >= lo && med <= hi
        ));
    }
    Ok(out)
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    let axis = a.get(1).is_some_and(|arg| arg == "--axis");
    let offset = usize::from(axis);
    if a.len() != 4 + offset {
        eprintln!("usage: analyze [--axis] FIXTURE.tsv REFERENCE.csv RUN_DIR");
        std::process::exit(2);
    }
    match analyze(
        &a[1 + offset],
        &a[2 + offset],
        Path::new(&a[3 + offset]),
        axis,
    ) {
        Ok(out) => print!("{out}"),
        Err(e) => {
            eprintln!("analysis refused: {e}");
            std::process::exit(1);
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    fn isolation() -> Value {
        serde_json::json!({
            "schema":"isolated-bench/1", "mode":"run", "host":{"cpu_model":"test"},
            "reserved_cpus":[20,52], "left_on_reserved":{"user_threads":[]},
            "preflight":{"settle":{"seconds":3.0,"other_cpu_seconds":0.0},"conditions":{"psi_cpu":{"some":{"avg10":0.0}},"psi_memory":{"some":{"avg10":0.0}}}},
            "run":{"exit_status":0,"contended":false,"cpus":[20,52],"wall_seconds":1.0,"other_cpu_seconds":0.0,
                "before":{"psi_cpu":{"some":{"avg10":0.0}},"psi_memory":{"some":{"avg10":0.0}}},
                "after":{"psi_cpu":{"some":{"avg10":0.0}},"psi_memory":{"some":{"avg10":0.0}}},
                "command":["env","RAYON_NUM_THREADS=1","/tmp/bench","9","fixture"]}
        })
    }
    fn panel(second_arm: &str) -> String {
        let digest = "a".repeat(64);
        let mut csv = String::from("kind,seed,trial,solver,wall_ns,points,basis_sha256\n");
        for seed in 0..20 {
            csv.push_str(&format!("verified,{seed},0,both,0,6,{digest}\n"));
            for trial in 0..=9 {
                for arm in ["baseline", second_arm] {
                    csv.push_str(&format!("sample,{seed},{trial},{arm},100,6,{digest}\n"));
                }
            }
        }
        csv
    }
    #[test]
    fn median_sorts_and_keeps_center() {
        assert_eq!(median(vec![8.0, 1.0, 4.0, 2.0, 3.0]), 3.0);
    }
    #[test]
    fn rejects_contended_or_missing_evidence() {
        assert!(parse_isolation("{}", "9", "fixture").is_err());
        assert!(parse_isolation("{\"schema\":\"isolated-bench/1\",\"mode\":\"run\",\"run\":{\"exit_status\":0,\"contended\":true}}","9","fixture").is_err());
    }
    #[test]
    fn rejects_unexpected_csv() {
        assert!(parse_csv("wrong\n", ["baseline", "candidate"], true).is_err());
    }
    #[test]
    fn validates_sample_coverage_and_digest() {
        let csv = panel("candidate");
        assert!(parse_csv(&csv, ["baseline", "candidate"], true).is_ok());
        let missing = csv.replacen(
            "sample,0,0,baseline,100,6,",
            "sample,0,1,baseline,100,6,",
            1,
        );
        assert!(parse_csv(&missing, ["baseline", "candidate"], true).is_err());
        let changed = csv.replacen(
            "sample,0,0,baseline,100,6,",
            "sample,0,0,baseline,100,7,",
            1,
        );
        assert!(parse_csv(&changed, ["baseline", "candidate"], true).is_err());
    }
    #[test]
    fn validates_isolation_without_trusting_its_contended_flag() {
        let ok = isolation();
        assert!(parse_isolation(&ok.to_string(), "9", "fixture").is_ok());
        let mut busy = ok.clone();
        busy["run"]["other_cpu_seconds"] = serde_json::json!(0.2);
        assert!(parse_isolation(&busy.to_string(), "9", "fixture").is_err());
        let mut pre = ok.clone();
        pre["preflight"]["settle"]["other_cpu_seconds"] = serde_json::json!(0.4);
        assert!(parse_isolation(&pre.to_string(), "9", "fixture").is_err());
        let mut threads = ok.clone();
        threads["left_on_reserved"]["user_threads"] = serde_json::json!(["intruder"]);
        assert!(parse_isolation(&threads.to_string(), "9", "fixture").is_err());
        let mut pressure = ok.clone();
        pressure["run"]["after"]["psi_memory"]["some"]["avg10"] = serde_json::json!(6.0);
        assert!(parse_isolation(&pressure.to_string(), "9", "fixture").is_err());
        let mut threads_arg = ok;
        threads_arg["run"]["command"][1] = serde_json::json!("RAYON_NUM_THREADS=2");
        assert!(parse_isolation(&threads_arg.to_string(), "9", "fixture").is_err());
    }
    #[test]
    fn synthetic_end_to_end_refuses_contended_replay() {
        let nonce = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let dir = std::env::temp_dir().join(format!(
            "summation-synthetic-{}-{nonce}",
            std::process::id()
        ));
        fs::create_dir(&dir).unwrap();
        let fixture: String = (0..20)
            .map(|seed| format!("{seed}\tfresh\t101\t0,1;0,1;0,1\t0,0,0:1\n"))
            .collect();
        let fixture_path = dir.join("fixture.tsv");
        fs::write(&fixture_path, &fixture).unwrap();
        let fixture_str = fixture_path.to_str().unwrap();
        let csv = panel("candidate");
        let mut reference = String::from("kind,seed,trial,solver,wall_ns,points,basis_sha256\n");
        for line in csv.lines().filter(|line| line.starts_with("verified,")) {
            reference.push_str(line);
            reference.push('\n');
        }
        let reference_path = dir.join("reference.csv");
        fs::write(&reference_path, &reference).unwrap();
        let binary_path = dir.join("fake-binary");
        fs::write(&binary_path, b"synthetic fixture, never executed").unwrap();
        let fixture_hash = hash(fixture.as_bytes());
        let reference_hash = hash(reference.as_bytes());
        let binary_hash = hash(&fs::read(&binary_path).unwrap());
        let pins = Pins {
            fixture: &fixture_hash,
            reference: &reference_hash,
            binary: &binary_hash,
        };
        for file in ["binary-before.sha256", "binary-after.sha256"] {
            fs::write(dir.join(file), &binary_hash).unwrap();
        }
        for (index, (name, arg, arm)) in [
            ("before", "--aa", "baseline_aa"),
            ("ab", "9", "candidate"),
            ("after", "--aa", "baseline_aa"),
        ]
        .into_iter()
        .enumerate()
        {
            let mut iso = isolation();
            iso["preflight"]["conditions"]["unix_time"] = serde_json::json!(index + 1);
            iso["run"]["command"][2] = serde_json::json!(binary_path.to_str().unwrap());
            iso["run"]["command"][3] = serde_json::json!(arg);
            iso["run"]["command"][4] = serde_json::json!(fixture_str);
            fs::write(dir.join(format!("{name}.isolation.jsonl")), iso.to_string()).unwrap();
            fs::write(
                dir.join(format!("{name}.log")),
                format!("fixture_sha256={fixture_hash}\n"),
            )
            .unwrap();
            fs::write(dir.join(format!("{name}.csv")), panel(arm)).unwrap();
        }
        let output =
            analyze_with_pins(fixture_str, reference_path.to_str().unwrap(), &dir, &pins).unwrap();
        assert_eq!(output.lines().count(), 22);
        assert!(output.lines().skip(2).all(|line| line.ends_with(",true")));
        assert!(analyze(fixture_str, reference_path.to_str().unwrap(), &dir, false).is_err());
        assert!(analyze(fixture_str, reference_path.to_str().unwrap(), &dir, true).is_err());
        let bad_path = dir.join("ab.isolation.jsonl");
        let mut bad: Value = serde_json::from_str(&fs::read_to_string(&bad_path).unwrap()).unwrap();
        bad["run"]["contended"] = serde_json::json!(true);
        fs::write(bad_path, bad.to_string()).unwrap();
        assert!(
            analyze_with_pins(fixture_str, reference_path.to_str().unwrap(), &dir, &pins).is_err()
        );
        fs::remove_dir_all(dir).unwrap();
    }
}
