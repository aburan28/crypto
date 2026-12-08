//! Post-hoc per-case Callgrind profiles for the fixed tensor loop-order panel.
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::Path,
    process::Command,
};
const FIXTURE_HASH: &str = "f524523846a82d694c4f9b743924353fc869b8fc48f9531eb4a198f4e13c48ff";
const REFERENCE_HASH: &str = "dbcb7f43adf6252045f0766ce20dc97e4f3f6395ec1061278fbdfbbeb1fa885e";
const BINARY_HASH: &str = "97b3fdd5817b69db9e7022f5ff887c48cddf76cc03fc626fb8545b93e1b39387";
const BASELINE_SYMBOL: &str = "split_domain_axis_bench::baseline::basis";
const CANDIDATE_SYMBOL: &str = "split_domain_axis_bench::axis_reorder::basis";
#[derive(Clone, Debug, PartialEq, Eq)]
struct Expected {
    points: String,
    digest: String,
}
fn hash(data: &[u8]) -> String {
    format!("{:x}", Sha256::digest(data))
}
fn reference(data: &str) -> BTreeMap<String, Expected> {
    let mut out = BTreeMap::new();
    let mut lines = data.lines();
    assert_eq!(
        lines.next(),
        Some("kind,seed,trial,solver,wall_ns,points,basis_sha256")
    );
    for line in lines {
        let f: Vec<_> = line.split(',').collect();
        assert_eq!(f.len(), 7);
        assert_eq!((f[0], f[2], f[3], f[4]), ("verified", "0", "both", "0"));
        f[1].parse::<u64>().unwrap();
        f[5].parse::<usize>().unwrap();
        assert!(f[6].len() == 64 && f[6].bytes().all(|b| b.is_ascii_hexdigit()));
        assert!(out
            .insert(
                f[1].into(),
                Expected {
                    points: f[5].into(),
                    digest: f[6].into()
                }
            )
            .is_none());
    }
    assert_eq!(out.len(), 20);
    out
}
fn check_csv(data: &str, seed: &str, expected: &Expected) {
    let mut lines = data.lines();
    assert_eq!(
        lines.next(),
        Some("kind,seed,trial,solver,wall_ns,points,basis_sha256")
    );
    let mut verified = false;
    let mut samples = BTreeSet::new();
    for line in lines {
        let f: Vec<_> = line.split(',').collect();
        assert_eq!(f.len(), 7);
        assert_eq!(f[1], seed);
        assert_eq!(f[5], expected.points);
        assert_eq!(f[6], expected.digest);
        match f[0] {
            "verified" => {
                assert!(!verified);
                assert_eq!((f[2], f[3], f[4]), ("0", "both", "0"));
                verified = true;
            }
            "sample" => {
                let trial: u32 = f[2].parse().unwrap();
                assert!(trial <= 9);
                assert!(["baseline", "candidate"].contains(&f[3]));
                f[4].parse::<u128>().unwrap();
                assert!(samples.insert((trial, f[3].to_owned())));
            }
            _ => panic!("unknown CSV row"),
        }
    }
    assert!(verified);
    assert_eq!(samples.len(), 20);
    for trial in 0..=9 {
        for name in ["baseline", "candidate"] {
            assert!(samples.contains(&(trial, name.to_owned())));
        }
    }
}
fn count(data: &str, symbol: &str) -> u64 {
    assert!(data.lines().any(|line| line == "events: Ir"));
    assert!(data.lines().any(
        |line| (line.starts_with("fn=") || line.starts_with("cfn=")) && line.ends_with(symbol)
    ));
    let values: Vec<u64> = data
        .lines()
        .filter_map(|line| line.strip_prefix("summary: "))
        .map(|v| v.trim().parse().unwrap())
        .collect();
    assert_eq!(values.len(), 1);
    assert!(values[0] > 0);
    values[0]
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert_eq!(
        args.len(),
        7,
        "usage: profile FIXTURES REFERENCE BINARY VALGRIND VALGRIND_LIB RUN_DIR"
    );
    let fixtures = fs::read(&args[1]).expect("fixture");
    assert_eq!(hash(&fixtures), FIXTURE_HASH);
    let ref_bytes = fs::read(&args[2]).expect("reference");
    assert_eq!(hash(&ref_bytes), REFERENCE_HASH);
    let expected = reference(std::str::from_utf8(&ref_bytes).unwrap());
    let binary = Path::new(&args[3]);
    assert!(binary.is_absolute());
    assert_eq!(hash(&fs::read(binary).expect("binary")), BINARY_HASH);
    let root = Path::new(&args[6]);
    let cases = root.join("cases");
    fs::create_dir(&cases).expect("new cases directory");
    let fixture_text = std::str::from_utf8(&fixtures).unwrap();
    let mut seen = BTreeSet::new();
    println!("seed,prime,width,points,baseline_ir,candidate_ir,baseline_aa_ir,candidate_over_baseline,basis_sha256");
    for (index, line) in fixture_text.lines().enumerate() {
        let f: Vec<_> = line.split('\t').collect();
        assert_eq!(f.len(), 5);
        assert!(seen.insert(f[0].to_owned()));
        let exp = expected.get(f[0]).expect("unknown seed");
        let width = f[3].split(';').next().unwrap().split(',').count();
        let path = cases.join(format!("case-{index:02}.tsv"));
        let fixture = format!("{line}\n");
        fs::write(&path, &fixture).unwrap();
        let fixture_hash = hash(fixture.as_bytes());
        let mut counts = [0u64; 3];
        for (i, arm) in ["baseline", "candidate", "baseline-aa"].iter().enumerate() {
            let output = cases.join(format!("case-{index:02}-{arm}.callgrind"));
            let toggle = if i == 1 {
                "--toggle-collect=*axis_reorder::basis"
            } else {
                "--toggle-collect=*baseline::basis"
            };
            let result = Command::new(&args[4])
                .env("VALGRIND_LIB", &args[5])
                .env("RAYON_NUM_THREADS", "1")
                .args(["--tool=callgrind", "--collect-atstart=no", toggle])
                .arg(format!("--callgrind-out-file={}", output.display()))
                .arg(binary)
                .arg("9")
                .arg(&path)
                .output()
                .expect("run Callgrind");
            fs::write(
                cases.join(format!("case-{index:02}-{arm}.csv")),
                &result.stdout,
            )
            .unwrap();
            fs::write(
                cases.join(format!("case-{index:02}-{arm}.log")),
                &result.stderr,
            )
            .unwrap();
            assert!(result.status.success(), "case {index} {arm} failed");
            check_csv(std::str::from_utf8(&result.stdout).unwrap(), f[0], exp);
            assert!(std::str::from_utf8(&result.stderr)
                .unwrap()
                .lines()
                .any(|l| l == format!("fixture_sha256={fixture_hash}")));
            let symbol = if i == 1 {
                CANDIDATE_SYMBOL
            } else {
                BASELINE_SYMBOL
            };
            counts[i] = count(&fs::read_to_string(output).unwrap(), symbol);
        }
        assert_eq!(counts[0], counts[2], "A/A mismatch case {index}");
        println!(
            "{},{},{},{},{},{},{},{:.9},{}",
            f[0],
            f[2],
            width,
            exp.points,
            counts[0],
            counts[1],
            counts[2],
            counts[1] as f64 / counts[0] as f64,
            exp.digest
        );
    }
    assert_eq!(seen.len(), 20);
    assert_eq!(seen, expected.keys().cloned().collect());
    assert_eq!(hash(&fs::read(binary).expect("binary after")), BINARY_HASH);
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn callgrind_parser_accepts_target() {
        assert_eq!(
            count(
                "events: Ir\nsummary: 42\nfn=(1) target::basis\n",
                "target::basis"
            ),
            42
        );
    }
    #[test]
    #[should_panic]
    fn callgrind_parser_rejects_wrong_event() {
        count(
            "events: Dr\nsummary: 42\nfn=(1) target::basis\n",
            "target::basis",
        );
    }
    #[test]
    #[should_panic]
    fn csv_parser_rejects_missing_samples() {
        let e = Expected {
            points: "1".into(),
            digest: "a".repeat(64),
        };
        let s = format!(
            "kind,seed,trial,solver,wall_ns,points,basis_sha256\nverified,1,0,both,0,1,{}\n",
            e.digest
        );
        check_csv(&s, "1", &e);
    }
}
