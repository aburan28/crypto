//! Compare cache behavior of three tensor contraction loop orders.
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::Path,
    process::Command,
};
const FIXTURE_HASH: &str = "4f2a77aa4998cd0e423aa491e7dc5a1a818f71ad849fa4ddc26979dbe55a49ba";
const BINARY_HASH: &str = "4ed0b04b02e585dd2b758aa106e3f03ea6d6049f1a4e53e4aadaf6e5a7d303a5";
const BASELINE_SYMBOL: &str = "split_domain_axis_barrett_guarded_bench::baseline::basis";
const REORDERED_SYMBOL: &str = "split_domain_axis_barrett_guarded_bench::reordered::basis";
fn sha(data: &[u8]) -> String {
    format!("{:x}", Sha256::digest(data))
}
#[derive(Clone, Debug, PartialEq, Eq)]
struct Basis {
    points: String,
    digest: String,
}
fn csv(data: &str, seed: &str, samples: bool) -> Basis {
    let mut lines = data.lines();
    assert_eq!(
        lines.next(),
        Some("kind,seed,trial,solver,wall_ns,points,basis_sha256")
    );
    let mut verified = None;
    let mut seen = BTreeSet::new();
    let mut basis_rows = Vec::new();
    for line in lines {
        let f: Vec<_> = line.split(',').collect();
        assert_eq!(f.len(), 7);
        assert_eq!(f[1], seed);
        f[5].parse::<usize>().unwrap();
        assert!(f[6].len() == 64 && f[6].bytes().all(|b| b.is_ascii_hexdigit()));
        let b = Basis {
            points: f[5].into(),
            digest: f[6].into(),
        };
        match f[0] {
            "verified" => {
                assert!(verified.replace(b.clone()).is_none());
                assert_eq!((f[2], f[3], f[4]), ("0", "both", "0"));
            }
            "sample" if samples => {
                let trial: u32 = f[2].parse().unwrap();
                assert!(trial <= 1);
                assert!(["baseline", "reordered", "blocked"].contains(&f[3]));
                f[4].parse::<u128>().unwrap();
                assert!(seen.insert((trial, f[3].to_owned())));
            }
            _ => panic!("unexpected CSV row"),
        }
        basis_rows.push(b);
    }
    let expected = verified.expect("verified row");
    assert!(basis_rows.iter().all(|b| b == &expected));
    if samples {
        assert_eq!(seen.len(), 6);
        for t in 0..=1 {
            for arm in ["baseline", "reordered", "blocked"] {
                assert!(seen.contains(&(t, arm.to_owned())));
            }
        }
    } else {
        assert!(seen.is_empty());
    }
    expected
}
fn profile(data: &str, symbol: &str) -> (u64, u64, u64) {
    for expected in [
        "desc: I1 cache: 32768 B, 64 B, 8-way associative",
        "desc: D1 cache: 49152 B, 64 B, 12-way associative",
        "desc: LL cache: 1048576 B, 64 B, 16-way associative",
    ] {
        assert!(data.lines().any(|line| line == expected), "cache geometry");
    }
    let mut events = None;
    let mut summary = None;
    let mut found = false;
    for line in data.lines() {
        if let Some(e) = line.strip_prefix("events: ") {
            assert!(events
                .replace(e.split_whitespace().collect::<Vec<_>>())
                .is_none());
        }
        if let Some(s) = line.strip_prefix("summary: ") {
            assert!(summary
                .replace(
                    s.split_whitespace()
                        .map(|n| n.parse::<u64>().unwrap())
                        .collect::<Vec<_>>()
                )
                .is_none());
        }
        if (line.starts_with("fn=") || line.starts_with("cfn=")) && line.ends_with(symbol) {
            found = true;
        }
    }
    assert!(found);
    let names = events.unwrap();
    let values = summary.unwrap();
    assert_eq!(names.len(), values.len());
    let map: BTreeMap<_, _> = names.into_iter().zip(values).collect();
    let ir = map["Ir"];
    let d1 = map["D1mr"].checked_add(map["D1mw"]).unwrap();
    let l2 = map["DLmr"].checked_add(map["DLmw"]).unwrap();
    assert!(ir > 0);
    (ir, d1, l2)
}
const EXPECTED_HASH: &str = "8e676e248fe32c28397b4c2b1e1d4ae915e433a62008d03c9666aa5546b5db06";
const BLOCKED_SYMBOL: &str = "split_domain_axis_barrett_guarded_bench::blocked::basis";
fn expected(data: &str) -> BTreeMap<String, Basis> {
    let mut lines = data.lines();
    assert_eq!(
        lines.next(),
        Some("kind,seed,trial,solver,wall_ns,points,basis_sha256")
    );
    let mut out = BTreeMap::new();
    for line in lines {
        let f: Vec<_> = line.split(',').collect();
        assert_eq!(f.len(), 7);
        assert_eq!((f[0], f[2], f[3], f[4]), ("verified", "0", "both", "0"));
        f[1].parse::<u64>().unwrap();
        f[5].parse::<usize>().unwrap();
        assert!(f[6].len() == 64 && f[6].bytes().all(|b| b.is_ascii_hexdigit()));
        assert!(out
            .insert(
                f[1].to_owned(),
                Basis {
                    points: f[5].into(),
                    digest: f[6].into()
                }
            )
            .is_none());
    }
    assert_eq!(out.len(), 28);
    out
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(
        a.len(),
        7,
        "usage: profile FIXTURES EXPECTED BINARY VALGRIND VALGRIND_LIB RUN_DIR"
    );
    let fixtures = fs::read(&a[1]).expect("fixture");
    assert_eq!(sha(&fixtures), FIXTURE_HASH);
    let expected_data = fs::read(&a[2]).expect("expected");
    assert_eq!(sha(&expected_data), EXPECTED_HASH);
    let expected = expected(std::str::from_utf8(&expected_data).unwrap());
    let binary = Path::new(&a[3]);
    assert!(binary.is_absolute());
    assert_eq!(sha(&fs::read(binary).unwrap()), BINARY_HASH);
    let version = Command::new(&a[4])
        .env("VALGRIND_LIB", &a[5])
        .arg("--version")
        .output()
        .unwrap();
    assert!(version.status.success());
    assert_eq!(
        std::str::from_utf8(&version.stdout).unwrap().trim(),
        "valgrind-3.26.0"
    );
    let root = Path::new(&a[6]);
    let cases = root.join("cases");
    fs::create_dir(&cases).expect("new cases directory");
    let mut seeds = BTreeSet::new();
    println!("seed,prime,width,panel,points,baseline_ir,reordered_ir,blocked_ir,baseline_aa_ir,baseline_d1_miss,reordered_d1_miss,blocked_d1_miss,baseline_aa_d1_miss,baseline_l2_miss,reordered_l2_miss,blocked_l2_miss,baseline_aa_l2_miss,basis_sha256");
    for (i, line) in std::str::from_utf8(&fixtures).unwrap().lines().enumerate() {
        let f: Vec<_> = line.split('\t').collect();
        assert_eq!(f.len(), 5);
        assert!(seeds.insert(f[0].to_owned()));
        assert!(["fresh", "cache"].contains(&f[1]));
        let width = f[3].split(';').next().unwrap().split(',').count();
        let reference = expected.get(f[0]).expect("seed in expected");
        let path = cases.join(format!("case-{i:02}.tsv"));
        let single = format!("{line}\n");
        let single_hash = sha(single.as_bytes());
        fs::write(&path, single).unwrap();
        let verify = Command::new("timeout")
            .arg("60s")
            .arg(binary)
            .arg("--verify-only")
            .arg(&path)
            .env("RAYON_NUM_THREADS", "1")
            .output()
            .unwrap();
        fs::write(
            cases.join(format!("case-{i:02}-verify.csv")),
            &verify.stdout,
        )
        .unwrap();
        fs::write(
            cases.join(format!("case-{i:02}-verify.log")),
            &verify.stderr,
        )
        .unwrap();
        assert!(verify.status.success(), "verification failed case {i}");
        assert_eq!(
            &csv(std::str::from_utf8(&verify.stdout).unwrap(), f[0], false),
            reference
        );
        assert!(std::str::from_utf8(&verify.stderr)
            .unwrap()
            .lines()
            .any(|l| l == format!("fixture_sha256={single_hash}")));
        let mut counts = [(0u64, 0u64, 0u64); 4];
        for (j, arm) in ["baseline", "reordered", "blocked", "baseline-aa"]
            .iter()
            .enumerate()
        {
            let file = cases.join(format!("case-{i:02}-{arm}.callgrind"));
            let (toggle, symbol) = match j {
                0 | 3 => ("--toggle-collect=*baseline::basis", BASELINE_SYMBOL),
                1 => ("--toggle-collect=*reordered::basis", REORDERED_SYMBOL),
                2 => ("--toggle-collect=*blocked::basis", BLOCKED_SYMBOL),
                _ => unreachable!(),
            };
            let output = Command::new("timeout")
                .arg("120s")
                .arg(&a[4])
                .env("VALGRIND_LIB", &a[5])
                .env("RAYON_NUM_THREADS", "1")
                .args([
                    "--tool=callgrind",
                    "--cache-sim=yes",
                    "--I1=32768,8,64",
                    "--D1=49152,12,64",
                    "--LL=1048576,16,64",
                    "--collect-atstart=no",
                    toggle,
                ])
                .arg(format!("--callgrind-out-file={}", file.display()))
                .arg(binary)
                .arg("1")
                .arg(&path)
                .output()
                .unwrap();
            fs::write(cases.join(format!("case-{i:02}-{arm}.csv")), &output.stdout).unwrap();
            fs::write(cases.join(format!("case-{i:02}-{arm}.log")), &output.stderr).unwrap();
            assert!(output.status.success(), "profile failed case {i} {arm}");
            assert_eq!(
                &csv(std::str::from_utf8(&output.stdout).unwrap(), f[0], true),
                reference
            );
            assert!(std::str::from_utf8(&output.stderr)
                .unwrap()
                .lines()
                .any(|l| l == format!("fixture_sha256={single_hash}")));
            counts[j] = profile(&fs::read_to_string(file).unwrap(), symbol);
        }
        assert_eq!(counts[0].0, counts[3].0, "baseline Ir repeat mismatch");
        println!(
            "{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}",
            f[0],
            f[2],
            width,
            f[1],
            reference.points,
            counts[0].0,
            counts[1].0,
            counts[2].0,
            counts[3].0,
            counts[0].1,
            counts[1].1,
            counts[2].1,
            counts[3].1,
            counts[0].2,
            counts[1].2,
            counts[2].2,
            counts[3].2,
            reference.digest
        );
    }
    assert_eq!(seeds.len(), 28);
    assert_eq!(seeds, expected.keys().cloned().collect());
    assert_eq!(sha(&fs::read(binary).unwrap()), BINARY_HASH);
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn cache_events_are_mapped_by_name() {
        let p="desc: I1 cache: 32768 B, 64 B, 8-way associative\ndesc: D1 cache: 49152 B, 64 B, 12-way associative\ndesc: LL cache: 1048576 B, 64 B, 16-way associative\nevents: Ir Dr Dw I1mr D1mr D1mw ILmr DLmr DLmw\nsummary: 100 2 3 4 5 6 7 8 9\nfn=(1) target::basis\n";
        assert_eq!(profile(p, "target::basis"), (100, 11, 17));
    }
    #[test]
    #[should_panic]
    fn rejects_bad_geometry() {
        profile(
            "events: Ir\nsummary: 100\nfn=(1) target::basis\n",
            "target::basis",
        );
    }
}
