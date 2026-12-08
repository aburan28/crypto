//! Recompute the instruction totals and check paired result records.
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::Path;

const FIXTURE_HASH: &str = "5a2794b97a56036d8935fd3d5f845168d076a6e618b9c718ccdf7e6f01cbdc7d";

type Digests = BTreeMap<String, (String, String)>;

fn read_csv(path: &Path, samples_expected: bool) -> Digests {
    let text = fs::read_to_string(path).expect("read CSV");
    let mut digests = Digests::new();
    let mut samples = BTreeSet::new();
    for line in text.lines().skip(1) {
        let fields: Vec<_> = line.split(',').collect();
        assert_eq!(fields.len(), 7, "malformed row");
        match fields[0] {
            "verified" => {
                assert_eq!(fields[3], "both");
                assert!(fields[6].len() == 64 && fields[6].bytes().all(|c| c.is_ascii_hexdigit()));
                fields[5].parse::<usize>().expect("solution count");
                assert!(digests
                    .insert(fields[1].into(), (fields[5].into(), fields[6].into()))
                    .is_none());
            }
            "sample" => {
                assert!(samples_expected);
                let digest = digests
                    .get(fields[1])
                    .expect("sample precedes verification");
                assert_eq!(
                    (&digest.0, &digest.1),
                    (&fields[5].to_string(), &fields[6].to_string())
                );
                let trial: u32 = fields[2].parse().expect("trial");
                assert!(trial <= 9 && ["baseline", "candidate"].contains(&fields[3]));
                assert!(samples.insert((fields[1].to_owned(), trial, fields[3].to_owned())));
            }
            _ => panic!("unknown row kind"),
        }
    }
    assert_eq!(digests.len(), 20);
    if samples_expected {
        assert_eq!(samples.len(), 400);
        for seed in digests.keys() {
            for trial in 0..=9 {
                for arm in ["baseline", "candidate"] {
                    assert!(samples.contains(&(seed.clone(), trial, arm.to_owned())));
                }
            }
        }
    } else {
        assert!(samples.is_empty());
    }
    digests
}

fn callgrind(path: &Path, function: &str) -> u64 {
    let text = fs::read_to_string(path).expect("read Callgrind output");
    assert!(text.lines().any(|line| line == "events: Ir"));
    assert!(text
        .lines()
        .any(|line| (line.starts_with("fn=") || line.starts_with("cfn="))
            && line.ends_with(function)));
    let summaries: Vec<u64> = text
        .lines()
        .filter_map(|line| line.strip_prefix("summary: "))
        .map(|value| value.trim().parse().expect("instruction total"))
        .collect();
    assert_eq!(summaries.len(), 1);
    assert!(summaries[0] > 0);
    summaries[0]
}

fn main() {
    let directory = std::env::args().nth(1).expect("run directory");
    let fixture_path = std::env::args().nth(2).expect("fixture path");
    let root = Path::new(&directory);
    let expected = read_csv(&root.join("verify.csv"), false);
    let fixture_text = fs::read_to_string(fixture_path).expect("read fixtures");
    let fixture_seeds: BTreeSet<String> = fixture_text
        .lines()
        .map(|line| line.split('\t').next().expect("fixture seed").to_owned())
        .collect();
    assert_eq!(fixture_text.lines().count(), 20);
    assert_eq!(fixture_seeds, expected.keys().cloned().collect());
    let verify_log = fs::read_to_string(root.join("verify.log")).expect("read verification log");
    assert!(verify_log
        .lines()
        .any(|line| line == format!("fixture_sha256={FIXTURE_HASH}")));
    for arm in ["baseline", "candidate", "baseline-aa"] {
        assert_eq!(read_csv(&root.join(format!("{arm}.csv")), true), expected);
        let log = fs::read_to_string(root.join(format!("{arm}.log"))).expect("read log");
        assert!(log
            .lines()
            .any(|line| line == format!("fixture_sha256={FIXTURE_HASH}")));
    }
    let baseline = callgrind(
        &root.join("baseline.callgrind"),
        "crypto_lib::cryptanalysis::f4_fp::split_domain::basis",
    );
    let candidate = callgrind(
        &root.join("candidate.callgrind"),
        "split_domain_powercache_bench::powercache::basis",
    );
    let aa = callgrind(
        &root.join("baseline-aa.callgrind"),
        "crypto_lib::cryptanalysis::f4_fp::split_domain::basis",
    );
    assert_eq!(baseline, aa, "baseline A/A instruction counts differ");
    let reduction = 100.0 * (baseline as f64 - candidate as f64) / baseline as f64;
    let ratio = baseline as f64 / candidate as f64;
    println!("{{\"cases\":20,\"calls_per_arm\":220,\"baseline_ir\":{baseline},\"candidate_ir\":{candidate},\"baseline_aa_ir\":{aa},\"candidate_reduction_percent\":{reduction:.6},\"baseline_over_candidate\":{ratio:.6},\"fixture_sha256\":\"{FIXTURE_HASH}\"}}");
}
