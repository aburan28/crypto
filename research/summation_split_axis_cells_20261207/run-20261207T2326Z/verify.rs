//! Recheck the producer's saved per-case profile files.
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::Path,
};
const FIXTURE_HASH: &str = "f524523846a82d694c4f9b743924353fc869b8fc48f9531eb4a198f4e13c48ff";
const REFERENCE_HASH: &str = "dbcb7f43adf6252045f0766ce20dc97e4f3f6395ec1061278fbdfbbeb1fa885e";
fn sha(data: &[u8]) -> String {
    format!("{:x}", Sha256::digest(data))
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(a.len(), 4);
    let input = fs::read(&a[1]).unwrap();
    assert_eq!(sha(&input), FIXTURE_HASH);
    let ref_data = fs::read(&a[2]).unwrap();
    assert_eq!(sha(&ref_data), REFERENCE_HASH);
    let mut refs = BTreeMap::new();
    for line in std::str::from_utf8(&ref_data).unwrap().lines().skip(1) {
        let f: Vec<_> = line.split(',').collect();
        assert_eq!(f.len(), 7);
        assert_eq!(f[0], "verified");
        assert!(refs
            .insert(f[1].to_owned(), (f[5].to_owned(), f[6].to_owned()))
            .is_none());
    }
    assert_eq!(refs.len(), 20);
    let root = Path::new(&a[3]);
    let cases = root.join("cases");
    assert_eq!(fs::read_dir(&cases).unwrap().count(), 200);
    let csv = fs::read_to_string(root.join("results.csv")).unwrap();
    let mut lines = csv.lines();
    assert_eq!(lines.next(),Some("seed,prime,width,points,baseline_ir,candidate_ir,baseline_aa_ir,candidate_over_baseline,basis_sha256"));
    let mut lower = 0;
    let mut equal = 0;
    let mut higher = 0;
    let mut min = 100f64;
    let mut max = -100f64;
    let mut observed = BTreeSet::new();
    for (i, line) in std::str::from_utf8(&input).unwrap().lines().enumerate() {
        let f: Vec<_> = line.split('\t').collect();
        assert_eq!(f.len(), 5);
        assert!(observed.insert(f[0].to_owned()));
        let expected = refs.get(f[0]).unwrap();
        let single = format!("{line}\n");
        assert_eq!(
            fs::read(cases.join(format!("case-{i:02}.tsv"))).unwrap(),
            single.as_bytes()
        );
        let single_hash = sha(single.as_bytes());
        let mut counts = [0u64; 3];
        for (j, arm) in ["baseline", "candidate", "baseline-aa"].iter().enumerate() {
            let prefix = format!("case-{i:02}-{arm}");
            let csv = fs::read_to_string(cases.join(format!("{prefix}.csv"))).unwrap();
            let mut rows = csv.lines();
            assert_eq!(
                rows.next(),
                Some("kind,seed,trial,solver,wall_ns,points,basis_sha256")
            );
            let mut verified = false;
            let mut samples = BTreeSet::new();
            for row in rows {
                let c: Vec<_> = row.split(',').collect();
                assert_eq!(c.len(), 7);
                assert_eq!(c[1], f[0]);
                assert_eq!((c[5], c[6]), (expected.0.as_str(), expected.1.as_str()));
                match c[0] {
                    "verified" => {
                        assert!(!verified);
                        verified = true;
                        assert_eq!((c[2], c[3], c[4]), ("0", "both", "0"));
                    }
                    "sample" => {
                        let t: u32 = c[2].parse().unwrap();
                        assert!(t <= 9);
                        assert!(["baseline", "candidate"].contains(&c[3]));
                        c[4].parse::<u128>().unwrap();
                        assert!(samples.insert((t, c[3].to_owned())));
                    }
                    _ => panic!("unexpected CSV row"),
                }
            }
            assert!(verified);
            assert_eq!(samples.len(), 20);
            for t in 0..=9 {
                for name in ["baseline", "candidate"] {
                    assert!(samples.contains(&(t, name.to_owned())));
                }
            }
            let log = fs::read_to_string(cases.join(format!("{prefix}.log"))).unwrap();
            assert!(log
                .lines()
                .any(|l| l == format!("fixture_sha256={single_hash}")));
            let profile = fs::read_to_string(cases.join(format!("{prefix}.callgrind"))).unwrap();
            assert!(profile.lines().any(|l| l == "events: Ir"));
            let symbol = if j == 1 {
                "split_domain_axis_bench::axis_reorder::basis"
            } else {
                "split_domain_axis_bench::baseline::basis"
            };
            assert!(profile
                .lines()
                .any(|l| (l.starts_with("fn=") || l.starts_with("cfn=")) && l.ends_with(symbol)));
            let found: Vec<u64> = profile
                .lines()
                .filter_map(|l| l.strip_prefix("summary: "))
                .map(|s| s.trim().parse().unwrap())
                .collect();
            assert_eq!(found.len(), 1);
            assert!(found[0] > 0);
            counts[j] = found[0];
        }
        assert_eq!(counts[0], counts[2]);
        let r = lines.next().unwrap().split(',').collect::<Vec<_>>();
        assert_eq!(r.len(), 9);
        assert_eq!(r[0], f[0]);
        assert_eq!(r[1], f[2]);
        assert_eq!(
            r[2].parse::<usize>().unwrap(),
            f[3].split(';').next().unwrap().split(',').count()
        );
        assert_eq!(r[3], expected.0);
        assert_eq!(r[8], expected.1);
        for j in 0..3 {
            assert_eq!(r[4 + j].parse::<u64>().unwrap(), counts[j]);
        }
        let ratio = counts[1] as f64 / counts[0] as f64;
        assert!((r[7].parse::<f64>().unwrap() - ratio).abs() < 0.0000000006);
        if counts[1] < counts[0] {
            lower += 1;
        } else if counts[1] == counts[0] {
            equal += 1;
        } else {
            higher += 1;
        }
        let reduction = 100.0 * (1.0 - ratio);
        min = min.min(reduction);
        max = max.max(reduction);
    }
    assert!(lines.next().is_none());
    assert_eq!(observed, refs.keys().cloned().collect());
    println!("{{\"cases\":20,\"candidate_lower\":{lower},\"candidate_equal\":{equal},\"candidate_higher\":{higher},\"min_reduction_percent\":{min:.6},\"max_reduction_percent\":{max:.6},\"fixture_sha256\":\"{FIXTURE_HASH}\"}}");
}
