//! Recheck the saved producer cache-simulation profiles.
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::Path,
};
const FIXTURE_HASH: &str = "4121d7e592b69796b576c8e4561eddb0feb22bde036308e2f241266c18cc7e81";
fn sha(data: &[u8]) -> String {
    format!("{:x}", Sha256::digest(data))
}
fn profile(data: &str, symbol: &str) -> (u64, u64, u64) {
    for desc in [
        "desc: I1 cache: 32768 B, 64 B, 8-way associative",
        "desc: D1 cache: 49152 B, 64 B, 12-way associative",
        "desc: LL cache: 1048576 B, 64 B, 16-way associative",
    ] {
        assert!(data.lines().any(|l| l == desc));
    }
    assert!(data
        .lines()
        .any(|l| (l.starts_with("fn=") || l.starts_with("cfn=")) && l.ends_with(symbol)));
    let events = data
        .lines()
        .find_map(|l| l.strip_prefix("events: "))
        .unwrap()
        .split_whitespace()
        .collect::<Vec<_>>();
    let summaries: Vec<_> = data
        .lines()
        .filter_map(|l| l.strip_prefix("summary: "))
        .collect();
    assert_eq!(summaries.len(), 1);
    let values = summaries[0]
        .split_whitespace()
        .map(|v| v.parse::<u64>().unwrap())
        .collect::<Vec<_>>();
    assert_eq!(events.len(), values.len());
    let m: BTreeMap<_, _> = events.into_iter().zip(values).collect();
    let ir = m["Ir"];
    assert!(ir > 0);
    (ir, m["D1mr"] + m["D1mw"], m["DLmr"] + m["DLmw"])
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(a.len(), 3);
    let fixtures = fs::read(&a[1]).unwrap();
    assert_eq!(sha(&fixtures), FIXTURE_HASH);
    let root = Path::new(&a[2]);
    let cases = root.join("cases");
    let data = fs::read_to_string(root.join("results.csv")).unwrap();
    let mut rows = data.lines();
    assert_eq!(rows.next(),Some("seed,prime,width,status,points,baseline_ir,candidate_ir,baseline_aa_ir,baseline_d1_miss,candidate_d1_miss,baseline_aa_d1_miss,baseline_l2_miss,candidate_l2_miss,baseline_aa_l2_miss,basis_sha256"));
    let mut n = 0;
    let mut lower = 0;
    let mut d1_higher = 0;
    let mut d1_aa_equal = 0;
    let mut l2_aa_equal = 0;
    let mut min_d1 = f64::INFINITY;
    let mut max_d1 = 0f64;
    let mut seen = BTreeSet::new();
    for (i, line) in std::str::from_utf8(&fixtures).unwrap().lines().enumerate() {
        let f: Vec<_> = line.split('\t').collect();
        assert_eq!(f.len(), 5);
        assert!(seen.insert(f[0].to_owned()));
        let single = format!("{line}\n");
        assert_eq!(
            fs::read(cases.join(format!("case-{i:02}.tsv"))).unwrap(),
            single.as_bytes()
        );
        let h = sha(single.as_bytes());
        let r = rows.next().unwrap().split(',').collect::<Vec<_>>();
        assert_eq!(r.len(), 15);
        assert_eq!((r[0], r[1], r[3]), (f[0], f[2], "ok"));
        assert_eq!(
            r[2].parse::<usize>().unwrap(),
            f[3].split(';').next().unwrap().split(',').count()
        );
        let verify = fs::read_to_string(cases.join(format!("case-{i:02}-verify.csv"))).unwrap();
        let v: Vec<_> = verify.lines().skip(1).collect();
        assert_eq!(v.len(), 1);
        let vf: Vec<_> = v[0].split(',').collect();
        assert_eq!(vf.len(), 7);
        assert_eq!(
            (vf[0], vf[1], vf[2], vf[3], vf[4], vf[5], vf[6]),
            ("verified", f[0], "0", "both", "0", r[4], r[14])
        );
        let vlog = fs::read_to_string(cases.join(format!("case-{i:02}-verify.log"))).unwrap();
        assert!(vlog.lines().any(|l| l == format!("fixture_sha256={h}")));
        let mut counts = [(0u64, 0u64, 0u64); 3];
        for (j, arm) in ["baseline", "candidate", "baseline-aa"].iter().enumerate() {
            let prefix = format!("case-{i:02}-{arm}");
            let csv = fs::read_to_string(cases.join(format!("{prefix}.csv"))).unwrap();
            let mut sample = BTreeSet::new();
            let mut pre = false;
            for line in csv.lines().skip(1) {
                let c: Vec<_> = line.split(',').collect();
                assert_eq!(c.len(), 7);
                assert_eq!((c[1], c[5], c[6]), (f[0], r[4], r[14]));
                match c[0] {
                    "verified" => {
                        assert!(!pre);
                        pre = true;
                        assert_eq!((c[2], c[3], c[4]), ("0", "both", "0"));
                    }
                    "sample" => {
                        let t: u32 = c[2].parse().unwrap();
                        assert!(t <= 1);
                        assert!(["baseline", "candidate"].contains(&c[3]));
                        c[4].parse::<u128>().unwrap();
                        assert!(sample.insert((t, c[3].to_owned())));
                    }
                    _ => panic!("CSV kind"),
                }
            }
            assert!(pre);
            assert_eq!(sample.len(), 4);
            for t in 0..=1 {
                for name in ["baseline", "candidate"] {
                    assert!(sample.contains(&(t, name.to_owned())));
                }
            }
            let log = fs::read_to_string(cases.join(format!("{prefix}.log"))).unwrap();
            assert!(log.lines().any(|l| l == format!("fixture_sha256={h}")));
            let prof = fs::read_to_string(cases.join(format!("{prefix}.callgrind"))).unwrap();
            counts[j] = profile(
                &prof,
                if j == 1 {
                    "split_domain_axis_bench::axis_reorder::basis"
                } else {
                    "split_domain_axis_bench::baseline::basis"
                },
            );
        }
        assert_eq!(counts[0].0, counts[2].0);
        for j in 0..3 {
            assert_eq!(r[5 + j].parse::<u64>().unwrap(), counts[j].0);
            assert_eq!(r[8 + j].parse::<u64>().unwrap(), counts[j].1);
            assert_eq!(r[11 + j].parse::<u64>().unwrap(), counts[j].2);
        }
        if counts[1].0 < counts[0].0 {
            lower += 1;
        }
        if counts[1].1 > counts[0].1 {
            d1_higher += 1;
        }
        if counts[0].1 == counts[2].1 {
            d1_aa_equal += 1;
        }
        if counts[0].2 == counts[2].2 {
            l2_aa_equal += 1;
        }
        let ratio = counts[1].1 as f64 / counts[0].1 as f64;
        min_d1 = min_d1.min(ratio);
        max_d1 = max_d1.max(ratio);
        n += 1;
    }
    assert!(rows.next().is_none());
    assert_eq!(n, 8);
    assert_eq!(seen.len(), 8);
    assert_eq!(fs::read_dir(cases).unwrap().count(), 96);
    println!("{{\"cases\":{n},\"candidate_lower_ir\":{lower},\"candidate_higher_d1\":{d1_higher},\"d1_aa_equal\":{d1_aa_equal},\"l2_aa_equal\":{l2_aa_equal},\"d1_ratio_min\":{min_d1:.6},\"d1_ratio_max\":{max_d1:.6},\"fixture_sha256\":\"{FIXTURE_HASH}\"}}");
}
