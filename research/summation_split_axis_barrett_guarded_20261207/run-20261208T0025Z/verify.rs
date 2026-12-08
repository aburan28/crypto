//! Reconcile the saved producer profiles and basis digests.
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::Path,
};
fn sha(data: &[u8]) -> String {
    format!("{:x}", Sha256::digest(data))
}
fn profile(data: &str, symbol: &str) -> [u64; 3] {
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
    let events: Vec<_> = data
        .lines()
        .filter_map(|l| l.strip_prefix("events: "))
        .collect();
    let sums: Vec<_> = data
        .lines()
        .filter_map(|l| l.strip_prefix("summary: "))
        .collect();
    assert_eq!(events.len(), 1);
    assert_eq!(sums.len(), 1);
    let names: Vec<_> = events[0].split_whitespace().collect();
    let values: Vec<u64> = sums[0]
        .split_whitespace()
        .map(|v| v.parse().unwrap())
        .collect();
    assert_eq!(names.len(), values.len());
    let m: BTreeMap<_, _> = names.into_iter().zip(values).collect();
    assert!(m["Ir"] > 0);
    [m["Ir"], m["D1mr"] + m["D1mw"], m["DLmr"] + m["DLmw"]]
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(a.len(), 4);
    let fixtures = fs::read(&a[1]).unwrap();
    assert_eq!(
        sha(&fixtures),
        "4f2a77aa4998cd0e423aa491e7dc5a1a818f71ad849fa4ddc26979dbe55a49ba"
    );
    let expected = fs::read(&a[2]).unwrap();
    assert_eq!(
        sha(&expected),
        "8e676e248fe32c28397b4c2b1e1d4ae915e433a62008d03c9666aa5546b5db06"
    );
    let references: BTreeMap<_, _> = std::str::from_utf8(&expected)
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| {
            let f: Vec<_> = l.split(',').collect();
            assert_eq!(f.len(), 7);
            (f[1], (f[5], f[6]))
        })
        .collect();
    assert_eq!(references.len(), 28);
    let root = Path::new(&a[3]);
    let cases = root.join("cases");
    let result = fs::read_to_string(root.join("results.csv")).unwrap();
    let mut rows = result.lines();
    assert_eq!(rows.next(),Some("seed,prime,width,panel,points,baseline_ir,reordered_ir,blocked_ir,baseline_aa_ir,baseline_d1_miss,reordered_d1_miss,blocked_d1_miss,baseline_aa_d1_miss,baseline_l2_miss,reordered_l2_miss,blocked_l2_miss,baseline_aa_l2_miss,basis_sha256"));
    let mut seen = BTreeSet::new();
    let mut d1aa = 0;
    let mut l2aa = 0;
    let mut small_lower = 0;
    let mut small_higher = 0;
    let mut large_lower = 0;
    let mut large_vs_base = 0;
    let mut min_ratio = f64::INFINITY;
    let mut max_ratio = 0f64;
    for (i, line) in std::str::from_utf8(&fixtures).unwrap().lines().enumerate() {
        let f: Vec<_> = line.split('\t').collect();
        assert_eq!(f.len(), 5);
        assert!(seen.insert(f[0]));
        let single = format!("{line}\n");
        assert_eq!(
            fs::read(cases.join(format!("case-{i:02}.tsv"))).unwrap(),
            single.as_bytes()
        );
        let h = sha(single.as_bytes());
        let row: Vec<_> = rows.next().unwrap().split(',').collect();
        assert_eq!(row.len(), 18);
        assert_eq!((row[0], row[1], row[3]), (f[0], f[2], f[1]));
        assert_eq!(
            row[2].parse::<usize>().unwrap(),
            f[3].split(';').next().unwrap().split(',').count()
        );
        assert_eq!((row[4], row[17]), references[f[0]]);
        let check = |path: &str, samples: bool| {
            let csv = fs::read_to_string(cases.join(format!("case-{i:02}-{path}.csv"))).unwrap();
            let mut lines = csv.lines();
            assert_eq!(
                lines.next(),
                Some("kind,seed,trial,solver,wall_ns,points,basis_sha256")
            );
            let mut pre = false;
            let mut found = BTreeSet::new();
            for l in lines {
                let v: Vec<_> = l.split(',').collect();
                assert_eq!(v.len(), 7);
                assert_eq!((v[1], v[5], v[6]), (f[0], row[4], row[17]));
                match v[0] {
                    "verified" => {
                        assert!(!pre);
                        pre = true;
                        assert_eq!((v[2], v[3], v[4]), ("0", "both", "0"));
                    }
                    "sample" if samples => {
                        let t: u8 = v[2].parse().unwrap();
                        assert!(t < 2);
                        assert!(["baseline", "reordered", "blocked"].contains(&v[3]));
                        v[4].parse::<u128>().unwrap();
                        assert!(found.insert((t, v[3].to_owned())));
                    }
                    _ => panic!("invalid sample"),
                }
            }
            assert!(pre);
            assert_eq!(found.len(), if samples { 6 } else { 0 });
            let log = fs::read_to_string(cases.join(format!("case-{i:02}-{path}.log"))).unwrap();
            assert!(log.lines().any(|l| l == format!("fixture_sha256={h}")));
        };
        check("verify", false);
        let mut counts = [[0u64; 3]; 4];
        for (j, arm) in ["baseline", "reordered", "blocked", "baseline-aa"]
            .iter()
            .enumerate()
        {
            check(arm, true);
            let profile_data =
                fs::read_to_string(cases.join(format!("case-{i:02}-{arm}.callgrind"))).unwrap();
            let name = match j {
                0 | 3 => "baseline",
                1 => "reordered",
                2 => "blocked",
                _ => unreachable!(),
            };
            counts[j] = profile(
                &profile_data,
                &format!("split_domain_axis_barrett_guarded_bench::{name}::basis"),
            );
            for k in 0..3 {
                assert_eq!(row[5 + j + 4 * k].parse::<u64>().unwrap(), counts[j][k]);
            }
        }
        assert_eq!(counts[0][0], counts[3][0]);
        d1aa += usize::from(counts[0][1] == counts[3][1]);
        l2aa += usize::from(counts[0][2] == counts[3][2]);
        if f[1] == "fresh" {
            small_lower += usize::from(counts[2][0] < counts[1][0]);
            small_higher += usize::from(counts[2][0] > counts[1][0]);
        } else {
            assert_eq!(f[1], "cache");
            large_lower += usize::from(counts[2][1] < counts[1][1]);
            large_vs_base += usize::from(counts[2][1] > counts[0][1]);
            let ratio = counts[2][1] as f64 / counts[0][1] as f64;
            min_ratio = min_ratio.min(ratio);
            max_ratio = max_ratio.max(ratio);
        }
    }
    assert!(rows.next().is_none());
    assert_eq!(seen.len(), 28);
    assert_eq!(fs::read_dir(cases).unwrap().count(), 420);
    println!("{{\"cases\":28,\"small_blocked_lower_ir_than_reordered\":{small_lower},\"small_blocked_higher_ir_than_reordered\":{small_higher},\"large_blocked_lower_d1_than_reordered\":{large_lower},\"large_blocked_higher_d1_than_baseline\":{large_vs_base},\"large_blocked_vs_baseline_d1_min\":{min_ratio:.6},\"large_blocked_vs_baseline_d1_max\":{max_ratio:.6},\"d1_baseline_aa_equal\":{d1aa},\"l2_baseline_aa_equal\":{l2aa}}}");
}
