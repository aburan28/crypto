//! Validate the frozen manifest and fixture structure without running a solver.
use std::{
    collections::{BTreeMap, BTreeSet},
    env, fs,
};
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 3);
    let manifest = fs::read_to_string(&a[1]).unwrap();
    let mut manifest_lines = manifest.lines();
    assert_eq!(
        manifest_lines.next(),
        Some("prime\twidth\treplicate\tseed_hex\tsha256")
    );
    let mut seeds = BTreeMap::new();
    for line in manifest_lines {
        let v: Vec<_> = line.split('\t').collect();
        assert_eq!(v.len(), 5);
        let p: u64 = v[0].parse().unwrap();
        let w: usize = v[1].parse().unwrap();
        assert_eq!(v[2], "0");
        assert_eq!(v[3].len(), 16);
        assert_eq!(v[4].len(), 64);
        assert!(v[4].starts_with(v[3]));
        let seed = u64::from_str_radix(v[3], 16).unwrap();
        assert!(seeds.insert((p, w), seed).is_none());
    }
    let fixture = fs::read_to_string(&a[2]).unwrap();
    let mut seen = BTreeSet::new();
    let mut grid_max = 0;
    for line in fixture.lines() {
        let v: Vec<_> = line.split('\t').collect();
        assert_eq!(v.len(), 5);
        let seed: u64 = v[0].parse().unwrap();
        assert_eq!(v[1], "fresh");
        let p: u64 = v[2].parse().unwrap();
        let domains: Vec<Vec<u64>> = v[3]
            .split(';')
            .map(|d| d.split(',').map(|x| x.parse().unwrap()).collect())
            .collect();
        assert_eq!(domains.len(), 3);
        let width = domains[0].len();
        assert!(domains.iter().all(|d| d == &domains[0]));
        assert!(domains[0].windows(2).all(|w| w[0] < w[1]));
        assert!(domains[0].iter().all(|x| *x < p));
        assert_eq!(seeds.get(&(p, width)), Some(&seed));
        assert!(seen.insert((p, width)));
        let grid = width.checked_pow(3).unwrap();
        assert!(grid <= 200_000);
        grid_max = grid_max.max(grid);
        let mut terms = BTreeSet::new();
        for term in v[4].split(';') {
            let (e, c) = term.split_once(':').unwrap();
            let e: Vec<u32> = e.split(',').map(|x| x.parse().unwrap()).collect();
            assert_eq!(e.len(), 3);
            let c: u64 = c.parse().unwrap();
            assert!(c > 0 && c < p);
            assert!(terms.insert(e));
        }
        assert!(!terms.is_empty());
    }
    for p in [4099u64, 8191, 65519, 2147483647, 4294967291] {
        for w in [4usize, 6, 8, 11, 16, 32, 48, 58] {
            assert!(seen.contains(&(p, w)));
        }
    }
    assert_eq!(seeds.len(), 40);
    assert_eq!(seen.len(), 40);
    println!("cases=40 max_grid={grid_max} unique_cells=40");
}
