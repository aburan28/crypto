//! Empirically price the three "other ideas" against the scan, on one base.
//!
//! (a) **Direct anchor targeting**: for each target, test only `R − A` for the
//!     anchored columns. Measures the hit rate and the cost per relation.
//! (b) **Sieve / pair table**: precompute `x(P₁+P₂)` for all pairs and look
//!     targets up in it. Measures the build cost against the scan's cost for
//!     the same relations.
//! (c) **Anchor share of ordinary relations**: how many scan-found relations
//!     already touch an anchor (the cascade's fuel).
//!
//! Usage: `pkm_idea_probe [P] [degrees] [seed] [known_k] [targets]`

use crypto_lib::cryptanalysis::pkm_smooth_tower as st;
use std::collections::{HashMap, HashSet};
use std::time::Instant;

fn main() {
    let av: Vec<String> = std::env::args().collect();
    let p: u64 = av.get(1).map(|s| s.parse().unwrap()).unwrap_or(261847);
    let degrees: Vec<u64> = av
        .get(2)
        .map(|s| s.split(',').map(|x| x.parse().unwrap()).collect())
        .unwrap_or_else(|| vec![2, 5, 7, 7]);
    let seed: u64 = av.get(3).map(|s| s.parse().unwrap()).unwrap_or(7);
    let kmax: u64 = av.get(4).map(|s| s.parse().unwrap()).unwrap_or(20_000);
    let ntargets: usize = av.get(5).map(|s| s.parse().unwrap()).unwrap_or(200);

    let s: u64 = degrees.iter().product();
    let found = st::search_aux_exact(p, s, seed, 200_000).expect("aux");
    let tower = st::isogeny_tower_on(
        found.aux,
        found.order,
        found.q,
        &degrees,
        seed,
        found.curves_tried,
    )
    .expect("tower");
    tower.verify().expect("verify");
    let e = st::Curve { p, a: 1, b: 3 };
    let g = e.random_point(&mut st::Rng(seed ^ 0x51)).expect("G");

    // The base: abscissae of V that lift (the columns).
    let cols: Vec<u64> = {
        let mut v: Vec<u64> = tower
            .v
            .iter()
            .copied()
            .filter(|&x| st::sqrtm(e.rhs(x), p).is_some())
            .collect();
        v.sort_unstable();
        v.dedup();
        v
    };
    let n = cols.len();
    let set: HashSet<u64> = cols.iter().copied().collect();

    // Anchors: multiples of G whose abscissa is a column.
    let t0 = Instant::now();
    let mut anchors: Vec<(u64, u64)> = Vec::new(); // (x, k)
    {
        let mut acc = g;
        let mut seen: HashSet<u64> = HashSet::new();
        for k in 1..=kmax {
            if st::sqrtm(e.rhs(acc.0), p).is_some() && set.contains(&acc.0) && seen.insert(acc.0) {
                anchors.push((acc.0, k));
            }
            acc = e.add(Some(acc), Some(g)).unwrap_or(acc);
        }
    }
    let anchor_search_ops = kmax;
    let a = anchors.len();
    println!(
        "n={} anchors={} (search {} adds, {:.1}/anchor)",
        n,
        a,
        kmax,
        kmax as f64 / a.max(1) as f64
    );

    // Targets.
    let mut rng = st::Rng(seed ^ 0x77);
    let targets: Vec<(u64, u64)> = (0..ntargets)
        .map(|_| e.random_point(&mut rng).expect("target"))
        .collect();

    // (a) Direct anchor targeting: R - A in V?  (a') Direct PIN: R - A in the
    // anchor set itself -- one equation, k solved, no linear algebra.
    let t1 = Instant::now();
    let mut anchor_rels = 0usize;
    let mut pin_hits = 0usize;
    let mut anchor_tests = 0usize;
    let anchor_set: HashSet<u64> = anchors.iter().map(|&(x, _)| x).collect();
    for &r in &targets {
        for &(ax, _k) in &anchors {
            anchor_tests += 1;
            let ay = st::sqrtm(e.rhs(ax), p).unwrap();
            let neg_a = (ax, p - ay);
            if let Some(d) = e.add(Some(r), Some(neg_a)) {
                if set.contains(&d.0) {
                    anchor_rels += 1;
                }
                if anchor_set.contains(&d.0) {
                    pin_hits += 1;
                }
            }
        }
    }
    let anchor_probe_s = t1.elapsed().as_secs_f64();

    // (b) Ordinary scan (decompose_m2) and (c) anchor share.
    let t2 = Instant::now();
    let mut scan_rels = 0usize;
    let mut scan_anchor_rels = 0usize;
    let anchor_xs: HashSet<u64> = anchors.iter().map(|&(x, _)| x).collect();
    for &r in &targets {
        for rel in st::decompose_m2(&e, &cols, r) {
            scan_rels += 1;
            if [rel.p1, rel.p2].iter().any(|pt| anchor_xs.contains(&pt.0)) {
                scan_anchor_rels += 1;
            }
        }
    }
    let scan_s = t2.elapsed().as_secs_f64();

    // (b') Sieve: all ordered pairs, map x(P1+P2) -> count.
    let t3 = Instant::now();
    let mut table: HashMap<u64, u64> = HashMap::new();
    let lift = |x: u64| st::sqrtm(e.rhs(x), p).map(|y| (x, y));
    let mut pair_adds = 0u64;
    for &x1 in &cols {
        let p1 = lift(x1).unwrap();
        for &x2 in &cols {
            let p2 = lift(x2).unwrap();
            if let Some(sum) = e.add(Some(p1), Some(p2)) {
                pair_adds += 1;
                *table.entry(sum.0).or_insert(0) += 1;
            }
        }
    }
    let sieve_build_s = t3.elapsed().as_secs_f64();
    let sieve_hits: usize = targets.iter().filter(|r| table.contains_key(&r.0)).count();

    println!("targets={}", ntargets);
    println!("(a) direct-anchor: {} hits / {} tests ({:.4} per target); direct PIN hits {} ({:.5} per target), probe {:.2}s",
             anchor_rels, anchor_tests, anchor_rels as f64 / ntargets as f64,
             pin_hits, pin_hits as f64 / ntargets as f64, anchor_probe_s);
    println!(
        "    predicted pin rate 2a^2/p = {:.5}",
        2.0 * (a * a) as f64 / p as f64
    );
    println!(
        "(b) scan: {} relations ({:.3} per target), {:.2}s; of which {} involve an anchor",
        scan_rels,
        scan_rels as f64 / ntargets as f64,
        scan_s,
        scan_anchor_rels
    );
    println!(
        "(b') sieve: {} pair additions, build {:.2}s, {} of {} targets hit",
        pair_adds, sieve_build_s, sieve_hits, ntargets
    );
    println!(
        "anchor search: {} adds ({:.0}s of wall uncounted here)",
        anchor_search_ops,
        t0.elapsed().as_secs_f64()
    );
}
