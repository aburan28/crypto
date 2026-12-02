use super::*;

fn query(curve: &Curve, table: &Table, target: Pt, shared: bool) -> (Vec<Row>, Stats, u128) {
    let mut seen = HashSet::new();
    let mut rows = Vec::new();
    let mut stats = Stats::default();
    let start = Instant::now();
    let probe = if shared { probe_query::<true> } else { probe_query::<false> };
    probe(curve, table, target, 0, 0, &mut seen, &mut rows, &mut stats, usize::MAX, 0);
    (rows, stats, start.elapsed().as_nanos())
}

fn direct(curve: &Curve, table: &Table, target: Pt) -> HashSet<Key> {
    let mut rows = HashSet::new();
    for entry in &table.ent {
        let point = Pt { x: entry.x.into(), y: entry.y.into(), inf: false };
        let complement = curve.add(target, curve.neg(point));
        if !complement.inf {
            let (start, end) = table.lookup(complement.x as u32);
            for other in &table.ent[start..end] {
                if u64::from(other.y) == complement.y {
                    rows.insert(canon(entry, other));
                }
            }
        }
    }
    rows
}

pub(super) fn run(args: &[String]) {
    let seeds = args[1..].iter().map(|value| u64::from_str_radix(value, 16).unwrap());
    let (curve, order, generator) = fixture();
    match args[0].as_str() {
        "query" => {
            println!("kind,B,replicate,rows,probes,lookups,checks,denominators,elapsed_ns,setup_adds,setup_ns");
            let seeds: Vec<_> = seeds.collect();
            for base_size in [128, 256, 512, 1024, 2048] {
                let table = build_table(&curve, base_size);
                let first = table.ent[0];
                let point = Pt { x: first.x.into(), y: first.y.into(), inf: false };
                let exceptional = [point, curve.neg(point), curve.add(point, point)];
                for target in exceptional {
                    let (rows, _, _) = query(&curve, &table, target, true);
                    assert_eq!(rows.into_iter().map(|row| row.key).collect::<HashSet<_>>(),
                               direct(&curve, &table, target));
                }
                for (replicate, seed) in seeds.iter().enumerate() {
                    let scalar = 1 + Rng(*seed).below(order - 1);
                    let target = curve.mul(scalar, generator, &mut 0);
                    let arms = if replicate % 2 == 0 { [false, true] } else { [true, false] };
                    let results = arms.map(|shared| query(&curve, &table, target, shared));
                    assert_eq!(results[0].0, results[1].0);
                    assert_eq!(results[0].1.hits, results[1].1.hits);
                    assert_eq!(results[0].1.checks, results[1].1.checks);
                    for (shared, (rows, stats, ns)) in arms.into_iter().zip(&results) {
                        let arm = if shared { "shared" } else { "scan" };
                        println!("{arm},{base_size},{replicate},{},{},{},{},{},{ns},{},{}",
                                 rows.len(), stats.probe_adds, stats.lookups, stats.checks,
                                 stats.denominators, table.setup_adds,
                                 (table.wall * 1e9).round() as u64);
                    }
                    if replicate == 0 {
                        let (rows, stats, ns) = query(&curve, &table, target, false);
                        let (expected_rows, expected_stats, _) = &results[0];
                        assert_eq!(&rows, expected_rows);
                        assert_eq!(stats.denominators, expected_stats.denominators);
                        assert_eq!(stats.lookups, expected_stats.lookups);
                        assert_eq!(stats.checks, expected_stats.checks);
                        println!("scan_repeat,{base_size},0,{},{},{},{},{},{ns},{},{}",
                                 rows.len(), stats.probe_adds, stats.lookups, stats.checks,
                                 stats.denominators, table.setup_adds,
                                 (table.wall * 1e9).round() as u64);
                    }
                }
            }
        }
        "retune" => {
            println!("B,replicate,repeat,target_x,target_y,status,verified,queries,rows,rank,setup_adds,residual_adds,probes,lookups,checks,ring_muls,ring_invs,verify_adds,setup_ns,probe_ns,rank_ns,elapsed_ns");
            let sizes = [677, 900, 1050, 1200, 1500];
            for (replicate, seed) in seeds.enumerate() {
                let mut ordered = sizes;
                ordered.rotate_left(replicate % sizes.len());
                for base_size in ordered {
                    retune(&curve, order, generator, base_size, replicate, seed, false);
                }
                if replicate == 0 {
                    retune(&curve, order, generator, 677, replicate, seed, true);
                }
            }
        }
        _ => panic!("expected query or retune"),
    }
}

fn retune(curve: &Curve, order: u64, generator: Pt, base_size: usize, replicate: usize, seed: u64, repeat: bool) {
    let scalar = 1 + Rng(seed).below(order - 1);
    let target = curve.mul(scalar, generator, &mut 0);
    let start = Instant::now();
    let table = build_table(curve, base_size);
    let result = run_target(curve, &table, order, generator, seed, true, 128);
    let elapsed = start.elapsed().as_nanos();
    assert_eq!(result.d, scalar);
    println!("{base_size},{replicate},{repeat},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{elapsed}",
             target.x, target.y, result.status, result.solved.unwrap_or(false),
             result.queries, result.rows, result.rank, table.setup_adds, result.residual_adds,
             result.st.probe_adds, result.st.lookups, result.st.checks, result.ring_ops,
             result.invs, result.verify_adds, (table.wall * 1e9).round() as u64,
             (result.wall_probe * 1e9).round() as u64, (result.wall_rank * 1e9).round() as u64);
}
