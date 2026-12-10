#!/usr/bin/env python3
"""Generate the parallel walk-chain runner for iteration 2 of the
prime-field IC loop (study `research/prime_ic_parallel_20261209`, building on
`research/prime_ic_online_20261209` and the named follow-up of study
`crypto-prime-compact-table-20261209` §5: probe-miss latency is serial and
the interleaved within-thread walks axis cannot hide it).

The generated runner.rs = prefix of research/anchor64_20261201/anchor64.rs
(hot path, incl. pair_sum_y, build_anchor_base, build_pair_graph, Echelon,
CollectStats) + collect_relations_parallel (std threads; one restart walk
chain per worker with its own rng stream; shared read-only pair-sum table;
hit rows funneled through one channel into a single sequential Echelon
basis; anchor-compressed rows exactly as the mirror collector builds them)
+ the Brent rho excerpt + a phase-exclusive main() with a `workers`
argument (default behaviour of the incumbent arm unchanged: workers=1 is the
parallel arm's own control, NOT bit-identical to collect_relations because
the rng mixing differs per worker index).

Deterministic: same sources + same args -> same runner.rs.
"""
from pathlib import Path

root = Path(__file__).resolve().parents[2]
anchor = (root / 'research/anchor64_20261201/anchor64.rs').read_text()
graph = (root / 'src/cryptanalysis/ec_ic_graph.rs').read_text()
prefix = anchor.split('\nfn main() {', 1)[0]
rho = graph[graph.index('pub fn pollard_rho_brent_seeded('):graph.index('// ── end-to-end solve')]

parallel = r'''
/// Sharded pair-sum build: `T` tables, pair (i, j) owned by shard i % T.
/// Each thread scans its owned rows and inserts into its own table; queries
/// must probe all T tables. Returns one PairGraph per shard (bitmap and
/// wide table unused; build_ms is the thread's own wall).
pub fn build_pair_graph_sharded(curve: &Curve64, fb: &[Affine], shards: usize, shift: u32) -> Vec<PairGraph> {
    use std::sync::mpsc;
    use std::thread;
    let n = fb.len();
    let shards = shards.clamp(1, 16);
    let (tx, rx) = mpsc::channel::<(usize, PairGraph)>();
    thread::scope(|scope| {
        for s in 0..shards {
            let tx = tx.clone();
            scope.spawn(move || {
                let t = Instant::now();
                let mut graph = PairGraph {
                    table: FxMap::with_capacity_and_hasher(
                        (n * n / (2 * shards) + 1) as usize,
                        BuildHasherDefault::<FxHasher>::default()),
                    entries: 0,
                    collapsed: 0,
                    bitmap: None,
                    table_wide: None,
                    membership: Membership::Hash,
                    key_mont: false,
                    build_ms: 0.0,
                };
                let fp = &curve.fp;
                // Iteration 25: batched inversion per row, porting the
                // serial builder's flush structure to the sharded builder.
                // Inverses are unique, so the keys are bit-identical to the
                // per-pair Fermat inversion they replace; batch_inv is
                // zero-safe (a zero denominator keeps inverse 0, the same
                // inv(0) garbage-key behaviour the frozen protocol records).
                // Insertion order is unchanged (row i, then j ascending).
                let mut dens: Vec<u64> = Vec::with_capacity(n);
                let mut i = s;
                while i < n {
                    dens.clear();
                    // Double case first (dens[0]), then the pairs (i, j).
                    dens.push(fp.double(fb[i].y));
                    for j in (i + 1)..n {
                        dens.push(fp.sub(fb[j].x, fb[i].x));
                    }
                    fp.batch_inv(&mut dens);
                    // Double (i, i): serial enumeration includes it, owned
                    // here by shard i % shards. Key formula identical to
                    // build_pair_graph's flush (curve.add is NOT used: its
                    // x leaves in a different representation than the
                    // from_mont(x3) key the probe side matches).
                    {
                        let x2 = fp.mul(fb[i].x, fb[i].x);
                        let num = fp.add(fp.add(fp.double(x2), x2), curve.a);
                        let lambda = fp.mul(num, dens[0]);
                        let x3 = fp.sub(fp.sub(fp.mul(lambda, lambda), fb[i].x), fb[i].x);
                        let key = fp.from_mont(x3);
                        if graph.table.insert(key, ((i as u64) << shift) | (i as u64)).is_none() {
                            graph.entries += 1;
                        } else {
                            graph.collapsed += 1;
                        }
                    }
                    let mut di = 1usize;
                    let mut j = i + 1;
                    while j < n {
                        let num = fp.sub(fb[j].y, fb[i].y);
                        let lambda = fp.mul(num, dens[di]);
                        let x3 = fp.sub(
                            fp.sub(fp.mul(lambda, lambda), fb[i].x),
                            fb[j].x,
                        );
                        let key = fp.from_mont(x3);
                        if graph
                            .table
                            .insert(key, ((i as u64) << shift) | (j as u64))
                            .is_none()
                        {
                            graph.entries += 1;
                        } else {
                            graph.collapsed += 1;
                        }
                        di += 1;
                        j += 1;
                    }
                    i += shards;
                }
                graph.build_ms = t.elapsed().as_secs_f64() * 1e3;
                let _ = tx.send((s, graph));
            });
        }
        drop(tx);
    });
    let mut got: Vec<Option<PairGraph>> = (0..shards).map(|_| None).collect();
    for (s, g) in rx {
        got[s] = Some(g);
    }
    got.into_iter().map(|o| o.expect("shard")).collect()
}

/// Parallel walk-chain relation collector (iteration 2 of
/// research/prime_ic_online_20261209).
///
/// `workers` threads each run their own restart walk chain with an rng
/// stream seeded from `seed` and the worker index, probe the shared
/// read-only pair-sum table in inversion-amortised blocks, and funnel hit
/// rows through one channel into a single sequential [`Echelon`] basis. Row
/// ORDER differs from `collect_relations`; rank and the recovered scalar are
/// invariant. Rows are anchor-compressed exactly as the mirror collector
/// builds them (base index i -> anchor i/strides with stride weight
/// (i%strides)+1). `workers = 1` is the parallel arm's own control and is
/// NOT bit-identical to `collect_relations` (rng mixing differs). The
/// invariance check for this arm: identical rank and `d` recovery, plus
/// counted-trial parity against its own single-worker run on the same
/// target.
#[allow(clippy::too_many_arguments)]
pub fn collect_relations_parallel(
    curve: &Curve64,
    g: Affine,
    q: Affine,
    fb: &[Affine],
    graphs: &[PairGraph],
    fexp: &Fp,
    need_cols: usize,
    strides: usize,
    max_trials: u64,
    seed: u64,
    restart_every: u64,
    workers: usize,
    shift: u32,
) -> Option<(Echelon, CollectStats)> {
    use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
    use std::sync::mpsc;
    use std::sync::Arc;
    use std::thread;

    let workers = workers.clamp(1, 16);
    let stop = Arc::new(AtomicBool::new(false));
    let live = Arc::new(AtomicU64::new(workers as u64));
    let total_trials = Arc::new(AtomicU64::new(0));
    let total_restarts = Arc::new(AtomicU64::new(0));
    let total_mism = Arc::new(AtomicU64::new(0));
    let (tx, rx) = mpsc::channel::<Vec<u64>>();
    const BLOCK: usize = 1024;

    let out = thread::scope(|scope| {
    for w in 0..workers {
        let tx = tx.clone();
        let stop = Arc::clone(&stop);
        let live = Arc::clone(&live);
        let total_trials = Arc::clone(&total_trials);
        let total_restarts = Arc::clone(&total_restarts);
        let total_mism = Arc::clone(&total_mism);
        scope.spawn(move || {
            let fp = &curve.fp;
            let mut state = seed ^ 0x9e37_79b9_7f4a_7c15
                ^ (w as u64 + 1).wrapping_mul(0x2545_f491_4f6c_dd1d);
            let mut next_u64 = || {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                state
            };
            let mut trials = 0u64;
            let mut restarts = 0u64;
            let mut mism = 0u64;
            let mut since = 0u64;
            let mut term = false;
            let mut cw: Option<Jac> = None;
            let mut aw = 0u64;
            let mut bw = 0u64;
            let mut pts: Vec<Jac> = Vec::with_capacity(BLOCK);
            let mut alphas: Vec<u64> = Vec::with_capacity(BLOCK);
            let mut zs: Vec<u64> = Vec::with_capacity(BLOCK);
            while !stop.load(Ordering::Relaxed) && trials < max_trials {
                if cw.is_none() {
                    let mut ok = false;
                    for _ in 0..8 {
                        let alpha = (next_u64() % (curve.n - 1)) + 1;
                        let beta = next_u64() % curve.n;
                        if let (Some(ag), Some(bq)) =
                            (curve.scalar_mul(alpha, g), curve.scalar_mul(beta, q))
                        {
                            if let Some(r) = curve.add(ag, bq) {
                                cw = Some(curve.jac_from_affine(r));
                                aw = alpha;
                                bw = beta;
                                term = false;
                                restarts += 1;
                                ok = true;
                                break;
                            }
                        }
                    }
                    if !ok {
                        break;
                    }
                }
                pts.clear();
                alphas.clear();
                let take = (max_trials - trials).min(BLOCK as u64) as usize;
                let mut produced = 0usize;
                while produced < take && !term {
                    let c = cw.expect("chain");
                    pts.push(c);
                    alphas.push(aw);
                    produced += 1;
                    match curve.jac_add_affine(c, g) {
                        Some(next) => {
                            cw = Some(next);
                            aw = if aw + 1 == curve.n { 0 } else { aw + 1 };
                        }
                        None => term = true,
                    }
                }
                trials += produced as u64;
                since += produced as u64;
                total_trials.fetch_add(produced as u64, Ordering::Relaxed);
                zs.clear();
                zs.extend(pts.iter().map(|p| p.z));
                fp.batch_inv(&mut zs);
                for (k, p) in pts.iter().enumerate() {
                    let zi = zs[k];
                    let zi2 = fp.mul(zi, zi);
                    let xa = fp.mul(p.x, zi2);
                    // Runner builds every graph with Membership::Hash and
                    // key_mont=false, so the canonical x is the key and no
                    // membership bitmap is consulted.
                    let key = fp.from_mont(xa);
                    let mut found: Option<(u32, u32, u64)> = None;
                    for g in graphs {
                        if let Some(&packed) = g.table.get(&key) {
                            found = Some(((packed >> shift) as u32,
                                         (packed & ((1u64 << shift) - 1)) as u32,
                                         u64::MAX));
                            break;
                        }
                    }
                    let Some((i, j, y3)) = found else { continue };
                    let y3 = if y3 == u64::MAX {
                        pair_sum_y(curve, fb, i as usize, j as usize)
                    } else {
                        y3
                    };
                    let ya = fp.mul(p.y, fp.mul(zi2, zi));
                    let s: i64 = if fp.from_mont(ya) == y3 { 1 } else { -1 };

                    let sum = curve.add(fb[i as usize], fb[j as usize]);
                    let consistent = match sum {
                        Some(sp) => {
                            if s == 1 { sp.x == xa && sp.y == ya } else { sp.x == xa && sp.y == fp.neg(ya) }
                        }
                        None => false,
                    };
                    if !consistent {
                        mism += 1;
                    }
                    let mut coeffs = vec![0u64; need_cols + 1];
                    let si = fexp.to_mont((s.rem_euclid(fexp.p as i64)) as u64);
                    let ai = i as usize / strides;
                    let aj = j as usize / strides;
                    let ti = fexp.to_mont(((i as usize % strides) + 1) as u64);
                    let tj = fexp.to_mont(((j as usize % strides) + 1) as u64);
                    let wi = fexp.mul(si, ti);
                    let wj = fexp.mul(si, tj);
                    if ai == aj {
                        coeffs[ai] = fexp.add(coeffs[ai], fexp.add(wi, wj));
                    } else {
                        coeffs[ai] = fexp.add(coeffs[ai], wi);
                        coeffs[aj] = fexp.add(coeffs[aj], wj);
                    }
                    coeffs[need_cols - 1] = fexp.neg(fexp.to_mont(bw % fexp.p));
                    coeffs[need_cols] = fexp.to_mont(alphas[k] % fexp.p);
                    let _ = tx.send(coeffs);
                }
                if term || since >= restart_every {
                    cw = None;
                    since = 0;
                }
            }
            total_restarts.fetch_add(restarts, Ordering::Relaxed);
            total_mism.fetch_add(mism, Ordering::Relaxed);
            live.fetch_sub(1, Ordering::Relaxed);
        });
    }
    drop(tx);

    let mut basis = Echelon::new(need_cols);
    let mut stats = CollectStats::default();
    let started = Instant::now();
    while live.load(Ordering::Relaxed) > 0 {
        let mut did = false;
        while let Ok(row) = rx.try_recv() {
            did = true;
            stats.hits += 1;
            let t = Instant::now();
            if basis.push(fexp, &row) {
                stats.independent_rows += 1;
            } else {
                stats.dependent_rows += 1;
            }
            stats.elimination_ms += t.elapsed().as_secs_f64() * 1e3;
        }
        if basis.rank() >= need_cols {
            stop.store(true, Ordering::Relaxed);
            break;
        }
        if total_trials.load(Ordering::Relaxed) >= max_trials {
            stop.store(true, Ordering::Relaxed);
            break;
        }
        if !did {
            thread::yield_now();
        }
    }
    while let Ok(row) = rx.try_recv() {
        stats.hits += 1;
        let t = Instant::now();
        if basis.push(fexp, &row) {
            stats.independent_rows += 1;
        } else {
            stats.dependent_rows += 1;
        }
        stats.elimination_ms += t.elapsed().as_secs_f64() * 1e3;
    }
    stats.trials = total_trials.load(Ordering::Relaxed);
    stats.restarts = total_restarts.load(Ordering::Relaxed);
    stats.sign_mismatches = total_mism.load(Ordering::Relaxed);
    stats.relation_wall_ms = started.elapsed().as_secs_f64() * 1e3;
    if basis.rank() >= need_cols {
        Some((basis, stats))
    } else {
        None
    }
    });
    out
}
'''

main = r'''
pub struct RhoReport { pub d: Option<u64>, pub iterations: u64, pub wall_ms: f64 }

fn main() {
    let seed: u64 = std::env::args().nth(1).unwrap().parse().unwrap();
    let p: u64 = std::env::args().nth(2).unwrap().parse().unwrap();
    let A: usize = std::env::args().nth(3).unwrap().parse().unwrap();
    let B: usize = std::env::args().nth(4).unwrap().parse().unwrap();
    let workers: usize = std::env::args().nth(5).map(|s| s.parse().unwrap()).unwrap_or(1);
    let build: usize = std::env::args().nth(6).map(|s| s.parse().unwrap()).unwrap_or(1);
    let inc: bool = std::env::args().nth(7).map(|s| s == "inc").unwrap_or(false);
    let need_ovr: Option<usize> = std::env::args().nth(8).map(|s| s.parse().unwrap());
    let base_seed: u64 = std::env::args().nth(9).map(|s| s.parse().unwrap())
        .unwrap_or_else(|| seed ^ 0x64);
    let curve = find_prime_order_curve(p, p - 3, 1, 4096).expect("prime-order curve");
    let mut x = 1u64;
    let g = loop { if let Some(pt) = curve.lift_x(x) { break pt; } x += 1; };
    let mut state = seed;
    let truth = (splitmix64(&mut state) % (curve.n - 1)) + 1;
    let q = curve.scalar_mul(truth, g).expect("target");
    // 11-bit packing in the mirror table caps N at 2048; the sharded
    // builder's packing is widened to 32/32 bits for N > 2048 (iteration
    // 11), selected by build > 1. The mirror path (build <= 1) stays 11.
    let shift: u32 = if build <= 1 { 11 } else { 32 };
    let cold = Instant::now();
    let t = Instant::now();
    let (base, _fixture_logs, _anchor_points) = build_anchor_base(&curve, g, A, B, base_seed);
    let fb_ms = t.elapsed().as_secs_f64() * 1000.0;
    let graphs: Vec<PairGraph> = if build <= 1 {
        vec![build_pair_graph(&curve, &base, Membership::Hash, false, false)]
    } else {
        build_pair_graph_sharded(&curve, &base, build, shift)
    };
    let graph_ms = graphs.iter().map(|g| g.build_ms).fold(0.0, f64::max);
    let fexp = Fp::new(curve.n);
    let need = need_ovr.unwrap_or(A + 1);
    let t = Instant::now();
    let mut d: Option<u64> = None;
    let mut verified = false;
    let mut rank = 0usize;
    let mut trials = 0u64;
    let mut hits = 0u64;
    let collected = if inc {
        collect_relations(&curve, g, q, &base, &graphs[0], &fexp,
                          need, B, 50_000_000, seed ^ 0x1c1c_1c1c, 1 << 14)
    } else {
        collect_relations_parallel(&curve, g, q, &base, &graphs, &fexp,
                                   need, B, 50_000_000,
                                   seed ^ 0x1c1c_1c1c, 1 << 14, workers, shift)
    };
    if let Some((basis, stats)) = collected {
        rank = basis.rank();
        trials = stats.trials;
        hits = stats.hits;
        if let Some(solved) = basis.solve(&fexp) {
            let dv = fexp.from_mont(solved[A]) % curve.n;
            verified = curve.scalar_mul(dv, g) == Some(q);
            d = Some(dv);
        }
    }
    let online_ms = t.elapsed().as_secs_f64() * 1000.0;
    let cold_ms = cold.elapsed().as_secs_f64() * 1000.0;
    println!("{{\"arm\":\"icpar\",\"seed\":{},\"p\":{},\"n\":{},\"a\":{},\"b\":{},\"gx\":{},\"gy\":{},\"qx\":{},\"qy\":{},\"workers\":{},\"build\":{},\"inc\":{},\"need\":{},\"d\":{},\"verified\":{},\"fixture_match\":{},\"rank\":{},\"relation_trials\":{},\"hits\":{},\"entries\":{},\"collapsed\":{},\"fb_ms\":{:.6},\"graph_ms\":{:.6},\"setup_ms\":{:.6},\"online_ms\":{:.6},\"cold_ms\":{:.6}}}",
             seed, p, curve.n, curve.fp.from_mont(curve.a), curve.fp.from_mont(curve.b),
             curve.fp.from_mont(g.x), curve.fp.from_mont(g.y),
             curve.fp.from_mont(q.x), curve.fp.from_mont(q.y), workers, build, inc, need,
             d.map(|x| x.to_string()).unwrap_or_else(|| "null".to_string()),
             verified, d == Some(truth), rank, trials, hits, graphs.iter().map(|g| g.entries).sum::<usize>(), graphs.iter().map(|g| g.collapsed).sum::<usize>(),
             fb_ms, graph_ms, fb_ms + graph_ms, online_ms, cold_ms);
    if !verified || d != Some(truth) { std::process::exit(2); }
    drop(graphs); drop(base);
    for rep in 0..5u64 {
        let all = Instant::now();
        let r = pollard_rho_brent_seeded(&curve, g, q, 200_000_000,
                                         0x9e37_79b9_7f4a_7c15 ^ rep.wrapping_mul(0x1_0000_0001_b3));
        let ok = r.d.map(|dv| curve.scalar_mul(dv, g) == Some(q)).unwrap_or(false);
        let total = all.elapsed().as_secs_f64() * 1000.0;
        println!("{{\"arm\":\"rho\",\"seed\":{},\"rep\":{},\"d\":{},\"verified\":{},\"iterations\":{},\"online_ms\":{:.6}}}",
                 seed, rep, r.d.map(|x| x.to_string()).unwrap_or_else(|| "null".to_string()),
                 ok, r.iterations, total);
    }
}
'''
Path(__file__).with_name('runner.rs').write_text(prefix + '\n' + parallel + '\n' + rho + '\n' + main)
print("wrote runner.rs")
