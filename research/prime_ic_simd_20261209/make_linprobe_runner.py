#!/usr/bin/env python3
"""Generate the linear-probe build runner (iteration 5 of the prime-field IC
loop). Build-cost probe (research/prime_ic_simd_20261209/probe.rs) split the
serial build at N=1536/31-bit into slope math 18.5 ms and table inserts
38.6 ms (wide FxMap), with packed 25.6 ms and linear-probe open addressing
21.5 ms: inserts, not the slope math, dominate at large N. This generator
swaps the pair-sum table for a linear-probe open-addressing array (keys and
packed (i<<11)|j values in parallel Vec<u64>, load factor 0.5, x3 == 0 pairs
skipped - probability ~1/n, harmless), keeps the iteration-2/3 parallel
walk-chain collector (probe side linear-probes the same array; y recomputed
on hit via pair_sum_y, the mirror's packed-mode precedent), and keeps the
phase-exclusive one-target windows.

Usage: make_linprobe_runner.py  (writes runner.rs)
"""
from pathlib import Path

root = Path(__file__).resolve().parents[2]
anchor = (root / 'research/anchor64_20261201/anchor64.rs').read_text()
graph = (root / 'src/cryptanalysis/ec_ic_graph.rs').read_text()
prefix = anchor.split('\nfn main() {', 1)[0]
rho = graph[graph.index('pub fn pollard_rho_brent_seeded('):graph.index('// ── end-to-end solve')]

lin = r'''
/// Linear-probe open-addressing pair-sum table: `keys[idx]` holds the
/// canonical x of a pair sum (0 = empty; x3 == 0 pairs are skipped,
/// probability ~1/n), `vals[idx]` the packed `(i << 11) | j`. Load factor is
/// 0.5 (capacity = 2 * pairs), so linear probes average ~1.5 sequential
/// loads. Build cost probe (probe.rs, N=1536/31-bit): inserts 21.5 ms here
/// vs 38.6 ms for the wide FxMap and 25.6 ms for packed FxMap.
pub struct LinGraph {
    pub keys: Vec<u64>,
    pub vals: Vec<u64>,
    pub mask: usize,
    pub entries: usize,
    pub build_ms: f64,
}

pub fn build_pair_graph_lin(curve: &Curve64, fb: &[Affine]) -> LinGraph {
    let t_build = Instant::now();
    let fp = &curve.fp;
    let b = fb.len();
    let pairs = b.saturating_mul(b - 1) / 2 + b; // + doubles
    let cap = (pairs * 2).next_power_of_two().max(16);
    let mut keys = vec![0u64; cap];
    let mut vals = vec![0u64; cap];
    let per_chunk = 1usize << 16;
    let mut num: Vec<u64> = Vec::with_capacity(per_chunk);
    let mut den: Vec<u64> = Vec::with_capacity(per_chunk);
    let mut owners: Vec<(u32, u32, bool)> = Vec::with_capacity(per_chunk);
    let mut entries = 0usize;
    let mut flush = |num: &mut Vec<u64>,
                     den: &mut Vec<u64>,
                     owners: &mut Vec<(u32, u32, bool)>,
                     keys: &mut Vec<u64>,
                     vals: &mut Vec<u64>,
                     mask: usize,
                     entries: &mut usize| {
        fp.batch_inv(den);
        for ((n, d), (i, j, is_double)) in num.iter().zip(den.iter()).zip(owners.iter()) {
            let lambda = fp.mul(*n, *d);
            let x3 = if *is_double {
                fp.sub(
                    fp.sub(fp.mul(lambda, lambda), fb[*i as usize].x),
                    fb[*i as usize].x,
                )
            } else {
                fp.sub(
                    fp.sub(fp.mul(lambda, lambda), fb[*i as usize].x),
                    fb[*j as usize].x,
                )
            };
            let x3 = fp.from_mont(x3);
            if x3 == 0 {
                continue;
            }
            let mut idx = (x3 as usize) & mask;
            while keys[idx] != 0 {
                if keys[idx] == x3 {
                    break;
                }
                idx = (idx + 1) & mask;
            }
            if keys[idx] == 0 {
                keys[idx] = x3;
                vals[idx] = ((*i as u64) << 11) | (*j as u64);
                *entries += 1;
            }
        }
        num.clear();
        den.clear();
        owners.clear();
    };
    for i in 0..b {
        let pi = fb[i];
        let x2 = fp.mul(pi.x, pi.x);
        num.push(fp.add(fp.add(fp.double(x2), x2), curve.a));
        den.push(fp.double(pi.y));
        owners.push((i as u32, i as u32, true));
        if num.len() == per_chunk {
            flush(&mut num, &mut den, &mut owners, &mut keys, &mut vals, cap - 1, &mut entries);
        }
        for j in (i + 1)..b {
            let pj = fb[j];
            let dx = fp.sub(pj.x, pi.x);
            num.push(fp.sub(pj.y, pi.y));
            den.push(dx);
            owners.push((i as u32, j as u32, false));
            if num.len() == per_chunk {
                flush(&mut num, &mut den, &mut owners, &mut keys, &mut vals, cap - 1, &mut entries);
            }
        }
    }
    if !num.is_empty() {
        flush(&mut num, &mut den, &mut owners, &mut keys, &mut vals, cap - 1, &mut entries);
    }
    LinGraph { keys, vals, mask: cap - 1, entries, build_ms: t_build.elapsed().as_secs_f64() * 1e3 }
}

/// Parallel walk-chain collector probing a linear-probe table (y recomputed
/// on hit via pair_sum_y, the mirror's packed-mode precedent). Row layout and
/// invariance contract as in the iteration-3 collector.
#[allow(clippy::too_many_arguments)]
pub fn collect_relations_lin(
    curve: &Curve64,
    g: Affine,
    q: Affine,
    fb: &[Affine],
    lin: &LinGraph,
    fexp: &Fp,
    need_cols: usize,
    strides: usize,
    max_trials: u64,
    seed: u64,
    restart_every: u64,
    workers: usize,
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

    thread::scope(|scope| {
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
                        let key = fp.from_mont(xa);
                        let mut idx = (key as usize) & lin.mask;
                        let hit = loop {
                            if lin.keys[idx] == 0 {
                                break None;
                            }
                            if lin.keys[idx] == key {
                                break Some(lin.vals[idx]);
                            }
                            idx = (idx + 1) & lin.mask;
                        };
                        let Some(packed) = hit else { continue };
                        let i = (packed >> 11) as u32;
                        let j = (packed & 0x7ff) as u32;
                        let y3 = pair_sum_y(curve, fb, i as usize, j as usize);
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
    })
}
'''

main = r'''
pub struct RhoReport { pub d: Option<u64>, pub iterations: u64, pub wall_ms: f64 }

fn main() {
    let seed: u64 = std::env::args().nth(1).unwrap().parse().unwrap();
    let p: u64 = std::env::args().nth(2).unwrap().parse().unwrap();
    let A: usize = std::env::args().nth(3).unwrap().parse().unwrap();
    let B: usize = std::env::args().nth(4).unwrap().parse().unwrap();
    let workers: usize = std::env::args().nth(5).map(|s| s.parse().unwrap()).unwrap_or(4);
    let curve = find_prime_order_curve(p, p - 3, 1, 4096).expect("prime-order curve");
    let mut x = 1u64;
    let g = loop { if let Some(pt) = curve.lift_x(x) { break pt; } x += 1; };
    let mut state = seed;
    let truth = (splitmix64(&mut state) % (curve.n - 1)) + 1;
    let q = curve.scalar_mul(truth, g).expect("target");
    let cold = Instant::now();
    let t = Instant::now();
    let (base, _fixture_logs, _anchor_points) = build_anchor_base(&curve, g, A, B, seed ^ 0x64);
    let fb_ms = t.elapsed().as_secs_f64() * 1000.0;
    let lin = build_pair_graph_lin(&curve, &base);
    let graph_ms = lin.build_ms;
    let fexp = Fp::new(curve.n);
    let t = Instant::now();
    let mut d: Option<u64> = None;
    let mut verified = false;
    let mut rank = 0usize;
    let mut trials = 0u64;
    let mut hits = 0u64;
    let mut indep = 0u64;
    let mut dep = 0u64;
    let mut mism = 0u64;
    if let Some((basis, stats)) = collect_relations_lin(&curve, g, q, &base, &lin, &fexp,
                                                        A + 1, B, 50_000_000,
                                                        seed ^ 0x1c1c_1c1c, 1 << 14, workers) {
        rank = basis.rank();
        trials = stats.trials;
        hits = stats.hits;
        indep = stats.independent_rows;
        dep = stats.dependent_rows;
        mism = stats.sign_mismatches;
        if let Some(solved) = basis.solve(&fexp) {
            let dv = fexp.from_mont(solved[A]) % curve.n;
            verified = curve.scalar_mul(dv, g) == Some(q);
            d = Some(dv);
        }
    }
    let online_ms = t.elapsed().as_secs_f64() * 1000.0;
    let cold_ms = cold.elapsed().as_secs_f64() * 1000.0;
    println!("{{\"arm\":\"lin\",\"seed\":{},\"p\":{},\"n\":{},\"a\":{},\"b\":{},\"gx\":{},\"gy\":{},\"qx\":{},\"qy\":{},\"workers\":{},\"d\":{},\"verified\":{},\"fixture_match\":{},\"rank\":{},\"relation_trials\":{},\"hits\":{},\"indep\":{},\"dep\":{},\"mism\":{},\"fb_ms\":{:.6},\"graph_ms\":{:.6},\"setup_ms\":{:.6},\"online_ms\":{:.6},\"cold_ms\":{:.6}}}",
             seed, p, curve.n, curve.fp.from_mont(curve.a), curve.fp.from_mont(curve.b),
             curve.fp.from_mont(g.x), curve.fp.from_mont(g.y),
             curve.fp.from_mont(q.x), curve.fp.from_mont(q.y), workers,
             d.map(|x| x.to_string()).unwrap_or_else(|| "null".to_string()),
             verified, d == Some(truth), rank, trials, hits, indep, dep, mism,
             fb_ms, graph_ms, fb_ms + graph_ms, online_ms, cold_ms);
    if !verified || d != Some(truth) { std::process::exit(2); }
    drop(lin); drop(base);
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
Path(__file__).with_name('runner.rs').write_text(prefix + '\n' + lin + '\n' + rho + '\n' + main)
print("wrote runner.rs")
