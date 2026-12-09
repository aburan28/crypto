#!/usr/bin/env python3
"""Generate the standalone one-target online runner for the prime-field IC
standing study (research/prime_ic_online_20261209/PROTOCOL.md).

Concatenates the hot-path prefix of research/anchor64_20261201/anchor64.rs
(the same pattern as the 20261207 make_runner.py) with the Brent rho excerpt
of src/cryptanalysis/ec_ic_graph.rs and a phase-exclusive main(): the online
window opens after build_pair_graph and closes after coordinate-only
[d]G = Q verification. Deterministic: same sources -> same runner.rs.
"""
from pathlib import Path

root = Path(__file__).resolve().parents[2]
anchor = (root / 'research/anchor64_20261201/anchor64.rs').read_text()
graph = (root / 'src/cryptanalysis/ec_ic_graph.rs').read_text()
prefix = anchor.split('\nfn main() {', 1)[0]
rho = graph[graph.index('pub fn pollard_rho_brent_seeded('):graph.index('// ── end-to-end solve')]

main = r'''
pub struct RhoReport { pub d: Option<u64>, pub iterations: u64, pub wall_ms: f64 }

fn main() {
    let seed: u64 = std::env::args().nth(1).unwrap().parse().unwrap();
    let p: u64 = std::env::args().nth(2).unwrap().parse().unwrap();
    let A: usize = std::env::args().nth(3).unwrap().parse().unwrap();
    let B: usize = std::env::args().nth(4).unwrap().parse().unwrap();
    let need: usize = std::env::args().nth(5).map(|s| s.parse().unwrap())
        .unwrap_or(A + 1);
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
    let graph = build_pair_graph(&curve, &base, Membership::Hash, false, false);
    let graph_ms = graph.build_ms;
    let fexp = Fp::new(curve.n);
    let t = Instant::now();
    let mut d: Option<u64> = None;
    let mut verified = false;
    let mut rank = 0usize;
    let mut trials = 0u64;
    let mut hits = 0u64;
    if let Some((basis, stats)) = collect_relations(&curve, g, q, &base, &graph, &fexp,
                                                    need, B, 50_000_000, seed ^ 0x1c1c_1c1c, 1 << 14) {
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
    println!("{{\"arm\":\"ic\",\"seed\":{},\"p\":{},\"n\":{},\"a\":{},\"b\":{},\"gx\":{},\"gy\":{},\"qx\":{},\"qy\":{},\"d\":{},\"verified\":{},\"fixture_match\":{},\"rank\":{},\"relation_trials\":{},\"hits\":{},\"fb_ms\":{:.6},\"graph_ms\":{:.6},\"setup_ms\":{:.6},\"online_ms\":{:.6},\"cold_ms\":{:.6}}}",
             seed, p, curve.n, curve.fp.from_mont(curve.a), curve.fp.from_mont(curve.b),
             curve.fp.from_mont(g.x), curve.fp.from_mont(g.y),
             curve.fp.from_mont(q.x), curve.fp.from_mont(q.y),
             d.map(|x| x.to_string()).unwrap_or_else(|| "null".to_string()),
             verified, d == Some(truth), rank, trials, hits,
             fb_ms, graph_ms, fb_ms + graph_ms, online_ms, cold_ms);
    if !verified || d != Some(truth) { std::process::exit(2); }
    if seed == 730001 || seed == 730002 || seed == 730003 {
        let t2 = Instant::now();
        let (ms2, d2, ok2) = match collect_relations(&curve, g, q, &base, &graph, &fexp,
                                                     need, B, 50_000_000, seed ^ 0x1c1c_1c1c, 1 << 14) {
            Some((basis2, _)) => match basis2.solve(&fexp) {
                Some(s2) => { let dv = fexp.from_mont(s2[A]) % curve.n;
                              (t2.elapsed().as_secs_f64() * 1000.0, Some(dv), curve.scalar_mul(dv, g) == Some(q)) }
                None => (t2.elapsed().as_secs_f64() * 1000.0, None, false),
            },
            None => (t2.elapsed().as_secs_f64() * 1000.0, None, false),
        };
        println!("{{\"arm\":\"ic_aarep\",\"seed\":{},\"online_ms\":{:.6},\"d\":{},\"verified\":{}}}",
                 seed, ms2, d2.map(|x| x.to_string()).unwrap_or_else(|| "null".to_string()), ok2);
    }
    drop(graph); drop(base);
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
Path(__file__).with_name('runner.rs').write_text(prefix + '\n' + rho + '\n' + main)
print("wrote runner.rs")
