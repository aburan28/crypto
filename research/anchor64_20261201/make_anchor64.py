#!/usr/bin/env python3
"""Assemble `anchor64.rs` from the charged 1024-target runner.

The only changes to the engine prefix are:
  * `collect_relations` takes a `strides` argument and maps each base index
    i -> anchor (i / strides), stride (i % strides + 1), so a relation row
    becomes a row in 64 anchor logs + d instead of 1,536 base logs + d;
  * the driver builds the base as 64 anchors x 24 strides, solves 65
    unknowns, expands the base logs, and runs the unchanged 1024-target
    descent.
"""
import pathlib
import re

HERE = pathlib.Path(__file__).resolve().parent
SRC = (HERE.parent / "prime31_bitmap_20261123" / "corpus.rs").read_text()

start = SRC.index("pub fn collect_relations(")
end = SRC.index("\nconst NOMOD0: bool = true;", start)
head = SRC[:start]
func = SRC[start:end]
tail = SRC[end:]

# 1. Add the strides parameter to the collector.
sig_old = "    need_cols: usize,\n    max_trials: u64,"
sig_new = "    need_cols: usize,\n    strides: usize,\n    max_trials: u64,"
assert func.count(sig_old) == 1
func = func.replace(sig_old, sig_new)

# 2. Replace the base-index coefficients with anchor/stride coefficients.
coef_re = re.compile(
    r"            let mut coeffs = vec!\[0u64; need_cols \+ 1\];.*?"
    r"coeffs\[need_cols\] = fexp\.to_mont\(alphas\[k\] % fexp\.p\);",
    re.S,
)
coef_new = '''            let mut coeffs = vec![0u64; need_cols + 1];
            let si = fexp.to_mont((s.rem_euclid(fexp.p as i64)) as u64);
            // A base point at index i is (i % strides + 1) * A_(i / strides),
            // so the row coefficient on anchor a is s * stride.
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
            coeffs[need_cols - 1] = fexp.neg(fexp.to_mont(bw[k % WALKS] % fexp.p));
            coeffs[need_cols] = fexp.to_mont(alphas[k] % fexp.p);'''
func2, nsub = coef_re.subn(coef_new, func)
assert nsub == 1, nsub
func = func2

BUILD = r'''
/// Base of `anchors * strides` points: P_{a,t} = t * A_a.
/// The anchor logs `a_a` are known here only for the known-answer check; the
/// collector sees the points alone and must solve for them.
fn build_anchor_base(
    curve: &Curve64,
    g: Affine,
    anchors: usize,
    strides: usize,
    seed: u64,
) -> (Vec<Affine>, Vec<u64>, Vec<Affine>) {
    let n = curve.n;
    let mut state = seed ^ 0x00a1_c4e0_64b4_5e11;
    let mut pts = Vec::with_capacity(anchors * strides);
    let mut logs = Vec::with_capacity(anchors);
    let mut aps = Vec::with_capacity(anchors);
    for _ in 0..anchors {
        let a = (splitmix64(&mut state) % (n - 1)) + 1;
        let ap = curve.scalar_mul(a, g).expect("anchor");
        logs.push(a);
        aps.push(ap);
        let mut p = ap;
        for _t in 0..strides {
            pts.push(p);
            p = curve.add(p, ap).expect("nonzero multiple");
        }
    }
    (pts, logs, aps)
}
'''

MAIN = r'''
fn main() {
    let argv: Vec<String> = std::env::args().collect();
    let mut p = 2147483647u64;
    let mut seed = 20261123u64;
    let mut anchors = 64usize;
    let mut strides = 24usize;
    let mut targets = 1024usize;
    let mut desc_block = 1024usize;
    let mut mem = Membership::Hash;
    let mut restart_after = 8192u64;
    let mut i = 1;
    while i < argv.len() {
        match argv[i].as_str() {
            "--p" => { p = argv[i + 1].parse().unwrap(); i += 2; }
            "--seed" => { seed = argv[i + 1].parse().unwrap(); i += 2; }
            "--anchors" => { anchors = argv[i + 1].parse().unwrap(); i += 2; }
            "--strides" => { strides = argv[i + 1].parse().unwrap(); i += 2; }
            "--targets" => { targets = argv[i + 1].parse().unwrap(); i += 2; }
            "--desc-block" => { desc_block = argv[i + 1].parse().unwrap(); i += 2; }
            "--restart-after" => { restart_after = argv[i + 1].parse().unwrap(); i += 2; }
            "--membership" => {
                mem = match argv[i + 1].as_str() {
                    "hash" => Membership::Hash,
                    "bitmap" => Membership::Bitmap,
                    "prefilter" => Membership::Prefilter,
                    o => panic!("membership {o}"),
                };
                i += 2;
            }
            o => panic!("arg {o}"),
        }
    }

    let curve = find_prime_order_curve(p, p - 3, 1, 4096).expect("prime-order curve");
    let mut gx = 1u64;
    let g = loop {
        if let Some(pt) = curve.lift_x(gx) { break pt; }
        gx += 1;
    };
    let fp = curve.fp;
    let n = curve.n;
    let mut state = seed;
    let d0 = (splitmix64(&mut state) % (n - 1)) + 1;
    let q0 = curve.scalar_mul(d0, g).expect("setup target");

    let t0 = Instant::now();
    let (fbpoints, alogs, aps) = build_anchor_base(&curve, g, anchors, strides, seed ^ 0x64);
    let fb_ms = t0.elapsed().as_secs_f64() * 1e3;

    let graph = build_pair_graph(&curve, &fbpoints, mem, false, false);

    let unknowns = anchors + 1;
    let fexp = Fp::new(n);
    let t1 = Instant::now();
    let got = collect_relations(
        &curve, g, q0, &fbpoints, &graph, &fexp, unknowns, strides, 50_000_000,
        seed ^ 0x1c1c_1c1c, 1 << 14,
    );
    let relations_ms = t1.elapsed().as_secs_f64() * 1e3;
    let Some((basis, stats)) = got else {
        println!("{{\"failed\":\"no full rank\",\"anchors\":{},\"strides\":{},\"unknowns\":{},\"trials\":{},\"hits\":{}}}",
                 anchors, strides, unknowns, 0, 0);
        std::process::exit(1);
    };
    let t2 = Instant::now();
    let sol = basis.solve(&fexp).expect("singular");
    let la_ms = t2.elapsed().as_secs_f64() * 1e3;
    let l: Vec<u64> = (0..anchors).map(|a| fexp.from_mont(sol[a]) % n).collect();
    let d0_solved = fexp.from_mont(sol[unknowns - 1]) % n;

    // Expand the 64 anchor logs to the 1,536 base logs.
    let mut u = Vec::with_capacity(fbpoints.len());
    for k in 0..fbpoints.len() {
        let a = k / strides;
        let t = ((k % strides) + 1) as u64;
        u.push((l[a] * t) % n);
    }

    let mut checked = 0usize;
    let mut good = 0usize;
    for a in 0..anchors {
        checked += 1;
        if curve.scalar_mul(l[a], g) == Some(aps[a]) { good += 1; }
    }
    let mut bchecked = 0usize;
    let mut bgood = 0usize;
    for k in 0..fbpoints.len() {
        bchecked += 1;
        if curve.scalar_mul(u[k], g) == Some(fbpoints[k]) { bgood += 1; }
    }
    let (probe, _, _) = descend_many(
        &curve, g, &fbpoints, &graph, &fexp, &u, &[q0], seed ^ 7, restart_after,
    );
    let setup_ok = probe[0].map(|d| d == d0).unwrap_or(false);

    let mut tstate = seed ^ 0x5eed_c0de_1024;
    let mut qs: Vec<(u64, Affine)> = Vec::with_capacity(targets);
    let tgen = Instant::now();
    for _ in 0..targets {
        let dk = (splitmix64(&mut tstate) % (n - 1)) + 1;
        let qk = curve.scalar_mul(dk, g).expect("target");
        qs.push((dk, qk));
    }
    let target_gen_ms = tgen.elapsed().as_secs_f64() * 1e3;
    let qpts: Vec<Affine> = qs.iter().map(|x| x.1).collect();

    let td = Instant::now();
    let mut recovered: Vec<Option<u64>> = Vec::with_capacity(targets);
    let mut trials = 0u64;
    let mut restarts = 0u64;
    let block = desc_block.max(1);
    for chunk in qpts.chunks(block) {
        let (rec, t, r) = descend_many(
            &curve, g, &fbpoints, &graph, &fexp, &u, chunk, seed, restart_after,
        );
        recovered.extend(rec);
        trials += t;
        restarts += r;
    }
    let descent_total_ms = td.elapsed().as_secs_f64() * 1e3;
    let mut ok = 0usize;
    let mut mismatch = 0usize;
    let mut failed = 0usize;
    for (k, (d_true, _)) in qs.iter().enumerate() {
        match recovered[k] {
            Some(d) => {
                ok += 1;
                if d != *d_true { mismatch += 1; }
            }
            None => failed += 1,
        }
    }
    let setup_ms = fb_ms + graph.build_ms + relations_ms + la_ms;
    let charged_total_ms = setup_ms + descent_total_ms;
    println!(
        "{{\"mode\":\"anchor64\",\"p\":{},\"n\":{},\"anchors\":{},\"strides\":{},\"fb\":{},\
         \"membership\":\"{:?}\",\"seed\":{},\"targets\":{},\"desc_block\":{},\
         \"rank\":{},\"unknowns\":{},\"trials\":{},\"hits\":{},\"indep\":{},\"dep\":{},\
         \"restarts\":{},\"sign_mismatch\":{},\"anchor_logs\":\"{}/{}\",\"base_logs\":\"{}/{}\",\
         \"setup_target_ok\":{},\"all_targets_ok\":{},\"targets_ok\":{},\"rho_mismatch\":{},\"failed\":{},\
         \"descent_trials\":{},\"descent_trials_per_target\":{:.3},\"descent_restarts\":{},\
         \"setup_ms\":{:.3},\"factor_base_ms\":{:.3},\"pair_graph_ms\":{:.3},\"relations_ms\":{:.3},\
         \"la_ms\":{:.3},\"target_gen_ms\":{:.3},\"descent_total_ms\":{:.3},\
         \"charged_total_ms\":{:.3},\"target_ms\":170.113,\"ratio_to_target\":{:.4},\
         \"walk_ms\":{:.3},\"batch_inv_ms\":{:.3},\"normalize_ms\":{:.3},\"elimination_ms\":{:.3},\
         \"entries\":{},\"collapsed\":{}}}",
        fp.p, n, anchors, strides, fbpoints.len(), mem, seed, targets, desc_block,
        basis.rank(), unknowns, stats.trials, stats.hits, stats.independent_rows, stats.dependent_rows,
        stats.restarts, stats.sign_mismatches, good, checked, bgood, bchecked,
        setup_ok, ok == targets && mismatch == 0 && failed == 0, ok, mismatch, failed,
        trials, trials as f64 / targets as f64, restarts,
        setup_ms, fb_ms, graph.build_ms, relations_ms,
        la_ms, target_gen_ms, descent_total_ms,
        charged_total_ms, charged_total_ms / 170.113,
        stats.walk_ms, stats.batch_inv_ms, stats.normalize_ms, stats.elimination_ms,
        graph.entries, graph.collapsed
    );
    if !(ok == targets && mismatch == 0 && failed == 0 && good == checked && bgood == bchecked && setup_ok) {
        std::process::exit(1);
    }
}
'''

main_start = tail.index("fn main()")
tail = tail[:main_start] + MAIN

out = head + func + BUILD + tail
(HERE / "anchor64.rs").write_text(out)
print("wrote", HERE / "anchor64.rs", len(out), "bytes")
