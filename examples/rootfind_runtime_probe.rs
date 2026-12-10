//! Runtime probe for the custom prime-field rootfinder on the frozen p31
//! control (`p = 2^31 - 1`, `E: y^2 = x^3 - 3x + 21`, `r = 2147487637`,
//! `G = (1391443431, 177979044)`, factor base A = 640).
//!
//! Measures, on this host, where the full-method wall goes and how the two
//! dominant phases scale:
//!
//! 1. **Prepare**: the bare `PairTable::build_negation_folded_prime_batch`
//!    wall, and the whole `rootfind-floor-batch-v1` `prepare` wall.
//! 2. **Relation collection**: `decompose_threaded` (scalar forks) and a
//!    lanes-fork harness (each worker runs `decompose_lanes` over its own
//!    target chunk) at 1/2/4/8/16 threads. Verdicts must equal the
//!    1-thread run on every target.
//!
//! Classification: engineering diagnostics on a shared host,
//! `[pcc:unverified]`. Charged `S` is unchanged by any arm here.
//!
//! ```text
//! CRYPTO_BUILD_GIT_COMMIT=$(git rev-parse HEAD) \
//! CRYPTO_BUILD_GIT_DIRTY=$(test -z "$(git status --porcelain)" && echo 0 || echo 1) \
//! RUSTFLAGS='-C target-cpu=native' cargo build --release \
//!   --example rootfind_runtime_probe
//! taskset -c 0-15 target/release/examples/rootfind_runtime_probe \
//!   --size 640 --targets 2048 --repeats 5
//! ```

use std::hint::black_box;
use std::time::Instant;

use crypto_lib::cryptanalysis::ic_boundary::{
    fp_p31_subexp_mersenne_instance, CountedGroup, FactorBase, GroupOps, OracleCounters, PairTable,
    PrimeCurve, PrimePoint,
};
use crypto_lib::cryptanalysis::ic_framework::plugins::PrimeAbscissaBase;
use crypto_lib::cryptanalysis::ic_framework::rootfind_floor::RootfindFloorOracle;
use crypto_lib::cryptanalysis::ic_framework::stages::{
    DecompositionOracle, FactorBaseBuilder, InstanceCtx, Params,
};
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use serde_json::json;

const M: u32 = 3;

fn median(v: &mut [u64]) -> u64 {
    v.sort_unstable();
    v[v.len() / 2]
}

fn main() -> Result<(), String> {
    let args: Vec<String> = std::env::args().collect();
    let get = |k: &str, d: &str| {
        args.iter()
            .position(|a| a == k)
            .and_then(|i| args.get(i + 1).cloned())
            .unwrap_or_else(|| d.to_string())
    };
    let size: usize = get("--size", "640").parse().unwrap();
    let n_targets: usize = get("--targets", "2048").parse().unwrap();
    let repeats: usize = get("--repeats", "5").parse().unwrap();
    let seed: u64 = get("--seed", "20261210").parse().unwrap();

    let inst = fp_p31_subexp_mersenne_instance();
    let g = &inst.curve;
    let generator = inst.generator_point();
    let ctx = InstanceCtx {
        group: g,
        generator,
        target: generator,
        r: inst.r,
        cofactor: inst.cofactor,
        group_order: inst.group_order,
        name: inst.name.clone(),
        field_degree: None,
    };
    let (fb_name, fb_params) = Params::parse_spec(&format!("prime-abscissa:size={size}"))?;
    assert_eq!(fb_name, "prime-abscissa");
    let mut fb_ops = GroupOps::default();
    let fb = PrimeAbscissaBase { instance: &inst }
        .build(&ctx, &fb_params, &mut fb_ops)
        .map_err(|e| e.to_string())?;
    eprintln!(
        "base: {} abscissae, {} points, fb charged adds {}",
        fb.abscissa_list.len(),
        fb.points.len(),
        fb_ops.adds
    );

    // Deterministic target stream: random multiples of G, as the walk
    // residuals are. Verdicts are whatever the oracle finds; the threading
    // arms must reproduce the 1-thread verdicts exactly.
    let mut rng = StdRng::seed_from_u64(seed);
    let mut scratch = GroupOps::default();
    let targets: Vec<PrimePoint> = (0..n_targets)
        .map(|_| {
            let k = rng.gen_range(1..inst.r);
            g.mul(&mut scratch, generator, k)
        })
        .collect();
    drop(scratch);

    // ── 1. Prepare walls ────────────────────────────────────────────
    let mut table_ns = Vec::with_capacity(repeats);
    let mut table_threaded_ns = Vec::with_capacity(repeats);
    let mut prepare_ns = Vec::with_capacity(repeats);
    let mut prepare_v2_ns = Vec::with_capacity(repeats);
    let mut table_entries = 0u64;
    for _ in 0..repeats {
        let t0 = Instant::now();
        let table = PairTable::build_negation_folded_prime_batch(g, &fb)?;
        table_ns.push(t0.elapsed().as_nanos() as u64);
        black_box(&table);
        table_entries = table.entries;

        let t0 = Instant::now();
        let table =
            PairTable::build_negation_folded_prime_batch_threaded(g, &fb, 8)?;
        table_threaded_ns.push(t0.elapsed().as_nanos() as u64);
        black_box(&table);

        let mut oracle = RootfindFloorOracle::new_batch_v1(M, &inst);
        let mut ops = GroupOps::default();
        let t1 = Instant::now();
        oracle
            .prepare(&ctx, &fb, &Params::default(), &mut ops)
            .map_err(|e| e.to_string())?;
        prepare_ns.push(t1.elapsed().as_nanos() as u64);
        black_box(&oracle);

        let mut oracle2 = RootfindFloorOracle::new_batch_v2(M, &inst, 8);
        let mut ops2 = GroupOps::default();
        let (v2_name, mut v2_params) =
            Params::parse_spec("rootfind-floor-batch-v2:m=3,threads=8").map_err(|e| e.to_string())?;
        let _ = v2_name;
        v2_params.0.insert("threads".into(), "8".into());
        let t2 = Instant::now();
        oracle2
            .prepare(&ctx, &fb, &v2_params, &mut ops2)
            .map_err(|e| e.to_string())?;
        prepare_v2_ns.push(t2.elapsed().as_nanos() as u64);
        black_box(&oracle2);
    }
    eprintln!(
        "prepare: table serial median {} ms (entries {table_entries}), table threaded(8) median {} ms",
        median(&mut table_ns.clone()) as f64 / 1e6,
        median(&mut table_threaded_ns.clone()) as f64 / 1e6,
    );
    // Threads sweep for the table builder: where does the parallel build
    // lose its scaling?
    for &t in &[1usize, 2, 4, 8, 16, 32] {
        let mut v = Vec::with_capacity(repeats);
        for _ in 0..repeats {
            let t0 = Instant::now();
            let table = PairTable::build_negation_folded_prime_batch_threaded(g, &fb, t)?;
            v.push(t0.elapsed().as_nanos() as u64);
            black_box(&table);
        }
        eprintln!("table threaded({t:2}) median {} ms", median(&mut v) as f64 / 1e6);
    }
    eprintln!(
        "prepare: full oracle v1 median {} ms, v2(threads=8) median {} ms",
        median(&mut prepare_ns.clone()) as f64 / 1e6,
        median(&mut prepare_v2_ns.clone()) as f64 / 1e6,
    );

    // ── 2. Collection scaling ───────────────────────────────────────
    let mut oracle = RootfindFloorOracle::new_batch_v1(M, &inst);
    let mut ops = GroupOps::default();
    oracle
        .prepare(&ctx, &fb, &Params::default(), &mut ops)
        .map_err(|e| e.to_string())?;

    // Reference verdicts, scalar single-thread.
    let mut ref_ops = GroupOps::default();
    let mut ref_counters = OracleCounters::default();
    let reference: Vec<Option<Vec<usize>>> = targets
        .iter()
        .map(|&t| {
            let mut w = oracle.fork_worker();
            w.decompose(&ctx, &fb, &mut ref_ops, &mut ref_counters, t)
        })
        .collect();
    let hits = reference.iter().filter(|w| w.is_some()).count();
    eprintln!(
        "targets: {n_targets}, hits {hits} ({:.1}%), reference scalar adds {}",
        100.0 * hits as f64 / n_targets as f64,
        ref_ops.adds
    );

    let mut rows = Vec::new();
    for &threads in &[1usize, 2, 4, 8, 16] {
        // (a) decompose_threaded: scalar forks.
        let mut threaded_ns = Vec::with_capacity(repeats);
        for _ in 0..repeats {
            let t0 = Instant::now();
            let out = oracle.decompose_threaded(&ctx, &fb, &targets, threads);
            threaded_ns.push(t0.elapsed().as_nanos() as u64);
            assert_eq!(
                out.len(),
                reference.len(),
                "threaded verdict count differs"
            );
            for (i, (a, b)) in out.iter().zip(&reference).enumerate() {
                assert_eq!(a.is_some(), b.is_some(), "verdict differs at {i}");
            }
            black_box(&out);
        }
        // (b) lanes-fork harness: each worker runs decompose_lanes over its
        // own chunk (the production batch path, forked).
        let mut lanes_ns = Vec::with_capacity(repeats);
        for _ in 0..repeats {
            let t0 = Instant::now();
            let out = lanes_threaded(&oracle, &ctx, &fb, &targets, threads);
            lanes_ns.push(t0.elapsed().as_nanos() as u64);
            for (i, (a, b)) in out.iter().zip(&reference).enumerate() {
                assert_eq!(a.is_some(), b.is_some(), "lanes verdict differs at {i}");
            }
            black_box(&out);
        }
        let t_med = median(&mut threaded_ns);
        let l_med = median(&mut lanes_ns);
        eprintln!(
            "threads {threads:2}: decompose_threaded median {:.3} ms ({:.3} ns/target), lanes-fork median {:.3} ms ({:.3} ns/target)",
            t_med as f64 / 1e6,
            t_med as f64 / n_targets as f64,
            l_med as f64 / 1e6,
            l_med as f64 / n_targets as f64,
        );
        rows.push(json!({
            "threads": threads,
            "threaded_median_ns": t_med,
            "threaded_ns_per_target": t_med as f64 / n_targets as f64,
            "lanes_median_ns": l_med,
            "lanes_ns_per_target": l_med as f64 / n_targets as f64,
        }));
    }

    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "size": size,
            "targets": n_targets,
            "hits": hits,
            "repeats": repeats,
            "seed": seed,
            "table_serial_median_ns": median(&mut table_ns),
            "table_threaded8_median_ns": median(&mut table_threaded_ns),
            "prepare_v1_median_ns": median(&mut prepare_ns),
            "prepare_v2_median_ns": median(&mut prepare_v2_ns),
            "scaling": rows,
        }))
        .unwrap()
    );
    Ok(())
}

/// Each worker forks the prepared oracle and runs `decompose_lanes` over
/// its own contiguous target chunk. Return order matches `targets`; the
/// charged work per target is the lanes path's own.
fn lanes_threaded(
    oracle: &RootfindFloorOracle<'_>,
    ctx: &InstanceCtx<PrimeCurve>,
    fb: &FactorBase<PrimePoint>,
    targets: &[PrimePoint],
    threads: usize,
) -> Vec<Option<Vec<usize>>> {
    let threads = threads.max(1).min(targets.len().max(1));
    let mut out = vec![None; targets.len()];
    if threads <= 1 || targets.len() <= 1 {
        let mut worker = oracle.fork_worker();
        let mut ops = GroupOps::default();
        let mut counters = OracleCounters::default();
        worker.decompose_lanes(ctx, fb, &mut ops, &mut counters, targets, &mut out);
        return out;
    }
    let chunk = targets.len().div_ceil(threads);
    std::thread::scope(|scope| {
        let mut rest_out = out.as_mut_slice();
        let mut rest_tgt = targets;
        while !rest_tgt.is_empty() {
            let n = chunk.min(rest_tgt.len());
            let (out_chunk, out_next) = rest_out.split_at_mut(n);
            let (tgt_chunk, tgt_next) = rest_tgt.split_at(n);
            rest_out = out_next;
            rest_tgt = tgt_next;
            scope.spawn(move || {
                let mut worker = oracle.fork_worker();
                let mut ops = GroupOps::default();
                let mut counters = OracleCounters::default();
                worker.decompose_lanes(ctx, fb, &mut ops, &mut counters, tgt_chunk, out_chunk);
            });
        }
    });
    out
}
