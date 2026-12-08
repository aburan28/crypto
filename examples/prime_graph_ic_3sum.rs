//! Paired A/B experiment: the triple-sum (3-decomposition) relation regime
//! against the incumbent pair-sum graph (2-sum) in the `ec_ic_graph` engine.
//!
//! Protocol (frozen before any run):
//! `research/prime_3sum_graph_ic_20261208/PROTOCOL.md`
//! (study `crypto-prime-3sum-graph-20261208`, PR #7385).
//!
//! ```bash
//! # frozen seed manifest — run first, commit before any solve run
//! cargo run --release --example prime_graph_ic_3sum -- --manifest-only
//!
//! # primary matrix: rungs 16/20/24 x reps 1..3 x arms 2sum/3sum + rho control
//! cargo run --release --example prime_graph_ic_3sum -- \
//!     --out research/prime_3sum_graph_ic_20261208/artifacts
//!
//! # + the pre-registered 24-bit crossover probe (B in {128, 256}, rep 1)
//! cargo run --release --example prime_graph_ic_3sum -- --secondary \
//!     --out research/prime_3sum_graph_ic_20261208/artifacts
//! ```
//!
//! Public synthetic known-answer only.  The scalar `d` is a validation-only
//! sidecar: it is used to *build* the public target `Q = [d]G`, never as
//! solver input.  Both arms see only `(curve, G, Q)`.  Development evidence
//! on a shared, non-isolated host: no vs_rho or crossover claim.

use crypto_lib::cryptanalysis::ec_ic_graph::{
    find_prime_order_curve, graph_ic_3sum_dlp, graph_ic_dlp, is_prime_u64,
    pollard_rho_brent_seeded, prime3sum_fixture_seed, prime3sum_master_seed, Affine, Curve64,
    GraphIcOptions,
};
use serde_json::{json, Value};
use std::time::Instant;

const STUDY: &str = "crypto-prime-3sum-graph-20261208";
const PROTOCOL_VERSION: &str = "v1";
const RUNGS: &[u32] = &[16, 20, 24];
/// Frozen ladder defaults (examples/prime_graph_ic_ladder.rs), PROTOCOL.md §3.
const FB_BY_RUNG: &[(u32, usize)] = &[(16, 64), (20, 160), (24, 400)];
const REPS: &[u8] = &[1, 2, 3];
const MAX_TRIALS: u64 = 50_000_000;
const RESTART_EVERY: u64 = 1 << 14;
const RHO_REPS: u64 = 9;

/// The source-defined u64 SplitMix64 of examples/prime_graph_ic_ladder.rs.
fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// PROTOCOL.md §3: largest prime p < 2^bits with p = 3 (mod 4).
fn rung_prime(bits: u32) -> u64 {
    let mut x = (1u64 << bits) - 1;
    while x % 4 != 3 {
        x -= 1;
    }
    while !is_prime_u64(x) {
        x -= 1;
    }
    x
}

struct Rung {
    bits: u32,
    p: u64,
    a_used: u64,
    preset: String,
    b_coef: u64,
    curve: Curve64,
    g: Affine,
    g_canon: (u64, u64),
    n: u64,
    fb_size: usize,
}

/// Deterministic rung construction (PROTOCOL.md §3): a = p-3 with the
/// ladder's coefficient fallback, prime order by BSGS scan, G = first x that
/// lifts with the canonical (smaller) +/-y.
fn build_rung(bits: u32, fb_size: usize) -> Rung {
    let p = rung_prime(bits);
    let mut a_try = (p - 3) % p;
    let mut preset = "a=-3".to_string();
    let mut found: Option<(Curve64, u64)> = None;
    for _ in 0..64 {
        if let Some(c) = find_prime_order_curve(p, a_try, 1, 4096) {
            found = Some((c, a_try));
            break;
        }
        a_try = (a_try + 1) % p;
        if a_try == 0 {
            a_try = 1;
        }
        preset = format!("generic a={a_try}");
    }
    let (curve, a_used) = found.expect("no prime-order curve found over the rung prime");
    let mut gx = 1u64;
    let g = loop {
        if let Some(pt) = curve.lift_x(gx) {
            break pt;
        }
        gx += 1;
    };
    let fp = curve.fp;
    Rung {
        bits,
        p,
        a_used,
        preset,
        b_coef: fp.from_mont(curve.b),
        curve,
        g,
        g_canon: (fp.from_mont(g.x), fp.from_mont(g.y)),
        n: curve.n,
        fb_size,
    }
}

/// PROTOCOL.md §4: fixture seed -> target sidecar d_true -> public Q.
fn target_for(rung: &Rung, rep: u8) -> (u64, u64, Affine, (u64, u64)) {
    let master = prime3sum_master_seed();
    let fixture = prime3sum_fixture_seed(&master, rung.p, rung.bits as u8, rep);
    let mut state = fixture;
    let d_true = (splitmix64(&mut state) % (rung.n - 1)) + 1;
    let q = rung.curve.scalar_mul(d_true, rung.g).expect("target");
    let q_canon = (rung.curve.fp.from_mont(q.x), rung.curve.fp.from_mont(q.y));
    (fixture, d_true, q, q_canon)
}

fn loadavg() -> String {
    std::fs::read_to_string("/proc/loadavg")
        .unwrap_or_default()
        .trim()
        .to_string()
}

fn vmhwm_kb() -> u64 {
    let s = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    for l in s.lines() {
        if let Some(v) = l.strip_prefix("VmHWM:") {
            return v.trim().trim_end_matches("kB").trim().parse().unwrap_or(0);
        }
    }
    0
}

fn cpu_model() -> String {
    std::fs::read_to_string("/proc/cpuinfo")
        .unwrap_or_default()
        .lines()
        .find_map(|l| l.strip_prefix("model name"))
        .map(|s| s.trim().to_string())
        .unwrap_or_else(|| "unknown".into())
}

fn engine_seed(fixture: u64) -> u64 {
    fixture ^ 0x1c1c_1c1c
}

/// One cold single-target cell of one arm.  Returns the full record and a
/// compact summary row.
fn run_cell(rung: &Rung, rep: u8, arm: &str) -> (Value, Value) {
    let (fixture, d_true, q, q_canon) = target_for(rung, rep);
    let opts = GraphIcOptions {
        fb_size: rung.fb_size,
        max_trials: MAX_TRIALS,
        seed: engine_seed(fixture),
        restart_every: RESTART_EVERY,
    };
    let load_before = loadavg();
    let rss_before = vmhwm_kb();
    let t0 = Instant::now();
    let (report, verified, rank, cold_total_ms, entries, collapsed): (
        Value,
        bool,
        usize,
        f64,
        usize,
        usize,
    ) = if arm == "2sum" {
        let r = graph_ic_dlp(&rung.curve, rung.g, q, &opts, &rung.preset);
        (
            serde_json::to_value(&r).unwrap(),
            r.verified_dg_eq_q,
            r.rank,
            r.stage_ms.total,
            r.pair_graph_entries,
            r.pair_graph_collapsed,
        )
    } else {
        let r = graph_ic_3sum_dlp(&rung.curve, rung.g, q, &opts, &rung.preset);
        (
            serde_json::to_value(&r).unwrap(),
            r.verified_dg_eq_q,
            r.rank,
            r.stage_ms.total,
            r.triple_entries,
            r.triple_collapsed,
        )
    };
    let harness_wall_ms = t0.elapsed().as_secs_f64() * 1e3;

    let record = json!({
        "study_id": STUDY,
        "protocol_version": PROTOCOL_VERSION,
        "arm": arm,
        "rung_bits": rung.bits,
        "replicate": rep,
        "p": rung.p.to_string(),
        "n": rung.n.to_string(),
        "a_used": rung.a_used.to_string(),
        "a_preset": rung.preset,
        "b_coef": rung.b_coef.to_string(),
        "generator": [rung.g_canon.0.to_string(), rung.g_canon.1.to_string()],
        "public_target_q": [q_canon.0.to_string(), q_canon.1.to_string()],
        "fixture_seed": fixture.to_string(),
        "target_seed": fixture.to_string(),
        "engine_seed": engine_seed(fixture).to_string(),
        "d_truth_validation_sidecar": d_true.to_string(),
        "max_trials_cap": MAX_TRIALS,
        "restart_every": RESTART_EVERY,
        "harness_wall_ms": harness_wall_ms,
        "cold_total_ms_internal": cold_total_ms,
        "loadavg_before": load_before,
        "loadavg_after": loadavg(),
        "vmhwm_kb_before": rss_before,
        "vmhwm_kb_after": vmhwm_kb(),
        "cpu_model": cpu_model(),
        "ic_report": report,
        "verified_dg_eq_q": verified,
        "claim_boundary": "public synthetic known-answer; development evidence on a shared non-isolated host; no vs_rho or crossover claim; no key recovery; no asymptotic claim",
    });
    let summary = json!({
        "rung_bits": rung.bits,
        "replicate": rep,
        "arm": arm,
        "fb_size": rung.fb_size,
        "table_entries": entries,
        "table_collapsed": collapsed,
        "cold_total_ms": cold_total_ms,
        "verified_dg_eq_q": verified,
        "rank": rank,
    });
    (record, summary)
}

/// Rho control on the identical public point: 9 independent Brent r-adding
/// walk samples (PROTOCOL.md §4), median/p10/p90, arm-independent.
fn run_rho(rung: &Rung, rep: u8) -> Value {
    let (fixture, d_true, q, q_canon) = target_for(rung, rep);
    let mut samples: Vec<f64> = Vec::new();
    let mut iters: Vec<u64> = Vec::new();
    let mut all_ok = true;
    let mut agrees_truth = true;
    for r in 0..RHO_REPS {
        let rr = pollard_rho_brent_seeded(
            &rung.curve,
            rung.g,
            q,
            50_000_000,
            0x9e37_79b9_7f4a_7c15 ^ r.wrapping_mul(0x1_0000_0001_b3),
        );
        let ok =
            rr.d.map(|d| rung.curve.scalar_mul(d, rung.g) == Some(q))
                .unwrap_or(false);
        all_ok &= ok;
        agrees_truth &= rr.d == Some(d_true);
        if ok {
            samples.push(rr.wall_ms);
            iters.push(rr.iterations);
        }
    }
    samples.sort_by(|a, b| a.partial_cmp(b).unwrap());
    iters.sort_unstable();
    let n = samples.len().max(1);
    let qtl = |f: f64| samples[((n as f64 - 1.0) * f).round() as usize];
    let it = iters.len();
    json!({
        "study_id": STUDY,
        "arm": "rho_control",
        "rung_bits": rung.bits,
        "replicate": rep,
        "p": rung.p.to_string(),
        "n": rung.n.to_string(),
        "public_target_q": [q_canon.0.to_string(), q_canon.1.to_string()],
        "fixture_seed": fixture.to_string(),
        "d_truth_validation_sidecar": d_true.to_string(),
        "samples": samples.len(),
        "all_verified": all_ok,
        "all_agree_d_truth": agrees_truth,
        "wall_ms_median": qtl(0.5),
        "wall_ms_p10": qtl(0.1),
        "wall_ms_p90": qtl(0.9),
        "iterations_median": if it == 0 { 0 } else { iters[(it - 1) / 2] },
        "walk_seed_derivation": "0x9e3779b97f4a7c15 ^ (rep * 0x100000001b3), rep in 0..9",
    })
}

fn write_json(path: &str, v: &Value) {
    if let Some(parent) = std::path::Path::new(path).parent() {
        let _ = std::fs::create_dir_all(parent);
    }
    std::fs::write(path, serde_json::to_string_pretty(v).unwrap()).expect("write artifact");
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let manifest_only = args.iter().any(|a| a == "--manifest-only");
    let secondary = args.iter().any(|a| a == "--secondary");
    let mut out = String::from("research/prime_3sum_graph_ic_20261208/artifacts");
    if let Some(pos) = args.iter().position(|a| a == "--out") {
        out = args.get(pos + 1).cloned().unwrap_or(out);
    }
    let master = prime3sum_master_seed();
    let master_hex: String = master.iter().map(|b| format!("{b:02x}")).collect();

    if manifest_only {
        let rung_primes: Vec<Value> = RUNGS
            .iter()
            .map(|&bits| json!({ "rung_bits": bits, "p": rung_prime(bits).to_string() }))
            .collect();
        let fixtures: Vec<Value> = RUNGS
            .iter()
            .flat_map(|&bits| {
                let p = rung_prime(bits);
                REPS.iter().map(move |&rep| {
                    json!({
                        "rung_bits": bits,
                        "p": p.to_string(),
                        "replicate": rep,
                        "fixture_seed": prime3sum_fixture_seed(&master, p, bits as u8, rep).to_string(),
                    })
                })
            })
            .collect();
        let manifest = json!({
            "study_id": STUDY,
            "protocol": "research/prime_3sum_graph_ic_20261208/PROTOCOL.md",
            "protocol_version": PROTOCOL_VERSION,
            "master_seed": master_hex,
            "master_seed_definition": "SHA-256 of UTF-8 'isogeny-labs/crypto/prime-3sum-graph/2026-12-08/v1'",
            "fixture_seed_derivation": "unsigned big-endian first eight bytes of SHA-256('prime-3sum/fixture/v1' || 0x00 || master32 || p u64 BE || rung u8 || rep u8); implemented in ec_ic_graph::prime3sum_fixture_seed",
            "prng_streams": {
                "target_sidecar": "source-defined u64 SplitMix64 (examples/prime_graph_ic_ladder.rs): d_true = splitmix64(fixture_seed) mod (n-1) + 1",
                "engine_walk": "GraphIcOptions.seed = fixture_seed ^ 0x1c1c1c1c for both arms; the walk sampler is table-independent, so both arms consume the identical walk sequence (paired streams)",
                "rho_control": "pollard_rho_brent_seeded walk seeds 0x9e3779b97f4a7c15 ^ (rep * 0x100000001b3), rep in 0..9",
            },
            "rung_primes": rung_primes,
            "fixtures": fixtures,
            "frozen": "2026-12-08, before any solve run",
        });
        let path = format!("{out}/../seed-manifest.json");
        write_json(&path, &manifest);
        println!("{path}");
        println!("{}", serde_json::to_string_pretty(&manifest).unwrap());
        return;
    }

    let mut summaries: Vec<Value> = Vec::new();
    let mut all_verified = true;

    // ── primary matrix ────────────────────────────────────────────────
    for &bits in RUNGS {
        let fb_size = FB_BY_RUNG
            .iter()
            .find(|(b, _)| *b == bits)
            .map(|(_, f)| *f)
            .expect("frozen B for rung");
        let rung = build_rung(bits, fb_size);
        eprintln!(
            "rung {bits}: p={} n={} a={} preset={} G=({},{}) B={fb_size}",
            rung.p, rung.n, rung.a_used, rung.preset, rung.g_canon.0, rung.g_canon.1
        );
        for &rep in REPS {
            // Interleaved arm order (PROTOCOL.md §5): odd reps 2sum first,
            // even reps 3sum first.
            let order: [&str; 2] = if rep % 2 == 1 {
                ["2sum", "3sum"]
            } else {
                ["3sum", "2sum"]
            };
            for arm in order {
                let (record, summary) = run_cell(&rung, rep, arm);
                let path = format!("{out}/rung{bits}_rep{rep}_{arm}.json");
                write_json(&path, &record);
                all_verified &= summary["verified_dg_eq_q"].as_bool().unwrap_or(false);
                eprintln!(
                    "  rep{rep} {arm}: cold {:.3} ms entries {} verified {}",
                    summary["cold_total_ms"].as_f64().unwrap_or(f64::NAN),
                    summary["table_entries"].as_u64().unwrap_or(0),
                    summary["verified_dg_eq_q"].as_bool().unwrap_or(false),
                );
                summaries.push(summary);
            }
            let rho = run_rho(&rung, rep);
            write_json(&format!("{out}/rung{bits}_rep{rep}_rho.json"), &rho);
            eprintln!(
                "  rep{rep} rho control: median {:.3} ms p10 {:.3} p90 {:.3} ({} samples, agree truth {})",
                rho["wall_ms_median"].as_f64().unwrap_or(f64::NAN),
                rho["wall_ms_p10"].as_f64().unwrap_or(f64::NAN),
                rho["wall_ms_p90"].as_f64().unwrap_or(f64::NAN),
                rho["samples"].as_u64().unwrap_or(0),
                rho["all_agree_d_truth"].as_bool().unwrap_or(false),
            );
        }
    }

    // ── secondary: pre-registered 24-bit crossover probe ─────────────
    if secondary {
        for &fb in &[128usize, 256] {
            let rung = build_rung(24, fb);
            for arm in ["2sum", "3sum"] {
                let (record, summary) = run_cell(&rung, 1, arm);
                let path = format!("{out}/rung24B{fb}_rep1_{arm}.json");
                write_json(&path, &record);
                all_verified &= summary["verified_dg_eq_q"].as_bool().unwrap_or(false);
                eprintln!(
                    "  [secondary] 24bit B={fb} {arm}: cold {:.3} ms entries {} verified {}",
                    summary["cold_total_ms"].as_f64().unwrap_or(f64::NAN),
                    summary["table_entries"].as_u64().unwrap_or(0),
                    summary["verified_dg_eq_q"].as_bool().unwrap_or(false),
                );
                summaries.push(summary);
            }
        }
    }

    let summary_doc = json!({
        "study_id": STUDY,
        "protocol_version": PROTOCOL_VERSION,
        "all_cells_verified": all_verified,
        "cells": summaries,
    });
    write_json(&format!("{out}/summary.json"), &summary_doc);
    println!("{}", serde_json::to_string_pretty(&summary_doc).unwrap());
    if !all_verified {
        std::process::exit(1);
    }
}
