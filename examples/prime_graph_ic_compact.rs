//! Paired A/B experiment: compact open-addressing pair-sum table (16 B/entry,
//! sign via witness recomputation) against the incumbent `std::HashMap` pair
//! graph in the `ec_ic_graph` engine, plus a walk-interleaving (latency
//! hiding) axis.
//!
//! Protocol (frozen before any run):
//! `research/prime_compact_table_20261209/PROTOCOL.md`
//! (study `crypto-prime-compact-table-20261209`, PR #7425).
//!
//! ```bash
//! # frozen seed manifest — run first, commit before any solve run
//! cargo run --release --example prime_graph_ic_compact -- --manifest-only
//!
//! # primary matrix + B-retune + 44-bit ceiling attempt
//! cargo run --release --example prime_graph_ic_compact -- \
//!     --out research/prime_compact_table_20261209/artifacts
//! ```
//!
//! Public synthetic known-answer only.  The scalar `d` is a validation-only
//! sidecar: it is used to *build* the public target `Q = [d]G`, never as
//! solver input.  Both arms see only `(curve, G, Q)`.  Development evidence
//! on a shared, non-isolated host: no vs_rho or crossover claim.

use crypto_lib::cryptanalysis::ec_ic_graph::{
    find_prime_order_curve, graph_ic_compact_cfg_dlp, graph_ic_compact_dlp,
    graph_ic_compact_pf_dlp, graph_ic_dlp_walks, is_prime_u64, pollard_rho_brent_seeded,
    primecompact_fixture_seed, primecompact_master_seed, Affine, CompactCfg, CompactDlpCfg,
    CompactPrefetch, Curve64, GraphIcOptions,
};
use serde_json::{json, Value};
use std::time::Instant;

const STUDY: &str = "crypto-prime-compact-table-20261209";
const PROTOCOL_VERSION: &str = "v1";
/// (rung bits, frozen B) — the ledger's tuned points (fb_size_by_bits).
const RUNGS: &[(u32, usize)] = &[(31, 1536), (34, 2048), (36, 3072)];
const REPS: &[u8] = &[1, 2, 3];
const RHO_REPS: u64 = 3;
const MAX_TRIALS: u64 = 6_000_000_000;
const RESTART_EVERY: u64 = 1 << 14;
/// Stretch: the ledger's 44-bit anchor rung.
const CEILING_BITS: u32 = 44;
const CEILING_B: usize = 24576;
/// Secondary: 31-bit B-retune grid (the denser build shifts the optimum).
const RETUNE_BITS: u32 = 31;
const RETUNE_BS: &[usize] = &[2048, 3072];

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
    while x % 4 != 3 || !is_prime_u64(x) {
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

/// Deterministic rung construction (PROTOCOL.md §3).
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
    let master = primecompact_master_seed();
    let fixture = primecompact_fixture_seed(&master, rung.p, rung.bits as u8, rep);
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

/// One cold single-target cell of one arm at one walk count.  Returns the
/// full record and a compact summary row.
fn run_cell(rung: &Rung, rep: u8, arm: &str, walks: usize, tag: &str) -> (Value, Value) {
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
    let (report, verified, rank, cold_total_ms, table_desc, stats_desc): (
        Value,
        bool,
        usize,
        f64,
        Value,
        Value,
    ) = if arm == "prefetch" {
        let r = graph_ic_compact_pf_dlp(&rung.curve, rung.g, q, &opts, &rung.preset, walks);
        let td = json!({
            "capacity": r.compact_capacity,
            "entries": r.compact_entries,
            "collapsed": r.compact_collapsed,
            "degenerate": r.compact_degenerate,
            "table_bytes": r.compact_table_bytes,
        });
        (
            serde_json::to_value(&r).unwrap(),
            r.verified_dg_eq_q,
            r.rank,
            r.stage_ms.total,
            td,
            json!({
                "trials": r.stats.trials, "hits": r.stats.hits,
                "independent_rows": r.stats.independent_rows,
                "dependent_rows": r.stats.dependent_rows,
                "trials_per_relation": r.stats.trials_per_relation,
                "sign_mismatches": r.stats.sign_mismatches,
            }),
        )
    } else if arm == "hash" {
        let r = graph_ic_dlp_walks(&rung.curve, rung.g, q, &opts, &rung.preset, walks);
        let td = json!({
            "entries": r.pair_graph_entries,
            "collapsed": r.pair_graph_collapsed,
            "capacity_note": "std::HashMap pre-sized to entries; pow2 slot rounding internal",
        });
        (
            serde_json::to_value(&r).unwrap(),
            r.verified_dg_eq_q,
            r.rank,
            r.stage_ms.total,
            td,
            json!({
                "trials": r.stats.trials, "hits": r.stats.hits,
                "independent_rows": r.stats.independent_rows,
                "dependent_rows": r.stats.dependent_rows,
                "trials_per_relation": r.stats.trials_per_relation,
                "sign_mismatches": r.stats.sign_mismatches,
            }),
        )
    } else {
        let r = graph_ic_compact_dlp(&rung.curve, rung.g, q, &opts, &rung.preset, walks);
        let td = json!({
            "capacity": r.compact_capacity,
            "entries": r.compact_entries,
            "collapsed": r.compact_collapsed,
            "degenerate": r.compact_degenerate,
            "table_bytes": r.compact_table_bytes,
        });
        (
            serde_json::to_value(&r).unwrap(),
            r.verified_dg_eq_q,
            r.rank,
            r.stage_ms.total,
            td,
            json!({
                "trials": r.stats.trials, "hits": r.stats.hits,
                "independent_rows": r.stats.independent_rows,
                "dependent_rows": r.stats.dependent_rows,
                "trials_per_relation": r.stats.trials_per_relation,
                "sign_mismatches": r.stats.sign_mismatches,
            }),
        )
    };
    let harness_wall_ms = t0.elapsed().as_secs_f64() * 1e3;

    let record = json!({
        "study_id": STUDY,
        "protocol_version": PROTOCOL_VERSION,
        "arm": arm,
        "walks": walks,
        "tag": tag,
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
        "table": table_desc,
        "verified_dg_eq_q": verified,
        "claim_boundary": "public synthetic known-answer; development evidence on a shared non-isolated host; no vs_rho or crossover claim; no key recovery; no asymptotic claim",
    });
    let summary = json!({
        "tag": tag,
        "rung_bits": rung.bits,
        "replicate": rep,
        "arm": arm,
        "walks": walks,
        "fb_size": rung.fb_size,
        "cold_total_ms": cold_total_ms,
        "verified_dg_eq_q": verified,
        "rank": rank,
        "table": table_desc,
        "stats": stats_desc,
        "recovered_d": report["recovered_d"].clone(),
    });
    (record, summary)
}

/// Rho control on the identical public point (PROTOCOL.md §4).
fn run_rho(rung: &Rung, rep: u8, reps: u64) -> Value {
    let (fixture, d_true, q, q_canon) = target_for(rung, rep);
    let mut samples: Vec<f64> = Vec::new();
    let mut iters: Vec<u64> = Vec::new();
    let mut all_ok = true;
    let mut agrees_truth = true;
    for r in 0..reps {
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
        "walk_seed_derivation": "0x9e3779b97f4a7c15 ^ (rep * 0x100000001b3), rep in 0..reps",
    })
}

/// Output-pinned invariance (PROTOCOL.md §2): same walks -> identical
/// counted outputs between the arms.
fn invariance(a: &Value, b: &Value) -> Value {
    let sa = &a["ic_report"]["stats"];
    let sb = &b["ic_report"]["stats"];
    let same = |k: &str| sa[k] == sb[k];
    json!({
        "pair": format!("{} w{} vs {} w{}", a["tag"], a["walks"], b["tag"], b["walks"]),
        "trials_equal": same("trials"),
        "hits_equal": same("hits"),
        "independent_rows_equal": same("independent_rows"),
        "dependent_rows_equal": same("dependent_rows"),
        "sign_mismatches_equal": same("sign_mismatches"),
        "rank_equal": a["ic_report"]["rank"] == b["ic_report"]["rank"],
        "recovered_d_equal": a["ic_report"]["recovered_d"] == b["ic_report"]["recovered_d"],
        "all": same("trials") && same("hits") && same("independent_rows")
            && same("dependent_rows") && same("sign_mismatches")
            && a["ic_report"]["rank"] == b["ic_report"]["rank"]
            && a["ic_report"]["recovered_d"] == b["ic_report"]["recovered_d"],
    })
}

/// One round-v3 cell: the compact arm under an explicit probe-pass config.
/// One round-v3 cell.  `arm == "hash_b1024"` runs the incumbent
/// std::HashMap engine (amendment §2c) on the identical curve/target/seed;
/// every other arm runs the compact engine under the given cfg.
fn run_cell_v3(
    rung: &Rung,
    rep: u8,
    arm: &str,
    cfg: CompactCfg,
    load_permille: usize,
) -> (Value, Value) {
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
    let (
        report,
        cold_total_ms,
        build_ms,
        rel_ms,
        elim_ms,
        trials,
        hits,
        ind_rows,
        dep_rows,
        tpr,
        sign_mm,
        rank,
        recovered_d,
        verified,
        table_bytes,
        capacity,
    ): (
        Value,
        f64,
        f64,
        f64,
        f64,
        u64,
        u64,
        u64,
        u64,
        f64,
        u64,
        usize,
        String,
        bool,
        u64,
        u64,
    ) = if arm == "hash_b1024" {
        let r = graph_ic_dlp_walks(&rung.curve, rung.g, q, &opts, &rung.preset, 2);
        (
            serde_json::to_value(&r).unwrap(),
            r.stage_ms.total,
            r.stage_ms.pair_graph,
            r.stage_ms.relations,
            r.stats.elimination_ms,
            r.stats.trials,
            r.stats.hits,
            r.stats.independent_rows,
            r.stats.dependent_rows,
            r.stats.trials_per_relation,
            r.stats.sign_mismatches,
            r.rank,
            r.recovered_d.clone(),
            r.verified_dg_eq_q,
            0,
            0,
        )
    } else {
        let r = graph_ic_compact_cfg_dlp(
            &rung.curve,
            rung.g,
            q,
            &opts,
            &rung.preset,
            &CompactDlpCfg {
                walks: 2,
                collect: cfg,
                load_permille,
            },
        );
        (
            serde_json::to_value(&r).unwrap(),
            r.stage_ms.total,
            r.stage_ms.compact_build,
            r.stage_ms.relations,
            r.stats.elimination_ms,
            r.stats.trials,
            r.stats.hits,
            r.stats.independent_rows,
            r.stats.dependent_rows,
            r.stats.trials_per_relation,
            r.stats.sign_mismatches,
            r.rank,
            r.recovered_d.clone(),
            r.verified_dg_eq_q,
            r.compact_table_bytes as u64,
            r.compact_capacity as u64,
        )
    };
    let harness_wall_ms = t0.elapsed().as_secs_f64() * 1e3;
    let record = json!({
        "study_id": "crypto-prime-compact-prefetch-v3-20261209",
        "protocol_version": "v1",
        "arm": arm,
        "walks": 2,
        "block": cfg.block,
        "prefetch": format!("{:?}", cfg.prefetch),
        "load_permille": load_permille,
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
        "engine_seed": engine_seed(fixture).to_string(),
        "d_truth_validation_sidecar": d_true.to_string(),
        "max_trials_cap": MAX_TRIALS,
        "harness_wall_ms": harness_wall_ms,
        "cold_total_ms_internal": cold_total_ms,
        "loadavg_before": load_before,
        "loadavg_after": loadavg(),
        "vmhwm_kb_before": rss_before,
        "vmhwm_kb_after": vmhwm_kb(),
        "cpu_model": cpu_model(),
        "ic_report": report,
        "verified_dg_eq_q": verified,
        "claim_boundary": "public synthetic known-answer; development evidence on a shared non-isolated host; no vs_rho or crossover claim",
    });
    let summary = json!({
        "arm": arm,
        "rung_bits": rung.bits,
        "replicate": rep,
        "block": cfg.block,
        "prefetch": format!("{:?}", cfg.prefetch),
        "load_permille": load_permille,
        "fb_size": rung.fb_size,
        "cold_total_ms": cold_total_ms,
        "build_ms": build_ms,
        "relations_ms": rel_ms,
        "elimination_ms": elim_ms,
        "trials": trials,
        "hits": hits,
        "independent_rows": ind_rows,
        "dependent_rows": dep_rows,
        "trials_per_relation": tpr,
        "sign_mismatches": sign_mm,
        "verified_dg_eq_q": verified,
        "rank": rank,
        "table_bytes": table_bytes,
        "capacity": capacity,
        "recovered_d": recovered_d,
    });
    (record, summary)
}

/// Round-v3 invariance: counted outputs must equal the merged study's v1
/// compact artifacts at the same (rung, replicate) — same frozen seeds.
/// Round-v3 invariance: counted outputs must equal the merged study's v1
/// compact artifacts at the same (rung, replicate) — same frozen seeds.
/// `exact=false` (the block-4096 arm only) compares rank, recovered d and
/// verification instead: the walk stream is identical but the trial count
/// is quantized to the block (PROTOCOL.md §4, invariance semantics).
fn invariance_vs_reference(record: &Value, reference_path: &str, exact: bool) -> Value {
    let Ok(text) = std::fs::read_to_string(reference_path) else {
        return json!({ "reference": reference_path, "found": false, "all": false });
    };
    let Ok(reference) = serde_json::from_str::<Value>(&text) else {
        return json!({ "reference": reference_path, "found": true, "parseable": false, "all": false });
    };
    let a = &record["ic_report"]["stats"];
    let b = &reference["ic_report"]["stats"];
    let same = |k: &str| a[k] == b[k];
    let core = record["ic_report"]["rank"] == reference["ic_report"]["rank"]
        && record["ic_report"]["recovered_d"] == reference["ic_report"]["recovered_d"]
        && record["verified_dg_eq_q"].as_bool().unwrap_or(false)
        && same("sign_mismatches");
    let all = if exact {
        core && same("trials") && same("hits") && same("independent_rows") && same("dependent_rows")
    } else {
        core
    };
    json!({
        "arm": record["arm"],
        "rung_bits": record["rung_bits"],
        "replicate": record["replicate"],
        "reference": reference_path,
        "exact": exact,
        "trials_equal": same("trials"),
        "hits_equal": same("hits"),
        "independent_rows_equal": same("independent_rows"),
        "sign_mismatches_equal": same("sign_mismatches"),
        "rank_equal": record["ic_report"]["rank"] == reference["ic_report"]["rank"],
        "recovered_d_equal": record["ic_report"]["recovered_d"] == reference["ic_report"]["recovered_d"],
        "all": all,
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
    let prefetch_only = args.iter().any(|a| a == "--prefetch");
    let mut out = String::from("research/prime_compact_table_20261209/artifacts");
    if let Some(pos) = args.iter().position(|a| a == "--out") {
        out = args.get(pos + 1).cloned().unwrap_or(out);
    }
    let master = primecompact_master_seed();
    let master_hex: String = master.iter().map(|b| format!("{b:02x}")).collect();

    if manifest_only {
        let rung_primes: Vec<Value> = std::iter::once(CEILING_BITS)
            .chain(RUNGS.iter().map(|(b, _)| *b))
            .map(|bits| json!({ "rung_bits": bits, "p": rung_prime(bits).to_string() }))
            .collect();
        let mut fixtures: Vec<Value> = Vec::new();
        for &(bits, _) in RUNGS {
            let p = rung_prime(bits);
            for &rep in REPS {
                fixtures.push(json!({
                    "rung_bits": bits, "p": p.to_string(), "replicate": rep,
                    "fixture_seed": primecompact_fixture_seed(&master, p, bits as u8, rep).to_string(),
                }));
            }
        }
        {
            let p = rung_prime(CEILING_BITS);
            fixtures.push(json!({
                "rung_bits": CEILING_BITS, "p": p.to_string(), "replicate": 1,
                "fixture_seed": primecompact_fixture_seed(&master, p, CEILING_BITS as u8, 1).to_string(),
            }));
        }
        let manifest = json!({
            "study_id": STUDY,
            "protocol": "research/prime_compact_table_20261209/PROTOCOL.md",
            "protocol_version": PROTOCOL_VERSION,
            "master_seed": master_hex,
            "master_seed_definition": "SHA-256 of UTF-8 'isogeny-labs/crypto/prime-compact-table/2026-12-09/v1'",
            "fixture_seed_derivation": "unsigned big-endian first eight bytes of SHA-256('prime-compact/fixture/v1' || 0x00 || master32 || p u64 BE || rung u8 || rep u8); implemented in ec_ic_graph::primecompact_fixture_seed",
            "prng_streams": {
                "target_sidecar": "source-defined u64 SplitMix64 (examples/prime_graph_ic_ladder.rs): d_true = splitmix64(fixture_seed) mod (n-1) + 1",
                "engine_walk": "GraphIcOptions.seed = fixture_seed ^ 0x1c1c1c1c for all arms; the walk sampler is table-independent, so same-walks arms consume the identical walk sequence (paired streams); different walks values are different valid streams",
                "rho_control": "pollard_rho_brent_seeded walk seeds 0x9e3779b97f4a7c15 ^ (rep * 0x100000001b3), rep in 0..3",
            },
            "rung_primes": rung_primes,
            "fixtures": fixtures,
            "frozen": "2026-12-09, before any solve run",
        });
        let path = format!("{out}/../seed-manifest.json");
        write_json(&path, &manifest);
        println!("{path}");
        println!("{}", serde_json::to_string_pretty(&manifest).unwrap());
        return;
    }

    let mut summaries: Vec<Value> = Vec::new();
    let mut invariances: Vec<Value> = Vec::new();
    let mut all_verified = true;
    let mut all_invariant = true;

    if prefetch_only {
        // ── protocol v2 §9 cells: 36-bit L3-resident control pair and the
        // 44-bit frontier prefetch attempt (v1 compact cells are the paired
        // references at the same seeds) ──
        for &rep in &[1u8, 2] {
            let rung = build_rung(36, 3072);
            for arm in ["compact", "prefetch"] {
                let tag = format!("rung36_rep{rep}");
                let (record, summary) = run_cell(&rung, rep, arm, 2, &tag);
                let suffix = if arm == "compact" {
                    "compactAA"
                } else {
                    "prefetch"
                };
                let path = format!("{out}/rung36_rep{rep}_{suffix}_w2.json");
                write_json(&path, &record);
                all_verified &= summary["verified_dg_eq_q"].as_bool().unwrap_or(false);
                eprintln!(
                    "  [v2] 36bit rep{rep} {arm}: cold {:.1} ms verified {}",
                    summary["cold_total_ms"].as_f64().unwrap_or(f64::NAN),
                    summary["verified_dg_eq_q"].as_bool().unwrap_or(false),
                );
                summaries.push(summary);
            }
        }
        {
            let rung = build_rung(CEILING_BITS, CEILING_B);
            for walks in [2usize, 4] {
                let tag = format!("rung{CEILING_BITS}_rep1");
                let (record, summary) = run_cell(&rung, 1, "prefetch", walks, &tag);
                let path = format!("{out}/rung{CEILING_BITS}_rep1_prefetch_w{walks}.json");
                write_json(&path, &record);
                all_verified &= summary["verified_dg_eq_q"].as_bool().unwrap_or(false);
                eprintln!(
                    "  [v2] 44bit prefetch_w{walks}: cold {:.1} ms RSS {} MB verified {}",
                    summary["cold_total_ms"].as_f64().unwrap_or(f64::NAN),
                    record["vmhwm_kb_after"].as_u64().unwrap_or(0) / 1024,
                    summary["verified_dg_eq_q"].as_bool().unwrap_or(false),
                );
                summaries.push(summary);
            }
        }
        // invariance: prefetch vs compact at the same (rung, rep, walks);
        // 44-bit references are the v1 compact artifacts (same frozen seeds).
        let cmp_pairs: Vec<(String, String)> = vec![
            (
                "rung36_rep1_compactAA_w2".into(),
                "rung36_rep1_prefetch_w2".into(),
            ),
            (
                "rung36_rep2_compactAA_w2".into(),
                "rung36_rep2_prefetch_w2".into(),
            ),
            (
                "rung44_rep1_compact_w2".into(),
                "rung44_rep1_prefetch_w2".into(),
            ),
            (
                "rung44_rep1_compact_w4".into(),
                "rung44_rep1_prefetch_w4".into(),
            ),
        ];
        for (a_path, b_path) in cmp_pairs {
            let Ok(a) = std::fs::read_to_string(format!("{out}/{a_path}.json")) else {
                eprintln!("  [v2] missing reference {a_path}");
                continue;
            };
            let Ok(b) = std::fs::read_to_string(format!("{out}/{b_path}.json")) else {
                eprintln!("  [v2] missing cell {b_path}");
                continue;
            };
            let (a, b): (Value, Value) = (
                serde_json::from_str(&a).unwrap(),
                serde_json::from_str(&b).unwrap(),
            );
            let inv = invariance(&a, &b);
            all_invariant &= inv["all"].as_bool().unwrap_or(false);
            invariances.push(inv);
        }
        let summary_doc = json!({
            "study_id": STUDY,
            "protocol_version": "v2-s9",
            "all_cells_verified": all_verified,
            "all_invariance_holds": all_invariant,
            "invariances": invariances,
            "cells": summaries,
        });
        write_json(&format!("{out}/v2-summary.json"), &summary_doc);
        println!("{}", serde_json::to_string_pretty(&summary_doc).unwrap());
        if !all_verified || !all_invariant {
            std::process::exit(1);
        }
        return;
    }

    // --v3-grid "bits:B,bits:B,...": lf28_burst cells at the given
    // (rung, B), rep 1, same frozen fixture seeds (B-retune-under-lf28
    // follow-up; no cross-reference exists for new B, so the internal
    // consistency check is verified + rank + d == sidecar).
    if let Some(pos) = args.iter().position(|a| a == "--v3-grid") {
        if let Some(grid) = args.get(pos + 1) {
            let mut summaries: Vec<Value> = Vec::new();
            let mut all_verified = true;
            for entry in grid.split(',') {
                let Some((bits_s, b_s)) = entry.split_once(':') else {
                    continue;
                };
                let Ok(bits) = bits_s.trim().parse::<u32>() else {
                    continue;
                };
                let Ok(b) = b_s.trim().parse::<usize>() else {
                    continue;
                };
                let rung = build_rung(bits, b);
                let cfg = CompactCfg {
                    block: 1024,
                    prefetch: CompactPrefetch::Burst,
                };
                let (record, summary) = run_cell_v3(&rung, 1, "lf28_burst_b1024", cfg, 280);
                let path = format!("{out}/rung{bits}B{b}_rep1_lf28_burst_b1024.json");
                write_json(&path, &record);
                let d_ok =
                    record["ic_report"]["recovered_d"] == record["d_truth_validation_sidecar"];
                let verified = summary["verified_dg_eq_q"].as_bool().unwrap_or(false) && d_ok;
                all_verified &= verified;
                eprintln!(
                    "  [retune-lf28] {bits}bit B={b}: cold {:.1} ms verified {} (d==sidecar {})",
                    summary["cold_total_ms"].as_f64().unwrap_or(f64::NAN),
                    verified,
                    d_ok,
                );
                summaries.push(summary);
            }
            let summary_doc = json!({
                "study_id": "crypto-prime-compact-prefetch-v3-20261209",
                "mode": "v3-grid (B-retune under lf28)",
                "all_cells_verified": all_verified,
                "cells": summaries,
            });
            write_json(&format!("{out}/grid-summary.json"), &summary_doc);
            println!("{}", serde_json::to_string_pretty(&summary_doc).unwrap());
            if !all_verified {
                std::process::exit(1);
            }
        }
        return;
    }

    if args.iter().any(|a| a == "--v3") {
        // ── round v3: probe-pass levers at 36/44 bit (PROTOCOL.md of
        // research/prime_compact_prefetch_v3_20261209/) ──
        // Resume filters: --v3-rungs "36,44" (default both) and --v3-arms
        // "name1,name2" (default all); used to re-run cells lost to a wall
        // timeout without touching completed ones (artifacts are written
        // per cell after completion).
        let mut v3_rungs: Vec<u32> = Vec::new();
        let mut v3_arms: Option<Vec<String>> = None;
        {
            let mut i = 0;
            while i < args.len() {
                match args[i].as_str() {
                    "--v3-rungs" => {
                        if let Some(v) = args.get(i + 1) {
                            v3_rungs = v.split(',').filter_map(|x| x.trim().parse().ok()).collect();
                        }
                        i += 2;
                    }
                    "--v3-arms" => {
                        if let Some(v) = args.get(i + 1) {
                            v3_arms = Some(v.split(',').map(|x| x.trim().to_string()).collect());
                        }
                        i += 2;
                    }
                    _ => i += 1,
                }
            }
        }
        if v3_rungs.is_empty() {
            v3_rungs = vec![36, 44];
        }
        let refs = "research/prime_compact_table_20261209/artifacts";
        let arms: Vec<(&str, CompactCfg, usize)> = vec![
            (
                "burst_b1024",
                CompactCfg {
                    block: 1024,
                    prefetch: CompactPrefetch::Burst,
                },
                700,
            ),
            (
                "burst_b4096",
                CompactCfg {
                    block: 4096,
                    prefetch: CompactPrefetch::Burst,
                },
                700,
            ),
            (
                "roll_b1024_d64",
                CompactCfg {
                    block: 1024,
                    prefetch: CompactPrefetch::Rolling(64),
                },
                700,
            ),
            (
                "lf28_burst_b1024",
                CompactCfg {
                    block: 1024,
                    prefetch: CompactPrefetch::Burst,
                },
                280,
            ),
            (
                "lf28_roll_b1024_d64",
                CompactCfg {
                    block: 1024,
                    prefetch: CompactPrefetch::Rolling(64),
                },
                280,
            ),
            // Amendment §2c: the incumbent hashbrown arm (exploratory; its
            // cells run only when explicitly selected by --v3-arms).
            (
                "hash_b1024",
                CompactCfg {
                    block: 1024,
                    prefetch: CompactPrefetch::Burst,
                },
                700,
            ),
        ];
        let arms: Vec<(&str, CompactCfg, usize)> = if let Some(sel) = &v3_arms {
            arms.into_iter()
                .filter(|(name, _, _)| sel.iter().any(|s| s == *name))
                .collect()
        } else {
            arms
        };
        // 36-bit: reps 1-2, arm order rotated per replicate (drift control).
        if v3_rungs.contains(&36) {
            for &rep in &[1u8, 2] {
                let rung = build_rung(36, 3072);
                let order: Vec<usize> = if rep == 1 {
                    (0..arms.len()).collect()
                } else {
                    (0..arms.len()).rev().collect()
                };
                for idx in order {
                    let (name, cfg, lp) = arms[idx];
                    let (record, summary) = run_cell_v3(&rung, rep, name, cfg, lp);
                    let path = format!("{out}/rung36_rep{rep}_{name}.json");
                    write_json(&path, &record);
                    all_verified &= summary["verified_dg_eq_q"].as_bool().unwrap_or(false);
                    let inv = invariance_vs_reference(
                        &record,
                        &format!("{refs}/rung36_rep{rep}_compact_w2.json"),
                        cfg.block == 1024,
                    );
                    let inv_ok = inv["all"].as_bool().unwrap_or(false);
                    all_invariant &= inv_ok;
                    invariances.push(inv);
                    eprintln!(
                        "  [v3] 36bit rep{rep} {name}: cold {:.1} ms verified {} invariance {}",
                        summary["cold_total_ms"].as_f64().unwrap_or(f64::NAN),
                        summary["verified_dg_eq_q"].as_bool().unwrap_or(false),
                        inv_ok,
                    );
                    summaries.push(summary);
                }
            }
        } // end v3_rungs.contains(&36)
          // 44-bit: rep 1, cheapest-memory arms first (an OOM then loses only
          // the lf28 cells, retaining the rest).
        if v3_rungs.contains(&44) {
            let rung = build_rung(CEILING_BITS, CEILING_B);
            let order = [0usize, 2, 1, 4, 3]; // burst, roll, burst4096, lf28roll, lf28burst
            for idx in order {
                if idx >= arms.len() {
                    continue; // resume filter: skip arms not selected
                }
                let (name, cfg, lp) = arms[idx];
                let (record, summary) = run_cell_v3(&rung, 1, name, cfg, lp);
                let path = format!("{out}/rung44_rep1_{name}.json");
                write_json(&path, &record);
                all_verified &= summary["verified_dg_eq_q"].as_bool().unwrap_or(false);
                let inv = invariance_vs_reference(
                    &record,
                    &format!("{refs}/rung44_rep1_compact_w2.json"),
                    cfg.block == 1024,
                );
                let inv_ok = inv["all"].as_bool().unwrap_or(false);
                all_invariant &= inv_ok;
                invariances.push(inv);
                eprintln!(
                    "  [v3] 44bit {name}: cold {:.1} s RSS {} MB verified {} invariance {}",
                    summary["cold_total_ms"].as_f64().unwrap_or(f64::NAN) / 1000.0,
                    record["vmhwm_kb_after"].as_u64().unwrap_or(0) / 1024,
                    summary["verified_dg_eq_q"].as_bool().unwrap_or(false),
                    inv_ok,
                );
                summaries.push(summary);
            }
        }
        // Amendment §2b: memory-feasible 38/40-bit extension of the
        // load-factor lever (exploratory; in-batch invariance, no
        // cross-study reference exists for these rungs).
        if v3_rungs.contains(&38) || v3_rungs.contains(&40) {
            let amend_arms: Vec<(&str, CompactCfg, usize)> = vec![
                (
                    "burst_b1024",
                    CompactCfg {
                        block: 1024,
                        prefetch: CompactPrefetch::Burst,
                    },
                    700,
                ),
                (
                    "lf28_burst_b1024",
                    CompactCfg {
                        block: 1024,
                        prefetch: CompactPrefetch::Burst,
                    },
                    280,
                ),
                // Amendment §2c: the incumbent hashbrown arm on the identical
                // instance (exploratory; added before its cells ran).
                (
                    "hash_b1024",
                    CompactCfg {
                        block: 1024,
                        prefetch: CompactPrefetch::Burst,
                    },
                    700,
                ),
            ];
            for &(bits, fb) in &[(38u32, 4096usize), (40, 6144)] {
                if !v3_rungs.contains(&bits) {
                    continue;
                }
                let rung = build_rung(bits, fb);
                eprintln!("amendment rung {bits}: p={} n={} B={fb}", rung.p, rung.n);
                for (name, cfg, lp) in &amend_arms {
                    let (record, summary) = run_cell_v3(&rung, 1, name, *cfg, *lp);
                    let path = format!("{out}/rung{bits}_rep1_{name}.json");
                    write_json(&path, &record);
                    all_verified &= summary["verified_dg_eq_q"].as_bool().unwrap_or(false);
                    if *name != "burst_b1024" {
                        // in-batch invariance vs the reference cell just written
                        let inv = invariance_vs_reference(
                            &record,
                            &path.replace(name, "burst_b1024"),
                            true,
                        );
                        all_invariant &= inv["all"].as_bool().unwrap_or(false);
                        invariances.push(inv);
                    }
                    eprintln!(
                        "  [amend] {bits}bit {name}: cold {:.1} ms verified {}",
                        summary["cold_total_ms"].as_f64().unwrap_or(f64::NAN),
                        summary["verified_dg_eq_q"].as_bool().unwrap_or(false),
                    );
                    summaries.push(summary);
                }
            }
        }

        let summary_doc = json!({
            "study_id": "crypto-prime-compact-prefetch-v3-20261209",
            "protocol_version": "v1",
            "all_cells_verified": all_verified,
            "all_invariance_holds": all_invariant,
            "invariances": invariances,
            "cells": summaries,
        });
        write_json(&format!("{out}/v3-summary.json"), &summary_doc);
        println!("{}", serde_json::to_string_pretty(&summary_doc).unwrap());
        if !all_verified || !all_invariant {
            std::process::exit(1);
        }
        return;
    }

    // ── primary matrix ────────────────────────────────────────────────
    for &(bits, fb) in RUNGS {
        let rung = build_rung(bits, fb);
        eprintln!(
            "rung {bits}: p={} n={} a={} preset={} G=({},{}) B={fb}",
            rung.p, rung.n, rung.a_used, rung.preset, rung.g_canon.0, rung.g_canon.1
        );
        for &rep in REPS {
            // Interleaved arm order (PROTOCOL.md §5), rotated per replicate.
            let order: Vec<(&str, usize)> = match rep {
                1 => vec![("hash", 2), ("compact", 2), ("hash", 4), ("compact", 4)],
                2 => vec![("compact", 2), ("hash", 2), ("compact", 4), ("hash", 4)],
                _ => vec![("hash", 4), ("compact", 4), ("hash", 2), ("compact", 2)],
            };
            let mut cell_records: Vec<Value> = Vec::new();
            for (arm, walks) in order {
                let tag = format!("rung{bits}_rep{rep}");
                let (record, summary) = run_cell(&rung, rep, arm, walks, &tag);
                let path = format!("{out}/rung{bits}_rep{rep}_{arm}_w{walks}.json");
                write_json(&path, &record);
                all_verified &= summary["verified_dg_eq_q"].as_bool().unwrap_or(false);
                eprintln!(
                    "  rep{rep} {arm}_w{walks}: cold {:.1} ms verified {}",
                    summary["cold_total_ms"].as_f64().unwrap_or(f64::NAN),
                    summary["verified_dg_eq_q"].as_bool().unwrap_or(false),
                );
                cell_records.push(record.clone());
                summaries.push(summary);
            }
            // same-walks invariance pairs
            for walks in [2usize, 4] {
                let h = cell_records
                    .iter()
                    .find(|c| c["arm"] == "hash" && c["walks"] == walks)
                    .expect("hash cell");
                let c = cell_records
                    .iter()
                    .find(|c| c["arm"] == "compact" && c["walks"] == walks)
                    .expect("compact cell");
                let inv = invariance(h, c);
                all_invariant &= inv["all"].as_bool().unwrap_or(false);
                invariances.push(inv);
            }
            let rho = run_rho(&rung, rep, RHO_REPS);
            write_json(&format!("{out}/rung{bits}_rep{rep}_rho.json"), &rho);
            eprintln!(
                "  rep{rep} rho control: median {:.3} ms ({} samples, agree truth {})",
                rho["wall_ms_median"].as_f64().unwrap_or(f64::NAN),
                rho["samples"].as_u64().unwrap_or(0),
                rho["all_agree_d_truth"].as_bool().unwrap_or(false),
            );
        }
    }

    // ── secondary: 31-bit B-retune grid (rep 1, walks 2) ─────────────
    for &b in RETUNE_BS {
        let rung = build_rung(RETUNE_BITS, b);
        for arm in ["hash", "compact"] {
            let tag = format!("rung{RETUNE_BITS}B{b}_rep1");
            let (record, summary) = run_cell(&rung, 1, arm, 2, &tag);
            let path = format!("{out}/rung{RETUNE_BITS}B{b}_rep1_{arm}_w2.json");
            write_json(&path, &record);
            all_verified &= summary["verified_dg_eq_q"].as_bool().unwrap_or(false);
            eprintln!(
                "  [retune] 31bit B={b} {arm}: cold {:.1} ms verified {}",
                summary["cold_total_ms"].as_f64().unwrap_or(f64::NAN),
                summary["verified_dg_eq_q"].as_bool().unwrap_or(false),
            );
            summaries.push(summary);
        }
    }

    // ── stretch: 44-bit ceiling attempt (compact arm; the ledger's
    // hash-arm numbers at this rung are the cross-study comparison) ───
    {
        let rung = build_rung(CEILING_BITS, CEILING_B);
        eprintln!(
            "ceiling {CEILING_BITS}: p={} n={} B={CEILING_B} (ledger hash-arm reference: 228-280 s, 13.4 GB table)",
            rung.p, rung.n
        );
        for walks in [2usize, 4] {
            let tag = format!("rung{CEILING_BITS}_rep1");
            let (record, summary) = run_cell(&rung, 1, "compact", walks, &tag);
            let path = format!("{out}/rung{CEILING_BITS}_rep1_compact_w{walks}.json");
            write_json(&path, &record);
            all_verified &= summary["verified_dg_eq_q"].as_bool().unwrap_or(false);
            eprintln!(
                "  [ceiling] 44bit compact_w{walks}: cold {:.1} ms RSS {} MB verified {}",
                summary["cold_total_ms"].as_f64().unwrap_or(f64::NAN),
                record["vmhwm_kb_after"].as_u64().unwrap_or(0) / 1024,
                summary["verified_dg_eq_q"].as_bool().unwrap_or(false),
            );
            summaries.push(summary);
        }
        let rho = run_rho(&rung, 1, 1);
        write_json(&format!("{out}/rung{CEILING_BITS}_rep1_rho.json"), &rho);
    }

    let summary_doc = json!({
        "study_id": STUDY,
        "protocol_version": PROTOCOL_VERSION,
        "all_cells_verified": all_verified,
        "all_invariance_holds": all_invariant,
        "invariances": invariances,
        "cells": summaries,
    });
    write_json(&format!("{out}/summary.json"), &summary_doc);
    println!("{}", serde_json::to_string_pretty(&summary_doc).unwrap());
    if !all_verified || !all_invariant {
        std::process::exit(1);
    }
}
