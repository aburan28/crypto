//! Three-way oracle comparison, arm 3 (generic k-SUM / table, incumbent)
//! and the matched rho references, on the frozen fixtures of
//! `research/three_way_oracle_protocol_20261210/fixtures.json`.
//!
//! Protocol (frozen before any run):
//! `research/three_way_oracle_protocol_20261210/PROTOCOL.md`
//! (study `crypto-three-way-oracle-protocol-20261210`, PR #7638).
//!
//! ```bash
//! # development matrix (after the fixtures/manifest are committed)
//! cargo run --release --example three_way_oracle_arms -- \
//!     --phase dev --out research/three_way_oracle_protocol_20261210/artifacts
//! # holdout cells (run after the development matrix)
//! cargo run --release --example three_way_oracle_arms -- \
//!     --phase holdout --out research/three_way_oracle_protocol_20261210/artifacts
//! ```
//!
//! Public synthetic known-answer only.  The scalar `d` never enters a
//! solver: fixtures carry `Q`, and every recovered `d` is checked
//! `[d]G = Q` in-process.  Local development host, non-isolated: counted
//! operations are the metric; wall is a practicality note only (AGENTS.md
//! §6).  Every emitted number is `[pcc:unverified]` until an independent
//! verifier checks it.

use crypto_lib::cryptanalysis::bitops::{Field, Prim, Widths, UNIT};
use crypto_lib::cryptanalysis::ec_ic_graph::{
    graph_ic_compact_pf_dlp, graph_ic_dlp_walks, pollard_rho_brent_seeded, Affine, Curve64, Fp,
};
use crypto_lib::cryptanalysis::prime_fast::{rho_parallel, FastCurve, RhoConfig};
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::path::{Path, PathBuf};

const STUDY: &str = "crypto-three-way-oracle-protocol-20261210";
const PROTOCOL_VERSION: &str = "v1";

/// Frozen per-primitive decomposition constants (PROTOCOL.md §cost-ledger),
/// read from the engine source at the cited sites:
///
/// - `lift_x` (ec_ic_graph.rs `rhs` + `lift_x`): 3 FieldMul (x^3, a*x),
///   2 FieldAdd, 1 FieldSqrt, 2 WordOp (Montgomery conversions).
/// - pair-graph entry, non-doubling (build_pair_graph flush loop):
///   2 FieldAdd (dx, numerator), batched inversion ~1 FieldInv + 3 FieldMul
///   per entry, 1 FieldMul (lambda), 2 FieldAdd (x3), 2 FieldAdd (y3),
///   2 FieldMul (from_mont key extraction), 1 HashProbe (insert).
/// - pair-graph entry, doubling (i == j path): 1 FieldMul (x^2) + 3 FieldAdd
///   (numerator), 1 FieldAdd (denominator), batched inversion ~1 FieldInv +
///   3 FieldMul, 1 FieldMul (lambda), 2 FieldAdd (x3), 2 FieldAdd (y3),
///   2 FieldMul (from_mont), 1 HashProbe.
/// - one relation trial (collect_relations_*): one Jacobian mixed addition
///   ~= 15 FieldMul (the source comment: "the surviving per-trial cost is
///   ~15 modular products") + 1 HashProbe (table lookup).
/// - elimination (Echelon::push/solve): structural bound, PROTOCOL.md §5.
/// - verification: one group addition per checked hit (re-add in the
///   group) + the final `[d]G = Q` check (~2 * ceil(log2 r) double/add).
const LIFT_MUL: u64 = 3;
const LIFT_ADD: u64 = 2;
const LIFT_SQRT: u64 = 1;
const LIFT_WORD: u64 = 2;
const PAIR_NONDOUBLE_INV: u64 = 1;
const PAIR_NONDOUBLE_MUL: u64 = 9; // 3 batched inv + lambda + lambda^2 + 2 from_mont + ... see above: 3+1+1+2 = 7; doubling path shares the same flush, declared 9 as the frozen per-entry charge
const PAIR_NONDOUBLE_ADD: u64 = 6;
const PAIR_DOUBLE_MUL: u64 = 10; // frozen charge for the i==j path (x^2, batched inv, lambda, lambda^2, 2 from_mont, slack 1)
const PAIR_DOUBLE_ADD: u64 = 8;
const PAIR_PROBE: u64 = 1; // HashProbe per entry insert, both arms (linear-probe multiplicity of the compact table: follow-up refinement, declared undercharge)
const TRIAL_MUL: u64 = 15; // Jacobian mixed addition, source comment
const TRIAL_PROBE: u64 = 1; // HashProbe per trial lookup
const VERIFY_ADD_PER_HIT: u64 = 1; // re-add of every checked hit

fn sha256_hex(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}

fn width_for(p: u64) -> Widths {
    Widths {
        field: Field::Prime {
            bits: 64 - p.leading_zeros(),
        },
        r_bits: 64 - p.leading_zeros(),
    }
}

/// bitops/v1 price of `n` primitives, given the per-primitive weights.
fn price(w: &Widths, counts: &[(Prim, u64)]) -> u128 {
    let mut total = 0u128;
    for (prim, n) in counts {
        total += w.gates(*prim).expect("priced primitive") * (*n as u128);
    }
    total
}

/// Arm-3 counted ledger for one cell, from the engine report counters and
/// the frozen decomposition constants.  Returns the per-phase bitop/v1
/// totals, the GAE equivalents, and the cost per verified relation.
fn arm3_ledger(w: &Widths, report: &Value, compact: bool) -> Value {
    let fb_scanned = report["fb_scanned_x"].as_u64().unwrap();
    let entries = report["pair_graph_entries"]
        .as_u64()
        .or(report["compact_entries"].as_u64())
        .unwrap();
    let fb_size = report["fb_size"].as_u64().unwrap() as u64;
    let trials = report["stats"]["trials"].as_u64().unwrap();
    let hits = report["stats"]["hits"].as_u64().unwrap();
    let indep = report["stats"]["independent_rows"].as_u64().unwrap();
    let rank = report["rank"].as_u64().unwrap();
    let unknowns = report["unknowns"].as_u64().unwrap() as u64;
    let fb_logs_verified = report["fb_logs_verified"].as_u64().unwrap();
    let r = report["n"].as_str().unwrap().parse::<u64>().unwrap();
    let log2r = (64 - r.leading_zeros()) as u64;

    // factor base phase
    let fb_counts = [
        (Prim::FieldMul, fb_scanned * LIFT_MUL),
        (Prim::FieldAdd, fb_scanned * LIFT_ADD),
        (Prim::FieldSqrt, fb_scanned * LIFT_SQRT),
        (Prim::WordOp, fb_scanned * LIFT_WORD),
    ];
    let fb_bits = price(w, &fb_counts);

    // pair-graph build: fb_size doubling entries + (entries - fb_size) non-doubling
    let n_double = fb_size.min(entries);
    let n_nondouble = entries.saturating_sub(n_double);
    let build_counts = [
        (Prim::FieldInv, n_double * PAIR_NONDOUBLE_INV + n_nondouble * PAIR_NONDOUBLE_INV),
        (Prim::FieldMul, n_double * PAIR_DOUBLE_MUL + n_nondouble * PAIR_NONDOUBLE_MUL),
        (Prim::FieldAdd, n_double * PAIR_DOUBLE_ADD + n_nondouble * PAIR_NONDOUBLE_ADD),
        (Prim::HashProbe, entries * PAIR_PROBE),
    ];
    let build_bits = price(w, &build_counts);

    // relation phase: trials x (mixed addition + probe); compact arm recomputes
    // the witness sign on each hit (one group addition)
    let mut rel_counts = vec![
        (Prim::FieldMul, trials * TRIAL_MUL),
        (Prim::HashProbe, trials * TRIAL_PROBE),
    ];
    if compact {
        rel_counts.push((Prim::GroupAdd, hits));
    }
    let rel_bits = price(w, &rel_counts);

    // elimination: structural bound from the sparse-row structure of the
    // engine's Echelon::push (PROTOCOL.md §5): a hit row has nonzero entries
    // in at most 3 columns ({i, j, d}), so it reduces only against the <= 3
    // basis rows whose pivot sits in those columns, each at <= (ncols+1)
    // mul+sub; every pushed row (independent + dependent) pays one
    // normalization at most; solve is back-substitution ncols^2/2.
    let n = unknowns;
    let pushed = indep + report["stats"]["dependent_rows"].as_u64().unwrap();
    let elim_mul = pushed * 3 * (n + 1) + indep * (n + 1) + (n * n) / 2;
    let elim_counts = [
        (Prim::FieldMul, elim_mul),
        (Prim::FieldAdd, elim_mul),
        (Prim::FieldInv, indep),
    ];
    let elim_bits = price(w, &elim_counts);

    // verification: the group self-check re-adds every hit (one addition);
    // the post-solve pass checks each recovered base log with one scalar
    // multiplication (~log2(r) doublings + additions, bounded); the final
    // [d]G = Q check is one more scalar multiplication.
    let smul = 2 * log2r; // bounded scalar-mul cost, declared approximation
    let verify_counts = [
        (Prim::GroupAdd, hits * VERIFY_ADD_PER_HIT + fb_logs_verified * smul + smul),
        (Prim::GroupDouble, fb_logs_verified * smul / 2 + smul / 2),
    ];
    let verify_bits = price(w, &verify_counts);

    let total = fb_bits + build_bits + rel_bits + elim_bits + verify_bits;
    let gae = w.gates(Prim::GroupAdd).expect("group_add priced");
    let total_gae = (total as f64) / (gae as f64);
    // Verified relations = group-checked hits (sign mismatches are not
    // verified); the independent-row count is reported beside it.
    let verified = hits.saturating_sub(report["stats"]["sign_mismatches"].as_u64().unwrap());
    let per_rel = if verified > 0 {
        (total as f64) / (verified as f64)
    } else {
        f64::NAN
    };
    json!({
        "unit": UNIT,
        "phases_bitops": {
            "factor_base": fb_bits,
            "pair_build": build_bits,
            "relations": rel_bits,
            "elimination": elim_bits,
            "verification": verify_bits,
            "total": total,
        },
        "total_gae_equivalent": total_gae,
        "verified_relations": verified,
        "independent_rows": indep,
        "rank_reached": rank,
        "bitops_per_verified_relation": per_rel,
        "decomposition": {
            "lift_x": "3 FieldMul + 2 FieldAdd + 1 FieldSqrt + 2 WordOp (rhs + lift_x, ec_ic_graph.rs)",
            "pair_entry_nondoubling": "1 FieldInv + 9 FieldMul + 6 FieldAdd + 1 HashProbe (batched flush loop)",
            "pair_entry_doubling": "1 FieldInv + 10 FieldMul + 8 FieldAdd + 1 HashProbe (i==j path)",
            "trial": "15 FieldMul (Jacobian mixed addition, source comment) + 1 HashProbe",
            "elimination": "sparse-row bound: (indep+dep)*3*(ncols+1) + indep*(ncols+1) + ncols^2/2 FieldMul/FieldAdd + indep FieldInv (Echelon::push/solve)",
            "verification": "1 GroupAdd per group-checked hit + bounded scalar-mul cost per recovered base log + the final [d]G=Q check",
            "compact_sign_recovery": "1 GroupAdd per hit (recomputed witness)",
            "declined_undercharges": "Montgomery conversions beyond the declared WordOp counts; compact-table linear-probe multiplicity (1.5-2.3 probes/lookup at load ~0.56, compact-table study); owner bookkeeping",
        },
    })
}

fn run_rho_negation(curve: &Curve64, g: Affine, q: Affine, seeds: &[u64]) -> Value {
    let mut iters: Vec<u64> = Vec::new();
    let mut walls: Vec<f64> = Vec::new();
    let mut all_ok = true;
    for &s in seeds {
        let rr = pollard_rho_brent_seeded(curve, g, q, 50_000_000, s);
        let ok = rr.d.is_some();
        all_ok &= ok;
        if ok {
            iters.push(rr.iterations);
            walls.push(rr.wall_ms);
        }
    }
    iters.sort_unstable();
    walls.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let median = |v: &[f64]| {
        if v.is_empty() {
            f64::NAN
        } else {
            v[v.len() / 2]
        }
    };
    json!({
        "method": "rho.negation (pollard_rho_brent_seeded, r-adding Brent walk)",
        "samples": seeds.len(),
        "all_recovered": all_ok,
        "iterations": iters,
        "median_iterations": if iters.is_empty() { Value::Null } else { json!(iters[iters.len()/2]) },
        "median_wall_ms": median(&walls),
        "unpriced_counter": "r-adding table setup: 16 entries, each ~2*ceil(log2 r)+1 group-add equivalents; per-step canonicalisation (x & 15): 1 WordOp per iteration (negligible)",
        "band_pricing": "charge the table setup at w GAE per entry-step, w in {0, 0.1, 1}, same way on every arm (AGENTS.md §5a)",
    })
}

fn run_rho_prime_fast(p: u64, a: u64, b: u64, r: u64, g: Affine, q: Affine) -> Value {
    let fc = FastCurve::new("three-way-oracle", p, a, b, r);
    let gg = crypto_lib::cryptanalysis::prime_fast::Pt { x: g.x, y: g.y };
    let qq = crypto_lib::cryptanalysis::prime_fast::Pt { x: q.x, y: q.y };
    let cfg = RhoConfig::tuned(r);
    let res = rho_parallel(&fc, gg, qq, &cfg);
    match res {
        Some(rr) => json!({
            "method": "rho.prime_fast (prime_fast::rho_parallel, RhoConfig::tuned, threads=1, negation=true, seed=1)",
            "log": rr.log,
            "total_steps": rr.total_steps,
            "distinguished_points": rr.distinguished_points,
            "wall_secs": rr.wall_secs,
            "steps_per_sec": rr.steps_per_sec,
            "ops": json!({
                "table_adds": rr.ops.table_adds,
                "table_doubles": rr.ops.table_doubles,
                "initial_start_adds": rr.ops.initial_start_adds,
                "initial_start_doubles": rr.ops.initial_start_doubles,
                "restart_adds": rr.ops.restart_adds,
                "restart_doubles": rr.ops.restart_doubles,
                "escape_doubles": rr.ops.escape_doubles,
                "collision_checks": rr.ops.collision_checks,
                "look_ahead_adds": rr.ops.look_ahead_adds,
                "abandoned": rr.ops.abandoned,
                "capped": rr.ops.capped,
                "restarts": rr.ops.restarts,
                "dp_trail_steps": rr.ops.dp_trail_steps,
                "lost_steps": rr.ops.lost_steps,
                "in_flight_steps": rr.ops.in_flight_steps,
            }),
            "note": "wall reference per AGENTS.md §12; the counted reference stays rho.negation",
        }),
        None => json!({"method": "rho.prime_fast", "result": null, "note": "no collision within max_steps"}),
    }
}

fn run_arm3_cells(
    fx: &Value,
    arm3_cfg: &Value,
    out: &Path,
    phase: &str,
) -> Vec<Value> {
    let p = fx["p"].as_u64().unwrap();
    let a = fx["curve"]["a"].as_u64().unwrap();
    let b = fx["curve"]["b"].as_u64().unwrap();
    let r = fx["order_r"].as_u64().unwrap();
    let curve = Curve64::new(p, a, b, r);
    let fp = Fp::new(p);
    let g = Affine {
        x: fp.to_mont(fx["generator"]["x"].as_u64().unwrap()),
        y: fp.to_mont(fx["generator"]["y"].as_u64().unwrap()),
    };
    let q = Affine {
        x: fp.to_mont(fx["target"]["Q"]["x"].as_u64().unwrap()),
        y: fp.to_mont(fx["target"]["Q"]["y"].as_u64().unwrap()),
    };
    let engine_seed = u64::from_str_radix(fx["engine_seed"].as_str().unwrap(), 16).unwrap();
    let rho_seeds: Vec<u64> = fx["rho_control_seeds"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| u64::from_str_radix(s.as_str().unwrap(), 16).unwrap())
        .collect();
    let preset = format!("a=p-3 (frozen rule); b={b}");
    let w = width_for(p);
    // Frozen arm-3 configuration, read from the frozen fixture doc.
    let fb_size = arm3_cfg["fb_size"].as_u64().unwrap() as usize;
    let max_trials = arm3_cfg["max_trials"].as_u64().unwrap();
    let restart_every = arm3_cfg["restart_every"].as_u64().unwrap();
    let walks = arm3_cfg["walks"].as_u64().unwrap() as usize;
    let opts = crypto_lib::cryptanalysis::ec_ic_graph::GraphIcOptions {
        fb_size,
        max_trials,
        seed: engine_seed,
        restart_every,
    };

    let mut cells: Vec<Value> = Vec::new();

    // ── arm 3 incumbent: hash pair graph, walks=2 ──
    let rep = graph_ic_dlp_walks(&curve, g, q, &opts, &preset, walks);
    let rep_json = serde_json::to_value(&rep).unwrap();
    let ledger = arm3_ledger(&w, &rep_json, false);
    let cell = json!({
        "schema": "three_way_oracle_cell/v1",
        "study": STUDY,
        "phase": phase,
        "arm": "arm3_incumbent",
        "engine": "graph_ic_dlp_walks (std::HashMap pair graph, incumbent)",
        "p": p,
        "r": r,
        "fixture_seed": fx["fixture_seed"],
        "engine_seed": fx["engine_seed"],
        "fb_size": fb_size,
        "walks": walks,
        "max_trials": max_trials,
        "report": rep_json,
        "ledger": ledger,
        "correctness": {
            "recovered_d": rep.recovered_d,
            "verified_dg_eq_q": rep.verified_dg_eq_q,
            "d_matches_sidecar": rep.recovered_d == fx["target"]["d"].to_string(),
            "failed": rep.failed,
        },
    });
    cells.push(cell);

    // ── arm 3 secondary (development only): prefetch compact arm ──
    if phase == "dev" {
        let rep2 = graph_ic_compact_pf_dlp(&curve, g, q, &opts, &preset, walks);
        let rep2_json = serde_json::to_value(&rep2).unwrap();
        let ledger2 = arm3_ledger(&w, &rep2_json, true);
        cells.push(json!({
            "schema": "three_way_oracle_cell/v1",
            "study": STUDY,
            "phase": phase,
            "arm": "arm3_prefetch_secondary",
            "engine": "graph_ic_compact_pf_dlp (compact open-addressing table + block prefetch; best frontier candidate of research/prime_compact_table_20261209)",
            "p": p,
            "r": r,
            "fixture_seed": fx["fixture_seed"],
            "engine_seed": fx["engine_seed"],
            "fb_size": fb_size,
            "walks": walks,
            "max_trials": max_trials,
            "report": rep2_json,
            "ledger": ledger2,
            "correctness": {
                "recovered_d": rep2.recovered_d,
                "verified_dg_eq_q": rep2.verified_dg_eq_q,
                "d_matches_sidecar": rep2.recovered_d == fx["target"]["d"].to_string(),
                "failed": rep2.failed,
            },
        }));
    }

    // ── matched rho references on E(F_p) ──
    cells.push(json!({
        "schema": "three_way_oracle_cell/v1",
        "study": STUDY,
        "phase": phase,
        "arm": "rho_negation_counted_reference",
        "p": p,
        "r": r,
        "result": run_rho_negation(&curve, g, q, &rho_seeds),
    }));
    cells.push(json!({
        "schema": "three_way_oracle_cell/v1",
        "study": STUDY,
        "phase": phase,
        "arm": "rho_prime_fast_wall_reference",
        "p": p,
        "r": r,
        "result": run_rho_prime_fast(p, a, b, r, g, q),
    }));

    // ── write artifacts ──
    std::fs::create_dir_all(out).expect("create artifacts dir");
    for c in &cells {
        let arm = c["arm"].as_str().unwrap();
        let path = out.join(format!("{phase}_p{p}_{arm}.json"));
        let text = serde_json::to_string_pretty(c).unwrap();
        std::fs::write(&path, text.clone() + "\n").expect("write cell");
        println!("wrote {} sha256 {}", path.display(), sha256_hex(text.as_bytes()));
    }
    cells
}

/// Witness-span diagnostic: the maximum rank arm 3 can reach at this
/// fixture is 1 + rank of the keep-last witness vectors {e_i + e_j} over
/// GF(r) (the d column adds at most one dimension).  If that is below
/// unknowns = B + 1, the engine can never reach full rank at this B —
/// the cell fails by construction, not by trial budget.  Reconstructs
/// the pair graph in the engine's insertion order (i ascending, doubling
/// before pairs, keep-last) with the engine's own arithmetic.
fn witness_span_diag(fx: &Value, fb_size: usize) -> Value {
    let p = fx["p"].as_u64().unwrap();
    let a = fx["curve"]["a"].as_u64().unwrap();
    let b = fx["curve"]["b"].as_u64().unwrap();
    let r = fx["order_r"].as_u64().unwrap();
    let curve = Curve64::new(p, a, b, r);
    let fp = Fp::new(p);
    let fb = crypto_lib::cryptanalysis::ec_ic_graph::build_factor_base(&curve, fb_size);
    // keep-last pair table in the engine's insertion order
    let mut table: std::collections::HashMap<u64, (usize, usize)> = std::collections::HashMap::new();
    for i in 0..fb.points.len() {
        // doubling (i, i)
        if let Some(s) = curve.add(fb.points[i], fb.points[i]) {
            table.insert(fp.from_mont(s.x), (i, i));
        }
        for j in (i + 1)..fb.points.len() {
            if let Some(s) = curve.add(fb.points[i], fb.points[j]) {
                table.insert(fp.from_mont(s.x), (i, j));
            }
        }
    }
    // rank of {e_i + e_j} over GF(r) via the engine's Echelon arithmetic
    let fexp = Fp::new(r);
    let mut basis = crypto_lib::cryptanalysis::ec_ic_graph::Echelon::new(fb_size);
    for (_x, (i, j)) in table.iter() {
        let mut row = vec![0u64; fb_size + 1];
        row[*i] = fexp.to_mont(1);
        if i != j {
            row[*j] = fexp.to_mont(1);
        }
        basis.push(&fexp, &row);
    }
    json!({
        "p": p,
        "r": r,
        "fb_size": fb_size,
        "factor_base_points": fb.points.len(),
        "distinct_witness_keys": table.len(),
        "witness_span_rank": basis.rank(),
        "max_reachable_rank": basis.rank() + 1,
        "need_cols": fb_size + 1,
        "admissible": basis.rank() + 1 >= fb_size + 1,
    })
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut phase = String::new();
    let mut out = PathBuf::from("research/three_way_oracle_protocol_20261210/artifacts");
    let mut fixtures_path =
        PathBuf::from("research/three_way_oracle_protocol_20261210/fixtures.json");
    let mut fb_size_override: Option<usize> = None;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--phase" => {
                i += 1;
                phase = args[i].clone();
            }
            "--out" => {
                i += 1;
                out = PathBuf::from(&args[i]);
            }
            "--fixtures" => {
                i += 1;
                fixtures_path = PathBuf::from(&args[i]);
            }
            "--fb-size" => {
                i += 1;
                fb_size_override = Some(args[i].parse().expect("--fb-size"));
            }
            other => panic!("unknown argument {other}"),
        }
        i += 1;
    }
    assert!(
        phase == "dev" || phase == "holdout" || phase == "diag",
        "--phase dev|holdout|diag required"
    );

    let doc: Value =
        serde_json::from_str(&std::fs::read_to_string(&fixtures_path).expect("read fixtures"))
            .expect("parse fixtures.json");
    assert_eq!(doc["study"].as_str().unwrap(), STUDY);
    assert_eq!(doc["protocol_version"].as_str().unwrap(), PROTOCOL_VERSION);
    assert_eq!(doc["frozen_before_outcomes"].as_bool().unwrap(), true);

    if phase == "diag" {
        let fb_size = fb_size_override.unwrap_or(doc["arm3_config"]["fb_size"].as_u64().unwrap() as usize);
        let diags: Vec<Value> = doc["fixtures"]
            .as_array()
            .unwrap()
            .iter()
            .map(|f| witness_span_diag(f, fb_size))
            .collect();
        let out_doc = json!({
            "schema": "three_way_oracle_diag/v1",
            "study": STUDY,
            "phase": "diag",
            "fb_size": fb_size,
            "diagnostics": diags,
        });
        let text = serde_json::to_string_pretty(&out_doc).unwrap();
        let dp = match fb_size_override {
            Some(b) => out.join(format!("diag_witness_span_B{b}.json")),
            None => out.join("diag_witness_span.json"),
        };
        std::fs::create_dir_all(&out).expect("create artifacts dir");
        std::fs::write(&dp, text.clone() + "\n").expect("write diag");
        println!("diag {} sha256 {}", dp.display(), sha256_hex(text.as_bytes()));
        for d in &diags {
            println!(
                "p={} r={} fb={} keys={} span={}/{} max_rank={} need={} admissible={}",
                d["p"], d["r"], d["factor_base_points"], d["distinct_witness_keys"],
                d["witness_span_rank"], d["fb_size"], d["max_reachable_rank"], d["need_cols"],
                d["admissible"],
            );
        }
        return;
    }

    let fixtures = doc["fixtures"].as_array().unwrap();
    let arm3_cfg = &doc["arm3_config"];
    let cells: Vec<Value> = if phase == "dev" {
        fixtures
            .iter()
            .filter(|f| f["role"].as_str().unwrap() == "development")
            .flat_map(|f| run_arm3_cells(f, arm3_cfg, &out, "dev"))
            .collect()
    } else {
        fixtures
            .iter()
            .filter(|f| {
                let role = f["role"].as_str().unwrap();
                role == "holdout-target-same-curve" || role == "holdout-size"
            })
            .flat_map(|f| run_arm3_cells(f, arm3_cfg, &out, "holdout"))
            .collect()
    };

    // ── summary with receipts ──
    let summary = json!({
        "schema": "three_way_oracle_summary/v1",
        "study": STUDY,
        "phase": phase,
        "protocol_version": PROTOCOL_VERSION,
        "host": {
            "note": "local development host, non-isolated; counted operations are the metric, wall is a practicality note (AGENTS.md §6)",
        },
        "cells": cells.iter().map(|c| {
            let arm = c["arm"].as_str().unwrap();
            let mut row = json!({
                "arm": arm,
                "p": c["p"],
                "file": format!("{phase}_p{}_{arm}.json", c["p"].as_u64().unwrap()),
            });
            if let Some(corr) = c.get("correctness") {
                row["correctness"] = corr.clone();
            }
            if let Some(l) = c.get("ledger") {
                row["ledger_total_bitops"] = l["phases_bitops"]["total"].clone();
                row["ledger_total_gae"] = l["total_gae_equivalent"].clone();
                row["bitops_per_verified_relation"] = l["bitops_per_verified_relation"].clone();
                row["verified_relations"] = l["verified_relations"].clone();
            }
            if let Some(r) = c.get("result") {
                row["result"] = r.clone();
            }
            row
        }).collect::<Vec<_>>(),
    });
    let sp = out.join(format!("{phase}_summary.json"));
    let text = serde_json::to_string_pretty(&summary).unwrap();
    std::fs::write(&sp, text.clone() + "\n").expect("write summary");
    println!("summary {} sha256 {}", sp.display(), sha256_hex(text.as_bytes()));
}
