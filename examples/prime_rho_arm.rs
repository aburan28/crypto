//! The rho arm: distance-remaining-to-rho measurement at the k-SUM round's
//! sizes.  Protocol (frozen before the run):
//! `research/oracle_rho_arm_20261210/PROTOCOL.md`.
//!
//! Counted reference: `prime_fast::rho_parallel` with `RhoConfig::tuned(r)`
//! (threads = 1, negation map, look-ahead, windowed cycle escape, stride
//! starts, unlimited steps) — the wall reference named in AGENTS.md §12;
//! its counted ops are 1.03x `rho.negation`'s within [0.98, 1.08]
//! (research/tuned_gae_20261020/).  Unit: group additions/doublings —
//! `total_steps` plus the complete `RhoOpCounts` breakdown.  Targets: the
//! round's frozen v1 fixtures (identical instances to the D-table cells, up
//! to the engines' ± sign convention, which leaves the DLP solution
//! invariant; the sidecar check pins it).

use crypto_lib::cryptanalysis::prime_fast::{rho_parallel, FastCurve, RhoConfig};
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::time::Instant;

/// The round's six curves (research/ksum_oracle_round_20261209/PROTOCOL.md
/// §2 + amendment v2 §8; the 44-bit anchor via the ladder fallback).
const L1_CURVES: &[(u32, u64, u64, u64)] = &[
    (24, 16777291, 40, 16773299),
    (28, 268436759, 40, 268440979),
    (32, 4294967687, 40, 4294939709),
    (36, 68719484831, 40, 68719634611),
    (40, 1099511628359, 40, 1099510541267),
    (44, 17592186044399, 95, 17592192476281),
];

const REPS: &[u8] = &[1, 2, 3];

fn master_seed() -> [u8; 32] {
    let d = Sha256::digest(b"isogeny-labs/crypto/ksum-dtable/2026-12-09/v1");
    let mut m = [0u8; 32];
    m.copy_from_slice(&d);
    m
}

fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// The round's v1 fixture derivation (domain "ksum-dtable/fixture/v1") —
/// the frozen manifest's seeds, so the targets are the identical instances
/// the D-table cells solved.
fn fixture_seed(master: &[u8; 32], p: u64, k: u8, rep: u8) -> u64 {
    let mut h = Sha256::new();
    h.update(b"ksum-dtable/fixture/v1");
    h.update([0u8]);
    h.update(master);
    h.update(p.to_be_bytes());
    h.update([k]);
    h.update([rep]);
    let d = h.finalize();
    let mut out = [0u8; 8];
    out.copy_from_slice(&d[..8]);
    u64::from_be_bytes(out)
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

fn write_json(path: &str, v: &Value) {
    if let Some(parent) = std::path::Path::new(path).parent() {
        let _ = std::fs::create_dir_all(parent);
    }
    std::fs::write(path, serde_json::to_string_pretty(v).unwrap()).expect("write artifact");
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut out = String::from("research/oracle_rho_arm_20261210/artifacts");
    if let Some(pos) = args.iter().position(|a| a == "--out") {
        out = args.get(pos + 1).cloned().unwrap_or(out);
    }
    let master = master_seed();
    let mut cells: Vec<Value> = Vec::new();
    let mut all_verified = true;

    for &(k, p, b_coef, r_recorded) in L1_CURVES {
        let curve = FastCurve::new(&format!("rho-arm-{k}"), p, (p - 3) % p, b_coef, r_recorded);
        // the round's generator convention: first x >= 2 that lifts
        let mut gx = 2u64;
        let g = loop {
            if let Some(pt) = curve.lift_x(gx) {
                break pt;
            }
            gx += 1;
        };
        eprintln!("k={k} p={p} r={r_recorded} (generator x={gx})");

        for &rep in REPS {
            let fixture = fixture_seed(&master, p, k as u8, rep);
            let mut state = fixture;
            let d_true = (splitmix64(&mut state) % (r_recorded - 1)) + 1;
            let q = curve.mul(Some(g), d_true).expect("target");
            let cfg = RhoConfig::tuned(r_recorded);
            // cfg: threads=1, negation=true, seed=1, max_steps=0 (unlimited),
            // look_ahead=true, cycle_window=16, stride_starts=true.
            let t0 = Instant::now();
            let res = rho_parallel(&curve, g, q, &cfg);
            let wall = t0.elapsed().as_secs_f64();
            let load0 = loadavg();
            let cell = match res {
                None => {
                    all_verified = false;
                    json!({
                        "arm": "rho", "size_bits": k, "p": p.to_string(),
                        "r": r_recorded.to_string(), "replicate": rep,
                        "rho_result": "none (unlimited steps exhausted or walk failed)",
                        "verified_dg_eq_q": false, "d_agrees_sidecar": false,
                        "wall_secs": wall, "loadavg": load0,
                        "rss_kb_after": vmhwm_kb(),
                    })
                }
                Some(res) => {
                    // Negation-map rho recovers the log up to sign:
                    // Q = ±[log]G.  Resolve the polarity, record it, and
                    // check the protocol's verification literally on the
                    // resolved log ([log]G == Q and log == d_true).
                    let v = curve.mul(Some(g), res.log);
                    let plus = v.map(|v| v.x == q.x && v.y == q.y).unwrap_or(false);
                    let nq = curve.neg(q);
                    let minus = v.map(|v| v.x == nq.x && v.y == nq.y).unwrap_or(false);
                    let polarity = if plus {
                        "+"
                    } else if minus {
                        "-"
                    } else {
                        "none"
                    };
                    let log = if minus {
                        (r_recorded - res.log % r_recorded) % r_recorded
                    } else {
                        res.log
                    };
                    let verified = plus || minus;
                    let d_agrees = log == d_true;
                    all_verified &= verified && d_agrees;
                    let o = &res.ops;
                    let total_ops = res.total_steps
                        + o.table_adds
                        + o.table_doubles
                        + o.initial_start_adds
                        + o.initial_start_doubles
                        + o.restart_adds
                        + o.restart_doubles
                        + o.escape_doubles
                        + o.collision_checks;
                    json!({
                        "arm": "rho",
                        "size_bits": k,
                        "p": p.to_string(),
                        "r": r_recorded.to_string(),
                        "replicate": rep,
                        "rho_log_raw": res.log,
                        "negation_map_polarity": polarity,
                        "rho_log": log,
                        "d_sidecar": d_true,
                        "d_agrees_sidecar": d_agrees,
                        "verified_dg_eq_q": verified,
                        "total_steps": res.total_steps,
                        "ops": {
                            "table_adds": o.table_adds,
                            "table_doubles": o.table_doubles,
                            "initial_start_adds": o.initial_start_adds,
                            "initial_start_doubles": o.initial_start_doubles,
                            "restart_adds": o.restart_adds,
                            "restart_doubles": o.restart_doubles,
                            "escape_doubles": o.escape_doubles,
                            "collision_checks": o.collision_checks,
                        },
                        "total_ops": total_ops,
                        "distinguished_points": res.distinguished_points,
                        "wall_secs": wall,
                        "threads": res.threads,
                        "walkers_per_thread": res.walkers_per_thread,
                        "dp_bits": res.dp_bits,
                        "config": {
                            "table_bits": cfg.table_bits,
                            "negation": cfg.negation,
                            "seed": cfg.seed,
                            "max_steps": cfg.max_steps,
                            "look_ahead": cfg.look_ahead,
                            "cycle_window": cfg.cycle_window,
                            "coeff_bits": cfg.coeff_bits,
                            "stride_starts": cfg.stride_starts,
                        },
                        "loadavg": load0,
                        "rss_kb_after": vmhwm_kb(),
                    })
                }
            };
            cells.push(cell.clone());
            write_json(&format!("{out}/k{k}_rep{rep}_rho.json"), &cell);
            eprintln!(
                "  [rho] rep{rep}: total_ops {} (steps {}, ops {}) verified {} d==sidecar {}",
                cell["total_ops"],
                cell["total_steps"],
                cell["ops"]["table_adds"].as_u64().unwrap_or(0)
                    + cell["ops"]["initial_start_adds"].as_u64().unwrap_or(0),
                cell["verified_dg_eq_q"],
                cell["d_agrees_sidecar"]
            );
        }
    }

    let summary = json!({
        "study": "crypto-rho-arm-20261210",
        "protocol": "research/oracle_rho_arm_20261210/PROTOCOL.md",
        "all_verified": all_verified,
        "cells": cells,
    });
    write_json(&format!("{out}/summary.json"), &summary);
    eprintln!("all_verified: {all_verified}");
    if !all_verified {
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Positive control at 24 bit: rho recovers a known scalar (up to the
    /// negation map's ±, resolved here exactly as the harness does) and the
    /// resolved log verifies [log]G == Q.
    #[test]
    fn rho_control_recovers_known_scalar() {
        let (k, p, b, r) = L1_CURVES[0];
        let curve = FastCurve::new("control", p, (p - 3) % p, b, r);
        let mut gx = 2u64;
        let g = loop {
            if let Some(pt) = curve.lift_x(gx) {
                break pt;
            }
            gx += 1;
        };
        let d = 12345u64;
        let q = curve.mul(Some(g), d).expect("target");
        let cfg = RhoConfig::tuned(r);
        let res = rho_parallel(&curve, g, q, &cfg).expect("rho result");
        let v = curve.mul(Some(g), res.log).expect("verify mul");
        let nq = curve.neg(q);
        let plus = v.x == q.x && v.y == q.y;
        let minus = v.x == nq.x && v.y == nq.y;
        assert!(plus || minus, "rho verification failed: {res:?}");
        let log = if minus {
            (r - res.log % r) % r
        } else {
            res.log
        };
        assert_eq!(log, d, "resolved log != d_true");
    }
}
