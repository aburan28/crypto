//! Frozen fixture and seed-manifest builder for the three-way oracle
//! comparison study (`research/three_way_oracle_protocol_20261210`,
//! study `crypto-three-way-oracle-protocol-20261210`, PR #7638).
//!
//! Emits `fixtures.json` and `seed-manifest.json` under the study
//! directory.  The manifest is frozen before any outcome
//! (`docs/experiment-seeds.md`, `isogeny-labs/experiment-seeds/v1`);
//! re-running must reproduce byte-identical files.
//!
//! ```bash
//! cargo run --release --bin three_way_oracle_fixtures -- \
//!     --out research/three_way_oracle_protocol_20261210
//! ```
//!
//! Every curve is a public synthetic known-answer fixture; the scalar
//! `d` is a validation-only sidecar held here, never solver input.

use crypto_lib::cryptanalysis::ec_ic_graph::{
    curve_order_bsgs, is_prime_u64, Affine, Curve64, Fp,
};
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::path::PathBuf;

const STUDY: &str = "crypto-three-way-oracle-protocol-20261210";
const PROTOCOL_VERSION: &str = "v1";
const MASTER_INPUT: &str = "isogeny-labs/crypto/three-way-oracle-protocol/2026-12-10/v1";

/// Development sizes: in the cover ledger's measured band (p <= 1823,
/// the harness's 64-bit limit) with frozen arm-2 references at seeds 1, 2.
const DEV_PRIMES: [u64; 3] = [503, 1009, 1511];
/// Held-out size: inside the band, frozen arm-2 references exist (seeds
/// 1, 2) but no development cell runs on it.
const HOLDOUT_PRIME: u64 = 1777;

/// Frozen curve-search rule (PROTOCOL.md §fixtures): a = p-3 ("a = -3",
/// ladder rule of research/prime_compact_table_20261209/PROTOCOL.md §3),
/// b scanned from 1; fallback a_canon + 1 mod p, at most 64 steps.
const B_SEARCH: u64 = 4096;
const A_FALLBACK_STEPS: u64 = 64;

/// Arm-3 frozen configuration (PROTOCOL.md §arms): B = 64 at every size
/// (admissible: B < (p-1)/2 for all frozen primes), incumbent walk count.
const FB_SIZE: usize = 64;
const MAX_TRIALS: u64 = 10_000_000;
const RESTART_EVERY: u64 = 1 << 14;
const WALKS: usize = 2;

fn master_seed() -> [u8; 32] {
    Sha256::digest(MASTER_INPUT.as_bytes()).into()
}

/// Fixture seed: unsigned big-endian first eight bytes of SHA-256 of
/// ASCII `three-way-oracle/fixture/v1`, one 0x00 byte, the 32 raw master
/// bytes, p as u64 big-endian, tag byte (0x00 development, 0x01 holdout).
fn fixture_seed(master: &[u8; 32], p: u64, tag: u8) -> u64 {
    let mut h = Sha256::new();
    h.update(b"three-way-oracle/fixture/v1");
    h.update([0u8]);
    h.update(master);
    h.update(p.to_be_bytes());
    h.update([tag]);
    let d = h.finalize();
    u64::from_be_bytes(d[0..8].try_into().unwrap())
}

/// Arm-2 holdout cover-spec seed (same pattern, own domain).
fn cover_seed(master: &[u8; 32], p: u64, tag: u8) -> u64 {
    let mut h = Sha256::new();
    h.update(b"three-way-oracle/cover-spec/v1");
    h.update([0u8]);
    h.update(master);
    h.update(p.to_be_bytes());
    h.update([tag]);
    let d = h.finalize();
    u64::from_be_bytes(d[0..8].try_into().unwrap())
}

/// Arm-1 28-bit census seed (own domain).
fn census_seed(master: &[u8; 32]) -> u64 {
    let mut h = Sha256::new();
    h.update(b"three-way-oracle/census-28/v1");
    h.update([0u8]);
    h.update(master);
    let d = h.finalize();
    u64::from_be_bytes(d[0..8].try_into().unwrap())
}

/// The source-defined u64 SplitMix64 of examples/prime_graph_ic_ladder.rs.
fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// Multiplicative order of `p` modulo the prime `r` (MOV check).
fn mov_order(p: u64, r: u64) -> u64 {
    let mut x = p % r;
    let mut k: u64 = 1;
    while x != 1 {
        x = (x as u128 * p as u128 % r as u128) as u64;
        k += 1;
        if k > r {
            return 0;
        }
    }
    k
}

/// Trial division primality for the cited fixtures (p, r <= 2^28).
fn is_prime_small(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    let mut i = 2u64;
    while i * i <= n {
        if n % i == 0 {
            return false;
        }
        i += 1;
    }
    true
}

struct Built {
    p: u64,
    a_canon: u64,
    b_canon: u64,
    r: u64,
    t: i64,
    g_canon: (u64, u64),
    fixture_seed: u64,
    d_true: u64,
    q_canon: (u64, u64),
    engine_seed: u64,
    mov: u64,
}

/// Deterministic fixture construction with the full workspace-#471
/// hygiene filter applied during the scan (PROTOCOL.md §fixtures).
fn build_fixture(p: u64, master: &[u8; 32], tag: u8) -> Option<Built> {
    let fs = fixture_seed(master, p, tag);
    for a_step in 0..A_FALLBACK_STEPS {
        let a_canon = (p - 3 + a_step) % p;
        for b in 1..=B_SEARCH {
            // Non-singular: 4a^3 + 27b^2 != 0 (mod p); plain u64 is exact
            // at these sizes (a, b < 2^32, p < 2^11).
            let a3 = (a_canon as u128 * a_canon as u128 % p as u128 * a_canon as u128 % p as u128) as u64;
            let b2 = (b as u128 * b as u128 % p as u128) as u64;
            let disc = (4 * a3 + 27 * b2) % p;
            if disc == 0 {
                continue;
            }
            let curve = Curve64::new(p, a_canon, b, 1);
            let Some((order, _base)) = curve_order_bsgs(&curve) else {
                continue;
            };
            if !is_prime_u64(order) {
                continue;
            }
            let r = order;
            // t = p + 1 - r; supersingular check t != 0 (mod p).
            let t = (p as i128 + 1 - r as i128) as i64;
            if t % p as i64 == 0 {
                continue;
            }
            // Not anomalous: #E != p.
            if r == p {
                continue;
            }
            // j not in {0, 1728}: j = 0 iff a == 0; j = 1728 iff b == 0.
            if a_canon == 0 || b == 0 {
                continue;
            }
            // MOV: ord_r(p) > 200.
            let mov = mov_order(p, r);
            if mov <= 200 {
                continue;
            }
            // Generator: first x >= 1 that lifts (canonical +/-y, ladder
            // rule); on a prime-order curve every nonidentity point
            // generates.
            let mut g: Option<Affine> = None;
            let mut x = 1u64;
            while x < p {
                if let Some(pt) = curve.lift_x(x) {
                    g = Some(pt);
                    break;
                }
                x += 1;
            }
            let g = g?;
            // [r]G = O.
            if curve.scalar_mul(r, g).is_some() {
                continue;
            }
            // Target sidecar: d = splitmix64(fixture_seed) mod (r-1) + 1.
            let mut state = fs;
            let d_true = splitmix64(&mut state) % (r - 1) + 1;
            let q = curve.scalar_mul(d_true, g)?;
            let fp = Fp::new(p);
            return Some(Built {
                p,
                a_canon,
                b_canon: b,
                r,
                t,
                g_canon: (fp.from_mont(g.x), fp.from_mont(g.y)),
                fixture_seed: fs,
                d_true,
                q_canon: (fp.from_mont(q.x), fp.from_mont(q.y)),
                engine_seed: fs ^ 0x1c1c_1c1c,
                mov,
            });
        }
    }
    None
}

fn built_json(b: &Built) -> Value {
    json!({
        "p": b.p,
        "curve": {"form": "y^2 = x^3 + a x + b", "a": b.a_canon, "b": b.b_canon},
        "order_r": b.r,
        "trace_t": b.t,
        "generator": {"x": b.g_canon.0, "y": b.g_canon.1},
        "fixture_seed": format!("{:016x}", b.fixture_seed),
        "target": {
            "d": b.d_true,
            "Q": {"x": b.q_canon.0, "y": b.q_canon.1},
            "note": "d is a validation-only sidecar; solvers see (curve, G, Q) only",
        },
        "engine_seed": format!("{:016x}", b.engine_seed),
        "rho_control_seeds": [
            format!("{:016x}", 0x9e37_79b9_7f4a_7c15u64 ^ 0u64),
            format!("{:016x}", 0x9e37_79b9_7f4a_7c15u64 ^ 0x1_0000_0001_b3u64),
            format!("{:016x}", 0x9e37_79b9_7f4a_7c15u64 ^ 2 * 0x1_0000_0001_b3u64),
        ],
        "hygiene": {
            "p_prime": true,
            "delta_nonzero": true,
            "j_not_0_or_1728": true,
            "prime_order_cofactor_1": true,
            "t_not_0_mod_p": true,
            "order_not_p": true,
            "mov_ord_r_p": b.mov,
            "mov_ord_r_p_gt_200": true,
            "not_isogenous_to_j0_j1728": "prime order => every F_p-isogeny out of E has trivial or full kernel => only the trivial isogeny to itself; recorded argument",
        },
    })
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut out = PathBuf::from("research/three_way_oracle_protocol_20261210");
    let mut i = 0;
    while i < args.len() {
        if args[i] == "--out" {
            i += 1;
            out = PathBuf::from(&args[i]);
        } else {
            panic!("unknown argument {}", args[i]);
        }
        i += 1;
    }
    std::fs::create_dir_all(&out).expect("create out dir");

    let master = master_seed();
    let master_hex: String = master.iter().map(|b| format!("{b:02x}")).collect();

    // ── development fixtures ──────────────────────────────────────────
    let mut fixtures: Vec<Value> = Vec::new();
    for (idx, &p) in DEV_PRIMES.iter().enumerate() {
        assert!(is_prime_small(p), "dev prime {p} not prime");
        let dev = build_fixture(p, &master, 0x00).expect("no development fixture found");
        let hold = build_fixture(p, &master, 0x01).expect("no holdout fixture found");
        assert_eq!(dev.a_canon, hold.a_canon);
        assert_eq!(dev.b_canon, hold.b_canon);
        let mut v = built_json(&dev);
        v["index"] = json!(idx);
        v["role"] = json!("development");
        fixtures.push(v);
        let mut h = built_json(&hold);
        h["index"] = json!(idx);
        h["role"] = json!("holdout-target-same-curve");
        fixtures.push(h);
    }
    // ── held-out size ─────────────────────────────────────────────────
    assert!(is_prime_small(HOLDOUT_PRIME), "holdout prime not prime");
    let ho = build_fixture(HOLDOUT_PRIME, &master, 0x01)
        .expect("no holdout-size fixture found");
    let mut hv = built_json(&ho);
    hv["index"] = json!(DEV_PRIMES.len() as u64);
    hv["role"] = json!("holdout-size");
    fixtures.push(hv);

    // ── arm-1 census fixtures (verified elsewhere; re-verified here) ──
    // Toy: E/F113 y^2 = x^3 + x + 29, G = (1,12), ord 103
    // (runs/elliptic_unit_native_norm_20261209/REPORT.md, exhaustive
    // norm census of 10,201 pairs).
    let fp113 = Fp::new(113);
    let c113 = Curve64::new(113, 1, 29, 103);
    let g113 = Affine {
        x: fp113.to_mont(1),
        y: fp113.to_mont(12),
    };
    assert!(is_prime_small(113) && is_prime_small(103));
    assert!(
        c113.scalar_mul(103, g113).is_none(),
        "F113 fixture: [103]G != O"
    );
    // 28-bit: ECDB icv1-fp28-t10131-f8b12347 (same report).
    let p28: u64 = 141633133;
    let r28: u64 = 141623003;
    let a28: u64 = 121897889;
    let b28: u64 = 69802990;
    let g28x: u64 = 104053844;
    let g28y: u64 = 83595558;
    assert!(is_prime_small(p28), "28-bit p not prime");
    assert!(is_prime_small(r28), "28-bit r not prime");
    let c28 = Curve64::new(p28, a28, b28, r28);
    let fp28 = Fp::new(p28);
    let g28 = Affine {
        x: fp28.to_mont(g28x),
        y: fp28.to_mont(g28y),
    };
    assert!(
        c28.scalar_mul(r28, g28).is_none(),
        "28-bit fixture: [r]G != O"
    );
    let cs28 = census_seed(&master);

    let arm1 = json!({
        "status": "designed-not-run (this round)",
        "fixtures": [
            {
                "name": "F113-toy",
                "p": 113, "a": 1, "b": 29, "G": [1, 12], "r": 103,
                "census": "all 101 eligible points (exhaustive)",
                "source": "runs/elliptic_unit_native_norm_20261209/REPORT.md (norm identity verified on 10,201 eligible ordered pairs)",
                "reverified_here": "[103]G = O and 103, 113 prime, by this tool",
            },
            {
                "name": "icv1-fp28-t10131-f8b12347",
                "p": p28, "a": a28, "b": b28, "G": [g28x, g28y], "r": r28,
                "census": "1,024 deterministically sampled pairs",
                "census_seed": format!("{:016x}", cs28),
                "census_seed_derivation": "first eight bytes of SHA-256 of ASCII three-way-oracle/census-28/v1, one 0x00 byte, the 32 raw master bytes",
                "source": "same report (1,024 sampled pairs, norm constant 115177472)",
                "reverified_here": "[r]G = O and p, r prime by trial division, by this tool",
            },
        ],
        "probe": "Miller-unit valuation Phi_G smoothness census (PROTOCOL.md §arm-1)",
    });

    // ── assemble fixtures.json ────────────────────────────────────────
    let fixtures_doc = json!({
        "schema": "three_way_oracle_fixtures/v1",
        "study": STUDY,
        "protocol_version": PROTOCOL_VERSION,
        "frozen_before_outcomes": true,
        "master_seed": master_hex,
        "master_seed_input": MASTER_INPUT,
        "arm3_config": {
            "fb_size": FB_SIZE,
            "max_trials": MAX_TRIALS,
            "restart_every": RESTART_EVERY,
            "walks": WALKS,
            "admissibility": "B = 64 < (p-1)/2 for every frozen prime (liftable abscissae ~ (p-1)/2)",
        },
        "fixtures": fixtures,
        "arm2_cells": {
            "development": [
                {"p": 503, "seed": 1, "source": "frozen ledger reference experiments/32_jv_cover_sieve_dlp_503.json (disclosed reuse)"},
                {"p": 503, "seed": 2, "source": "frozen ledger reference experiments/32_jv_cover_sieve_dlp_503.json (disclosed reuse)"},
                {"p": 1009, "seed": 1, "source": "frozen ledger reference experiments/32_jv_cover_sieve_dlp_1009.json (disclosed reuse)"},
                {"p": 1009, "seed": 2, "source": "frozen ledger reference experiments/32_jv_cover_sieve_dlp_1009.json (disclosed reuse)"},
                {"p": 1511, "seed": 1, "source": "frozen ledger reference experiments/32_jv_cover_sieve_dlp_1511.json (disclosed reuse)"},
                {"p": 1511, "seed": 2, "source": "frozen ledger reference experiments/32_jv_cover_sieve_dlp_1511.json (disclosed reuse)"},
            ],
            "holdout": [
                {"p": HOLDOUT_PRIME, "seed": cover_seed(&master, HOLDOUT_PRIME, 0x01), "source": "fresh spec seed, this manifest; frozen references for 1777 (seeds 1, 2) are prior context only"},
            ],
        },
        "arm1": arm1,
    });

    // ── assemble seed-manifest.json ───────────────────────────────────
    let manifest = json!({
        "schema": "isogeny-labs/experiment-seeds/v1",
        "study": STUDY,
        "protocol_version": PROTOCOL_VERSION,
        "frozen_before_outcomes": true,
        "master_seed": master_hex,
        "master_seed_input": MASTER_INPUT,
        "master_seed_width_bits": 256,
        "hash": "SHA-256 (sha2 crate, FIPS 180-4)",
        "prng": {
            "target_sidecar": "SplitMix64, source-defined u64 wrapping state increment (examples/prime_graph_ic_ladder.rs), seeded with the fixture seed, little-endian output chunk",
            "curve_search": "deterministic scan, no RNG",
            "engine_walk": "the engine's internal sampler seeded by GraphIcOptions.seed (walk draws, restarts, block order); stream shared by every arm-3 cell at the same fixture (paired, declared)",
            "no_wall_clock_pid_host_or_entropy_randomness": true,
        },
        "derivations": {
            "fixture_seed": "unsigned big-endian first eight bytes of SHA-256 of ASCII 'three-way-oracle/fixture/v1', one 0x00 byte, the 32 raw master bytes, p as u64 big-endian, tag byte (0x00 development target, 0x01 holdout target)",
            "target_sidecar": "d = SplitMix64(fixture_seed) mod (r-1) + 1; Q = [d]G; d held in evaluator custody only (fixtures.json), never solver input",
            "engine_seed": "fixture_seed XOR 0x1c1c1c1c (compact-table pattern; paired stream across arm-3 cells at one fixture)",
            "rho_negation_control": "pollard_rho_brent_seeded walk seeds 0x9e3779b97f4a7c15 ^ (rep * 0x100000001b3), rep in 0..3 (compact-table pattern; arm-independent)",
            "rho_prime_fast_wall": "prime_fast::rho_parallel with RhoConfig::tuned(r): threads=1, negation=true, seed=1 (tuned default); timing reference only, not counted",
            "arm2_dev_seeds": "the cover ledger's frozen seeds 1, 2 at each development size (published, disclosed reuse; not derived from this master seed)",
            "arm2_holdout_seed": "unsigned big-endian first eight bytes of SHA-256 of ASCII 'three-way-oracle/cover-spec/v1', one 0x00 byte, the 32 raw master bytes, 1777 as u64 big-endian, tag 0x01",
            "arm1_census_seed_28bit": "unsigned big-endian first eight bytes of SHA-256 of ASCII 'three-way-oracle/census-28/v1', one 0x00 byte, the 32 raw master bytes",
        },
        "holdout": {
            "target_holdouts": "tag 0x01 fixture seeds at the three development primes (same curves, fresh targets); run after the development matrix, reported separately",
            "size_holdout": "p = 1777 (inside the arm-2 band; frozen references cited as prior context, fresh cells only)",
            "independent_of_development": true,
        },
        "duplicate_seed_detection": "fixture seeds differ by p and tag; the six arm-2 development seeds are the ledger's published (p, seed) pairs; no two logical streams in this manifest share a seed",
    });

    let fp = out.join("fixtures.json");
    std::fs::write(&fp, serde_json::to_string_pretty(&fixtures_doc).unwrap() + "\n")
        .expect("write fixtures.json");
    let mp = out.join("seed-manifest.json");
    std::fs::write(&mp, serde_json::to_string_pretty(&manifest).unwrap() + "\n")
        .expect("write seed-manifest.json");

    // Receipts: SHA-256 of both files.
    let fix_sha = format!("{:x}", Sha256::digest(std::fs::read(&fp).unwrap()));
    let man_sha = format!("{:x}", Sha256::digest(std::fs::read(&mp).unwrap()));
    println!("fixtures.json  sha256 {fix_sha}");
    println!("seed-manifest.json sha256 {man_sha}");
    for f in &fixtures {
        println!(
            "p={} role={} r={} t={} G=({},{}) d={} Q=({},{}) mov={}",
            f["p"].as_u64().unwrap(),
            f["role"].as_str().unwrap(),
            f["order_r"].as_u64().unwrap(),
            f["trace_t"].as_i64().unwrap(),
            f["generator"]["x"].as_u64().unwrap(),
            f["generator"]["y"].as_u64().unwrap(),
            f["target"]["d"].as_u64().unwrap(),
            f["target"]["Q"]["x"].as_u64().unwrap(),
            f["target"]["Q"]["y"].as_u64().unwrap(),
            f["hygiene"]["mov_ord_r_p"].as_u64().unwrap(),
        );
    }
}
