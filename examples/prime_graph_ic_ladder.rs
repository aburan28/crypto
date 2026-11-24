//! Generic graph-based index-calculus ECDLP ladder (single-limb engine).
//!
//! ```bash
//! # reproduce the known-answer ladder on the repo's j=0 bench curves
//! cargo run --release --example prime_graph_ic_ladder -- --bits 16
//! cargo run --release --example prime_graph_ic_ladder -- --bits 20 --compare-semaev
//! cargo run --release --example prime_graph_ic_ladder -- --bits 24
//!
//! # the Mersenne prime target
//! cargo run --release --example prime_graph_ic_ladder -- --p 2147483647 --fb 1024
//! ```
//!
//! Public synthetic known-answer only.  The scalar `d` is a
//! validation-only sidecar: it is used to *build* the public target
//! `Q = [d]G`, never as solver input.  Both solvers see only
//! `(curve, G, Q)`.

#![recursion_limit = "1024"]

use crypto_lib::cryptanalysis::ec_ic_graph::{
    find_prime_order_curve, graph_ic_dlp, pollard_rho_brent_seeded, Affine, Curve64, GraphIcOptions,
};
use crypto_lib::ecc::curve::CurveParams;
use crypto_lib::cryptanalysis::ec_index_calculus::pollard_rho_ecdlp;
use crypto_lib::cryptanalysis::research_bench::bench_curves_j0;
use num_bigint::BigUint;
use std::time::Instant;

fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

fn big_to_u64(x: &BigUint) -> u64 {
    let digits = x.to_u64_digits();
    digits.first().copied().unwrap_or(0)
}

struct Args {
    bits: Option<u32>,
    p: Option<u64>,
    seed: u64,
    fb: Option<usize>,
    compare_semaev: bool,
    a_zero: bool,
    out: Option<String>,
    restart: Option<u64>,
    reps: u64,
    rho_only: bool,
    max_trials: u64,
}

fn parse_args() -> Args {
    let mut args = Args {
        bits: None,
        p: None,
        seed: 20261123,
        fb: None,
        compare_semaev: false,
        a_zero: false,
        out: None,
        restart: None,
        reps: 9,
        rho_only: false,
        max_trials: 2_000_000_000,
    };
    let raw: Vec<String> = std::env::args().collect();
    let mut i = 1;
    while i < raw.len() {
        match raw[i].as_str() {
            "--bits" => {
                args.bits = raw.get(i + 1).and_then(|s| s.parse().ok());
                i += 2;
            }
            "--p" => {
                args.p = raw.get(i + 1).and_then(|s| s.parse().ok());
                i += 2;
            }
            "--seed" => {
                args.seed = raw.get(i + 1).and_then(|s| s.parse().ok()).unwrap_or(args.seed);
                i += 2;
            }
            "--fb" => {
                args.fb = raw.get(i + 1).and_then(|s| s.parse().ok());
                i += 2;
            }
            "--compare-semaev" => {
                args.compare_semaev = true;
                i += 1;
            }
            "--a0" => {
                args.a_zero = true;
                i += 1;
            }
            "--out" => {
                args.out = raw.get(i + 1).cloned();
                i += 2;
            }
            "--restart" => {
                args.restart = raw.get(i + 1).and_then(|s| s.parse().ok());
                i += 2;
            }
            "--max-trials" => {
                args.max_trials = raw.get(i + 1).and_then(|s| s.parse().ok()).unwrap_or(args.max_trials);
                i += 2;
            }
            "--rho-only" => {
                args.rho_only = true;
                i += 1;
            }
            "--reps" => {
                args.reps = raw.get(i + 1).and_then(|s| s.parse().ok()).unwrap_or(9);
                i += 2;
            }
            other => {
                eprintln!("unknown argument {other}");
                std::process::exit(2);
            }
        }
    }
    args
}

fn main() {
    let args = parse_args();

    // ── curve selection ─────────────────────────────────────────────
    // (a) an explicit prime: generate a prime-order curve deterministically
    // (b) a ladder rung on the repo's j=0 bench curves
    let (curve, gx_canon, source, preset, semaev_curve) = if let Some(p) = args.p {
        let a_canon = if args.a_zero { 0 } else { p - 3 };
        let preset = if args.a_zero { "j0".to_string() } else { "a=-3".to_string() };
        // a = p-3 / a = 0 have only a handful of (CM) twists, so for some
        // primes no prime-order twist exists at all.  Fall back to a generic
        // curve coefficient before giving up.
        let mut a_try = a_canon;
        let mut found = None;
        let mut preset_used = preset.clone();
        for step in 0..64u64 {
            if let Some(c) = find_prime_order_curve(p, a_try, 1, 4096) {
                found = Some(c);
                break;
            }
            a_try = (a_try + 1) % p;
            if a_try == 0 || a_try == p {
                a_try = 1;
            }
            preset_used = format!("generic a={}", a_try);
            let _ = step;
        }
        let curve = match found {
            Some(c) => c,
            None => {
                eprintln!("no prime-order curve found over p={p}");
                std::process::exit(3);
            }
        };
        let preset = preset_used;
        // first x that lifts gives the generator used for both arms
        let mut gx = 1u64;
        let gy = loop {
            if let Some(pt) = curve.lift_x(gx) {
                break curve.fp.from_mont(pt.y);
            }
            gx += 1;
        };
        // For j=0 generated curves, also expose BigUint parameters so the
        // incumbent Semaev-S3 driver can be run on the identical curve.
        let semaev_params = if args.a_zero {
            Some(CurveParams {
                name: "generated-j0",
                p: BigUint::from(curve.fp.p),
                a: BigUint::from(0u32),
                b: BigUint::from(curve.fp.from_mont(curve.b)),
                gx: BigUint::from(gx),
                gy: BigUint::from(gy),
                n: BigUint::from(curve.n),
                h: 1,
            })
        } else {
            None
        };
        (curve, gx, format!("generated:p={p}"), preset, semaev_params)
    } else {
        let bits = args.bits.unwrap_or(20);
        let found = bench_curves_j0().into_iter().find(|(b, _)| *b == bits);
        let Some((_, params)) = found else {
            eprintln!("no j=0 bench curve at {bits} bits (pass --p <prime>)");
            std::process::exit(2);
        };
        let curve = Curve64::new(
            big_to_u64(&params.p),
            big_to_u64(&params.a),
            big_to_u64(&params.b),
            big_to_u64(&params.n),
        );
        (
            curve,
            big_to_u64(&params.gx),
            format!("bench:{}", params.name),
            "j0".to_string(),
            Some(params),
        )
    };

    let fp = curve.fp;
    let g = match curve.lift_x(gx_canon) {
        Some(pt) => pt,
        None => {
            eprintln!("generator x does not lift");
            std::process::exit(3);
        }
    };
    // The bench curves publish the generator; use its exact y when it
    // differs from the canonical lift, so the comparison uses the same
    // point as the historical ladder.
    let g = if let Some(params) = semaev_curve.as_ref() {
        let y = big_to_u64(&params.gy);
        Affine {
            x: g.x,
            y: fp.to_mont(y),
        }
    } else {
        g
    };
    if !curve.is_on_curve(g) {
        eprintln!("generator not on curve");
        std::process::exit(3);
    }

    // ── deterministic target (validation-only sidecar) ──────────────
    let mut state = args.seed;
    let d_true = (splitmix64(&mut state) % (curve.n - 1)) + 1;
    let q = curve.scalar_mul(d_true, g).expect("target");
    let q_canon = (fp.from_mont(q.x), fp.from_mont(q.y));

    if args.rho_only {
        // Measurement-only arm: many independent rho walk tables on the
        // identical public point.  rho's per-target cost is heavy-tailed, so
        // a scaling claim needs quantiles, not one lucky cycle.
        let mut samples: Vec<f64> = Vec::new();
        let mut iters: Vec<u64> = Vec::new();
        for rep in 0..args.reps {
            let r = pollard_rho_brent_seeded(
                &curve,
                g,
                q,
                200_000_000,
                0x9e37_79b9_7f4a_7c15 ^ rep.wrapping_mul(0x1_0000_0001_b3),
            );
            if r.d.map(|d| curve.scalar_mul(d, g) == Some(q)).unwrap_or(false) {
                samples.push(r.wall_ms);
                iters.push(r.iterations);
            }
        }
        samples.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let n = samples.len();
        let q = |f: f64| samples[((n as f64 - 1.0) * f).round() as usize];
        let out = serde_json::json!({
            "arm": "rho_only",
            "p": curve.fp.p.to_string(),
            "p_bits": 64 - curve.fp.p.leading_zeros(),
            "n": curve.n.to_string(),
            "a_preset": preset,
            "generator": [fp.from_mont(g.x).to_string(), fp.from_mont(g.y).to_string()],
            "public_target_q": [q_canon.0.to_string(), q_canon.1.to_string()],
            "target_seed": args.seed,
            "samples": n,
            "wall_ms_median": q(0.5),
            "wall_ms_mean": samples.iter().sum::<f64>() / n as f64,
            "wall_ms_p10": q(0.1),
            "wall_ms_p90": q(0.9),
            "wall_ms_min": samples.first().copied(),
            "wall_ms_max": samples.last().copied(),
            "iterations_median": iters[n / 2],
        });
        let text = serde_json::to_string_pretty(&out).unwrap();
        if let Some(path) = args.out.as_ref() {
            if let Some(parent) = std::path::Path::new(path).parent() {
                let _ = std::fs::create_dir_all(parent);
            }
            std::fs::write(path, &text).expect("write artifact");
        }
        println!("{text}");
        return;
    }

    // ── index calculus, split stage timers ──────────────────────────
    let fb_size = args
        .fb
        .unwrap_or_else(|| match args.bits.unwrap_or(31) {
            0..=17 => 64,
            18..=21 => 160,
            22..=25 => 400,
            _ => 1024,
        });
    let opts = GraphIcOptions {
        fb_size,
        max_trials: args.max_trials,
        seed: args.seed ^ 0x1c1c_1c1c,
        restart_every: args.restart.unwrap_or(1 << 14),
    };

    let t0 = Instant::now();
    let report = graph_ic_dlp(&curve, g, q, &opts, &preset);
    let ic_wall_ms = t0.elapsed().as_secs_f64() * 1e3;

    // ── paired rho controls on the identical public point ───────────
    let t1 = Instant::now();
    let _ = t1; // affordable controls only: one Brent arm below

    // Tuned control: Brent + r-adding walk, same field/curve code.
    // Nine independent walk tables, because a single rho sample has a
    // ~3x spread in cycle length; the median is the honest number.
    let mut rho_samples: Vec<f64> = Vec::new();
    let mut rho_iters: Vec<u64> = Vec::new();
    let mut rho_single = None;
    for rep in 0..args.reps.max(1) {
        let rep_run = pollard_rho_brent_seeded(
            &curve,
            g,
            q,
            50_000_000,
            0x9e37_79b9_7f4a_7c15 ^ (rep.wrapping_mul(0x1000_0000_1b3)),
        );
        if rep_run.d.map(|d| curve.scalar_mul(d, g) == Some(q)).unwrap_or(false) {
            rho_samples.push(rep_run.wall_ms);
            rho_iters.push(rep_run.iterations);
        }
        if rep == 0 {
            rho_single = Some(rep_run);
        }
    }
    rho_samples.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let rho_median_ms = if rho_samples.is_empty() {
        f64::NAN
    } else {
        rho_samples[rho_samples.len() / 2]
    };
    let rho_fast = rho_single.expect("one rho sample");
    let rho_fast_ok = rho_fast
        .d
        .map(|d| curve.scalar_mul(d, g) == Some(q))
        .unwrap_or(false);


    // ── optional: the incumbent Semaev-S3 sweep, same curve, same Q ─
    let mut semaev_json = serde_json::json!(null);
    if args.compare_semaev {
        if let Some(params) = semaev_curve.as_ref() {
            let a_fe = params.a_fe();
            let big_q = crypto_lib::ecc::point::Point::Affine {
                x: crypto_lib::ecc::field::FieldElement::new(
                    BigUint::from(q_canon.0),
                    params.p.clone(),
                ),
                y: crypto_lib::ecc::field::FieldElement::new(
                    BigUint::from(q_canon.1),
                    params.p.clone(),
                ),
            };
            let big_g = crypto_lib::ecc::point::Point::Affine {
                x: crypto_lib::ecc::field::FieldElement::new(
                    params.gx.clone(),
                    params.p.clone(),
                ),
                y: crypto_lib::ecc::field::FieldElement::new(
                    params.gy.clone(),
                    params.p.clone(),
                ),
            };
            let target_orbits = (1usize << (args.bits.unwrap_or(20) / 2 + 2)).min(40);
            let max_trials = (1usize << (args.bits.unwrap_or(20) + 4)).min(1_000_000);
            let t2 = Instant::now();
            let staged = crypto_lib::cryptanalysis::ec_index_calculus_j0::j0_index_calculus_dlp_staged(
                params, &big_g, &big_q, target_orbits, 8, max_trials, 64,
            );
            let semaev_ms = t2.elapsed().as_secs_f64() * 1e3;
            let _ = a_fe;
            let (ok, rec, stage) = match staged {
                Some((d, rep)) => (
                    curve.scalar_mul(big_to_u64(&d), g) == Some(q),
                    Some(d.to_string()),
                    Some(rep),
                ),
                None => (false, None, None),
            };
            semaev_json = serde_json::json!({
                "engine": "semaev_s3_quadratic_zeta_orbit",
                "wall_ms": semaev_ms,
                "recovered_d": rec,
                "recovered_verified_against_q": ok,
                "stages": stage,
                "note": "incumbent prime-field ladder driver on the identical curve and public Q; reported for equal-size wall comparison only",
            });
        }
    }

    let agree = match (report.recovered_d.parse::<u64>(), rho_fast.d) {
        (Ok(a), Some(b)) => a == b && a == d_true,
        _ => false,
    };

    let out = serde_json::json!({
        "engine": "ec_ic_graph::graph_ic_dlp",
        "engine_class": "generic single-limb Montgomery pair-sum-graph index calculus",
        "curve_source": source,
        "a_preset": preset,
        "p": curve.fp.p.to_string(),
        "p_bits": 64 - curve.fp.p.leading_zeros(),
        "n": curve.n.to_string(),
        "generator": [fp.from_mont(g.x).to_string(), fp.from_mont(g.y).to_string()],
        "public_target_q": [q_canon.0.to_string(), q_canon.1.to_string()],
        "target_seed": args.seed,
        "d_truth_validation_sidecar": d_true.to_string(),
        "fb_size": report.fb_size,
        "pair_graph_entries": report.pair_graph_entries,
        "pair_graph_collapsed": report.pair_graph_collapsed,
        "ic_wall_ms": ic_wall_ms,
        "ic_stage_ms": report.stage_ms,
        "ic_stats": report.stats,
        "ic_rank": report.rank,
        "ic_sign_mismatches": report.stats.sign_mismatches,
        "ic_fb_logs_checked": report.fb_logs_checked,
        "ic_fb_logs_verified": report.fb_logs_verified,
        "ic_unknowns": report.unknowns,
        "ic_recovered_d": report.recovered_d,
        "ic_verified_dg_eq_q": report.verified_dg_eq_q,
        "ic_failed": report.failed,
        "rho_brent_ms": rho_median_ms,
        "rho_brent_single_ms": rho_fast.wall_ms,
        "rho_brent_samples_ms": rho_samples,
        "rho_brent_iterations_samples": rho_iters,
        "restart_every": opts.restart_every,
        "rho_brent_iterations": rho_fast.iterations,
        "rho_brent_ok": rho_fast_ok,
        "rho_brent_recovered": rho_fast.d.map(|d| d.to_string()),
        "semaev_s3_control": semaev_json,
        "ic_agrees_rho_and_truth": agree,
        "claim_boundary": "public synthetic known-answer; IC is not claimed to beat rho in wall clock at any measured size; no key recovery; no asymptotic claim",
    });

    let text = serde_json::to_string_pretty(&out).unwrap();
    if let Some(path) = args.out.as_ref() {
        if let Some(parent) = std::path::Path::new(path).parent() {
            let _ = std::fs::create_dir_all(parent);
        }
        std::fs::write(path, &text).expect("write artifact");
    }
    println!("{text}");

    // Repo-level rho as a second control (BigUint path).  Only for small
    // primes: it needs ~1.7*sqrt(n) BigUint point additions and costs
    // minutes at 34 bits, which is not informative.
    if curve.fp.p > (1 << 26) {
        if !report.verified_dg_eq_q || !rho_fast_ok || !agree {
            std::process::exit(1);
        }
        return;
    }
    let t3 = Instant::now();
    let rho_big = pollard_rho_ecdlp(
        // Rebuild a BigUint view only for the control.
        &CurveParams {
            name: "u64-mirror",
            p: BigUint::from(curve.fp.p),
            a: BigUint::from(fp.from_mont(curve.a)),
            b: BigUint::from(fp.from_mont(curve.b)),
            gx: BigUint::from(fp.from_mont(g.x)),
            gy: BigUint::from(fp.from_mont(g.y)),
            n: BigUint::from(curve.n),
            h: 1,
        },
        &crypto_lib::ecc::point::Point::Affine {
            x: crypto_lib::ecc::field::FieldElement::new(
                BigUint::from(fp.from_mont(g.x)),
                BigUint::from(curve.fp.p),
            ),
            y: crypto_lib::ecc::field::FieldElement::new(
                BigUint::from(fp.from_mont(g.y)),
                BigUint::from(curve.fp.p),
            ),
        },
        &crypto_lib::ecc::point::Point::Affine {
            x: crypto_lib::ecc::field::FieldElement::new(
                BigUint::from(q_canon.0),
                BigUint::from(curve.fp.p),
            ),
            y: crypto_lib::ecc::field::FieldElement::new(
                BigUint::from(q_canon.1),
                BigUint::from(curve.fp.p),
            ),
        },
        50_000_000,
    );
    let rho_big_ms = t3.elapsed().as_secs_f64() * 1e3;
    eprintln!(
        "rho(biguint) {} ms recovered={:?}",
        rho_big_ms,
        rho_big.as_ref().map(|v| v.to_string())
    );

    if !report.verified_dg_eq_q || !rho_fast_ok || !agree {
        std::process::exit(1);
    }
}
