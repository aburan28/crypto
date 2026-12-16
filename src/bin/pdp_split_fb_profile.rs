//! Macaulay rank profile of the prime-field membership systems through their
//! predicted degree of regularity, with a polytope-matched null, at larger
//! factor bases than `research/pdp_split_fp_dreg_20261209` section 3c reached
//! (that run profiled to degree 16 only, below the predicted `d_reg` of 20–29
//! at `|FB| = 12` and `16`).
//!
//! ```text
//! pdp_split_fb_profile --p 1009 --a 3 --b 5 --fb-sizes 12,16 \
//!   --plans 3;2,1;2,1,1 --instances 2 --nulls 2 --seed 20261212 \
//!   --extra 2 --degree-budget-secs 1800 --out rows.jsonl
//! ```
//!
//! `--homogenise` profiles the homogenised equations (one extra variable)
//! instead of the leading forms, so lower-degree terms count and a
//! zero-dimensional affine system gives a Hilbert function that stabilises
//! at its number of projective solutions with multiplicity; the profile then
//! reports the plateau value and the degree from which it holds.
//!
//! One JSON line per (factor-base size, instance, plan, arm): the system arm
//! and `--nulls` null arms with the same monomial support and random
//! coefficients.  Each row carries the per-degree Hilbert function, the
//! semi-regular prediction, the rank, the wall time of that degree, the
//! first fall degree, the extinction degree (measured `d_reg` of the leading
//! forms), the predicted `d_reg` from `dreg_forecast::semi_regular_degree_field`
//! and whether the profile was censored by the degree budget.
//!
//! The instrument is the repository's dense `ffd_fp` routine (`u64` Gaussian
//! elimination over `F_p`), unchanged; this driver only chooses the degree
//! range and records timing.  Development check on toy parameters.

use std::fs::OpenOptions;
use std::io::Write;
use std::time::Instant;

use crypto_lib::cryptanalysis::dreg_forecast::semi_regular_degree_field;
use crypto_lib::cryptanalysis::f4_fp::{normalise, Poly};
use crypto_lib::cryptanalysis::ffd_fp::{
    hilbert_at_degree, leading_form, monomials_of_degree, null_control, semiregular_prediction,
};
use crypto_lib::cryptanalysis::groebner_f4::Ordering;
use crypto_lib::cryptanalysis::pdp_split_fp::{
    build_split_system_with_membership, equation_degrees, macaulay_bound, Curve,
};

struct SplitMix64(u64);
impl SplitMix64 {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, p: u64) -> u64 {
        self.next() % p
    }
}

fn leading_forms(eqs: &[Poly], p: u64) -> Vec<Poly> {
    eqs.iter()
        .map(|f| normalise(&leading_form(f), p, Ordering::Grevlex))
        .filter(|f| !f.is_empty())
        .collect()
}

/// Homogenise every equation with a new last variable `h`, so the whole affine
/// polynomial (not only its top form) enters the Macaulay matrix.
fn homogenise(eqs: &[Poly], p: u64) -> Vec<Poly> {
    eqs.iter()
        .map(|f| {
            let top = f
                .iter()
                .map(|(e, _)| e.iter().sum::<u32>())
                .max()
                .unwrap_or(0);
            let terms: Vec<(Vec<u32>, u64)> = f
                .iter()
                .map(|(e, c)| {
                    let mut e2 = e.clone();
                    e2.push(top - e.iter().sum::<u32>());
                    (e2, *c)
                })
                .collect();
            normalise(&terms, p, Ordering::Grevlex)
        })
        .filter(|f| !f.is_empty())
        .collect()
}

/// Profile degree by degree until `max_degree`, until extinction, until the
/// Hilbert function has been constant for three degrees past the predicted
/// degree of regularity (a positive-dimensional leading ideal: `plateau`), or
/// until one degree exceeds the budget (censored at the last completed degree).
fn profile(
    eqs: &[Poly],
    n: usize,
    p: u64,
    max_degree: u32,
    budget_secs: f64,
    homogenised: bool,
) -> serde_json::Value {
    let (forms, n) = if homogenised {
        (homogenise(eqs, p), n + 1)
    } else {
        (leading_forms(eqs, p), n)
    };
    let degrees: Vec<u32> = forms
        .iter()
        .map(|f| {
            f.iter()
                .map(|(e, _)| e.iter().sum::<u32>())
                .max()
                .unwrap_or(0)
        })
        .collect();
    let predicted = semiregular_prediction(&degrees, n, max_degree);
    let mut rows = Vec::new();
    let mut first_fall: Option<u32> = None;
    let mut extinction: Option<u32> = None;
    let mut censored_at: Option<u32> = None;
    let mut plateau: Option<usize> = None;
    let mut plateau_from: Option<u32> = None;
    let pred_dreg = predicted.iter().position(|&c| c == 0).map(|d| d as u32);
    let mut hfs: Vec<usize> = Vec::new();
    let mut spent = 0.0f64;
    for d in 0..=max_degree {
        let t = Instant::now();
        let cols = monomials_of_degree(n, d).len();
        let hf = hilbert_at_degree(&forms, n, d, p);
        let secs = t.elapsed().as_secs_f64();
        spent += secs;
        let pred = predicted.get(d as usize).copied().unwrap_or(0);
        if hf < pred && first_fall.is_none() {
            first_fall = Some(d);
        }
        if d > 0 && hf == 0 && extinction.is_none() {
            extinction = Some(d);
        }
        rows.push(serde_json::json!({
            "degree": d, "monomials": cols, "rank": cols - hf,
            "hilbert": hf, "predicted": pred, "below_prediction": hf < pred,
            "wall_s": secs,
        }));
        eprintln!("    d={d:>2} cols={cols:>7} hf={hf:>7} pred={pred:>7} {secs:.2}s");
        hfs.push(hf);
        if extinction.is_some() {
            break;
        }
        let k = hfs.len();
        let constant_run = k >= 3 && hfs[k - 1] == hfs[k - 2] && hfs[k - 2] == hfs[k - 3] && hf > 0;
        let past_prediction = homogenised || pred_dreg.map(|q| d > q).unwrap_or(false);
        if constant_run && past_prediction {
            plateau = Some(hf);
            plateau_from = Some(d - 2);
            break;
        }
        if spent > budget_secs || secs * 4.0 > budget_secs {
            censored_at = Some(d);
            break;
        }
    }
    serde_json::json!({
        "leading_degrees": degrees,
        "rows": rows,
        "first_fall": first_fall,
        "extinction": extinction,
        // A constant run of three values is not a certified stabilisation
        // (the ideal (x, y^4) has Hilbert function 1,1,1,1,0,…), so a
        // plateau stop leaves the profile censored and the plateau provisional.
        "censored": extinction.is_none(),
        "predicted_zero_degree": pred_dreg,
        "censored_at": censored_at,
        "plateau": plateau,
        "plateau_from": plateau_from,
        "homogenised": homogenised,
        "n_vars_profiled": n,
        "wall_s_total": spent,
    })
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let flag = |k: &str| {
        args.iter()
            .position(|a| a == k)
            .and_then(|i| args.get(i + 1))
            .cloned()
    };
    let num = |k: &str, d: u64| flag(k).map(|v| v.parse::<u64>().expect(k)).unwrap_or(d);
    let p = num("--p", 1009);
    let curve = Curve {
        a: num("--a", 3),
        b: num("--b", 5),
        p,
    };
    let fb_sizes: Vec<usize> = flag("--fb-sizes")
        .unwrap_or_else(|| "12,16".into())
        .split(',')
        .map(|s| s.parse().expect("--fb-sizes"))
        .collect();
    let plans: Vec<Vec<usize>> = flag("--plans")
        .unwrap_or_else(|| "3;2,1".into())
        .split(';')
        .map(|pl| pl.split(',').map(|s| s.parse().expect("--plans")).collect())
        .collect();
    let instances = num("--instances", 1) as usize;
    let nulls = num("--nulls", 1) as usize;
    let seed = num("--seed", 20261212);
    let extra = num("--extra", 2) as u32;
    let cap = num("--max-degree", 64) as u32;
    let budget = num("--degree-budget-secs", 1800) as f64;
    let homogenised = args.iter().any(|a| a == "--homogenise");
    let out_path = flag("--out").expect("--out FILE");
    let mut out = OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(&out_path)
        .expect("--out must not exist");

    for &b in &fb_sizes {
        for inst in 0..instances {
            // Factor base: distinct rational abscissae from the seeded stream;
            // target: a rational abscissa outside the factor base.
            let mut rng = SplitMix64(seed ^ ((b as u64) << 8) ^ ((inst as u64) << 20));
            let mut fb: Vec<u64> = Vec::new();
            while fb.len() < b {
                let x = rng.below(p);
                if !curve.lifts(x).is_empty() && !fb.contains(&x) {
                    fb.push(x);
                }
            }
            let x_r = loop {
                let x = rng.below(p);
                if !curve.lifts(x).is_empty() && !fb.contains(&x) {
                    break x;
                }
            };
            for plan in &plans {
                let sys = build_split_system_with_membership(plan, curve.a, curve.b, p, x_r, &fb)
                    .expect("membership system builds");
                let eqs = sys.equations();
                let degs = equation_degrees(&sys);
                let bound = macaulay_bound(&degs);
                let pred = semi_regular_degree_field(sys.n_vars, &degs);
                let max_degree = pred.map(|d| d + extra).unwrap_or(bound).min(cap);
                let label: Vec<String> = plan.iter().map(|s| s.to_string()).collect();
                eprintln!(
                    "|FB|={b} inst={inst} plan=[{}] vars={} degrees={degs:?} bound={bound} pred_dreg={pred:?} max_degree={max_degree}",
                    label.join(",") , sys.n_vars
                );
                let mut arms = vec![("system".to_string(), eqs.clone())];
                for k in 0..nulls {
                    let null_seed = seed
                        ^ 0x9E37
                        ^ ((b as u64) << 8)
                        ^ ((inst as u64) << 20)
                        ^ ((k as u64 + 1) << 40);
                    arms.push((format!("null{k}"), null_control(&eqs, p, null_seed)));
                }
                for (arm, polys) in arms {
                    eprintln!("  arm {arm}");
                    let prof = profile(&polys, sys.n_vars, p, max_degree, budget, homogenised);
                    let row = serde_json::json!({
                        "p": p, "a": curve.a, "b": curve.b, "fb_size": b, "instance": inst,
                        "fb": fb, "x_r": x_r, "plan": plan, "n_vars": sys.n_vars,
                        "equation_degrees": degs, "macaulay_bound": bound,
                        "predicted_dreg": pred, "max_degree": max_degree,
                        "arm": arm, "profile": prof,
                    });
                    writeln!(out, "{row}").expect("write");
                    out.flush().ok();
                }
            }
        }
    }
}
