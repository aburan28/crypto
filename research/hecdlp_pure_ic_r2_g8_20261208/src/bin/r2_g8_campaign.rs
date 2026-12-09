//! Pure-Rust Round-2 Genus-8 Pure-IC Campaign Runner & Deterministic JSON Receipt Emitter.
//!
//! Executes all 6 tracks strictly IC-vs-IC on general ordinary non-special curves:
//! 1. Multi-rung hyperelliptic IC-vs-IC ladder (`p in {19, 23, 31, 43, 59, 71}`, 5 seeds/rung)
//! 2. R2-L1 Split Even-Model Padé deg-<=8 vs Odd-Model deg-9 smoothness microbenchmark
//! 3. R2-L2 Bernstein Subproduct / Remainder-Tree batch crossover (`M in {1..256}`)
//! 4. R2-L3 Phi_8 Brill-Noether Nodal Plane-Octic (`d(8)=8, delta=13, g=8`) Diem census + live J(D'_8) DLP
//! 5. R2-L4 Bounded-Degree `D_cap in {0, 2, 3, 4}` contraction ablation
//! 6. Mandatory controls: A/A paired-seed, negative controls, curve-exclusion guards, deterministic replay.

use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::Path;
use std::time::Instant;

use hecdlp_pure_ic_r2_g8_20261208::bernstein_tree::{
    bernstein_batch_split_odd, FactorBaseProductTree,
};
use hecdlp_pure_ic_r2_g8_20261208::bigint::{Prng, U256};
use hecdlp_pure_ic_r2_g8_20261208::curve::{
    validate_non_special_elliptic_j, validate_subgroup, Curve8, Div8, DEG_F, GENUS,
};
use hecdlp_pure_ic_r2_g8_20261208::gray_sieve::GrayCodeSieve;
use hecdlp_pure_ic_r2_g8_20261208::linalg::{
    normalize_int_row, peel_2core_and_contract, solve_right_nullvector_u256, IntRow,
};
use hecdlp_pure_ic_r2_g8_20261208::order::sample_ordinary_general_with_r;
use hecdlp_pure_ic_r2_g8_20261208::pade_even::EvenModel8;
use hecdlp_pure_ic_r2_g8_20261208::phi8_octic::{
    certify_octic_prime_subgroup, scan_diem_line_sections, solve_phi8_plane_octic_dlp,
    KhuriMakdisiOctic, PlaneOctic8,
};
use hecdlp_pure_ic_r2_g8_20261208::solvers::{
    solve_jacobian_logarithm, SolveReceipt, SolverMethod,
};
use hecdlp_pure_ic_r2_g8_20261208::splitting::{
    split_divisor, split_poly_with_v, FactorBase1, SplitDecomposition, SplitMode,
};

fn median_u64(vals: &[u64]) -> u64 {
    if vals.is_empty() {
        return 0;
    }
    let mut s = vals.to_vec();
    s.sort_unstable();
    s[s.len() / 2]
}

fn mean_f64(vals: &[u64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    (vals.iter().map(|&v| v as f64).sum::<f64>()) / (vals.len() as f64)
}

fn main() {
    let t_start = Instant::now();
    let mut out = String::with_capacity(256 * 1024);
    out.push_str("{\n");
    out.push_str("  \"schema\": \"hecdlp_pure_ic_r2_g8_20261208_v1\",\n");
    out.push_str("  \"genus\": 8,\n");
    out.push_str(
        "  \"cost_model\": \"FPM = fmul + fsqr + 10*finv (full cold-stage accounting)\",\n",
    );
    out.push_str("  \"rules_enforced\": [\"strictly_general_ordinary_non_special_curves\", \"cartier_manin_rank_8\", \"non_anomalous\", \"high_embedding_degree_gt_12\", \"fb_lt_half_sqrt_r\", \"pure_ic_only_zero_generic_walks\"],\n");

    let mut total_verified_recoveries = 0usize;

    // =========================================================================
    // TRACK 1: Multi-Rung General Ordinary Asymmetric Hyperelliptic IC-vs-IC Ladder
    // =========================================================================
    println!("=== Track 1: Multi-Rung General Ordinary Asymmetric Hyperelliptic Ladder ===");
    let rungs: &[(u64, u32, usize)] = &[
        (19, 20, 5),
        (23, 22, 5),
        (31, 24, 5),
        (43, 28, 5),
        (59, 32, 5),
        (71, 34, 5),
    ];

    // Cache sampled curves so Track 2, 3, 5, 6 reuse the exact same certified curves!
    let mut cached_curves = Vec::new();
    for &(p, min_bits, _) in rungs {
        let t_p = Instant::now();
        let (curve, ord) = sample_ordinary_general_with_r(p, 0x2026_1208 ^ p, min_bits);
        eprintln!(
            "  p={p}: #J={} ({}b), r={} ({}b), CM_rank={} ({} ms)",
            ord.order,
            ord.order.bits(),
            ord.prime_subgroup_r,
            ord.prime_subgroup_r.bits(),
            curve.cartier_manin_rank,
            t_p.elapsed().as_millis()
        );
        cached_curves.push((p, curve, ord));
    }

    out.push_str("  \"track1_hyperelliptic_ladder\": [\n");
    for (ri, &(p, _, n_seeds)) in rungs.iter().enumerate() {
        let (_, ref curve, ref ord) = cached_curves[ri];
        let fb = FactorBase1::build(curve);
        let fb_ratio = (fb.len() as f64) / ord.prime_subgroup_r.to_f64().sqrt();

        // Choose arms for this rung (all benchmarked strictly IC-vs-IC on identical (d1, d2) & seeds)
        let mut arms: Vec<(SolverMethod, bool)> = Vec::new(); // (method, pass_order)
        if p <= 23 {
            arms.push((SolverMethod::FrozenR1Quad2Lp, true));
        }
        if p <= 31 {
            arms.push((SolverMethod::FrozenR1OddPencilSieve, true));
        }
        arms.push((SolverMethod::FrozenR1CollisionTarget, true));
        if p <= 43 {
            arms.push((SolverMethod::R2L1SplitEvenPade, true));
            arms.push((SolverMethod::R2L2BernsteinTree { batch_size: 64 }, true));
        }
        arms.push((SolverMethod::R2L3GraySieveCollision, true));
        arms.push((SolverMethod::R2L4DcapContracted { d_cap: 2 }, true));
        arms.push((SolverMethod::R2L4DcapContracted { d_cap: 3 }, true));
        if p <= 43 {
            arms.push((SolverMethod::R2L4OrderFreeCrt { d_cap: 2 }, false));
        }

        // Pre-generate n_seeds independent coordinate-only (d1, d2) challenge pairs for this rung
        let mut challenges: Vec<(u64, Div8, Div8, U256)> = Vec::with_capacity(n_seeds);
        for s_idx in 0..n_seeds {
            let seed = 1000 * p + (s_idx as u64) * 13 + 7;
            let mut rng = Prng::new(seed ^ 0xC4A1_1E46);
            let d1 =
                curve.sample_subgroup_generator(ord.cofactor_h, ord.prime_subgroup_r, &mut rng);
            let d_secret = rng.next_nonzero_u256_below(ord.prime_subgroup_r);
            let d2 = curve.mul_u256(d1, d_secret);
            challenges.push((seed, d1, d2, d_secret));
        }

        if ri > 0 {
            out.push_str(",\n");
        }
        out.push_str("    {\n");
        out.push_str(&format!("      \"p\": {p},\n"));
        out.push_str(&format!(
            "      \"f_coeffs\": {:?},\n",
            curve.f_coeffs_vec()
        ));
        out.push_str(&format!(
            "      \"cartier_manin_rank\": {},\n",
            curve.cartier_manin_rank
        ));
        out.push_str(&format!("      \"order\": \"{}\",\n", ord.order));
        out.push_str(&format!("      \"order_bits\": {},\n", ord.order.bits()));
        out.push_str(&format!("      \"r\": \"{}\",\n", ord.prime_subgroup_r));
        out.push_str(&format!(
            "      \"r_bits\": {},\n",
            ord.prime_subgroup_r.bits()
        ));
        out.push_str(&format!("      \"fb_size\": {},\n", fb.len()));
        out.push_str(&format!("      \"fb_over_sqrt_r\": {:.6},\n", fb_ratio));
        out.push_str("      \"arms\": [\n");

        for (ai, &(method, pass_order)) in arms.iter().enumerate() {
            let mut receipts: Vec<SolveReceipt> = Vec::new();
            // On p == 43 OrderFree CRT, run 3 seeds to keep campaign crisp; all other arms run full n_seeds!
            let run_seeds = if (matches!(method, SolverMethod::R2L4OrderFreeCrt { .. }) && p >= 43)
                || (matches!(method, SolverMethod::FrozenR1Quad2Lp) && p == 23)
                || (matches!(
                    method,
                    SolverMethod::R2L1SplitEvenPade | SolverMethod::R2L2BernsteinTree { .. }
                ) && p == 43)
            {
                3.min(n_seeds)
            } else {
                n_seeds
            };

            for &(seed, d1, d2, d_secret) in challenges.iter().take(run_seeds) {
                let r_in = if pass_order {
                    Some(ord.prime_subgroup_r)
                } else {
                    None
                };
                let rec = solve_jacobian_logarithm(curve, d1, d2, r_in, method, seed)
                    .unwrap_or_else(|e| {
                        panic!(
                            "Track 1 failed at p={p}, arm={}, seed={seed}: {e}",
                            method.label()
                        )
                    });
                assert!(rec.verified_on_jac);
                assert_eq!(rec.d_hat, d_secret);
                if !pass_order {
                    assert_eq!(rec.recovered_order, Some(ord.prime_subgroup_r));
                }
                total_verified_recoveries += 1;
                receipts.push(rec);
            }

            let tot_fpms: Vec<u64> = receipts.iter().map(|r| r.total_ops.fpm()).collect();
            let rel_fpms: Vec<u64> = receipts.iter().map(|r| r.relation_ops.fpm()).collect();
            let la_fpms: Vec<u64> = receipts.iter().map(|r| r.la_ops.fpm()).collect();
            let desc_fpms: Vec<u64> = receipts.iter().map(|r| r.descent_ops.fpm()).collect();
            let setup_fpms: Vec<u64> = receipts.iter().map(|r| r.setup_ops.fpm()).collect();
            let gops: Vec<u64> = receipts.iter().map(|r| r.group_ops).collect();
            let rel_cnts: Vec<u64> = receipts
                .iter()
                .map(|r| r.relations_collected as u64)
                .collect();
            let act_2c: Vec<u64> = receipts
                .iter()
                .map(|r| r.contraction.active_cols_after_2core as u64)
                .collect();
            let act_dc: Vec<u64> = receipts
                .iter()
                .map(|r| r.contraction.active_cols_after_dcap as u64)
                .collect();
            let crt_p: Vec<u64> = receipts.iter().map(|r| r.crt_primes_used as u64).collect();

            let gray_fmul_per_fb = receipts
                .iter()
                .filter_map(|r| r.gray_stats)
                .map(|gs| {
                    if gs.fb_updates > 0 {
                        ((gs.setup_fmul + gs.step_fmul) as f64) / (gs.fb_updates as f64)
                    } else {
                        0.0
                    }
                })
                .next();

            eprintln!(
                "    p={p:>2} | {:<28} | {}/{} ok | med_total={:>10} FPM (rel={:>9}, la={:>8}, desc={:>8}) | 2c->dc={:.0}->{:.0}",
                method.label(),
                receipts.len(),
                run_seeds,
                median_u64(&tot_fpms),
                median_u64(&rel_fpms),
                median_u64(&la_fpms),
                median_u64(&desc_fpms),
                mean_f64(&act_2c),
                mean_f64(&act_dc)
            );

            if ai > 0 {
                out.push_str(",\n");
            }
            out.push_str("        {\n");
            out.push_str(&format!("          \"method\": \"{}\",\n", method.label()));
            out.push_str(&format!("          \"order_provided\": {},\n", pass_order));
            out.push_str(&format!("          \"seeds_run\": {},\n", receipts.len()));
            out.push_str(&format!(
                "          \"verified_recoveries\": {},\n",
                receipts.len()
            ));
            out.push_str(&format!(
                "          \"median_total_fpm\": {},\n",
                median_u64(&tot_fpms)
            ));
            out.push_str(&format!(
                "          \"mean_total_fpm\": {:.1},\n",
                mean_f64(&tot_fpms)
            ));
            out.push_str(&format!(
                "          \"median_setup_fpm\": {},\n",
                median_u64(&setup_fpms)
            ));
            out.push_str(&format!(
                "          \"median_relation_fpm\": {},\n",
                median_u64(&rel_fpms)
            ));
            out.push_str(&format!(
                "          \"median_la_fpm\": {},\n",
                median_u64(&la_fpms)
            ));
            out.push_str(&format!(
                "          \"median_descent_fpm\": {},\n",
                median_u64(&desc_fpms)
            ));
            out.push_str(&format!(
                "          \"median_group_ops\": {},\n",
                median_u64(&gops)
            ));
            out.push_str(&format!(
                "          \"median_relations\": {},\n",
                median_u64(&rel_cnts)
            ));
            out.push_str(&format!(
                "          \"mean_active_cols_2core\": {:.1},\n",
                mean_f64(&act_2c)
            ));
            out.push_str(&format!(
                "          \"mean_active_cols_dcap\": {:.1},\n",
                mean_f64(&act_dc)
            ));
            out.push_str(&format!(
                "          \"mean_crt_primes\": {:.1},\n",
                mean_f64(&crt_p)
            ));
            if let Some(gf) = gray_fmul_per_fb {
                out.push_str(&format!(
                    "          \"gray_amortized_fmul_per_fb_update\": {:.4},\n",
                    gf
                ));
            } else {
                out.push_str("          \"gray_amortized_fmul_per_fb_update\": null,\n");
            }
            out.push_str(&format!("          \"seed_total_fpms\": {:?}\n", tot_fpms));
            out.push_str("        }");
        }
        out.push_str("\n      ]\n    }");
    }
    out.push_str("\n  ],\n");

    // =========================================================================
    // TRACK 2: R2-L1 Split Even-Model Padé Deg-<=8 vs Odd-Model Deg-9 Microbench
    // =========================================================================
    println!("=== Track 2: R2-L1 Split Even-Model Padé Deg-<=8 vs Odd-Model Deg-9 Microbench ===");
    out.push_str("  \"track2_pade_deg8_vs_odd_deg9_microbench\": [\n");
    let micro_primes = [23u64, 31, 43, 59, 71, 101];
    for (mi, &p) in micro_primes.iter().enumerate() {
        let curve = if let Some((_, c, _)) = cached_curves.iter().find(|x| x.0 == p) {
            c.clone()
        } else {
            Curve8::sample_general_ordinary(p, 0x2026_1208 ^ p)
        };
        let fb = FactorBase1::build(&curve);
        let even = EvenModel8::build(&curve, &fb).unwrap();
        let mut rng = Prng::new(0x9ADE_0000 ^ p);

        // Generate 400 random degree-8 divisors; for each:
        // - Odd-model deg-9 residual: R_t(x) = (f_{17} - (v + t*u)^2)/u at 5 values of t -> 2,000 deg-9 trials
        // - Even-model Padé deg-<=8: 5 convergents k = 0..4 -> ~2,000 deg-<=8 trials
        let n_divs = 400usize;
        let divs: Vec<Div8> = (0..n_divs)
            .map(|_| curve.random_divisor_uncounted(&mut rng))
            .collect();

        // Measure odd deg-9
        curve.reset_ops();
        let mut odd_trials = 0u64;
        let mut odd_hits_q2 = 0u64;
        let mut odd_hits_b1 = 0u64;
        for d in &divs {
            if d.deg != 8 {
                continue;
            }
            let (u, v) = curve.unpack(d);
            let diff = curve.k.poly_sub(&curve.f, &curve.k.poly_sqr(&v));
            let (r0, _) = curve.k.poly_div_rem(&diff, &u);
            for t in 1u64..=5 {
                let two_t = curve.k.add(t, t);
                let t2 = curve.k.sqr(t);
                let rt = curve.k.poly_sub(
                    &curve.k.poly_sub(&r0, &curve.k.poly_scale(&v, two_t)),
                    &curve.k.poly_scale(&u, t2),
                );
                let vt = curve.k.poly_add(&v, &curve.k.poly_scale(&u, t));
                odd_trials += 1;
                if let Some(dec) =
                    split_poly_with_v(&curve.k, &fb, &rt, &vt, SplitMode::Quad2Lp, &mut rng)
                {
                    odd_hits_q2 += 1;
                    if dec.quad_terms.is_empty() {
                        odd_hits_b1 += 1;
                    }
                }
            }
        }
        let odd_fpm = curve.ops().fpm();

        // Measure split even-model Padé deg-<=8
        curve.reset_ops();
        let mut even_trials = 0u64;
        let mut even_hits_q2 = 0u64;
        let mut even_hits_b1 = 0u64;
        let mut max_pade_deg = 0usize;
        for d in &divs {
            if d.deg != 8 {
                continue;
            }
            let Some((ue, ve)) = even.pushforward_divisor(&curve, d) else {
                continue;
            };
            let convs = even.pade_convergents(&curve, &ue, &ve);
            for res in convs {
                max_pade_deg = max_pade_deg.max(res.resid_u.deg());
                even_trials += 1;
                if let Some(dec) =
                    even.split_even_residual(&curve, &res, SplitMode::Quad2Lp, &mut rng)
                {
                    even_hits_q2 += 1;
                    if dec.quad_terms.is_empty() {
                        even_hits_b1 += 1;
                    }
                }
            }
        }
        let even_fpm = curve.ops().fpm();

        let odd_yield = (odd_hits_q2 as f64) / (odd_trials.max(1) as f64);
        let even_yield = (even_hits_q2 as f64) / (even_trials.max(1) as f64);
        let yield_gain = if odd_yield > 0.0 {
            even_yield / odd_yield
        } else {
            0.0
        };
        let odd_fpm_per_rel = if odd_hits_q2 > 0 {
            (odd_fpm as f64) / (odd_hits_q2 as f64)
        } else {
            0.0
        };
        let even_fpm_per_rel = if even_hits_q2 > 0 {
            (even_fpm as f64) / (even_hits_q2 as f64)
        } else {
            0.0
        };
        let fpm_rel_speedup = if even_fpm_per_rel > 0.0 && odd_fpm_per_rel > 0.0 {
            odd_fpm_per_rel / even_fpm_per_rel
        } else {
            0.0
        };

        println!(
            "  p={p:>3} | odd_deg9: {odd_hits_q2}/{odd_trials} ({:.3}%, {:.0} FPM/rel) | pade_deg<={max_pade_deg}: {even_hits_q2}/{even_trials} ({:.3}%, {:.0} FPM/rel) | yield={:.2}x, FPM/rel={:.2}x",
            100.0 * odd_yield,
            odd_fpm_per_rel,
            100.0 * even_yield,
            even_fpm_per_rel,
            yield_gain,
            fpm_rel_speedup
        );

        if mi > 0 {
            out.push_str(",\n");
        }
        out.push_str("    {\n");
        out.push_str(&format!("      \"p\": {p},\n"));
        out.push_str(&format!(
            "      \"max_pade_residual_deg\": {max_pade_deg},\n"
        ));
        out.push_str(&format!("      \"odd_deg9_trials\": {odd_trials},\n"));
        out.push_str(&format!(
            "      \"odd_deg9_quad2lp_hits\": {odd_hits_q2},\n"
        ));
        out.push_str(&format!("      \"odd_deg9_b1_hits\": {odd_hits_b1},\n"));
        out.push_str(&format!("      \"odd_deg9_fpm\": {odd_fpm},\n"));
        out.push_str(&format!(
            "      \"odd_deg9_fpm_per_rel\": {:.1},\n",
            odd_fpm_per_rel
        ));
        out.push_str(&format!("      \"pade_deg8_trials\": {even_trials},\n"));
        out.push_str(&format!(
            "      \"pade_deg8_quad2lp_hits\": {even_hits_q2},\n"
        ));
        out.push_str(&format!("      \"pade_deg8_b1_hits\": {even_hits_b1},\n"));
        out.push_str(&format!("      \"pade_deg8_fpm\": {even_fpm},\n"));
        out.push_str(&format!(
            "      \"pade_deg8_fpm_per_rel\": {:.1},\n",
            even_fpm_per_rel
        ));
        out.push_str(&format!(
            "      \"quad2lp_yield_ratio_pade_over_odd\": {:.3},\n",
            yield_gain
        ));
        out.push_str(&format!(
            "      \"fpm_per_rel_speedup_pade_over_odd\": {:.3}\n",
            fpm_rel_speedup
        ));
        out.push_str("    }");
    }
    out.push_str("\n  ],\n");

    // =========================================================================
    // TRACK 3: R2-L2 Bernstein Subproduct / Remainder-Tree Batch Crossover Sweep
    // =========================================================================
    println!("=== Track 3: R2-L2 Bernstein Remainder-Tree Batch Crossover Sweep ===");
    out.push_str("  \"track3_bernstein_batch_crossover\": [\n");
    let bern_primes = [23u64, 31, 43, 59, 71, 101];
    let batch_sizes = [1usize, 4, 8, 16, 32, 64, 128, 256];
    for (bi, &p) in bern_primes.iter().enumerate() {
        let curve = if let Some((_, c, _)) = cached_curves.iter().find(|x| x.0 == p) {
            c.clone()
        } else {
            Curve8::sample_general_ordinary(p, 0x2026_1208 ^ p)
        };
        let fb = FactorBase1::build(&curve);
        let mut rng = Prng::new(0xB347_0000 ^ p);
        let n_cands = 256usize;
        let divs: Vec<Div8> = (0..n_cands)
            .map(|_| curve.random_divisor_uncounted(&mut rng))
            .collect();
        let cands: Vec<_> = divs.iter().map(|d| curve.unpack(d)).collect();

        // Reference: per-divisor Frozen-R1-Quad2LP
        curve.reset_ops();
        let mut ref_hits = 0usize;
        for d in &divs {
            if split_divisor(&curve, &fb, d, SplitMode::Quad2Lp, &mut rng).is_some() {
                ref_hits += 1;
            }
        }
        let ref_fpm = curve.ops().fpm();
        let ref_fpm_per_cand = (ref_fpm as f64) / (n_cands as f64);

        // Cold P_B setup
        curve.reset_ops();
        let tree = FactorBaseProductTree::build_odd_full(&curve, &fb);
        let setup_fpm = tree.setup_ops.fpm();

        if bi > 0 {
            out.push_str(",\n");
        }
        out.push_str("    {\n");
        out.push_str(&format!("      \"p\": {p},\n"));
        out.push_str(&format!("      \"fb_size\": {},\n", fb.len()));
        out.push_str(&format!("      \"p_fb_deg\": {},\n", tree.p_fb.deg()));
        out.push_str(&format!("      \"cold_tree_setup_fpm\": {setup_fpm},\n"));
        out.push_str(&format!("      \"candidates\": {n_cands},\n"));
        out.push_str(&format!("      \"ref_quad2lp_hits\": {ref_hits},\n"));
        out.push_str(&format!(
            "      \"ref_quad2lp_fpm_per_cand\": {:.1},\n",
            ref_fpm_per_cand
        ));
        out.push_str("      \"batch_sweep\": [\n");

        let mut best_m = 1usize;
        let mut best_fpm_cand = f64::MAX;
        let mut crossover_m: Option<usize> = None;

        for (mi, &m_batch) in batch_sizes.iter().enumerate() {
            curve.reset_ops();
            let mut hits = 0usize;
            for chunk in cands.chunks(m_batch) {
                let res = bernstein_batch_split_odd(&curve, &fb, &tree, chunk, true, &mut rng);
                hits += res.iter().filter(|(_, d)| d.is_some()).count();
            }
            assert_eq!(
                hits, ref_hits,
                "Bernstein must match per-divisor hits exactly"
            );
            let batch_fpm = curve.ops().fpm();
            let fpm_per_cand = (batch_fpm as f64) / (n_cands as f64);
            let cold_incl_fpm_per_cand = ((batch_fpm + setup_fpm) as f64) / (n_cands as f64);
            if fpm_per_cand < best_fpm_cand {
                best_fpm_cand = fpm_per_cand;
                best_m = m_batch;
            }
            if crossover_m.is_none() && fpm_per_cand < ref_fpm_per_cand {
                crossover_m = Some(m_batch);
            }
            if mi > 0 {
                out.push_str(",\n");
            }
            out.push_str(&format!(
                "        {{\"batch_m\": {m_batch}, \"fpm_per_cand\": {:.1}, \"cold_incl_fpm_per_cand\": {:.1}, \"speedup_vs_quad2lp\": {:.3}}}",
                fpm_per_cand,
                cold_incl_fpm_per_cand,
                ref_fpm_per_cand / fpm_per_cand
            ));
        }
        println!(
            "  p={p:>3} (|FB|={:>2}, setup={:>5} FPM) | ref={:.1} FPM/cand | best_M={:>3} ({:.1} FPM/cand, {:.2}x) | crossover_M={:?}",
            fb.len(),
            setup_fpm,
            ref_fpm_per_cand,
            best_m,
            best_fpm_cand,
            ref_fpm_per_cand / best_fpm_cand,
            crossover_m
        );
        out.push_str("\n      ],\n");
        out.push_str(&format!("      \"best_batch_m\": {best_m},\n"));
        out.push_str(&format!(
            "      \"best_speedup_vs_ref_quad2lp\": {:.3},\n",
            ref_fpm_per_cand / best_fpm_cand
        ));
        if let Some(cm) = crossover_m {
            out.push_str(&format!("      \"crossover_m\": {cm}\n"));
        } else {
            out.push_str("      \"crossover_m\": null\n");
        }
        out.push_str("    }");
    }
    out.push_str("\n  ],\n");

    // =========================================================================
    // TRACK 4: R2-L3 Phi_8 Brill-Noether Nodal Plane-Octic Suite (d(8)=8, g=8)
    // =========================================================================
    println!("=== Track 4: R2-L3 Phi_8 Brill-Noether Nodal Plane-Octic Suite ===");
    out.push_str("  \"track4_phi8_plane_octic\": {\n");
    out.push_str("    \"diem_line_threshold_census\": [\n");
    let diem_primes = [101u64, 127, 251, 509, 1009];
    let mut cached_octics = Vec::new();
    for (di, &p) in diem_primes.iter().enumerate() {
        let min_pts = if p <= 127 {
            96
        } else {
            (p as usize) * 80 / 100
        };
        let (octic, cert) = PlaneOctic8::sample_certified(p, 0xF108_0000 ^ p, min_pts)
            .unwrap_or_else(|e| panic!("Phi_8 octic sampling failed at p={p}: {e}"));
        let scan = scan_diem_line_sections(&octic);
        println!(
            "  Diem census p={p:>4}: g={} (13 nodes, 0 extra sing), smooth_pts={}, pairs={}, split_deg8_lines={} (expected p^2/40320={:.2}), fpm={}",
            cert.geometric_genus,
            scan.smooth_pts,
            scan.point_pairs_scanned,
            scan.split_lines_deg8_found,
            scan.expected_p2_over_40320,
            scan.ops.fpm()
        );
        if di > 0 {
            out.push_str(",\n");
        }
        out.push_str("      {\n");
        out.push_str(&format!("        \"p\": {p},\n"));
        out.push_str(&format!("        \"degree\": {},\n", cert.degree));
        out.push_str(&format!(
            "        \"arithmetic_genus\": {},\n",
            cert.arithmetic_genus
        ));
        out.push_str(&format!(
            "        \"certified_ordinary_nodes\": {},\n",
            cert.certified_ordinary_nodes
        ));
        out.push_str(&format!(
            "        \"geometric_genus\": {},\n",
            cert.geometric_genus
        ));
        out.push_str(&format!(
            "        \"infinity_squarefree\": {},\n",
            cert.infinity_squarefree
        ));
        out.push_str(&format!(
            "        \"extra_singularities_over_fbar\": {},\n",
            cert.extra_singularities_over_fbar
        ));
        out.push_str(&format!(
            "        \"smooth_fp_points\": {},\n",
            scan.smooth_pts
        ));
        out.push_str(&format!(
            "        \"point_pairs_scanned\": {},\n",
            scan.point_pairs_scanned
        ));
        out.push_str(&format!(
            "        \"split_lines_deg8_found\": {},\n",
            scan.split_lines_deg8_found
        ));
        out.push_str(&format!(
            "        \"expected_p2_over_40320\": {:.3},\n",
            scan.expected_p2_over_40320
        ));
        out.push_str(&format!("        \"scan_fpm\": {}\n", scan.ops.fpm()));
        out.push_str("      }");
        if p <= 127 {
            cached_octics.push((p, octic, cert));
        }
    }
    out.push_str("\n    ],\n");

    // Live coordinate-only DLP solves on J(D'_8)(F_p) via Khuri-Makdisi + Canonical Quintic 2LP
    out.push_str("    \"live_j_d8_dlp_solves\": [\n");
    let mut phi8_solve_idx = 0usize;
    for &(p, ref octic, _) in &cached_octics {
        let km = KhuriMakdisiOctic::build(octic).expect("build Khuri-Makdisi");
        let (d1, r_prime, ord_raw) = certify_octic_prime_subgroup(octic, &km, 0xC347_0000 ^ p)
            .unwrap_or_else(|e| panic!("Phi_8 subgroup cert failed at p={p}: {e}"));
        let k = &octic.k;
        for s_idx in 0..3u64 {
            let seed = 0x5017_0000 ^ (p << 8) ^ s_idx;
            let mut rng = Prng::new(seed ^ 0xD8_5EC4);
            let secret = rng.next_nonzero_u256_below(r_prime);
            let d2 = km.mul_u256(k, &d1, secret);
            // Run Order-Free (r_opt = None) on seed 0 at p = 101, and known-order on all others!
            let pass_order = !(p == 101 && s_idx == 0);
            let r_in = if pass_order { Some(r_prime) } else { None };
            let rec = solve_phi8_plane_octic_dlp(octic, &km, &d1, &d2, r_in, 2, seed)
                .unwrap_or_else(|e| panic!("Phi_8 live DLP failed at p={p}, seed={seed}: {e}"));
            assert!(rec.verified_on_jac_d8);
            assert_eq!(rec.d_hat, secret);
            total_verified_recoveries += 1;
            println!(
                "  J(D'_8) p={p} seed={s_idx} (order_given={pass_order}): r={} ({}b), total={} FPM (rel={}, la={}, desc={}), 2c->dc={}->{}",
                r_prime,
                r_prime.bits(),
                rec.total_fpm,
                rec.relation_fpm,
                rec.la_fpm,
                rec.descent_fpm,
                rec.contraction_stats.active_cols_after_2core,
                rec.contraction_stats.active_cols_after_dcap
            );
            if phi8_solve_idx > 0 {
                out.push_str(",\n");
            }
            out.push_str("      {\n");
            out.push_str(&format!("        \"p\": {p},\n"));
            out.push_str(&format!("        \"seed\": {seed},\n"));
            out.push_str(&format!("        \"order_provided\": {pass_order},\n"));
            out.push_str(&format!("        \"ord_raw\": \"{ord_raw}\",\n"));
            out.push_str(&format!("        \"r\": \"{r_prime}\",\n"));
            out.push_str(&format!("        \"r_bits\": {},\n", r_prime.bits()));
            out.push_str(&format!("        \"smooth_pts\": {},\n", rec.smooth_pts));
            out.push_str(&format!("        \"fb_size\": {},\n", rec.fb_size));
            out.push_str(&format!(
                "        \"canonical_rels\": {},\n",
                rec.canonical_rels_collected
            ));
            out.push_str(&format!(
                "        \"canonical_pencils_swept\": {},\n",
                rec.canonical_pencils_swept
            ));
            out.push_str(&format!(
                "        \"active_cols_2core\": {},\n",
                rec.contraction_stats.active_cols_after_2core
            ));
            out.push_str(&format!(
                "        \"active_cols_dcap\": {},\n",
                rec.contraction_stats.active_cols_after_dcap
            ));
            out.push_str(&format!("        \"total_fpm\": {},\n", rec.total_fpm));
            out.push_str(&format!(
                "        \"relation_fpm\": {},\n",
                rec.relation_fpm
            ));
            out.push_str(&format!("        \"la_fpm\": {},\n", rec.la_fpm));
            out.push_str(&format!("        \"descent_fpm\": {},\n", rec.descent_fpm));
            out.push_str(&format!(
                "        \"verified_on_jac_d8\": {}\n",
                rec.verified_on_jac_d8
            ));
            out.push_str("      }");
            phi8_solve_idx += 1;
        }
    }
    out.push_str("\n    ]\n  },\n");

    // =========================================================================
    // TRACK 5: R2-L4 Bounded-Degree D_cap in {0, 2, 3, 4} Contraction Ablation
    // =========================================================================
    println!("=== Track 5: R2-L4 Bounded-Degree D_cap in {{0, 2, 3, 4}} Contraction Ablation ===");
    out.push_str("  \"track5_dcap_contraction_ablation\": [\n");
    let ablation_primes = [23u64, 31, 43, 59, 71];
    for (ai, &p) in ablation_primes.iter().enumerate() {
        let (_, ref curve, ref ord) = *cached_curves.iter().find(|x| x.0 == p).unwrap();
        let fb = FactorBase1::build(curve);
        let fb_size = fb.len();
        let r = ord.prime_subgroup_r;
        let mut gray = GrayCodeSieve::new(p, fb_size);
        let mut rng = Prng::new(0xDCA9_0000 ^ p);
        let nb_len = fb_size.saturating_sub(GENUS);
        let min_hits: u16 = if nb_len >= 20 {
            4
        } else if nb_len >= 10 {
            3
        } else if nb_len >= 5 {
            2
        } else {
            1
        };

        // Collect one frozen relation set per prime until 2-core has surplus >= 8
        let even = EvenModel8::build(curve, &fb).expect("even model for Track 5");
        let affine_fb: Vec<usize> = (0..fb_size).filter(|&i| i != even.p0_fb_idx).collect();
        let mut lp_map: HashMap<_, usize> = HashMap::new();
        let mut next_lp = fb_size;
        let mut seen_rows: HashSet<IntRow> = HashSet::new();
        let mut seen_tuples: HashSet<[usize; GENUS]> = HashSet::new();
        let mut raw_rows: Vec<IntRow> = Vec::new();
        let mut batch: Vec<SplitDecomposition> = Vec::new();
        let mut stagnant = 0usize;
        let mut saturated = false;
        for _ in 0..40_000 {
            let mut idxs = [0usize; GENUS];
            let mut picked_new = false;
            if !saturated {
                for _ in 0..32 {
                    let mut c = 0;
                    while c < GENUS {
                        let cand = (rng.next_u64() as usize) % fb_size;
                        if !idxs[..c].contains(&cand) {
                            idxs[c] = cand;
                            c += 1;
                        }
                    }
                    idxs.sort_unstable();
                    if seen_tuples.insert(idxs) {
                        picked_new = true;
                        break;
                    }
                }
                if !picked_new {
                    saturated = true;
                }
            }
            batch.clear();
            if picked_new {
                gray.sweep_odd_tuple(curve, &fb, &idxs, min_hits, 28, &mut rng, &mut batch);
            } else {
                let mut e_idxs = [0usize; GENUS];
                let mut e_signs = [1i8; GENUS];
                let mut c = 0;
                while c < GENUS {
                    let cand = affine_fb[(rng.next_u64() as usize) % affine_fb.len()];
                    if !e_idxs[..c].contains(&cand) {
                        e_idxs[c] = cand;
                        e_signs[c] = if (rng.next_u64() & 1) == 0 { 1 } else { -1 };
                        c += 1;
                    }
                }
                if let Some((u_e, v_e, lhs)) = even.build_fb_tuple_divisor(curve, &e_idxs, &e_signs)
                {
                    let p_mode = if fb_size <= 14 {
                        SplitMode::FullB2
                    } else {
                        SplitMode::Quad2Lp
                    };
                    for res in even.pade_convergents(curve, &u_e, &v_e) {
                        if let Some(mut dec) =
                            even.split_even_residual(curve, &res, p_mode, &mut rng)
                        {
                            dec.add_scaled(&lhs, 1);
                            dec.canonicalize();
                            batch.push(dec);
                        }
                    }
                }
            }
            let before = raw_rows.len();
            for dec in batch.drain(..) {
                let mut row = IntRow::new();
                for (i, coeff) in dec.deg1_terms {
                    row.push((i, i64::from(coeff)));
                }
                for (qp, coeff) in dec.quad_terms {
                    let col = *lp_map.entry(qp).or_insert_with(|| {
                        let id = next_lp;
                        next_lp += 1;
                        id
                    });
                    row.push((col, i64::from(coeff)));
                }
                let norm = normalize_int_row(&row);
                if !norm.is_empty() && seen_rows.insert(norm.clone()) {
                    raw_rows.push(norm);
                }
            }
            if picked_new {
                if raw_rows.len() == before {
                    stagnant += 1;
                    if fb_size <= 16 && stagnant >= 28 && raw_rows.len() >= 80 {
                        saturated = true;
                    }
                } else {
                    stagnant = 0;
                }
            }
            if raw_rows.len() >= fb_size + 24 && raw_rows.len() > before {
                let chk =
                    peel_2core_and_contract(&raw_rows, fb_size, next_lp, 0, 36, Some(r), &curve.k);
                if chk.rows_mod.len() >= chk.active_cols.len() + 8 {
                    break;
                }
            }
        }

        if ai > 0 {
            out.push_str(",\n");
        }
        out.push_str("    {\n");
        out.push_str(&format!("      \"p\": {p},\n"));
        out.push_str(&format!("      \"fb_size\": {fb_size},\n"));
        out.push_str(&format!(
            "      \"frozen_unique_rows\": {},\n",
            raw_rows.len()
        ));
        out.push_str(&format!("      \"total_cols_with_lp\": {next_lp},\n"));
        out.push_str("      \"dcap_sweep\": [\n");

        let mut base_la_fpm = 0u64;
        for (di, &d_cap) in [0usize, 2, 3, 4].iter().enumerate() {
            curve.reset_ops();
            let sys =
                peel_2core_and_contract(&raw_rows, fb_size, next_lp, d_cap, 36, Some(r), &curve.k);
            let contract_fpm = curve.ops().fpm();
            let x = solve_right_nullvector_u256(
                &sys.rows_mod,
                sys.active_cols.len(),
                r,
                0xDCA9 ^ p ^ (d_cap as u64),
                &curve.k,
            )
            .expect("ablation Wiedemann solves");
            assert!(!x.is_empty());
            let total_la_fpm = curve.ops().fpm();
            let wied_fpm = total_la_fpm.saturating_sub(contract_fpm);
            if d_cap == 0 {
                base_la_fpm = total_la_fpm;
            }
            let speedup = (base_la_fpm as f64) / (total_la_fpm.max(1) as f64);
            println!(
                "  p={p:>2} D_cap={d_cap} | cols: {} -> {} (ratio {:.2}x |FB|) | nnz: {} -> {} | pivots={} | LA={:>8} FPM ({:.2}x vs 2-core)",
                sys.stats.active_cols_after_2core,
                sys.stats.active_cols_after_dcap,
                (sys.stats.active_cols_after_dcap as f64) / (fb_size as f64),
                sys.stats.nnz_after_2core,
                sys.stats.nnz_after_dcap,
                sys.stats.pivots_contracted,
                total_la_fpm,
                speedup
            );
            if di > 0 {
                out.push_str(",\n");
            }
            out.push_str(&format!(
                "        {{\"d_cap\": {d_cap}, \"active_cols_2core\": {}, \"active_cols_dcap\": {}, \"active_over_fb\": {:.3}, \"nnz_2core\": {}, \"nnz_dcap\": {}, \"pivots_contracted\": {}, \"contract_fpm\": {contract_fpm}, \"wiedemann_fpm\": {wied_fpm}, \"total_la_fpm\": {total_la_fpm}, \"la_speedup_vs_2core\": {:.3}}}",
                sys.stats.active_cols_after_2core,
                sys.stats.active_cols_after_dcap,
                (sys.stats.active_cols_after_dcap as f64) / (fb_size as f64),
                sys.stats.nnz_after_2core,
                sys.stats.nnz_after_dcap,
                sys.stats.pivots_contracted,
                speedup
            ));
        }
        out.push_str("\n      ]\n    }");
    }
    out.push_str("\n  ],\n");

    // =========================================================================
    // TRACK 6: Mandatory Controls (A/A, Negative, Curve Exclusion, Replay)
    // =========================================================================
    println!("=== Track 6: Mandatory Controls ===");
    let (_, ref curve43, ref ord43) = *cached_curves.iter().find(|x| x.0 == 43).unwrap();
    let mut aa_a = Vec::new();
    let mut aa_b = Vec::new();
    for i in 0..5u64 {
        let mut rng = Prng::new(0xAA00_0043 + i * 31);
        let d1 =
            curve43.sample_subgroup_generator(ord43.cofactor_h, ord43.prime_subgroup_r, &mut rng);
        let d_sec = rng.next_nonzero_u256_below(ord43.prime_subgroup_r);
        let d2 = curve43.mul_u256(d1, d_sec);
        let ra = solve_jacobian_logarithm(
            curve43,
            d1,
            d2,
            Some(ord43.prime_subgroup_r),
            SolverMethod::R2L4DcapContracted { d_cap: 3 },
            0xAA_1000 + i,
        )
        .unwrap();
        let rb = solve_jacobian_logarithm(
            curve43,
            d1,
            d2,
            Some(ord43.prime_subgroup_r),
            SolverMethod::R2L4DcapContracted { d_cap: 3 },
            0xAA_2000 + i,
        )
        .unwrap();
        assert_eq!(ra.d_hat, d_sec);
        assert_eq!(rb.d_hat, d_sec);
        total_verified_recoveries += 2;
        aa_a.push(ra.total_ops.fpm());
        aa_b.push(rb.total_ops.fpm());
    }
    let aa_ratio = mean_f64(&aa_a) / mean_f64(&aa_b);

    // Negative controls (12 solver rejections + 7 curve/subgroup exclusion rejections)
    let (_, ref curve19, ref ord19) = cached_curves[0];
    let mut neg_rejected = 0usize;
    let mut neg_total = 0usize;
    let mut rng_neg = Prng::new(0x4E6A_710E);
    for i in 0..4u64 {
        let d1 = curve19.sample_subgroup_generator(
            ord19.cofactor_h,
            ord19.prime_subgroup_r,
            &mut rng_neg,
        );
        let d_sec = rng_neg.next_nonzero_u256_below(ord19.prime_subgroup_r);
        let d2 = curve19.mul_u256(d1, d_sec);

        // 1. Mutated v
        let mut bad_v = d2;
        bad_v.v[0] = (u64::from(bad_v.v[0]) + 1) as u32 % (curve19.p() as u32);
        neg_total += 1;
        if solve_jacobian_logarithm(
            curve19,
            d1,
            bad_v,
            Some(ord19.prime_subgroup_r),
            SolverMethod::R2L4DcapContracted { d_cap: 2 },
            i,
        )
        .is_err()
        {
            neg_rejected += 1;
        }
        // 2. Identity generator
        neg_total += 1;
        if solve_jacobian_logarithm(
            curve19,
            Div8::IDENTITY,
            d2,
            Some(ord19.prime_subgroup_r),
            SolverMethod::R2L4DcapContracted { d_cap: 2 },
            i,
        )
        .is_err()
        {
            neg_rejected += 1;
        }
        // 3. Out-of-subgroup divisor
        let mut out_sub = curve19.random_divisor_uncounted(&mut rng_neg);
        while curve19
            .mul_u256(out_sub, ord19.prime_subgroup_r)
            .is_identity()
        {
            out_sub = curve19.random_divisor_uncounted(&mut rng_neg);
        }
        neg_total += 1;
        if solve_jacobian_logarithm(
            curve19,
            d1,
            out_sub,
            Some(ord19.prime_subgroup_r),
            SolverMethod::R2L4DcapContracted { d_cap: 2 },
            i,
        )
        .is_err()
        {
            neg_rejected += 1;
        }
    }

    // Curve-exclusion guard checks
    let mut excl_rejected = 0usize;
    let excl_total = 7usize;
    if validate_non_special_elliptic_j(103, 0, 7).is_err() {
        excl_rejected += 1;
    }
    if validate_non_special_elliptic_j(103, 5, 0).is_err() {
        excl_rejected += 1;
    }
    let mut c_x17a = [0u64; DEG_F + 1];
    c_x17a[0] = 5;
    c_x17a[17] = 1;
    if Curve8::new_general_ordinary(103, &c_x17a).is_err() {
        excl_rejected += 1;
    }
    let mut c_x17ax = [0u64; DEG_F + 1];
    c_x17ax[1] = 3;
    c_x17ax[17] = 1;
    if Curve8::new_general_ordinary(103, &c_x17ax).is_err() {
        excl_rejected += 1;
    }
    if validate_subgroup(23, U256::from_u64(23 * 101), U256::from_u64(23), None).is_err() {
        excl_rejected += 1;
    }
    if validate_subgroup(23, U256::from_u64(11 * 1009), U256::from_u64(11), None).is_err() {
        excl_rejected += 1;
    }
    if validate_subgroup(23, U256::from_u64(1009 * 3), U256::from_u64(1009), Some(20)).is_err() {
        excl_rejected += 1;
    }

    // Deterministic replay control (4 arms on p = 23)
    let (_, ref curve23, ref ord23) = cached_curves[1];
    let mut rng_rep = Prng::new(0x4E91_A723);
    let d1_rep =
        curve23.sample_subgroup_generator(ord23.cofactor_h, ord23.prime_subgroup_r, &mut rng_rep);
    let sec_rep = rng_rep.next_nonzero_u256_below(ord23.prime_subgroup_r);
    let d2_rep = curve23.mul_u256(d1_rep, sec_rep);
    let replay_arms = [
        (
            SolverMethod::R2L1SplitEvenPade,
            Some(ord23.prime_subgroup_r),
        ),
        (
            SolverMethod::R2L2BernsteinTree { batch_size: 32 },
            Some(ord23.prime_subgroup_r),
        ),
        (
            SolverMethod::R2L4DcapContracted { d_cap: 3 },
            Some(ord23.prime_subgroup_r),
        ),
        (SolverMethod::R2L4OrderFreeCrt { d_cap: 2 }, None),
    ];
    let mut replay_exact = 0usize;
    for &(method, r_in) in &replay_arms {
        let a = solve_jacobian_logarithm(curve23, d1_rep, d2_rep, r_in, method, 7777).unwrap();
        let b = solve_jacobian_logarithm(curve23, d1_rep, d2_rep, r_in, method, 7777).unwrap();
        assert_eq!(a.d_hat, sec_rep);
        assert_eq!(a.d_hat, b.d_hat);
        assert_eq!(a.total_ops, b.total_ops);
        assert_eq!(a.relations_collected, b.relations_collected);
        total_verified_recoveries += 2;
        replay_exact += 1;
    }

    let elapsed_ms = t_start.elapsed().as_millis();
    println!(
        "  Controls: A/A ratio={:.4} | neg={neg_rejected}/{neg_total} | excl={excl_rejected}/{excl_total} | replay={replay_exact}/{} | total_verified_recoveries={total_verified_recoveries} in {elapsed_ms} ms",
        aa_ratio,
        replay_arms.len()
    );

    out.push_str("  \"track6_controls\": {\n");
    out.push_str("    \"aa_p\": 43,\n");
    out.push_str("    \"aa_pairs\": 5,\n");
    out.push_str(&format!("    \"aa_stream_a_fpms\": {:?},\n", aa_a));
    out.push_str(&format!("    \"aa_stream_b_fpms\": {:?},\n", aa_b));
    out.push_str(&format!("    \"aa_mean_ratio\": {:.4},\n", aa_ratio));
    out.push_str(&format!(
        "    \"negative_controls_rejected\": {neg_rejected},\n"
    ));
    out.push_str(&format!("    \"negative_controls_total\": {neg_total},\n"));
    out.push_str(&format!(
        "    \"curve_exclusion_guards_rejected\": {excl_rejected},\n"
    ));
    out.push_str(&format!(
        "    \"curve_exclusion_guards_total\": {excl_total},\n"
    ));
    out.push_str(&format!(
        "    \"deterministic_replay_exact\": {replay_exact},\n"
    ));
    out.push_str(&format!(
        "    \"deterministic_replay_total\": {}\n",
        replay_arms.len()
    ));
    out.push_str("  },\n");
    out.push_str(&format!(
        "  \"total_verified_recoveries\": {total_verified_recoveries}\n"
    ));
    out.push_str("}\n");

    let args: Vec<String> = std::env::args().collect();
    let out_arg = args
        .windows(2)
        .find(|w| w[0] == "--out")
        .map(|w| w[1].as_str())
        .unwrap_or("receipts/r2_genus8_campaign.json");
    let receipt_path = Path::new(out_arg);
    if let Some(parent) = receipt_path.parent() {
        fs::create_dir_all(parent).expect("create receipts dir");
    }
    fs::write(receipt_path, &out).expect("write r2_genus8_campaign.json");
    println!(
        "Wrote {} ({} bytes) in {} ms",
        receipt_path.display(),
        out.len(),
        elapsed_ms
    );
}
