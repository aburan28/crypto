//! Pure-Rust Round-3 Genus-8 Pure-IC Campaign Runner & Deterministic JSON Receipt Emitter.
//!
//! Executes all 6 tracks strictly IC-vs-IC on general ordinary non-special curves:
//! 1. Multi-rung hyperelliptic IC-vs-IC ladder (`p in {23, 31, 43, 59, 71}`, 5 seeds/rung)
//!    comparing Frozen Round-2 Champions vs R3-L2 Fused Split-Even Gray Sieve & R3-L4 Block Wiedemann `b=4`.
//! 2. R3-L1 Multi-Prime NTT + Newton-Reciprocal Remainder Tree vs Frozen-R2 Remainder Tree & Frobenius
//!    across `p in {71, 151, 307, 607, 1009}` (`|FB| = 41..510+`) and `M in {16, 64, 256, 512}`.
//! 3. R3-L2 Direct Sieve-vs-Sieve Microbenchmark (`EvenGray deg<=8` vs `OddGray deg 9` vs `SplitEvenPade`).
//! 4. R3-L3 Phi_8 13-Nodal Plane-Octic Node-Anchored (`deg 8 -> deg 6`, `56x` jump!) Census (`p=73..1009`),
//!    Explicit Algebraic Correspondence Homomorphism Certificate, & Multi-Rung Khuri-Makdisi DLP (`p=73..151`).
//! 5. R3-L4 Block Wiedemann (`b=4`) vs Scalar Wiedemann SpMV Pass Ablation + Order-Free (`r=None`)
//!    Full-Kernel Multi-Target (`K in {1, 4, 16}`) Amortization.
//! 6. Mandatory Controls: A/A paired-seed, 12/12 negative controls, 7/7 curve/subgroup exclusion guards,
//!    4/4 bitwise deterministic replays.

use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::Path;
use std::time::Instant;

use hecdlp_pure_ic_r3_g8_20261209::bernstein_tree::{
    bernstein_batch_split_odd, FactorBaseProductTree,
};
use hecdlp_pure_ic_r3_g8_20261209::bigint::{Prng, U256};
use hecdlp_pure_ic_r3_g8_20261209::block_wiedemann::solve_right_nullvector_block_wiedemann;
use hecdlp_pure_ic_r3_g8_20261209::curve::{
    validate_non_special_elliptic_j, validate_subgroup, Curve8, Div8, DEG_F, GENUS,
};
use hecdlp_pure_ic_r3_g8_20261209::even_gray_sieve::EvenGrayCodeSieve;
use hecdlp_pure_ic_r3_g8_20261209::gray_sieve::GrayCodeSieve;
use hecdlp_pure_ic_r3_g8_20261209::linalg::{
    normalize_int_row, peel_2core_and_contract, solve_right_nullvector_u256,
    verify_right_nullvector, IntRow,
};
use hecdlp_pure_ic_r3_g8_20261209::ntt_tree::{
    ntt_batch_split_odd, schoolbook_batch_split_odd, NttFactorBaseProduct,
};
use hecdlp_pure_ic_r3_g8_20261209::order::sample_ordinary_general_with_r;
use hecdlp_pure_ic_r3_g8_20261209::pade_even::EvenModel8;
use hecdlp_pure_ic_r3_g8_20261209::phi8_node_pencil::{
    certify_phi8_algebraic_correspondence, run_phi8_node_vs_diem_census,
    solve_phi8_node_enhanced_dlp,
};
use hecdlp_pure_ic_r3_g8_20261209::phi8_octic::{
    certify_octic_prime_subgroup, KhuriMakdisiOctic, PlaneOctic8,
};
use hecdlp_pure_ic_r3_g8_20261209::solvers::{
    solve_order_free_multi_target, solve_r3_jacobian_logarithm, R3SolveReceipt, R3SolverMethod,
};
use hecdlp_pure_ic_r3_g8_20261209::splitting::{
    split_poly_with_v, FactorBase1, SplitDecomposition, SplitMode,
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

/// Sample a strictly general ordinary asymmetric `Curve8` (Cartier-Manin rank 8, `Aut = {+/-1}`)
/// for larger primes (`p >= 151`) where only polynomial splitting / NTT microbenchmarking is needed.
fn sample_general_ordinary_curve_only(p: u64, seed: u64) -> Curve8 {
    let mut rng = Prng::new(seed ^ (p.wrapping_mul(0x9E37_79B9_7F4A_7C15)));
    for _ in 0..500 {
        let mut coeffs = [0u64; DEG_F + 1];
        for c in coeffs.iter_mut().take(DEG_F) {
            *c = rng.next_u64() % p;
        }
        coeffs[DEG_F] = 1;
        if let Ok(curve) = Curve8::new_general_ordinary(p, &coeffs) {
            return curve;
        }
    }
    panic!("Failed to sample general ordinary Curve8 at p={p}");
}

fn main() {
    let t_start = Instant::now();
    let mut out = String::with_capacity(256 * 1024);
    out.push_str("{\n");
    out.push_str("  \"schema\": \"hecdlp_pure_ic_r3_g8_20261209_v1\",\n");
    out.push_str("  \"genus\": 8,\n");
    out.push_str("  \"cost_model\": \"FPM = fmul + fsqr + 10*finv (full cold-stage + honest NTT butterfly/CRT 1-for-1 fmul accounting)\",\n");
    out.push_str("  \"rules_enforced\": [\"strictly_general_ordinary_non_special_curves\", \"cartier_manin_rank_8\", \"non_anomalous\", \"high_embedding_degree_gt_12\", \"fb_lt_half_sqrt_r\", \"pure_ic_only_zero_generic_walks\"],\n");

    let mut total_verified_recoveries = 0usize;

    // =========================================================================
    // TRACK 1: Multi-Rung General Ordinary Asymmetric Hyperelliptic Ladder
    // =========================================================================
    eprintln!("=== Track 1: Multi-Rung General Ordinary Asymmetric Hyperelliptic Ladder ===");
    let rungs: &[(u64, u32, usize)] = &[
        (23, 22, 5),
        (31, 24, 5),
        (43, 28, 5),
        (59, 32, 5),
        (71, 34, 5),
    ];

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

        let mut arms: Vec<R3SolverMethod> = Vec::new();
        if p <= 43 {
            arms.push(R3SolverMethod::FrozenR2SplitEvenPade);
        }
        arms.push(R3SolverMethod::FrozenR2OddGraySieve);
        arms.push(R3SolverMethod::FrozenR2OddGrayDcap3);
        arms.push(R3SolverMethod::R3L2EvenGraySieve { d_cap: 0 });
        arms.push(R3SolverMethod::R3L2EvenGraySieve { d_cap: 3 });
        arms.push(R3SolverMethod::R3L4OddGrayBlockWied { d_cap: 3 });
        arms.push(R3SolverMethod::R3L4EvenGrayBlockWied { d_cap: 3 });

        let mut challenges: Vec<(u64, Div8, Div8, U256)> = Vec::with_capacity(n_seeds);
        for s_idx in 0..n_seeds {
            let seed = 3000 * p + (s_idx as u64) * 17 + 11;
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

        for (ai, &method) in arms.iter().enumerate() {
            let run_seeds = if matches!(method, R3SolverMethod::FrozenR2SplitEvenPade) && p >= 43 {
                3.min(n_seeds)
            } else {
                n_seeds
            };
            let mut receipts: Vec<R3SolveReceipt> = Vec::with_capacity(run_seeds);
            for &(seed, d1, d2, d_secret) in challenges.iter().take(run_seeds) {
                let rec =
                    solve_r3_jacobian_logarithm(curve, d1, d2, ord.prime_subgroup_r, method, seed)
                        .unwrap_or_else(|e| {
                            panic!(
                                "Track 1 failed at p={p}, arm={}, seed={seed}: {e}",
                                method.label()
                            )
                        });
                assert!(rec.verified_on_jac);
                assert_eq!(rec.d_hat, d_secret);
                total_verified_recoveries += 1;
                receipts.push(rec);
            }

            let tot_fpms: Vec<u64> = receipts.iter().map(|r| r.total_ops.fpm()).collect();
            let rel_fpms: Vec<u64> = receipts.iter().map(|r| r.relation_ops.fpm()).collect();
            let la_fpms: Vec<u64> = receipts.iter().map(|r| r.la_ops.fpm()).collect();
            let desc_fpms: Vec<u64> = receipts.iter().map(|r| r.descent_ops.fpm()).collect();
            let gops: Vec<u64> = receipts.iter().map(|r| r.group_ops).collect();
            let passes: Vec<u64> = receipts.iter().map(|r| r.sequential_spmv_passes).collect();
            let act_2c: Vec<u64> = receipts
                .iter()
                .map(|r| r.contraction.active_cols_after_2core as u64)
                .collect();
            let act_dc: Vec<u64> = receipts
                .iter()
                .map(|r| r.contraction.active_cols_after_dcap as u64)
                .collect();

            let fmul_per_fb = receipts.iter().find_map(|r| {
                if let Some(es) = r.even_gray_stats {
                    if es.fb_updates > 0 {
                        return Some(
                            ((es.setup_fmul + es.step_fmul) as f64) / (es.fb_updates as f64),
                        );
                    }
                }
                if let Some(os) = r.odd_gray_stats {
                    if os.fb_updates > 0 {
                        return Some(
                            ((os.setup_fmul + os.step_fmul) as f64) / (os.fb_updates as f64),
                        );
                    }
                }
                None
            });

            eprintln!(
                "    p={p:>2} | {:<28} | {}/{} ok | med_total={:>10} FPM (rel={:>9}, la={:>8}, desc={:>8}) | 2c->dc={:.0}->{:.0} | spmv={}",
                method.label(),
                receipts.len(),
                run_seeds,
                median_u64(&tot_fpms),
                median_u64(&rel_fpms),
                median_u64(&la_fpms),
                median_u64(&desc_fpms),
                mean_f64(&act_2c),
                mean_f64(&act_dc),
                median_u64(&passes)
            );

            if ai > 0 {
                out.push_str(",\n");
            }
            out.push_str("        {\n");
            out.push_str(&format!("          \"method\": \"{}\",\n", method.label()));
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
                "          \"median_sequential_spmv_passes\": {},\n",
                median_u64(&passes)
            ));
            out.push_str(&format!(
                "          \"mean_active_cols_2core\": {:.1},\n",
                mean_f64(&act_2c)
            ));
            out.push_str(&format!(
                "          \"mean_active_cols_dcap\": {:.1},\n",
                mean_f64(&act_dc)
            ));
            if let Some(fpf) = fmul_per_fb {
                out.push_str(&format!(
                    "          \"gray_amortized_fmul_per_fb_update\": {:.4},\n",
                    fpf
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
    // TRACK 2: R3-L1 Multi-Prime NTT + Newton-Reciprocal Remainder Tree Crossover
    // =========================================================================
    eprintln!("=== Track 2: R3-L1 Multi-Prime NTT Remainder Tree vs Frozen-R2 & Frobenius ===");
    out.push_str("  \"track2_ntt_remainder_tree_crossover\": [\n");
    let ntt_primes = [71u64, 151, 307, 607, 1009];
    let batch_ms = [16usize, 64, 256, 512];
    const TOTAL_CANDS: usize = 512;

    for (pi, &p) in ntt_primes.iter().enumerate() {
        let curve = if let Some((_, c, _)) = cached_curves.iter().find(|x| x.0 == p) {
            c.clone()
        } else {
            sample_general_ordinary_curve_only(p, 0x477_0000 ^ p)
        };
        let fb = FactorBase1::build(&curve);

        // Pre-generate 512 random reduced Mumford divisors on C_8(F_p)
        let mut rng_gen = Prng::new(0x477_CA4D ^ p);
        let mut cands = Vec::with_capacity(TOTAL_CANDS);
        for _ in 0..TOTAL_CANDS {
            let d = curve.random_divisor_uncounted(&mut rng_gen);
            cands.push(curve.unpack(&d));
        }

        // Reference 1: Frozen-R2 Frobenius Quad-2LP
        curve.reset_ops();
        let mut rng_frob = Prng::new(0xF40B ^ p);
        let mut frob_hits = 0usize;
        for (u, v) in &cands {
            if split_poly_with_v(&curve.k, &fb, u, v, SplitMode::Quad2Lp, &mut rng_frob).is_some() {
                frob_hits += 1;
            }
        }
        let frob_fpm_per_cand = (curve.ops().fpm() as f64) / (TOTAL_CANDS as f64);

        // Cold tree setups (both charged honestly!)
        curve.reset_ops();
        let tree_r2 = FactorBaseProductTree::build_odd_full(&curve, &fb);
        let r2_setup_fpm = tree_r2.setup_ops.fpm();

        curve.reset_ops();
        let tree_ntt = NttFactorBaseProduct::build_odd_full(&curve, &fb);
        let ntt_setup_fpm = tree_ntt.setup_ops.fpm();
        assert_eq!(tree_r2.p_fb, tree_ntt.p_fb);

        if pi > 0 {
            out.push_str(",\n");
        }
        out.push_str("    {\n");
        out.push_str(&format!("      \"p\": {p},\n"));
        out.push_str(&format!("      \"fb_size\": {},\n", fb.len()));
        out.push_str(&format!("      \"p_fb_deg\": {},\n", tree_ntt.p_fb.deg()));
        out.push_str(&format!("      \"candidates\": {TOTAL_CANDS},\n"));
        out.push_str(&format!("      \"frob_quad2lp_hits\": {frob_hits},\n"));
        out.push_str(&format!(
            "      \"frob_fpm_per_cand\": {:.1},\n",
            frob_fpm_per_cand
        ));
        out.push_str(&format!("      \"r2_tree_setup_fpm\": {r2_setup_fpm},\n"));
        out.push_str(&format!("      \"ntt_tree_setup_fpm\": {ntt_setup_fpm},\n"));
        out.push_str("      \"batch_sweep\": [\n");

        for (bi, &bm) in batch_ms.iter().enumerate() {
            // 1. Frozen-R2 Pure Schoolbook Remainder Tree (O(D^2))
            curve.reset_ops();
            let mut rng_sb = Prng::new(0x52_74EE ^ p ^ (bm as u64));
            let mut classes_sb = Vec::with_capacity(TOTAL_CANDS);
            for chunk in cands.chunks(bm) {
                let res = schoolbook_batch_split_odd(
                    &curve,
                    &fb,
                    &tree_r2.p_fb,
                    chunk,
                    true,
                    &mut rng_sb,
                );
                for (cls, _) in res {
                    classes_sb.push(cls);
                }
            }
            let sb_query_fpm = curve.ops().fpm();
            let sb_cold_per_cand = ((r2_setup_fpm + sb_query_fpm) as f64) / (TOTAL_CANDS as f64);

            // 2. Frozen-R2 Karatsuba Remainder Tree
            curve.reset_ops();
            let mut rng_r2 = Prng::new(0x52_74EE ^ p ^ (bm as u64));
            let mut classes_r2 = Vec::with_capacity(TOTAL_CANDS);
            for chunk in cands.chunks(bm) {
                let res =
                    bernstein_batch_split_odd(&curve, &fb, &tree_r2, chunk, true, &mut rng_r2);
                for (cls, _) in res {
                    classes_r2.push(cls);
                }
            }
            let r2_query_fpm = curve.ops().fpm();
            let r2_cold_per_cand = ((r2_setup_fpm + r2_query_fpm) as f64) / (TOTAL_CANDS as f64);

            // 3. R3-L1 Multi-Prime NTT + Newton-Reciprocal Remainder Tree (O(M log^2 M))
            curve.reset_ops();
            let mut rng_ntt = Prng::new(0x52_74EE ^ p ^ (bm as u64));
            let mut classes_ntt = Vec::with_capacity(TOTAL_CANDS);
            for chunk in cands.chunks(bm) {
                let res = ntt_batch_split_odd(&curve, &fb, &tree_ntt, chunk, true, &mut rng_ntt);
                for (cls, _) in res {
                    classes_ntt.push(cls);
                }
            }
            let ntt_query_fpm = curve.ops().fpm();
            let ntt_cold_per_cand = ((ntt_setup_fpm + ntt_query_fpm) as f64) / (TOTAL_CANDS as f64);

            let parity_matches = classes_r2
                .iter()
                .zip(classes_ntt.iter())
                .zip(classes_sb.iter())
                .filter(|((a, b), c)| a == b && b == c)
                .count();
            assert_eq!(
                parity_matches, TOTAL_CANDS,
                "NTT remainder tree must have 100% classification parity at p={p}, M={bm}"
            );

            let speedup_vs_sb = sb_cold_per_cand / ntt_cold_per_cand.max(1e-9);
            let speedup_vs_r2 = r2_cold_per_cand / ntt_cold_per_cand.max(1e-9);
            let speedup_vs_frob = frob_fpm_per_cand / ntt_cold_per_cand.max(1e-9);
            eprintln!(
                "  p={p:>4} (|FB|={:>3}) M={bm:>3} | Frob={:>7.1} | R2-SB={:>9.1} | R2-Kar={:>8.1} | R3-NTT={:>8.1} FPM/cand | vs_SB={:.2}x | vs_Kar={:.2}x | parity={parity_matches}/{TOTAL_CANDS}",
                fb.len(),
                frob_fpm_per_cand,
                sb_cold_per_cand,
                r2_cold_per_cand,
                ntt_cold_per_cand,
                speedup_vs_sb,
                speedup_vs_r2
            );

            if bi > 0 {
                out.push_str(",\n");
            }
            out.push_str(&format!(
                "        {{\"batch_m\": {bm}, \"schoolbook_tree_cold_fpm_per_cand\": {:.1}, \"karatsuba_tree_cold_fpm_per_cand\": {:.1}, \"ntt_tree_cold_fpm_per_cand\": {:.1}, \"speedup_ntt_vs_schoolbook\": {:.3}, \"speedup_ntt_vs_karatsuba\": {:.3}, \"speedup_ntt_vs_frob\": {:.3}, \"parity_matches\": {parity_matches}, \"parity_total\": {TOTAL_CANDS}}}",
                sb_cold_per_cand, r2_cold_per_cand, ntt_cold_per_cand, speedup_vs_sb, speedup_vs_r2, speedup_vs_frob
            ));
        }
        out.push_str("\n      ]\n    }");
    }
    out.push_str("\n  ],\n");

    // =========================================================================
    // TRACK 3: R3-L2 Direct Sieve-vs-Sieve Microbenchmark
    // =========================================================================
    eprintln!("=== Track 3: R3-L2 Fused Split-Even Gray Sieve vs Frozen-R2 Odd Gray Sieve ===");
    out.push_str("  \"track3_even_gray_vs_odd_gray_microbench\": [\n");
    let micro_primes = [23u64, 31, 43, 59, 71, 101];
    for (mi, &p) in micro_primes.iter().enumerate() {
        let curve = if let Some((_, c, _)) = cached_curves.iter().find(|x| x.0 == p) {
            c.clone()
        } else {
            sample_general_ordinary_curve_only(p, 0xE7E8_0000 ^ p)
        };
        let fb = FactorBase1::build(&curve);
        let even = EvenModel8::build(&curve, &fb).expect("even model");
        let fb_size = fb.len();
        let affine_fb: Vec<usize> = (0..fb_size).filter(|&i| i != even.p0_fb_idx).collect();

        // Sweep 24 distinct random 8-point tuples on BOTH sieves
        let n_tuples = 24usize;
        let mut rng_t = Prng::new(0x3137_0000 ^ p);
        let mut tuples = Vec::with_capacity(n_tuples);
        let mut seen_t = HashSet::new();
        while tuples.len() < n_tuples {
            let mut idxs = [0usize; GENUS];
            let mut c = 0;
            while c < GENUS {
                let cand = affine_fb[(rng_t.next_u64() as usize) % affine_fb.len()];
                if !idxs[..c].contains(&cand) {
                    idxs[c] = cand;
                    c += 1;
                }
            }
            idxs.sort_unstable();
            if seen_t.insert(idxs) {
                tuples.push(idxs);
            }
        }

        // 1. Frozen-R2 Odd-Model Gray Sieve (`deg 9`, 128 Gray steps/tuple)
        curve.reset_ops();
        let mut odd_gray = GrayCodeSieve::new(p, fb_size);
        let mut rng_odd = Prng::new(0x0DD_64A7 ^ p);
        let nb_odd = fb_size.saturating_sub(GENUS);
        let min_hits_odd: u16 = if nb_odd >= 20 {
            4
        } else if nb_odd >= 10 {
            3
        } else if nb_odd >= 5 {
            2
        } else {
            1
        };
        let mut odd_rels = Vec::new();
        for idxs in &tuples {
            odd_gray.sweep_odd_tuple(
                &curve,
                &fb,
                idxs,
                min_hits_odd,
                128,
                &mut rng_odd,
                &mut odd_rels,
            );
        }
        let odd_fpm = curve.ops().fpm();
        let odd_fmul_per_fb = if odd_gray.stats.fb_updates > 0 {
            ((odd_gray.stats.setup_fmul + odd_gray.stats.step_fmul) as f64)
                / (odd_gray.stats.fb_updates as f64)
        } else {
            0.0
        };
        let odd_fpm_per_rel = if !odd_rels.is_empty() {
            (odd_fpm as f64) / (odd_rels.len() as f64)
        } else {
            0.0
        };

        // 2. R3-L2 Fused Split-Even Gray Sieve (`deg <= 8`, 256 Gray steps/tuple)
        curve.reset_ops();
        let mut even_gray = EvenGrayCodeSieve::new(p, fb_size);
        let mut rng_even = Prng::new(0xE7E8_64A7 ^ p);
        let nb_even = affine_fb.len().saturating_sub(GENUS);
        let min_hits_even: u16 = if fb_size <= 14 {
            0
        } else if nb_even >= 14 {
            3
        } else if nb_even >= 8 {
            2
        } else {
            1
        };
        let mut even_rels = Vec::new();
        for idxs in &tuples {
            even_gray.sweep_even_tuple(
                &curve,
                &fb,
                &even,
                idxs,
                min_hits_even,
                128,
                &mut rng_even,
                &mut even_rels,
            );
        }
        let even_fpm = curve.ops().fpm();
        let even_fmul_per_fb = if even_gray.stats.fb_updates > 0 {
            ((even_gray.stats.setup_fmul + even_gray.stats.step_fmul) as f64)
                / (even_gray.stats.fb_updates as f64)
        } else {
            0.0
        };
        let even_fpm_per_rel = if !even_rels.is_empty() {
            (even_fpm as f64) / (even_rels.len() as f64)
        } else {
            0.0
        };
        let fpm_per_rel_speedup = if even_fpm_per_rel > 0.0 && odd_fpm_per_rel > 0.0 {
            odd_fpm_per_rel / even_fpm_per_rel
        } else {
            0.0
        };

        eprintln!(
            "  p={p:>3} (|FB|={:>2}) | OddGray(deg9): {:>4} rels, {:.4} fmul/FB, {:>8.1} FPM/rel | EvenGray(deg<={}): {:>4} rels, {:.4} fmul/FB, {:>8.1} FPM/rel | speedup={:.2}x",
            fb_size,
            odd_rels.len(),
            odd_fmul_per_fb,
            odd_fpm_per_rel,
            even_gray.stats.max_residual_deg_seen,
            even_rels.len(),
            even_fmul_per_fb,
            even_fpm_per_rel,
            fpm_per_rel_speedup
        );

        if mi > 0 {
            out.push_str(",\n");
        }
        out.push_str("    {\n");
        out.push_str(&format!("      \"p\": {p},\n"));
        out.push_str(&format!("      \"fb_size\": {fb_size},\n"));
        out.push_str(&format!("      \"tuples_swept\": {n_tuples},\n"));
        out.push_str(&format!("      \"odd_gray_rels\": {},\n", odd_rels.len()));
        out.push_str(&format!("      \"odd_gray_fpm\": {odd_fpm},\n"));
        out.push_str(&format!(
            "      \"odd_gray_fmul_per_fb\": {:.4},\n",
            odd_fmul_per_fb
        ));
        out.push_str(&format!(
            "      \"odd_gray_fpm_per_rel\": {:.1},\n",
            odd_fpm_per_rel
        ));
        out.push_str(&format!("      \"even_gray_rels\": {},\n", even_rels.len()));
        out.push_str(&format!(
            "      \"even_gray_max_residual_deg\": {},\n",
            even_gray.stats.max_residual_deg_seen
        ));
        out.push_str(&format!("      \"even_gray_fpm\": {even_fpm},\n"));
        out.push_str(&format!(
            "      \"even_gray_fmul_per_fb\": {:.4},\n",
            even_fmul_per_fb
        ));
        out.push_str(&format!(
            "      \"even_gray_fpm_per_rel\": {:.1},\n",
            even_fpm_per_rel
        ));
        out.push_str(&format!(
            "      \"fpm_per_rel_speedup_even_over_odd\": {:.3}\n",
            fpm_per_rel_speedup
        ));
        out.push_str("    }");
    }
    out.push_str("\n  ],\n");

    // =========================================================================
    // TRACK 4: R3-L3 Phi_8 Node-Anchored (deg 8 -> deg 6, 56x Jump!) Plane-Octic Suite
    // =========================================================================
    eprintln!("=== Track 4: R3-L3 Phi_8 13-Nodal Plane-Octic Node-Anchored Suite ===");
    out.push_str("  \"track4_phi8_node_anchored_suite\": {\n");
    let census_primes = [73u64, 101, 127, 151, 251, 509, 1009];
    let mut dlp_octics = Vec::new();
    out.push_str("    \"node_vs_diem_census\": [\n");
    for (ci, &p) in census_primes.iter().enumerate() {
        let min_pts = if p <= 151 { 95 } else { (p as usize) * 8 / 10 };
        let (octic, cert) = PlaneOctic8::sample_certified(p, 0xF108_0000 ^ p, min_pts)
            .unwrap_or_else(|e| panic!("Phi_8 cert failed at p={p}: {e}"));
        let census = run_phi8_node_vs_diem_census(&octic);
        let scan_speedup =
            (census.diem_deg8_scan_fpm as f64) / (census.node_scan_ops.fpm().max(1) as f64);
        eprintln!(
            "  Phi_8 p={p:>4}: g={} (13 nodes, 0 extra), smooth={:>3} | NodeDeg6={} (exp {:.2}, 4hit={:>3}, scan={} FPM) | AdjQ4={} | DiemDeg8={} (exp {:.2}, scan={} FPM) | scan_speedup={:.2}x",
            cert.geometric_genus,
            census.smooth_pts,
            census.node_deg6_relations.len(),
            census.expected_node_deg6,
            census.node_quad1lp_candidates,
            census.node_scan_ops.fpm(),
            census.adj_quartic_deg6_relations.len(),
            census.diem_deg8_lines_found,
            census.expected_diem_deg8,
            census.diem_deg8_scan_fpm,
            scan_speedup
        );
        if ci > 0 {
            out.push_str(",\n");
        }
        out.push_str("      {\n");
        out.push_str(&format!("        \"p\": {p},\n"));
        out.push_str(&format!(
            "        \"certified_ordinary_nodes\": {},\n",
            cert.certified_ordinary_nodes
        ));
        out.push_str(&format!(
            "        \"geometric_genus\": {},\n",
            cert.geometric_genus
        ));
        out.push_str(&format!(
            "        \"extra_singularities_over_fbar\": {},\n",
            cert.extra_singularities_over_fbar
        ));
        out.push_str(&format!(
            "        \"smooth_fp_points\": {},\n",
            census.smooth_pts
        ));
        out.push_str(&format!(
            "        \"node_deg6_split_lines\": {},\n",
            census.node_deg6_relations.len()
        ));
        out.push_str(&format!(
            "        \"node_quad1lp_candidates\": {},\n",
            census.node_quad1lp_candidates
        ));
        out.push_str(&format!(
            "        \"expected_node_deg6\": {:.3},\n",
            census.expected_node_deg6
        ));
        out.push_str(&format!(
            "        \"node_scan_fpm\": {},\n",
            census.node_scan_ops.fpm()
        ));
        out.push_str(&format!(
            "        \"adj_quartic_deg6_found\": {},\n",
            census.adj_quartic_deg6_relations.len()
        ));
        out.push_str(&format!(
            "        \"adj_quartic_scan_fpm\": {},\n",
            census.adj_quartic_ops.fpm()
        ));
        out.push_str(&format!(
            "        \"diem_deg8_split_lines\": {},\n",
            census.diem_deg8_lines_found
        ));
        out.push_str(&format!(
            "        \"expected_diem_deg8\": {:.3},\n",
            census.expected_diem_deg8
        ));
        out.push_str(&format!(
            "        \"diem_deg8_scan_fpm\": {},\n",
            census.diem_deg8_scan_fpm
        ));
        out.push_str(&format!(
            "        \"scan_fpm_speedup_node_over_diem\": {:.2}\n",
            scan_speedup
        ));
        out.push_str("      }");
        if p <= 151 {
            dlp_octics.push((p, octic));
        }
    }
    out.push_str("\n    ],\n");

    // Correspondence Certificates + Multi-Rung Live Khuri-Makdisi DLP across p in {73, 101, 127, 151}
    out.push_str("    \"correspondence_certificates\": [\n");
    let mut km_cache = Vec::new();
    for (idx, (p, octic)) in dlp_octics.iter().enumerate() {
        let km = KhuriMakdisiOctic::build(octic).expect("build Khuri-Makdisi");
        let corr = certify_phi8_algebraic_correspondence(octic, &km, 0xC044_0000 ^ p);
        assert!(corr.all_verified);
        eprintln!(
            "  Correspondence p={p:>3}: node_pairs={}, adj4_pairs={}, canon_pairs={}, hom_checks={}/3, verified={}",
            corr.node_pencil_pairs_verified,
            corr.adj_quartic_pairs_verified,
            corr.canonical_quintic_pairs_verified,
            corr.homomorphism_checks_passed,
            corr.all_verified
        );
        if idx > 0 {
            out.push_str(",\n");
        }
        out.push_str(&format!(
            "      {{\"p\": {p}, \"node_pencil_pairs_verified\": {}, \"adj_quartic_pairs_verified\": {}, \"canonical_quintic_pairs_verified\": {}, \"homomorphism_checks_passed\": {}, \"all_verified\": {}}}",
            corr.node_pencil_pairs_verified,
            corr.adj_quartic_pairs_verified,
            corr.canonical_quintic_pairs_verified,
            corr.homomorphism_checks_passed,
            corr.all_verified
        ));
        km_cache.push((*p, km));
    }
    out.push_str("\n    ],\n");

    out.push_str("    \"live_j_d8_dlp_solves\": [\n");
    let mut solve_idx = 0usize;
    for ((p, octic), (_, km)) in dlp_octics.iter().zip(km_cache.iter()) {
        let (d1, r_prime, ord_raw) = certify_octic_prime_subgroup(octic, km, 0xC347_0000 ^ p)
            .unwrap_or_else(|e| panic!("Phi_8 subgroup cert failed at p={p}: {e}"));
        let k = &octic.k;
        for s_idx in 0..2u64 {
            let seed = 0x5017_0300 ^ (p << 8) ^ s_idx;
            let mut rng = Prng::new(seed ^ 0xD8_5EC4);
            let secret = rng.next_nonzero_u256_below(r_prime);
            let d2 = km.mul_u256(k, &d1, secret);
            let pass_order = !(*p == 101 && s_idx == 0);
            let r_in = if pass_order { Some(r_prime) } else { None };
            let rec = solve_phi8_node_enhanced_dlp(octic, km, &d1, &d2, r_in, 2, seed)
                .unwrap_or_else(|e| panic!("Phi_8 R3 DLP failed at p={p}, seed={seed}: {e}"));
            assert!(rec.verified_on_jac_d8);
            assert_eq!(rec.d_hat, secret);
            total_verified_recoveries += 1;
            eprintln!(
                "  J(D'_8) p={p:>3} seed={s_idx} (order_given={pass_order}): r={} ({}b), node6={}, adj4={}, canon={}, bw4_passes={}, total={} FPM",
                r_prime,
                r_prime.bits(),
                rec.node_deg6_rels_used,
                rec.adj_quartic_rels_used,
                rec.canonical_rels_used,
                rec.block_wiedemann_passes,
                rec.total_fpm
            );
            if solve_idx > 0 {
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
            out.push_str(&format!(
                "        \"node_deg6_rels_used\": {},\n",
                rec.node_deg6_rels_used
            ));
            out.push_str(&format!(
                "        \"adj_quartic_rels_used\": {},\n",
                rec.adj_quartic_rels_used
            ));
            out.push_str(&format!(
                "        \"canonical_rels_used\": {},\n",
                rec.canonical_rels_used
            ));
            out.push_str(&format!(
                "        \"block_wiedemann_passes\": {},\n",
                rec.block_wiedemann_passes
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
            solve_idx += 1;
        }
    }
    out.push_str("\n    ]\n  },\n");

    // =========================================================================
    // TRACK 5: R3-L4 Block Wiedemann (b=4) Ablation + Order-Free Multi-Target (K=1,4,16)
    // =========================================================================
    eprintln!("=== Track 5: R3-L4 Block Wiedemann (b=4) Ablation & Order-Free Multi-Target ===");
    out.push_str("  \"track5_block_wiedemann_and_multitarget\": {\n");
    out.push_str("    \"block_wiedemann_vs_scalar\": [\n");
    for (ri, &(p, _, _)) in rungs.iter().enumerate() {
        let (_, ref curve, ref ord) = cached_curves[ri];
        let fb = FactorBase1::build(curve);
        let even = EvenModel8::build(curve, &fb).unwrap();
        let fb_size = fb.len();
        let r = ord.prime_subgroup_r;
        let affine_fb: Vec<usize> = (0..fb_size).filter(|&i| i != even.p0_fb_idx).collect();

        // Collect one frozen relation set per prime via R3-L2 EvenGray until D_cap=3 closes
        let mut egray = EvenGrayCodeSieve::new(p, fb_size);
        let mut rng = Prng::new(0xB10C_0000 ^ p);
        let nb_even = affine_fb.len().saturating_sub(GENUS);
        let min_hits: u16 = if fb_size <= 14 {
            0
        } else if nb_even >= 14 {
            3
        } else if nb_even >= 8 {
            2
        } else {
            1
        };
        let mut lp_map: HashMap<_, usize> = HashMap::new();
        let mut next_lp = fb_size;
        let mut seen_rows: HashSet<IntRow> = HashSet::new();
        let mut seen_tuples: HashSet<[usize; GENUS]> = HashSet::new();
        let mut raw_rows: Vec<IntRow> = Vec::new();
        let mut batch: Vec<SplitDecomposition> = Vec::new();
        let mut saturated = false;
        for _ in 0..80_000 {
            let mut idxs = [0usize; GENUS];
            let mut picked = false;
            if !saturated {
                for _ in 0..32 {
                    let mut c = 0;
                    while c < GENUS {
                        let cand = affine_fb[(rng.next_u64() as usize) % affine_fb.len()];
                        if !idxs[..c].contains(&cand) {
                            idxs[c] = cand;
                            c += 1;
                        }
                    }
                    idxs.sort_unstable();
                    if seen_tuples.insert(idxs) {
                        picked = true;
                        break;
                    }
                }
                if !picked {
                    saturated = true;
                }
            }
            batch.clear();
            if picked {
                egray
                    .sweep_even_tuple(curve, &fb, &even, &idxs, min_hits, 36, &mut rng, &mut batch);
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
            if raw_rows.len() >= fb_size + 24 && raw_rows.len() > before {
                let chk =
                    peel_2core_and_contract(&raw_rows, fb_size, next_lp, 3, 36, Some(r), &curve.k);
                if chk.rows_mod.len() >= chk.active_cols.len() + 6 {
                    break;
                }
            }
        }

        let sys = peel_2core_and_contract(&raw_rows, fb_size, next_lp, 3, 36, Some(r), &curve.k);
        let n_act = sys.active_cols.len();

        // Scalar Wiedemann (Frozen R2)
        curve.reset_ops();
        let x_sc = solve_right_nullvector_u256(&sys.rows_mod, n_act, r, 0x5CA1 ^ p, &curve.k)
            .expect("scalar Wiedemann solves");
        assert!(verify_right_nullvector(&sys.rows_mod, &x_sc, r));
        let sc_fpm = curve.ops().fpm();
        let sc_passes = (3 * n_act) as u64;

        // Block Wiedemann b = 4 (R3-L4)
        curve.reset_ops();
        let bw =
            solve_right_nullvector_block_wiedemann(&sys.rows_mod, n_act, r, 0xB10C ^ p, &curve.k)
                .expect("Block Wiedemann b=4 solves");
        assert!(verify_right_nullvector(&sys.rows_mod, &bw.nullvec, r));
        let bw_fpm = bw.ops.fpm();
        let pass_reduction = (sc_passes as f64) / (bw.sequential_spmv_passes.max(1) as f64);

        eprintln!(
            "  BW4 vs Scalar p={p:>2} (n_act={n_act:>3}): Scalar={sc_passes:>4} passes ({sc_fpm:>8} FPM) | BW4={:>3} passes ({bw_fpm:>8} FPM, deg={}) | pass_reduction={:.2}x",
            bw.sequential_spmv_passes,
            bw.generator_deg,
            pass_reduction
        );

        if ri > 0 {
            out.push_str(",\n");
        }
        out.push_str(&format!(
            "      {{\"p\": {p}, \"n_active_dcap3\": {n_act}, \"nnz_dcap3\": {}, \"scalar_spmv_passes\": {sc_passes}, \"bw4_spmv_passes\": {}, \"spmv_pass_reduction\": {:.3}, \"bw4_generator_deg\": {}, \"scalar_fpm\": {sc_fpm}, \"bw4_fpm\": {bw_fpm}}}",
            sys.stats.nnz_after_dcap,
            bw.sequential_spmv_passes,
            pass_reduction,
            bw.generator_deg
        ));
    }
    out.push_str("\n    ],\n");

    // Order-Free Multi-Target (K in {1, 4, 16}) at p in {23, 31, 43}
    out.push_str("    \"order_free_multi_target\": [\n");
    let mt_primes = [23u64, 31, 43];
    let mt_ks = [1usize, 4, 16];
    let mut mt_idx = 0usize;
    for &p in &mt_primes {
        let (_, ref curve, ref ord) = *cached_curves.iter().find(|x| x.0 == p).unwrap();
        let r = ord.prime_subgroup_r;
        let mut rng_mt = Prng::new(0x0F4E_1616 ^ p);
        let d1 = curve.sample_subgroup_generator(ord.cofactor_h, r, &mut rng_mt);
        let mut all_secrets = Vec::with_capacity(16);
        let mut all_targets = Vec::with_capacity(16);
        for _ in 0..16 {
            let s = rng_mt.next_nonzero_u256_below(r);
            all_targets.push(curve.mul_u256(d1, s));
            all_secrets.push(s);
        }

        let mut k1_per_target = 0.0f64;
        for &k_cnt in &mt_ks {
            let rec = solve_order_free_multi_target(
                curve,
                d1,
                &all_targets[..k_cnt],
                2,
                0x47_0000 ^ p ^ (k_cnt as u64),
            )
            .unwrap_or_else(|e| panic!("Order-Free MT failed at p={p}, K={k_cnt}: {e}"));
            assert!(rec.all_verified_on_jac);
            assert_eq!(rec.recovered_order, r);
            assert_eq!(rec.d_hats.as_slice(), &all_secrets[..k_cnt]);
            total_verified_recoveries += k_cnt;

            let fpm_per_target = (rec.total_ops.fpm() as f64) / (k_cnt as f64);
            if k_cnt == 1 {
                k1_per_target = fpm_per_target;
            }
            let amort_speedup = k1_per_target / fpm_per_target.max(1.0);
            eprintln!(
                "  Order-Free MT p={p:>2} K={k_cnt:>2}: total={:>10} FPM (rel={:>8}, crt={:>8}, bw4={:>7}, desc={:>9}) | FPM/target={:>10.1} ({:.2}x vs K=1)",
                rec.total_ops.fpm(),
                rec.relation_ops.fpm(),
                rec.order_crt_ops.fpm(),
                rec.kernel_bw4_ops.fpm(),
                rec.descent_ops.fpm(),
                fpm_per_target,
                amort_speedup
            );
            if mt_idx > 0 {
                out.push_str(",\n");
            }
            out.push_str(&format!(
                "      {{\"p\": {p}, \"k_targets\": {k_cnt}, \"r_recovered\": \"{}\", \"crt_primes_used\": {}, \"bw4_passes\": {}, \"total_fpm\": {}, \"relation_fpm\": {}, \"order_crt_fpm\": {}, \"kernel_bw4_fpm\": {}, \"descent_fpm\": {}, \"fpm_per_target\": {:.1}, \"amortization_vs_k1\": {:.3}, \"all_verified\": {}}}",
                rec.recovered_order,
                rec.crt_primes_used,
                rec.bw4_sequential_passes,
                rec.total_ops.fpm(),
                rec.relation_ops.fpm(),
                rec.order_crt_ops.fpm(),
                rec.kernel_bw4_ops.fpm(),
                rec.descent_ops.fpm(),
                fpm_per_target,
                amort_speedup,
                rec.all_verified_on_jac
            ));
            mt_idx += 1;
        }
    }
    out.push_str("\n    ]\n  },\n");

    // =========================================================================
    // TRACK 6: Mandatory Controls (A/A, Negatives, Exclusions, Replay)
    // =========================================================================
    eprintln!("=== Track 6: Mandatory Controls ===");
    let (_, ref curve43, ref ord43) = *cached_curves.iter().find(|x| x.0 == 43).unwrap();
    let mut aa_a = Vec::new();
    let mut aa_b = Vec::new();
    for i in 0..5u64 {
        let mut rng = Prng::new(0xAA03_0043 + i * 31);
        let d1 =
            curve43.sample_subgroup_generator(ord43.cofactor_h, ord43.prime_subgroup_r, &mut rng);
        let d_sec = rng.next_nonzero_u256_below(ord43.prime_subgroup_r);
        let d2 = curve43.mul_u256(d1, d_sec);
        let ra = solve_r3_jacobian_logarithm(
            curve43,
            d1,
            d2,
            ord43.prime_subgroup_r,
            R3SolverMethod::R3L4EvenGrayBlockWied { d_cap: 3 },
            0xAA_1000 + i,
        )
        .unwrap();
        let rb = solve_r3_jacobian_logarithm(
            curve43,
            d1,
            d2,
            ord43.prime_subgroup_r,
            R3SolverMethod::R3L4EvenGrayBlockWied { d_cap: 3 },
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

    let (_, ref curve23, ref ord23) = cached_curves[0];
    let mut neg_rejected = 0usize;
    let mut neg_total = 0usize;
    let mut rng_neg = Prng::new(0x4E6A_710E);
    for i in 0..4u64 {
        let d1 = curve23.sample_subgroup_generator(
            ord23.cofactor_h,
            ord23.prime_subgroup_r,
            &mut rng_neg,
        );
        let d_sec = rng_neg.next_nonzero_u256_below(ord23.prime_subgroup_r);
        let d2 = curve23.mul_u256(d1, d_sec);

        let mut bad_v = d2;
        bad_v.v[0] = (u64::from(bad_v.v[0]) + 1) as u32 % (curve23.p() as u32);
        neg_total += 1;
        if solve_r3_jacobian_logarithm(
            curve23,
            d1,
            bad_v,
            ord23.prime_subgroup_r,
            R3SolverMethod::R3L4EvenGrayBlockWied { d_cap: 3 },
            i,
        )
        .is_err()
        {
            neg_rejected += 1;
        }
        neg_total += 1;
        if solve_r3_jacobian_logarithm(
            curve23,
            Div8::IDENTITY,
            d2,
            ord23.prime_subgroup_r,
            R3SolverMethod::R3L4EvenGrayBlockWied { d_cap: 3 },
            i,
        )
        .is_err()
        {
            neg_rejected += 1;
        }
        let mut out_sub = curve23.random_divisor_uncounted(&mut rng_neg);
        while curve23
            .mul_u256(out_sub, ord23.prime_subgroup_r)
            .is_identity()
        {
            out_sub = curve23.random_divisor_uncounted(&mut rng_neg);
        }
        neg_total += 1;
        if solve_r3_jacobian_logarithm(
            curve23,
            d1,
            out_sub,
            ord23.prime_subgroup_r,
            R3SolverMethod::R3L4EvenGrayBlockWied { d_cap: 3 },
            i,
        )
        .is_err()
        {
            neg_rejected += 1;
        }
    }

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
    let mut rng_rep = Prng::new(0x4E91_A723);
    let d1_rep =
        curve23.sample_subgroup_generator(ord23.cofactor_h, ord23.prime_subgroup_r, &mut rng_rep);
    let sec_rep = rng_rep.next_nonzero_u256_below(ord23.prime_subgroup_r);
    let d2_rep = curve23.mul_u256(d1_rep, sec_rep);
    let replay_arms = [
        R3SolverMethod::FrozenR2OddGrayDcap3,
        R3SolverMethod::R3L2EvenGraySieve { d_cap: 3 },
        R3SolverMethod::R3L4OddGrayBlockWied { d_cap: 3 },
        R3SolverMethod::R3L4EvenGrayBlockWied { d_cap: 3 },
    ];
    let mut replay_exact = 0usize;
    for &method in &replay_arms {
        let a = solve_r3_jacobian_logarithm(
            curve23,
            d1_rep,
            d2_rep,
            ord23.prime_subgroup_r,
            method,
            7777,
        )
        .unwrap();
        let b = solve_r3_jacobian_logarithm(
            curve23,
            d1_rep,
            d2_rep,
            ord23.prime_subgroup_r,
            method,
            7777,
        )
        .unwrap();
        assert_eq!(a.d_hat, sec_rep);
        assert_eq!(a.d_hat, b.d_hat);
        assert_eq!(a.total_ops, b.total_ops);
        assert_eq!(a.relations_collected, b.relations_collected);
        assert_eq!(a.sequential_spmv_passes, b.sequential_spmv_passes);
        total_verified_recoveries += 2;
        replay_exact += 1;
    }

    let elapsed_ms = t_start.elapsed().as_millis();
    eprintln!(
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
        .unwrap_or("receipts/r3_genus8_campaign.json");
    let receipt_path = Path::new(out_arg);
    if let Some(parent) = receipt_path.parent() {
        fs::create_dir_all(parent).expect("create receipts dir");
    }
    fs::write(receipt_path, &out).expect("write r3_genus8_campaign.json");
    println!(
        "Wrote {} ({} bytes) in {} ms",
        receipt_path.display(),
        out.len(),
        elapsed_ms
    );
}
