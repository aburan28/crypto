//! Round-2 Pure Index Calculus & Next-Gen Point Splitting Campaign Runner for Genus 5 (`g = 5`).
//! Strictly ordinary non-special curves (`Aut = {+-1}`, `rank(M_HW) = 5`, `Delta != 0`, non-anomalous,
//! high embedding degree `> 12`, `j(h) != 0, 1728`) and 100% pure Index Calculus (IC-vs-IC only).
//!
//! Emits `research/hecdlp_pure_ic_r2_g5_20261208/receipts/r2_genus5_campaign.json`.

use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use hecdlp_pure_ic_r2_g5_20261208::curve::{
    assert_nonspecial_elliptic_or_cubic, assert_ordinary_nonspecial_curve, HyperCurve5, GENUS,
};
use hecdlp_pure_ic_r2_g5_20261208::field::{FieldTables, OpCounter, SplitMix64};
use hecdlp_pure_ic_r2_g5_20261208::kedlaya::{
    find_certified_ordinary_curve, kedlaya_jacobian_order_g5,
};
use hecdlp_pure_ic_r2_g5_20261208::phi5::{build_certified_phi5_model, solve_phi5_plane_sextic_r2};
use hecdlp_pure_ic_r2_g5_20261208::poly::{
    compose_self_mod_deg4, cz_roots, disc_character, is_irreducible_quadratic,
    split_two_irred_quadratics_det, ModU, Poly,
};
use hecdlp_pure_ic_r2_g5_20261208::remtree::{
    batch_classify_remtree, FactorBaseProduct, RemTreeCrossoverRow, RemTreeHit,
};
use hecdlp_pure_ic_r2_g5_20261208::solvers::{
    generate_subgroup_instance, run_dcap_contraction_sweep, solve, SolveOutcome, SolverArm,
};

fn median_u64(vals: &[u64]) -> u64 {
    if vals.is_empty() {
        return 0;
    }
    let mut s = vals.to_vec();
    s.sort_unstable();
    s[s.len() / 2]
}

fn median_usize(vals: &[usize]) -> usize {
    if vals.is_empty() {
        return 0;
    }
    let mut s = vals.to_vec();
    s.sort_unstable();
    s[s.len() / 2]
}

fn bit_len_u128(v: u128) -> u32 {
    if v == 0 {
        0
    } else {
        128 - v.leading_zeros()
    }
}

/// Suite 2 helper: Bernstein Remainder-Tree crossover microbenchmark (`M in {16, 64, 256, 512}`)
/// vs per-divisor `Frozen-R1-Pellet-CZ` and `Frozen-R1-SingleGCD` on identical `N = 512` divisors.
fn run_remtree_crossover_for_prime(
    curve: &HyperCurve5,
    n_candidates: usize,
    seed: u64,
) -> (Vec<RemTreeCrossoverRow>, u64, usize, u64, usize) {
    let p = curve.p;
    let tab = FieldTables::new(p);
    let places = curve.degree1_places();
    let n_fb = ((places.len() * 82) / 100).clamp(16.min(places.len()), places.len());
    let fb_xs: Vec<u64> = places[..n_fb].iter().map(|&(x, _)| x).collect();

    let mut rng = SplitMix64::new(seed ^ p.wrapping_mul(0x7777_8888_9999_AAAA));
    let mut us = Vec::with_capacity(n_candidates);
    while us.len() < n_candidates {
        let d = curve.random_divisor_uncounted(&mut rng);
        if d.deg as usize == GENUS {
            us.push(d.to_polys().0);
        }
    }

    // Measure cold setup of P_B(x) once.
    let mut setup_ops = OpCounter::default();
    let pb = FactorBaseProduct::build(p, &fb_xs, &mut setup_ops);
    let setup_fpm = setup_ops.fpm();

    let mut rows = Vec::new();
    for batch_size in [16usize, 64, 256, 512] {
        let mut batch_ops = OpCounter::default();
        let mut cz_rng = SplitMix64::new(seed ^ (batch_size as u64));
        let mut h0 = 0usize;
        let mut h1 = 0usize;
        let mut h2 = 0usize;
        let mut hq = 0usize;
        for chunk in us.chunks(batch_size) {
            let hits =
                batch_classify_remtree(&pb, chunk, &tab, &mut cz_rng, true, true, &mut batch_ops);
            for h in hits {
                match h {
                    RemTreeHit::ZeroLp { .. } => h0 += 1,
                    RemTreeHit::Deg1OneLp { .. } => h1 += 1,
                    RemTreeHit::Deg1TwoLp { .. } => h2 += 1,
                    RemTreeHit::QuadOneLp { .. } => hq += 1,
                    RemTreeHit::Rejected => {}
                }
            }
        }
        let batch_fpm = batch_ops.fpm();
        let total_fpm = setup_fpm + batch_fpm;
        let total_rels = h0 + h1 + h2 + hq;
        rows.push(RemTreeCrossoverRow {
            p,
            fb_size: n_fb,
            batch_size,
            n_candidates,
            setup_fpm,
            batch_fpm,
            total_fpm,
            hits_0lp: h0,
            hits_1lp: h1,
            hits_2lp: h2,
            hits_quad1lp: hq,
            fpm_per_candidate: (batch_fpm as f64) / (n_candidates as f64),
            fpm_per_relation: if total_rels > 0 {
                (batch_fpm as f64) / (total_rels as f64)
            } else {
                0.0
            },
        });
    }

    // Per-divisor Frozen-R1-Pellet-CZ (0LP) on identical candidates.
    let mut pel_ops = OpCounter::default();
    let mut pel_rng = SplitMix64::new(seed ^ 0x1111);
    let mut pel_hits = 0usize;
    for u in &us {
        if disc_character(u, &tab, &mut pel_ops) != 1 {
            continue;
        }
        let ctx = ModU::from_poly(p, u);
        if ctx.pow_xpa(0, p, &mut pel_ops)[..GENUS] != ctx.base_xpa(0)[..GENUS] {
            continue;
        }
        if let Some(roots) = cz_roots(u, &tab, &mut pel_rng, true, &mut pel_ops) {
            if roots.len() == GENUS {
                pel_hits += 1;
            }
        }
    }

    // Per-divisor Frozen-R1-SingleGCD (0LP + Quad-1LP + Quad-2LP) on identical candidates.
    let mut sg_ops = OpCounter::default();
    let mut sg_rng = SplitMix64::new(seed ^ 0x2222);
    let mut sg_hits = 0usize;
    let x_poly = Poly::from_slice(&[0, 1], p);
    for u in &us {
        let ctx = ModU::from_poly(p, u);
        let h1 = ctx.to_poly(&ctx.pow_xpa(0, p, &mut sg_ops));
        let g1 = u.gcd_monic(&h1.sub(&x_poly, p, &mut sg_ops), p, &mut sg_ops);
        let dg = g1.deg();
        if dg == 5 {
            if cz_roots(&g1, &tab, &mut sg_rng, true, &mut sg_ops).is_some() {
                sg_hits += 1;
            }
        } else if dg == 3 {
            let q = u.div_exact_monic(&g1, p, &mut sg_ops);
            if is_irreducible_quadratic(&q, &tab, &mut sg_ops)
                && cz_roots(&g1, &tab, &mut sg_rng, true, &mut sg_ops).is_some()
            {
                sg_hits += 1;
            }
        } else if dg == 1 {
            let q = u.div_exact_monic(&g1, p, &mut sg_ops);
            let h1m = h1.rem(&q, p, &mut sg_ops);
            if compose_self_mod_deg4(&h1m, &q, p, &mut sg_ops) == x_poly
                && split_two_irred_quadratics_det(&q, &h1m, &tab, &mut sg_ops).is_some()
            {
                sg_hits += 1;
            }
        }
    }

    (rows, pel_ops.fpm(), pel_hits, sg_ops.fpm(), sg_hits)
}

fn summarize_arm_json(arm_name: &str, runs: &[SolveOutcome]) -> String {
    let verified_count = runs.iter().filter(|r| r.verified).count();
    let tot_fpms: Vec<u64> = runs.iter().map(|r| r.total_ops.fpm()).collect();
    let tot_all: Vec<u64> = runs.iter().map(|r| r.total_ops.total_field_ops()).collect();
    let tot_fadd: Vec<u64> = runs.iter().map(|r| r.total_ops.fadd).collect();
    let setup_fpms: Vec<u64> = runs.iter().map(|r| r.setup_ops.fpm()).collect();
    let rel_fpms: Vec<u64> = runs.iter().map(|r| r.rel_ops.fpm()).collect();
    let ind_fpms: Vec<u64> = runs.iter().map(|r| r.ind_ops.fpm()).collect();
    let la_fpms: Vec<u64> = runs.iter().map(|r| r.la_ops.fpm()).collect();
    let gops: Vec<u64> = runs.iter().map(|r| r.group_ops).collect();
    let rels: Vec<u64> = runs.iter().map(|r| r.relations).collect();
    let ccols: Vec<usize> = runs.iter().map(|r| r.core_cols).collect();
    let cnnz: Vec<usize> = runs.iter().map(|r| r.core_nnz).collect();
    let fb_sz = runs.first().map(|r| r.fb_size).unwrap_or(0);
    let fb_ratio = runs.first().map(|r| r.fb_over_sqrt_r).unwrap_or(0.0);
    format!(
        "{{\"arm\":\"{}\",\"seeds\":{},\"verified\":{},\"fb_size\":{},\"fb_over_sqrt_r\":{:.6},\"median_total_fpm\":{},\"median_total_field_ops\":{},\"median_fadd\":{},\"median_setup_fpm\":{},\"median_rel_fpm\":{},\"median_ind_fpm\":{},\"median_la_fpm\":{},\"median_group_ops\":{},\"median_relations\":{},\"median_core_cols\":{},\"median_core_nnz\":{}}}",
        arm_name,
        runs.len(),
        verified_count,
        fb_sz,
        fb_ratio,
        median_u64(&tot_fpms),
        median_u64(&tot_all),
        median_u64(&tot_fadd),
        median_u64(&setup_fpms),
        median_u64(&rel_fpms),
        median_u64(&ind_fpms),
        median_u64(&la_fpms),
        median_u64(&gops),
        median_u64(&rels),
        median_usize(&ccols),
        median_usize(&cnnz),
    )
}

fn main() {
    let t_start = Instant::now();
    let mut total_verified_recoveries = 0usize;

    // =========================================================================
    // Suite 1: General Asymmetric Ordinary Non-Special Curve Ladder (IC-vs-IC)
    // =========================================================================
    let ladder_primes: [(u64, u128, u128, u64); 5] = [
        (73, 100_000, 100_000, 11),
        (131, 1_000_000, 100_000, 23),
        (257, 10_000_000, 1_000_000, 37),
        (509, 100_000_000, 5_000_000, 53),
        (733, 500_000_000, 5_000_000, 71),
    ];

    let arms = [
        SolverArm::FrozenR1CantorIc,
        SolverArm::FrozenR1Quad2LpIc,
        SolverArm::FrozenR1OddPencilSieveIc,
        SolverArm::R2L1EvenPadeSplit,
        SolverArm::R2L1EvenPadeSieve,
        SolverArm::R2L2RemTreeIc,
        SolverArm::R2L3GrayCodeSieve,
    ];

    let mut certified_curves = Vec::new();
    let mut suite1_entries = Vec::new();

    for &(p, min_r, max_cof, c_seed) in &ladder_primes {
        let t_p = Instant::now();
        let (curve, kres) = find_certified_ordinary_curve(p, min_r, max_cof, c_seed)
            .unwrap_or_else(|e| panic!("Curve certification failed at p={p}: {e}"));
        let r = kres.largest_prime_r;
        eprintln!(
            "[Suite 1] Certified ordinary non-special p={p} in {:.2}s: #J={} ({}b), r={} ({}b), HW_rank={}",
            t_p.elapsed().as_secs_f64(),
            kres.jacobian_order,
            bit_len_u128(kres.jacobian_order),
            r,
            bit_len_u128(r),
            kres.cert.hasse_witt_rank
        );

        let n_seeds = 5usize;
        let mut arm_jsons = Vec::new();
        for &arm in &arms {
            let mut runs = Vec::with_capacity(n_seeds);
            for s_idx in 0..n_seeds {
                let seed = 1001 + (s_idx as u64) * 101 + p;
                let (d1, d2, d_secret) =
                    generate_subgroup_instance(&curve, kres.jacobian_order, r, seed);
                let out = solve(arm, &curve, &d1, &d2, Some(r), seed + 7);
                if out.verified {
                    assert_eq!(out.recovered, Some(d_secret));
                    total_verified_recoveries += 1;
                }
                runs.push(out);
            }
            let summary = summarize_arm_json(arm.name(), &runs);
            let med_fpm = median_u64(&runs.iter().map(|x| x.total_ops.fpm()).collect::<Vec<_>>());
            let v_cnt = runs.iter().filter(|x| x.verified).count();
            eprintln!(
                "  p={p:3} {:28} {v_cnt}/{n_seeds} verified | median_FPM={med_fpm}",
                arm.name()
            );
            arm_jsons.push(summary);
        }

        suite1_entries.push(format!(
            "{{\"p\":{},\"jacobian_order\":\"{}\",\"jacobian_bits\":{},\"r\":\"{}\",\"r_bits\":{},\"hasse_witt_rank\":{},\"n1_points\":{},\"hw_trace_matches\":{},\"arms\":[{}]}}",
            p,
            kres.jacobian_order,
            bit_len_u128(kres.jacobian_order),
            r,
            bit_len_u128(r),
            kres.cert.hasse_witt_rank,
            kres.n1_points,
            kres.hw_trace_matches,
            arm_jsons.join(",")
        ));
        certified_curves.push((p, curve, kres));
    }

    // =========================================================================
    // Suite 2: Bernstein Remainder-Tree Batch-Size Crossover (Lead R2-L2)
    // =========================================================================
    let mut suite2_entries = Vec::new();
    for (p, curve, _kres) in &certified_curves[1..] {
        let (rows, pel_fpm, pel_hits, sg_fpm, sg_hits) =
            run_remtree_crossover_for_prime(curve, 512, 0x2026_1208);
        eprintln!(
            "[Suite 2] RemTree p={p}: M=64 batch_fpm={} ({:.1}/cand) vs Pellet={} ({:.1}/cand) vs SingleGCD={} ({:.1}/cand)",
            rows[1].batch_fpm,
            rows[1].fpm_per_candidate,
            pel_fpm,
            pel_fpm as f64 / 512.0,
            sg_fpm,
            sg_fpm as f64 / 512.0
        );
        let batch_jsons: Vec<String> = rows
            .iter()
            .map(|r| {
                format!(
                    "{{\"batch_size\":{},\"setup_fpm\":{},\"batch_fpm\":{},\"total_fpm\":{},\"hits_0lp\":{},\"hits_1lp\":{},\"hits_2lp\":{},\"hits_quad1lp\":{},\"fpm_per_candidate\":{:.2},\"fpm_per_relation\":{:.2}}}",
                    r.batch_size,
                    r.setup_fpm,
                    r.batch_fpm,
                    r.total_fpm,
                    r.hits_0lp,
                    r.hits_1lp,
                    r.hits_2lp,
                    r.hits_quad1lp,
                    r.fpm_per_candidate,
                    r.fpm_per_relation
                )
            })
            .collect();
        suite2_entries.push(format!(
            "{{\"p\":{},\"fb_size\":{},\"n_candidates\":512,\"pellet_cz_fpm\":{},\"pellet_cz_hits\":{},\"single_gcd_fpm\":{},\"single_gcd_hits\":{},\"batches\":[{}]}}",
            p,
            rows[0].fb_size,
            pel_fpm,
            pel_hits,
            sg_fpm,
            sg_hits,
            batch_jsons.join(",")
        ));
    }

    // =========================================================================
    // Suite 3: Bounded-Degree `D_cap` 2-Core Graph Contraction Sweep (Lead R2-L4A)
    // =========================================================================
    let mut suite3_entries = Vec::new();
    for (p, curve, kres) in &certified_curves[1..] {
        let r = kres.largest_prime_r;
        let (d1, d2, _) = generate_subgroup_instance(curve, kres.jacobian_order, r, 3001 + *p);
        let sweep = run_dcap_contraction_sweep(curve, &d1, &d2, r, 4001 + *p);
        for row in &sweep {
            if row.verified {
                total_verified_recoveries += 1;
            }
        }
        eprintln!(
            "[Suite 3] D_cap p={p}: D0={}x{} (nnz={}, la_fpm={}) -> D2={}x{} (nnz={}, la_fpm={}) -> D4={}x{} (nnz={}, la_fpm={})",
            sweep[0].core_rows, sweep[0].core_cols, sweep[0].core_nnz, sweep[0].la_fpm,
            sweep[1].core_rows, sweep[1].core_cols, sweep[1].core_nnz, sweep[1].la_fpm,
            sweep[3].core_rows, sweep[3].core_cols, sweep[3].core_nnz, sweep[3].la_fpm,
        );
        let row_jsons: Vec<String> = sweep
            .iter()
            .map(|sw| {
                format!(
                    "{{\"d_cap\":{},\"orig_rows\":{},\"orig_cols\":{},\"orig_nnz\":{},\"core_rows\":{},\"core_cols\":{},\"core_nnz\":{},\"contracted_lp_cols\":{},\"krylov_work\":{},\"la_fpm\":{},\"verified\":{}}}",
                    sw.d_cap,
                    sw.orig_rows,
                    sw.orig_cols,
                    sw.orig_nnz,
                    sw.core_rows,
                    sw.core_cols,
                    sw.core_nnz,
                    sw.contracted_lp_cols,
                    sw.krylov_work,
                    sw.la_fpm,
                    sw.verified
                )
            })
            .collect();
        suite3_entries.push(format!(
            "{{\"p\":{},\"fb_size\":{},\"d_caps\":[{}]}}",
            p,
            sweep[0].fb_size,
            row_jsons.join(",")
        ));
    }

    // =========================================================================
    // Suite 4: Above-Threshold (p > 720) Phi_5 Plane-Sextic d(5)=6 Diem 2LP Ladder
    // =========================================================================
    let phi5_primes: [(u64, u64); 3] = [(733, 7332), (853, 8531), (997, 9971)];
    let mut suite4_entries = Vec::new();
    for &(p, base_seed) in &phi5_primes {
        let mut chosen = None;
        for offset in 0..16u64 {
            let Ok(model) = build_certified_phi5_model(p, base_seed + offset) else {
                continue;
            };
            // By the sixth-power law, expected 6-point split lines scale as N^6 / (720 * p^4);
            // require expected_lines > 1.06 * smooth_cnt BEFORE calling Kedlaya so the plane-sextic
            // line graph has guaranteed surplus rows over active columns!
            let tab = FieldTables::new(p);
            let mut probe_rng = SplitMix64::new(base_seed + offset);
            let smooth_cnt = model
                .smooth_affine_sextic_points_fast(&tab, &mut probe_rng, &mut OpCounter::default())
                .len();
            let expected_lines = (smooth_cnt as f64).powi(6) / (720.0 * (p as f64).powi(4));
            if expected_lines < (smooth_cnt as f64) * 1.06 {
                continue;
            }
            let Ok(kres) = kedlaya_jacobian_order_g5(&model.odd_curve) else {
                continue;
            };
            let r = kres.largest_prime_r;
            if kres.jacobian_order / r > 10_000_000 {
                continue;
            }
            chosen = Some((model, kres, smooth_cnt));
            break;
        }
        let (model, kres, smooth_cnt) = chosen
            .unwrap_or_else(|| panic!("Failed to find certified above-threshold Phi_5 at p={p}"));
        let r = kres.largest_prime_r;
        eprintln!(
            "[Suite 4] Certified Phi_5 p={p}: rank5={}, rank6={}, smooth_pts={smooth_cnt}, #J={} ({}b), r={} ({}b), a={}, b={}",
            model.quintic_rank,
            model.sextic_rank,
            kres.jacobian_order,
            bit_len_u128(kres.jacobian_order),
            r,
            bit_len_u128(r),
            model.a,
            model.b
        );

        let mut phi5_runs = Vec::new();
        let mut r1_cantor_runs = Vec::new();
        let mut r1_odd_sieve_runs = Vec::new();
        let mut r2_even_sieve_runs = Vec::new();
        for s_idx in 0..3u64 {
            let seed = 5001 + s_idx * 131 + p;
            let (d1, d2, d_secret) =
                generate_subgroup_instance(&model.odd_curve, kres.jacobian_order, r, seed);
            let o_phi = solve_phi5_plane_sextic_r2(&model, &d1, &d2, r, 2, seed + 1);
            assert!(o_phi.verified, "Phi_5 failed at p={p} seed={seed}");
            assert_eq!(o_phi.recovered, Some(d_secret));
            total_verified_recoveries += 1;
            phi5_runs.push(o_phi);

            let o_c = solve(
                SolverArm::FrozenR1CantorIc,
                &model.odd_curve,
                &d1,
                &d2,
                Some(r),
                seed + 2,
            );
            if o_c.verified {
                assert_eq!(o_c.recovered, Some(d_secret));
                total_verified_recoveries += 1;
            }
            r1_cantor_runs.push(o_c);

            let o_os = solve(
                SolverArm::FrozenR1OddPencilSieveIc,
                &model.odd_curve,
                &d1,
                &d2,
                Some(r),
                seed + 3,
            );
            if o_os.verified {
                assert_eq!(o_os.recovered, Some(d_secret));
                total_verified_recoveries += 1;
            }
            r1_odd_sieve_runs.push(o_os);

            let o_es = solve(
                SolverArm::R2L1EvenPadeSieve,
                &model.odd_curve,
                &d1,
                &d2,
                Some(r),
                seed + 4,
            );
            if o_es.verified {
                assert_eq!(o_es.recovered, Some(d_secret));
                total_verified_recoveries += 1;
            }
            r2_even_sieve_runs.push(o_es);
        }
        eprintln!(
            "  Phi_5 p={p}: Phi5_FPM={} | FrozenR1Cantor={} | FrozenR1OddSieve={} | R2EvenSieve={}",
            median_u64(
                &phi5_runs
                    .iter()
                    .map(|x| x.total_ops.fpm())
                    .collect::<Vec<_>>()
            ),
            median_u64(
                &r1_cantor_runs
                    .iter()
                    .map(|x| x.total_ops.fpm())
                    .collect::<Vec<_>>()
            ),
            median_u64(
                &r1_odd_sieve_runs
                    .iter()
                    .map(|x| x.total_ops.fpm())
                    .collect::<Vec<_>>()
            ),
            median_u64(
                &r2_even_sieve_runs
                    .iter()
                    .map(|x| x.total_ops.fpm())
                    .collect::<Vec<_>>()
            ),
        );

        suite4_entries.push(format!(
            "{{\"p\":{},\"cubic_a\":{},\"cubic_b\":{},\"quintic_rank\":{},\"sextic_rank\":{},\"hasse_witt_rank\":{},\"smooth_sextic_points\":{},\"jacobian_order\":\"{}\",\"jacobian_bits\":{},\"r\":\"{}\",\"r_bits\":{},\"arms\":[{},{},{},{}]}}",
            p,
            model.a,
            model.b,
            model.quintic_rank,
            model.sextic_rank,
            model.curve_cert.hasse_witt_rank,
            smooth_cnt,
            kres.jacobian_order,
            bit_len_u128(kres.jacobian_order),
            r,
            bit_len_u128(r),
            summarize_arm_json("R2-L3-Phi5-PlaneSextic", &phi5_runs),
            summarize_arm_json("Frozen-R1-Cantor-IC", &r1_cantor_runs),
            summarize_arm_json("Frozen-R1-OddPencilSieve-IC", &r1_odd_sieve_runs),
            summarize_arm_json("R2-L1-EvenPade-Sieve", &r2_even_sieve_runs),
        ));
    }

    // =========================================================================
    // Suite 5: Order-Free Multi-Prime CRT Sparse Wiedemann (`r = None`, R2-L4B)
    // =========================================================================
    let mut suite5_entries = Vec::new();
    for (p, curve, kres) in &certified_curves[..3] {
        let r_true = kres.largest_prime_r;
        for s_idx in 0..2u64 {
            let seed = 6001 + s_idx * 97 + *p;
            let (d1, d2, d_secret) =
                generate_subgroup_instance(curve, kres.jacobian_order, r_true, seed);
            let out = solve(SolverArm::R2L4OrderFreeCrt, curve, &d1, &d2, None, seed + 5);
            assert!(out.verified, "Order-Free CRT failed at p={p} seed={seed}");
            assert_eq!(out.r, r_true);
            assert_eq!(out.recovered, Some(d_secret));
            total_verified_recoveries += 1;
            let info = out.order_free_info.as_ref().unwrap();
            eprintln!(
                "[Suite 5] Order-Free CRT p={p} seed={seed}: recovered_r={} (exact!), crt_primes={}, den_bits=({},{}), fpm={}",
                out.r,
                info.crt_primes_used,
                info.denom_bits_a1,
                info.denom_bits_a2,
                out.total_ops.fpm()
            );
            suite5_entries.push(format!(
                "{{\"p\":{},\"seed\":{},\"true_r\":\"{}\",\"recovered_r\":\"{}\",\"verified\":{},\"fb_size\":{},\"crt_primes_used\":{},\"denom_bits_a1\":{},\"denom_bits_a2\":{},\"gcd_annihilator\":\"{}\",\"total_fpm\":{}}}",
                p,
                seed,
                r_true,
                out.r,
                out.verified,
                out.fb_size,
                info.crt_primes_used,
                info.denom_bits_a1,
                info.denom_bits_a2,
                info.gcd_annihilator,
                out.total_ops.fpm()
            ));
        }
    }

    // =========================================================================
    // Suite 6: Controls (Paired A/A, Negative Controls, Special-Curve Rejections, Bitwise Replay)
    // =========================================================================
    let (_p_aa, ref curve_aa, ref kres_aa) = certified_curves[2]; // p = 257
    let r_aa = kres_aa.largest_prime_r;
    let (d1_aa, d2_aa, _) =
        generate_subgroup_instance(curve_aa, kres_aa.jacobian_order, r_aa, 7001);
    let mut aa_ratios_even = Vec::new();
    let mut aa_ratios_odd = Vec::new();
    for pair in 0..5u64 {
        let a1 = solve(
            SolverArm::R2L1EvenPadeSieve,
            curve_aa,
            &d1_aa,
            &d2_aa,
            Some(r_aa),
            8000 + 2 * pair,
        );
        let a2 = solve(
            SolverArm::R2L1EvenPadeSieve,
            curve_aa,
            &d1_aa,
            &d2_aa,
            Some(r_aa),
            8001 + 2 * pair,
        );
        assert!(a1.verified && a2.verified);
        total_verified_recoveries += 2;
        aa_ratios_even.push(a1.total_ops.fpm() as f64 / a2.total_ops.fpm() as f64);

        let b1 = solve(
            SolverArm::FrozenR1OddPencilSieveIc,
            curve_aa,
            &d1_aa,
            &d2_aa,
            Some(r_aa),
            8100 + 2 * pair,
        );
        let b2 = solve(
            SolverArm::FrozenR1OddPencilSieveIc,
            curve_aa,
            &d1_aa,
            &d2_aa,
            Some(r_aa),
            8101 + 2 * pair,
        );
        assert!(b1.verified && b2.verified);
        total_verified_recoveries += 2;
        aa_ratios_odd.push(b1.total_ops.fpm() as f64 / b2.total_ops.fpm() as f64);
    }
    let aa_mean_even = aa_ratios_even.iter().sum::<f64>() / aa_ratios_even.len() as f64;
    let aa_mean_odd = aa_ratios_odd.iter().sum::<f64>() / aa_ratios_odd.len() as f64;

    // Negative controls & special-curve rejections.
    let mut neg_passed = 0usize;
    let mut neg_total = 0usize;
    let check_neg = |cond: bool, passed: &mut usize, total: &mut usize| {
        *total += 1;
        if cond {
            *passed += 1;
        }
    };
    check_neg(
        assert_nonspecial_elliptic_or_cubic(257, 0, 5).is_err(),
        &mut neg_passed,
        &mut neg_total,
    );
    check_neg(
        assert_nonspecial_elliptic_or_cubic(257, 5, 0).is_err(),
        &mut neg_passed,
        &mut neg_total,
    );
    check_neg(
        assert_nonspecial_elliptic_or_cubic(131, 128, 2).is_err(),
        &mut neg_passed,
        &mut neg_total,
    );
    let mut iso_c = [0u64; 12];
    iso_c[11] = 1;
    iso_c[0] = 7;
    let iso_curve = HyperCurve5::new(131, &iso_c).unwrap();
    check_neg(
        assert_ordinary_nonspecial_curve(&iso_curve, None, None).is_err(),
        &mut neg_passed,
        &mut neg_total,
    );
    let mut iso_ax = [0u64; 12];
    iso_ax[11] = 1;
    iso_ax[1] = 7;
    let iso_ax_curve = HyperCurve5::new(131, &iso_ax).unwrap();
    check_neg(
        assert_ordinary_nonspecial_curve(&iso_ax_curve, None, None).is_err(),
        &mut neg_passed,
        &mut neg_total,
    );
    check_neg(
        assert_ordinary_nonspecial_curve(curve_aa, Some(257u128.pow(5)), None).is_err(),
        &mut neg_passed,
        &mut neg_total,
    );
    check_neg(
        assert_ordinary_nonspecial_curve(curve_aa, None, Some(257)).is_err(),
        &mut neg_passed,
        &mut neg_total,
    );
    check_neg(
        assert_ordinary_nonspecial_curve(curve_aa, None, Some(17)).is_err(),
        &mut neg_passed,
        &mut neg_total,
    );
    let bad_ord = solve(
        SolverArm::R2L1EvenPadeSieve,
        curve_aa,
        &d1_aa,
        &d2_aa,
        Some(r_aa + 2),
        99,
    );
    check_neg(
        !bad_ord.verified && bad_ord.recovered.is_none(),
        &mut neg_passed,
        &mut neg_total,
    );
    let mut bad_d2 = d2_aa;
    bad_d2.v[0] = (bad_d2.v[0] + 1) % 257;
    let bad_div = solve(
        SolverArm::R2L1EvenPadeSieve,
        curve_aa,
        &d1_aa,
        &bad_d2,
        Some(r_aa),
        99,
    );
    check_neg(
        !bad_div.verified && bad_div.recovered.is_none(),
        &mut neg_passed,
        &mut neg_total,
    );

    // Live bitwise deterministic replay across 4 distinct arms!
    let mut replay_exact = 0usize;
    let replay_arms = [
        SolverArm::FrozenR1OddPencilSieveIc,
        SolverArm::R2L1EvenPadeSieve,
        SolverArm::R2L2RemTreeIc,
        SolverArm::R2L3GrayCodeSieve,
    ];
    for &r_arm in &replay_arms {
        let r1 = solve(r_arm, curve_aa, &d1_aa, &d2_aa, Some(r_aa), 9001);
        let r2 = solve(r_arm, curve_aa, &d1_aa, &d2_aa, Some(r_aa), 9001);
        assert!(
            r1.verified
                && r1.recovered == r2.recovered
                && r1.total_ops == r2.total_ops
                && r1.relations == r2.relations
                && r1.core_cols == r2.core_cols
                && r1.core_nnz == r2.core_nnz
        );
        replay_exact += 1;
        total_verified_recoveries += 2;
    }

    let elapsed_ms = t_start.elapsed().as_millis();
    let json = format!(
        "{{\n  \"schema\": \"hecdlp_pure_ic_r2_g5_20261208.v1\",\n  \"genus\": 5,\n  \"pure_ic_only\": true,\n  \"ordinary_nonspecial_only\": true,\n  \"elapsed_ms\": {},\n  \"total_verified_recoveries\": {},\n  \"suite1_ordinary_ladder\": [\n    {}\n  ],\n  \"suite2_remtree_crossover\": [\n    {}\n  ],\n  \"suite3_dcap_2core_sweep\": [\n    {}\n  ],\n  \"suite4_phi5_above_threshold\": [\n    {}\n  ],\n  \"suite5_order_free_crt\": [\n    {}\n  ],\n  \"suite6_controls\": {{\n    \"aa_p\": 257,\n    \"aa_pairs\": 5,\n    \"aa_mean_ratio_r2_even_sieve\": {:.4},\n    \"aa_mean_ratio_frozen_r1_odd_sieve\": {:.4},\n    \"negative_controls_passed\": {},\n    \"negative_controls_total\": {},\n    \"bitwise_replays_exact\": {},\n    \"bitwise_replays_total\": {}\n  }}\n}}\n",
        elapsed_ms,
        total_verified_recoveries,
        suite1_entries.join(",\n    "),
        suite2_entries.join(",\n    "),
        suite3_entries.join(",\n    "),
        suite4_entries.join(",\n    "),
        suite5_entries.join(",\n    "),
        aa_mean_even,
        aa_mean_odd,
        neg_passed,
        neg_total,
        replay_exact,
        replay_arms.len(),
    );

    let out_path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("receipts")
        .join("r2_genus5_campaign.json");
    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).unwrap();
    }
    fs::write(&out_path, json).unwrap();
    eprintln!(
        "DONE! Wrote {} ({} verified recoveries in {:.2}s)",
        out_path.display(),
        total_verified_recoveries,
        elapsed_ms as f64 / 1000.0
    );
}
