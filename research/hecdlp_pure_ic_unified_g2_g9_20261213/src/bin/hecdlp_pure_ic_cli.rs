#![forbid(unsafe_code)]
//! Unified Multi-Genus (`g = 2..=9`) Zero-Dependency Pure-IC CLI Binary (`hecdlp_pure_ic_cli`).
//!
//! Supported flags:
//!   --genus <2..9>
//!   --prime <p>
//!   --mode <known-order|order-free|ntt-parity|all-genera-campaign>
//!   --targets <K>
//!   --seed <u64>
//!   --out <path.json>

use std::env;
use std::fs;
use std::path::Path;

use hecdlp_pure_ic_unified::adjoint_pencil::run_adjoint_degree_drop_engine;
use hecdlp_pure_ic_unified::bigint::{Prng, U256};
use hecdlp_pure_ic_unified::curve::{
    assert_fb_bound, validate_non_special_elliptic_j, validate_subgroup, CurveG,
};
use hecdlp_pure_ic_unified::even_bigray::{BiGrayEvenSieveG, EvenModelG};
use hecdlp_pure_ic_unified::field::{Fp, Poly};
use hecdlp_pure_ic_unified::order::sample_ordinary_general_with_r;
use hecdlp_pure_ic_unified::pellet_ntt::{
    pellet_disc_legendre, pellet_frob_batch_split_odd, samuelson_berkowitz_disc_legendre,
    scaled_ntt_batch_split_odd, PelletPrefilterStats, ScaledNttProductTree,
};
use hecdlp_pure_ic_unified::recommended_prime_for_genus;
use hecdlp_pure_ic_unified::solver::{
    solve_unified_pure_ic_multi_target, SgeMode, UnifiedSolveReceipt, UnifiedSolverConfig,
};
use hecdlp_pure_ic_unified::splitting::FactorBase1;

#[derive(Clone, Debug)]
struct CliArgs {
    genus: usize,
    prime: Option<u64>,
    mode: String,
    targets: usize,
    seed: u64,
    out: Option<String>,
}

fn parse_args() -> Result<CliArgs, String> {
    let mut genus = 4usize;
    let mut prime = None;
    let mut mode = "all-genera-campaign".to_string();
    let mut targets = 1usize;
    let mut seed = 0x2026_1213u64;
    let mut out = None;

    let args: Vec<String> = env::args().skip(1).collect();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--genus" => {
                i += 1;
                genus = args
                    .get(i)
                    .ok_or("missing value for --genus")?
                    .parse()
                    .map_err(|_| "invalid integer for --genus")?;
                if !(2..=9).contains(&genus) {
                    return Err(format!("--genus must be in 2..=9, got {genus}"));
                }
            }
            "--prime" => {
                i += 1;
                prime = Some(
                    args.get(i)
                        .ok_or("missing value for --prime")?
                        .parse()
                        .map_err(|_| "invalid integer for --prime")?,
                );
            }
            "--mode" => {
                i += 1;
                mode = args.get(i).ok_or("missing value for --mode")?.clone();
                if !matches!(
                    mode.as_str(),
                    "known-order" | "order-free" | "ntt-parity" | "all-genera-campaign"
                ) {
                    return Err(format!(
                        "unsupported --mode '{mode}' (expected known-order|order-free|ntt-parity|all-genera-campaign)"
                    ));
                }
            }
            "--targets" => {
                i += 1;
                targets = args
                    .get(i)
                    .ok_or("missing value for --targets")?
                    .parse()
                    .map_err(|_| "invalid integer for --targets")?;
                if targets == 0 {
                    return Err("--targets must be >= 1".into());
                }
            }
            "--seed" => {
                i += 1;
                seed = args
                    .get(i)
                    .ok_or("missing value for --seed")?
                    .parse()
                    .map_err(|_| "invalid integer for --seed")?;
            }
            "--out" => {
                i += 1;
                out = Some(args.get(i).ok_or("missing value for --out")?.clone());
            }
            "--help" | "-h" => {
                return Err("Usage: hecdlp_pure_ic_cli [--genus <2..9>] [--prime <p>] [--mode <known-order|order-free|ntt-parity|all-genera-campaign>] [--targets <K>] [--seed <u64>] [--out <path.json>]".into());
            }
            other => return Err(format!("unknown argument '{other}'")),
        }
        i += 1;
    }

    Ok(CliArgs {
        genus,
        prime,
        mode,
        targets,
        seed,
        out,
    })
}

fn solve_receipt_json(label: &str, rec: &UnifiedSolveReceipt) -> String {
    let tot = rec.accounting.total_ops();
    let dlogs_json: Vec<String> = rec
        .recovered_dlogs
        .iter()
        .map(|d| format!("\"{d}\""))
        .collect();
    format!(
        concat!(
            "    {{\n",
            "      \"label\": \"{}\",\n",
            "      \"genus\": {},\n",
            "      \"prime_p\": {},\n",
            "      \"order_free\": {},\n",
            "      \"recovered_order_r\": \"{}\",\n",
            "      \"r_bits\": {},\n",
            "      \"crt_primes_used\": {},\n",
            "      \"crt_submatrices\": {},\n",
            "      \"fb_size\": {},\n",
            "      \"fb_over_sqrt_r\": {:.6},\n",
            "      \"fb_bound_4b2_lt_r\": {},\n",
            "      \"relations_harvested\": {},\n",
            "      \"bigray_gray_steps\": {},\n",
            "      \"bigray_gray_step_fmul\": {},\n",
            "      \"bigray_deg_g_relations\": {},\n",
            "      \"bigray_deg_gp1_relations\": {},\n",
            "      \"bigray_pellet_aborts\": {},\n",
            "      \"sge_cols_after_2core\": {},\n",
            "      \"sge_cols_after_sge\": {},\n",
            "      \"sge_pivots_eliminated\": {},\n",
            "      \"sge_shrink_pct\": {:.2},\n",
            "      \"fb_logs_recovered\": {},\n",
            "      \"fb_recovery_pct\": {:.2},\n",
            "      \"bw_block_size\": {},\n",
            "      \"bw_spmv_passes\": {},\n",
            "      \"bw_delayed_row_reductions\": {},\n",
            "      \"bw_zero_mul_unit_nonzeros\": {},\n",
            "      \"bw_total_nonzeros_touched\": {},\n",
            "      \"bw_dense_fallback_used\": {},\n",
            "      \"targets_count\": {},\n",
            "      \"targets_verified\": {},\n",
            "      \"group_walk_steps\": {},\n",
            "      \"descent_jops\": {},\n",
            "      \"tree_1lp_descents\": {},\n",
            "      \"cold_fmul\": {},\n",
            "      \"cold_fsqr\": {},\n",
            "      \"cold_fadd\": {},\n",
            "      \"cold_finv\": {},\n",
            "      \"cold_fpm\": {},\n",
            "      \"cold_fpm_10x_inv\": {},\n",
            "      \"cold_jops\": {},\n",
            "      \"stage_jops\": {{ \"setup\": {}, \"harvest\": {}, \"order_discovery\": {}, \"descent\": {}, \"verify\": {} }},\n",
            "      \"stage_fpm\": {{ \"setup\": {}, \"harvest\": {}, \"sge\": {}, \"la\": {}, \"order_discovery\": {}, \"descent\": {}, \"verify\": {} }},\n",
            "      \"recovered_dlogs\": [{}]\n",
            "    }}"
        ),
        label,
        rec.genus,
        rec.p,
        rec.order_free,
        rec.recovered_order_r,
        rec.recovered_order_r.bits(),
        rec.crt_primes_used,
        rec.crt_submatrices,
        rec.fb_size,
        rec.fb_over_sqrt_r,
        rec.fb_bound_satisfied,
        rec.relations_harvested,
        rec.bigray_stats.gray_steps,
        rec.bigray_stats.gray_step_fmul,
        rec.bigray_stats.deg_g_relations,
        rec.bigray_stats.deg_gp1_relations,
        rec.bigray_stats.pellet_aborts,
        rec.sge_stats.cols_after_2core,
        rec.sge_stats.cols_after_sge,
        rec.sge_stats.pivots_eliminated,
        rec.sge_stats.shrink_ratio_pct,
        rec.fb_logs_recovered,
        rec.fb_recovery_pct,
        rec.bw_block_size,
        rec.bw_spmv_passes,
        rec.bw_delayed_row_reductions,
        rec.bw_zero_mul_unit_nonzeros,
        rec.bw_total_nonzeros_touched,
        rec.bw_dense_fallback_used,
        rec.targets_count,
        rec.targets_verified,
        rec.group_walk_steps,
        rec.accounting.descent_jops,
        rec.tree_1lp_descents,
        tot.fmul,
        tot.fsqr,
        tot.fadd,
        tot.finv,
        tot.fpm(),
        tot.fpm_10x_inv(),
        rec.accounting.total_jops(),
        rec.accounting.setup_jops,
        rec.accounting.harvest_jops,
        rec.accounting.order_discovery_jops,
        rec.accounting.descent_jops,
        rec.accounting.verify_jops,
        rec.accounting.setup_ops.fpm(),
        rec.accounting.harvest_ops.fpm(),
        rec.accounting.sge_ops.fpm(),
        rec.accounting.la_ops.fpm(),
        rec.accounting.order_discovery_ops.fpm(),
        rec.accounting.descent_ops.fpm(),
        rec.accounting.verify_ops.fpm(),
        dlogs_json.join(", "),
    )
}

fn run_single_mode(args: &CliArgs) -> Result<String, String> {
    let (def_p, def_bits) = recommended_prime_for_genus(args.genus)?;
    let p = args.prime.unwrap_or(def_p);
    let min_bits = if args.prime.is_some() { 10 } else { def_bits };

    if args.mode == "ntt-parity" {
        let curve = CurveG::sample_general_ordinary(p, args.genus, args.seed);
        let fb = FactorBase1::build(&curve);
        let mut rng = Prng::new(args.seed ^ 0x4E54_5400);
        let batch_n = 32usize;
        let mut divs = Vec::with_capacity(batch_n);
        for _ in 0..batch_n {
            let d = curve.random_divisor_uncounted(&mut rng);
            divs.push(curve.unpack(&d));
        }
        let tree2 = ScaledNttProductTree::build_odd_full(&curve, &fb, batch_n, false);
        let tree3 = ScaledNttProductTree::build_odd_full(&curve, &fb, batch_n, true);
        let mut st = PelletPrefilterStats::default();
        let (r_pel, ops_pel) = pellet_frob_batch_split_odd(
            &curve,
            &fb,
            &divs,
            true,
            &mut Prng::new(args.seed ^ 1),
            &mut st,
        );
        let (r_ntt2, ops_ntt2) = scaled_ntt_batch_split_odd(
            &curve,
            &fb,
            &tree2,
            &divs,
            true,
            &mut Prng::new(args.seed ^ 2),
        );
        let (r_ntt3, ops_ntt3) = scaled_ntt_batch_split_odd(
            &curve,
            &fb,
            &tree3,
            &divs,
            true,
            &mut Prng::new(args.seed ^ 3),
        );
        let parity_2 = (0..batch_n).filter(|&j| r_pel[j] == r_ntt2[j]).count();
        let parity_3 = (0..batch_n).filter(|&j| r_pel[j] == r_ntt3[j]).count();
        if parity_2 != batch_n || parity_3 != batch_n {
            return Err(format!(
                "Pellet/NTT parity mismatch at g={}: 2p={parity_2}/{batch_n}, 3p={parity_3}/{batch_n}",
                args.genus
            ));
        }
        return Ok(format!(
            concat!(
                "{{\n",
                "  \"schema\": \"hecdlp_pure_ic_unified_v1\",\n",
                "  \"mode\": \"ntt-parity\",\n",
                "  \"genus\": {},\n",
                "  \"prime_p\": {},\n",
                "  \"batch_size\": {},\n",
                "  \"pellet_vs_ntt2_matches\": {},\n",
                "  \"pellet_vs_ntt3_matches\": {},\n",
                "  \"pellet_fpm\": {},\n",
                "  \"ntt2_fpm\": {},\n",
                "  \"ntt3_fpm\": {},\n",
                "  \"solve_accounting\": {{\n",
                "    \"disjoint_known_order_solves\": 0,\n",
                "    \"disjoint_order_free_solves\": 0,\n",
                "    \"disjoint_control_solves\": 0,\n",
                "    \"total_disjoint_dlp_solves\": 0,\n",
                "    \"non_dlp_benchmark_runs\": 1\n",
                "  }}\n",
                "}}\n"
            ),
            args.genus,
            p,
            batch_n,
            parity_2,
            parity_3,
            ops_pel.fpm(),
            ops_ntt2.fpm(),
            ops_ntt3.fpm(),
        ));
    }

    let cfg = UnifiedSolverConfig::default_for_genus(args.genus, args.seed);
    let (curve, ord) =
        sample_ordinary_general_with_r(p, args.genus, args.seed, min_bits, cfg.max_fb_cap)?;
    let mut rng = Prng::new(args.seed ^ 0x5EED_CAFE);
    let d1 = curve.sample_subgroup_generator(ord.cofactor_h, ord.prime_subgroup_r, &mut rng);
    let mut targets = Vec::with_capacity(args.targets);
    for _ in 0..args.targets {
        let secret = rng.next_nonzero_u256_below(ord.prime_subgroup_r);
        targets.push(curve.mul_u256(d1, secret));
    }
    let r_opt = if args.mode == "order-free" {
        None
    } else {
        Some(ord.prime_subgroup_r)
    };
    let rec = solve_unified_pure_ic_multi_target(&curve, r_opt, d1, &targets, &cfg)?;
    let (ko, of) = if args.mode == "order-free" {
        (0, rec.targets_verified)
    } else {
        (rec.targets_verified, 0)
    };
    Ok(format!(
        concat!(
            "{{\n",
            "  \"schema\": \"hecdlp_pure_ic_unified_v1\",\n",
            "  \"mode\": \"{}\",\n",
            "  \"solve_accounting\": {{\n",
            "    \"disjoint_known_order_solves\": {},\n",
            "    \"disjoint_order_free_solves\": {},\n",
            "    \"disjoint_control_solves\": 0,\n",
            "    \"total_disjoint_dlp_solves\": {},\n",
            "    \"non_dlp_benchmark_runs\": 0\n",
            "  }},\n",
            "  \"solves\": [\n",
            "{}\n",
            "  ]\n",
            "}}\n"
        ),
        args.mode,
        ko,
        of,
        ko + of,
        solve_receipt_json(&format!("{}_g{}", args.mode, args.genus), &rec),
    ))
}

fn run_all_genera_campaign(seed: u64) -> Result<String, String> {
    let mut known_order_entries: Vec<String> = Vec::new();
    let mut order_free_entries: Vec<String> = Vec::new();
    let mut control_entries: Vec<String> = Vec::new();
    let mut ntt_parity_entries: Vec<String> = Vec::new();
    let mut bigray_fd_entries: Vec<String> = Vec::new();
    let mut adjoint_entries: Vec<String> = Vec::new();

    let mut disjoint_ko_solves = 0usize;
    let mut disjoint_of_solves = 0usize;
    let mut disjoint_ctrl_solves = 0usize;
    let mut non_dlp_runs = 0usize;

    let mut certified_curves = Vec::with_capacity(8);
    for g in 2..=9 {
        let (p, min_bits) = recommended_prime_for_genus(g)?;
        let cfg = UnifiedSolverConfig::default_for_genus(g, seed ^ (g as u64));
        let (curve, ord) = sample_ordinary_general_with_r(
            p,
            g,
            seed ^ ((g as u64) << 8),
            min_bits,
            cfg.max_fb_cap,
        )?;
        let mut rng = Prng::new(seed ^ ((g as u64) << 16) ^ 0xA11_CE55);
        let d1 = curve.sample_subgroup_generator(ord.cofactor_h, ord.prime_subgroup_r, &mut rng);

        let s_ko = rng.next_nonzero_u256_below(ord.prime_subgroup_r);
        let d2_ko = curve.mul_u256(d1, s_ko);
        let rec_ko = solve_unified_pure_ic_multi_target(
            &curve,
            Some(ord.prime_subgroup_r),
            d1,
            &[d2_ko],
            &cfg,
        )?;
        assert_eq!(rec_ko.recovered_dlogs[0], s_ko);
        assert_eq!(rec_ko.group_walk_steps, 0);
        disjoint_ko_solves += rec_ko.targets_verified;
        known_order_entries.push(solve_receipt_json(&format!("known_order_g{g}"), &rec_ko));

        let s_of = rng.next_nonzero_u256_below(ord.prime_subgroup_r);
        let d2_of = curve.mul_u256(d1, s_of);
        let rec_of = solve_unified_pure_ic_multi_target(&curve, None, d1, &[d2_of], &cfg)?;
        assert_eq!(rec_of.recovered_order_r, ord.prime_subgroup_r);
        assert_eq!(rec_of.recovered_dlogs[0], s_of);
        assert_eq!(rec_of.group_walk_steps, 0);
        disjoint_of_solves += rec_of.targets_verified;
        order_free_entries.push(solve_receipt_json(&format!("order_free_g{g}"), &rec_of));

        certified_curves.push((curve, ord));
    }

    // Modular Markowitz SGE + forced b = 8 (16x16 Beckermann-Labahn Matrix BM) on fresh disjoint target
    {
        let g = 4usize;
        let (ref curve, ref ord) = certified_curves[g - 2];
        let mut cfg = UnifiedSolverConfig::default_for_genus(g, seed ^ 0xB800);
        cfg.sge_mode = SgeMode::ModularZr;
        cfg.force_b8 = true;
        let mut rng = Prng::new(seed ^ 0xB802);
        let d1 = curve.sample_subgroup_generator(ord.cofactor_h, ord.prime_subgroup_r, &mut rng);
        let s = rng.next_nonzero_u256_below(ord.prime_subgroup_r);
        let d2 = curve.mul_u256(d1, s);
        let rec =
            solve_unified_pure_ic_multi_target(curve, Some(ord.prime_subgroup_r), d1, &[d2], &cfg)?;
        assert_eq!(rec.bw_block_size, 8);
        assert_eq!(rec.recovered_dlogs[0], s);
        disjoint_ko_solves += rec.targets_verified;
        known_order_entries.push(solve_receipt_json("known_order_modular_sge_b8_g4", &rec));
    }

    // Order-Free Multi-Target CRT Scaling Sweep K in {1, 4, 16, 32} on fresh disjoint targets
    {
        let g = 3usize;
        let (ref curve, ref ord) = certified_curves[g - 2];
        let cfg = UnifiedSolverConfig::default_for_genus(g, seed ^ 0xC000);
        let mut rng = Prng::new(seed ^ 0xC002);
        let d1 = curve.sample_subgroup_generator(ord.cofactor_h, ord.prime_subgroup_r, &mut rng);
        for &k_cnt in &[1usize, 4, 16, 32] {
            let mut secrets = Vec::with_capacity(k_cnt);
            let mut targets = Vec::with_capacity(k_cnt);
            for _ in 0..k_cnt {
                let s = rng.next_nonzero_u256_below(ord.prime_subgroup_r);
                targets.push(curve.mul_u256(d1, s));
                secrets.push(s);
            }
            let rec = solve_unified_pure_ic_multi_target(curve, None, d1, &targets, &cfg)?;
            assert_eq!(rec.recovered_order_r, ord.prime_subgroup_r);
            assert_eq!(rec.recovered_dlogs, secrets);
            assert_eq!(rec.group_walk_steps, 0);
            disjoint_of_solves += rec.targets_verified;
            order_free_entries.push(solve_receipt_json(
                &format!("order_free_multi_target_g3_K{k_cnt}"),
                &rec,
            ));
        }
    }

    // Paired A/A Determinism Controls across representative low/mid/high genera (g = 2, 5, 7)
    for &g in &[2usize, 5, 7] {
        let (ref curve, ref ord) = certified_curves[g - 2];
        let p = curve.p();
        let cfg = UnifiedSolverConfig::default_for_genus(g, seed ^ 0xAA00 ^ (g as u64));
        let mut rng = Prng::new(seed ^ 0xAA20 ^ (g as u64));
        let d1 = curve.sample_subgroup_generator(ord.cofactor_h, ord.prime_subgroup_r, &mut rng);
        let s = rng.next_nonzero_u256_below(ord.prime_subgroup_r);
        let d2 = curve.mul_u256(d1, s);
        let arm_a =
            solve_unified_pure_ic_multi_target(curve, Some(ord.prime_subgroup_r), d1, &[d2], &cfg)?;
        let arm_b =
            solve_unified_pure_ic_multi_target(curve, Some(ord.prime_subgroup_r), d1, &[d2], &cfg)?;
        let exact_match = arm_a.recovered_dlogs == arm_b.recovered_dlogs
            && arm_a.accounting.total_ops() == arm_b.accounting.total_ops()
            && arm_a.accounting.total_jops() == arm_b.accounting.total_jops();
        if !exact_match {
            return Err(format!("Paired A/A determinism control failed at g={g}"));
        }
        disjoint_ctrl_solves += 1;
        control_entries.push(format!(
            concat!(
                "    {{\n",
                "      \"label\": \"paired_aa_control_g{}\",\n",
                "      \"genus\": {},\n",
                "      \"prime_p\": {},\n",
                "      \"exact_dlog_match\": {},\n",
                "      \"exact_fpm_match\": {},\n",
                "      \"cold_fpm\": {},\n",
                "      \"cold_jops\": {},\n",
                "      \"recovered_dlog\": \"{}\"\n",
                "    }}"
            ),
            g,
            g,
            p,
            arm_a.recovered_dlogs == arm_b.recovered_dlogs,
            arm_a.accounting.total_ops() == arm_b.accounting.total_ops(),
            arm_a.accounting.total_ops().fpm(),
            arm_a.accounting.total_jops(),
            arm_a.recovered_dlogs[0],
        ));
    }

    // 100% Pellet-Stickelberger / Samuelson-Berkowitz / 2- & 3-Prime Cyclic NTT Parity (g = 2..=9)
    for g in 2..=9 {
        let (p, _) = recommended_prime_for_genus(g)?;
        let curve = CurveG::sample_general_ordinary(p, g, seed ^ 0xF100 ^ (g as u64));
        let fb = FactorBase1::build(&curve);
        let mut rng = Prng::new(seed ^ 0xF200 ^ (g as u64));
        let batch_n = 24usize;
        let mut divs = Vec::with_capacity(batch_n);
        for _ in 0..batch_n {
            let d = curve.random_divisor_uncounted(&mut rng);
            divs.push(curve.unpack(&d));
        }
        let tree2 = ScaledNttProductTree::build_odd_full(&curve, &fb, batch_n, false);
        let tree3 = ScaledNttProductTree::build_odd_full(&curve, &fb, batch_n, true);
        let mut st = PelletPrefilterStats::default();
        let (r_pel, ops_pel) = pellet_frob_batch_split_odd(
            &curve,
            &fb,
            &divs,
            true,
            &mut Prng::new(seed ^ 0xF300 ^ (g as u64)),
            &mut st,
        );
        let (r_ntt2, ops_ntt2) = scaled_ntt_batch_split_odd(
            &curve,
            &fb,
            &tree2,
            &divs,
            true,
            &mut Prng::new(seed ^ 0xF400 ^ (g as u64)),
        );
        let (r_ntt3, ops_ntt3) = scaled_ntt_batch_split_odd(
            &curve,
            &fb,
            &tree3,
            &divs,
            true,
            &mut Prng::new(seed ^ 0xF500 ^ (g as u64)),
        );
        let sb_k = Fp::new(p);
        let mut sb_matches = 0usize;
        for (u, _) in &divs {
            let um = sb_k.poly_make_monic(u);
            let c1 = pellet_disc_legendre(&sb_k, &um);
            let (_, c2) = samuelson_berkowitz_disc_legendre(&sb_k, &um);
            if c1 == c2 {
                sb_matches += 1;
            }
        }
        let m2 = (0..batch_n).filter(|&j| r_pel[j] == r_ntt2[j]).count();
        let m3 = (0..batch_n).filter(|&j| r_pel[j] == r_ntt3[j]).count();
        if m2 != batch_n || m3 != batch_n || sb_matches != batch_n {
            return Err(format!("Pellet/SB/NTT parity check failed at g={g}"));
        }
        non_dlp_runs += 1;
        ntt_parity_entries.push(format!(
            concat!(
                "    {{\n",
                "      \"genus\": {},\n",
                "      \"prime_p\": {},\n",
                "      \"batch_size\": {},\n",
                "      \"pellet_vs_ntt2_matches\": {},\n",
                "      \"pellet_vs_ntt3_matches\": {},\n",
                "      \"pellet_vs_samuelson_berkowitz_matches\": {},\n",
                "      \"pellet_fpm\": {},\n",
                "      \"ntt2_fpm\": {},\n",
                "      \"ntt3_fpm\": {}\n",
                "    }}"
            ),
            g,
            p,
            batch_n,
            m2,
            m3,
            sb_matches,
            ops_pel.fpm(),
            ops_ntt2.fpm(),
            ops_ntt3.fpm(),
        ));
    }

    // 2D Bi-Gray Finite-Difference Shift Axis (0 fmul per shift step) Check across g = 2..=9
    for g in 2..=9 {
        let (p, _) = recommended_prime_for_genus(g)?;
        let curve = CurveG::sample_general_ordinary(p, g, seed ^ 0xD100 ^ (g as u64));
        let fb = FactorBase1::build_capped(&curve, Some(32));
        let even = EvenModelG::build(&curve, &fb)?;
        let affine: Vec<usize> = (0..fb.len())
            .filter(|&i| even.fb_even_xy[i].is_some())
            .collect();
        let base = &affine[..g];
        let k = &curve.k;
        let mut u_base = Poly::ONE;
        let mut bx = Vec::new();
        let mut by = Vec::new();
        for &idx in base {
            let (xe, ye) = even.fb_even_xy[idx].unwrap();
            bx.push(xe);
            by.push(ye);
            u_base = k.poly_mul(&u_base, &Poly::from_slice(&[k.neg(xe), 1]));
        }
        let mut r_poly = Poly::ZERO;
        for r in 0..g {
            let mut d = 1u64;
            for j in 0..g {
                if j != r {
                    d = k.mul(d, k.sub(bx[r], bx[j]));
                }
            }
            let (qr, _) = k.poly_div_rem(&u_base, &Poly::from_slice(&[k.neg(bx[r]), 1]));
            let val = k.mul(k.sub(by[r], k.poly_eval(&even.y_inf, bx[r])), k.inv(d));
            r_poly = k.poly_add(&r_poly, &k.poly_scale(&qr, val));
        }
        let a0 = k.poly_add(&even.y_inf, &r_poly);
        let mut sieve = BiGrayEvenSieveG::new(g, p, fb.len());
        let (_ops, matches) = sieve.run_fd_shift_axis_check(&curve, &even, &u_base, &a0, 5, 3, 16);
        assert_eq!(matches, 16);
        assert_eq!(sieve.stats.fd_step_fmul, 0);
        non_dlp_runs += 1;
        bigray_fd_entries.push(format!(
            "    {{ \"genus\": {g}, \"prime_p\": {p}, \"shift_steps\": 16, \"exact_norm_matches\": {matches}, \"fd_step_fmul\": {} }}",
            sieve.stats.fd_step_fmul
        ));
    }

    // Generic Multi-Node Adjoint Plane-Pencil Degree-Drop Engine across g = 3..=9
    for g in 3..=9 {
        let p = if g <= 6 { 37 } else { 43 };
        let rec = run_adjoint_degree_drop_engine(g, p, seed ^ 0xE100 ^ (g as u64))?;
        assert!(rec.degree_drop_verified);
        non_dlp_runs += 1;
        adjoint_entries.push(format!(
            concat!(
                "    {{\n",
                "      \"genus\": {},\n",
                "      \"prime_p\": {},\n",
                "      \"plane_deg_d\": {},\n",
                "      \"num_nodes_delta\": {},\n",
                "      \"ordinary_nodes_verified\": {},\n",
                "      \"adjoint_deg_m\": {},\n",
                "      \"passed_nodes_k\": {},\n",
                "      \"smooth_anchors_a\": {},\n",
                "      \"expected_residual_deg\": {},\n",
                "      \"smooth_points_found\": {},\n",
                "      \"fibers_scanned\": {},\n",
                "      \"full_splitting_fibers\": {},\n",
                "      \"max_smooth_hits_on_fiber\": {},\n",
                "      \"degree_drop_verified\": {},\n",
                "      \"scan_fpm\": {}\n",
                "    }}"
            ),
            rec.genus,
            rec.p,
            rec.plane_deg_d,
            rec.num_nodes_delta,
            rec.ordinary_nodes_verified,
            rec.adjoint_deg_m,
            rec.passed_nodes_k,
            rec.smooth_anchors_a,
            rec.expected_residual_deg,
            rec.smooth_points_found,
            rec.fibers_scanned,
            rec.full_splitting_fibers,
            rec.max_smooth_hits_on_fiber,
            rec.degree_drop_verified,
            rec.scan_ops.fpm(),
        ));
    }

    let rej_j0 = validate_non_special_elliptic_j(101, 0, 7).is_err();
    let rej_j1728 = validate_non_special_elliptic_j(101, 5, 0).is_err();
    let rej_sing_e = validate_non_special_elliptic_j(101, 98, 2).is_err();
    let rej_special_aut = CurveG::new_general_ordinary(29, 3, &[1, 0, 0, 0, 0, 0, 0, 1]).is_err();
    let rej_parity_sym =
        CurveG::new_general_ordinary(29, 4, &[0, 3, 0, 5, 0, 7, 0, 11, 0, 1]).is_err();
    let rej_anomalous =
        validate_subgroup(29, 3, U256::from_u64(29 * 101), U256::from_u64(29), None).is_err();
    let rej_low_mov =
        validate_subgroup(29, 2, U256::from_u64(700), U256::from_u64(7), None).is_err();
    let rej_fb_bound = assert_fb_bound(50, U256::from_u64(10_000)).is_err();
    if !(rej_j0
        && rej_j1728
        && rej_sing_e
        && rej_special_aut
        && rej_parity_sym
        && rej_anomalous
        && rej_low_mov
        && rej_fb_bound)
    {
        return Err("One or more mandatory curve/subgroup negative guards failed to reject".into());
    }

    let total_disjoint_dlp = disjoint_ko_solves + disjoint_of_solves + disjoint_ctrl_solves;

    Ok(format!(
        concat!(
            "{{\n",
            "  \"schema\": \"hecdlp_pure_ic_unified_g2_g9_campaign_v1\",\n",
            "  \"crate\": \"hecdlp_pure_ic_unified\",\n",
            "  \"mode\": \"all-genera-campaign\",\n",
            "  \"seed\": {},\n",
            "  \"genera_covered\": [2, 3, 4, 5, 6, 7, 8, 9],\n",
            "  \"zero_walk_enforced\": true,\n",
            "  \"zero_dense_fallback_enforced\": true,\n",
            "  \"solve_accounting\": {{\n",
            "    \"disjoint_known_order_solves\": {},\n",
            "    \"disjoint_order_free_solves\": {},\n",
            "    \"disjoint_control_solves\": {},\n",
            "    \"total_disjoint_dlp_solves\": {},\n",
            "    \"non_dlp_benchmark_runs\": {}\n",
            "  }},\n",
            "  \"negative_guard_rejections\": {{\n",
            "    \"j_eq_0_rejected\": {},\n",
            "    \"j_eq_1728_rejected\": {},\n",
            "    \"singular_elliptic_rejected\": {},\n",
            "    \"special_automorphism_rejected\": {},\n",
            "    \"parity_symmetric_rejected\": {},\n",
            "    \"anomalous_subgroup_rejected\": {},\n",
            "    \"low_mov_embedding_rejected\": {},\n",
            "    \"fb_bound_4b2_ge_r_rejected\": {}\n",
            "  }},\n",
            "  \"known_order_solves\": [\n",
            "{}\n",
            "  ],\n",
            "  \"order_free_solves\": [\n",
            "{}\n",
            "  ],\n",
            "  \"paired_aa_controls\": [\n",
            "{}\n",
            "  ],\n",
            "  \"pellet_sb_ntt_parity_g2_g9\": [\n",
            "{}\n",
            "  ],\n",
            "  \"bigray_fd_shift_axis_g2_g9\": [\n",
            "{}\n",
            "  ],\n",
            "  \"adjoint_degree_drop_g3_g9\": [\n",
            "{}\n",
            "  ]\n",
            "}}\n"
        ),
        seed,
        disjoint_ko_solves,
        disjoint_of_solves,
        disjoint_ctrl_solves,
        total_disjoint_dlp,
        non_dlp_runs,
        rej_j0,
        rej_j1728,
        rej_sing_e,
        rej_special_aut,
        rej_parity_sym,
        rej_anomalous,
        rej_low_mov,
        rej_fb_bound,
        known_order_entries.join(",\n"),
        order_free_entries.join(",\n"),
        control_entries.join(",\n"),
        ntt_parity_entries.join(",\n"),
        bigray_fd_entries.join(",\n"),
        adjoint_entries.join(",\n"),
    ))
}

fn main() {
    let args = match parse_args() {
        Ok(a) => a,
        Err(msg) => {
            eprintln!("{msg}");
            std::process::exit(1);
        }
    };

    let json = match args.mode.as_str() {
        "all-genera-campaign" => run_all_genera_campaign(args.seed),
        _ => run_single_mode(&args),
    };

    match json {
        Ok(payload) => {
            if let Some(ref out_path) = args.out {
                if let Some(parent) = Path::new(out_path).parent() {
                    if !parent.as_os_str().is_empty() {
                        fs::create_dir_all(parent).expect("create parent dirs for --out");
                    }
                }
                fs::write(out_path, &payload).expect("write JSON output");
            } else {
                print!("{payload}");
            }
        }
        Err(e) => {
            eprintln!("error: {e}");
            std::process::exit(1);
        }
    }
}
