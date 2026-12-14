//! Deterministic Pure-Rust Round-4 Genus-5 (`g = 5`) Pure Index Calculus Campaign Runner.
//!
//! Executes all 6 Round-4 verification suites strictly IC-vs-IC against Frozen Round-3 (`PR #7589`)
//! champions on certified ordinary non-special genus-5 curves (`Aut(C_5) = {+-1}`, Hasse-Witt
//! rank `5`, `j(h) != 0, 1728`, non-anomalous, MOV `k > 12`, `|B| / sqrt(r) < 0.50`), and emits
//! a 100% deterministic, timestamp-free JSON receipt with strict disjoint `solve_accounting`.

use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use hecdlp_pure_ic_r4_g5_20261210::curve::{
    assert_nonspecial_elliptic_or_cubic, assert_ordinary_nonspecial_curve,
    sample_ordinary_nonspecial_curve, Div5, HyperCurve5, GENUS,
};
use hecdlp_pure_ic_r4_g5_20261210::field::{FieldTables, OpCounter, SplitMix64};
use hecdlp_pure_ic_r4_g5_20261210::kedlaya::{
    find_certified_ordinary_curve, kedlaya_jacobian_order_g5,
};
use hecdlp_pure_ic_r4_g5_20261210::pellet_ntt::{
    batch_classify_remtree, batch_filter_complete_split_r4_l1a, classify_single_gcd_ref,
    FactorBaseProduct, FrobeniusChain, RemTreeBackend, SplitClass,
};
use hecdlp_pure_ic_r4_g5_20261210::phi5_adjoint::{
    build_certified_phi5_model_with_min_nodes, solve_phi5_r4, Phi5ResolventModel, Phi5SolverMode,
};
use hecdlp_pure_ic_r4_g5_20261210::poly::Poly;
use hecdlp_pure_ic_r4_g5_20261210::solvers::{
    build_degree1_fb, compare_la_3way_on_same_matrix, solve_hecdlp_g5_r4,
    solve_order_free_multi_target_r4, SolverArm,
};

#[derive(Default)]
struct DisjointAccounting {
    disjoint_known_order_solves: u64,
    disjoint_order_free_solves: u64,
    disjoint_control_solves: u64,
    non_dlp_benchmark_runs: u64,
}

fn sample_prime_order_generator(curve: &HyperCurve5, order: u128, r: u128, seed: u64) -> Div5 {
    let p = curve.p;
    let cofactor = order / r;
    let tab = FieldTables::new(p);
    let mut ops = OpCounter::default();
    let (fb, _) = build_degree1_fb(curve, &tab, &mut ops);
    let mut rng = SplitMix64::new(seed ^ p.wrapping_mul(0xCAFE_BABE_1234_5678));
    for _ in 0..128 {
        let mut sum = Div5::ZERO;
        for _ in 0..7 {
            let (x, y) = fb[rng.gen_range_usize(fb.len())];
            let pt = Div5::from_polys(&Poly::x_minus(x, p), &Poly::constant(y, p));
            sum = curve.add(&sum, &pt, &mut ops);
        }
        let g = curve.scalar_mul(cofactor, &sum, &mut ops);
        if !g.is_identity() && curve.scalar_mul(r, &g, &mut ops).is_identity() {
            return g;
        }
    }
    panic!("Failed to find prime-order generator for p={p}");
}

fn sample_ordinary_instance_cached(
    cache: &mut BTreeMap<u64, (HyperCurve5, u128, u128, Div5)>,
    p: u64,
    seed: u64,
) -> (HyperCurve5, u128, u128, Div5) {
    if let Some(entry) = cache.get(&p) {
        return entry.clone();
    }
    let min_r = (p as u128).pow(3);
    let (curve, kres) =
        find_certified_ordinary_curve(p, min_r, u128::MAX / 2, seed).expect("certified curve");
    let r = kres.largest_prime_r;
    let g_div = sample_prime_order_generator(&curve, kres.jacobian_order, r, seed ^ 0xA1A1);
    let val = (curve, kres.jacobian_order, r, g_div);
    cache.insert(p, val.clone());
    val
}

fn sample_phi5_instance(p: u64, seed: u64) -> (Phi5ResolventModel, u128, u128, Div5) {
    let min_r = (p as u128).pow(3).min(1_000_000_000);
    for attempt in 0..16u64 {
        let s = seed.wrapping_add(attempt.wrapping_mul(0xBF58_476D_1CE4_E5B9));
        let Ok(model) = build_certified_phi5_model_with_min_nodes(p, 4, s) else {
            continue;
        };
        let Ok(kres) = kedlaya_jacobian_order_g5(&model.odd_curve) else {
            continue;
        };
        let r = kres.largest_prime_r;
        if r >= min_r && (p as f64) / (r as f64).sqrt() < 0.48 {
            let g_div =
                sample_prime_order_generator(&model.odd_curve, kres.jacobian_order, r, s ^ 0x5050);
            return (model, kres.jacobian_order, r, g_div);
        }
    }
    panic!("Failed to find 5-nodal certified Phi_5 curve with large r at p={p}");
}

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "0.000000".to_string()
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = PathBuf::from("receipts/r4_genus5_campaign.json");
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else {
            i += 1;
        }
    }

    let t_start = Instant::now();
    let mut acct = DisjointAccounting::default();
    let mut ord_cache: BTreeMap<u64, (HyperCurve5, u128, u128, Div5)> = BTreeMap::new();

    // =========================================================================
    // SUITE 1: Ordinary Non-Special Multi-Rung Ladder (IC-vs-IC vs Frozen R3)
    // =========================================================================
    eprintln!("[Suite 1] Running Ordinary Non-Special Ladder (p in 73..733)...");
    let s1_primes = [73u64, 131, 257, 509, 733];
    let s1_seeds = [101u64, 202, 303];
    let s1_arms = [
        SolverArm::FrozenR3FusedEvenGrayIc,
        SolverArm::FrozenR3BlockWiedemann4Ic,
        SolverArm::R4L3BiGraySgeBw8Ic,
    ];
    let mut s1_entries = Vec::new();
    for &p in &s1_primes {
        let (curve, jac_order, r, g_div) =
            sample_ordinary_instance_cached(&mut ord_cache, p, 4000 + p);
        let mut arm_summaries = Vec::new();
        let mut r3_b1_tot = 0.0f64;
        let mut r3_b4_tot = 0.0f64;
        let mut r4_tot = 0.0f64;
        let mut r3_b1_rel = 0.0f64;
        let mut r4_rel = 0.0f64;
        let mut r3_b1_la = 0.0f64;
        let mut r4_la = 0.0f64;
        let mut r3_b1_spmv = 0.0f64;
        let mut r4_spmv = 0.0f64;

        for &arm in &s1_arms {
            let mut verified_cnt = 0u64;
            let mut sum_total_fpm = 0u128;
            let mut sum_rel_fpm = 0u128;
            let mut sum_ind_fpm = 0u128;
            let mut sum_la_fpm = 0u128;
            let mut sum_spmv = 0u128;
            let mut sum_core_cols = 0u128;
            let mut sum_orig_cols = 0u128;
            let mut sum_mod_saved = 0u128;
            let mut max_fb_over_sqrt_r = 0.0f64;
            let mut block_size_used = 0usize;
            let mut l1_descents = 0u64;
            let mut sum_a0_deg6 = 0u64;
            let mut sum_anz_deg7 = 0u64;

            for &sd in &s1_seeds {
                let mut rng_s = SplitMix64::new(sd ^ p.wrapping_mul(0x1234_5678_9ABC_DEF1));
                let secret = 2 + (rng_s.next_u64() as u128 % (r - 3));
                let mut tmp_ops = OpCounter::default();
                let q_div = curve.scalar_mul(secret, &g_div, &mut tmp_ops);
                let res = solve_hecdlp_g5_r4(arm, &curve, &g_div, &q_div, r, sd);
                assert!(
                    res.verified && res.recovered == Some(secret),
                    "Suite 1 failed: {} at p={p} seed={sd} (capped={}, rels={}, core={}x{}, la_att={}, rec={:?})",
                    arm.name(),
                    res.capped_or_exhausted,
                    res.relations,
                    res.core_rows,
                    res.core_cols,
                    res.la_attempts,
                    res.recovered
                );
                assert!(res.fb_over_sqrt_r < 0.50);
                verified_cnt += 1;
                acct.disjoint_known_order_solves += 1;
                sum_total_fpm += res.total_ops.fpm() as u128;
                sum_rel_fpm += res.rel_ops.fpm() as u128;
                sum_ind_fpm += res.ind_ops.fpm() as u128;
                sum_la_fpm += res.la_ops.fpm() as u128;
                sum_spmv += res.seq_spmv_passes as u128;
                sum_core_cols += res.core_cols as u128;
                sum_orig_cols += res.sge_orig_cols as u128;
                sum_mod_saved += res.mod_reds_saved as u128;
                max_fb_over_sqrt_r = max_fb_over_sqrt_r.max(res.fb_over_sqrt_r);
                block_size_used = res.block_size_used;
                if res.used_level1_lp_descent {
                    l1_descents += 1;
                }
                sum_a0_deg6 += res.a0_deg6_rels;
                sum_anz_deg7 += res.a_nz_deg7_rels;
            }
            let n = s1_seeds.len() as f64;
            let m_tot = sum_total_fpm as f64 / n;
            let m_rel = sum_rel_fpm as f64 / n;
            let m_ind = sum_ind_fpm as f64 / n;
            let m_la = sum_la_fpm as f64 / n;
            let m_spmv = sum_spmv as f64 / n;
            let m_core = sum_core_cols as f64 / n;
            let m_orig = sum_orig_cols as f64 / n;
            let shrink = if m_orig > 0.0 {
                100.0 * (m_orig - m_core).max(0.0) / m_orig
            } else {
                0.0
            };
            match arm {
                SolverArm::FrozenR3FusedEvenGrayIc => {
                    r3_b1_tot = m_tot;
                    r3_b1_rel = m_rel;
                    r3_b1_la = m_la;
                    r3_b1_spmv = m_spmv;
                }
                SolverArm::FrozenR3BlockWiedemann4Ic => {
                    r3_b4_tot = m_tot;
                }
                SolverArm::R4L3BiGraySgeBw8Ic => {
                    r4_tot = m_tot;
                    r4_rel = m_rel;
                    r4_la = m_la;
                    r4_spmv = m_spmv;
                }
            }
            arm_summaries.push(format!(
                concat!(
                    "        {{\"arm\":\"{}\",\"verified\":{},\"seeds\":{},\"mean_total_fpm\":{},",
                    "\"mean_rel_fpm\":{},\"mean_ind_fpm\":{},\"mean_la_fpm\":{},",
                    "\"mean_seq_spmv_passes\":{},\"mean_orig_cols\":{},\"mean_core_cols\":{},",
                    "\"mean_sge_shrink_pct\":{},\"block_size_used\":{},\"mean_mod_reds_saved\":{},",
                    "\"level1_lp_descents\":{},\"a0_deg6_rels_total\":{},\"a_nz_deg7_rels_total\":{},",
                    "\"max_fb_over_sqrt_r\":{}}}"
                ),
                arm.name(),
                verified_cnt,
                s1_seeds.len(),
                fmt_f64(m_tot),
                fmt_f64(m_rel),
                fmt_f64(m_ind),
                fmt_f64(m_la),
                fmt_f64(m_spmv),
                fmt_f64(m_orig),
                fmt_f64(m_core),
                fmt_f64(shrink),
                block_size_used,
                fmt_f64(sum_mod_saved as f64 / n),
                l1_descents,
                sum_a0_deg6,
                sum_anz_deg7,
                fmt_f64(max_fb_over_sqrt_r),
            ));
        }
        eprintln!(
            "  p={p:3}: R4/R3-b1={:.2}x, R4/R3-b4={:.2}x, rel={:.2}x, LA={:.2}x, SpMV={:.2}x",
            r3_b1_tot / r4_tot,
            r3_b4_tot / r4_tot,
            r3_b1_rel / r4_rel,
            r3_b1_la / r4_la,
            r3_b1_spmv / r4_spmv
        );
        s1_entries.push(format!(
            concat!(
                "    {{\n",
                "      \"p\": {},\n",
                "      \"jacobian_order\": \"{}\",\n",
                "      \"prime_subgroup_r\": \"{}\",\n",
                "      \"r4_total_speedup_vs_r3_b1\": {},\n",
                "      \"r4_total_speedup_vs_r3_b4\": {},\n",
                "      \"r4_rel_speedup_vs_r3\": {},\n",
                "      \"r4_la_speedup_vs_r3_b1\": {},\n",
                "      \"r4_spmv_speedup_vs_r3_b1\": {},\n",
                "      \"arms\": [\n{}\n      ]\n",
                "    }}"
            ),
            p,
            jac_order,
            r,
            fmt_f64(r3_b1_tot / r4_tot),
            fmt_f64(r3_b4_tot / r4_tot),
            fmt_f64(r3_b1_rel / r4_rel),
            fmt_f64(r3_b1_la / r4_la),
            fmt_f64(r3_b1_spmv / r4_spmv),
            arm_summaries.join(",\n"),
        ));
    }

    // =========================================================================
    // SUITE 2: Lead R4-L1a (Pellet-Stickelberger + Addition-Chain Frobenius)
    //        & Lead R4-L1b (Scaled 2-Prime/3-Prime NTT Remainder-Tree Crossover)
    // =========================================================================
    eprintln!("[Suite 2] Running R4-L1a Pellet-Stickelberger & R4-L1b Scaled NTT Crossover...");
    let mut s2a_entries = Vec::new();
    for &p in &[257u64, 509, 733, 1009] {
        let (curve, _) = sample_ordinary_nonspecial_curve(p, 5000 + p).expect("ordinary curve");
        let chain = FrobeniusChain::new(p);
        let mut rng = SplitMix64::new(0x2A00_0000 ^ p);
        for &deg in &[3usize, 4, 5] {
            let mut polys = Vec::with_capacity(512);
            if deg == 5 {
                // Genuine mixed random reduced `Jac(C_5)` divisors via multi-point Cantor reduction!
                while polys.len() < 512 {
                    let d = curve.random_divisor_uncounted(&mut rng);
                    if d.deg as usize == GENUS {
                        polys.push(d.to_polys().0);
                    }
                }
            } else {
                for _ in 0..512 {
                    let mut c = vec![0u64; deg + 1];
                    for slot in c.iter_mut().take(deg) {
                        *slot = rng.next_u64() % p;
                    }
                    c[deg] = 1;
                    polys.push(Poly::from_slice(&c, p));
                }
            }
            let mut ops_l1a = OpCounter::default();
            let (flags_l1a, pel_rej) =
                batch_filter_complete_split_r4_l1a(&polys, &chain, &mut ops_l1a);
            let mut ops_ref = OpCounter::default();
            let flags_ref: Vec<bool> = polys
                .iter()
                .map(|u| classify_single_gcd_ref(u, p, &mut ops_ref) == SplitClass::AllLinear)
                .collect();
            assert_eq!(
                flags_l1a, flags_ref,
                "R4-L1a parity mismatch at p={p} deg={deg}"
            );
            let hits = flags_l1a.iter().filter(|&&b| b).count();
            let rej_pct = 100.0 * (pel_rej as f64) / (polys.len() as f64);
            let speedup = ops_ref.fpm() as f64 / ops_l1a.fpm().max(1) as f64;
            acct.non_dlp_benchmark_runs += 1;
            s2a_entries.push(format!(
                concat!(
                    "      {{\"p\":{},\"deg\":{},\"n_candidates\":{},\"source\":\"{}\",",
                    "\"parity_100pct\":true,\"all_linear_hits\":{},\"pellet_rejected\":{},",
                    "\"pellet_reject_pct\":{},\"r4_l1a_fpm\":{},\"frozen_r3_single_gcd_fpm\":{},",
                    "\"fpm_speedup_vs_r3\":{}}}"
                ),
                p,
                deg,
                polys.len(),
                if deg == 5 {
                    "mixed_random_jac_divisors"
                } else {
                    "uniform_monic_polys"
                },
                hits,
                pel_rej,
                fmt_f64(rej_pct),
                ops_l1a.fpm(),
                ops_ref.fpm(),
                fmt_f64(speedup),
            ));
        }
    }

    let mut s2b_entries = Vec::new();
    for &(p, fb_size) in &[(2053u64, 1024usize), (4099, 2048), (8209, 4096)] {
        let tab = FieldTables::new(p);
        let fb_xs: Vec<u64> = (0..fb_size).map(|k| ((k as u64) * 2 + 1) % p).collect();
        let mut rng_gen = SplitMix64::new(0x2B00_0000 ^ p);
        let mut cands_all = Vec::with_capacity(1024);
        for idx in 0..1024usize {
            if idx % 16 == 0 {
                let mut u = Poly::constant(1, p);
                let mut tmp = OpCounter::default();
                for k in 0..5 {
                    let rx = fb_xs[(idx * 5 + k * 37) % fb_xs.len()];
                    u = u.mul(&Poly::x_minus(rx, p), p, &mut tmp);
                }
                cands_all.push(u);
            } else {
                let mut cs = [0u64; 6];
                for slot in cs.iter_mut().take(5) {
                    *slot = rng_gen.next_u64() % p;
                }
                cs[5] = 1;
                cands_all.push(Poly::from_slice(&cs, p));
            }
        }

        // Prebuild factor-base product trees once per backend at this `|B|` (charging build honestly!)
        let backends = [
            RemTreeBackend::Schoolbook,
            RemTreeBackend::Karatsuba,
            RemTreeBackend::FrozenR3Ntt,
            RemTreeBackend::R4ScaledNtt,
        ];
        let mut built = Vec::with_capacity(4);
        for &be in &backends {
            let mut bops = OpCounter::default();
            let fbp = FactorBaseProduct::build(p, &fb_xs, be, &mut bops);
            built.push((be, fbp, bops.fpm()));
        }

        for &m_batch in &[256usize, 512, 1024] {
            let slice = &cands_all[..m_batch];
            let mut ref_hits = None;
            let mut sb_fpm = 0u64;
            let mut ka_fpm = 0u64;
            let mut r3_fpm = 0u64;
            let mut r4_fpm = 0u64;
            let mut sb_total = 0u64;
            let mut ka_total = 0u64;
            let mut r3_total = 0u64;
            let mut r4_total = 0u64;
            for (be, fbp, build_fpm) in &built {
                let mut ops = OpCounter::default();
                let mut rng_c = SplitMix64::new(0x7777 ^ (m_batch as u64));
                let hits = batch_classify_remtree(
                    fbp, slice, &tab, &mut rng_c, *be, true, false, &mut ops,
                );
                if let Some(ref exp) = ref_hits {
                    assert_eq!(
                        &hits, exp,
                        "RemTree parity mismatch at p={p} M={m_batch} {be:?}"
                    );
                } else {
                    ref_hits = Some(hits);
                }
                acct.non_dlp_benchmark_runs += 1;
                let batch_fpm = ops.fpm();
                let tot_fpm = build_fpm + batch_fpm;
                match be {
                    RemTreeBackend::Schoolbook => {
                        sb_fpm = batch_fpm;
                        sb_total = tot_fpm;
                    }
                    RemTreeBackend::Karatsuba => {
                        ka_fpm = batch_fpm;
                        ka_total = tot_fpm;
                    }
                    RemTreeBackend::FrozenR3Ntt => {
                        r3_fpm = batch_fpm;
                        r3_total = tot_fpm;
                    }
                    RemTreeBackend::R4ScaledNtt => {
                        r4_fpm = batch_fpm;
                        r4_total = tot_fpm;
                    }
                }
            }
            eprintln!(
                "  NTT |B|={fb_size:4} M={m_batch:4}: R4 vs SB={:.2}x, vs Kara={:.2}x, vs R3-NTT={:.2}x (batch) | vs SB={:.2}x (total)",
                sb_fpm as f64 / r4_fpm as f64,
                ka_fpm as f64 / r4_fpm as f64,
                r3_fpm as f64 / r4_fpm as f64,
                sb_total as f64 / r4_total as f64
            );
            s2b_entries.push(format!(
                concat!(
                    "      {{\"p\":{},\"fb_size\":{},\"batch_m\":{},\"parity_4way_100pct\":true,",
                    "\"schoolbook_batch_fpm\":{},\"karatsuba_batch_fpm\":{},",
                    "\"frozen_r3_ntt_batch_fpm\":{},\"r4_scaled_ntt_batch_fpm\":{},",
                    "\"schoolbook_total_fpm\":{},\"karatsuba_total_fpm\":{},",
                    "\"frozen_r3_ntt_total_fpm\":{},\"r4_scaled_ntt_total_fpm\":{},",
                    "\"r4_batch_speedup_vs_schoolbook\":{},\"r4_batch_speedup_vs_karatsuba\":{},",
                    "\"r4_batch_speedup_vs_r3_ntt\":{},\"r4_total_speedup_vs_schoolbook\":{},",
                    "\"r4_total_speedup_vs_karatsuba\":{}}}"
                ),
                p,
                fb_size,
                m_batch,
                sb_fpm,
                ka_fpm,
                r3_fpm,
                r4_fpm,
                sb_total,
                ka_total,
                r3_total,
                r4_total,
                fmt_f64(sb_fpm as f64 / r4_fpm.max(1) as f64),
                fmt_f64(ka_fpm as f64 / r4_fpm.max(1) as f64),
                fmt_f64(r3_fpm as f64 / r4_fpm.max(1) as f64),
                fmt_f64(sb_total as f64 / r4_total.max(1) as f64),
                fmt_f64(ka_total as f64 / r4_total.max(1) as f64),
            ));
        }
    }

    // =========================================================================
    // SUITE 3: Lead R4-L2 5-Nodal Phi_5 Plane-Sextic Adjoint Conic + Cubic Ladder
    // =========================================================================
    eprintln!("[Suite 3] Running R4-L2 5-Nodal Phi_5 Plane-Sextic Ladder (p in 257..997)...");
    let s3_primes = [257u64, 509, 733, 853, 997];
    let s3_seeds = [11u64, 22];
    let mut s3_entries = Vec::new();
    for &p in &s3_primes {
        let (model, jac_order, r, g_div) = sample_phi5_instance(p, 6000 + p);
        let mut r3_phi5_verified = 0u64;
        let mut r3_phi5_fpm_sum = 0u128;
        let mut r4_phi5_verified = 0u64;
        let mut r4_phi5_fpm_sum = 0u128;
        let mut r4_phi5_rel_sum = 0u128;
        let mut r4_phi5_la_sum = 0u128;
        let mut r4_hyp_verified = 0u64;
        let mut r4_hyp_fpm_sum = 0u128;
        let mut nodes_seen = 0usize;
        let mut smooth_seen = 0usize;
        let mut sum_node_deg4 = 0u64;
        let mut sum_conic_deg3 = 0u64;
        let mut sum_cubic5 = 0u64;
        let mut sum_deg3_chk = 0u64;
        let mut sum_deg3_rej = 0u64;
        let mut r4_sge_orig = 0usize;
        let mut r4_sge_core = 0usize;
        let mut r4_bw_size = 0usize;

        for &sd in &s3_seeds {
            let mut rng_s = SplitMix64::new(sd ^ p.wrapping_mul(0x3333_5555_7777_9999));
            let secret = 2 + (rng_s.next_u64() as u128 % (r - 3));
            let mut tmp_ops = OpCounter::default();
            let q_div = model.odd_curve.scalar_mul(secret, &g_div, &mut tmp_ops);

            let (res_r3, _) =
                solve_phi5_r4(&model, &g_div, &q_div, r, Phi5SolverMode::FrozenR3Nodal, sd);
            if res_r3.verified && res_r3.recovered == Some(secret) {
                r3_phi5_verified += 1;
                acct.disjoint_known_order_solves += 1;
                r3_phi5_fpm_sum += res_r3.total_ops.fpm() as u128;
            }

            let (res_r4, st_r4) = solve_phi5_r4(
                &model,
                &g_div,
                &q_div,
                r,
                Phi5SolverMode::R4L2AdjointSgeB8,
                sd,
            );
            assert!(
                res_r4.verified && res_r4.recovered == Some(secret),
                "Suite 3 R4-L2 Phi_5 failed at p={p} seed={sd}!"
            );
            r4_phi5_verified += 1;
            acct.disjoint_known_order_solves += 1;
            r4_phi5_fpm_sum += res_r4.total_ops.fpm() as u128;
            r4_phi5_rel_sum += res_r4.rel_ops.fpm() as u128;
            r4_phi5_la_sum += res_r4.la_ops.fpm() as u128;
            nodes_seen = st_r4.rational_nodes;
            smooth_seen = st_r4.smooth_points;
            sum_node_deg4 += st_r4.node_anchored_deg4_rels;
            sum_conic_deg3 += st_r4.four_node_conic_deg3_rels;
            sum_cubic5 += st_r4.five_node_adjoint_cubic_rels;
            sum_deg3_chk += st_r4.deg3_pellet_checked;
            sum_deg3_rej += st_r4.deg3_pellet_rejected;
            r4_sge_orig = st_r4.sge_orig_cols;
            r4_sge_core = st_r4.sge_core_cols;
            r4_bw_size = st_r4.block_size_used;

            let res_hyp = solve_hecdlp_g5_r4(
                SolverArm::R4L3BiGraySgeBw8Ic,
                &model.odd_curve,
                &g_div,
                &q_div,
                r,
                sd,
            );
            assert!(res_hyp.verified && res_hyp.recovered == Some(secret));
            r4_hyp_verified += 1;
            acct.disjoint_known_order_solves += 1;
            r4_hyp_fpm_sum += res_hyp.total_ops.fpm() as u128;
        }
        let n = s3_seeds.len() as f64;
        let m_r4_phi5 = r4_phi5_fpm_sum as f64 / n;
        let m_r3_phi5 = if r3_phi5_verified > 0 {
            r3_phi5_fpm_sum as f64 / r3_phi5_verified as f64
        } else {
            0.0
        };
        let m_r4_hyp = r4_hyp_fpm_sum as f64 / n;
        let speedup_vs_r3 = if m_r3_phi5 > 0.0 {
            m_r3_phi5 / m_r4_phi5
        } else {
            0.0
        };
        let ratio_vs_hyp = m_r4_phi5 / m_r4_hyp.max(1.0);
        eprintln!(
            "  Phi_5 p={p:3} (nodes={nodes_seen}, smooth={smooth_seen}): R4-Phi5={:.0} FPM (vs R3-Phi5={:.2}x, vs R4-Hyp={:.2}x), conic_deg3={sum_conic_deg3}, cubic5={sum_cubic5}",
            m_r4_phi5, speedup_vs_r3, ratio_vs_hyp
        );
        s3_entries.push(format!(
            concat!(
                "    {{\n",
                "      \"p\": {},\n",
                "      \"a\": {},\n",
                "      \"b\": {},\n",
                "      \"jacobian_order\": \"{}\",\n",
                "      \"prime_subgroup_r\": \"{}\",\n",
                "      \"rational_nodes\": {},\n",
                "      \"smooth_points\": {},\n",
                "      \"frozen_r3_phi5_verified\": {},\n",
                "      \"frozen_r3_phi5_mean_fpm\": {},\n",
                "      \"r4_phi5_verified\": {},\n",
                "      \"r4_phi5_mean_total_fpm\": {},\n",
                "      \"r4_phi5_mean_rel_fpm\": {},\n",
                "      \"r4_phi5_mean_la_fpm\": {},\n",
                "      \"r4_hyperelliptic_verified\": {},\n",
                "      \"r4_hyperelliptic_mean_fpm\": {},\n",
                "      \"r4_phi5_speedup_vs_r3_phi5\": {},\n",
                "      \"r4_phi5_over_r4_hyperelliptic_ratio\": {},\n",
                "      \"node_anchored_deg4_rels_total\": {},\n",
                "      \"four_node_conic_deg3_rels_total\": {},\n",
                "      \"five_node_adjoint_cubic_rels_total\": {},\n",
                "      \"deg3_pellet_checked_total\": {},\n",
                "      \"deg3_pellet_rejected_total\": {},\n",
                "      \"sge_orig_cols\": {},\n",
                "      \"sge_core_cols\": {},\n",
                "      \"block_size_used\": {}\n",
                "    }}"
            ),
            p,
            model.a,
            model.b,
            jac_order,
            r,
            nodes_seen,
            smooth_seen,
            r3_phi5_verified,
            fmt_f64(m_r3_phi5),
            r4_phi5_verified,
            fmt_f64(m_r4_phi5),
            fmt_f64(r4_phi5_rel_sum as f64 / n),
            fmt_f64(r4_phi5_la_sum as f64 / n),
            r4_hyp_verified,
            fmt_f64(m_r4_hyp),
            fmt_f64(speedup_vs_r3),
            fmt_f64(ratio_vs_hyp),
            sum_node_deg4,
            sum_conic_deg3,
            sum_cubic5,
            sum_deg3_chk,
            sum_deg3_rej,
            r4_sge_orig,
            r4_sge_core,
            r4_bw_size,
        ));
    }

    // =========================================================================
    // SUITE 4: 3-Way LA Head-to-Head on ONE Identical Jac(C_5) Raw Matrix
    // =========================================================================
    eprintln!("[Suite 4] Running 3-Way LA Head-to-Head (b=1 vs b=4 D_cap vs SGE+BW8)...");
    let s4_primes = [131u64, 257, 509, 733];
    let s4_seeds = [41u64, 42];
    let mut s4_entries = Vec::new();
    for &p in &s4_primes {
        let (curve, _, r, g_div) = sample_ordinary_instance_cached(&mut ord_cache, p, 7000 + p);
        let mut sum_dcap_cols = 0.0f64;
        let mut sum_sge_cols = 0.0f64;
        let mut sum_b1_fpm = 0.0f64;
        let mut sum_b4_fpm = 0.0f64;
        let mut sum_b8_fpm = 0.0f64;
        let mut sum_b1_spmv = 0.0f64;
        let mut sum_b4_spmv = 0.0f64;
        let mut sum_b8_spmv = 0.0f64;
        let mut sum_reds_saved = 0.0f64;
        let mut bw_used = 0usize;
        let mut verified_all = 0u64;

        for &sd in &s4_seeds {
            let mut rng_s = SplitMix64::new(sd ^ p.wrapping_mul(0x4444_6666_8888_AAAA));
            let secret = 2 + (rng_s.next_u64() as u128 % (r - 3));
            let mut tmp_ops = OpCounter::default();
            let q_div = curve.scalar_mul(secret, &g_div, &mut tmp_ops);
            let h2h = compare_la_3way_on_same_matrix(&curve, &g_div, &q_div, r, sd)
                .expect("Suite 4 LA H2H");
            assert!(h2h.scalar_verified && h2h.bw4_verified && h2h.sge_bw8_verified);
            acct.disjoint_known_order_solves += 3;
            verified_all += 3;
            sum_dcap_cols += h2h.dcap_cols as f64;
            sum_sge_cols += h2h.sge_cols as f64;
            sum_b1_fpm += h2h.scalar_la_fpm as f64;
            sum_b4_fpm += h2h.bw4_la_fpm as f64;
            sum_b8_fpm += h2h.sge_bw8_la_fpm as f64;
            sum_b1_spmv += h2h.scalar_seq_spmv_passes as f64;
            sum_b4_spmv += h2h.bw4_seq_spmv_passes as f64;
            sum_b8_spmv += h2h.sge_bw8_seq_spmv_passes as f64;
            sum_reds_saved += h2h.sge_bw8_mod_reds_saved as f64;
            bw_used = h2h.sge_bw8_block_size;
        }
        let n = s4_seeds.len() as f64;
        let m_dcap = sum_dcap_cols / n;
        let m_sge = sum_sge_cols / n;
        let shrink_vs_dcap = 100.0 * (m_dcap - m_sge) / m_dcap.max(1.0);
        let m_b1 = sum_b1_fpm / n;
        let m_b4 = sum_b4_fpm / n;
        let m_b8 = sum_b8_fpm / n;
        let m_p1 = sum_b1_spmv / n;
        let m_p4 = sum_b4_spmv / n;
        let m_p8 = sum_b8_spmv / n;
        eprintln!(
            "  LA p={p:3}: cols {m_dcap:.0}->{m_sge:.0} (-{shrink_vs_dcap:.1}%), b={bw_used}, SpMV vs b1={:.2}x, vs b4={:.2}x | LA FPM vs b1={:.2}x, vs b4={:.2}x",
            m_p1 / m_p8, m_p4 / m_p8, m_b1 / m_b8, m_b4 / m_b8
        );
        s4_entries.push(format!(
            concat!(
                "    {{\n",
                "      \"p\": {},\n",
                "      \"verified_arm_solves\": {},\n",
                "      \"mean_dcap_cols\": {},\n",
                "      \"mean_sge_cols\": {},\n",
                "      \"sge_shrink_vs_dcap_pct\": {},\n",
                "      \"sge_bw8_block_size_used\": {},\n",
                "      \"mean_scalar_b1_spmv_passes\": {},\n",
                "      \"mean_bw4_spmv_passes\": {},\n",
                "      \"mean_sge_bw8_spmv_passes\": {},\n",
                "      \"spmv_speedup_vs_b1\": {},\n",
                "      \"spmv_speedup_vs_b4\": {},\n",
                "      \"mean_scalar_b1_la_fpm\": {},\n",
                "      \"mean_bw4_la_fpm\": {},\n",
                "      \"mean_sge_bw8_la_fpm\": {},\n",
                "      \"la_fpm_speedup_vs_b1\": {},\n",
                "      \"la_fpm_speedup_vs_b4\": {},\n",
                "      \"mean_mod_reds_saved\": {}\n",
                "    }}"
            ),
            p,
            verified_all,
            fmt_f64(m_dcap),
            fmt_f64(m_sge),
            fmt_f64(shrink_vs_dcap),
            bw_used,
            fmt_f64(m_p1),
            fmt_f64(m_p4),
            fmt_f64(m_p8),
            fmt_f64(m_p1 / m_p8.max(1.0)),
            fmt_f64(m_p4 / m_p8.max(1.0)),
            fmt_f64(m_b1),
            fmt_f64(m_b4),
            fmt_f64(m_b8),
            fmt_f64(m_b1 / m_b8.max(1.0)),
            fmt_f64(m_b4 / m_b8.max(1.0)),
            fmt_f64(sum_reds_saved / n),
        ));
    }

    // =========================================================================
    // SUITE 5: Lead R4-L4 Order-Free (r = None) Unimodular-SGE Multi-Target K=1..32
    // =========================================================================
    eprintln!("[Suite 5] Running Order-Free (r = None) Unimodular-SGE Multi-Target K in 1..32...");
    let s5_primes = [73u64, 131, 257];
    let s5_seeds = [51u64, 52];
    let s5_ks = [1usize, 4, 16, 32];
    let mut s5_entries = Vec::new();
    for &p in &s5_primes {
        let (curve, _, r, g_div) = sample_ordinary_instance_cached(&mut ord_cache, p, 8000 + p);
        let mut k_rows = Vec::new();
        let mut k1_amort = 0.0f64;
        for &k_cnt in &s5_ks {
            let mut exact_r_ok = 0usize;
            let mut verified_tot = 0usize;
            let mut sum_cold_fpm = 0.0f64;
            let mut sum_amort_fpm = 0.0f64;
            let mut sum_per_t_fpm = 0.0f64;
            let mut sum_usge_shrink = 0.0f64;
            let mut sum_usge_core = 0.0f64;
            let mut sum_act_cols = 0.0f64;
            let mut sum_l1_desc = 0usize;

            for &sd in &s5_seeds {
                let mut rng_t = SplitMix64::new(sd ^ (p << 16) ^ (k_cnt as u64));
                let mut tmp_ops = OpCounter::default();
                let mut secrets = Vec::with_capacity(k_cnt);
                let mut targets = Vec::with_capacity(k_cnt);
                for _ in 0..k_cnt {
                    let s = 2 + (rng_t.next_u64() as u128 % (r - 3));
                    secrets.push(s);
                    targets.push(curve.scalar_mul(s, &g_div, &mut tmp_ops));
                }
                let res = solve_order_free_multi_target_r4(&curve, &g_div, &targets, sd);
                assert_eq!(
                    res.recovered_order_r,
                    Some(r),
                    "Suite 5 Order-Free failed to recover exact r at p={p} K={k_cnt} seed={sd}"
                );
                assert_eq!(res.verified_targets, k_cnt);
                for (ti, &sec) in secrets.iter().enumerate() {
                    assert_eq!(res.recovered_dlogs[ti], Some(sec));
                }
                exact_r_ok += 1;
                verified_tot += res.verified_targets;
                acct.disjoint_order_free_solves += res.verified_targets as u64;
                sum_cold_fpm += res.cold_fpm as f64;
                sum_amort_fpm += res.amortized_fpm_per_target;
                sum_per_t_fpm += res.per_target_descent_fpm_mean;
                sum_usge_shrink += res.unimodular_sge_shrink_pct;
                sum_usge_core += res.unimodular_sge_core_cols as f64;
                sum_act_cols += res.active_fb_cols as f64;
                sum_l1_desc += res.level1_lp_descents;
            }
            let n = s5_seeds.len() as f64;
            let m_amort = sum_amort_fpm / n;
            if k_cnt == 1 {
                k1_amort = m_amort;
            }
            let amort_factor = k1_amort / m_amort.max(1.0);
            k_rows.push(format!(
                concat!(
                    "        {{\"k_targets\":{},\"seeds\":{},\"exact_r_recovered\":{},",
                    "\"verified_targets_total\":{},\"mean_active_fb_cols\":{},",
                    "\"mean_unimodular_sge_core_cols\":{},\"mean_unimodular_sge_shrink_pct\":{},",
                    "\"mean_cold_fpm\":{},\"mean_per_target_descent_fpm\":{},",
                    "\"mean_amortized_fpm_per_target\":{},\"amortization_speedup_vs_k1\":{},",
                    "\"level1_lp_descents_total\":{}}}"
                ),
                k_cnt,
                s5_seeds.len(),
                exact_r_ok,
                verified_tot,
                fmt_f64(sum_act_cols / n),
                fmt_f64(sum_usge_core / n),
                fmt_f64(sum_usge_shrink / n),
                fmt_f64(sum_cold_fpm / n),
                fmt_f64(sum_per_t_fpm / n),
                fmt_f64(m_amort),
                fmt_f64(amort_factor),
                sum_l1_desc,
            ));
        }
        eprintln!("  Order-Free p={p:3}: verified K in {{1,4,16,32}} x 2 seeds");
        s5_entries.push(format!(
            "    {{\n      \"p\": {},\n      \"true_prime_r\": \"{}\",\n      \"k_sweep\": [\n{}\n      ]\n    }}",
            p,
            r,
            k_rows.join(",\n")
        ));
    }

    // =========================================================================
    // SUITE 6: Controls (A/A paired, 10 negative/special rejections, exact replay)
    // =========================================================================
    eprintln!("[Suite 6] Running Controls (A/A, 10 negative rejections, exact replay)...");
    let (c_ctrl, _, r_ctrl, g_ctrl) = sample_ordinary_instance_cached(&mut ord_cache, 257, 9257);
    let mut aa_ratios = Vec::new();
    for pair_idx in 0..5u64 {
        let mut rng_a = SplitMix64::new(0xAA00 + pair_idx);
        let secret = 2 + (rng_a.next_u64() as u128 % (r_ctrl - 3));
        let mut tmp_ops = OpCounter::default();
        let q_div = c_ctrl.scalar_mul(secret, &g_ctrl, &mut tmp_ops);
        let a = solve_hecdlp_g5_r4(
            SolverArm::R4L3BiGraySgeBw8Ic,
            &c_ctrl,
            &g_ctrl,
            &q_div,
            r_ctrl,
            1000 + pair_idx * 2,
        );
        let b = solve_hecdlp_g5_r4(
            SolverArm::R4L3BiGraySgeBw8Ic,
            &c_ctrl,
            &g_ctrl,
            &q_div,
            r_ctrl,
            1001 + pair_idx * 2,
        );
        assert!(a.verified && b.verified);
        assert_eq!(a.recovered, Some(secret));
        assert_eq!(b.recovered, Some(secret));
        acct.disjoint_control_solves += 2;
        aa_ratios.push(a.total_ops.fpm() as f64 / b.total_ops.fpm() as f64);
    }
    let aa_mean_ratio = aa_ratios.iter().sum::<f64>() / aa_ratios.len() as f64;

    // Identical-seed exact deterministic replay control
    let mut tmp_ops = OpCounter::default();
    let rep_sec = 2 + ((r_ctrl / 9) % (r_ctrl - 3));
    let q_rep = c_ctrl.scalar_mul(rep_sec, &g_ctrl, &mut tmp_ops);
    let r1 = solve_hecdlp_g5_r4(
        SolverArm::R4L3BiGraySgeBw8Ic,
        &c_ctrl,
        &g_ctrl,
        &q_rep,
        r_ctrl,
        7777,
    );
    let r2 = solve_hecdlp_g5_r4(
        SolverArm::R4L3BiGraySgeBw8Ic,
        &c_ctrl,
        &g_ctrl,
        &q_rep,
        r_ctrl,
        7777,
    );
    assert!(r1.verified && r2.verified && r1.total_ops.fpm() == r2.total_ops.fpm());
    acct.disjoint_control_solves += 2;
    let replay_exact = r1.recovered == r2.recovered
        && r1.total_ops.fpm() == r2.total_ops.fpm()
        && r1.rel_ops.fpm() == r2.rel_ops.fpm()
        && r1.la_ops.fpm() == r2.la_ops.fpm()
        && r1.seq_spmv_passes == r2.seq_spmv_passes;

    // 10 Negative / Special-Curve Controls
    let mut neg_rejected = 0u64;
    if assert_nonspecial_elliptic_or_cubic(257, 0, 5).is_err() {
        neg_rejected += 1;
    }
    if assert_nonspecial_elliptic_or_cubic(257, 5, 0).is_err() {
        neg_rejected += 1;
    }
    let mut iso = [0u64; 12];
    iso[0] = 1;
    iso[11] = 1;
    if HyperCurve5::new(257, &iso)
        .map(|c| assert_ordinary_nonspecial_curve(&c, None, None).is_err())
        .unwrap_or(true)
    {
        neg_rejected += 1;
    }
    let mut odd_s = [0u64; 12];
    odd_s[1] = 3;
    odd_s[3] = 5;
    odd_s[5] = 7;
    odd_s[7] = 11;
    odd_s[9] = 13;
    odd_s[11] = 1;
    if HyperCurve5::new(257, &odd_s)
        .map(|c| assert_ordinary_nonspecial_curve(&c, None, None).is_err())
        .unwrap_or(true)
    {
        neg_rejected += 1;
    }
    let mut sing = [0u64; 12];
    sing[11] = 1;
    sing[10] = 255;
    sing[9] = 1;
    if HyperCurve5::new(257, &sing)
        .map(|c| assert_ordinary_nonspecial_curve(&c, None, None).is_err())
        .unwrap_or(true)
    {
        neg_rejected += 1;
    }
    let (c_ord, _) = sample_ordinary_nonspecial_curve(257, 1).unwrap();
    if assert_ordinary_nonspecial_curve(&c_ord, None, Some(257)).is_err() {
        neg_rejected += 1;
    }
    if assert_ordinary_nonspecial_curve(&c_ord, None, Some(5)).is_err() {
        neg_rejected += 1;
    }
    let o_comp = solve_hecdlp_g5_r4(
        SolverArm::R4L3BiGraySgeBw8Ic,
        &c_ctrl,
        &g_ctrl,
        &q_rep,
        21,
        1,
    );
    if !o_comp.verified && o_comp.capped_or_exhausted {
        neg_rejected += 1;
    }
    let o_wrong_r = solve_hecdlp_g5_r4(
        SolverArm::R4L3BiGraySgeBw8Ic,
        &c_ctrl,
        &g_ctrl,
        &q_rep,
        1009,
        1,
    );
    if !o_wrong_r.verified && o_wrong_r.capped_or_exhausted {
        neg_rejected += 1;
    }
    let o_zero_g = solve_hecdlp_g5_r4(
        SolverArm::R4L3BiGraySgeBw8Ic,
        &c_ctrl,
        &Div5::ZERO,
        &q_rep,
        r_ctrl,
        1,
    );
    if !o_zero_g.verified && o_zero_g.capped_or_exhausted {
        neg_rejected += 1;
    }
    assert_eq!(neg_rejected, 10);

    let total_disjoint = acct.disjoint_known_order_solves
        + acct.disjoint_order_free_solves
        + acct.disjoint_control_solves;

    let json = format!(
        concat!(
            "{{\n",
            "  \"campaign\": \"hecdlp_pure_ic_r4_g5_20261210\",\n",
            "  \"genus\": 5,\n",
            "  \"pure_ic_only\": true,\n",
            "  \"curve_filter\": \"ordinary_nonspecial_hw_rank5_j_ne_0_1728\",\n",
            "  \"solve_accounting\": {{\n",
            "    \"disjoint_known_order_solves\": {},\n",
            "    \"disjoint_order_free_solves\": {},\n",
            "    \"disjoint_control_solves\": {},\n",
            "    \"total_disjoint_dlp_solves\": {},\n",
            "    \"non_dlp_benchmark_runs\": {}\n",
            "  }},\n",
            "  \"suite1_ordinary_ladder\": [\n{}\n  ],\n",
            "  \"suite2_r4_l1_pellet_and_scaled_ntt\": {{\n",
            "    \"r4_l1a_pellet_prefilter\": [\n{}\n    ],\n",
            "    \"r4_l1b_scaled_ntt_crossover\": [\n{}\n    ]\n",
            "  }},\n",
            "  \"suite3_r4_l2_phi5_adjoint_ladder\": [\n{}\n  ],\n",
            "  \"suite4_r4_l3_l4_sge_bw8_la_head_to_head\": [\n{}\n  ],\n",
            "  \"suite5_r4_l4_order_free_multi_target_k32\": [\n{}\n  ],\n",
            "  \"suite6_controls\": {{\n",
            "    \"aa_p\": 257,\n",
            "    \"aa_pairs\": 5,\n",
            "    \"aa_mean_fpm_ratio\": {},\n",
            "    \"identical_seed_exact_replay\": {},\n",
            "    \"replay_fpm\": {},\n",
            "    \"negative_controls_total\": 10,\n",
            "    \"negative_controls_rejected\": {}\n",
            "  }}\n",
            "}}\n"
        ),
        acct.disjoint_known_order_solves,
        acct.disjoint_order_free_solves,
        acct.disjoint_control_solves,
        total_disjoint,
        acct.non_dlp_benchmark_runs,
        s1_entries.join(",\n"),
        s2a_entries.join(",\n"),
        s2b_entries.join(",\n"),
        s3_entries.join(",\n"),
        s4_entries.join(",\n"),
        s5_entries.join(",\n"),
        fmt_f64(aa_mean_ratio),
        replay_exact,
        r1.total_ops.fpm(),
        neg_rejected,
    );

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output dir");
        }
    }
    fs::write(&out_path, json).expect("write campaign json");
    eprintln!(
        "Done in {:.2}s -> {} (disjoint DLP solves: {} = {} known + {} order-free + {} control; {} non-DLP runs)",
        t_start.elapsed().as_secs_f64(),
        out_path.display(),
        total_disjoint,
        acct.disjoint_known_order_solves,
        acct.disjoint_order_free_solves,
        acct.disjoint_control_solves,
        acct.non_dlp_benchmark_runs
    );
}
