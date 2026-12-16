//! Round-4 Pure Index-Calculus Genus-8 (`g = 8`) 6-Track Frontier Campaign Runner.
//!
//! Emits deterministic timestamp-free JSON receipt `receipts/r4_genus8_campaign.json`
//! (or custom `--out <path>` for 0-byte bitwise replay verification).
//! Strictly pure index calculus on general ordinary non-special genus-8 curves
//! (`j != 0, 1728`, `Aut = {+-1}`, Cartier-Manin rank `8`, `|B| < 0.5 * sqrt(r)`).

use std::env;
use std::fs;
use std::path::PathBuf;

use hecdlp_pure_ic_r4_g8_20261210::bernstein_tree::{
    bernstein_batch_split_odd, FactorBaseProductTree,
};
use hecdlp_pure_ic_r4_g8_20261210::bi_gray_sge::{unimodular_markowitz_sge, BiGrayEvenSieve};
use hecdlp_pure_ic_r4_g8_20261210::bigint::{Prng, U256};
use hecdlp_pure_ic_r4_g8_20261210::block_wiedemann::solve_right_nullvector_block_wiedemann;
use hecdlp_pure_ic_r4_g8_20261210::block_wiedemann_r4::solve_bw_delayed_const;
use hecdlp_pure_ic_r4_g8_20261210::curve::{
    validate_non_special_elliptic_j, validate_subgroup, Curve8, Div8, DEG_F, GENUS,
};
use hecdlp_pure_ic_r4_g8_20261210::even_gray_sieve::EvenGrayCodeSieve;
use hecdlp_pure_ic_r4_g8_20261210::field::{Fp, Poly};
use hecdlp_pure_ic_r4_g8_20261210::gray_sieve::GrayCodeSieve;
use hecdlp_pure_ic_r4_g8_20261210::linalg::{
    normalize_int_row, peel_2core_and_contract, solve_right_nullvector_u256, IntRow,
};
use hecdlp_pure_ic_r4_g8_20261210::ntt_tree::{
    ntt_batch_split_odd, schoolbook_batch_split_odd, NttFactorBaseProduct,
};
use hecdlp_pure_ic_r4_g8_20261210::order::sample_ordinary_general_with_r;
use hecdlp_pure_ic_r4_g8_20261210::pade_even::EvenModel8;
use hecdlp_pure_ic_r4_g8_20261210::pellet_ntt::{
    pellet_frob_batch_split_odd, pellet_is_fully_split_monic, scaled_ntt_batch_split_odd,
    PelletPrefilterStats, ScaledNttProductTree,
};
use hecdlp_pure_ic_r4_g8_20261210::phi8_adjoint_r4::{
    run_phi8_r4_multi_pencil_census, solve_phi8_r4_dlp,
};
use hecdlp_pure_ic_r4_g8_20261210::phi8_octic::{
    certify_octic_prime_subgroup, KhuriMakdisiOctic, PlaneOctic8,
};
use hecdlp_pure_ic_r4_g8_20261210::solvers::{
    solve_r4_jacobian_logarithm, solve_r4_order_free_multi_target, R4SolverMethod,
};
use hecdlp_pure_ic_r4_g8_20261210::splitting::{
    FactorBase1, QuadPlace, SplitDecomposition, SplitMode,
};

fn median_u64(vals: &[u64]) -> u64 {
    let mut s = vals.to_vec();
    s.sort_unstable();
    s[s.len() / 2]
}

fn median_f64(vals: &[f64]) -> f64 {
    let mut s = vals.to_vec();
    s.sort_by(|a, b| a.total_cmp(b));
    s[s.len() / 2]
}

fn sample_prime_subgroup_instance(
    curve: &Curve8,
    r: U256,
    cof: U256,
    seed: u64,
) -> (Div8, Div8, U256) {
    let mut rng = Prng::new(seed ^ 0x1A57_8000);
    let d1 = loop {
        let cand = curve.mul_u256_rtl(curve.random_divisor_counted(&mut rng), cof);
        if !cand.is_identity() && curve.mul_u256_rtl(cand, r).is_identity() {
            break cand;
        }
    };
    let secret = rng.next_nonzero_u256_below(r);
    let d2 = curve.mul_u256_rtl(d1, secret);
    (d1, d2, secret)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = PathBuf::from("receipts/r4_genus8_campaign.json");
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else {
            i += 1;
        }
    }

    let mut disjoint_known_order_solves: usize = 0;
    let mut disjoint_order_free_solves: usize = 0;
    let mut disjoint_control_solves: usize = 0;
    let mut non_dlp_benchmark_runs: usize = 0;

    // ============================================================================================
    // Track 1: Multi-Rung General Ordinary Hyperelliptic Ladder (IC-vs-IC vs Frozen-R3 Champions)
    // ============================================================================================
    eprintln!("[Track 1] Multi-rung hyperelliptic ladder p in {{23, 31, 43, 59, 71}}...");
    let ladder_specs: [(u64, u64, u32, usize); 5] = [
        (23, 0x2026_1208 ^ 23, 22, 5),
        (31, 0x2026_1208 ^ 31, 24, 5),
        (43, 0x2026_1208 ^ 43, 28, 5),
        (59, 0x2026_1208 ^ 59, 32, 5),
        (71, 0x2026_1208 ^ 71, 34, 5),
    ];
    let track1_arms = [
        R4SolverMethod::FrozenR3OddGrayBw4Dcap3,
        R4SolverMethod::FrozenR3EvenGrayBw4Dcap3,
        R4SolverMethod::R4L3BiGrayBw4Dcap3,
        R4SolverMethod::R4L4OddGraySgeBw8ZeroWalk,
        R4SolverMethod::R4L4BiGraySgeBw8ZeroWalk,
    ];

    // Cache sampled curves for Track 5 reuse
    let mut ladder_curves = Vec::new();
    let mut track1_json_rungs = Vec::new();

    for &(p, cseed, min_bits, n_seeds) in &ladder_specs {
        let (curve, ord) = sample_ordinary_general_with_r(p, cseed, min_bits);
        let r = ord.prime_subgroup_r;
        let cof = ord.cofactor_h;
        let fb = FactorBase1::build(&curve);
        let fb_ratio = (fb.len() as f64) / r.to_f64().sqrt();
        eprintln!(
            "  p={p}: #J={} ({}b), r={} ({}b), |FB|={}, |FB|/sqrt(r)={:.6}",
            ord.order.to_dec_string(),
            ord.order.bits(),
            r.to_dec_string(),
            r.bits(),
            fb.len(),
            fb_ratio
        );

        let mut instances = Vec::with_capacity(n_seeds);
        for s_idx in 0..n_seeds {
            let inst_seed = 0x7100_0000 ^ (p << 16) ^ (s_idx as u64);
            instances.push((
                inst_seed,
                sample_prime_subgroup_instance(&curve, r, cof, inst_seed),
            ));
        }

        let mut arms_json = Vec::new();
        for &arm in &track1_arms {
            let mut tot_v = Vec::new();
            let mut rel_v = Vec::new();
            let mut la_v = Vec::new();
            let mut desc_v = Vec::new();
            let mut pass_v = Vec::new();
            let mut gops_v = Vec::new();
            let mut shrink_v = Vec::new();
            let mut solved = 0usize;

            for &(inst_seed, (d1, d2, d_sec)) in &instances {
                let rec = solve_r4_jacobian_logarithm(&curve, d1, d2, r, arm, inst_seed ^ 0xA5A5)
                    .unwrap_or_else(|e| panic!("Track 1 p={p} {} failed: {e}", arm.label()));
                assert!(rec.verified_on_jac && rec.d_hat == d_sec);
                solved += 1;
                disjoint_known_order_solves += 1;
                tot_v.push(rec.total_ops.fpm());
                rel_v.push(rec.relation_ops.fpm());
                la_v.push(rec.la_ops.fpm());
                desc_v.push(rec.descent_ops.fpm());
                pass_v.push(rec.sequential_spmv_passes);
                gops_v.push(rec.group_ops);
                shrink_v.push(rec.sge_stats.map(|s| s.shrink_ratio_pct).unwrap_or(0.0));
            }
            let med_tot = median_u64(&tot_v);
            let med_rel = median_u64(&rel_v);
            let med_la = median_u64(&la_v);
            let med_desc = median_u64(&desc_v);
            let med_pass = median_u64(&pass_v);
            let med_gops = median_u64(&gops_v);
            let med_shrink = median_f64(&shrink_v);
            eprintln!(
                "    {:32} {solved}/{n_seeds} tot={med_tot:>10} rel={med_rel:>10} la={med_la:>8} desc={med_desc:>9} passes={med_pass:>3} gops={med_gops:>3} sge={med_shrink:.1}%",
                arm.label()
            );
            arms_json.push(format!(
                concat!(
                    "        {{\n",
                    "          \"arm\": \"{}\",\n",
                    "          \"seeds\": {},\n",
                    "          \"solved\": {},\n",
                    "          \"median_total_fpm\": {},\n",
                    "          \"median_relation_fpm\": {},\n",
                    "          \"median_la_fpm\": {},\n",
                    "          \"median_descent_fpm\": {},\n",
                    "          \"median_spmv_passes\": {},\n",
                    "          \"median_group_ops\": {},\n",
                    "          \"median_sge_shrink_pct\": {:.2}\n",
                    "        }}"
                ),
                arm.label(),
                n_seeds,
                solved,
                med_tot,
                med_rel,
                med_la,
                med_desc,
                med_pass,
                med_gops,
                med_shrink
            ));
        }

        track1_json_rungs.push(format!(
            concat!(
                "    {{\n",
                "      \"p\": {},\n",
                "      \"jac_order\": \"{}\",\n",
                "      \"jac_bits\": {},\n",
                "      \"r\": \"{}\",\n",
                "      \"r_bits\": {},\n",
                "      \"cm_rank\": 8,\n",
                "      \"fb_size\": {},\n",
                "      \"fb_over_sqrt_r\": {:.6},\n",
                "      \"arms\": [\n{}\n      ]\n",
                "    }}"
            ),
            p,
            ord.order.to_dec_string(),
            ord.order.bits(),
            r.to_dec_string(),
            r.bits(),
            fb.len(),
            fb_ratio,
            arms_json.join(",\n")
        ));
        ladder_curves.push((p, curve, ord));
    }

    // ============================================================================================
    // Track 2: R4-L1 Pellet-Stickelberger Prefilter (deg 5..8) + Scaled NTT Tree (|B|=1024..4096)
    // ============================================================================================
    eprintln!("[Track 2A] Pellet-Stickelberger deg 5..8 discriminant-parity prefilter...");
    let mut track2a_json = Vec::new();
    for &p in &[257u64, 1009, 4099] {
        let k = Fp::new(p);
        for &deg in &[5usize, 6, 7, 8] {
            let mut rng = Prng::new(0x2A00_0000 ^ (p << 8) ^ (deg as u64));
            let n_cands = 512usize;
            let mut polys = Vec::with_capacity(n_cands);
            for _ in 0..n_cands {
                let mut c = vec![0u64; deg + 1];
                for slot in c.iter_mut().take(deg) {
                    *slot = rng.next_u64() % p;
                }
                c[deg] = 1;
                polys.push(Poly::from_slice(&c));
            }
            // Baseline: direct Frobenius full-splitting test (including multiplicity!)
            let ops_b0 = k.ops();
            let mut base_splits = 0usize;
            for u in &polys {
                let xp = k.poly_pow_mod(Poly::X, p, u);
                let diff = k.poly_sub(&xp, &Poly::X);
                if diff.is_zero() {
                    base_splits += 1;
                } else {
                    let g = k.poly_gcd(&diff, u);
                    if g.deg() > 0 {
                        let mut rem = *u;
                        while rem.deg() > 0 {
                            let gg = k.poly_gcd(&g, &rem);
                            if gg.deg() == 0 {
                                break;
                            }
                            let (q, _) = k.poly_div_rem(&rem, &gg);
                            rem = q;
                        }
                        if rem.deg() == 0 {
                            base_splits += 1;
                        }
                    }
                }
            }
            let base_fpm = k.ops().delta_since(ops_b0).fpm();

            // R4-L1a: Division-free Pellet-Stickelberger + symmetric-squaring addition-chain Frobenius
            let ops_p0 = k.ops();
            let mut st = PelletPrefilterStats::default();
            let mut pellet_splits = 0usize;
            for u in &polys {
                let (ok, _) = pellet_is_fully_split_monic(&k, u, &mut st);
                if ok {
                    pellet_splits += 1;
                }
            }
            let pellet_delta = k.ops().delta_since(ops_p0);
            let pellet_fpm = pellet_delta.fpm();
            assert_eq!(
                pellet_splits, base_splits,
                "Pellet parity mismatch p={p} deg={deg}"
            );
            let reject_pct = 100.0 * (st.rejected_by_pellet as f64) / (n_cands as f64);
            let speedup = (base_fpm as f64) / (pellet_fpm.max(1) as f64);
            non_dlp_benchmark_runs += 1;
            eprintln!(
                "  p={p:>4} deg={deg}: rejected={}/{} ({reject_pct:.1}%), base_fpm={base_fpm}, pellet_fpm={pellet_fpm}, speedup={speedup:.3}x",
                st.rejected_by_pellet, n_cands
            );
            track2a_json.push(format!(
                concat!(
                    "      {{\n",
                    "        \"p\": {},\n",
                    "        \"deg\": {},\n",
                    "        \"candidates\": {},\n",
                    "        \"rejected_by_pellet\": {},\n",
                    "        \"reject_pct\": {:.2},\n",
                    "        \"splits_found\": {},\n",
                    "        \"baseline_frob_fpm\": {},\n",
                    "        \"pellet_addchain_fpm\": {},\n",
                    "        \"fpm_speedup\": {:.3}\n",
                    "      }}"
                ),
                p,
                deg,
                n_cands,
                st.rejected_by_pellet,
                reject_pct,
                pellet_splits,
                base_fpm,
                pellet_fpm,
                speedup
            ));
        }
    }

    eprintln!("[Track 2B] Scaled 2/3-prime Cyclic NTT Remainder Tree (|B| ~ 1024, 2048, 4096)...");
    let mut track2b_json = Vec::new();
    for &p in &[2053u64, 4099, 8209] {
        let curve = Curve8::sample_general_ordinary(p, 0x2B00_0000 ^ p);
        let fb = FactorBase1::build(&curve);
        let mut rng = Prng::new(0x2B55_0000 ^ p);
        let max_m = 1024usize;
        let mut all_divs = Vec::with_capacity(max_m);
        for _ in 0..max_m {
            let d = curve.random_divisor_counted(&mut rng);
            let (u, v) = curve.unpack(&d);
            all_divs.push((u, v));
        }

        let kar_tree = FactorBaseProductTree::build_odd_full(&curve, &fb);
        let r3_ntt_tree = NttFactorBaseProduct::build_odd_full(&curve, &fb);
        let r4_ntt_tree = ScaledNttProductTree::build_odd_full(&curve, &fb, max_m);

        for &m in &[256usize, 512, 1024] {
            let divs = &all_divs[..m];

            let o0 = curve.k.ops();
            let res_sb = schoolbook_batch_split_odd(
                &curve,
                &fb,
                &kar_tree.p_fb,
                divs,
                true,
                &mut Prng::new(101),
            );
            let fpm_sb = curve.k.ops().delta_since(o0).fpm() as f64 / (m as f64);

            let o1 = curve.k.ops();
            let res_kar =
                bernstein_batch_split_odd(&curve, &fb, &kar_tree, divs, true, &mut Prng::new(101));
            let fpm_kar = curve.k.ops().delta_since(o1).fpm() as f64 / (m as f64);

            let o2 = curve.k.ops();
            let res_r3 =
                ntt_batch_split_odd(&curve, &fb, &r3_ntt_tree, divs, true, &mut Prng::new(101));
            let fpm_r3 = curve.k.ops().delta_since(o2).fpm() as f64 / (m as f64);

            let (res_r4, ops_r4) = scaled_ntt_batch_split_odd(
                &curve,
                &fb,
                &r4_ntt_tree,
                divs,
                true,
                &mut Prng::new(101),
            );
            let fpm_r4 = ops_r4.fpm() as f64 / (m as f64);

            let mut pstats = PelletPrefilterStats::default();
            let (res_pel, ops_pel) = pellet_frob_batch_split_odd(
                &curve,
                &fb,
                fb.len(),
                divs,
                &mut Prng::new(101),
                &mut pstats,
            );
            let fpm_pel = ops_pel.fpm() as f64 / (m as f64);

            let mut parity = 0usize;
            for j in 0..m {
                if res_r4[j].0 == res_sb[j].0
                    && res_r4[j].0 == res_kar[j].0
                    && res_r4[j].0 == res_r3[j].0
                    && res_r4[j].0 == res_pel[j].0
                {
                    parity += 1;
                }
            }
            assert_eq!(parity, m, "5-way NTT parity mismatch at p={p} M={m}");
            let vs_sb = fpm_sb / fpm_r4;
            let vs_kar = fpm_kar / fpm_r4;
            let vs_r3 = fpm_r3 / fpm_r4;
            non_dlp_benchmark_runs += 1;
            eprintln!(
                "  p={p:>4} (|FB|={:>4}) M={m:>4}: SB={fpm_sb:>8.1} Kar={fpm_kar:>7.1} R3-NTT={fpm_r3:>7.1} R4-NTT={fpm_r4:>7.1} PelletFrob={fpm_pel:>6.1} | vs_SB={vs_sb:.3}x vs_Kar={vs_kar:.3}x vs_R3={vs_r3:.3}x parity={parity}/{m}",
                fb.len()
            );
            track2b_json.push(format!(
                concat!(
                    "      {{\n",
                    "        \"p\": {},\n",
                    "        \"fb_size\": {},\n",
                    "        \"batch_m\": {},\n",
                    "        \"schoolbook_fpm_per_cand\": {:.1},\n",
                    "        \"karatsuba_fpm_per_cand\": {:.1},\n",
                    "        \"r3_ntt_fpm_per_cand\": {:.1},\n",
                    "        \"r4_cyclic_ntt_fpm_per_cand\": {:.1},\n",
                    "        \"r4_pellet_frob_fpm_per_cand\": {:.1},\n",
                    "        \"r4_ntt_vs_schoolbook\": {:.3},\n",
                    "        \"r4_ntt_vs_karatsuba\": {:.3},\n",
                    "        \"r4_ntt_vs_r3_ntt\": {:.3},\n",
                    "        \"parity_matches\": {},\n",
                    "        \"pellet_quad4_aborts\": {}\n",
                    "      }}"
                ),
                p,
                fb.len(),
                m,
                fpm_sb,
                fpm_kar,
                fpm_r3,
                fpm_r4,
                fpm_pel,
                vs_sb,
                vs_kar,
                vs_r3,
                parity,
                pstats.rejected_quad4_by_pellet
            ));
        }
    }

    // ============================================================================================
    // Track 3: R4-L3 2D Bi-Gray Split-Even Sieve Microbench vs OddGray & EvenGray
    // ============================================================================================
    eprintln!(
        "[Track 3] 2D Bi-Gray Split-Even Sieve microbench p in {{23, 31, 43, 59, 71, 101}}..."
    );
    let mut track3_json = Vec::new();
    for &p in &[23u64, 31, 43, 59, 71, 101] {
        let curve = if let Some((_, c, _)) = ladder_curves.iter().find(|(lp, _, _)| *lp == p) {
            c.clone()
        } else {
            Curve8::sample_general_ordinary(p, 0x2026_1208 ^ p)
        };
        let fb = FactorBase1::build(&curve);
        let even = EvenModel8::build(&curve, &fb).expect("even model track 3");
        let affine: Vec<usize> = (0..fb.len())
            .filter(|&idx| idx != even.p0_fb_idx && even.fb_even_xy[idx].is_some())
            .collect();
        let nb_len = affine.len().saturating_sub(GENUS);
        let (min_d8, min_d9): (u16, u16) = if fb.len() <= 14 {
            (0, 5)
        } else if fb.len() <= 16 {
            (1, 5)
        } else if nb_len >= 14 {
            (3, 5)
        } else {
            (2, 4)
        };

        let mut rng_t = Prng::new(0x3333_0000 ^ p);
        let mut tuples = Vec::new();
        let mut seen = std::collections::HashSet::new();
        for _ in 0..2000 {
            if tuples.len() >= 24 {
                break;
            }
            let mut idxs = [0usize; GENUS];
            let mut c = 0;
            while c < GENUS {
                let cand = affine[(rng_t.next_u64() as usize) % affine.len()];
                if !idxs[..c].contains(&cand) {
                    idxs[c] = cand;
                    c += 1;
                }
            }
            idxs.sort_unstable();
            if seen.insert(idxs) {
                tuples.push(idxs);
            }
        }

        // OddGray
        let mut odd_s = GrayCodeSieve::new(p, fb.len());
        let mut odd_out: Vec<SplitDecomposition> = Vec::new();
        let mut r_odd = Prng::new(11);
        let o0 = curve.k.ops();
        for t in &tuples {
            odd_s.sweep_odd_tuple(&curve, &fb, t, min_d9, 256, &mut r_odd, &mut odd_out);
        }
        let odd_fpm = curve.k.ops().delta_since(o0).fpm();
        let odd_fpm_per_rel = (odd_fpm as f64) / (odd_out.len().max(1) as f64);

        // EvenGray (R3)
        let mut ev_s = EvenGrayCodeSieve::new(p, fb.len());
        let mut ev_out: Vec<SplitDecomposition> = Vec::new();
        let mut r_ev = Prng::new(11);
        let o1 = curve.k.ops();
        for t in &tuples {
            ev_s.sweep_even_tuple(&curve, &fb, &even, t, min_d8, 256, &mut r_ev, &mut ev_out);
        }
        let ev_fpm = curve.k.ops().delta_since(o1).fpm();
        let ev_fpm_per_rel = (ev_fpm as f64) / (ev_out.len().max(1) as f64);

        // 2D Bi-Gray (R4-L3)
        let mut bi_s = BiGrayEvenSieve::new(p, fb.len());
        let mut bi_out: Vec<SplitDecomposition> = Vec::new();
        let mut r_bi = Prng::new(11);
        let o2 = curve.k.ops();
        for t in &tuples {
            bi_s.sweep_2d_tuple(
                &curve,
                &fb,
                &even,
                t,
                min_d8,
                min_d9,
                256,
                &mut r_bi,
                &mut bi_out,
            );
        }
        let bi_fpm = curve.k.ops().delta_since(o2).fpm();
        let bi_fpm_per_rel = (bi_fpm as f64) / (bi_out.len().max(1) as f64);
        let bi_fmul_per_fb = ((bi_s.stats.setup_fmul + bi_s.stats.step_fmul) as f64)
            / (bi_s.stats.fb_updates.max(1) as f64);
        assert_eq!(bi_s.stats.step_fmul, 0);
        non_dlp_benchmark_runs += 1;

        eprintln!(
            "  p={p:>3} (|FB|={:>2}): Odd={:>3} ({odd_fpm_per_rel:>7.1}/rel) Even={:>3} ({ev_fpm_per_rel:>7.1}/rel) BiGray={:>3} [d8={}, d9={}, pel_abort={}, fmul/FB={bi_fmul_per_fb:.4}] ({bi_fpm_per_rel:>7.1}/rel)",
            fb.len(),
            odd_out.len(),
            ev_out.len(),
            bi_out.len(),
            bi_s.stats.deg8_relations,
            bi_s.stats.deg9_relations,
            bi_s.stats.pellet_quad4_aborts
        );
        track3_json.push(format!(
            concat!(
                "    {{\n",
                "      \"p\": {},\n",
                "      \"fb_size\": {},\n",
                "      \"tuples_swept\": 24,\n",
                "      \"odd_gray_rels\": {},\n",
                "      \"odd_gray_fpm_per_rel\": {:.1},\n",
                "      \"even_gray_rels\": {},\n",
                "      \"even_gray_fpm_per_rel\": {:.1},\n",
                "      \"bi_gray_rels\": {},\n",
                "      \"bi_gray_deg8_rels\": {},\n",
                "      \"bi_gray_deg9_rels\": {},\n",
                "      \"bi_gray_step_fmul\": {},\n",
                "      \"bi_gray_fmul_per_fb\": {:.4},\n",
                "      \"bi_gray_pellet_quad4_aborts\": {},\n",
                "      \"bi_gray_fpm_per_rel\": {:.1}\n",
                "    }}"
            ),
            p,
            fb.len(),
            odd_out.len(),
            odd_fpm_per_rel,
            ev_out.len(),
            ev_fpm_per_rel,
            bi_out.len(),
            bi_s.stats.deg8_relations,
            bi_s.stats.deg9_relations,
            bi_s.stats.step_fmul,
            bi_fmul_per_fb,
            bi_s.stats.pellet_quad4_aborts,
            bi_fpm_per_rel
        ));
    }

    // ============================================================================================
    // Track 4: R4-L2 Phi_8 Multi-Pencil Geometric Census + Scaled Live J(D'_8) DLPs (p=73..251!)
    // ============================================================================================
    eprintln!("[Track 4A] Phi_8 multi-pencil geometric census p in {{73, 101, 127, 151, 199, 251, 509}}...");
    let mut track4a_json = Vec::new();
    let mut track4b_json = Vec::new();
    let phi8_primes: [(u64, usize, bool, usize, bool); 7] = [
        // (p, min_smooth, run_live_dlp, known_seeds, also_order_free)
        (73, 96, true, 2, true),
        (101, 96, true, 2, true),
        (127, 96, true, 2, true),
        (151, 96, true, 2, false),
        (199, 96, true, 2, false),
        (251, 96, true, 1, false),
        (509, 96, false, 0, false),
    ];

    // Also save p=73 octic for Track 5 BW8 ablation if needed
    for &(p, min_sm, run_dlp, n_known, run_of) in &phi8_primes {
        let (octic, cert) = PlaneOctic8::sample_certified(p, 0x5018_0000 ^ p, min_sm)
            .unwrap_or_else(|e| panic!("Phi_8 cert p={p} failed: {e}"));
        assert_eq!(cert.geometric_genus, 8);
        assert_eq!(cert.certified_ordinary_nodes, 13);
        assert_eq!(cert.extra_singularities_over_fbar, 0);

        let census = run_phi8_r4_multi_pencil_census(&octic, 300, 16);
        non_dlp_benchmark_runs += 1;
        eprintln!(
            "  p={p:>3} (sm={:>3}): AdjQ4_deg5={} (4hit={}, fpm={}) Node6={} (fpm={}) Conic5={} (4hit={}) NodalCubic8={} (verified={}/{}) vs Diem8={} (fpm={})",
            census.smooth_pts,
            census.adj_q4_deg5_anchored_splits,
            census.adj_q4_4hit_fibers,
            census.adj_q4_scan_fpm,
            census.node_line_deg6_splits,
            census.node_line_scan_fpm,
            census.conic5_deg6_splits,
            census.conic5_4hit_fibers,
            census.nodal_cubic_deg8_splits,
            census.nodal_cubics_param_verified,
            census.nodal_cubics_scanned,
            census.diem_deg8_splits,
            census.diem_deg8_scan_fpm
        );
        track4a_json.push(format!(
            concat!(
                "      {{\n",
                "        \"p\": {},\n",
                "        \"smooth_pts\": {},\n",
                "        \"certified_nodes\": {},\n",
                "        \"extra_singularities\": {},\n",
                "        \"adj_q4_deg5_anchored_splits\": {},\n",
                "        \"adj_q4_4hit_fibers\": {},\n",
                "        \"adj_q4_scan_fpm\": {},\n",
                "        \"node_line_deg6_splits\": {},\n",
                "        \"node_line_4hit_fibers\": {},\n",
                "        \"node_line_scan_fpm\": {},\n",
                "        \"conics_scanned\": {},\n",
                "        \"conic5_deg6_splits\": {},\n",
                "        \"conic5_4hit_fibers\": {},\n",
                "        \"conic5_scan_fpm\": {},\n",
                "        \"nodal_cubics_scanned\": {},\n",
                "        \"nodal_cubics_param_verified\": {},\n",
                "        \"nodal_cubic_deg8_splits\": {},\n",
                "        \"nodal_cubic_6hit_fibers\": {},\n",
                "        \"nodal_cubic_scan_fpm\": {},\n",
                "        \"diem_deg8_splits\": {},\n",
                "        \"diem_deg8_scan_fpm\": {}\n",
                "      }}"
            ),
            p,
            census.smooth_pts,
            cert.certified_ordinary_nodes,
            cert.extra_singularities_over_fbar,
            census.adj_q4_deg5_anchored_splits,
            census.adj_q4_4hit_fibers,
            census.adj_q4_scan_fpm,
            census.node_line_deg6_splits,
            census.node_line_4hit_fibers,
            census.node_line_scan_fpm,
            census.conics_scanned,
            census.conic5_deg6_splits,
            census.conic5_4hit_fibers,
            census.conic5_scan_fpm,
            census.nodal_cubics_scanned,
            census.nodal_cubics_param_verified,
            census.nodal_cubic_deg8_splits,
            census.nodal_cubic_6hit_fibers,
            census.nodal_cubic_scan_fpm,
            census.diem_deg8_splits,
            census.diem_deg8_scan_fpm
        ));

        if run_dlp {
            let km = KhuriMakdisiOctic::build(&octic)
                .unwrap_or_else(|e| panic!("KM build p={p} failed: {e}"));
            let (d1, r, ord_raw) = certify_octic_prime_subgroup(&octic, &km, 0xC000_0000 ^ p)
                .unwrap_or_else(|e| panic!("Phi_8 certify subgroup p={p} failed: {e}"));
            eprintln!(
                "  [Track 4B] Live J(D'_8)(F_{p}): ord_raw={} ({}b), prime r={} ({}b)",
                ord_raw.to_dec_string(),
                ord_raw.bits(),
                r.to_dec_string(),
                r.bits()
            );

            for s_idx in 0..n_known {
                let sseed = 0x5040_0000 ^ (p << 8) ^ (s_idx as u64);
                let mut r_sec = Prng::new(sseed ^ 0x9999);
                let d_sec = r_sec.next_nonzero_u256_below(r);
                let d2 = km.mul_u256(&octic.k, &d1, d_sec);
                let rec = solve_phi8_r4_dlp(&octic, &km, &d1, &d2, Some(r), sseed)
                    .unwrap_or_else(|e| panic!("Phi_8 R4 known DLP p={p} s={s_idx} failed: {e}"));
                assert!(rec.verified_on_jac_d8 && rec.d_hat == d_sec);
                disjoint_known_order_solves += 1;
                eprintln!(
                    "    Known p={p} s={s_idx}: r={}b, sge {}->{} ({:.1}%), bw(b={}) passes={}, tot={}, rel={}, la={}, desc={}",
                    r.bits(),
                    rec.sge_stats.cols_after_2core,
                    rec.sge_stats.cols_after_sge,
                    rec.sge_stats.shrink_ratio_pct,
                    rec.bw_block_size,
                    rec.bw_spmv_passes,
                    rec.total_fpm,
                    rec.relation_fpm,
                    rec.la_fpm,
                    rec.descent_fpm
                );
                track4b_json.push(format!(
                    concat!(
                        "      {{\n",
                        "        \"p\": {},\n",
                        "        \"seed\": {},\n",
                        "        \"order_provided\": true,\n",
                        "        \"ord_raw\": \"{}\",\n",
                        "        \"r\": \"{}\",\n",
                        "        \"r_bits\": {},\n",
                        "        \"smooth_pts\": {},\n",
                        "        \"node_deg6_rels_used\": {},\n",
                        "        \"adj_quartic_rels_used\": {},\n",
                        "        \"conic5_deg6_rels_verified\": {},\n",
                        "        \"canonical_rels_used\": {},\n",
                        "        \"sge_cols_before\": {},\n",
                        "        \"sge_cols_after\": {},\n",
                        "        \"bw_block_size\": {},\n",
                        "        \"bw_spmv_passes\": {},\n",
                        "        \"total_fpm\": {},\n",
                        "        \"relation_fpm\": {},\n",
                        "        \"la_fpm\": {},\n",
                        "        \"descent_fpm\": {},\n",
                        "        \"verified_on_jac_d8\": true\n",
                        "      }}"
                    ),
                    p,
                    sseed,
                    ord_raw.to_dec_string(),
                    r.to_dec_string(),
                    r.bits(),
                    rec.smooth_pts,
                    rec.node_deg6_rels_used,
                    rec.adj_quartic_rels_used,
                    rec.conic5_deg6_rels_verified,
                    rec.canonical_rels_used,
                    rec.sge_stats.cols_after_2core,
                    rec.sge_stats.cols_after_sge,
                    rec.bw_block_size,
                    rec.bw_spmv_passes,
                    rec.total_fpm,
                    rec.relation_fpm,
                    rec.la_fpm,
                    rec.descent_fpm
                ));
            }

            if run_of {
                let sseed = 0x5040_F000 ^ (p << 8);
                let mut r_sec = Prng::new(sseed ^ 0x7777);
                let d_sec = r_sec.next_nonzero_u256_below(r);
                let d2 = km.mul_u256(&octic.k, &d1, d_sec);
                let rec = solve_phi8_r4_dlp(&octic, &km, &d1, &d2, None, sseed)
                    .unwrap_or_else(|e| panic!("Phi_8 R4 Order-Free DLP p={p} failed: {e}"));
                assert!(rec.verified_on_jac_d8 && rec.d_hat == d_sec && rec.recovered_order == r);
                disjoint_order_free_solves += 1;
                eprintln!(
                    "    Order-Free p={p}: recovered r={} ({}b), tot={}, rel={}, la={}, desc={}",
                    rec.recovered_order.to_dec_string(),
                    rec.recovered_order.bits(),
                    rec.total_fpm,
                    rec.relation_fpm,
                    rec.la_fpm,
                    rec.descent_fpm
                );
                track4b_json.push(format!(
                    concat!(
                        "      {{\n",
                        "        \"p\": {},\n",
                        "        \"seed\": {},\n",
                        "        \"order_provided\": false,\n",
                        "        \"ord_raw\": \"{}\",\n",
                        "        \"r\": \"{}\",\n",
                        "        \"r_bits\": {},\n",
                        "        \"smooth_pts\": {},\n",
                        "        \"node_deg6_rels_used\": {},\n",
                        "        \"adj_quartic_rels_used\": {},\n",
                        "        \"conic5_deg6_rels_verified\": {},\n",
                        "        \"canonical_rels_used\": {},\n",
                        "        \"sge_cols_before\": {},\n",
                        "        \"sge_cols_after\": {},\n",
                        "        \"bw_block_size\": 0,\n",
                        "        \"bw_spmv_passes\": 0,\n",
                        "        \"total_fpm\": {},\n",
                        "        \"relation_fpm\": {},\n",
                        "        \"la_fpm\": {},\n",
                        "        \"descent_fpm\": {},\n",
                        "        \"verified_on_jac_d8\": true\n",
                        "      }}"
                    ),
                    p,
                    sseed,
                    ord_raw.to_dec_string(),
                    r.to_dec_string(),
                    r.bits(),
                    rec.smooth_pts,
                    rec.node_deg6_rels_used,
                    rec.adj_quartic_rels_used,
                    rec.conic5_deg6_rels_verified,
                    rec.canonical_rels_used,
                    rec.sge_stats.cols_after_2core,
                    rec.sge_stats.cols_after_sge,
                    rec.total_fpm,
                    rec.relation_fpm,
                    rec.la_fpm,
                    rec.descent_fpm
                ));
            }
        }
    }

    // ============================================================================================
    // Track 5A: SGE + Delayed-Reduction BW8 vs BW4 vs Frozen-R3 BW4 vs Scalar Wiedemann Ablation
    // ============================================================================================
    eprintln!(
        "[Track 5A] Markowitz SGE + Delayed-Reduction BW8 vs BW4 vs R3-BW4 vs Scalar ablation..."
    );
    let mut track5a_json = Vec::new();
    for (p, curve, ord) in &ladder_curves {
        let p = *p;
        let r = ord.prime_subgroup_r;
        let fb = FactorBase1::build(curve);
        let even = EvenModel8::build(curve, &fb).expect("even track 5a");
        let affine: Vec<usize> = (0..fb.len())
            .filter(|&idx| idx != even.p0_fb_idx && even.fb_even_xy[idx].is_some())
            .collect();
        let nb_len = affine.len().saturating_sub(GENUS);
        let (min_d8, min_d9): (u16, u16) = if fb.len() <= 14 {
            (0, 5)
        } else if fb.len() <= 16 {
            (1, 5)
        } else if nb_len >= 14 {
            (3, 5)
        } else {
            (2, 4)
        };
        let mut bigray = BiGrayEvenSieve::new(p, fb.len());
        let mut rng = Prng::new(0x5A00_0000 ^ p);
        let mut seen_t = std::collections::HashSet::new();
        let mut seen_r = std::collections::HashSet::new();
        let mut lp_map: std::collections::HashMap<QuadPlace, usize> =
            std::collections::HashMap::new();
        let mut raw_rows: Vec<IntRow> = Vec::new();
        let mut batch = Vec::new();
        let mut saturated = false;

        for iter in 0..25_000usize {
            let mut idxs = [0usize; GENUS];
            let mut picked = false;
            if !saturated {
                for _ in 0..48 {
                    let mut c = 0;
                    while c < GENUS {
                        let cand = affine[(rng.next_u64() as usize) % affine.len()];
                        if !idxs[..c].contains(&cand) {
                            idxs[c] = cand;
                            c += 1;
                        }
                    }
                    idxs.sort_unstable();
                    if seen_t.insert(idxs) {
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
                bigray.sweep_2d_tuple(
                    curve, &fb, &even, &idxs, min_d8, min_d9, 36, &mut rng, &mut batch,
                );
            } else {
                let mut e_idxs = [0usize; GENUS];
                let mut e_signs = [1i8; GENUS];
                let mut c = 0;
                while c < GENUS {
                    let cand = affine[(rng.next_u64() as usize) % affine.len()];
                    if !e_idxs[..c].contains(&cand) {
                        e_idxs[c] = cand;
                        e_signs[c] = if (rng.next_u64() & 1) == 0 { 1 } else { -1 };
                        c += 1;
                    }
                }
                if let Some((u_e, v_e, lhs)) = even.build_fb_tuple_divisor(curve, &e_idxs, &e_signs)
                {
                    let p_mode = if fb.len() <= 14 {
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
                            if !dec.deg1_terms.is_empty() || !dec.quad_terms.is_empty() {
                                batch.push(dec);
                            }
                        }
                    }
                }
            }
            for dec in &batch {
                let mut row = Vec::new();
                for &(idx, c) in &dec.deg1_terms {
                    row.push((idx, i64::from(c)));
                }
                for &(qp, c) in &dec.quad_terms {
                    let nid = fb.len() + lp_map.len();
                    let col = *lp_map.entry(qp).or_insert(nid);
                    row.push((col, i64::from(c)));
                }
                let nr = normalize_int_row(&row);
                if !nr.is_empty() && seen_r.insert(nr.clone()) {
                    raw_rows.push(nr);
                }
            }
            if iter % 4 == 0 && raw_rows.len() >= fb.len() + 14 {
                let sys_chk = peel_2core_and_contract(
                    &raw_rows,
                    fb.len(),
                    fb.len() + lp_map.len(),
                    3,
                    28,
                    Some(r),
                    &curve.k,
                );
                let fb_cov = (0..fb.len())
                    .filter(|c| sys_chk.global_to_active.contains_key(c))
                    .count();
                if fb_cov == fb.len() && sys_chk.rows_mod.len() >= sys_chk.active_cols.len() + 10 {
                    break;
                }
            }
        }
        let total_cols = fb.len() + lp_map.len();
        let sys_dcap3 =
            peel_2core_and_contract(&raw_rows, fb.len(), total_cols, 3, 28, Some(r), &curve.k);
        let n_dcap3 = sys_dcap3.active_cols.len();
        let min_core = (fb.len() / 2).max(12);
        let sge = unimodular_markowitz_sge(
            &raw_rows,
            fb.len(),
            total_cols,
            4,
            4,
            min_core,
            Some(r),
            &curve.k,
        );
        let n_sge = sge.contracted.active_cols.len();

        // 1. Scalar Wiedemann on D_cap=3
        let o0 = curve.k.ops();
        let _sc = solve_right_nullvector_u256(&sys_dcap3.rows_mod, n_dcap3, r, 0x5A01, &curve.k)
            .expect("scalar Wiedemann Track 5A");
        let scalar_fpm = curve.k.ops().delta_since(o0).fpm();
        let scalar_passes = (3 * n_dcap3) as u64;

        // 2. Frozen-R3 BW4 on D_cap=3
        let r3_bw4 = solve_right_nullvector_block_wiedemann(
            &sys_dcap3.rows_mod,
            n_dcap3,
            r,
            0x5A02,
            &curve.k,
        )
        .expect("R3 BW4 Track 5A");

        // 3. R4 SGE + Delayed BW4
        let r4_bw4 =
            solve_bw_delayed_const::<4>(&sge.contracted.rows_int, n_sge, r, 0x5A03, &curve.k)
                .expect("R4 SGE+Delayed BW4 Track 5A");

        // 4. R4 SGE + Delayed BW8 (16x16 Beckermann-Labahn Matrix BM!)
        let r4_bw8 =
            solve_bw_delayed_const::<8>(&sge.contracted.rows_int, n_sge, r, 0x5A04, &curve.k)
                .expect("R4 SGE+Delayed BW8 Track 5A");

        let best_r4_fpm = r4_bw4.ops.fpm().min(r4_bw8.ops.fpm());
        let speedup_vs_r3 = (r3_bw4.ops.fpm() as f64) / (best_r4_fpm.max(1) as f64);
        let pass_red_bw8_vs_scalar =
            (scalar_passes as f64) / (r4_bw8.sequential_spmv_passes as f64);
        non_dlp_benchmark_runs += 1;

        eprintln!(
            "  p={p:>2}: 2core={} -> dcap3={n_dcap3} -> sge={n_sge} ({:.1}% shrink) | passes: Sc={scalar_passes}, R3-BW4={}, R4-BW4={}, R4-BW8={} ({pass_red_bw8_vs_scalar:.2}x) | FPM: Sc={scalar_fpm}, R3-BW4={}, R4-BW4={}, R4-BW8={} (vs R3: {speedup_vs_r3:.2}x)",
            sge.sge_stats.cols_after_2core,
            sge.sge_stats.shrink_ratio_pct,
            r3_bw4.sequential_spmv_passes,
            r4_bw4.sequential_spmv_passes,
            r4_bw8.sequential_spmv_passes,
            r3_bw4.ops.fpm(),
            r4_bw4.ops.fpm(),
            r4_bw8.ops.fpm()
        );
        track5a_json.push(format!(
            concat!(
                "      {{\n",
                "        \"p\": {},\n",
                "        \"cols_2core\": {},\n",
                "        \"cols_dcap3\": {},\n",
                "        \"cols_sge\": {},\n",
                "        \"sge_shrink_pct\": {:.2},\n",
                "        \"scalar_passes\": {},\n",
                "        \"r3_bw4_passes\": {},\n",
                "        \"r4_sge_bw4_passes\": {},\n",
                "        \"r4_sge_bw8_passes\": {},\n",
                "        \"bw8_pass_reduction_vs_scalar\": {:.3},\n",
                "        \"scalar_fpm\": {},\n",
                "        \"r3_bw4_fpm\": {},\n",
                "        \"r4_sge_bw4_fpm\": {},\n",
                "        \"r4_sge_bw8_fpm\": {},\n",
                "        \"best_r4_vs_r3_bw4_fpm_speedup\": {:.3}\n",
                "      }}"
            ),
            p,
            sge.sge_stats.cols_after_2core,
            n_dcap3,
            n_sge,
            sge.sge_stats.shrink_ratio_pct,
            scalar_passes,
            r3_bw4.sequential_spmv_passes,
            r4_bw4.sequential_spmv_passes,
            r4_bw8.sequential_spmv_passes,
            pass_red_bw8_vs_scalar,
            scalar_fpm,
            r3_bw4.ops.fpm(),
            r4_bw4.ops.fpm(),
            r4_bw8.ops.fpm(),
            speedup_vs_r3
        ));
    }

    // ============================================================================================
    // Track 5B: Unimodular-SGE Order-Free (`r = None`) Multi-Target `K in {1, 4, 16, 32}`
    // ============================================================================================
    eprintln!(
        "[Track 5B] Unimodular-SGE Order-Free (r=None) Multi-Target K in {{1, 4, 16, 32}}..."
    );
    let mut track5b_json = Vec::new();
    for (p, curve, ord) in ladder_curves.iter().take(3) {
        let p = *p;
        let r = ord.prime_subgroup_r;
        let cof = ord.cofactor_h;
        let mut rng_mt = Prng::new(0x5B00_0000 ^ p);
        let d1 = loop {
            let cand = curve.mul_u256_rtl(curve.random_divisor_counted(&mut rng_mt), cof);
            if !cand.is_identity() && curve.mul_u256_rtl(cand, r).is_identity() {
                break cand;
            }
        };
        let mut k1_fpm = 0.0f64;
        for &k_tgt in &[1usize, 4, 16, 32] {
            let mut secrets = Vec::with_capacity(k_tgt);
            let mut targets = Vec::with_capacity(k_tgt);
            for _ in 0..k_tgt {
                let s = rng_mt.next_nonzero_u256_below(r);
                secrets.push(s);
                targets.push(curve.mul_u256_rtl(d1, s));
            }
            let rec = solve_r4_order_free_multi_target(
                curve,
                d1,
                &targets,
                0x5B55_0000 ^ (p << 8) ^ (k_tgt as u64),
            )
            .unwrap_or_else(|e| panic!("Order-Free MT p={p} K={k_tgt} failed: {e}"));
            assert!(rec.all_verified_on_jac && rec.recovered_order == r);
            for (j, &s) in secrets.iter().enumerate() {
                assert_eq!(rec.d_hats[j], s);
            }
            disjoint_order_free_solves += k_tgt;
            let fpm_per_tgt = (rec.total_ops.fpm() as f64) / (k_tgt as f64);
            if k_tgt == 1 {
                k1_fpm = fpm_per_tgt;
            }
            let amort = k1_fpm / fpm_per_tgt;
            eprintln!(
                "  p={p:>2} K={k_tgt:>2}: CRT={} primes, SGE {}->{} ({:.1}%), BW(b={}) passes={}, tot={}, fpm/tgt={fpm_per_tgt:.1}, amort={amort:.3}x",
                rec.crt_primes_used,
                rec.sge_stats.cols_after_2core,
                rec.sge_stats.cols_after_sge,
                rec.sge_stats.shrink_ratio_pct,
                rec.bw_block_size,
                rec.bw_sequential_passes,
                rec.total_ops.fpm()
            );
            track5b_json.push(format!(
                concat!(
                    "      {{\n",
                    "        \"p\": {},\n",
                    "        \"k_targets\": {},\n",
                    "        \"crt_primes_used\": {},\n",
                    "        \"sge_cols_before\": {},\n",
                    "        \"sge_cols_after\": {},\n",
                    "        \"sge_shrink_pct\": {:.2},\n",
                    "        \"bw_block_size\": {},\n",
                    "        \"bw_spmv_passes\": {},\n",
                    "        \"total_fpm\": {},\n",
                    "        \"fpm_per_target\": {:.1},\n",
                    "        \"amortization_vs_k1\": {:.3},\n",
                    "        \"targets_verified\": {},\n",
                    "        \"tree_1lp_resolutions\": {}\n",
                    "      }}"
                ),
                p,
                k_tgt,
                rec.crt_primes_used,
                rec.sge_stats.cols_after_2core,
                rec.sge_stats.cols_after_sge,
                rec.sge_stats.shrink_ratio_pct,
                rec.bw_block_size,
                rec.bw_sequential_passes,
                rec.total_ops.fpm(),
                fpm_per_tgt,
                amort,
                k_tgt,
                rec.tree_1lp_resolutions
            ));
        }
    }

    // ============================================================================================
    // Track 6: Controls (Independent-Seed Paired A/A, Negative Controls, Exclusion Guards, Replay)
    // ============================================================================================
    eprintln!(
        "[Track 6] Controls: Paired A/A, Negative Controls, Exclusion Guards, Exact Replay..."
    );
    let (_, ref curve43, ref ord43) = ladder_curves[2];
    let r43 = ord43.prime_subgroup_r;
    let cof43 = ord43.cofactor_h;
    let mut aa_a = Vec::new();
    let mut aa_b = Vec::new();
    for pair in 0..5u64 {
        let (d1, d2, sec) = sample_prime_subgroup_instance(curve43, r43, cof43, 0xAA40_0000 + pair);
        let ra = solve_r4_jacobian_logarithm(
            curve43,
            d1,
            d2,
            r43,
            R4SolverMethod::R4L4BiGraySgeBw8ZeroWalk,
            0xAA41_0000 + pair,
        )
        .expect("AA stream A");
        let rb = solve_r4_jacobian_logarithm(
            curve43,
            d1,
            d2,
            r43,
            R4SolverMethod::R4L4BiGraySgeBw8ZeroWalk,
            0xAA42_0000 + pair,
        )
        .expect("AA stream B");
        assert!(ra.verified_on_jac && ra.d_hat == sec);
        assert!(rb.verified_on_jac && rb.d_hat == sec);
        aa_a.push(ra.total_ops.fpm());
        aa_b.push(rb.total_ops.fpm());
        disjoint_control_solves += 2;
    }
    let aa_mean_ratio: f64 = aa_a
        .iter()
        .zip(aa_b.iter())
        .map(|(&a, &b)| (a as f64) / (b as f64))
        .sum::<f64>()
        / (aa_a.len() as f64);

    // Negative controls (12/12 rejected)
    let (_, ref curve23, ref ord23) = ladder_curves[0];
    let r23 = ord23.prime_subgroup_r;
    let cof23 = ord23.cofactor_h;
    let mut neg_rejected = 0usize;
    for s in 0..4u64 {
        let (d1, d2, _) = sample_prime_subgroup_instance(curve23, r23, cof23, 0xEE00_0000 + s);
        if solve_r4_jacobian_logarithm(
            curve23,
            Div8::IDENTITY,
            d2,
            r23,
            R4SolverMethod::R4L4BiGraySgeBw8ZeroWalk,
            s,
        )
        .is_err()
        {
            neg_rejected += 1;
        }
        let mut bad_v = d2;
        bad_v.v[0] = (bad_v.v[0] + 1) % 23;
        if solve_r4_jacobian_logarithm(
            curve23,
            d1,
            bad_v,
            r23,
            R4SolverMethod::R4L4BiGraySgeBw8ZeroWalk,
            s,
        )
        .is_err()
        {
            neg_rejected += 1;
        }
        // Out-of-subgroup divisor (un-cofactored random divisor)
        let mut rng_out = Prng::new(0xDEAD_0000 + s);
        let out_div = loop {
            let cand = curve23.random_divisor_counted(&mut rng_out);
            if !curve23.mul_u256_rtl(cand, r23).is_identity() {
                break cand;
            }
        };
        if solve_r4_jacobian_logarithm(
            curve23,
            d1,
            out_div,
            r23,
            R4SolverMethod::R4L4BiGraySgeBw8ZeroWalk,
            s,
        )
        .is_err()
        {
            neg_rejected += 1;
        }
    }
    assert_eq!(neg_rejected, 12);

    // Curve & subgroup exclusion guards (7/7 rejected)
    let mut guards_rejected = 0usize;
    if validate_non_special_elliptic_j(103, 0, 7).is_err() {
        guards_rejected += 1;
    }
    if validate_non_special_elliptic_j(103, 5, 0).is_err() {
        guards_rejected += 1;
    }
    let mut ca = [0u64; DEG_F + 1];
    ca[0] = 5;
    ca[17] = 1;
    if Curve8::new_general_ordinary(103, &ca).is_err() {
        guards_rejected += 1;
    }
    let mut cax = [0u64; DEG_F + 1];
    cax[1] = 3;
    cax[17] = 1;
    if Curve8::new_general_ordinary(103, &cax).is_err() {
        guards_rejected += 1;
    }
    if validate_subgroup(23, U256::from_u64(23 * 101), U256::from_u64(23), None).is_err() {
        guards_rejected += 1;
    }
    if validate_subgroup(23, U256::from_u64(11 * 1009), U256::from_u64(11), None).is_err() {
        guards_rejected += 1;
    }
    if validate_subgroup(23, U256::from_u64(1009 * 3), U256::from_u64(1009), Some(20)).is_err() {
        guards_rejected += 1;
    }
    assert_eq!(guards_rejected, 7);

    // Deterministic replay control (4 arms x 2 identical-seed solves = 8 disjoint control solves)
    let (rd1, rd2, rsec) = sample_prime_subgroup_instance(curve23, r23, cof23, 0xDE7E_4000);
    let replay_arms = [
        R4SolverMethod::FrozenR3OddGrayBw4Dcap3,
        R4SolverMethod::R4L3BiGrayBw4Dcap3,
        R4SolverMethod::R4L4OddGraySgeBw8ZeroWalk,
        R4SolverMethod::R4L4BiGraySgeBw8ZeroWalk,
    ];
    let mut replay_passed = 0usize;
    for (idx, &arm) in replay_arms.iter().enumerate() {
        let rseed = 0xDE7E_5000 + (idx as u64);
        let a = solve_r4_jacobian_logarithm(curve23, rd1, rd2, r23, arm, rseed).expect("replay A");
        let b = solve_r4_jacobian_logarithm(curve23, rd1, rd2, r23, arm, rseed).expect("replay B");
        assert!(a.verified_on_jac && b.verified_on_jac && a.d_hat == rsec);
        assert_eq!(a.d_hat, b.d_hat);
        assert_eq!(a.total_ops.fpm(), b.total_ops.fpm());
        replay_passed += 1;
        disjoint_control_solves += 2;
    }
    assert_eq!(replay_passed, 4);

    let total_disjoint_dlp_solves =
        disjoint_known_order_solves + disjoint_order_free_solves + disjoint_control_solves;

    let json = format!(
        concat!(
            "{{\n",
            "  \"schema\": \"hecdlp_pure_ic_r4_g8_20261210_v1\",\n",
            "  \"genus\": 8,\n",
            "  \"cost_model\": \"FPM = fmul + fsqr + 10*finv (honest 1 mul = 1 fmul across NTT, Garner CRT, SGE, Delayed BW8/BW4, and Khuri-Makdisi)\",\n",
            "  \"rules_enforced\": \"pure_index_calculus_only; zero_generic_collision_walks; ordinary_non_special_j_ne_0_1728; cm_rank_8; fb_lt_half_sqrt_r; coordinate_only_dlp\",\n",
            "  \"solve_accounting\": {{\n",
            "    \"disjoint_known_order_solves\": {},\n",
            "    \"disjoint_order_free_solves\": {},\n",
            "    \"disjoint_control_solves\": {},\n",
            "    \"total_disjoint_dlp_solves\": {},\n",
            "    \"non_dlp_benchmark_runs\": {}\n",
            "  }},\n",
            "  \"track1_hyperelliptic_ladder\": [\n{}\n  ],\n",
            "  \"track2_pellet_and_scaled_ntt\": {{\n",
            "    \"pellet_deg5_to_deg8_prefilter\": [\n{}\n    ],\n",
            "    \"scaled_ntt_remainder_tree\": [\n{}\n    ]\n",
            "  }},\n",
            "  \"track3_bi_gray_microbench\": [\n{}\n  ],\n",
            "  \"track4_phi8_adjoint_and_live_dlp\": {{\n",
            "    \"multi_pencil_geometric_census\": [\n{}\n    ],\n",
            "    \"live_j_d8_dlp_solves\": [\n{}\n    ]\n",
            "  }},\n",
            "  \"track5_sge_bw8_and_multitarget\": {{\n",
            "    \"sge_delayed_bw8_vs_bw4_vs_scalar\": [\n{}\n    ],\n",
            "    \"order_free_multi_target\": [\n{}\n    ]\n",
            "  }},\n",
            "  \"track6_controls\": {{\n",
            "    \"aa_p43_pairs\": 5,\n",
            "    \"aa_stream_a_fpm\": {:?},\n",
            "    \"aa_stream_b_fpm\": {:?},\n",
            "    \"aa_mean_ratio\": {:.4},\n",
            "    \"negative_controls_rejected\": {},\n",
            "    \"negative_controls_total\": 12,\n",
            "    \"exclusion_guards_rejected\": {},\n",
            "    \"exclusion_guards_total\": 7,\n",
            "    \"deterministic_replay_passed\": {},\n",
            "    \"deterministic_replay_total\": 4\n",
            "  }}\n",
            "}}\n"
        ),
        disjoint_known_order_solves,
        disjoint_order_free_solves,
        disjoint_control_solves,
        total_disjoint_dlp_solves,
        non_dlp_benchmark_runs,
        track1_json_rungs.join(",\n"),
        track2a_json.join(",\n"),
        track2b_json.join(",\n"),
        track3_json.join(",\n"),
        track4a_json.join(",\n"),
        track4b_json.join(",\n"),
        track5a_json.join(",\n"),
        track5b_json.join(",\n"),
        aa_a,
        aa_b,
        aa_mean_ratio,
        neg_rejected,
        guards_rejected,
        replay_passed
    );

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create receipt parent dir");
        }
    }
    fs::write(&out_path, &json).expect("write JSON receipt");
    eprintln!(
        "[DONE] Wrote {} ({} bytes); disjoint solves: known={}, order_free={}, control={}, total={}, non_dlp_runs={}",
        out_path.display(),
        json.len(),
        disjoint_known_order_solves,
        disjoint_order_free_solves,
        disjoint_control_solves,
        total_disjoint_dlp_solves,
        non_dlp_benchmark_runs
    );
}
