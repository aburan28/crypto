//! Pure Zero-Dependency Rust (`edition = "2021"`) **Round-4 Pure Index Calculus (`r4-g=4`)**
//! Research Crate for Strictly Ordinary Non-Special Genus-4 Hyperelliptic & Plane-Quintic Curves
//! (`j != 0, 1728`, Hasse-Witt rank `4`, `Aut = {+-1}`, `|B|/sqrt(r) < 0.50`, ZERO non-IC methods,
//! ZERO random/sequential group walks in relation harvesting or target descent).

#![forbid(unsafe_code)]

pub mod bi_gray_sieve;
pub mod block_wiedemann_b8;
pub mod curve;
pub mod field;
pub mod odd_sieve_zerowalk;
pub mod order;
pub mod pellet_ntt_tree;
pub mod phi4_cremona_conic;
pub mod poly;
pub mod sge;
pub mod solvers;

#[cfg(test)]
mod tests {
    use crate::bi_gray_sieve::{
        solve_frozen_r3_split_even_gray_ic, solve_r4_bi_gray_split_even_ic,
    };
    use crate::block_wiedemann_b8::{
        block_wiedemann_delayed_right_kernel_b8, solve_sge_delayed_bw_full_logs,
    };
    use crate::curve::{
        validate_nonspecial_depressed_cubic, validate_subgroup_order_nonspecial, Curve4, Div4,
    };
    use crate::field::{
        is_prime_u64, jacobi_symbol_u64, BigUint, FieldTables, Fp, ModR, OpCounter, Rng64, U256,
    };
    use crate::odd_sieve_zerowalk::{
        collect_homogeneous_z_relations, couple_divisor_zero_walk_into_dsu,
        solve_odd_sieve_zerowalk_ic, solve_r4_order_free_unimodular_sge_multi_target_ic,
        FactorBase, SlopeSieveScratch,
    };
    use crate::order::{
        exact_jacobian_order_newton_girard_small_p, exact_jacobian_order_pure_ic,
        select_general_ordinary_curve_with_min_fb, select_general_ordinary_rung,
    };
    use crate::pellet_ntt_tree::{
        benchmark_pellet_addchain_oracle, sweep_scaled_ntt_rem_tree_r4, NttModulusCount,
        ScaledNttEngine,
    };
    use crate::phi4_cremona_conic::{
        build_certified_phi4_nodal_quintic_model,
        discover_affine_ordinary_nodes_and_singular_locus_cold,
        enumerate_smooth_points_and_node_lines_with_singular_set_cold,
        profile_cremona_2node_conic_smoothness, solve_frozen_r3_phi4_single_node_ic,
        solve_r4_l2_phi4_cremona_conic_ic, CremonaTwoNodeFrame,
    };
    use crate::poly::{disc_character, subresultant_disc_monic, ModU4, Poly};
    use crate::sge::{
        build_bounded_2core, certify_lattice_multiple_crt_sge, LpGraphDsu, Relation, SparseRow,
    };
    use crate::solvers::{benchmark_four_way_la_on_real_jac, solve_pure_ic_r4, PureIcSolverArmR4};
    use std::collections::HashSet;

    #[test]
    fn test_01_special_curves_and_j_0_1728_rejected() {
        // 1. Cyclic CM y^2 = x^9 + 7 rejected:
        assert!(Curve4::new_general_ordinary(109, &[7, 0, 0, 0, 0, 0, 0, 0, 0, 1]).is_err());
        // 2. Odd-only reflection symmetry rejected:
        assert!(Curve4::new_general_ordinary(83, &[0, 3, 0, 5, 0, 7, 0, 11, 0, 1]).is_err());
        // 3. Singular f_9 = x^2 (x^7 + ...) rejected:
        assert!(Curve4::new_general_ordinary(83, &[0, 0, 1, 2, 3, 4, 5, 6, 7, 1]).is_err());
        // 4. Depressed cubics with j = 0 (a = 0) and j = 1728 (b = 0) rejected:
        assert!(validate_nonspecial_depressed_cubic(131, 0, 5).is_err());
        assert!(validate_nonspecial_depressed_cubic(131, 5, 0).is_err());
        // 5. Anomalous (r == p) and low MOV embedding degree rejected:
        assert!(validate_subgroup_order_nonspecial(131, 131 * 19, 131).is_err());
        assert!(validate_subgroup_order_nonspecial(131, 130 * 17, 13).is_err());
    }

    #[test]
    fn test_02_u256_delayed_reduction_and_zero_fmul_jacobi() {
        for &p in &[83u64, 131, 257, 509, 1031] {
            let mut ops = OpCounter::default();
            let tables = FieldTables::build(p, &mut ops);
            for a in 0..p {
                assert_eq!(
                    jacobi_symbol_u64(a, p),
                    tables.chi[a as usize],
                    "Jacobi mismatch at a={a}, p={p}"
                );
            }
        }

        let r: u128 = (1u128 << 111) - 19;
        let mr = ModR::new(r);
        let mut rng = Rng64::new(0x5532_3536_5445_5354);
        let mut acc = U256::ZERO;
        let mut expected = 0u128;
        let mut dummy = OpCounter::default();
        for _ in 0..64 {
            let a = rng.gen_range_u128(r);
            let b = rng.gen_range_u128(r);
            acc.add_mul_u128(a, b);
            let prod = mr.mul(a, b, &mut dummy);
            expected = mr.add(expected, prod, &mut dummy);
        }
        assert_eq!(acc.rem_mod_r(r), expected);
    }

    #[test]
    fn test_03_r4_l1a_subresultant_disc_zero_finv_and_addition_chain() {
        let p = 509u64;
        let fp = Fp::new(p);
        let mut setup_ops = OpCounter::default();
        let tables = FieldTables::build(p, &mut setup_ops);
        let mut rng = Rng64::new(0x5234_4C31_415F_4449);

        for deg in [2usize, 3, 4] {
            for _ in 0..80 {
                let mut c = [0u64; 5];
                for slot in c.iter_mut().take(deg) {
                    *slot = rng.gen_range_u64(p);
                }
                c[deg] = 1;
                let u = Poly::from_slice(&c[..=deg]);

                let mut disc_ops = OpCounter::default();
                let d_val = subresultant_disc_monic(&u, &fp, &mut disc_ops);
                assert_eq!(disc_ops.finv, 0, "subresultant_disc_monic must use 0 finv");
                let jac = jacobi_symbol_u64(d_val, p);
                let ref_ch = disc_character(&fp, &u, &tables.chi, &mut setup_ops);
                assert_eq!(
                    jac, ref_ch,
                    "Pellet discriminant parity mismatch at deg={deg}"
                );

                if deg >= 3 {
                    let ctx = ModU4::new(fp, &u);
                    let mut ops_ac = OpCounter::default();
                    let mut ops_bin = OpCounter::default();
                    let xp_ac = ctx.pow_x_frobenius_addition_chain(p, &mut ops_ac);
                    let xp_bin = ctx.pow_x_plus(0, p, &mut ops_bin);
                    assert_eq!(xp_ac, xp_bin);
                    assert!(
                        ops_ac.fpm() < ops_bin.fpm(),
                        "addition-chain x^p must beat binary pow_x_plus"
                    );
                }
            }
        }
    }

    #[test]
    fn test_04_r4_l1a_pellet_oracle_50pct_reject_and_montgomery_batch() {
        for deg in [2usize, 3, 4] {
            let row = benchmark_pellet_addchain_oracle(509, deg, 512, 0x5045_4C4C_0004);
            assert!(row.exact_100pct_parity_vs_frozen);
            if deg == 2 {
                assert_eq!(row.r4_pellet_finv_total, 1);
            } else {
                assert!(row.r4_pellet_finv_total < row.frozen_r1_finv_total / 4);
            }
            assert!(
                (40.0..=60.0).contains(&row.pellet_prefilter_reject_pct),
                "Pellet rejection rate {:.2}% outside expected ~50% band at deg={deg}",
                row.pellet_prefilter_reject_pct
            );
            assert!(row.speedup_vs_frozen_pellet_cz > 1.5);
        }
    }

    #[test]
    fn test_05_r4_l1b_2prime_and_3prime_ntt_and_harvey_2s_cyclic_reciprocal() {
        let mut setup_ops = OpCounter::default();

        // 1. Test genuine 3-prime NTT (`P_1, P_2, P_3`) on a 25-bit prime `p = 25_000_009` where
        //    `512 * (p - 1)^2 = 3.2 * 10^{17}` / `2048 * (p - 1)^2 = 1.28 * 10^{18} > P_1 * P_2`!
        let p_large = 25_000_009u64;
        assert!(is_prime_u64(p_large));
        assert_eq!(
            ScaledNttEngine::select_modulus_count(p_large, 2048),
            NttModulusCount::ThreePrimes
        );
        let fp_large = Fp::new(p_large);
        let ntt3 = ScaledNttEngine::build(4096, NttModulusCount::ThreePrimes, &mut setup_ops);
        let mut rng = Rng64::new(0x3350_5249_4D45_4E54);
        let a_vec: Vec<u64> = (0..300).map(|_| rng.gen_range_u64(p_large)).collect();
        let b_vec: Vec<u64> = (0..300).map(|_| rng.gen_range_u64(p_large)).collect();
        let prod_ntt3 = ntt3.poly_mul_ntt_raw(&a_vec, &b_vec, &fp_large, &mut setup_ops);
        let prod_sb = (crate::poly::PolyVec { c: a_vec })
            .mul_schoolbook_karatsuba(
                &crate::poly::PolyVec { c: b_vec },
                &fp_large,
                &mut setup_ops,
            )
            .c;
        assert_eq!(prod_ntt3, prod_sb, "3-prime NTT + U256 Garner CRT mismatch");

        // 2. Verify Harvey half-length `2s` cyclic Newton reciprocal vs Frozen-R3 `4s` reciprocal:
        let fp = Fp::new(2053);
        let ntt2 = ScaledNttEngine::build(4096, NttModulusCount::TwoPrimes, &mut setup_ops);
        let mut f_rev = vec![1u64];
        for _ in 1..512 {
            f_rev.push(rng.gen_range_u64(2053));
        }
        let mut ops_r4 = OpCounter::default();
        let mut ops_r3 = OpCounter::default();
        let inv_r4 = ntt2.inv_series_harvey_cyclic(&f_rev, 512, &fp, &mut ops_r4);
        let inv_r3 = ntt2.inv_series_frozen_r3(&f_rev, 512, &fp, &mut ops_r3);
        assert_eq!(
            inv_r4, inv_r3,
            "Harvey 2s cyclic reciprocal mismatch vs R3 4s"
        );
        assert!(
            ops_r4.fpm() < ops_r3.fpm(),
            "Harvey 2s cyclic reciprocal FPM ({}) must beat R3 4s ({})",
            ops_r4.fpm(),
            ops_r3.fpm()
        );
    }

    #[test]
    fn test_06_r4_l1b_scaled_rem_tree_4way_parity_and_speedup() {
        let curve = select_general_ordinary_curve_with_min_fb(2053, 0x5234_4E54_5406, 1024);
        let rows = sweep_scaled_ntt_rem_tree_r4(&curve, 1024, None, 0x2026_1210_0006, 512, &[512]);
        assert_eq!(rows.len(), 1);
        let row = &rows[0];
        assert_eq!(row.fb_size, 1024);
        assert!(row.exact_100pct_4way_parity);
        assert!(
            (200..=312).contains(&row.pellet_jacobi_neg1_or_zero),
            "Haar-mixed divisors should have ~50% Jacobi != +1, got {}/512",
            row.pellet_jacobi_neg1_or_zero
        );
        assert!(
            row.speedup_vs_frozen_r2_schoolbook > 1.40,
            "Expected >1.40x speedup vs Frozen-R2 Schoolbook at |B|=1024, M=512, got {:.3}x",
            row.speedup_vs_frozen_r2_schoolbook
        );
        assert!(
            row.speedup_vs_frozen_r3_ntt > 1.10,
            "Expected >1.10x speedup vs Frozen-R3 NTT at |B|=1024, M=512, got {:.3}x",
            row.speedup_vs_frozen_r3_ntt
        );
    }

    #[test]
    fn test_07_r4_l3_markowitz_sge_100pct_fb_log_jacobian_certificate() {
        let rung = select_general_ordinary_rung(131, 0x5234_5347_4507, 10_000_000);
        let curve = &rung.curve;
        let d1 = &rung.generator;
        let r = rung.r;
        let mr = ModR::new(r);
        let mut ops = OpCounter::default();
        let tables = FieldTables::build(131, &mut ops);
        let fb = FactorBase::build(curve, &tables, FactorBase::gttd_nb_g4(131), true, &mut ops);
        let n_fb = fb.len();

        let (_hom, mut int_rels, mut lp_map, mut telem) =
            collect_homogeneous_z_relations(curve, &tables, &fb, n_fb + 22, 0x5347_4507, &mut ops);
        let mut dsu = LpGraphDsu::new();
        for ir in &int_rels {
            dsu.add_relation_lps(&ir.lps);
        }
        let mut scratch = SlopeSieveScratch::new(131);
        let mut seen = HashSet::new();
        let got = couple_divisor_zero_walk_into_dsu(
            curve,
            &tables,
            &fb,
            d1,
            1,
            0,
            3,
            &mut dsu,
            &mut int_rels,
            &mut scratch,
            &mut seen,
            &mut lp_map,
            &mut telem,
            &mut ops,
        );
        assert!(got >= 2);
        assert_eq!(ops.jops, 0); // point_divisor uses 0 jops!

        let mod_rels: Vec<Relation> = int_rels
            .iter()
            .map(|ir| ir.to_mod_r(&mr, &mut ops))
            .collect();
        let raw_core =
            build_bounded_2core(&mod_rels, n_fb, lp_map.len(), true, false, 0, &mr, &mut ops);
        let mut rng = Rng64::new(0x5347_455F_5245_4334);
        let (full_v, st) = solve_sge_delayed_bw_full_logs(
            &raw_core.rows,
            raw_core.total_cols,
            n_fb,
            n_fb,
            &mr,
            &mut rng,
            &mut ops,
        )
        .expect("SGE + BW solve succeeds");

        assert!(
            st.sge.col_shrink_pct > 25.0,
            "Expected >25% Markowitz SGE column shrink, got {:.1}%",
            st.sge.col_shrink_pct
        );
        // 1. Verify EVERY original row is annihilated by reconstructed `full_v`:
        for row in &raw_core.rows {
            let mut sum = 0u128;
            for &(c, w) in row {
                sum = mr.add(sum, mr.mul(w, full_v[c], &mut ops), &mut ops);
            }
            assert_eq!(
                sum, 0,
                "Reconstructed full_v failed original row annihilation"
            );
        }
        // 2. Verify `[full_v[i]] D_1 == cofactor * P_i` (in prime subgroup `<D_1>`, i.e.,
        //    `[cofactor * full_v[i]] D_1 == [cofactor] P_i`!) for 100% of FB points `0..n_fb`!
        let cof = rung.cofactor;
        for i in 0..n_fb {
            let lhs = curve.scalar_mul(d1, full_v[i], &mut ops);
            let lhs_sub = curve.scalar_mul(&lhs, cof, &mut ops);
            let rhs_sub = curve.scalar_mul(&fb.divs[i], cof, &mut ops);
            assert_eq!(
                lhs_sub, rhs_sub,
                "100% FB log recovery certificate failed on FB column {i}"
            );
        }
    }

    #[test]
    fn test_08_r4_l3_unimodular_int_sge_preserves_z_determinant_lattice() {
        let rung = select_general_ordinary_rung(83, 0x554E_494D_4F44, 1_000_000);
        let mut ops = OpCounter::default();
        let tables = FieldTables::build(83, &mut ops);
        let fb = FactorBase::build(&rung.curve, &tables, 20, true, &mut ops);
        let (_hom_rows, int_rels, lp_map, _) =
            collect_homogeneous_z_relations(&rung.curve, &tables, &fb, 28, 0x554E_4938, &mut ops);
        let (z_rows, z_cols) =
            crate::sge::build_root_connected_z_rows(&int_rels, fb.len(), lp_map.len());
        let mut rng = Rng64::new(0x554E_4943_5254);
        let (crt_gcd, unimod_sys, _) =
            certify_lattice_multiple_crt_sge(&z_rows, z_cols, 10, &mut rng, &mut ops)
                .expect("unimodular SGE + CRT succeeds");
        assert!(
            unimod_sys.stats.unimodular_singletons + unimod_sys.stats.unimodular_markowitz_pivots
                > 0,
            "Unimodular +-1 SGE over Z must eliminate pivots"
        );
        assert!(unimod_sys.stats.cols_after < unimod_sys.stats.active_cols_before);
        // Verify r divides `16 * crt_gcd`:
        let scaled = crt_gcd.mul_u64(16);
        let rem_div = {
            let mut rem = 0u128;
            for &limb in scaled.limbs.iter().rev() {
                for shift in [32u32, 0u32] {
                    let chunk = u128::from((limb >> shift) & 0xFFFF_FFFF);
                    rem = ((rem << 32) | chunk) % rung.r;
                }
            }
            rem
        };
        assert_eq!(
            rem_div, 0,
            "Prime subgroup order r must divide certified unimodular-SGE CRT lattice gcd"
        );
        let _ = BigUint::zero();
    }

    #[test]
    fn test_09_r4_l4_16x16_matrix_bm_b8_explicit_large_matrix_and_adaptive() {
        // Explicit `N = 80 >= 64` sparse matrix over a 39-bit prime `r` exercising `b = 8` (`16 x 16` Matrix BM)!
        let r: u128 = 549_755_813_881; // 39-bit prime
        let mr = ModR::new(r);
        let n_cols = 80usize;
        let mut rng = Rng64::new(0x4257_385F_4558_504C);
        let mut secret_logs = vec![0u128; n_cols];
        secret_logs[0] = 1;
        for slot in secret_logs.iter_mut().skip(1) {
            *slot = 1 + rng.gen_range_u128(r - 1);
        }

        // Build 92 sparse rows of weight 4..5 annihilating `secret_logs` (`1`-dimensional right kernel):
        let mut rows: Vec<SparseRow> = Vec::with_capacity(92);
        let mut ops = OpCounter::default();
        for i in 0..92 {
            let c1 = (i % (n_cols - 1)) + 1;
            let mut c2 = ((i * 7 + 3) % (n_cols - 1)) + 1;
            if c2 == c1 {
                c2 = (c2 % (n_cols - 1)) + 1;
            }
            let mut c3 = ((i * 13 + 11) % (n_cols - 1)) + 1;
            while c3 == c1 || c3 == c2 {
                c3 = (c3 % (n_cols - 1)) + 1;
            }
            let w1 = 1u128;
            let w2 = r - 1;
            let w3 = 2u128;
            // Choose weight `w0` on column 0 so `w0 * 1 + w1 * L[c1] + w2 * L[c2] + w3 * L[c3] == 0 mod r`:
            let mut s = mr.mul(w1, secret_logs[c1], &mut ops);
            s = mr.add(s, mr.mul(w2, secret_logs[c2], &mut ops), &mut ops);
            s = mr.add(s, mr.mul(w3, secret_logs[c3], &mut ops), &mut ops);
            let w0 = mr.neg(s, &mut ops);
            let mut row = vec![(0, w0), (c1, w1), (c2, w2), (c3, w3)];
            row.retain(|&(_, v)| v != 0);
            row.sort_unstable_by_key(|&(c, _)| c);
            rows.push(row);
        }

        let (v, st) =
            block_wiedemann_delayed_right_kernel_b8(&rows, n_cols, &mr, &mut rng, &mut ops)
                .expect("b = 8 Block Wiedemann with 16x16 Matrix BM succeeds on 80x80 matrix");
        assert!(
            st.krylov_spmv_passes <= 28,
            "b = 8 Krylov passes on N=80 should be ~2*ceil(80/8)+5 = 25, got {}",
            st.krylov_spmv_passes
        );
        let inv_v0 = mr.inv(v[0], &mut ops);
        for j in 0..n_cols {
            assert_eq!(mr.mul(v[j], inv_v0, &mut ops), secret_logs[j]);
        }

        // Also verify 4-way comparator on a real `Jac(C_4)(F_{257})` relation system:
        let rung = select_general_ordinary_rung(257, 0x3457_4159_0257, 100_000_000);
        let cmp = benchmark_four_way_la_on_real_jac(&rung.curve, &rung.generator, rung.r, 0x2570)
            .expect("4-way LA comparison succeeds");
        assert!(cmp.exact_fb_log_parity_all4);
        assert!(cmp.pass_reduction_vs_r3_bw4 > 1.25);
        assert!(cmp.pass_reduction_vs_scalar > 4.0);
    }

    #[test]
    fn test_10_r4_l2_cremona_2node_frame_monomial_permutation_and_deg2_drop() {
        let mut ops = OpCounter::default();
        let model = build_certified_phi4_nodal_quintic_model(131, 0x5048_4934_0131, 2, &mut ops)
            .expect("2-nodal Phi_4 model at p=131");
        assert!(model.certified_rational_nodes >= 2);
        let tables = FieldTables::build(131, &mut ops);
        let (nodes, singular_pts) = discover_affine_ordinary_nodes_and_singular_locus_cold(
            &model.quintic_coeffs,
            &tables,
            &mut ops,
        );
        let (smooth_pts, _) = enumerate_smooth_points_and_node_lines_with_singular_set_cold(
            &nodes[0],
            &singular_pts,
            &tables,
            &mut ops,
        );
        let (pa_idx, frame) = smooth_pts
            .iter()
            .enumerate()
            .find_map(|(idx, &pa)| {
                CremonaTwoNodeFrame::build(
                    &model.quintic_coeffs,
                    nodes[0].pt,
                    nodes[1].pt,
                    pa,
                    &tables.fp,
                    &mut ops,
                )
                .map(|f| (idx, f))
            })
            .expect("Cremona frame builds cleanly");

        // Verify strict-transform quintic `C_a(yx, yy, 1) == 0` on every mapped smooth point:
        let fp = &tables.fp;
        let mut checked = 0usize;
        for (idx, &pt) in smooth_pts.iter().enumerate().take(35) {
            if idx == pa_idx {
                continue;
            }
            let u = frame.apply_inv_u(pt, fp, &mut ops);
            if u[0] == 0 || u[1] == 0 || u[2] == 0 {
                continue;
            }
            let yx = fp.mul(u[2], fp.inv(u[0], &mut ops), &mut ops);
            let yy = fp.mul(u[2], fp.inv(u[1], &mut ops), &mut ops);
            let mut val = 0u64;
            for (i, row_i) in frame.ca_grid.iter().enumerate() {
                for (j, &c) in row_i.iter().enumerate().take(6 - i) {
                    if c != 0 {
                        let term = fp.mul(
                            c,
                            fp.mul(
                                fp.pow(yx, i as u64, &mut ops),
                                fp.pow(yy, j as u64, &mut ops),
                                &mut ops,
                            ),
                            &mut ops,
                        );
                        val = fp.add(val, term, &mut ops);
                    }
                }
            }
            assert_eq!(
                val, 0,
                "Cremona strict-transform quintic must vanish identically"
            );
            let back = frame
                .cremona_xy_to_plane_affine(yx, yy, fp, &mut ops)
                .expect("valid inverse Cremona");
            assert_eq!(back, pt);
            checked += 1;
        }
        assert!(checked >= 15);

        let prof = profile_cremona_2node_conic_smoothness(&model).expect("smoothness profile");
        assert!(
            prof.deg2_vs_single_node_yield_ratio > 2.0,
            "Expected deg-2 Cremona conic split rate > 2x single-node deg-3 rate, got {:.2}x",
            prof.deg2_vs_single_node_yield_ratio
        );
    }

    #[test]
    fn test_11_r4_l2_phi4_cremona_conic_end_to_end_zerowalk_dlp() {
        for &p in &[131u64, 181] {
            let mut ops = OpCounter::default();
            let tables = FieldTables::build(p, &mut ops);
            let (model, r, cof) = (0..32u64)
                .find_map(|attempt| {
                    let cand = build_certified_phi4_nodal_quintic_model(
                        p,
                        (0x5234_4C32_0000 ^ (p << 8)).wrapping_add(attempt * 17),
                        2,
                        &mut ops,
                    )
                    .ok()?;
                    let (jac_ord, _) = exact_jacobian_order_pure_ic(
                        &cand.odd_curve,
                        &tables,
                        0x6160 ^ p ^ attempt,
                        &mut ops,
                    )?;
                    let r_big = crate::order::prime_factors_u128(jac_ord).last()?.0;
                    if r_big < 1_000_000
                        || validate_subgroup_order_nonspecial(p, jac_ord, r_big).is_err()
                    {
                        return None;
                    }
                    Some((cand, r_big, jac_ord / r_big))
                })
                .expect("certified large-prime 2-nodal Phi_4 model");
            let mut rng = Rng64::new(0x5048_4934_444C ^ p);
            let d1 = loop {
                let cand = model
                    .odd_curve
                    .random_divisor(&tables.sqrt, &mut rng, &mut ops);
                let g = model.odd_curve.scalar_mul(&cand, cof, &mut ops);
                if !g.is_identity() {
                    break g;
                }
            };
            let secret = 1 + rng.gen_range_u128(r - 1);
            let d2 = model.odd_curve.scalar_mul(&d1, secret, &mut ops);

            let res_r4 = solve_r4_l2_phi4_cremona_conic_ic(&model, &d1, &d2, r, 0x2026_1210 ^ p)
                .expect("R4-L2 Cremona Conic solve succeeds");
            assert!(res_r4.verified);
            assert_eq!(res_r4.d_hat, secret);
            assert!(res_r4.cremona_conic_deg2_rels > 0);
            assert_eq!(res_r4.relation_ops.jops, 0);
            assert_eq!(res_r4.descent_ops.jops, 0);

            let res_r3 = solve_frozen_r3_phi4_single_node_ic(&model, &d1, &d2, r, 0x2026_1210 ^ p)
                .expect("Frozen-R3 single-node solve succeeds");
            assert!(res_r3.verified);
            assert_eq!(res_r3.d_hat, secret);
            assert_eq!(res_r3.descent_ops.jops, 0);
        }
    }

    #[test]
    fn test_12_r4_l3_bi_gray_split_even_zerowalk_end_to_end_dlp() {
        for &p in &[83u64, 131] {
            let rung = select_general_ordinary_rung(p, 0x4249_4752_0000 ^ p, 500_000);
            let mut ops = OpCounter::default();
            let mut rng = Rng64::new(0x5345_4352_0012 ^ p);
            let secret = 1 + rng.gen_range_u128(rung.r - 1);
            let d2 = rung.curve.scalar_mul(&rung.generator, secret, &mut ops);

            let res_r4 =
                solve_r4_bi_gray_split_even_ic(&rung.curve, &rung.generator, &d2, rung.r, 0x1212)
                    .expect("R4-L3 2D Bi-Gray Split-Even solve succeeds");
            assert!(res_r4.verified);
            assert_eq!(res_r4.d_hat, secret);
            assert!(res_r4.telem.zero_fmul_sign_flips > 0);
            assert_eq!(res_r4.relation_ops.jops, 0);
            assert_eq!(res_r4.descent_ops.jops, 0);

            let res_r3 = solve_frozen_r3_split_even_gray_ic(
                &rung.curve,
                &rung.generator,
                &d2,
                rung.r,
                0x1212,
            )
            .expect("Frozen-R3 Split-Even solve succeeds");
            assert_eq!(res_r3.d_hat, secret);
            assert!(
                res_r4.total_ops.fpm() < res_r3.total_ops.fpm(),
                "R4-L3 2D Bi-Gray ({}) must beat Frozen-R3 Split-Even ({}) at p={p}",
                res_r4.total_ops.fpm(),
                res_r3.total_ops.fpm()
            );
        }
    }

    #[test]
    fn test_13_r4_l4_odd_sieve_zerowalk_end_to_end_and_deg_lt4_target() {
        let rung = select_general_ordinary_rung(131, 0x4F44_445A_0131, 5_000_000);
        let mut ops = OpCounter::default();
        let tables = FieldTables::build(131, &mut ops);
        let fb = FactorBase::build(&rung.curve, &tables, 12, false, &mut ops);

        // Construct a low-degree (`deg u <= 2`) target `d2` inside `<generator>` via `[cofactor] P_0`
        // or test both a random scalar target AND a small scalar target:
        for &secret in &[2u128, 7, rung.r / 3 + 19] {
            let d2 = rung.curve.scalar_mul(&rung.generator, secret, &mut ops);
            let res = solve_odd_sieve_zerowalk_ic(
                &rung.curve,
                &rung.generator,
                &d2,
                rung.r,
                0x4F44_4413,
                true,
            )
            .expect("R4-L4 Odd Zero-Walk solve succeeds");
            assert!(res.verified);
            assert_eq!(res.d_hat, secret);
            assert_eq!(res.relation_ops.jops, 0);
            assert_eq!(res.descent_ops.jops, 0);
        }
        let _ = fb;
    }

    #[test]
    fn test_14_r4_l4_order_free_unimodular_sge_multi_target_k16() {
        let rung = select_general_ordinary_rung(131, 0x4F52_4446_0131, 5_000_000);
        let mut ops = OpCounter::default();
        let mut rng = Rng64::new(0x4D54_3136_0131);
        let mut secrets = Vec::with_capacity(16);
        let mut targets = Vec::with_capacity(16);
        for _ in 0..16 {
            let s = 1 + rng.gen_range_u128(rung.r - 1);
            secrets.push(s);
            targets.push(rung.curve.scalar_mul(&rung.generator, s, &mut ops));
        }

        // Notice `r` is NOT passed into `solve_r4_order_free_unimodular_sge_multi_target_ic`!
        let rep = solve_r4_order_free_unimodular_sge_multi_target_ic(
            &rung.curve,
            &rung.generator,
            &targets,
            0x2026_1210_0014,
        )
        .expect("Order-Free Unimodular-SGE K=16 solve succeeds");
        assert!(rep.all_verified);
        assert_eq!(rep.order_discovered_via_crt, rung.r);
        assert_eq!(rep.d_hats, secrets);
        assert_eq!(rep.zero_walk_descent_jops, 0);
        assert!(rep.unimodular_z_sge.col_shrink_pct > 0.0);
    }

    #[test]
    #[should_panic(expected = "Pure-IC factor-base bound violated")]
    fn test_15_fb_over_sqrt_r_sub_half_guard_enforced() {
        let rung = select_general_ordinary_rung(83, 0x4755_4152_4415, 500_000);
        let mut ops = OpCounter::default();
        let tables = FieldTables::build(83, &mut ops);
        let fb = FactorBase::build(&rung.curve, &tables, 20, false, &mut ops);
        // Passing artificially tiny `r = 997` makes `|B|/sqrt(r) = 20 / 31.57 = 0.633 >= 0.50`:
        let _ = fb.assert_sub_sqrt_bound(997);
    }

    #[test]
    fn test_16_negative_controls_wrong_order_and_identity_generator() {
        let rung = select_general_ordinary_rung(83, 0x4E45_4743_0016, 500_000);
        let mut ops = OpCounter::default();
        let d2 = rung.curve.scalar_mul(&rung.generator, 42, &mut ops);

        // 1. Identity generator D_1 = O rejected:
        assert!(solve_pure_ic_r4(
            PureIcSolverArmR4::R4L3BiGraySplitEven,
            &rung.curve,
            &Div4::IDENTITY,
            &d2,
            Some(rung.r),
            0x1601
        )
        .is_none());

        // 2. Wrong subgroup order r + 2 rejected:
        assert!(solve_pure_ic_r4(
            PureIcSolverArmR4::R4L3BiGraySplitEven,
            &rung.curve,
            &rung.generator,
            &d2,
            Some(rung.r + 2),
            0x1602
        )
        .is_none());
    }

    #[test]
    fn test_17_exact_order_newton_girard_vs_pure_ic_crt() {
        let mut ops = OpCounter::default();
        let p = 23u64;
        let tables = FieldTables::build(p, &mut ops);
        let mut rng = Rng64::new(0x2323_2026_1210);
        let mut checked = 0usize;
        for attempt in 0..64u64 {
            let mut c = [0u64; 10];
            c[9] = 1;
            for slot in c.iter_mut().take(9) {
                *slot = rng.gen_range_u64(p);
            }
            let Ok(curve) = Curve4::new_general_ordinary(p, &c) else {
                continue;
            };
            if crate::order::count_points_fp(&curve, &tables, &mut ops) < 28 {
                continue;
            }
            let (ng_order, l_coeffs) = exact_jacobian_order_newton_girard_small_p(&curve, &tables);
            for k in 0..4 {
                assert_eq!(
                    l_coeffs[k].rem_euclid(p as i128) as u64,
                    curve.lpoly_mod_p[k + 1]
                );
            }
            let Some((crt_order, crt_gcd)) =
                exact_jacobian_order_pure_ic(&curve, &tables, 900 + attempt, &mut ops)
            else {
                continue;
            };
            assert_eq!(ng_order, crt_order);
            assert!(!crt_gcd.is_zero());
            checked += 1;
            if checked >= 2 {
                break;
            }
        }
        assert_eq!(checked, 2);
    }

    #[test]
    fn test_18_deterministic_same_seed_bitwise_op_parity() {
        let rung = select_general_ordinary_rung(83, 0x4445_5431_3800, 500_000);
        let mut ops = OpCounter::default();
        let d2 = rung.curve.scalar_mul(&rung.generator, 12_345, &mut ops);
        let r1 = solve_pure_ic_r4(
            PureIcSolverArmR4::R4L3BiGraySplitEven,
            &rung.curve,
            &rung.generator,
            &d2,
            Some(rung.r),
            0x9999_8888,
        )
        .expect("run 1");
        let r2 = solve_pure_ic_r4(
            PureIcSolverArmR4::R4L3BiGraySplitEven,
            &rung.curve,
            &rung.generator,
            &d2,
            Some(rung.r),
            0x9999_8888,
        )
        .expect("run 2");
        assert_eq!(r1.d_hat, r2.d_hat);
        assert_eq!(r1.total_ops, r2.total_ops);
    }

    #[test]
    fn test_19_aa_paired_control_p131_all_5_pairs() {
        let rung_ctrl = select_general_ordinary_rung(131, 0x5234_0001 ^ 131, 2_000_000);
        let mut ctrl_ops = OpCounter::default();
        for s in 0..5usize {
            let mut rng = Rng64::new(
                0x5234_4734_5345_4300 ^ 0x5555_AAAA ^ (131u64 << 20) ^ ((100 + s) as u64),
            );
            let sec = 2 + rng.gen_range_u128(rung_ctrl.r - 3);
            let d2 = rung_ctrl
                .curve
                .scalar_mul(&rung_ctrl.generator, sec, &mut ctrl_ops);
            let ra = solve_pure_ic_r4(
                PureIcSolverArmR4::R4L3BiGraySplitEven,
                &rung_ctrl.curve,
                &rung_ctrl.generator,
                &d2,
                Some(rung_ctrl.r),
                0xAA01_0000 ^ (s as u64),
            )
            .expect("A/A Stream-Alpha");
            let rb = solve_pure_ic_r4(
                PureIcSolverArmR4::R4L3BiGraySplitEven,
                &rung_ctrl.curve,
                &rung_ctrl.generator,
                &d2,
                Some(rung_ctrl.r),
                0xBB02_7777 ^ (s as u64),
            )
            .expect("A/A Stream-Beta");
            assert!(ra.verified && rb.verified && ra.d_hat == sec && rb.d_hat == sec);
            assert_eq!(ra.descent_jops, 0);
            assert_eq!(rb.descent_jops, 0);
        }
    }
}
