//! Round-3 Pure Index Calculus Genus-4 (`g = 4`) Point Splitting & HECDLP Crate
//! (`hecdlp_pure_ic_r3_g4`).
//!
//! Strictly ordinary, asymmetric, non-special curves (`Aut(C_4) = {+-1}`, Hasse-Witt rank `4`,
//! `j != 0, 1728` on all elliptic/cubic covers, `k > 12`, `|B| < 0.5 * sqrt(r)`), 100% Pure Index
//! Calculus only, zero external dependencies.

pub mod block_wiedemann;
pub mod curve;
pub mod even_gray_sieve;
pub mod field;
pub mod gray_sieve;
pub mod linalg;
pub mod ntt_rem_tree;
pub mod order;
pub mod phi4_nodal_sieve;
pub mod poly;
pub mod solvers;

#[cfg(test)]
mod tests {
    use crate::block_wiedemann::{
        block_wiedemann_full_logs_b4, matrix_berlekamp_massey_b4, BLOCK_B,
    };
    use crate::curve::{
        validate_nonspecial_depressed_cubic, validate_subgroup_order_nonspecial, Curve4,
        CurveAdmissionError, Div4,
    };
    use crate::even_gray_sieve::{
        solve_frozen_r2_split_even_pade_ic, solve_r3_l2_fused_split_even_gray_ic, SplitEvenModel,
    };
    use crate::field::{FieldTables, Fp, ModR, OpCounter, Rng64};
    use crate::ntt_rem_tree::{sweep_ntt_rem_tree_crossover, TwoPrimeNttEngine};
    use crate::order::{
        exact_jacobian_order_newton_girard_small_p, exact_jacobian_order_pure_ic,
        select_general_ordinary_curve_with_min_fb, select_general_ordinary_rung,
    };
    use crate::phi4_nodal_sieve::{
        build_certified_phi4_nodal_quintic_model, discover_affine_ordinary_nodes_cold,
        enumerate_smooth_points_and_node_lines_cold, profile_plane_quintic_pencil_smoothness,
        solve_frozen_r2_phi4_quintic_diem_ic, solve_r3_l3_phi4_nodal_sieve_ic,
    };
    use crate::poly::{all_distinct_fp_roots_deg_le3, Poly, PolyVec};
    use crate::solvers::{
        benchmark_block4_vs_scalar_on_real_jac, solve_pure_ic_r3,
        solve_r3_l4_order_free_multi_target_ic, PureIcSolverArm,
    };

    #[test]
    fn test_01_nonspecial_curve_and_cubic_j_invariant_rejections() {
        let p = 131u64;
        assert_eq!(
            validate_nonspecial_depressed_cubic(p, 0, 7),
            Err(CurveAdmissionError::SpecialCubicJInvariant0)
        );
        assert_eq!(
            validate_nonspecial_depressed_cubic(p, 5, 0),
            Err(CurveAdmissionError::SpecialCubicJInvariant1728)
        );
        // Singular depressed cubic: a = -3 = 128, b = 2 => 4*(-27) + 27*4 = 0:
        assert_eq!(
            validate_nonspecial_depressed_cubic(p, p - 3, 2),
            Err(CurveAdmissionError::SingularDepressedCubic)
        );
        let j_ok = validate_nonspecial_depressed_cubic(p, 5, 11).expect("valid cubic");
        assert_ne!(j_ok, 0);
        assert_ne!(j_ok, 1728 % p);

        // Reject isotrivial y^2 = x^9 + 5:
        assert!(matches!(
            Curve4::new_general_ordinary(p, &[5, 0, 0, 0, 0, 0, 0, 0, 0, 1]),
            Err(CurveAdmissionError::IsotrivialOrSpecialSymmetry(_))
        ));
        // Reject semi-isotrivial y^2 = x^9 + 3 x + 5:
        assert!(matches!(
            Curve4::new_general_ordinary(p, &[5, 3, 0, 0, 0, 0, 0, 0, 0, 1]),
            Err(CurveAdmissionError::IsotrivialOrSpecialSymmetry(_))
        ));
        // Reject shifted isotrivial (x + 2)^9 + 7:
        let fp = Fp::new(p);
        let mut ops = OpCounter::default();
        let x_plus_2 = Poly::from_slice(&[2, 1]);
        let mut pow9 = Poly::constant(1);
        for _ in 0..9 {
            pow9 = pow9.mul(&x_plus_2, &fp, &mut ops);
        }
        pow9.c[0] = fp.add(pow9.c[0], 7, &mut ops);
        let mut shifted_iso = [0u64; 10];
        shifted_iso.copy_from_slice(&pow9.c[..10]);
        assert!(matches!(
            Curve4::new_general_ordinary(p, &shifted_iso),
            Err(CurveAdmissionError::IsotrivialOrSpecialSymmetry(_))
        ));
        // Reject singular non-squarefree nonic (multiple root at x = 0: c0 = c1 = 0):
        assert_eq!(
            Curve4::new_general_ordinary(p, &[0, 0, 3, 5, 7, 11, 13, 17, 19, 1]),
            Err(CurveAdmissionError::SingularNonSquarefree)
        );
        // Reject anomalous and low-embedding-degree subgroups:
        assert_eq!(
            validate_subgroup_order_nonspecial(p, (p as u128).pow(4), 1009),
            Err(CurveAdmissionError::AnomalousOrder)
        );
        assert_eq!(
            validate_subgroup_order_nonspecial(p, 123_456_789, p as u128),
            Err(CurveAdmissionError::AnomalousOrder)
        );
        // r = 13 divides p - 1 = 130 => embedding degree k = 1:
        assert_eq!(
            validate_subgroup_order_nonspecial(p, 13 * 997, 13),
            Err(CurveAdmissionError::LowEmbeddingDegree(1))
        );
    }

    #[test]
    fn test_02_pure_ic_jacobian_order_matches_newton_girard_small_p() {
        let p = 23u64;
        let mut ops = OpCounter::default();
        let tables = FieldTables::build(p, &mut ops);
        let mut rng = Rng64::new(0x2323_2026_1209);
        let mut checked = 0usize;

        for attempt in 0..64 {
            let mut coeffs = [0u64; 10];
            coeffs[9] = 1;
            for c in coeffs.iter_mut().take(9) {
                *c = rng.gen_range_u64(p);
            }
            let Ok(curve) = Curve4::new_general_ordinary(p, &coeffs) else {
                continue;
            };
            if crate::order::count_points_fp(&curve, &tables, &mut ops) < 28 {
                continue;
            }
            let (jac_truth, l_coeffs) = exact_jacobian_order_newton_girard_small_p(&curve, &tables);
            for k in 0..4 {
                assert_eq!(
                    l_coeffs[k].rem_euclid(p as i128) as u64,
                    curve.lpoly_mod_p[k + 1]
                );
            }
            let Some((jac_ic, crt_gcd)) =
                exact_jacobian_order_pure_ic(&curve, &tables, 900 + attempt, &mut ops)
            else {
                continue;
            };
            assert_eq!(jac_ic, jac_truth);
            assert!(!crt_gcd.is_zero());
            checked += 1;
            if checked >= 2 {
                break;
            }
        }
        assert_eq!(checked, 2);
    }

    #[test]
    fn test_03_r3_l1_two_prime_ntt_mul_and_honest_op_charging() {
        let fp = Fp::new(2039);
        let mut setup_ops = OpCounter::default();
        let ntt = TwoPrimeNttEngine::build(1024, &mut setup_ops);
        assert!(setup_ops.fmul > 0 && setup_ops.finv > 0);

        let mut rng = Rng64::new(0x4E54_5432_5052_494D);
        for &(na, nb) in &[(1usize, 1usize), (17, 29), (64, 64), (130, 195), (257, 300)] {
            let mut a: Vec<u64> = (0..na).map(|_| rng.gen_range_u64(fp.p)).collect();
            let mut b: Vec<u64> = (0..nb).map(|_| rng.gen_range_u64(fp.p)).collect();
            if *a.last().unwrap() == 0 {
                *a.last_mut().unwrap() = 1;
            }
            if *b.last().unwrap() == 0 {
                *b.last_mut().unwrap() = 1;
            }

            let mut ops_ntt = OpCounter::default();
            let prod_ntt = ntt.poly_mul_2prime_ntt_raw(&a, &b, &fp, &mut ops_ntt);
            assert!(ops_ntt.fmul > 0, "NTT multiplications must be charged");

            let mut ops_sb = OpCounter::default();
            let pv_a = PolyVec { c: a };
            let pv_b = PolyVec { c: b };
            let prod_sb = pv_a.mul_schoolbook_karatsuba(&pv_b, &fp, &mut ops_sb);
            assert_eq!(prod_ntt, prod_sb.c);
        }
    }

    #[test]
    fn test_04_r3_l1_newton_reciprocal_div_rem_ntt_exactness_and_crossover() {
        let fp = Fp::new(4093);
        let mut setup_ops = OpCounter::default();
        let ntt = TwoPrimeNttEngine::build(4096, &mut setup_ops);
        let mut rng = Rng64::new(0x4449_5652_454D_4E54);

        for &(deg_a, deg_b) in &[(15usize, 7usize), (80, 41), (255, 128), (1023, 512)] {
            let mut a: Vec<u64> = (0..=deg_a).map(|_| rng.gen_range_u64(fp.p)).collect();
            a[deg_a] = 1 + rng.gen_range_u64(fp.p - 1);
            let mut b: Vec<u64> = (0..=deg_b).map(|_| rng.gen_range_u64(fp.p)).collect();
            b[deg_b] = 1; // monic

            let mut ops_ntt = OpCounter::default();
            let (q, r) = ntt.div_rem_ntt(&a, &b, &fp, &mut ops_ntt);
            assert!(r.len() <= deg_b);

            let mut ops_sb = OpCounter::default();
            let pv_a = PolyVec { c: a.clone() };
            let pv_b = PolyVec { c: b.clone() };
            let r_sb = pv_a.rem_monic_schoolbook(&pv_b, &fp, &mut ops_sb);
            assert_eq!(r, r_sb.c);

            // Check A == B * Q + R directly:
            let mut ops_chk = OpCounter::default();
            let bq = ntt.poly_mul_ntt(&b, &q, &fp, &mut ops_chk);
            let max_l = bq.len().max(r.len());
            let mut recon = vec![0u64; max_l];
            for (i, slot) in recon.iter_mut().enumerate().take(max_l) {
                let x = bq.get(i).copied().unwrap_or(0);
                let y = r.get(i).copied().unwrap_or(0);
                *slot = fp.add(x, y, &mut ops_chk);
            }
            while recon.last() == Some(&0) {
                recon.pop();
            }
            assert_eq!(recon, a);

            // At (1023, 512), 2-prime NTT + Newton reciprocal must beat quadratic schoolbook division!
            if deg_b == 512 {
                assert!(
                    ops_ntt.fpm() < ops_sb.fpm(),
                    "NTT div_rem ({}) must beat schoolbook ({}) at deg 512",
                    ops_ntt.fpm(),
                    ops_sb.fpm()
                );
            }
        }
    }

    #[test]
    fn test_05_r3_l1_batch_classification_100pct_parity_and_large_b_win() {
        // 1. Sub-crossover / transition regime (p = 1021, |B| = 256): verify 100% 3-way parity!
        let curve_1021 = select_general_ordinary_curve_with_min_fb(1021, 0x1021_2026, 256);
        let rows_256 =
            sweep_ntt_rem_tree_crossover(&curve_1021, 256, 0x55AA_1021, 256, &[16, 64, 256]);
        assert_eq!(rows_256.len(), 3);
        for row in &rows_256 {
            assert!(
                row.exact_100pct_parity,
                "100% decision parity required at |B|=256, M={}",
                row.batch_size_m
            );
        }

        // 2. Super-crossover regime (p = 4093, |B| = 1024, M = 512): 2-prime NTT + Newton reciprocal
        //    genuinely crosses over and decisively beats Frozen-R2 schoolbook remainder tree!
        let curve_4093 = select_general_ordinary_curve_with_min_fb(4093, 0x4093_2026, 1024);
        let rows_1024 = sweep_ntt_rem_tree_crossover(&curve_4093, 1024, 0x55AA_4093, 512, &[512]);
        assert_eq!(rows_1024.len(), 1);
        let m512 = &rows_1024[0];
        assert!(m512.exact_100pct_parity);
        assert!(
            m512.ntt_tree_fpm_per_cand < m512.frozen_schoolbook_tree_fpm_per_cand,
            "NTT tree ({:.1}) must beat Frozen-R2 schoolbook tree ({:.1}) at |B|=1024, M=512",
            m512.ntt_tree_fpm_per_cand,
            m512.frozen_schoolbook_tree_fpm_per_cand
        );
    }

    #[test]
    fn test_06_r3_l1_e2e_coordinate_only_hecdlp_solve() {
        let rung = select_general_ordinary_rung(83, 0x8300_2026, 100_000);
        let mut ops = OpCounter::default();
        let secret_d = 314_159u128 % rung.r;
        let d2 = rung.curve.scalar_mul(&rung.generator, secret_d, &mut ops);

        let rep = solve_pure_ic_r3(
            PureIcSolverArm::R3L1NttRemTree,
            &rung.curve,
            &rung.generator,
            &d2,
            Some(rung.r),
            0x7711,
        )
        .expect("R3-L1 NTT remainder-tree IC solve succeeded");
        assert!(rep.verified);
        assert_eq!(rep.d_hat, secret_d);
    }

    #[test]
    fn test_07_r3_l2_fused_split_even_gray_sieve_beats_frozen_r2_split_even() {
        let rung = select_general_ordinary_rung(131, 0x1310_2026, 500_000);
        let mut ops = OpCounter::default();
        let tables = FieldTables::build(rung.curve.p(), &mut ops);
        let even = SplitEvenModel::from_odd_curve(&rung.curve, &tables, &mut ops)
            .expect("split-even model constructed");
        assert!(even.e4.is_zero() || even.e4.deg() <= 4);

        let secret_d = 2_718_281u128 % rung.r;
        let d2 = rung.curve.scalar_mul(&rung.generator, secret_d, &mut ops);

        let r2_even = solve_frozen_r2_split_even_pade_ic(
            &rung.curve,
            &rung.generator,
            &d2,
            rung.r,
            0x4242,
            3,
        )
        .expect("Frozen-R2 split-even Pade solved");
        let r3_even = solve_r3_l2_fused_split_even_gray_ic(
            &rung.curve,
            &rung.generator,
            &d2,
            rung.r,
            0x4242,
            3,
        )
        .expect("R3-L2 fused split-even Gray-code Pade solved");

        assert_eq!(r2_even.d_hat, secret_d);
        assert_eq!(r3_even.d_hat, secret_d);
        assert!(r3_even.telem.principal_identities_checked >= 4);
        assert!(
            r3_even.total_ops.fpm() * 3 < r2_even.total_ops.fpm(),
            "R3-L2 ({}) must dramatically beat Frozen-R2-SplitEvenPade ({})",
            r3_even.total_ops.fpm(),
            r2_even.total_ops.fpm()
        );
    }

    #[test]
    fn test_08_all_distinct_fp_roots_deg_le3_exhaustive_small_p() {
        let p = 31u64;
        let mut ops = OpCounter::default();
        let tables = FieldTables::build(p, &mut ops);
        let mut rng = Rng64::new(0xC0B1_C031);

        for _ in 0..200 {
            let deg = 1 + (rng.next_u64() as usize % 3);
            let mut c = [0u64; 4];
            for slot in c.iter_mut().take(deg) {
                *slot = rng.gen_range_u64(p);
            }
            c[deg] = 1 + rng.gen_range_u64(p - 1);
            let poly = Poly::from_slice(&c[..=deg]);

            let got = all_distinct_fp_roots_deg_le3(&tables, &poly, &mut ops);
            let mut truth: Vec<u64> = (0..p)
                .filter(|&x| poly.eval(x, &tables.fp, &mut ops) == 0)
                .collect();
            truth.sort_unstable();
            assert_eq!(got, truth);
        }
    }

    #[test]
    fn test_09_r3_l3_phi4_ordinary_node_discovery_and_fibration_point_parity() {
        let p = 131u64;
        let mut ops = OpCounter::default();
        let model = build_certified_phi4_nodal_quintic_model(p, 0x5048_0131, 1, &mut ops)
            .expect("certified nodal Phi_4 model built");
        assert_eq!(model.quartic_rank, 15);
        assert_eq!(model.quintic_rank, 20);
        assert_ne!(model.cubic_j_invariant, 0);
        assert_ne!(model.cubic_j_invariant, 1728 % p);

        let tables = FieldTables::build(p, &mut ops);
        let mut cold_node_ops = OpCounter::default();
        let nodes =
            discover_affine_ordinary_nodes_cold(&model.quintic_coeffs, &tables, &mut cold_node_ops);
        assert!(!nodes.is_empty());

        let mut fib_ops = OpCounter::default();
        let (pts_fibration, triples) = enumerate_smooth_points_and_node_lines_cold(
            &model.quintic_coeffs,
            &nodes[0],
            &tables,
            &mut fib_ops,
        );
        let mut grid_ops = OpCounter::default();
        let pts_grid = model.smooth_affine_quintic_points_grid_op2(&mut grid_ops);

        assert_eq!(
            pts_fibration, pts_grid,
            "Node fibration must enumerate 100% identical smooth points"
        );
        assert!(
            !triples.is_empty(),
            "Node pencil must harvest deg-3 cubic triples"
        );

        let prof = profile_plane_quintic_pencil_smoothness(&model);
        assert!(
            prof.node_split_rate > prof.pointed_split_rate * 2.0,
            "Node-anchored deg-3 split rate ({:.4}) must jump far above pointed deg-4 ({:.4})",
            prof.node_split_rate,
            prof.pointed_split_rate
        );
    }

    #[test]
    fn test_10_r3_l3_phi4_nodal_sieve_e2e_beats_frozen_r2_phi4() {
        let p = 181u64;
        let mut ops = OpCounter::default();
        let tables = FieldTables::build(p, &mut ops);
        let mut solved_both = false;
        for stry in 0..16u64 {
            let Ok(model) = build_certified_phi4_nodal_quintic_model(
                p,
                0x5150_0000 + p + stry * 17,
                1,
                &mut ops,
            ) else {
                continue;
            };
            let Some((jac_order, _)) =
                exact_jacobian_order_pure_ic(&model.odd_curve, &tables, 0x9181 + stry, &mut ops)
            else {
                continue;
            };
            let r = crate::order::prime_factors_u128(jac_order)
                .last()
                .unwrap()
                .0;
            if r < 100_000 {
                continue;
            }
            let cof = jac_order / r;
            let mut rng = Rng64::new(0x1810_9999 ^ stry);
            let d1 = loop {
                let cand = model.odd_curve.scalar_mul(
                    &model
                        .odd_curve
                        .random_divisor(&tables.sqrt, &mut rng, &mut ops),
                    cof,
                    &mut ops,
                );
                if !cand.is_identity() {
                    break cand;
                }
            };
            let secret_d = 123_456u128 % r;
            let d2 = model.odd_curve.scalar_mul(&d1, secret_d, &mut ops);

            let Some(r2_res) = solve_frozen_r2_phi4_quintic_diem_ic(&model, &d1, &d2, r, 0x8801, 3)
            else {
                continue;
            };
            let r3_res = solve_r3_l3_phi4_nodal_sieve_ic(&model, &d1, &d2, r, 0x8801, 3)
                .expect("R3-L3 nodal Phi_4 solved");

            assert_eq!(r2_res.d_hat, secret_d);
            assert_eq!(r3_res.d_hat, secret_d);
            assert!(r3_res.node_deg3_rels > 0);
            assert!(
                r3_res.total_ops.fpm() < r2_res.total_ops.fpm(),
                "R3-L3 nodal Phi_4 ({}) must beat Frozen-R2 Phi_4 ({})",
                r3_res.total_ops.fpm(),
                r2_res.total_ops.fpm()
            );
            solved_both = true;
            break;
        }
        assert!(
            solved_both,
            "both Frozen-R2 and R3-L3 Phi_4 solved at p=181"
        );
    }

    #[test]
    fn test_17_r3_l3_phi4_nodal_sieve_solves_p131_coordinate_only() {
        let p = 131u64;
        let mut ops = OpCounter::default();
        let tables = FieldTables::build(p, &mut ops);
        let mut solved_p131 = false;
        for stry in 0..24u64 {
            let Ok(model) = build_certified_phi4_nodal_quintic_model(
                p,
                0x5150_0000 + p + stry * 17,
                1,
                &mut ops,
            ) else {
                continue;
            };
            let Some((jac_order, _)) =
                exact_jacobian_order_pure_ic(&model.odd_curve, &tables, 0x6160 + stry, &mut ops)
            else {
                continue;
            };
            let r = crate::order::prime_factors_u128(jac_order)
                .last()
                .unwrap()
                .0;
            if r < 1_000_000 {
                continue;
            }
            let cof = jac_order / r;
            let mut rng = Rng64::new(0x1310_9999 ^ stry);
            let d1 = loop {
                let cand = model.odd_curve.scalar_mul(
                    &model
                        .odd_curve
                        .random_divisor(&tables.sqrt, &mut rng, &mut ops),
                    cof,
                    &mut ops,
                );
                if !cand.is_identity() {
                    break cand;
                }
            };
            let secret_d = 123_456u128 % r;
            let d2 = model.odd_curve.scalar_mul(&d1, secret_d, &mut ops);
            if let Some(r3_res) = solve_r3_l3_phi4_nodal_sieve_ic(&model, &d1, &d2, r, 0x8801, 3) {
                assert_eq!(r3_res.d_hat, secret_d);
                assert!(r3_res.node_deg3_rels > 0);
                solved_p131 = true;
                break;
            }
        }
        assert!(
            solved_p131,
            "R3-L3 nodal Phi_4 solved p=131 coordinate-only"
        );
    }

    #[test]
    fn test_11_r3_l4_matrix_berlekamp_massey_b4_exact_recurrence() {
        let r = 1_000_003u128;
        let mr = ModR::new(r);
        let mut ops = OpCounter::default();
        let mut rng = Rng64::new(0x424D_3458_3400);

        // Build a synthetic 20 x 20 singular matrix B (rank 19) and verify `matrix_berlekamp_massey_b4`
        // annihilates `S_t = U^T B^t Z`:
        let n = 20usize;
        let mut b_mat = vec![vec![0u128; n]; n];
        for row in b_mat.iter_mut().take(n - 1) {
            for entry in row.iter_mut() {
                *entry = rng.gen_range_u128(r);
            }
        }
        // Make last row equal to row 0 so B is singular:
        b_mat[n - 1] = b_mat[0].clone();

        let mut z: Vec<[u128; BLOCK_B]> = (0..n)
            .map(|_| {
                [
                    rng.gen_range_u128(r),
                    rng.gen_range_u128(r),
                    rng.gen_range_u128(r),
                    rng.gen_range_u128(r),
                ]
            })
            .collect();
        let t_len = 2 * (n / BLOCK_B) + 6;
        let mut seq = Vec::with_capacity(t_len);
        for _ in 0..t_len {
            let mut s_mat = [[0u128; BLOCK_B]; BLOCK_B];
            s_mat[..BLOCK_B].copy_from_slice(&z[..BLOCK_B]);
            seq.push(s_mat);
            let mut next_z = vec![[0u128; BLOCK_B]; n];
            for i in 0..n {
                for j in 0..n {
                    let bij = b_mat[i][j];
                    if bij != 0 {
                        for lane in 0..BLOCK_B {
                            let p = mr.mul(bij, z[j][lane], &mut ops);
                            next_z[i][lane] = mr.add(next_z[i][lane], p, &mut ops);
                        }
                    }
                }
            }
            z = next_z;
        }

        let cands = matrix_berlekamp_massey_b4(&seq, &mr, &mut ops);
        assert!(!cands.is_empty());
        let best = &cands[0];
        for t in (best.nom_deg + 1)..t_len {
            let mut acc = [0u128; BLOCK_B];
            for (j, &cj) in best.coeffs.iter().enumerate() {
                if j <= t {
                    for row in 0..BLOCK_B {
                        for col in 0..BLOCK_B {
                            let prod = mr.mul(seq[t - j][row][col], cj[col], &mut ops);
                            acc[row] = mr.add(acc[row], prod, &mut ops);
                        }
                    }
                }
            }
            assert_eq!(acc, [0u128; BLOCK_B]);
        }
    }

    #[test]
    fn test_12_r3_l4_block_wiedemann_4x_pass_reduction_and_parity() {
        let rung = select_general_ordinary_rung(251, 0x2510_2026, 1_000_000);
        let cmp = benchmark_block4_vs_scalar_on_real_jac(
            &rung.curve,
            &rung.generator,
            rung.r,
            0x4257_0251,
            3,
        )
        .expect("Block vs Scalar Wiedemann comparison succeeded");
        assert!(cmp.exact_log_vector_parity);
        assert!(
            cmp.spmv_pass_reduction_ratio >= 3.2,
            "Block Wiedemann b=4 must cut sequential SpMV passes by ~4x (got {:.2}x: {} -> {})",
            cmp.spmv_pass_reduction_ratio,
            cmp.scalar_total_passes,
            cmp.block4_total_passes
        );
        assert!(
            cmp.block4_fpm < cmp.scalar_fpm,
            "Block Wiedemann FPM ({}) must beat Scalar Wiedemann FPM ({})",
            cmp.block4_fpm,
            cmp.scalar_fpm
        );
    }

    #[test]
    fn test_13_r3_l4_order_free_multi_target_k1_k4_k16_recovery() {
        let rung = select_general_ordinary_rung(83, 0x8300_2026, 100_000);
        let mut ops = OpCounter::default();
        let mut rng = Rng64::new(0x4B31_3654_4754);

        let mut secrets = Vec::with_capacity(16);
        let mut targets = Vec::with_capacity(16);
        for i in 0..16 {
            let sk = if i == 0 {
                0
            } else if i == 1 {
                1
            } else {
                2 + rng.gen_range_u128(rung.r - 2)
            };
            secrets.push(sk);
            targets.push(rung.curve.scalar_mul(&rung.generator, sk, &mut ops));
        }

        let rep_k1 = solve_r3_l4_order_free_multi_target_ic(
            &rung.curve,
            &rung.generator,
            &targets[2..3],
            None,
            0x9901,
        )
        .expect("Order-free K=1 solved");
        assert_eq!(rep_k1.order_discovered_via_crt, rung.r);
        assert_eq!(rep_k1.d_hats, &secrets[2..3]);

        let rep_k4 = solve_r3_l4_order_free_multi_target_ic(
            &rung.curve,
            &rung.generator,
            &targets[..4],
            None,
            0x9901,
        )
        .expect("Order-free K=4 solved");
        assert_eq!(rep_k4.d_hats, &secrets[..4]);

        let rep_k16 = solve_r3_l4_order_free_multi_target_ic(
            &rung.curve,
            &rung.generator,
            &targets,
            None,
            0x9901,
        )
        .expect("Order-free K=16 solved");
        assert!(rep_k16.all_verified);
        assert_eq!(rep_k16.d_hats, secrets);
        assert!(
            rep_k16.amortized_fpm_per_target * 5.0 < rep_k1.amortized_fpm_per_target,
            "K=16 amortized FPM/target ({:.0}) must drop sharply below K=1 ({:.0})",
            rep_k16.amortized_fpm_per_target,
            rep_k1.amortized_fpm_per_target
        );
    }

    #[test]
    fn test_14_unused_column_stripping_in_block_wiedemann() {
        let r = 65_537u128;
        let mr = ModR::new(r);
        let mut ops = OpCounter::default();
        let mut rng = Rng64::new(0x0043_4F4C_5354_5250);
        // Column 1 is deliberately completely untouched (`0` nnz); col 0 = 5 * col 2:
        // Row 0: col 0 - 5 * col 2 == 0 => v[0] = 5 * v[2] when v[2] = 1!
        let rows = vec![vec![(0usize, 1u128), (2usize, r - 5)]];
        let (v, _) =
            block_wiedemann_full_logs_b4(&rows, 3, 2, &mr, &mut rng, &mut ops).expect("solved");
        assert_eq!(v[2], 1);
        assert_eq!(v[0], 5);
        assert_eq!(v[1], 0);
    }

    #[test]
    fn test_15_negative_controls_reject_invalid_inputs() {
        let rung = select_general_ordinary_rung(53, 0x5300_2026, 50_000);
        let mut ops = OpCounter::default();
        let d2 = rung.curve.scalar_mul(&rung.generator, 42, &mut ops);

        // 1. Identity generator D_1 = O rejected:
        assert!(solve_pure_ic_r3(
            PureIcSolverArm::R3L2FusedSplitEvenGray,
            &rung.curve,
            &Div4::IDENTITY,
            &d2,
            Some(rung.r),
            123
        )
        .is_none());

        // 2. Corrupted off-curve divisor rejected:
        let mut bad_div = d2;
        bad_div.v[0] = (bad_div.v[0] + 1) % rung.curve.p();
        assert!(solve_pure_ic_r3(
            PureIcSolverArm::R3L2FusedSplitEvenGray,
            &rung.curve,
            &rung.generator,
            &bad_div,
            Some(rung.r),
            123
        )
        .is_none());

        // 3. Wrong prime subgroup order r' != ord(D_1) rejected:
        assert!(solve_pure_ic_r3(
            PureIcSolverArm::R3L2FusedSplitEvenGray,
            &rung.curve,
            &rung.generator,
            &d2,
            Some(rung.r + 2),
            123
        )
        .is_none());

        // 4. Order-free multi-target rejects empty target slice:
        assert!(solve_r3_l4_order_free_multi_target_ic(
            &rung.curve,
            &rung.generator,
            &[],
            None,
            123
        )
        .is_none());
    }

    #[test]
    fn test_16_bitwise_deterministic_replay_across_all_r3_leads() {
        let rung = select_general_ordinary_rung(83, 0x8300_2026, 100_000);
        let mut ops = OpCounter::default();
        let d2 = rung
            .curve
            .scalar_mul(&rung.generator, 77_777 % rung.r, &mut ops);

        for arm in [
            PureIcSolverArm::R3L1NttRemTree,
            PureIcSolverArm::R3L2FusedSplitEvenGray,
            PureIcSolverArm::R3L4OddGrayBlockWiedemann,
            PureIcSolverArm::R3L4OrderFreeFullKernel,
        ] {
            let r_a =
                solve_pure_ic_r3(arm, &rung.curve, &rung.generator, &d2, Some(rung.r), 0xBEEF)
                    .expect("run A succeeded");
            let r_b =
                solve_pure_ic_r3(arm, &rung.curve, &rung.generator, &d2, Some(rung.r), 0xBEEF)
                    .expect("run B succeeded");
            assert_eq!(r_a.d_hat, r_b.d_hat);
            assert_eq!(r_a.total_ops, r_b.total_ops);
            assert_eq!(r_a.relation_ops, r_b.relation_ops);
            assert_eq!(r_a.la_ops, r_b.la_ops);
        }
    }
}
