#![forbid(unsafe_code)]
//! Round-5 Pure Index-Calculus Genus-8 (`g = 8`) Frontier Library.
//!
//! Strictly pure index calculus on general ordinary non-special genus-8 curves
//! (`j != 0, 1728`, `Aut = {+-1}`, Cartier-Manin rank `8`, `|B| < 0.5 * sqrt(r)`,
//! zero random/sequential group-walk steps).

pub mod bernstein_tree;
pub mod bi_gray_sge;
pub mod bigint;
pub mod block_wiedemann;
pub mod block_wiedemann_r4;
pub mod curve;
pub mod even_gray_sieve;
pub mod fast_km_octic_r5;
pub mod field;
pub mod gray_sieve;
pub mod linalg;
pub mod ntt_tree;
pub mod order;
pub mod pade_even;
pub mod pellet_ntt;
pub mod phi8_adjoint_r4;
pub mod phi8_node_pencil;
pub mod phi8_octic;
pub mod sign_split_bw_r5;
pub mod solvers;
pub mod solvers_r5;
pub mod splitting;

#[cfg(test)]
mod tests {
    use crate::bi_gray_sge::{
        backsubstitute_sge_logs, project_target_to_sge_core, unimodular_markowitz_sge,
        BiGrayEvenSieve,
    };
    use crate::bigint::{Prng, U256};
    use crate::block_wiedemann_r4::verify_right_nullvector_int;
    use crate::curve::{
        validate_non_special_elliptic_j, validate_subgroup, Curve8, Div8, DEG_F, GENUS,
    };
    use crate::fast_km_octic_r5::{
        certify_octic_prime_subgroup_fast, run_phi8_r5_2hit_census, scan_adjoint_quartic_2hit_deg4,
        solve_phi8_r5_dlp, FastKmOctic8,
    };
    use crate::field::{Fp, Poly};
    use crate::linalg::{normalize_int_row, IntRow};
    use crate::order::sample_ordinary_general_with_r;
    use crate::pade_even::EvenModel8;
    use crate::pellet_ntt::{
        pellet_is_fully_split_monic, PelletPrefilterStats, ScaledNttProductTree,
    };
    use crate::phi8_octic::{KhuriMakdisiOctic, PlaneOctic8};
    use crate::sign_split_bw_r5::{
        solve_bw_sign_split_const, solve_right_nullvector_sign_split_adaptive,
        solve_scalar_sign_split_delayed, SignSplitCsr,
    };
    use crate::solvers::solve_r4_order_free_multi_target;
    use crate::solvers_r5::{fit_log_log_ols, solve_r5_jacobian_logarithm, R5SolverMethod};
    use crate::splitting::{FactorBase1, SplitDecomposition};

    fn sample_instance(curve: &Curve8, r: U256, cof: U256, seed: u64) -> (Div8, Div8, U256) {
        let mut rng = Prng::new(seed ^ 0x5EED_8005);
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

    #[test]
    fn test_01_curve_exclusion_guards_j_0_1728_and_special_models() {
        assert!(validate_non_special_elliptic_j(101, 0, 7).is_err());
        assert!(validate_non_special_elliptic_j(101, 5, 0).is_err());
        assert!(validate_non_special_elliptic_j(101, 1, 2).is_ok());
        assert!(Curve8::new_general_ordinary(
            31,
            &[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1]
        )
        .is_err());
        assert!(Curve8::new_general_ordinary(
            31,
            &[3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1]
        )
        .is_err());
        assert!(validate_subgroup(31, U256::from_u64(31 * 101), U256::from_u64(31), None).is_err());
        assert!(validate_subgroup(31, U256::from_u64(101), U256::from_u64(101), Some(6)).is_err());
    }

    #[test]
    fn test_02_fast_km_octic8_exact_isomorphism_vs_r4_khuri_makdisi() {
        let (octic, cert) =
            PlaneOctic8::sample_certified(73, 0xF508_0073, 95).expect("octic p=73 must certify");
        assert_eq!(cert.extra_singularities_over_fbar, 0);
        let km_r4 = KhuriMakdisiOctic::build(&octic).expect("R4 KM build p=73");
        let km_r5 = FastKmOctic8::build(&octic).expect("R5 FastKmOctic8 build p=73");
        assert_eq!(km_r5.d0, 17);
        assert_eq!(km_r5.dim_v1, 10);
        assert_eq!(km_r5.dim_v2, 27);
        assert_eq!(km_r5.dim_v3, 44);
        assert_eq!(km_r5.n_eval, 71);

        let k = &octic.k;
        let p1_r4 = km_r4.point_divisor(k, 1);
        let p1_r5 = km_r5.point_divisor(k, 1);
        let p2_r5 = km_r5.point_divisor(k, 2);

        let s12 = km_r5.add(k, &p1_r5, &p2_r5);
        let s21 = km_r5.add(k, &p2_r5, &p1_r5);
        assert!(km_r5.equiv(k, &s12, &s21));
        let neg_s12 = km_r5.neg(k, &s12);
        assert!(km_r5.is_zero(k, &km_r5.add(k, &s12, &neg_s12)));

        let mut step = km_r5.zero_div.clone();
        for s in 1u64..=11 {
            step = km_r5.add(k, &step, &p1_r5);
            let mul = km_r5.mul_u256(k, &p1_r5, U256::from_u64(s));
            assert!(
                km_r5.equiv(k, &step, &mul),
                "mul_u256 mismatch at scalar {s}"
            );
        }

        let sc = U256::from_u64(713);
        let ops_a = k.ops();
        let m_r4 = km_r4.mul_u256(k, &p1_r4, sc);
        let fpm_r4 = k.ops().delta_since(ops_a).fpm();

        let ops_b = k.ops();
        let m_r5 = km_r5.mul_u256(k, &p1_r5, sc);
        let fpm_r5 = k.ops().delta_since(ops_b).fpm();

        eprintln!(
            "  [test_02] FastKmOctic8 vs R4 KM mul(713): r5={fpm_r5} vs r4={fpm_r4} ({:.2}x speedup!)",
            (fpm_r4 as f64) / (fpm_r5 as f64)
        );
        assert!(!km_r4.is_zero(k, &m_r4));
        assert!(!km_r5.is_zero(k, &m_r5));
        assert!(
            fpm_r5 * 3 < fpm_r4,
            "FastKmOctic8 must be >3x faster than R4 KM (r5={fpm_r5}, r4={fpm_r4})"
        );

        let (d1_r5, r_r5, ord_r5) =
            certify_octic_prime_subgroup_fast(&octic, &km_r5, 0x5573).expect("certify p=73");
        assert!(km_r5.is_zero(k, &km_r5.mul_u256(k, &p1_r5, ord_r5)));
        assert!(km_r4.is_zero(k, &km_r4.mul_u256(k, &p1_r4, ord_r5)));
        assert!(!km_r5.is_zero(k, &d1_r5));
        assert!(r_r5.bits() >= 20);
    }

    #[test]
    fn test_03_sign_split_csr_bw_b1_b4_b8_b16_u128_and_u320() {
        let k = Fp::new(257);
        let r45 = U256::from_u64(35_184_372_088_891);
        for &(n_cols, b_mode) in &[(14usize, 1usize), (32, 4), (60, 8), (192, 16)] {
            let mut rng = Prng::new(0xB505_0000 ^ (n_cols as u64));
            let mut int_w = vec![0i64; n_cols];
            for (i, slot) in int_w.iter_mut().enumerate() {
                *slot = if i % 3 == 0 {
                    1
                } else if i % 3 == 1 {
                    -1
                } else {
                    2
                };
            }
            let mut rows: Vec<IntRow> = Vec::with_capacity(n_cols + 12);
            for ri in 0..(n_cols + 12) {
                let mut row: IntRow = Vec::new();
                let mut sum = 0i64;
                for j in 0..5 {
                    let col = (ri * 7 + j * 13 + (rng.next_u64() as usize)) % n_cols;
                    let c = if (rng.next_u64() & 1) == 0 { 1i64 } else { -1 };
                    row.push((col, c));
                    sum += c * int_w[col];
                }
                let fix_col = (ri * 3) % (n_cols - (n_cols % 3));
                row.push((fix_col, -sum));
                let norm = normalize_int_row(&row);
                if !norm.is_empty() {
                    rows.push(norm);
                }
            }
            let csr = SignSplitCsr::from_int_rows(&rows, n_cols);
            assert!(csr.unit_pm1_pct() > 60.0);

            let rec = match b_mode {
                1 => solve_scalar_sign_split_delayed(&rows, n_cols, r45, 0x1111, &k),
                4 => solve_bw_sign_split_const::<4>(&rows, n_cols, r45, 0x4444, &k),
                8 => solve_bw_sign_split_const::<8>(&rows, n_cols, r45, 0x8888, &k),
                16 => solve_bw_sign_split_const::<16>(&rows, n_cols, r45, 0x1616, &k),
                _ => unreachable!(),
            }
            .unwrap_or_else(|| panic!("Sign-Split BW b={b_mode} failed at n={n_cols}"));
            assert_eq!(rec.block_size, b_mode);
            assert!(verify_right_nullvector_int(&rows, &rec.nullvec, r45));
        }

        let r65 = U256::from_u128(36_893_488_147_419_103_283u128);
        let n_cols = 52usize;
        let mut rng = Prng::new(0x65B1_7005);
        let mut rows: Vec<IntRow> = Vec::with_capacity(n_cols + 10);
        for ri in 0..(n_cols + 10) {
            let mut row = Vec::new();
            let mut sum = 0i64;
            for j in 0..4 {
                let col = (ri * 5 + j * 11 + (rng.next_u64() as usize)) % n_cols;
                let c = if (rng.next_u64() & 1) == 0 { 1i64 } else { -1 };
                row.push((col, c));
                sum += c;
            }
            row.push((ri % n_cols, -sum));
            let norm = normalize_int_row(&row);
            if !norm.is_empty() {
                rows.push(norm);
            }
        }
        let rec65 = solve_right_nullvector_sign_split_adaptive(&rows, n_cols, r65, 0x6505, &k)
            .expect("U320 Sign-Split Adaptive BW failed");
        assert_eq!(rec65.block_size, 8);
        assert!(verify_right_nullvector_int(&rows, &rec65.nullvec, r65));
    }

    #[test]
    fn test_04_2hit_adjoint_quartic_deg4_bucketing_and_nodal_cubics() {
        let (octic, cert) =
            PlaneOctic8::sample_certified(127, 0xF508_0127, 95).expect("octic p=127");
        assert_eq!(cert.extra_singularities_over_fbar, 0);
        let (adj_rels, ge2_buckets, hits4, _) =
            scan_adjoint_quartic_2hit_deg4(&octic, octic.smooth_pts.len());
        assert!(ge2_buckets >= 15, "expected >= 15 2-hit deg-4 buckets");
        let _ = (adj_rels.len(), hits4);
        let census = run_phi8_r5_2hit_census(&octic, 128, 12);
        assert_eq!(census.nodal_cubics_param_verified, 12);
        assert!(census.node_line_ge2_hit_deg4_buckets >= 100);
    }

    #[test]
    fn test_05_live_fast_km_octic8_dlp_known_and_order_free_p73() {
        let (octic, _) = PlaneOctic8::sample_certified(73, 0xF508_0073, 95).expect("octic p=73");
        let km = FastKmOctic8::build(&octic).expect("FastKmOctic8 p=73");
        let (d1, r, _ord) =
            certify_octic_prime_subgroup_fast(&octic, &km, 0xC573).expect("certify p=73");
        let mut rng = Prng::new(0xD105_0073);
        let secret = rng.next_nonzero_u256_below(r);
        let d2 = km.mul_u256(&octic.k, &d1, secret);

        let rec_ko = solve_phi8_r5_dlp(&octic, &km, &d1, &d2, Some(r), 0xA573)
            .expect("FastKmOctic8 known-order DLP p=73");
        assert!(rec_ko.verified_on_jac_d8);
        assert_eq!(rec_ko.d_hat, secret);

        let rec_of = solve_phi8_r5_dlp(&octic, &km, &d1, &d2, None, 0xB573)
            .expect("FastKmOctic8 order-free DLP p=73");
        assert!(rec_of.verified_on_jac_d8);
        assert_eq!(rec_of.d_hat, secret);
    }

    #[test]
    fn test_06_live_fast_km_octic8_dlp_high_prime_p307() {
        let (octic, _) = PlaneOctic8::sample_certified(307, 0xF508_0307, 120).expect("octic p=307");
        let km = FastKmOctic8::build(&octic).expect("FastKmOctic8 p=307");
        let (d1, r, ord_raw) =
            certify_octic_prime_subgroup_fast(&octic, &km, 0xC507).expect("certify p=307");
        assert!(ord_raw.bits() >= 60);
        let mut rng = Prng::new(0xD105_0307);
        let secret = rng.next_nonzero_u256_below(r);
        let d2 = km.mul_u256(&octic.k, &d1, secret);

        let rec = solve_phi8_r5_dlp(&octic, &km, &d1, &d2, Some(r), 0xA507)
            .expect("FastKmOctic8 known-order DLP p=307");
        assert!(rec.verified_on_jac_d8);
        assert_eq!(rec.d_hat, secret);
    }

    #[test]
    fn test_07_hyperelliptic_r5_sign_split_adaptive_p31_and_p43() {
        for &(p, min_bits) in &[(31u64, 24u32), (43u64, 28u32)] {
            let (curve, ord) = sample_ordinary_general_with_r(p, 0x2026_1208 ^ p, min_bits);
            let (d1, d2, secret) =
                sample_instance(&curve, ord.prime_subgroup_r, ord.cofactor_h, 0x7105 ^ p);
            let rec_odd = solve_r5_jacobian_logarithm(
                &curve,
                d1,
                d2,
                ord.prime_subgroup_r,
                R5SolverMethod::R5OddGraySgeSignSplitAdaptiveBw,
                0x5001 ^ p,
            )
            .expect("R5 OddGray SignSplit failed");
            assert!(rec_odd.verified_on_jac && rec_odd.d_hat == secret);

            let rec_bi = solve_r5_jacobian_logarithm(
                &curve,
                d1,
                d2,
                ord.prime_subgroup_r,
                R5SolverMethod::R5BiGraySgeSignSplitAdaptiveBw,
                0x5002 ^ p,
            )
            .expect("R5 BiGray SignSplit failed");
            assert!(rec_bi.verified_on_jac && rec_bi.d_hat == secret);
        }
    }

    #[test]
    fn test_08_hyperelliptic_r5_new_rung_p79() {
        let (curve, ord) = sample_ordinary_general_with_r(79, 0x2026_1208 ^ 79, 34);
        assert!(ord.order.bits() >= 48);
        assert_eq!(curve.cartier_manin_rank, GENUS);
        let (d1, d2, secret) =
            sample_instance(&curve, ord.prime_subgroup_r, ord.cofactor_h, 0x7179);
        let rec = solve_r5_jacobian_logarithm(
            &curve,
            d1,
            d2,
            ord.prime_subgroup_r,
            R5SolverMethod::R5BiGraySgeSignSplitAdaptiveBw,
            0x5079,
        )
        .expect("R5 BiGray p=79 failed");
        assert!(rec.verified_on_jac && rec.d_hat == secret);
    }

    #[test]
    fn test_09_ols_log_log_empirical_exponent_fitter() {
        let xs = [10.0f64, 20.0, 40.0, 80.0, 160.0];
        let ys: Vec<f64> = xs.iter().map(|&x| 3.5 * x.powf(2.25)).collect();
        let fit = fit_log_log_ols(&xs, &ys);
        assert_eq!(fit.n_points, 5);
        assert!((fit.slope_beta - 2.25).abs() < 1e-10);
        assert!((fit.r_squared - 1.0).abs() < 1e-10);
        assert!(fit.ci95_low <= 2.25 && fit.ci95_high >= 2.25);
    }

    #[test]
    fn test_10_pellet_ntt_and_unimodular_sge_order_free_multi_target() {
        let k = Fp::new(2053);
        let roots: Vec<u64> = (1..=120).map(|i| (i * 5) % 2053).collect();
        let tree = ScaledNttProductTree::build_from_roots(&k, &roots, 16, false);
        let mut polys = Vec::new();
        let mut stats = PelletPrefilterStats::default();
        for i in 0..16usize {
            let mut p = Poly::from_const(1);
            for j in 0..8usize {
                let r = roots[(i * 7 + j * 13) % roots.len()];
                p = k.poly_mul(&p, &Poly::from_slice(&[k.neg(r), 1]));
            }
            assert!(pellet_is_fully_split_monic(&k, &p, &mut stats).0);
            polys.push(p);
        }
        let rems = tree.batch_remainders(&k, &polys);
        assert_eq!(rems.len(), 16);
        assert!(rems.iter().all(|r| r.is_zero()));

        let (curve, ord) = sample_ordinary_general_with_r(23, 0x2026_1208 ^ 23, 22);
        let (d1, _, _) = sample_instance(&curve, ord.prime_subgroup_r, ord.cofactor_h, 0x9923);
        let mut targets = Vec::new();
        let mut secrets = Vec::new();
        for t in 0..4u64 {
            let s = U256::from_u64(137 + t * 997)
                .div_rem(ord.prime_subgroup_r)
                .1;
            targets.push(curve.mul_u256_rtl(d1, s));
            secrets.push(s);
        }
        let mt = solve_r4_order_free_multi_target(&curve, d1, &targets, 0x5523)
            .expect("Order-free multi-target p=23 failed");
        assert!(mt.all_verified_on_jac);
        assert_eq!(mt.d_hats, secrets);
    }

    #[test]
    fn test_11_bigray_step_zero_fmul_and_sge_exact_projection() {
        let (curve, ord) = sample_ordinary_general_with_r(31, 0x2026_1208 ^ 31, 24);
        let fb = FactorBase1::build(&curve);
        let even = EvenModel8::build(&curve, &fb).expect("even model p=31");
        let mut sieve = BiGrayEvenSieve::new(curve.p(), fb.len());
        let mut rng = Prng::new(0xB131);
        let mut out: Vec<SplitDecomposition> = Vec::new();
        let base_idxs = [0, 1, 2, 3, 4, 5, 6, 7];
        sieve.sweep_2d_tuple(&curve, &fb, &even, &base_idxs, 4, 5, 16, &mut rng, &mut out);
        assert_eq!(sieve.stats.step_fmul, 0);

        let r = ord.prime_subgroup_r;
        let rows: Vec<IntRow> = vec![
            vec![(0, 1), (1, 1), (2, -1)],
            vec![(1, 1), (2, 1), (3, -1)],
            vec![(0, 1), (3, -1), (4, 1)],
            vec![(2, 1), (3, 1), (4, -1)],
            vec![(0, 2), (2, -1), (4, -1)],
        ];
        let sge = unimodular_markowitz_sge(&rows, 5, 5, 2, 4, 2, Some(r), &curve.k);
        let proj = project_target_to_sge_core(&sge, &[(0, 1), (4, -1)]);
        assert!(proj.is_some());
        let dummy = vec![U256::ONE; sge.contracted.active_cols.len()];
        let full = backsubstitute_sge_logs(&sge, &dummy, r, &curve.k);
        assert!(!full.is_empty());
    }

    #[test]
    fn test_12_negative_control_and_deterministic_replay() {
        let (curve, ord) = sample_ordinary_general_with_r(23, 0x2026_1208 ^ 23, 22);
        let (d1, d2, secret) =
            sample_instance(&curve, ord.prime_subgroup_r, ord.cofactor_h, 0x1234);
        let bad = curve.mul_u256_rtl(d1, secret.add_mod(U256::ONE, ord.prime_subgroup_r));
        assert_ne!(bad, d2);
        assert_eq!(DEG_F, 2 * GENUS + 1);

        let r1 = solve_r5_jacobian_logarithm(
            &curve,
            d1,
            d2,
            ord.prime_subgroup_r,
            R5SolverMethod::R5BiGraySgeSignSplitAdaptiveBw,
            0xCAFE_0005,
        )
        .expect("replay 1");
        let r2 = solve_r5_jacobian_logarithm(
            &curve,
            d1,
            d2,
            ord.prime_subgroup_r,
            R5SolverMethod::R5BiGraySgeSignSplitAdaptiveBw,
            0xCAFE_0005,
        )
        .expect("replay 2");
        assert_eq!(r1.d_hat, r2.d_hat);
        assert_eq!(r1.total_ops.fpm(), r2.total_ops.fpm());
        assert_eq!(r1.la_ops.fpm(), r2.la_ops.fpm());
    }
}
