#![forbid(unsafe_code)]
//! Unified Multi-Genus (`g = 2..=9`) Zero-Dependency Pure Index-Calculus Rust Library
//! for Hyperelliptic Curve Discrete Logarithms on Strictly General Ordinary Non-Special
//! Curves (`j != 0, 1728`, `Aut = {+-1}`, `Cartier-Manin rank == g`).
//!
//! Strictly Pure Index Calculus: algebraic factor base (`4*|B|^2 < r`), pure algebraic
//! relation harvesting, sparse linear algebra, and zero group-walk steps in target descent.

pub mod adjoint_pencil;
pub mod bigint;
pub mod curve;
pub mod even_bigray;
pub mod field;
pub mod linalg;
pub mod order;
pub mod pellet_ntt;
pub mod solver;
pub mod splitting;

/// Recommended default prime `p > 2g + 1` and minimum subgroup bit-size for each genus `g in 2..=9`
/// guaranteeing `4 * |B|^2 < r` (`|B| / sqrt(r) < 0.50`) and fast live Pure-IC solving.
pub fn recommended_prime_for_genus(genus: usize) -> Result<(u64, u32), String> {
    match genus {
        2 => Ok((157, 14)),
        3 => Ok((79, 17)),
        4 => Ok((43, 19)),
        5 => Ok((29, 20)),
        6 => Ok((23, 22)),
        7 => Ok((23, 26)),
        8 => Ok((23, 30)),
        9 => Ok((23, 34)),
        _ => Err(format!("Genus {genus} outside supported range 2..=9")),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::adjoint_pencil::run_adjoint_degree_drop_engine;
    use crate::bigint::{Prng, U256};
    use crate::curve::{
        assert_fb_bound, validate_non_special_elliptic_j, validate_subgroup, CurveG, DivG,
    };
    use crate::even_bigray::{BiGrayEvenSieveG, EvenModelG};
    use crate::field::{Fp, Poly};
    use crate::order::{certify_jacobian_order, sample_ordinary_general_with_r};
    use crate::pellet_ntt::{
        pellet_disc_legendre, pellet_frob_batch_split_odd, samuelson_berkowitz_disc_legendre,
        scaled_ntt_batch_split_odd, PelletPrefilterStats, ScaledNttProductTree,
    };
    use crate::solver::{solve_unified_pure_ic_multi_target, SgeMode, UnifiedSolverConfig};
    use crate::splitting::{FactorBase1, SplitMode};

    #[test]
    fn test_01_elliptic_j_zero_and_1728_and_singular_rejected() {
        let p = 101u64;
        assert!(validate_non_special_elliptic_j(p, 0, 7).is_err());
        assert!(validate_non_special_elliptic_j(p, 5, 0).is_err());
        assert!(validate_non_special_elliptic_j(p, p - 3, 2).is_err());
        let j = validate_non_special_elliptic_j(p, 2, 3).expect("valid non-special j");
        assert_ne!(j, 0);
        assert_ne!(j, 1728 % p);
    }

    #[test]
    fn test_02_special_curves_and_anomalous_and_mov_and_fb_guards_rejected() {
        assert!(CurveG::new_general_ordinary(29, 2, &[1, 0, 0, 0, 0, 1]).is_err());
        assert!(CurveG::new_general_ordinary(29, 3, &[1, 2, 0, 0, 0, 0, 0, 1]).is_err());
        assert!(CurveG::new_general_ordinary(29, 4, &[0, 3, 0, 5, 0, 7, 0, 11, 0, 1]).is_err());
        assert!(CurveG::new_general_ordinary(29, 2, &[0, 0, 1, 2, 3, 1]).is_err());
        assert!(CurveG::new_general_ordinary(29, 1, &[1, 2, 3, 1]).is_err());
        assert!(CurveG::new_general_ordinary(29, 10, &[1; 22]).is_err());

        assert!(
            validate_subgroup(29, 3, U256::from_u64(29 * 101), U256::from_u64(29), None).is_err()
        );
        assert!(
            validate_subgroup(29, 2, U256::from_u64(29 * 29), U256::from_u64(101), None).is_err()
        );
        assert!(validate_subgroup(29, 2, U256::from_u64(700), U256::from_u64(7), None).is_err());
        assert!(assert_fb_bound(50, U256::from_u64(10_000)).is_err());
        assert!(assert_fb_bound(49, U256::from_u64(10_000)).is_ok());
    }

    #[test]
    fn test_03_cantor_group_laws_and_kedlaya_order_all_genera_g2_to_g9() {
        for g in 2..=9 {
            let (p, min_bits) = recommended_prime_for_genus(g).unwrap();
            let cap = UnifiedSolverConfig::default_for_genus(g, 1000 + g as u64).max_fb_cap;
            let (curve, ord) =
                sample_ordinary_general_with_r(p, g, 0xA000 + g as u64, min_bits, cap)
                    .expect("certified general ordinary curve");
            assert_eq!(curve.cartier_manin_rank, g);
            assert_ne!(curve.cartier_manin_det, 0);
            let mut rng = Prng::new(0x5555 + g as u64);
            let a = curve.random_divisor_counted(&mut rng);
            let b = curve.random_divisor_counted(&mut rng);
            let c = curve.random_divisor_counted(&mut rng);
            assert!(curve.is_valid(&a) && curve.is_valid(&b) && curve.is_valid(&c));
            assert_eq!(curve.add(a, b), curve.add(b, a));
            assert_eq!(curve.add(curve.add(a, b), c), curve.add(a, curve.add(b, c)));
            assert_eq!(curve.add(a, curve.neg(a)), DivG::IDENTITY);
            assert_eq!(curve.mul_u256(a, ord.order), DivG::IDENTITY);
            assert_eq!(
                curve.mul_u256(a, U256::from_u64(17)),
                curve.mul_u256_rtl(a, U256::from_u64(17))
            );
            let recert = certify_jacobian_order(&curve, 99 + g as u64, cap).unwrap();
            assert_eq!(recert.order, ord.order);
        }
    }

    #[test]
    fn test_04_pellet_subresultant_vs_samuelson_berkowitz_exact_parity_deg2_to_9() {
        let k = Fp::new(101);
        let mut rng = Prng::new(0xDEADBEEF);
        for d in 2..=9 {
            for _ in 0..20 {
                let mut coeffs = vec![0u64; d + 1];
                for c in coeffs.iter_mut().take(d) {
                    *c = rng.next_u64() % k.p;
                }
                coeffs[d] = 1;
                let u = Poly::from_slice(&coeffs);
                let ops0 = k.ops();
                let chi_sub = pellet_disc_legendre(&k, &u);
                let finv_sub = k.ops().delta_since(ops0).finv;
                assert_eq!(finv_sub, 0, "Pellet subresultant must use 0 finv");

                let ops1 = k.ops();
                let (_disc, chi_sb) = samuelson_berkowitz_disc_legendre(&k, &u);
                let finv_sb = k.ops().delta_since(ops1).finv;
                assert_eq!(finv_sb, 0, "Samuelson-Berkowitz must use 0 finv");

                assert_eq!(chi_sub, chi_sb, "Mismatch at deg={d}");
            }
        }
    }

    #[test]
    fn test_05_pellet_vs_2prime_and_3prime_cyclic_ntt_100pct_parity_g2_to_g9() {
        for g in 2..=9 {
            let (p, _) = recommended_prime_for_genus(g).unwrap();
            let curve = CurveG::sample_general_ordinary(p, g, 0x1111 + g as u64);
            let fb = FactorBase1::build(&curve);
            let mut rng = Prng::new(0x2222 + g as u64);
            let mut divs = Vec::with_capacity(24);
            for _ in 0..24 {
                let d = curve.random_divisor_uncounted(&mut rng);
                divs.push(curve.unpack(&d));
            }
            let tree2 = ScaledNttProductTree::build_odd_full(&curve, &fb, divs.len(), false);
            let tree3 = ScaledNttProductTree::build_odd_full(&curve, &fb, divs.len(), true);
            let mut st = PelletPrefilterStats::default();
            let (res_pellet, _) = pellet_frob_batch_split_odd(
                &curve,
                &fb,
                &divs,
                true,
                &mut Prng::new(0x3333 + g as u64),
                &mut st,
            );
            let (res_ntt2, _) = scaled_ntt_batch_split_odd(
                &curve,
                &fb,
                &tree2,
                &divs,
                true,
                &mut Prng::new(0x4444 + g as u64),
            );
            let (res_ntt3, _) = scaled_ntt_batch_split_odd(
                &curve,
                &fb,
                &tree3,
                &divs,
                true,
                &mut Prng::new(0x5555 + g as u64),
            );
            assert_eq!(res_pellet.len(), divs.len());
            for j in 0..divs.len() {
                assert_eq!(
                    res_pellet[j], res_ntt2[j],
                    "Pellet vs 2-prime NTT mismatch at g={g}, j={j}"
                );
                assert_eq!(
                    res_pellet[j], res_ntt3[j],
                    "Pellet vs 3-prime NTT mismatch at g={g}, j={j}"
                );
            }
        }
    }

    #[test]
    fn test_06_split_even_bigray_relations_and_0fmul_fd_shift_axis_g2_to_g9() {
        for g in 2..=9 {
            let (p, min_bits) = recommended_prime_for_genus(g).unwrap();
            let (curve, _ord) =
                sample_ordinary_general_with_r(p, g, 0x6000 + g as u64, min_bits, Some(32))
                    .expect("certified curve for Bi-Gray test");
            let fb = FactorBase1::build_capped(&curve, Some(32));
            let even = EvenModelG::build(&curve, &fb).expect("even model");
            let affine: Vec<usize> = (0..fb.len())
                .filter(|&i| even.fb_even_xy[i].is_some())
                .collect();
            let mut sieve = BiGrayEvenSieveG::new(g, p, fb.len());
            let mut rels = Vec::new();
            let mut rng = Prng::new(0x7000 + g as u64);
            let mut base: Vec<usize> = affine[..g].to_vec();
            for t_idx in 0..8 {
                if !rels.is_empty() {
                    break;
                }
                let mut picked = Vec::with_capacity(g);
                for k_i in 0..g {
                    picked.push(affine[(t_idx + k_i) % affine.len()]);
                }
                picked.sort_unstable();
                picked.dedup();
                if picked.len() == g {
                    base = picked;
                    sieve.sweep_2d_tuple(
                        &curve,
                        &fb,
                        &even,
                        &base,
                        SplitMode::FullB2,
                        0,
                        1,
                        16,
                        &mut rng,
                        &mut rels,
                    );
                }
            }
            assert_eq!(
                sieve.stats.gray_step_fmul, 0,
                "Gray axis must use 0 fmul at g={g}"
            );
            assert!(
                !rels.is_empty(),
                "Bi-Gray sieve must harvest relations at g={g}"
            );
            for dec in rels.iter().take(6) {
                let d_rec = dec.reconstruct_divisor(&curve, &fb);
                assert_eq!(
                    curve.add(d_rec, d_rec),
                    DivG::IDENTITY,
                    "Bi-Gray relation must vanish mod 2-torsion in Jac(C_{g})"
                );
            }

            let k = &curve.k;
            let mut u_base = Poly::ONE;
            let mut bx = Vec::new();
            let mut by = Vec::new();
            for &idx in &base {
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
            let (_ops, matches) =
                sieve.run_fd_shift_axis_check(&curve, &even, &u_base, &a0, 3, 2, 12);
            assert_eq!(matches, 12, "FD shift axis must match 100% at g={g}");
            assert_eq!(
                sieve.stats.fd_step_fmul, 0,
                "FD shift axis must use 0 fmul at g={g}"
            );
        }
    }

    #[test]
    fn test_07_multi_node_adjoint_degree_drop_verified_g3_to_g9() {
        for g in 3..=9 {
            let p = if g <= 6 { 37 } else { 43 };
            let rec = run_adjoint_degree_drop_engine(g, p, 0x8000 + g as u64)
                .expect("adjoint degree drop engine");
            assert_eq!(rec.ordinary_nodes_verified, rec.num_nodes_delta);
            assert_eq!(
                rec.expected_residual_deg,
                rec.adjoint_deg_m * rec.plane_deg_d - 2 * rec.passed_nodes_k - rec.smooth_anchors_a
            );
            assert!(rec.degree_drop_verified, "Degree drop must verify at g={g}");
        }
    }

    #[test]
    fn test_08_known_order_zero_walk_solve_g2() {
        run_live_known_order_test(2, 0x2002);
    }

    #[test]
    fn test_09_known_order_zero_walk_solve_g3() {
        run_live_known_order_test(3, 0x3003);
    }

    #[test]
    fn test_10_known_order_zero_walk_solve_g4() {
        run_live_known_order_test(4, 0x4004);
    }

    #[test]
    fn test_11_known_order_zero_walk_solve_g5() {
        run_live_known_order_test(5, 0x5005);
    }

    #[test]
    fn test_12_known_order_zero_walk_solve_g6() {
        run_live_known_order_test(6, 0x6006);
    }

    #[test]
    fn test_13_known_order_zero_walk_solve_g7() {
        run_live_known_order_test(7, 0x7007);
    }

    #[test]
    fn test_14_known_order_zero_walk_solve_g8() {
        run_live_known_order_test(8, 0x8008);
    }

    #[test]
    fn test_15_known_order_zero_walk_solve_g9() {
        run_live_known_order_test(9, 0x9009);
    }

    #[test]
    fn test_16_order_free_multi_target_crt_and_modular_sge_and_b8_bw() {
        let g = 4usize;
        let (p, min_bits) = recommended_prime_for_genus(g).unwrap();
        let mut cfg = UnifiedSolverConfig::default_for_genus(g, 0xCAFE_0004);
        let (curve, ord) =
            sample_ordinary_general_with_r(p, g, 0xCAFE_0004, min_bits, cfg.max_fb_cap)
                .expect("g=4 certified curve");
        let mut rng = Prng::new(0xBEEF_0004);
        let d1 = curve.sample_subgroup_generator(ord.cofactor_h, ord.prime_subgroup_r, &mut rng);
        let mut targets = Vec::new();
        let mut secrets = Vec::new();
        for _ in 0..4 {
            let s = rng.next_nonzero_u256_below(ord.prime_subgroup_r);
            targets.push(curve.mul_u256(d1, s));
            secrets.push(s);
        }

        let rec_of = solve_unified_pure_ic_multi_target(&curve, None, d1, &targets, &cfg)
            .expect("order-free multi-target solve");
        assert!(rec_of.order_free);
        assert_eq!(rec_of.recovered_order_r, ord.prime_subgroup_r);
        assert_eq!(rec_of.targets_verified, 4);
        assert_eq!(rec_of.recovered_dlogs, secrets);
        assert_eq!(rec_of.group_walk_steps, 0);
        assert_eq!(rec_of.accounting.setup_jops, 0);
        assert_eq!(rec_of.accounting.harvest_jops, 0);
        assert_eq!(rec_of.accounting.descent_jops, 0);
        assert!(!rec_of.bw_dense_fallback_used);

        cfg.sge_mode = SgeMode::ModularZr;
        cfg.force_b8 = true;
        let rec_mod = solve_unified_pure_ic_multi_target(
            &curve,
            Some(ord.prime_subgroup_r),
            d1,
            &targets[..2],
            &cfg,
        )
        .expect("modular SGE b=8 solve");
        assert_eq!(rec_mod.bw_block_size, 8);
        assert!(!rec_mod.bw_dense_fallback_used);
        assert_eq!(rec_mod.group_walk_steps, 0);
        assert_eq!(rec_mod.accounting.descent_jops, 0);
        assert_eq!(
            rec_mod.accounting.total_jops(),
            rec_mod.accounting.verify_jops
        );
        assert_eq!(rec_mod.targets_verified, 2);
        assert_eq!(rec_mod.recovered_dlogs, secrets[..2]);
    }

    #[test]
    fn test_17_determinism_paired_aa_control() {
        let g = 3usize;
        let (p, min_bits) = recommended_prime_for_genus(g).unwrap();
        let cfg = UnifiedSolverConfig::default_for_genus(g, 0xAA00_0003);
        let (curve, ord) =
            sample_ordinary_general_with_r(p, g, 0xAA00_0003, min_bits, cfg.max_fb_cap)
                .expect("g=3 certified curve");
        let mut rng = Prng::new(0xAA11_0003);
        let d1 = curve.sample_subgroup_generator(ord.cofactor_h, ord.prime_subgroup_r, &mut rng);
        let secret = rng.next_nonzero_u256_below(ord.prime_subgroup_r);
        let d2 = curve.mul_u256(d1, secret);

        let r1 =
            solve_unified_pure_ic_multi_target(&curve, Some(ord.prime_subgroup_r), d1, &[d2], &cfg)
                .expect("A/A arm 1");
        let r2 =
            solve_unified_pure_ic_multi_target(&curve, Some(ord.prime_subgroup_r), d1, &[d2], &cfg)
                .expect("A/A arm 2");
        assert_eq!(r1.recovered_dlogs, r2.recovered_dlogs);
        assert_eq!(r1.recovered_dlogs[0], secret);
        assert_eq!(r1.accounting.total_ops(), r2.accounting.total_ops());
        assert_eq!(r1.accounting.total_jops(), r2.accounting.total_jops());
    }

    fn run_live_known_order_test(g: usize, seed: u64) {
        let (p, min_bits) = recommended_prime_for_genus(g).unwrap();
        let cfg = UnifiedSolverConfig::default_for_genus(g, seed);
        let (curve, ord) = sample_ordinary_general_with_r(p, g, seed, min_bits, cfg.max_fb_cap)
            .expect("certified general ordinary curve");
        let mut rng = Prng::new(seed ^ 0x1234_5678);
        let d1 = curve.sample_subgroup_generator(ord.cofactor_h, ord.prime_subgroup_r, &mut rng);
        let secret = rng.next_nonzero_u256_below(ord.prime_subgroup_r);
        let d2 = curve.mul_u256(d1, secret);

        let rec =
            solve_unified_pure_ic_multi_target(&curve, Some(ord.prime_subgroup_r), d1, &[d2], &cfg)
                .expect("live zero-walk Pure-IC solve");
        assert_eq!(rec.targets_verified, 1);
        assert_eq!(rec.recovered_dlogs[0], secret);
        assert_eq!(rec.group_walk_steps, 0);
        assert_eq!(rec.accounting.setup_jops, 0);
        assert_eq!(rec.accounting.harvest_jops, 0);
        assert_eq!(rec.accounting.descent_jops, 0);
        assert_eq!(rec.accounting.total_jops(), rec.accounting.verify_jops);
        assert!(rec.fb_bound_satisfied);
        assert!(rec.fb_over_sqrt_r < 0.50);
        assert!(!rec.bw_dense_fallback_used);
        assert_eq!(
            rec.fb_logs_recovered, rec.fb_size,
            "100% FB log recovery expected at g={g}"
        );
    }
}
