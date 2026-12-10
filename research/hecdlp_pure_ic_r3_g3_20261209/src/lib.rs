//! Round-3 Pure Index Calculus Frontier at Genus 3 (`g = 3`) on strictly general ordinary
//! non-special curves (`Aut(C) = {+-1}`, Cartier-Manin `p`-rank 3, `j != 0, 1728`).
//!
//! Zero non-IC group-collision methods anywhere in this crate.

pub mod block_wiedemann;
pub mod curve;
pub mod field;
pub mod linalg;
pub mod ntt;
pub mod plane_quartic;
pub mod plane_quartic_pencil;
pub mod solvers;
pub mod split_even_gray;
pub mod splitting;

/// Ordinary least-squares slope `beta` of `log2(y) = alpha + beta * log2(x)` plus `R^2`.
pub fn ols_log2_slope(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if xs.len() < 2 {
        return (0.0, 0.0);
    }
    let lx: Vec<f64> = xs.iter().map(|&v| v.log2()).collect();
    let ly: Vec<f64> = ys.iter().map(|&v| v.log2()).collect();
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..xs.len() {
        let dx = lx[i] - mx;
        let dy = ly[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    if sxx == 0.0 {
        return (0.0, 0.0);
    }
    let beta = sxy / sxx;
    let r2 = if syy == 0.0 {
        1.0
    } else {
        (sxy * sxy) / (sxx * syy)
    };
    (beta, r2)
}

#[cfg(test)]
mod tests {
    use crate::block_wiedemann::{solve_block_wiedemann_full, solve_order_free_multi_target};
    use crate::curve::{
        validate_elliptic_non_special, ChallengeInstance, Genus3Curve, MumfordDiv3, SplitEvenModel,
    };
    use crate::field::{
        add_mod_u128, mul_mod_u128, vpoly_mul, vpoly_rem_monic, Fp, OpCount, QuadTable, Rng64,
    };
    use crate::linalg::{LaVariant, SparseRow};
    use crate::ntt::{
        benchmark_ntt_remtree_crossover, poly_div_rem_monic_ntt, poly_mul_ntt,
        NttRemainderTreeOracle,
    };
    use crate::plane_quartic::{run_diem_plane_quartic_2lp, PlaneQuartic};
    use crate::plane_quartic_pencil::{
        run_pointed_line_finitediff_deg3, run_pointed_line_pencil_sieve,
    };
    use crate::solvers::{solve, SolverMethod};
    use crate::splitting::{RemainderTreeOracle, ZeroCzCubicCtx};

    #[test]
    fn test_01_programmatic_curve_rejection_guards() {
        assert!(validate_elliptic_non_special(127, 0, 7, None).is_err());
        assert!(validate_elliptic_non_special(127, 5, 0, None).is_err());
        assert!(validate_elliptic_non_special(127, 124, 2, None).is_err());
        assert!(validate_elliptic_non_special(127, 3, 5, Some(127)).is_err());
        assert!(validate_elliptic_non_special(127, 3, 5, Some(128)).is_err());
        assert!(validate_elliptic_non_special(103, 3, 5, Some(17)).is_err());
        assert!(validate_elliptic_non_special(127, 3, 5, Some(131)).is_ok());

        assert!(Genus3Curve::new_general_ordinary(127, [5, 0, 0, 0, 0, 0, 0, 1]).is_err());
        assert!(Genus3Curve::new_general_ordinary(127, [0, 5, 0, 0, 0, 0, 0, 1]).is_err());
        assert!(Genus3Curve::new_general_ordinary(127, [0, 3, 0, 5, 0, 7, 0, 1]).is_err());
        assert!(Genus3Curve::new_general_ordinary(127, [0, 0, 3, 5, 7, 11, 2, 1]).is_err());

        let inst = ChallengeInstance::generate_general_ordinary(127, 11, 64).expect("inst");
        assert!(inst
            .curve
            .validate_subgroup_order(127u128.pow(3), 127)
            .is_err());
        assert!(inst.curve.validate_subgroup_order(inst.order, 127).is_err());
        assert!(inst.curve.validate_subgroup_order(inst.order, 7).is_err());
        assert!(inst
            .curve
            .validate_subgroup_order(inst.order, inst.r)
            .is_ok());

        let mut fermat = [0u64; 15];
        fermat[0] = 1;
        fermat[10] = 1;
        fermat[14] = 1;
        assert!(PlaneQuartic::new_general_smooth(127, fermat).is_err());
    }

    #[test]
    fn test_02_r3_l1_multi_prime_ntt_exactness_2prime_and_3prime() {
        let mut rng = Rng64::new(0x1177_0002);
        // Test 2-prime path (p = 4099) AND 3-prime Garner CRT path (p = 1_000_000_007)
        // above NTT_MUL_CUTOFF = 160 so both NTT paths are directly exercised:
        for &p in &[4099u64, 1_000_000_007u64] {
            let fp = Fp::new(p);
            let a: Vec<u64> = (0..260).map(|_| rng.gen_range_u64(p)).collect();
            let b: Vec<u64> = (0..210).map(|_| rng.gen_range_u64(p)).collect();
            let mut m: Vec<u64> = (0..170).map(|_| rng.gen_range_u64(p)).collect();
            m.push(1); // monic degree 170

            let mut op1 = OpCount::ZERO;
            let mut op2 = OpCount::ZERO;
            let prod_ntt = poly_mul_ntt(fp, &a, &b, &mut op1);
            let prod_ref = vpoly_mul(fp, &a, &b, &mut op2);
            assert_eq!(prod_ntt, prod_ref, "NTT mul mismatch at p={p}");
            assert!(op1.fmul > 0, "NTT must charge honest fmul ops");

            let (q_ntt, r_ntt) = poly_div_rem_monic_ntt(fp, &a, &m, &mut op1);
            let r_ref = vpoly_rem_monic(fp, &a, &m, &mut op2);
            assert_eq!(r_ntt, r_ref, "NTT div_rem mismatch at p={p}");
            // Verify a == q * m + r:
            let qm = vpoly_mul(fp, &q_ntt, &m, &mut op2);
            let mut recon = vec![0u64; a.len()];
            for (i, slot) in recon.iter_mut().enumerate() {
                let v1 = *qm.get(i).unwrap_or(&0);
                let v2 = *r_ntt.get(i).unwrap_or(&0);
                *slot = fp.add(v1, v2, &mut op2);
            }
            assert_eq!(recon, a, "a == q*m + r identity failed at p={p}");
        }
    }

    #[test]
    fn test_03_r3_l1_ntt_remainder_tree_100pct_parity_and_e2e() {
        let pt = benchmark_ntt_remtree_crossover(1031, 128, 64, 42);
        assert_eq!(
            pt.parity_matches, pt.parity_total,
            "NTT RemainderTree must achieve 100% classification parity with R2 RemainderTree"
        );
        assert!(pt.ntt_setup_fpm > 0 && pt.ntt_batch_fpm > 0);

        // Also test direct 100% parity on explicit mixed smooth/1LP/2LP/Quad-1LP batch:
        let p = 257u64;
        let mut ops = OpCount::ZERO;
        let qt = QuadTable::new_counted(p, &mut ops);
        let zctx = ZeroCzCubicCtx::new_counted(p, &qt, &mut ops);
        let fb_xs: Vec<u32> = (1..=64).collect();
        let ntt_o = NttRemainderTreeOracle::build_counted(p, &fb_xs, &mut ops);
        let r2_o = RemainderTreeOracle::build_counted(p, &fb_xs, &mut ops);
        let mut rng = Rng64::new(0x3333_0003);
        let cands: Vec<(u8, [u64; 3])> = (0..64)
            .map(|_| {
                (
                    3u8,
                    [
                        rng.gen_range_u64(p),
                        rng.gen_range_u64(p),
                        rng.gen_range_u64(p),
                    ],
                )
            })
            .collect();
        let c1 = ntt_o.classify_batch(&cands, &qt, &zctx, true, &mut ops);
        let c2 = r2_o.classify_batch(&cands, &qt, &zctx, true, &mut ops);
        assert_eq!(c1, c2);

        // Full E2E coordinate-only HECDLP solve via R3L1NttRemainderTree:
        let inst = ChallengeInstance::generate_general_ordinary(127, 47, 64).expect("inst");
        let rec = solve(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            Some(inst.r),
            91,
            SolverMethod::R3L1NttRemainderTree {
                c_base: 1.0,
                batch_m: 32,
                la: LaVariant::Bounded2Core { d_cap: 3 },
            },
        );
        assert!(rec.verified, "R3-L1 E2E failed: {:?}", rec.rejected_reason);
        assert_eq!(rec.recovered_d, Some(inst.planted_scalar_for_assert_only));
    }

    #[test]
    fn test_04_r3_l2_split_even_2anchor_pade_principal_divisor_identity() {
        // Verify exact principal divisor for the R3-L2a 2-anchor Split-Even Padé pencil:
        // g_{s,t}(X, Y) = (X + t)(Y - Y_inf(X)) - r_{s,t}(X)
        // => [P_0] + [P_1] + sum_{j=1}^4 [Q_j] + 4*[P_base] == IDENTITY in Jac(C_3)(F_p)!
        let inst = ChallengeInstance::generate_general_ordinary(127, 29, 64).expect("inst");
        let mut ops = OpCount::ZERO;
        let em = SplitEvenModel::from_odd_curve(&inst.curve, &mut ops).expect("even");
        let fp = Fp::new(inst.curve.p);
        let qt = QuadTable::new_counted(inst.curve.p, &mut ops);
        let p_base = inst.curve.point_divisor(em.x0, em.y0).expect("p_base");

        let mut pts = Vec::new();
        for x in 0..inst.curve.p {
            if x == em.x0 {
                continue;
            }
            let fx = inst.curve.eval_f(x, &mut ops);
            if let Some(y) = qt.sqrt_opt(fx, &mut ops) {
                if y != 0 {
                    if let Some((bx, by)) = em.odd_to_even_point(x, y, &mut ops) {
                        pts.push((x, y, bx, by));
                    }
                }
            }
        }
        let (ox0, oy0, x0, y0) = pts[0];
        let (ox1, oy1, x1, y1) = pts[1];
        let w0 = fp.sub(y0, em.eval_y_inf(x0, &mut ops), &mut ops);
        let w1 = fp.sub(y1, em.eval_y_inf(x1, &mut ops), &mut ops);
        let inv_d01 = fp.inv(fp.sub(x0, x1, &mut ops), &mut ops);

        let mut checked = 0usize;
        for t in 1..inst.curve.p {
            let b0 = fp.add(x0, t, &mut ops);
            let b1 = fp.add(x1, t, &mut ops);
            if b0 == 0 || b1 == 0 {
                continue;
            }
            let v0 = fp.mul(b0, w0, &mut ops);
            let v1 = fp.mul(b1, w1, &mut ops);
            let m = fp.mul(fp.sub(v0, v1, &mut ops), inv_d01, &mut ops);
            let b = fp.sub(v0, fp.mul(m, x0, &mut ops), &mut ops);
            if m == 0 || b == fp.mul(m, t, &mut ops) {
                continue;
            }
            let mut roots = Vec::new();
            for &(ox, oy, bx, by) in &pts[2..] {
                let lhs_p = fp.mul(
                    fp.add(bx, t, &mut ops),
                    fp.sub(by, em.eval_y_inf(bx, &mut ops), &mut ops),
                    &mut ops,
                );
                let rhs = fp.add(fp.mul(m, bx, &mut ops), b, &mut ops);
                if lhs_p == rhs {
                    roots.push((ox, oy));
                } else {
                    let lhs_m = fp.mul(
                        fp.add(bx, t, &mut ops),
                        fp.sub(fp.neg(by, &mut ops), em.eval_y_inf(bx, &mut ops), &mut ops),
                        &mut ops,
                    );
                    if lhs_m == rhs {
                        roots.push((ox, fp.neg(oy, &mut ops)));
                    }
                }
            }
            if roots.len() == 4 {
                let mut acc = inst.curve.point_divisor(ox0, oy0).unwrap();
                acc = inst.curve.cantor_add(
                    &acc,
                    &inst.curve.point_divisor(ox1, oy1).unwrap(),
                    &mut ops,
                );
                for &(ox, oy) in &roots {
                    acc = inst.curve.cantor_add(
                        &acc,
                        &inst.curve.point_divisor(ox, oy).unwrap(),
                        &mut ops,
                    );
                }
                let four_base = inst.curve.scalar_mul(&p_base, 4, &mut ops);
                acc = inst.curve.cantor_add(&acc, &four_base, &mut ops);
                assert!(
                    acc.is_identity(),
                    "R3-L2a 2-anchor Split-Even Padé relation must satisfy [P0]+[P1]+sum[Qj]+4*[P_base]==0"
                );
                checked += 1;
                if checked >= 3 {
                    break;
                }
            }
        }
        assert!(checked >= 1);
    }

    #[test]
    fn test_05_r3_l2a_and_l2b_split_even_gray_e2e() {
        let inst = ChallengeInstance::generate_general_ordinary(127, 43, 64).expect("inst");
        for method in [
            SolverMethod::R3L2aSplitEvenGraySieve {
                c_base: 1.0,
                la: LaVariant::Bounded2Core { d_cap: 3 },
            },
            SolverMethod::R3L2bSplitEvenGrayPadeDeg3 {
                c_base: 1.0,
                la: LaVariant::Bounded2Core { d_cap: 3 },
            },
        ] {
            let rec = solve(&inst.curve, &inst.d1, &inst.d2, Some(inst.r), 88, method);
            assert!(
                rec.verified,
                "{} failed: {:?}",
                rec.method, rec.rejected_reason
            );
            assert_eq!(rec.recovered_d, Some(inst.planted_scalar_for_assert_only));
        }
    }

    #[test]
    fn test_06_r3_l3_pointed_line_plane_quartic_pencil_and_fd() {
        let q = PlaneQuartic::generate_general(257, 77).expect("smooth plane quartic");
        let r2 =
            run_diem_plane_quartic_2lp(&q, 2.6, LaVariant::SpanningTreeGttd, 1_000_000_007, 77);
        let r3a =
            run_pointed_line_pencil_sieve(&q, 2.6, LaVariant::SpanningTreeGttd, 1_000_000_007, 77);
        let r3b = run_pointed_line_finitediff_deg3(
            &q,
            2.6,
            LaVariant::SpanningTreeGttd,
            1_000_000_007,
            77,
        );
        assert!(r2.la_solved && r2.all_sections_verified_collinear);
        assert!(r3a.la_solved && r3a.all_sections_verified_collinear);
        assert!(r3b.la_solved && r3b.all_sections_verified_collinear);
        // Pointed-line pencil sieve should cut relation FPM decisively vs Round-2 projective Diem:
        assert!(
            r3a.rel_ops.fpm() < r2.rel_ops.fpm(),
            "R3-L3a rel FPM ({}) should beat Frozen R2 ({})",
            r3a.rel_ops.fpm(),
            r2.rel_ops.fpm()
        );
    }

    #[test]
    fn test_07_r3_l4a_block_wiedemann_b4_full_vector_and_e2e() {
        // 1. Direct full-vector test on a synthetic overdetermined sparse system mod large prime r:
        let r = 1_000_000_007u128;
        let ncols = 36usize;
        let nrows = 52usize;
        let mut rng = Rng64::new(0xB4B4_0007);
        let truth: Vec<u128> = (0..ncols).map(|_| rng.gen_nonzero_u128(r)).collect();
        let mut rows: Vec<SparseRow> = Vec::with_capacity(nrows);
        for i in 0..nrows {
            let mut terms = Vec::new();
            // Ensure diagonal dominance / full rank on first ncols rows:
            if i < ncols {
                terms.push((i as u32, 1u128));
            }
            for _ in 0..5 {
                let c = rng.gen_range_u64(ncols as u64) as u32;
                if !terms.iter().any(|x| x.0 == c) {
                    let v = if (rng.next_u64() & 1) == 0 { 1 } else { r - 1 };
                    terms.push((c, v));
                }
            }
            terms.sort_unstable_by_key(|x| x.0);
            let mut rhs = 0u128;
            for &(c, v) in &terms {
                rhs = add_mod_u128(rhs, mul_mod_u128(v, truth[c as usize], r), r);
            }
            rows.push((terms, rhs));
        }
        let mut ops = OpCount::ZERO;
        let (sol_opt, st) = solve_block_wiedemann_full(&rows, ncols, r, &mut rng, &mut ops);
        assert!(st.solved && st.residual_verified);
        assert_eq!(sol_opt, Some(truth));
        assert!(
            st.total_seq_spmv_passes < st.scalar_equiv_spmv_passes,
            "Block Wiedemann seq passes ({}) must be strictly below scalar ({})",
            st.total_seq_spmv_passes,
            st.scalar_equiv_spmv_passes
        );

        // 2. Full E2E HECDLP solve via SolverMethod::R3L4BlockWiedemann on Bounded2Core(D_cap=3):
        let inst = ChallengeInstance::generate_general_ordinary(257, 53, 64).expect("inst");
        let rec = solve(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            Some(inst.r),
            101,
            SolverMethod::R3L4BlockWiedemann {
                c_base: 1.0,
                la: LaVariant::Bounded2Core { d_cap: 3 },
            },
        );
        assert!(rec.verified, "R3-L4a E2E failed: {:?}", rec.rejected_reason);
        assert_eq!(rec.recovered_d, Some(inst.planted_scalar_for_assert_only));
    }

    #[test]
    fn test_08_r3_l4b_order_free_multi_target_k4_e2e() {
        let inst = ChallengeInstance::generate_general_ordinary(127, 67, 64).expect("inst");
        let mut rng = Rng64::new(0x4F0E_0008);
        let mut ops = OpCount::ZERO;
        let mut secrets = Vec::new();
        let mut targets = Vec::new();
        for _ in 0..4 {
            let s = rng.gen_nonzero_u128(inst.r);
            secrets.push(s);
            targets.push(inst.curve.scalar_mul(&inst.d1, s, &mut ops));
        }
        let rec = solve_order_free_multi_target(&inst.curve, &inst.d1, &targets, 131, 0.8);
        assert_eq!(rec.r_recovered, Some(inst.r));
        assert_eq!(rec.targets_verified, 4);
        assert_eq!(rec.recovered_ds, secrets);
        assert!(rec.bw_stats.solved && rec.bw_stats.residual_verified);
        assert!(rec.crt_primes_used >= 2);
    }

    #[test]
    fn test_09_frozen_r2_baselines_e2e() {
        let inst = ChallengeInstance::generate_general_ordinary(127, 41, 64).expect("inst");
        for method in [
            SolverMethod::R2L3GrayCodeSieve {
                c_base: 1.0,
                la: LaVariant::Bounded2Core { d_cap: 3 },
            },
            SolverMethod::R2L1SplitEvenPadeSieve {
                c_base: 1.0,
                la: LaVariant::Bounded2Core { d_cap: 3 },
            },
            SolverMethod::R2L2RemainderTreeBatch {
                c_base: 1.0,
                batch_m: 32,
                la: LaVariant::Bounded2Core { d_cap: 3 },
            },
        ] {
            let rec = solve(&inst.curve, &inst.d1, &inst.d2, Some(inst.r), 77, method);
            assert!(
                rec.verified,
                "{} failed: {:?}",
                rec.method, rec.rejected_reason
            );
            assert_eq!(rec.recovered_d, Some(inst.planted_scalar_for_assert_only));
        }
    }

    #[test]
    fn test_10_negative_controls_aa_and_deterministic_replay() {
        let inst = ChallengeInstance::generate_general_ordinary(127, 71, 64).expect("inst");
        let m = SolverMethod::R3L2aSplitEvenGraySieve {
            c_base: 1.0,
            la: LaVariant::Bounded2Core { d_cap: 3 },
        };
        // Negative controls:
        let mut bad_d2 = inst.d2;
        bad_d2.v[0] = (bad_d2.v[0] + 1) % inst.curve.p;
        assert!(!solve(&inst.curve, &inst.d1, &bad_d2, Some(inst.r), 5, m).verified);
        assert!(
            !solve(
                &inst.curve,
                &MumfordDiv3::IDENTITY,
                &inst.d2,
                Some(inst.r),
                5,
                m
            )
            .verified
        );
        assert!(!solve(&inst.curve, &inst.d1, &inst.d2, None, 5, m).verified);
        assert!(!solve(&inst.curve, &inst.d1, &inst.d2, Some(inst.r + 2), 5, m).verified);

        // Bitwise identical-seed deterministic replay:
        let a = solve(&inst.curve, &inst.d1, &inst.d2, Some(inst.r), 999, m);
        let b = solve(&inst.curve, &inst.d1, &inst.d2, Some(inst.r), 999, m);
        assert!(a.verified && b.verified);
        assert_eq!(a.recovered_d, b.recovered_d);
        assert_eq!(a.total_ops, b.total_ops);
        assert_eq!(a.la_ops, b.la_ops);

        // Separate independent-seed A/A control on randomized walk+Wiedemann solver:
        let walk_m = SolverMethod::FrozenR1ZeroCzBatchWalk { c_base: 1.0 };
        let aa_a = solve(&inst.curve, &inst.d1, &inst.d2, Some(inst.r), 1001, walk_m);
        let aa_b = solve(&inst.curve, &inst.d1, &inst.d2, Some(inst.r), 2002, walk_m);
        assert!(aa_a.verified && aa_b.verified);
        assert_eq!(aa_a.recovered_d, aa_b.recovered_d);
        let ratio = (aa_a.total_fpm() as f64) / (aa_b.total_fpm() as f64);
        assert!(
            ratio > 0.5 && ratio < 2.0,
            "independent-seed A/A ratio out of bounds: {ratio:.3}"
        );
    }

    #[test]
    fn test_11_r3_l1_ntt_crossover_beats_karatsuba_at_deg_1024() {
        let p = 16381u64;
        let fp = Fp::new(p);
        let mut rng = Rng64::new(0x1024_0011);
        let a: Vec<u64> = (0..1024).map(|_| rng.gen_range_u64(p)).collect();
        let b: Vec<u64> = (0..1024).map(|_| rng.gen_range_u64(p)).collect();
        let mut ntt_ops = OpCount::ZERO;
        let mut kar_ops = OpCount::ZERO;
        let p1 = poly_mul_ntt(fp, &a, &b, &mut ntt_ops);
        let p2 = vpoly_mul(fp, &a, &b, &mut kar_ops);
        assert_eq!(p1, p2);
        assert!(
            ntt_ops.fpm() < kar_ops.fpm(),
            "2-prime NTT ({} FPM) should cross below Karatsuba ({} FPM) at deg 1024",
            ntt_ops.fpm(),
            kar_ops.fpm()
        );
    }

    #[test]
    fn test_12_r3_l3_pointed_line_p521_collinearity_and_speedup() {
        let q = PlaneQuartic::generate_general(521, 93).expect("smooth plane quartic");
        let r2 =
            run_diem_plane_quartic_2lp(&q, 2.6, LaVariant::SpanningTreeGttd, 1_000_000_007, 93);
        let r3a =
            run_pointed_line_pencil_sieve(&q, 2.6, LaVariant::SpanningTreeGttd, 1_000_000_007, 93);
        assert!(r2.la_solved && r3a.la_solved && r3a.all_sections_verified_collinear);
        assert!(r3a.rel_ops.fpm() * 2 < r2.rel_ops.fpm());
    }

    #[test]
    fn test_13_r3_l4a_block_wiedemann_parity_across_la_variants() {
        let inst = ChallengeInstance::generate_general_ordinary(127, 83, 64).expect("inst");
        for la in [
            LaVariant::SpanningTreeGttd,
            LaVariant::Bounded2Core { d_cap: 3 },
            LaVariant::Bounded2Core { d_cap: 4 },
        ] {
            let rec_bw = solve(
                &inst.curve,
                &inst.d1,
                &inst.d2,
                Some(inst.r),
                313,
                SolverMethod::R3L4BlockWiedemann { c_base: 1.0, la },
            );
            let rec_sc = solve(
                &inst.curve,
                &inst.d1,
                &inst.d2,
                Some(inst.r),
                313,
                SolverMethod::R2L3GrayCodeSieve { c_base: 1.0, la },
            );
            assert!(rec_bw.verified && rec_sc.verified);
            assert_eq!(rec_bw.recovered_d, rec_sc.recovered_d);
            assert_eq!(
                rec_bw.recovered_d,
                Some(inst.planted_scalar_for_assert_only)
            );
        }
    }

    #[test]
    fn test_14_r3_l4b_order_free_k16_amortization() {
        let inst = ChallengeInstance::generate_general_ordinary(127, 97, 64).expect("inst");
        let mut rng = Rng64::new(0x1616_0014);
        let mut ops = OpCount::ZERO;
        let mut targets = Vec::new();
        for _ in 0..16 {
            let s = rng.gen_nonzero_u128(inst.r);
            targets.push(inst.curve.scalar_mul(&inst.d1, s, &mut ops));
        }
        let r1 = solve_order_free_multi_target(&inst.curve, &inst.d1, &targets[..1], 211, 0.8);
        let r16 = solve_order_free_multi_target(&inst.curve, &inst.d1, &targets, 211, 0.8);
        assert_eq!(r1.targets_verified, 1);
        assert_eq!(r16.targets_verified, 16);
        assert_eq!(r16.r_recovered, Some(inst.r));
        assert!(
            r1.fpm_per_target() / r16.fpm_per_target() > 8.0,
            "K=16 must achieve >8x per-target amortization vs K=1"
        );
    }
}
