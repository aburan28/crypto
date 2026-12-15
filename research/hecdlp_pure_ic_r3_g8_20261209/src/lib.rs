//! Round-3 Pure Index-Calculus Frontier for Genus-8 (`g = 8`) Divisor Splitting & HECDLP:
//! 1. Lead R3-L1: Multi-Prime NTT + Newton-Reciprocal Fast Subproduct & Remainder Tree (`O(M log^2 M)`)
//! 2. Lead R3-L2: Fused Split-Even (`Y^2 = F_{18}(X)`) Degree-`<= 8` Gray-Code Padé Norm Sieve
//! 3. Lead R3-L3: Node-Anchored (`deg 8 -> deg 6`, `56x` Jump!) Plane-Pencil Sieve + 13-Node Adjoint
//!    Quartic Pencil + Algebraic Correspondence Check & Multi-Rung Khuri-Makdisi DLP on `Phi_8`
//! 4. Lead R3-L4: Block Wiedemann (`b = 4` + Beckermann-Labahn Matrix Berlekamp-Massey over `F_r^{4x4}[x]`)
//!    & Order-Free (`r = None`) Full-Kernel Multi-Target (`K in {1, 4, 16}`) Algebraic Descent.
//!
//! Strictly Pure Index Calculus on general ordinary non-special curves (`Aut(C_8) = {+/- 1}`,
//! Cartier-Manin rank `8`, `j != 0, 1728` on elliptic/cubic covers).

pub mod bernstein_tree;
pub mod bigint;
pub mod block_wiedemann;
pub mod curve;
pub mod even_gray_sieve;
pub mod field;
pub mod gray_sieve;
pub mod linalg;
pub mod ntt_tree;
pub mod order;
pub mod pade_even;
pub mod phi8_node_pencil;
pub mod phi8_octic;
pub mod solvers;
pub mod splitting;

#[cfg(test)]
mod tests {
    use crate::bernstein_tree::{bernstein_batch_split_odd, FactorBaseProductTree};
    use crate::bigint::{is_prime_u256, Prng, U256};
    use crate::block_wiedemann::{
        matrix_berlekamp_massey_b4, solve_right_nullvector_block_wiedemann, BLOCK_B,
    };
    use crate::curve::{
        validate_non_special_elliptic_j, validate_subgroup, Curve8, Div8, DEG_F, GENUS,
    };
    use crate::even_gray_sieve::EvenGrayCodeSieve;
    use crate::field::{DPoly, Fp};
    use crate::linalg::{
        peel_2core_and_contract, solve_right_nullvector_u256, verify_right_nullvector, ModRow,
    };
    use crate::ntt_tree::{
        dpoly_div_rem_monic_ntt, dpoly_inv_mod_xm_ntt, dpoly_mul_ntt, ntt_batch_split_odd,
        NttFactorBaseProduct, INV_P1_MOD_P2, NTT_P1, NTT_P2,
    };
    use crate::order::sample_ordinary_general_with_r;
    use crate::pade_even::EvenModel8;
    use crate::phi8_node_pencil::{
        certify_phi8_algebraic_correspondence, run_phi8_node_vs_diem_census,
        solve_phi8_node_enhanced_dlp,
    };
    use crate::phi8_octic::{certify_octic_prime_subgroup, KhuriMakdisiOctic, PlaneOctic8};
    use crate::solvers::{
        solve_order_free_multi_target, solve_r3_jacobian_logarithm, R3SolverMethod,
    };
    use crate::splitting::{FactorBase1, SplitDecomposition};

    #[test]
    fn test_01_curve_exclusion_and_non_special_guards() {
        assert!(validate_non_special_elliptic_j(103, 0, 7).is_err());
        assert!(validate_non_special_elliptic_j(103, 5, 0).is_err());
        assert!(validate_non_special_elliptic_j(103, 0, 0).is_err());
        assert!(validate_non_special_elliptic_j(103, 2, 5).is_ok());

        // Reject isotrivial x^{17} + a and x^{17} + a x
        let mut c_a = [0u64; DEG_F + 1];
        c_a[0] = 5;
        c_a[17] = 1;
        assert!(Curve8::new_general_ordinary(103, &c_a).is_err());

        let mut c_ax = [0u64; DEG_F + 1];
        c_ax[1] = 3;
        c_ax[17] = 1;
        assert!(Curve8::new_general_ordinary(103, &c_ax).is_err());

        // Reject anomalous, low embedding degree, and |FB| >= 0.5*sqrt(r)
        assert!(validate_subgroup(23, U256::from_u64(23 * 101), U256::from_u64(23), None).is_err());
        assert!(
            validate_subgroup(23, U256::from_u64(11 * 1009), U256::from_u64(11), None).is_err()
        );
        assert!(
            validate_subgroup(23, U256::from_u64(1009 * 3), U256::from_u64(1009), Some(20))
                .is_err()
        );
    }

    #[test]
    fn test_02_r3_l1_ntt_mul_and_newton_div_rem_exact() {
        // Verify Garner CRT constant
        assert_eq!(
            (u128::from(NTT_P1) * u128::from(INV_P1_MOD_P2)) % u128::from(NTT_P2),
            1
        );

        for &p in &[31u64, 151, 607, 1009] {
            let k = Fp::new(p);
            let mut rng = Prng::new(0x477_0001 ^ p);

            // Random degree-140 * degree-130 exactness vs Karatsuba/schoolbook
            let a = DPoly::from_vec((0..141).map(|_| rng.next_u64() % p).collect());
            let mut b_vec: Vec<u64> = (0..130).map(|_| rng.next_u64() % p).collect();
            b_vec.push(1); // monic deg 130
            let b = DPoly::from_vec(b_vec);

            let prod_ntt = dpoly_mul_ntt(&k, &a, &b);
            let prod_ref = k.dpoly_mul(&a, &b);
            assert_eq!(
                prod_ntt, prod_ref,
                "2-prime NTT mul must match exact F_p mul"
            );

            // Test Newton power-series inverse f * f^{-1} == 1 mod x^96
            let mut f_vec: Vec<u64> = (0..96).map(|_| rng.next_u64() % p).collect();
            f_vec[0] = 1;
            let f = DPoly::from_vec(f_vec);
            let finv = dpoly_inv_mod_xm_ntt(&k, &f, 96);
            let check = dpoly_mul_ntt(&k, &f, &finv);
            assert_eq!(check.c[0], 1);
            for &c in check.c.iter().take(96).skip(1) {
                assert_eq!(c, 0, "Newton inverse must satisfy f * g == 1 mod x^96");
            }

            // Test Newton monic division: deg 280 / deg 70
            let big_a = DPoly::from_vec((0..281).map(|_| rng.next_u64() % p).collect());
            let mut mod_b: Vec<u64> = (0..70).map(|_| rng.next_u64() % p).collect();
            mod_b.push(1);
            let b70 = DPoly::from_vec(mod_b);
            let (q_ntt, r_ntt) = dpoly_div_rem_monic_ntt(&k, &big_a, &b70);
            let r_ref = k.dpoly_rem_monic(&big_a, &b70);
            assert_eq!(
                r_ntt, r_ref,
                "NTT Newton remainder must match exact F_p remainder"
            );
            let recomb = k.dpoly_add(&dpoly_mul_ntt(&k, &q_ntt, &b70), &r_ntt);
            assert_eq!(recomb, big_a, "Q * B + R must equal A exactly");
        }
    }

    #[test]
    fn test_03_r3_l1_ntt_remainder_tree_100pct_parity() {
        let (curve, _) = sample_ordinary_general_with_r(71, 0x2026_1208 ^ 71, 34);
        let fb = FactorBase1::build(&curve);
        let tree_ref = FactorBaseProductTree::build_odd_full(&curve, &fb);
        let tree_ntt = NttFactorBaseProduct::build_odd_full(&curve, &fb);
        assert_eq!(tree_ref.p_fb, tree_ntt.p_fb);

        let mut rng = Prng::new(0x477_74EE);
        let mut cands = Vec::with_capacity(64);
        for _ in 0..64 {
            let d = curve.random_divisor_uncounted(&mut rng);
            let (u, v) = curve.unpack(&d);
            cands.push((u, v));
        }

        let mut r1 = Prng::new(0x009A_4171);
        let mut r2 = Prng::new(0x009A_4171);
        let out_ref = bernstein_batch_split_odd(&curve, &fb, &tree_ref, &cands, true, &mut r1);
        let out_ntt = ntt_batch_split_odd(&curve, &fb, &tree_ntt, &cands, true, &mut r2);
        assert_eq!(out_ref.len(), out_ntt.len());
        for (a, b) in out_ref.iter().zip(out_ntt.iter()) {
            assert_eq!(
                a.0, b.0,
                "NTT remainder tree classification must match 100%"
            );
            assert_eq!(a.1, b.1, "NTT remainder tree decomposition must match 100%");
        }
    }

    #[test]
    fn test_04_r3_l2_even_gray_sieve_exact_on_jac_and_deg8() {
        let (curve, _) = sample_ordinary_general_with_r(31, 0x31_E7E8, 22);
        let fb = FactorBase1::build(&curve);
        let even = EvenModel8::build(&curve, &fb).expect("build even model");
        let affine_fb: Vec<usize> = (0..fb.len()).filter(|&i| i != even.p0_fb_idx).collect();
        let mut base_idxs = [0usize; GENUS];
        base_idxs.copy_from_slice(&affine_fb[..GENUS]);

        let mut egray = EvenGrayCodeSieve::new(31, fb.len());
        let mut rng = Prng::new(0xE7E8_64A7);
        let mut rels: Vec<SplitDecomposition> = Vec::new();
        egray.sweep_even_tuple(&curve, &fb, &even, &base_idxs, 1, 256, &mut rng, &mut rels);

        assert_eq!(
            egray.stats.step_fmul, 0,
            "Rank-1 split-even Gray steps must use 0 fmul!"
        );
        assert_eq!(
            egray.stats.gray_steps, 256,
            "Split-even model sweeps all 2^8 = 256 Gray patterns!"
        );
        assert!(
            egray.stats.max_residual_deg_seen <= GENUS,
            "Every split-even Gray residual must have degree <= 8"
        );
        assert!(!rels.is_empty(), "EvenGrayCodeSieve must emit relations");

        // Verify EVERY emitted relation sums to 0 on Jac(C_8) (mod 2-torsion)!
        for dec in &rels {
            let mut acc = Div8::IDENTITY;
            for &(idx, coeff) in &dec.deg1_terms {
                let pl = fb.places[idx];
                let pt = curve.point(pl.x, pl.y_canon).unwrap();
                let term = if coeff >= 0 {
                    curve.mul_u64(pt, coeff as u64)
                } else {
                    curve.neg(curve.mul_u64(pt, coeff.unsigned_abs() as u64))
                };
                acc = curve.add(acc, term);
            }
            for &(qp, coeff) in &dec.quad_terms {
                let qd = curve
                    .quad_divisor(qp.q0, qp.q1, qp.v0_canon, qp.v1_canon)
                    .unwrap();
                let term = if coeff >= 0 {
                    curve.mul_u64(qd, coeff as u64)
                } else {
                    curve.neg(curve.mul_u64(qd, coeff.unsigned_abs() as u64))
                };
                acc = curve.add(acc, term);
            }
            assert_eq!(
                curve.add(acc, acc),
                Div8::IDENTITY,
                "Every EvenGrayCodeSieve relation must be an exact principal divisor on Jac(C_8)!"
            );
        }
    }

    #[test]
    fn test_05_r3_l4_block_wiedemann_b4_past_64bits_and_pass_reduction() {
        // 96-bit prime modulus r = 2^96 - 17 (prime!)
        let r = U256::from_u128((1u128 << 96) - 17);
        assert!(is_prime_u256(r));
        let k = Fp::new(71);
        let n = 40usize;
        let mut rng = Prng::new(0x00B1_0C96);

        // Plant a known non-zero right nullvector x_true in F_r^40
        let x_true: Vec<U256> = (0..n).map(|_| rng.next_nonzero_u256_below(r)).collect();
        let mut rows: Vec<ModRow> = Vec::with_capacity(n + 8);
        for ri in 0..(n + 8) {
            let c0 = ri % n;
            let c1 = (ri * 5 + 3) % n;
            let c2 = (ri * 11 + 7) % n;
            if c0 == c1 || c1 == c2 || c0 == c2 {
                continue;
            }
            let a0 = rng.next_nonzero_u256_below(r);
            let a1 = rng.next_nonzero_u256_below(r);
            let s = a0
                .mul_mod(x_true[c0], r)
                .add_mod(a1.mul_mod(x_true[c1], r), r);
            let inv_x2 = x_true[c2].inv_mod(r).unwrap();
            let a2 = r.sub_mod(s.mul_mod(inv_x2, r), r);
            rows.push(vec![(c0, a0), (c1, a1), (c2, a2)]);
        }

        // Quick direct M-BM sanity on a small sequence too
        let mut tiny_seq = [[[U256::ZERO; BLOCK_B]; BLOCK_B]; 6];
        for (idx, mat) in tiny_seq.iter_mut().enumerate() {
            for (i, row) in mat.iter_mut().enumerate() {
                row[i] = U256::from_u64((idx as u64) + 1);
            }
        }
        let mbm = matrix_berlekamp_massey_b4(&tiny_seq, r, &k);
        assert_eq!(mbm.len(), 2 * BLOCK_B);

        let bw = solve_right_nullvector_block_wiedemann(&rows, n, r, 0x005E_EDB4, &k)
            .expect("Block Wiedemann b=4 must solve 96-bit sparse system");
        assert!(verify_right_nullvector(&rows, &bw.nullvec, r));
        assert!(
            bw.sequential_spmv_passes < bw.scalar_wiedemann_equiv_passes / 2,
            "Block Wiedemann b=4 must cut sequential SpMV passes sharply ({} vs {})",
            bw.sequential_spmv_passes,
            bw.scalar_wiedemann_equiv_passes
        );

        // Verify nullvector is a scalar multiple of x_true
        let ratio = bw.nullvec[0].mul_mod(x_true[0].inv_mod(r).unwrap(), r);
        for i in 0..n {
            assert_eq!(bw.nullvec[i], ratio.mul_mod(x_true[i], r));
        }
    }

    #[test]
    fn test_06_r3_l3_phi8_node_pencil_correspondence_and_live_dlp() {
        let (octic, cert) = PlaneOctic8::sample_certified(101, 0xF108_0101, 95)
            .expect("certified genus-8 plane octic at p=101");
        assert_eq!(cert.geometric_genus, 8);
        assert_eq!(cert.certified_ordinary_nodes, 13);
        assert_eq!(cert.extra_singularities_over_fbar, 0);

        let census = run_phi8_node_vs_diem_census(&octic);
        assert_eq!(census.nodes_scanned, 13);
        assert!(census.node_lines_swept >= 13 * 101);

        let km = KhuriMakdisiOctic::build(&octic).expect("Khuri-Makdisi build");
        let corr = certify_phi8_algebraic_correspondence(&octic, &km, 0xC044_0101);
        assert!(
            corr.all_verified,
            "Node-anchored / adjoint quartic / canonical correspondence must verify identically on J(D'_8)"
        );
        assert_eq!(corr.homomorphism_checks_passed, 3);

        // Live coordinate-only DLP solve on J(D'_8)(F_101) with Node-Enhanced + Block Wiedemann b=4!
        let (d1, r_prime, _) =
            certify_octic_prime_subgroup(&octic, &km, 0xC347_0101).expect("certify prime subgroup");
        let mut rng = Prng::new(0xD8_5EC4);
        let secret = rng.next_nonzero_u256_below(r_prime);
        let d2 = km.mul_u256(&octic.k, &d1, secret);

        let rec =
            solve_phi8_node_enhanced_dlp(&octic, &km, &d1, &d2, Some(r_prime), 2, 0x5017_0308)
                .expect("R3 Phi_8 node-enhanced DLP must succeed");
        assert!(rec.verified_on_jac_d8);
        assert_eq!(rec.d_hat, secret);
        assert!(rec.block_wiedemann_passes > 0);
    }

    #[test]
    fn test_07_r3_l3_phi8_p73_sampling_and_census() {
        let (octic73, cert73) = PlaneOctic8::sample_certified(73, 0xF108_0073, 95)
            .expect("certified genus-8 plane octic at p=73 with >=95 smooth points");
        assert_eq!(cert73.geometric_genus, 8);
        assert!(octic73.smooth_pts.len() >= 95);
        let km73 = KhuriMakdisiOctic::build(&octic73).expect("Khuri-Makdisi at p=73");
        let corr73 = certify_phi8_algebraic_correspondence(&octic73, &km73, 0xC044_0073);
        assert!(corr73.all_verified);
    }

    #[test]
    fn test_08_all_r3_and_frozen_r2_hyperelliptic_arms_e2e_p23() {
        let (curve, ord) = sample_ordinary_general_with_r(23, 0x2026_1209 ^ 23, 22);
        let r = ord.prime_subgroup_r;
        let mut rng = Prng::new(0xE2E_0023);
        let d1 = curve.sample_subgroup_generator(ord.cofactor_h, r, &mut rng);
        let secret = rng.next_nonzero_u256_below(r);
        let d2 = curve.mul_u256(d1, secret);

        let arms = [
            R3SolverMethod::FrozenR2SplitEvenPade,
            R3SolverMethod::FrozenR2OddGraySieve,
            R3SolverMethod::FrozenR2OddGrayDcap3,
            R3SolverMethod::R3L2EvenGraySieve { d_cap: 3 },
            R3SolverMethod::R3L4OddGrayBlockWied { d_cap: 3 },
            R3SolverMethod::R3L4EvenGrayBlockWied { d_cap: 3 },
        ];
        for method in arms {
            let rec = solve_r3_jacobian_logarithm(&curve, d1, d2, r, method, 23007)
                .unwrap_or_else(|e| panic!("{} failed at p=23: {e}", method.label()));
            assert!(rec.verified_on_jac);
            assert_eq!(
                rec.d_hat,
                secret,
                "{} recovered wrong scalar",
                method.label()
            );
            assert!(rec.total_ops.fpm() > 0);
        }
    }

    #[test]
    fn test_09_r3_l4_order_free_multi_target_k4_e2e() {
        let (curve, ord) = sample_ordinary_general_with_r(23, 0x2026_1209 ^ 23, 22);
        let r = ord.prime_subgroup_r;
        let mut rng = Prng::new(0x0F4E_4444);
        let d1 = curve.sample_subgroup_generator(ord.cofactor_h, r, &mut rng);
        let mut secrets = Vec::new();
        let mut targets = Vec::new();
        for _ in 0..4 {
            let s = rng.next_nonzero_u256_below(r);
            targets.push(curve.mul_u256(d1, s));
            secrets.push(s);
        }

        // ZERO order knowledge passed!
        let rec = solve_order_free_multi_target(&curve, d1, &targets, 2, 0x9999)
            .expect("Order-Free Multi-Target K=4 must succeed");
        assert!(rec.all_verified_on_jac);
        assert_eq!(rec.recovered_order, r);
        assert_eq!(rec.d_hats, secrets);
        assert!(rec.crt_primes_used >= 2);
        assert!(rec.bw4_sequential_passes > 0);
    }

    #[test]
    fn test_10_negative_controls_and_deterministic_replay() {
        let (curve, ord) = sample_ordinary_general_with_r(23, 0x2026_1209 ^ 23, 22);
        let r = ord.prime_subgroup_r;
        let mut rng = Prng::new(0x4E6A_0023);
        let d1 = curve.sample_subgroup_generator(ord.cofactor_h, r, &mut rng);
        let secret = rng.next_nonzero_u256_below(r);
        let d2 = curve.mul_u256(d1, secret);

        // Mutated divisor rejected
        let mut bad_d2 = d2;
        bad_d2.v[0] = (u64::from(bad_d2.v[0]) + 1) as u32 % 23;
        assert!(solve_r3_jacobian_logarithm(
            &curve,
            d1,
            bad_d2,
            r,
            R3SolverMethod::R3L4EvenGrayBlockWied { d_cap: 3 },
            42
        )
        .is_err());

        // Identity generator rejected
        assert!(solve_r3_jacobian_logarithm(
            &curve,
            Div8::IDENTITY,
            d2,
            r,
            R3SolverMethod::R3L4EvenGrayBlockWied { d_cap: 3 },
            42
        )
        .is_err());

        // Exact deterministic replay on R3-L4-EvenGray-BW4-Dcap3
        let a = solve_r3_jacobian_logarithm(
            &curve,
            d1,
            d2,
            r,
            R3SolverMethod::R3L4EvenGrayBlockWied { d_cap: 3 },
            7777,
        )
        .unwrap();
        let b = solve_r3_jacobian_logarithm(
            &curve,
            d1,
            d2,
            r,
            R3SolverMethod::R3L4EvenGrayBlockWied { d_cap: 3 },
            7777,
        )
        .unwrap();
        assert_eq!(a.d_hat, secret);
        assert_eq!(a.d_hat, b.d_hat);
        assert_eq!(a.total_ops, b.total_ops);
        assert_eq!(a.relations_collected, b.relations_collected);
        assert_eq!(a.sequential_spmv_passes, b.sequential_spmv_passes);
    }

    #[test]
    fn test_11_block_wiedemann_matches_scalar_on_real_jac_matrix() {
        let (curve, ord) = sample_ordinary_general_with_r(23, 0x2026_1209 ^ 23, 22);
        let fb = FactorBase1::build(&curve);
        let even = EvenModel8::build(&curve, &fb).unwrap();
        let affine_fb: Vec<usize> = (0..fb.len()).filter(|&i| i != even.p0_fb_idx).collect();
        let mut egray = EvenGrayCodeSieve::new(23, fb.len());
        let mut rng = Prng::new(0x1111_2222);
        let mut lp_map = std::collections::HashMap::new();
        let mut next_lp = fb.len();
        let mut raw_rows = Vec::new();
        for t in 0..30 {
            let mut idxs = [0usize; GENUS];
            for (j, slot) in idxs.iter_mut().enumerate() {
                *slot = affine_fb[(t + j) % affine_fb.len()];
            }
            idxs.sort_unstable();
            let mut batch = Vec::new();
            egray.sweep_even_tuple(&curve, &fb, &even, &idxs, 0, 32, &mut rng, &mut batch);
            for dec in batch {
                let mut row = Vec::new();
                for (i, c) in dec.deg1_terms {
                    row.push((i, i64::from(c)));
                }
                for (qp, c) in dec.quad_terms {
                    let col = *lp_map.entry(qp).or_insert_with(|| {
                        let id = next_lp;
                        next_lp += 1;
                        id
                    });
                    row.push((col, i64::from(c)));
                }
                raw_rows.push(row);
            }
        }
        let sys = peel_2core_and_contract(
            &raw_rows,
            fb.len(),
            next_lp,
            3,
            36,
            Some(ord.prime_subgroup_r),
            &curve.k,
        );
        if sys.rows_mod.len() >= sys.active_cols.len() + 4 {
            let x_s = solve_right_nullvector_u256(
                &sys.rows_mod,
                sys.active_cols.len(),
                ord.prime_subgroup_r,
                11,
                &curve.k,
            )
            .unwrap();
            let bw = solve_right_nullvector_block_wiedemann(
                &sys.rows_mod,
                sys.active_cols.len(),
                ord.prime_subgroup_r,
                22,
                &curve.k,
            )
            .unwrap();
            assert!(verify_right_nullvector(
                &sys.rows_mod,
                &x_s,
                ord.prime_subgroup_r
            ));
            assert!(verify_right_nullvector(
                &sys.rows_mod,
                &bw.nullvec,
                ord.prime_subgroup_r
            ));
        }
    }
}
