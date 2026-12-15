//! Genus-5 (`g = 5`) Pure Index Calculus Round-4 Crate (`hecdlp_pure_ic_r4_g5_20261210`).
//!
//! 100% pure Rust (`edition = "2021"`, zero external dependencies).
//! Strictly ordinary non-special genus-5 curves (`Aut(C_5) = {+-1}`, Hasse–Witt rank `5`,
//! `j(h) != 0, 1728`, non-anomalous, MOV `k > 12`, `|B| / sqrt(r) < 0.50`).
//! ZERO non-index-calculus algorithms anywhere in this crate.

pub mod block_wiedemann8;
pub mod curve;
pub mod even_pade;
pub mod field;
pub mod kedlaya;
pub mod pellet_ntt;
pub mod phi5_adjoint;
pub mod poly;
pub mod sge_bigray;
pub mod solvers;

#[cfg(test)]
mod tests {
    use crate::block_wiedemann8::{
        backsubstitute_sge_mod_r, backsubstitute_unimodular_mod_r,
        block_wiedemann_nullspace_b8_adaptive, i64_to_mod_r, sge_compress_mod_r,
        sge_compress_unimodular_int, IntRelRow, RelRow,
    };
    use crate::curve::{
        assert_nonspecial_elliptic_or_cubic, assert_ordinary_nonspecial_curve,
        sample_ordinary_nonspecial_curve, Div5, HyperCurve5, GENUS,
    };
    use crate::even_pade::EvenModel5;
    use crate::field::{
        jacobi_symbol_u64, mod_r_add, mod_r_inv, mod_r_mul, precompute_two128_mod_r, FieldTables,
        OpCounter, SplitMix64, U256Acc,
    };
    use crate::kedlaya::find_certified_ordinary_curve;
    use crate::pellet_ntt::{
        batch_classify_remtree, batch_filter_complete_split_r4_l1a, classify_single_gcd_ref,
        div_rem_monic_schoolbook, div_rem_ntt_scaled, ntt_mul_exact_mod_p, pellet_disc_jacobi,
        FactorBaseProduct, FrobeniusChain, RemTreeBackend, SplitClass,
    };
    use crate::phi5_adjoint::{
        build_certified_phi5_model_with_min_nodes, solve_phi5_r4, FourNodeReducedResultant,
        Phi5SolverMode,
    };
    use crate::poly::{cz_roots, BigPoly, Poly};
    use crate::sge_bigray::{collect_bigray_even_int_rows, descend_target_zero_walk, BiGrayEven3};
    use crate::solvers::{
        build_degree1_fb, compare_la_3way_on_same_matrix, solve_hecdlp_g5_r4,
        solve_order_free_multi_target_r4, SolverArm,
    };

    /// Sample a certified ordinary curve + prime subgroup generator `G` of exact order `r`.
    fn sample_curve_and_generator(p: u64, seed: u64) -> (HyperCurve5, u128, Div5) {
        let min_r = (p as u128).pow(3);
        let (curve, kres) =
            find_certified_ordinary_curve(p, min_r, 10_000_000, seed).expect("certified curve");
        let r = kres.largest_prime_r;
        let cofactor = kres.jacobian_order / r;
        let mut rng = SplitMix64::new(seed ^ 0xCAFE_BABE);
        let mut ops = OpCounter::default();
        let tab = FieldTables::new(p);
        let (fb, _) = build_degree1_fb(&curve, &tab, &mut ops);
        for attempt in 0..64usize {
            let mut sum = Div5::ZERO;
            for _ in 0..7 {
                let (x, y) = fb[rng.gen_range_usize(fb.len())];
                let pt = Div5::from_polys(&Poly::x_minus(x, p), &Poly::constant(y, p));
                sum = curve.add(&sum, &pt, &mut ops);
            }
            let g_div = curve.scalar_mul(cofactor, &sum, &mut ops);
            if !g_div.is_identity() && curve.scalar_mul(r, &g_div, &mut ops).is_identity() {
                return (curve, r, g_div);
            }
            let _ = attempt;
        }
        panic!("failed to sample prime-order generator at p={p}");
    }

    /// Generate genuinely mixed random reduced `Jac(C_5)` divisors (NOT unreduced point sums!)
    /// via random scalar multiples so `u(x)` has genuine `S_5` splitting statistics.
    fn sample_mixed_jac_divisors(
        curve: &HyperCurve5,
        g_div: &Div5,
        r: u128,
        count: usize,
        seed: u64,
    ) -> Vec<Poly> {
        let mut rng = SplitMix64::new(seed);
        let mut ops = OpCounter::default();
        let mut out = Vec::with_capacity(count);
        for _ in 0..count {
            let k = 2 + (rng.next_u64() as u128 % (r.saturating_sub(3).max(1)));
            let d = curve.scalar_mul(k, g_div, &mut ops);
            if d.deg as usize == GENUS {
                out.push(d.to_polys().0);
            }
        }
        out
    }

    #[test]
    fn test_01_special_and_degenerate_curve_rejections() {
        assert!(assert_nonspecial_elliptic_or_cubic(73, 0, 5).is_err());
        assert!(assert_nonspecial_elliptic_or_cubic(73, 5, 0).is_err());
        assert!(assert_nonspecial_elliptic_or_cubic(73, 3, 7).is_ok());

        let mut iso = [0u64; 12];
        iso[0] = 1;
        iso[11] = 1;
        let c_iso = HyperCurve5::new(73, &iso).expect("iso");
        assert!(assert_ordinary_nonspecial_curve(&c_iso, None, None).is_err());

        let mut odd_sym = [0u64; 12];
        odd_sym[1] = 13;
        odd_sym[3] = 11;
        odd_sym[5] = 7;
        odd_sym[7] = 5;
        odd_sym[9] = 3;
        odd_sym[11] = 1;
        let c_odd = HyperCurve5::new(73, &odd_sym).expect("odd_sym");
        assert!(assert_ordinary_nonspecial_curve(&c_odd, None, None).is_err());

        let mut sing = [0u64; 12];
        sing[11] = 1;
        sing[10] = 71;
        sing[9] = 1;
        if let Ok(c_sing) = HyperCurve5::new(73, &sing) {
            assert!(assert_ordinary_nonspecial_curve(&c_sing, None, None).is_err());
        }

        let (c_ok, _) = sample_ordinary_nonspecial_curve(73, 42).expect("sample ordinary");
        assert!(assert_ordinary_nonspecial_curve(&c_ok, None, Some(73)).is_err());
        assert!(assert_ordinary_nonspecial_curve(&c_ok, None, Some(3)).is_err());
    }

    #[test]
    fn test_02_jacobi_and_division_free_pellet_parity_deg2_to_deg5() {
        let p = 257u64;
        let tab = FieldTables::new(p);
        let mut rng = SplitMix64::new(0x2026_1210_0002);

        for a in 0..p {
            let j = jacobi_symbol_u64(a, p);
            let mut ops = OpCounter::default();
            let euler = if a == 0 {
                0
            } else if tab.sqrt_charged(a, &mut ops).is_some() {
                1
            } else {
                -1
            };
            assert_eq!(j, euler, "jacobi mismatch at a={a}");
        }

        for deg in 2..=5usize {
            let mut reject_count = 0usize;
            for _ in 0..80 {
                let mut coeffs = vec![0u64; deg + 1];
                for c in coeffs.iter_mut().take(deg) {
                    *c = rng.next_u64() % p;
                }
                coeffs[deg] = 1;
                let u = Poly::from_slice(&coeffs, p);
                let mut ops_p = OpCounter::default();
                let pel = pellet_disc_jacobi(&u, p, &mut ops_p);
                assert_eq!(ops_p.finv, 0, "pellet_disc_jacobi must use ZERO finv!");

                let mut ops_ref = OpCounter::default();
                let is_split =
                    classify_single_gcd_ref(&u, p, &mut ops_ref) == SplitClass::AllLinear;
                if is_split {
                    let roots =
                        cz_roots(&u, &tab, &mut rng, true, &mut ops_ref).unwrap_or_default();
                    if roots.len() == deg {
                        assert_eq!(pel, 1, "false negative on squarefree split poly deg={deg}!");
                    }
                }
                if pel == -1 {
                    reject_count += 1;
                    assert!(
                        !is_split,
                        "Pellet=-1 poly cannot be squarefree completely split!"
                    );
                }
            }
            assert!(
                (25..=58).contains(&reject_count),
                "deg={deg}: expected ~50% Pellet rejection, got {reject_count}/80"
            );
        }
    }

    #[test]
    fn test_03_r4_l1a_pellet_frob_batch_100pct_parity_mixed_jac_divisors() {
        let p = 131u64;
        let (curve, r, g_div) = sample_curve_and_generator(p, 7);
        let polys = sample_mixed_jac_divisors(&curve, &g_div, r, 300, 0x3333);
        assert!(polys.len() >= 250);

        let chain = FrobeniusChain::new(p);
        let mut ops_l1a = OpCounter::default();
        let (flags_l1a, pel_rej) = batch_filter_complete_split_r4_l1a(&polys, &chain, &mut ops_l1a);

        let mut ops_ref = OpCounter::default();
        let flags_ref: Vec<bool> = polys
            .iter()
            .map(|u| classify_single_gcd_ref(u, p, &mut ops_ref) == SplitClass::AllLinear)
            .collect();
        assert_eq!(
            flags_l1a, flags_ref,
            "R4-L1a must match Frozen-R3 SingleGCD 100%!"
        );
        let rej_frac = pel_rej as f64 / polys.len() as f64;
        assert!(
            rej_frac > 0.35 && rej_frac < 0.65,
            "Expected ~50% Pellet rejection on genuine mixed Jac divisors, got {:.3}",
            rej_frac
        );
        assert!(
            ops_l1a.fpm() < ops_ref.fpm(),
            "R4-L1a ({}) must beat Frozen-R3 SingleGCD ({})!",
            ops_l1a.fpm(),
            ops_ref.fpm()
        );
    }

    #[test]
    fn test_04_r4_l1b_scaled_2prime_and_3prime_ntt_exact_parity() {
        let mut rng = SplitMix64::new(0x4444_5555);
        for &p in &[257u64, 4099u64, 1_000_000_007u64] {
            let deg = 96;
            let a: Vec<u64> = (0..deg).map(|_| rng.next_u64() % p).collect();
            let b: Vec<u64> = (0..deg).map(|_| rng.next_u64() % p).collect();

            let mut ref_prod = vec![0u64; 2 * deg - 1];
            for i in 0..deg {
                for j in 0..deg {
                    ref_prod[i + j] =
                        (ref_prod[i + j] + ((a[i] as u128 * b[j] as u128) % p as u128) as u64) % p;
                }
            }
            while ref_prod.len() > 1 && *ref_prod.last().unwrap() == 0 {
                ref_prod.pop();
            }

            let mut ops = OpCounter::default();
            let got = ntt_mul_exact_mod_p(&a, &b, p, &mut ops);
            assert_eq!(got, ref_prod, "NTT product mismatch at p={p}");

            let mut m: Vec<u64> = (0..64).map(|_| rng.next_u64() % p).collect();
            m.push(1);
            let mut a_big: Vec<u64> = (0..180).map(|_| rng.next_u64() % p).collect();
            a_big.push(1);
            let a_bp = BigPoly::from_vec(a_big, p);
            let m_bp = BigPoly::from_vec(m, p);
            let mut ops_sb = OpCounter::default();
            let (q_sb, r_sb) = div_rem_monic_schoolbook(&a_bp, &m_bp, p, &mut ops_sb);
            let mut ops_ntt = OpCounter::default();
            let (q_ntt, r_ntt) = div_rem_ntt_scaled(&a_bp, &m_bp, p, 32, 32, &mut ops_ntt);
            assert_eq!(q_ntt.c, q_sb.c, "NTT quotient mismatch at p={p}");
            assert_eq!(r_ntt.c, r_sb.c, "NTT remainder mismatch at p={p}");
        }
    }

    #[test]
    fn test_05_r4_l1b_remtree_4way_backend_100pct_parity() {
        let p = 257u64;
        let tab = FieldTables::new(p);
        let mut rng = SplitMix64::new(0x5555_6666);
        let fb_xs: Vec<u64> = (0..128).map(|i| (i * 2 + 1) % p).collect();

        let mut cands = Vec::with_capacity(64);
        for i in 0..64usize {
            if i % 4 == 0 {
                let mut u = Poly::constant(1, p);
                for k in 0..5 {
                    let rx = fb_xs[(i + k * 7) % fb_xs.len()];
                    let mut tmp_ops = OpCounter::default();
                    u = u.mul(&Poly::x_minus(rx, p), p, &mut tmp_ops);
                }
                cands.push(u);
            } else {
                let mut cs = [0u64; 6];
                for c in cs.iter_mut().take(5) {
                    *c = rng.next_u64() % p;
                }
                cs[5] = 1;
                cands.push(Poly::from_slice(&cs, p));
            }
        }

        let backends = [
            RemTreeBackend::Schoolbook,
            RemTreeBackend::Karatsuba,
            RemTreeBackend::FrozenR3Ntt,
            RemTreeBackend::R4ScaledNtt,
        ];
        let mut ref_hits = None;
        for &be in &backends {
            let mut ops = OpCounter::default();
            let mut rng_c = SplitMix64::new(0x1111_2222);
            let fbp = FactorBaseProduct::build(p, &fb_xs, be, &mut ops);
            let hits =
                batch_classify_remtree(&fbp, &cands, &tab, &mut rng_c, be, true, false, &mut ops);
            if let Some(ref expected) = ref_hits {
                assert_eq!(&hits, expected, "RemTree backend {:?} parity mismatch!", be);
            } else {
                assert_eq!(hits.len(), 64);
                ref_hits = Some(hits);
            }
        }
    }

    #[test]
    fn test_06_u256_delayed_reduction_exact_parity() {
        let r = 1_000_000_000_000_000_000_000_000_000_057u128;
        let two128 = precompute_two128_mod_r(r);
        let mut rng = SplitMix64::new(0x6666_7777);

        for _ in 0..64 {
            let mut acc = U256Acc::default();
            let mut exact = 0u128;
            for _ in 0..24 {
                let a = (((rng.next_u64() as u128) << 40) ^ rng.next_u64() as u128) % r;
                let b = (((rng.next_u64() as u128) << 40) ^ rng.next_u64() as u128) % r;
                acc.add_mul_u128(a, b);
                exact = mod_r_add(r, exact, mod_r_mul(r, a, b));
            }
            let got = acc.reduce_mod_r(r, two128);
            assert_eq!(got, exact, "U256Acc delayed reduction mismatch!");
        }
    }

    #[test]
    fn test_07_r4_l3_bigray_even3_0fmul_step_and_exact_jac_identity() {
        let p = 73u64;
        let (curve, r, _) = sample_curve_and_generator(p, 1);
        let tab = FieldTables::new(p);
        let mut ops = OpCounter::default();
        let (fb, _) = build_degree1_fb(&curve, &tab, &mut ops);
        let em = EvenModel5::from_odd_curve(&curve, &mut ops).expect("even model");

        let even_fb = em.batch_map_fb_to_even(&fb, &mut ops);
        let xs3 = [even_fb[0].1, even_fb[1].1, even_fb[2].1];
        let ys3 = [even_fb[0].2, even_fb[1].2, even_fb[2].2];
        let xs_act: Vec<u64> = even_fb[3..].iter().map(|t| t.1).collect();
        let bg = BiGrayEven3::build(p, xs3, ys3, &xs_act, &mut ops);
        let mut r3 = Poly::ZERO;
        let mut s_pos = vec![0u64; xs_act.len()];
        let mut s_neg = vec![0u64; xs_act.len()];
        let has_neg = vec![true; xs_act.len()];
        let before = ops;
        bg.apply_sign_flip_pair(&mut r3, &mut s_pos, &mut s_neg, &has_neg, 0, true, &mut ops);
        bg.apply_sign_flip_pair(&mut r3, &mut s_pos, &mut s_neg, &has_neg, 1, true, &mut ops);
        assert_eq!(
            ops.fmul - before.fmul,
            0,
            "BiGray sign flip must use 0 fmul!"
        );
        assert_eq!(
            ops.finv - before.finv,
            0,
            "BiGray sign flip must use 0 finv!"
        );

        let mut rng = SplitMix64::new(0x7777_8888);
        let (rows, stats) = collect_bigray_even_int_rows(
            &curve,
            &em,
            &fb,
            fb.len(),
            fb.len(),
            false,
            40,
            &tab,
            &mut rng,
            &mut ops,
        );
        assert!(
            rows.len() >= 25,
            "expected >=25 BiGray rows, got {}",
            rows.len()
        );
        assert!(
            stats.a0_deg6_rels > 0 || stats.anz_deg7_rels > 0,
            "BiGray must harvest relations!"
        );
        for row in rows.iter().take(20) {
            let mut sum = Div5::ZERO;
            for &(col, coeff) in &row.entries {
                let (x, y) = fb[col as usize];
                let pt = Div5::from_polys(&Poly::x_minus(x, p), &Poly::constant(y, p));
                let term = if coeff >= 0 {
                    curve.scalar_mul(coeff as u128, &pt, &mut ops)
                } else {
                    let neg_pt = curve.neg(&pt, &mut ops);
                    curve.scalar_mul((-coeff) as u128, &neg_pt, &mut ops)
                };
                sum = curve.add(&sum, &term, &mut ops);
            }
            assert!(
                sum.is_identity(),
                "BiGray relation failed Jac(C_5) zero identity! (r={r})"
            );
        }
    }

    #[test]
    fn test_08_r4_l3_markowitz_sge_mod_r_and_backsubstitution_exact() {
        let r = 1_000_000_007u128;
        let ncols = 40usize;
        let mut rng = SplitMix64::new(0x8888_9999);
        let z_true: Vec<u128> = (0..ncols)
            .map(|_| 1 + (rng.next_u64() as u128 % (r - 1)))
            .collect();

        let mut rows = Vec::new();
        for i in 0..70usize {
            let c0 = i % (ncols - 2);
            let c1 = (i + 1) % (ncols - 2);
            let c2 = if i < 20 {
                ncols - 2
            } else {
                (i * 7 + 3) % ncols
            };
            if c0 == c1 || c0 == c2 || c1 == c2 {
                continue;
            }
            let a0 = 1 + (rng.next_u64() as u128 % 5);
            let a1 = 1 + (rng.next_u64() as u128 % 5);
            let sum = mod_r_add(
                r,
                mod_r_mul(r, a0, z_true[c0]),
                mod_r_mul(r, a1, z_true[c1]),
            );
            let inv_zc2 = mod_r_inv(r, z_true[c2]).unwrap();
            let a2 = mod_r_mul(r, (r - sum) % r, inv_zc2);
            rows.push(RelRow::from_mod_entries(
                vec![(c0 as u32, a0), (c1 as u32, a1), (c2 as u32, a2)],
                r,
            ));
        }

        let mut ops = OpCounter::default();
        let protected = [ncols - 2, ncols - 1];
        let sge = sge_compress_mod_r(&rows, ncols, &protected, 6, 4, 24, 12, r, &mut ops);
        assert!(
            sge.core_cols < ncols,
            "SGE must compress columns ({} -> {})!",
            ncols,
            sge.core_cols
        );

        let mut z_core = vec![0u128; sge.n_cols];
        for (new_c, &old_c) in sge.col_map_new_to_old.iter().enumerate() {
            z_core[new_c] = z_true[old_c as usize];
        }
        for row in &sge.rows {
            let mut acc = 0u128;
            for &(c, v) in &row.entries {
                acc = mod_r_add(r, acc, mod_r_mul(r, v, z_core[c as usize]));
            }
            assert_eq!(acc, 0, "SGE core row violated true kernel!");
        }
        let z_rec = backsubstitute_sge_mod_r(&sge, &z_core, r, &mut ops);
        let mut known_mask = vec![false; ncols];
        for &oc in &sge.col_map_new_to_old {
            known_mask[oc as usize] = true;
        }
        for (ec, _) in &sge.elim_log {
            known_mask[*ec as usize] = true;
        }
        for c in 0..ncols {
            if known_mask[c] {
                assert_eq!(
                    z_rec[c], z_true[c],
                    "SGE back-substitution mismatch at col {c}!"
                );
            }
        }
    }

    #[test]
    fn test_09_r4_l3_unimodular_sge_int_preserves_kernel_and_backsubstitutes() {
        let r = 998_244_353u128;
        let ncols = 32usize;
        let mut z_true = vec![0u128; ncols];
        z_true[0] = 3;
        z_true[1] = 7;
        for i in 2..ncols {
            z_true[i] = mod_r_add(r, z_true[i - 1], (r - z_true[i - 2]) % r);
        }
        let mut rows = Vec::new();
        for i in 0..(ncols - 2) {
            rows.push(IntRelRow::from_signed(&[
                (i as u32, 1),
                ((i + 1) as u32, -1),
                ((i + 2) as u32, 1),
            ]));
        }
        for i in 0..(ncols - 4) {
            rows.push(IntRelRow::from_signed(&[
                (i as u32, 1),
                ((i + 1) as u32, -1),
                ((i + 2) as u32, 2),
                ((i + 3) as u32, -1),
                ((i + 4) as u32, 1),
            ]));
        }

        let usge = sge_compress_unimodular_int(&rows, ncols, 4, 24, 12);
        assert!(
            usge.eliminated_cols > 0,
            "Unimodular SGE must eliminate cols!"
        );

        let mut z_core = vec![0u128; usge.n_core_cols];
        for (new_c, &old_c) in usge.col_map_new_to_old.iter().enumerate() {
            z_core[new_c] = z_true[old_c as usize];
        }
        for row in &usge.core_int_rows {
            let mut acc = 0u128;
            for &(c, v) in &row.entries {
                acc = mod_r_add(r, acc, mod_r_mul(r, i64_to_mod_r(v, r), z_core[c as usize]));
            }
            assert_eq!(acc, 0, "Unimodular SGE core row violated kernel!");
        }
        let mut ops = OpCounter::default();
        let z_rec = backsubstitute_unimodular_mod_r(&usge, &z_core, r, &mut ops);
        let mut known_mask = vec![false; ncols];
        for &oc in &usge.col_map_new_to_old {
            known_mask[oc as usize] = true;
        }
        for (ec, _, _) in &usge.elim_log_int {
            known_mask[*ec as usize] = true;
        }
        let mut recovered_count = 0usize;
        for c in 0..ncols {
            if known_mask[c] {
                assert_eq!(
                    z_rec[c], z_true[c],
                    "Unimodular back-sub mismatch at col {c}!"
                );
                recovered_count += 1;
            }
        }
        assert!(recovered_count >= ncols - 2);
    }

    #[test]
    fn test_10_r4_l4_delayed_reduction_block_wiedemann_b8_live_n72() {
        let r = 10_000_000_019u128;
        let ncols = 72usize;
        let mut rng = SplitMix64::new(0xAAAA_BBBB);
        let z_true: Vec<u128> = (0..ncols)
            .map(|_| 1 + (rng.next_u64() as u128 % (r - 1)))
            .collect();

        let mut rows = Vec::with_capacity(ncols + 16);
        for i in 0..(ncols + 16) {
            let c0 = i % ncols;
            let c1 = (i + 1) % ncols;
            let c2 = (i * 5 + 7) % ncols;
            let c3 = (i * 11 + 13) % ncols;
            if c0 == c1 || c0 == c2 || c0 == c3 || c1 == c2 || c1 == c3 || c2 == c3 {
                continue;
            }
            let a0 = 1 + (rng.next_u64() as u128 % 9);
            let a1 = 1 + (rng.next_u64() as u128 % 9);
            let a2 = 1 + (rng.next_u64() as u128 % 9);
            let s01 = mod_r_add(
                r,
                mod_r_mul(r, a0, z_true[c0]),
                mod_r_mul(r, a1, z_true[c1]),
            );
            let s012 = mod_r_add(r, s01, mod_r_mul(r, a2, z_true[c2]));
            let inv3 = mod_r_inv(r, z_true[c3]).unwrap();
            let a3 = mod_r_mul(r, (r - s012) % r, inv3);
            rows.push(RelRow::from_mod_entries(
                vec![
                    (c0 as u32, a0),
                    (c1 as u32, a1),
                    (c2 as u32, a2),
                    (c3 as u32, a3),
                ],
                r,
            ));
        }

        let mut ops = OpCounter::default();
        let sol = block_wiedemann_nullspace_b8_adaptive(&rows, ncols, 0x1010, r, 4, &mut ops)
            .expect("b=8 Block Wiedemann must find exact kernel!");
        assert_eq!(
            sol.block_size, 8,
            "N=72 >= 64 MUST execute live b = 8 Block Wiedemann!"
        );
        assert!(
            sol.mod_reductions_saved > 0,
            "CSR row-wise delayed reduction must save reductions!"
        );
        let z = sol.nullspace_vec;
        let scale = mod_r_mul(r, z[0], mod_r_inv(r, z_true[0]).unwrap());
        for i in 0..ncols {
            assert_eq!(
                z[i],
                mod_r_mul(r, scale, z_true[i]),
                "b=8 kernel mismatch at col {i}"
            );
        }
    }

    #[test]
    fn test_11_r4_l4_zero_walk_target_descent_exact_jac_identity() {
        let p = 73u64;
        let (curve, r, g_div) = sample_curve_and_generator(p, 1);
        let tab = FieldTables::new(p);
        let chain = FrobeniusChain::new(p);
        let mut ops = OpCounter::default();
        let mut group_ops = 0u64;
        let (fb, fb_map) = build_degree1_fb(&curve, &tab, &mut ops);
        let em = EvenModel5::from_odd_curve(&curve, &mut ops).expect("even model");
        let active_places: Vec<(u32, u64, u64)> = fb
            .iter()
            .enumerate()
            .map(|(i, &(x, y))| (i as u32, x, y))
            .collect();

        let mut rng = SplitMix64::new(0xBBBB_CCCC);
        let target = curve.scalar_mul(123_456_789u128 % r, &g_div, &mut ops);
        let hit = descend_target_zero_walk(
            &curve,
            &em,
            &target,
            &active_places,
            &fb_map,
            &tab,
            &chain,
            &mut rng,
            true,
            &mut ops,
            &mut group_ops,
        )
        .expect("zero-walk descent must succeed!");

        let mut sum = Div5::ZERO;
        for &(col, coeff) in &hit.fb_pairs {
            let (x, y) = fb[col as usize];
            let pt = Div5::from_polys(&Poly::x_minus(x, p), &Poly::constant(y, p));
            let term = if coeff >= 0 {
                curve.scalar_mul(coeff as u128, &pt, &mut ops)
            } else {
                let neg_pt = curve.neg(&pt, &mut ops);
                curve.scalar_mul((-coeff) as u128, &neg_pt, &mut ops)
            };
            sum = curve.add(&sum, &term, &mut ops);
        }
        assert_eq!(
            sum, target,
            "Zero-walk descent divisor identity failed on Jac(C_5)!"
        );
    }

    #[test]
    fn test_12_e2e_frozen_r3_vs_r4_bigray_sge_bw8_p73_and_p131() {
        for &p in &[73u64, 131u64] {
            let (curve, r, g_div) = sample_curve_and_generator(p, 1);
            let secret = 1 + (((r / 3) ^ 0x1357_2468) % (r - 2));
            let mut ops = OpCounter::default();
            let q_div = curve.scalar_mul(secret, &g_div, &mut ops);

            for arm in [
                SolverArm::FrozenR3FusedEvenGrayIc,
                SolverArm::FrozenR3BlockWiedemann4Ic,
                SolverArm::R4L3BiGraySgeBw8Ic,
            ] {
                let res = solve_hecdlp_g5_r4(arm, &curve, &g_div, &q_div, r, 101);
                assert!(res.verified, "{} failed at p={p}!", arm.name());
                assert_eq!(res.recovered, Some(secret));
                assert!(res.fb_over_sqrt_r < 0.50);
            }
        }
    }

    #[test]
    fn test_13_la_three_way_head_to_head_p257() {
        let p = 257u64;
        let (curve, r, g_div) = sample_curve_and_generator(p, 1);
        let secret = 1 + ((r / 5) % (r - 2));
        let mut ops = OpCounter::default();
        let q_div = curve.scalar_mul(secret, &g_div, &mut ops);
        let h2h = compare_la_3way_on_same_matrix(&curve, &g_div, &q_div, r, 202)
            .expect("3-way LA H2H at p=257");
        assert!(h2h.scalar_verified && h2h.bw4_verified && h2h.sge_bw8_verified);
        assert!(
            h2h.sge_cols < h2h.dcap_cols,
            "Markowitz SGE ({}) must shrink D_cap ({})!",
            h2h.sge_cols,
            h2h.dcap_cols
        );
        assert!(
            h2h.sge_bw8_seq_spmv_passes < h2h.scalar_seq_spmv_passes,
            "SGE+BW8 passes ({}) must beat b=1 ({})!",
            h2h.sge_bw8_seq_spmv_passes,
            h2h.scalar_seq_spmv_passes
        );
    }

    #[test]
    fn test_14_r4_l2_phi5_four_node_conic_and_nodes_p257() {
        let p = 257u64;
        let model = build_certified_phi5_model_with_min_nodes(p, 4, 1)
            .expect("certified 5-nodal Phi_5 with >=4 rational nodes at p=257");
        let tab = FieldTables::new(p);
        let mut ops = OpCounter::default();
        let mut rng = SplitMix64::new(0x1414_1414);
        let (smooth_pts, nodes) = model.enumerate_smooth_and_nodes_fast(&tab, &mut rng, &mut ops);
        assert!(
            nodes.len() >= 4,
            "Expected >= 4 (all 5) rational ordinary nodes at p=257, got {}",
            nodes.len()
        );
        let r4 = FourNodeReducedResultant::build(
            p,
            [nodes[0], nodes[1], nodes[2], nodes[3]],
            &smooth_pts,
            &mut ops,
        )
        .expect("4-node Cremona conic pencil at p=257");
        assert_eq!(r4.p, p);
    }

    #[test]
    fn test_15_r4_l2_phi5_unlocks_live_e2e_dlp_at_p257_below_r3_509_floor() {
        let p = 257u64;
        let model = build_certified_phi5_model_with_min_nodes(p, 4, 6257)
            .expect("Phi_5 with 5 rational nodes at p=257");
        let kres = crate::kedlaya::kedlaya_jacobian_order_g5(&model.odd_curve)
            .expect("kedlaya on Phi_5 curve");
        let r = kres.largest_prime_r;
        assert!(r >= (p as u128).pow(3));
        let cofactor = kres.jacobian_order / r;
        let tab = FieldTables::new(p);
        let mut ops = OpCounter::default();
        let (fb, _) = build_degree1_fb(&model.odd_curve, &tab, &mut ops);
        let mut rng = SplitMix64::new(0x1515_1515);
        let mut g_div = Div5::ZERO;
        for _ in 0..32 {
            let mut sum = Div5::ZERO;
            for _ in 0..7 {
                let (x, y) = fb[rng.gen_range_usize(fb.len())];
                let pt = Div5::from_polys(&Poly::x_minus(x, p), &Poly::constant(y, p));
                sum = model.odd_curve.add(&sum, &pt, &mut ops);
            }
            let cand = model.odd_curve.scalar_mul(cofactor, &sum, &mut ops);
            if !cand.is_identity() && model.odd_curve.scalar_mul(r, &cand, &mut ops).is_identity() {
                g_div = cand;
                break;
            }
        }
        assert!(!g_div.is_identity());
        let secret = 1 + ((r / 7) % (r - 2));
        let q_div = model.odd_curve.scalar_mul(secret, &g_div, &mut ops);

        let (res, stats) = solve_phi5_r4(
            &model,
            &g_div,
            &q_div,
            r,
            Phi5SolverMode::R4L2AdjointSgeB8,
            303,
        );
        assert!(
            res.verified,
            "R4-L2 Phi_5 Adjoint Conic + Cubic MUST unlock live E2E DLP at p=257 < 509! (nodes={}, rels={}, core={}x{})",
            stats.rational_nodes,
            res.relations,
            res.core_rows,
            res.core_cols
        );
        assert_eq!(res.recovered, Some(secret));
        assert!(
            stats.four_node_conic_deg3_rels
                + stats.five_node_adjoint_cubic_rels
                + stats.node_anchored_deg4_rels
                > 0,
            "Phi_5 R4-L2 must harvest genuine adjoint/nodal relations!"
        );
    }

    #[test]
    fn test_16_r4_l4_unimodular_sge_order_free_multi_target_k32_p73() {
        let p = 73u64;
        let (curve, r, g_div) = sample_curve_and_generator(p, 1);
        let mut rng = SplitMix64::new(0x1616_1616);
        let mut ops = OpCounter::default();
        let mut secrets = Vec::with_capacity(32);
        let mut targets = Vec::with_capacity(32);
        for _ in 0..32 {
            let s = 1 + (rng.next_u64() as u128 % (r - 2));
            secrets.push(s);
            targets.push(curve.scalar_mul(s, &g_div, &mut ops));
        }

        let res = solve_order_free_multi_target_r4(&curve, &g_div, &targets, 404);
        assert_eq!(
            res.recovered_order_r,
            Some(r),
            "Order-free CRT must recover exact r!"
        );
        assert_eq!(res.verified_targets, 32, "All 32/32 targets must verify!");
        assert!(
            res.unimodular_sge_eliminated_cols > 0,
            "Unimodular +-1 SGE over Z must shrink FB core!"
        );
        for (i, &sec) in secrets.iter().enumerate() {
            assert_eq!(res.recovered_dlogs[i], Some(sec));
        }
    }

    #[test]
    fn test_17_negative_controls_rejected() {
        let p = 73u64;
        let (curve, r, g_div) = sample_curve_and_generator(p, 1);
        let mut ops = OpCounter::default();
        let q_div = curve.scalar_mul(17, &g_div, &mut ops);

        let o1 = solve_hecdlp_g5_r4(SolverArm::R4L3BiGraySgeBw8Ic, &curve, &g_div, &q_div, 21, 1);
        assert!(!o1.verified && o1.capped_or_exhausted);
        let o2 = solve_hecdlp_g5_r4(
            SolverArm::R4L3BiGraySgeBw8Ic,
            &curve,
            &g_div,
            &q_div,
            1009,
            1,
        );
        assert!(!o2.verified && o2.capped_or_exhausted);
        let o3 = solve_hecdlp_g5_r4(
            SolverArm::R4L3BiGraySgeBw8Ic,
            &curve,
            &Div5::ZERO,
            &q_div,
            r,
            1,
        );
        assert!(!o3.verified && o3.capped_or_exhausted);
        let bad_div = Div5::from_polys(&Poly::x_minus(1, p), &Poly::constant(999_999 % p, p));
        if !curve.is_valid_divisor(&bad_div, &mut ops) {
            let o4 = solve_hecdlp_g5_r4(
                SolverArm::R4L3BiGraySgeBw8Ic,
                &curve,
                &g_div,
                &bad_div,
                r,
                1,
            );
            assert!(!o4.verified && o4.capped_or_exhausted);
        }
    }

    #[test]
    fn test_18_deterministic_replay_and_aa_control() {
        let p = 73u64;
        let (curve, r, g_div) = sample_curve_and_generator(p, 1);
        let secret = 1 + ((r / 11) % (r - 2));
        let mut ops = OpCounter::default();
        let q_div = curve.scalar_mul(secret, &g_div, &mut ops);

        let a1 = solve_hecdlp_g5_r4(
            SolverArm::R4L3BiGraySgeBw8Ic,
            &curve,
            &g_div,
            &q_div,
            r,
            777,
        );
        let a2 = solve_hecdlp_g5_r4(
            SolverArm::R4L3BiGraySgeBw8Ic,
            &curve,
            &g_div,
            &q_div,
            r,
            777,
        );
        assert!(a1.verified && a2.verified);
        assert_eq!(a1.recovered, a2.recovered);
        assert_eq!(a1.total_ops.fpm(), a2.total_ops.fpm());
        assert_eq!(a1.rel_ops.fpm(), a2.rel_ops.fpm());
        assert_eq!(a1.la_ops.fpm(), a2.la_ops.fpm());
        assert_eq!(a1.seq_spmv_passes, a2.seq_spmv_passes);
        assert_eq!(a1.core_cols, a2.core_cols);

        let b1 = solve_hecdlp_g5_r4(
            SolverArm::R4L3BiGraySgeBw8Ic,
            &curve,
            &g_div,
            &q_div,
            r,
            888,
        );
        assert!(b1.verified);
        assert_eq!(b1.recovered, Some(secret));
        let ratio = a1.total_ops.fpm() as f64 / b1.total_ops.fpm() as f64;
        assert!(
            ratio > 0.4 && ratio < 2.5,
            "A/A ratio out of bounds: {ratio}"
        );
    }
}
