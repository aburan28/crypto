#![forbid(unsafe_code)]
//! Genus-5 (`g = 5`) Pure Index Calculus Round-5 Crate (`hecdlp_pure_ic_r5_g5_20261213`).
//!
//! 100% pure Rust (`edition = "2021"`, zero external dependencies, `#![forbid(unsafe_code)]`).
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
    use std::collections::{BTreeMap, BTreeSet};

    use crate::block_wiedemann8::{
        apply_normal_op_signsplit_block, apply_normal_op_signsplit_scalar,
        backsubstitute_sge_mod_r, backsubstitute_unimodular_mod_r,
        block_wiedemann_nullspace_b8_adaptive, block_wiedemann_signsplit_b8_adaptive, i64_to_mod_r,
        sge_compress_mod_r, sge_compress_unimodular_int, IntRelRow, RelRow, SignSplitCsr,
    };
    use crate::curve::{
        assert_nonspecial_elliptic_or_cubic, assert_ordinary_nonspecial_curve,
        sample_ordinary_nonspecial_curve, Div5, HyperCurve5, GENUS,
    };
    use crate::even_pade::EvenModel5;
    use crate::field::{
        fp_add, fp_batch_inv, fp_mul, fp_sub, jacobi_symbol_u64, mod_r_add, mod_r_inv, mod_r_mul,
        mod_r_sub, precompute_two128_mod_r, FieldTables, OpCounter, SplitMix64, U256Acc,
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

    fn sample_curve_and_generator(p: u64, seed: u64) -> (HyperCurve5, u128, Div5) {
        let min_r = (p as u128).pow(3).min(1_000_000_000);
        let (curve, kres) =
            find_certified_ordinary_curve(p, min_r, 10_000_000, seed).expect("certified curve");
        let r = kres.largest_prime_r;
        let cofactor = kres.jacobian_order / r;
        let mut rng = SplitMix64::new(seed ^ 0xCAFE_BABE);
        let mut ops = OpCounter::default();
        let tab = FieldTables::new(p);
        let (fb, _) = build_degree1_fb(&curve, &tab, &mut ops);
        for _ in 0..64usize {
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
        }
        panic!("failed to sample prime-order generator at p={p}");
    }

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

    fn ref_normal_op_scalar(
        rows: &[RelRow],
        n_cols: usize,
        d_row: &[u128],
        d_col: &[u128],
        x: &[u128],
        r: u128,
    ) -> Vec<u128> {
        let dx: Vec<u128> = (0..n_cols).map(|c| mod_r_mul(r, d_col[c], x[c])).collect();
        let mut y = vec![0u128; n_cols];
        for (ri, row) in rows.iter().enumerate() {
            let mut acc = 0u128;
            for &(c, v) in &row.entries {
                acc = mod_r_add(r, acc, mod_r_mul(r, v, dx[c as usize]));
            }
            if acc == 0 {
                continue;
            }
            let w_acc = mod_r_mul(r, d_row[ri], acc);
            if w_acc == 0 {
                continue;
            }
            for &(c, v) in &row.entries {
                y[c as usize] = mod_r_add(r, y[c as usize], mod_r_mul(r, v, w_acc));
            }
        }
        y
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
        let mut rng = SplitMix64::new(0x2026_1213_0002);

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
                    assert!(!is_split, "Pellet=-1 poly cannot be squarefree split!");
                }
            }
            assert!(
                (25..=58).contains(&reject_count),
                "deg={deg}: expected ~50% Pellet rejection, got {reject_count}/80"
            );
        }
    }

    #[test]
    fn test_03_signsplit_csr_bit_exact_spmv_parity_scalar_and_block8() {
        let r = 1_000_000_000_000_000_000_000_000_000_057u128;
        let two128 = precompute_two128_mod_r(r);
        let n_cols = 48usize;
        let n_rows = 64usize;
        let mut rng = SplitMix64::new(0x5165_0003);

        let mut rows = Vec::with_capacity(n_rows);
        for ri in 0..n_rows {
            let mut pairs = Vec::new();
            for k in 0..7usize {
                let col = ((ri * 5 + k * 7) % n_cols) as u32;
                let v = match (ri + k) % 10 {
                    0..=4 => 1u128,
                    5..=7 => r - 1,
                    8 => 2,
                    _ => 3 + (rng.next_u64() as u128 % 997),
                };
                pairs.push((col, v));
            }
            rows.push(RelRow::from_mod_entries(pairs, r));
        }

        let csr = SignSplitCsr::from_rel_rows(&rows, r);
        assert!(csr.unit_entries * 2 > csr.total_entries);
        assert!(
            csr.unit_entries_pct() > 70.0,
            "unit_pct={:.2}",
            csr.unit_entries_pct()
        );

        let d_row: Vec<u128> = (0..n_rows)
            .map(|_| 1 + (rng.next_u64() as u128 % (r - 1)))
            .collect();
        let d_col: Vec<u128> = (0..n_cols)
            .map(|_| 1 + (rng.next_u64() as u128 % (r - 1)))
            .collect();
        let x: Vec<u128> = (0..n_cols)
            .map(|_| (((rng.next_u64() as u128) << 40) ^ rng.next_u64() as u128) % r)
            .collect();

        let expected = ref_normal_op_scalar(&rows, n_cols, &d_row, &d_col, &x, r);
        let mut ops_sc = OpCounter::default();
        let mut mod_saved = 0u64;
        let mut fmul_saved = 0u64;
        let got_sc = apply_normal_op_signsplit_scalar(
            &csr,
            n_cols,
            &d_row,
            &d_col,
            &x,
            r,
            two128,
            &mut ops_sc,
            &mut mod_saved,
            &mut fmul_saved,
        );
        assert_eq!(got_sc, expected, "SignSplit scalar SpMV parity mismatch!");
        assert!(fmul_saved > 0, "SignSplit must save fmuls!");

        let mut xb = vec![[0u128; 8]; n_cols];
        let mut exp_cols = Vec::with_capacity(8);
        for k in 0..8 {
            let xk: Vec<u128> = (0..n_cols)
                .map(|_| (((rng.next_u64() as u128) << 40) ^ rng.next_u64() as u128) % r)
                .collect();
            for (row, &val) in xb.iter_mut().zip(&xk) {
                row[k] = val;
            }
            exp_cols.push(ref_normal_op_scalar(&rows, n_cols, &d_row, &d_col, &xk, r));
        }
        let mut ops_b8 = OpCounter::default();
        let mut mod_saved_b8 = 0u64;
        let mut fmul_saved_b8 = 0u64;
        let got_b8 = apply_normal_op_signsplit_block::<8>(
            &csr,
            n_cols,
            &d_row,
            &d_col,
            &xb,
            r,
            two128,
            &mut ops_b8,
            &mut mod_saved_b8,
            &mut fmul_saved_b8,
        );
        for (c, row) in got_b8.iter().enumerate() {
            for k in 0..8 {
                assert_eq!(
                    row[k], exp_cols[k][c],
                    "SignSplit B=8 parity mismatch at c={c}, k={k}!"
                );
            }
        }
        assert!(fmul_saved_b8 >= 8 * fmul_saved);
    }

    #[test]
    fn test_04_signsplit_bw8_live_n72_kernel_and_fmul_savings() {
        let r = 1_000_000_000_039u128;
        let n_cols = 72usize;
        let n_rows = 88usize;
        let mut rng = SplitMix64::new(0x5165_0004);
        let z_true: Vec<u128> = (0..n_cols)
            .map(|_| 1 + (rng.next_u64() as u128 % (r - 1)))
            .collect();

        let mut rows = Vec::with_capacity(n_rows);
        for ri in 0..n_rows {
            let mut entries = Vec::with_capacity(6);
            let mut cols_used = Vec::with_capacity(6);
            while cols_used.len() < 5 {
                let c = rng.gen_range_usize(n_cols - 1);
                if !cols_used.contains(&c) {
                    cols_used.push(c);
                }
            }
            let mut sum = 0u128;
            for (idx, &c) in cols_used.iter().enumerate() {
                let sgn = if (ri + idx) % 2 == 0 { 1u128 } else { r - 1 };
                entries.push((c as u32, sgn));
                sum = mod_r_add(r, sum, mod_r_mul(r, sgn, z_true[c]));
            }
            let last_c = (n_cols - 1) as u32;
            let inv_last = mod_r_inv(r, z_true[n_cols - 1]).expect("inv");
            let c_last = mod_r_mul(r, mod_r_sub(r, 0, sum), inv_last);
            if c_last != 0 {
                entries.push((last_c, c_last));
            }
            rows.push(RelRow::from_mod_entries(entries, r));
        }

        let mut ops_r4 = OpCounter::default();
        let sol_r4 = block_wiedemann_nullspace_b8_adaptive(&rows, n_cols, 0xA4, r, 4, &mut ops_r4)
            .expect("R4 BW8 kernel");
        let mut ops_r5 = OpCounter::default();
        let sol_r5 = block_wiedemann_signsplit_b8_adaptive(&rows, n_cols, 0xA4, r, 4, &mut ops_r5)
            .expect("R5 SignSplit BW8 kernel");

        assert_eq!(sol_r4.block_size, 8);
        assert_eq!(sol_r5.block_size, 8);
        assert!(sol_r5.fmuls_saved_signsplit > 0);
        assert!(sol_r5.unit_entries_pct > 75.0);

        let scale_r4 = mod_r_mul(r, sol_r4.nullspace_vec[0], mod_r_inv(r, z_true[0]).unwrap());
        let scale_r5 = mod_r_mul(r, sol_r5.nullspace_vec[0], mod_r_inv(r, z_true[0]).unwrap());
        for c in 0..n_cols {
            assert_eq!(sol_r4.nullspace_vec[c], mod_r_mul(r, scale_r4, z_true[c]));
            assert_eq!(sol_r5.nullspace_vec[c], mod_r_mul(r, scale_r5, z_true[c]));
        }
        assert!(
            ops_r5.fpm() < ops_r4.fpm(),
            "R5 SignSplit BW8 FPM ({}) must beat R4 BW8 FPM ({})!",
            ops_r5.fpm(),
            ops_r4.fpm()
        );
    }

    #[test]
    fn test_05_u256_add_u128_and_delayed_reduction_parity() {
        let r = 1_000_000_000_000_000_000_000_000_000_057u128;
        let two128 = precompute_two128_mod_r(r);
        let mut rng = SplitMix64::new(0x6666_7777);

        for _ in 0..64 {
            let mut acc = U256Acc::default();
            let mut exact = 0u128;
            for i in 0..24usize {
                let a = (((rng.next_u64() as u128) << 40) ^ rng.next_u64() as u128) % r;
                if i % 2 == 0 {
                    acc.add_u128(a);
                    exact = mod_r_add(r, exact, a);
                } else {
                    let b = (((rng.next_u64() as u128) << 40) ^ rng.next_u64() as u128) % r;
                    acc.add_mul_u128(a, b);
                    exact = mod_r_add(r, exact, mod_r_mul(r, a, b));
                }
            }
            let got = acc.reduce_mod_r(r, two128);
            assert_eq!(got, exact, "U256Acc add_u128 + delayed reduction mismatch!");
        }
    }

    #[test]
    fn test_06_r4_l1b_scaled_ntt_and_remtree_parity() {
        let mut rng = SplitMix64::new(0x4444_5555);
        for &p in &[257u64, 4099u64, 1_000_000_007u64] {
            let deg = 64;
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

            let mut m: Vec<u64> = (0..48).map(|_| rng.next_u64() % p).collect();
            m.push(1);
            let mut a_big: Vec<u64> = (0..120).map(|_| rng.next_u64() % p).collect();
            a_big.push(1);
            let a_bp = BigPoly::from_vec(a_big, p);
            let m_bp = BigPoly::from_vec(m, p);
            let mut ops_sb = OpCounter::default();
            let (q_sb, r_sb) = div_rem_monic_schoolbook(&a_bp, &m_bp, p, &mut ops_sb);
            let mut ops_ntt = OpCounter::default();
            let (q_ntt, r_ntt) = div_rem_ntt_scaled(&a_bp, &m_bp, p, 32, 32, &mut ops_ntt);
            assert_eq!(q_ntt.c, q_sb.c);
            assert_eq!(r_ntt.c, r_sb.c);
        }

        let p = 131u64;
        let (curve, r, g_div) = sample_curve_and_generator(p, 7);
        let polys = sample_mixed_jac_divisors(&curve, &g_div, r, 160, 0x3333);
        let chain = FrobeniusChain::new(p);
        let mut ops_l1a = OpCounter::default();
        let (flags_l1a, pel_rej) = batch_filter_complete_split_r4_l1a(&polys, &chain, &mut ops_l1a);
        let mut ops_ref = OpCounter::default();
        let flags_ref: Vec<bool> = polys
            .iter()
            .map(|u| classify_single_gcd_ref(u, p, &mut ops_ref) == SplitClass::AllLinear)
            .collect();
        assert_eq!(flags_l1a, flags_ref);
        assert!(pel_rej > 40);
        assert!(ops_l1a.fpm() < ops_ref.fpm());

        let tab = FieldTables::new(p);
        let fb_xs: Vec<u64> = (0..64).map(|i| (i * 2 + 1) % p).collect();
        let mut ref_hits = None;
        for &be in &[
            RemTreeBackend::Schoolbook,
            RemTreeBackend::Karatsuba,
            RemTreeBackend::FrozenR3Ntt,
            RemTreeBackend::R4ScaledNtt,
        ] {
            let mut ops = OpCounter::default();
            let mut rng_c = SplitMix64::new(0x1111_2222);
            let fbp = FactorBaseProduct::build(p, &fb_xs, be, &mut ops);
            let hits = batch_classify_remtree(
                &fbp,
                &polys[..32],
                &tab,
                &mut rng_c,
                be,
                true,
                false,
                &mut ops,
            );
            if let Some(ref exp) = ref_hits {
                assert_eq!(&hits, exp);
            } else {
                ref_hits = Some(hits);
            }
        }
    }

    #[test]
    fn test_07_bigray_even3_0fmul_step_and_exact_jac_identity() {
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
        assert_eq!(ops.fmul - before.fmul, 0);
        assert_eq!(ops.finv - before.finv, 0);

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
        assert!(rows.len() >= 25);
        assert!(stats.a0_deg6_rels > 0 || stats.anz_deg7_rels > 0);
        for row in rows.iter().take(16) {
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
                "BiGray relation failed Jac identity (r={r})"
            );
        }
    }

    #[test]
    fn test_08_markowitz_sge_mod_r_and_backsub_exact() {
        let r = 1_000_000_007u128;
        let ncols = 40usize;
        let mut rng = SplitMix64::new(0x8888_9999);
        let z_true: Vec<u128> = (0..ncols)
            .map(|_| 1 + (rng.next_u64() as u128 % (r - 1)))
            .collect();

        let mut rows = Vec::new();
        for i in 0..70usize {
            let c0 = i % (ncols - 1);
            let c1 = (i + 1) % (ncols - 1);
            let c2 = (i * 3 + 5) % (ncols - 1);
            let mut entries = vec![(c0 as u32, 1u128), (c1 as u32, 1u128), (c2 as u32, r - 1)];
            let mut acc = mod_r_add(r, z_true[c0], z_true[c1]);
            acc = mod_r_sub(r, acc, z_true[c2]);
            let last_c = ncols - 1;
            let c_last = mod_r_mul(
                r,
                mod_r_sub(r, 0, acc),
                mod_r_inv(r, z_true[last_c]).unwrap(),
            );
            if c_last != 0 {
                entries.push((last_c as u32, c_last));
            }
            rows.push(RelRow::from_mod_entries(entries, r));
        }

        let mut ops = OpCounter::default();
        let sge = sge_compress_mod_r(&rows, ncols, &[0, ncols - 1], 4, 8, 20, 12, r, &mut ops);
        assert!(sge.core_cols < sge.orig_cols);
        let z_core: Vec<u128> = sge
            .col_map_new_to_old
            .iter()
            .map(|&oc| z_true[oc as usize])
            .collect();
        let z_rec = backsubstitute_sge_mod_r(&sge, &z_core, r, &mut ops);
        for c in 0..ncols {
            assert_eq!(z_rec[c], z_true[c], "backsub mismatch at col={c}");
        }
    }

    #[test]
    fn test_09_unimodular_sge_int_preserves_kernel_and_backsub() {
        let r = 1_000_000_007u128;
        let ncols = 36usize;
        let mut rng = SplitMix64::new(0x9999_AAAA);
        let z_true: Vec<u128> = (0..ncols)
            .map(|_| 1 + (rng.next_u64() as u128 % (r - 1)))
            .collect();
        let mut rows = Vec::new();
        for i in 0..56usize {
            let c0 = i % (ncols - 1);
            let c1 = (i + 1) % (ncols - 1);
            let c2 = (i * 5 + 3) % (ncols - 1);
            let mut pairs = vec![(c0 as u32, 1i64), (c1 as u32, -1i64)];
            if c2 != c0 && c2 != c1 {
                pairs.push((c2 as u32, 1i64));
            }
            rows.push(IntRelRow::from_signed(&pairs));
        }
        let uni = sge_compress_unimodular_int(&rows, ncols, 4, 18, 12);
        assert!(uni.n_core_cols < uni.orig_cols);
        for (piv_col, sgn, row) in &uni.elim_log_int {
            assert!(*sgn == 1 || *sgn == -1, "unimodular pivot must be +-1");
            assert!(row.iter().any(|&(c, _)| c == *piv_col));
        }
        let z_core: Vec<u128> = uni
            .col_map_new_to_old
            .iter()
            .map(|&oc| z_true[oc as usize])
            .collect();
        let mut ops = OpCounter::default();
        let rec = backsubstitute_unimodular_mod_r(&uni, &z_core, r, &mut ops);
        for (_, _, row) in &uni.elim_log_int {
            let mut acc = 0u128;
            for &(c, v) in row {
                acc = mod_r_add(r, acc, mod_r_mul(r, i64_to_mod_r(v, r), rec[c as usize]));
            }
            assert_eq!(acc, 0, "unimodular backsub must satisfy eliminated row!");
        }
    }

    #[test]
    fn test_10_zero_walk_target_descent_exact_jac_identity() {
        let p = 131u64;
        let (curve, r, g_div) = sample_curve_and_generator(p, 3);
        let tab = FieldTables::new(p);
        let chain = FrobeniusChain::new(p);
        let mut ops = OpCounter::default();
        let (fb, _) = build_degree1_fb(&curve, &tab, &mut ops);
        let em = EvenModel5::from_odd_curve(&curve, &mut ops).expect("even model");
        let n_fb = (fb.len() * 3) / 4;
        let active_places: Vec<(u32, u64, u64)> = fb[..n_fb]
            .iter()
            .enumerate()
            .map(|(i, &(x, y))| (i as u32, x, y))
            .collect();
        let mut active_map: BTreeMap<u64, (u32, u64)> = BTreeMap::new();
        for &(col, x, y) in &active_places {
            active_map.insert(x, (col, y));
        }

        let target = curve.scalar_mul(12345 % r, &g_div, &mut ops);
        let mut rng = SplitMix64::new(0x1010_2020);
        let mut group_ops = 0u64;
        let desc = descend_target_zero_walk(
            &curve,
            &em,
            &target,
            &active_places,
            &active_map,
            &tab,
            &chain,
            &mut rng,
            true,
            &mut ops,
            &mut group_ops,
        )
        .expect("zero-walk target descent must succeed");

        let mut rhs = Div5::ZERO;
        for &(col, coeff) in &desc.fb_pairs {
            let (x, y) = fb[col as usize];
            let pt = Div5::from_polys(&Poly::x_minus(x, p), &Poly::constant(y, p));
            let term = if coeff >= 0 {
                curve.scalar_mul(coeff as u128, &pt, &mut ops)
            } else {
                let neg_pt = curve.neg(&pt, &mut ops);
                curve.scalar_mul((-coeff) as u128, &neg_pt, &mut ops)
            };
            rhs = curve.add(&rhs, &term, &mut ops);
        }
        let diff = curve.add(&target, &curve.neg(&rhs, &mut ops), &mut ops);
        assert!(
            diff.is_identity() || curve.add(&target, &rhs, &mut ops).is_identity(),
            "Zero-walk descent must satisfy T == +-sum c_i P_i!"
        );
    }

    #[test]
    fn test_11_r5_l2_four_node_twohit_deg2_pellet_and_threehit_vieta_p257() {
        let p = 257u64;
        let model = build_certified_phi5_model_with_min_nodes(p, 5, 0x257_0011)
            .expect("certified 5-nodal Phi_5 at p=257");
        let tab = FieldTables::new(p);
        let mut rng = SplitMix64::new(0x1111_0257);
        let mut ops = OpCounter::default();
        let (smooth, nodes) = model.enumerate_smooth_and_nodes_fast(&tab, &mut rng, &mut ops);
        assert!(nodes.len() >= 5);
        assert!(smooth.len() >= 180);

        let smooth_set: BTreeSet<[u64; 3]> = smooth.iter().copied().collect();
        let quad = [nodes[0], nodes[1], nodes[2], nodes[3]];
        let res_q = FourNodeReducedResultant::build(p, quad, &smooth, &mut ops)
            .expect("FourNodeReducedResultant");

        let mut us = Vec::new();
        let mut vs = Vec::new();
        let mut ws = Vec::new();
        let mut idxs = Vec::new();
        for (idx, &pt) in smooth.iter().enumerate() {
            let u = fp_add(
                p,
                fp_add(
                    p,
                    fp_mul(p, res_q.t_mat[0][0], pt[0], &mut ops),
                    fp_mul(p, res_q.t_mat[0][1], pt[1], &mut ops),
                    &mut ops,
                ),
                fp_mul(p, res_q.t_mat[0][2], pt[2], &mut ops),
                &mut ops,
            );
            let v = fp_add(
                p,
                fp_add(
                    p,
                    fp_mul(p, res_q.t_mat[1][0], pt[0], &mut ops),
                    fp_mul(p, res_q.t_mat[1][1], pt[1], &mut ops),
                    &mut ops,
                ),
                fp_mul(p, res_q.t_mat[1][2], pt[2], &mut ops),
                &mut ops,
            );
            let w = fp_add(
                p,
                fp_add(
                    p,
                    fp_mul(p, res_q.t_mat[2][0], pt[0], &mut ops),
                    fp_mul(p, res_q.t_mat[2][1], pt[1], &mut ops),
                    &mut ops,
                ),
                fp_mul(p, res_q.t_mat[2][2], pt[2], &mut ops),
                &mut ops,
            );
            if u != 0 && v != 0 && w != 0 {
                us.push(u);
                vs.push(v);
                ws.push(w);
                idxs.push(idx);
            }
        }
        let inv_us = fp_batch_inv(p, &us, &mut ops);
        let inv_vs = fp_batch_inv(p, &vs, &mut ops);
        let mut ss = Vec::new();
        let mut uus = Vec::new();
        let mut idxs2 = Vec::new();
        for k in 0..idxs.len() {
            let xp = fp_mul(p, ws[k], inv_us[k], &mut ops);
            let yp = fp_mul(p, ws[k], inv_vs[k], &mut ops);
            let s = fp_sub(p, xp, res_q.xd, &mut ops);
            let u = fp_sub(p, yp, res_q.yd, &mut ops);
            if s != 0 {
                ss.push(s);
                uus.push(u);
                idxs2.push(idxs[k]);
            }
        }
        let inv_ss = fp_batch_inv(p, &ss, &mut ops);
        let mut buckets: BTreeMap<u64, Vec<(usize, u64)>> = BTreeMap::new();
        for k in 0..idxs2.len() {
            let t_crem = fp_mul(p, uus[k], inv_ss[k], &mut ops);
            buckets.entry(t_crem).or_default().push((idxs2[k], ss[k]));
        }

        let mut verified_3hit = 0usize;
        let mut verified_2hit = 0usize;
        for (&t_crem, hits) in &buckets {
            if hits.len() == 4 {
                let s4 = res_q
                    .three_hit_vieta_root(hits[0].1, hits[1].1, hits[2].1, t_crem, &mut ops)
                    .expect("3-hit Vieta root");
                assert_eq!(s4, hits[3].1, "3-hit Vieta root mismatch!");
                let pt4 = res_q
                    .inverse_cremona_point(s4, t_crem, &mut ops)
                    .expect("inv cremona pt4");
                assert!(smooth_set.contains(&pt4), "pt4 must lie on smooth D'_5!");
                assert_eq!(pt4, smooth[hits[3].0]);
                verified_3hit += 1;

                let (checked, roots_opt) =
                    res_q.two_hit_deg2_pellet_roots(hits[0].1, hits[1].1, t_crem, &tab, &mut ops);
                assert!(checked);
                let [r1, r2] = roots_opt.expect("2-hit Pellet deg-2 must recover both roots!");
                assert!(
                    (r1 == hits[2].1 && r2 == hits[3].1) || (r1 == hits[3].1 && r2 == hits[2].1),
                    "2-hit deg-2 roots mismatch!"
                );
                for sr in [r1, r2] {
                    let pt = res_q
                        .inverse_cremona_point(sr, t_crem, &mut ops)
                        .expect("inv cremona");
                    assert!(
                        smooth_set.contains(&pt),
                        "recovered point must lie on D'_5!"
                    );
                }
                verified_2hit += 1;
                if verified_2hit >= 4 {
                    break;
                }
            }
        }
        assert!(verified_3hit >= 2);
        assert!(verified_2hit >= 2);
    }

    #[test]
    fn test_12_r5_l2_phi5_twohit_deg2_signsplit_e2e_p257() {
        let p = 257u64;
        let min_r = (p as u128).pow(3);
        let mut chosen = None;
        for attempt in 0..40u64 {
            let seed = 0x2570_1200u64.wrapping_add(attempt.wrapping_mul(0xBF58_476D_1CE4_E5B9));
            let Ok(model) = build_certified_phi5_model_with_min_nodes(p, 5, seed) else {
                continue;
            };
            let Ok(kres) = crate::kedlaya::kedlaya_jacobian_order_g5(&model.odd_curve) else {
                continue;
            };
            if kres.largest_prime_r < min_r {
                continue;
            }
            if assert_ordinary_nonspecial_curve(
                &model.odd_curve,
                Some(kres.jacobian_order),
                Some(kres.largest_prime_r),
            )
            .is_err()
            {
                continue;
            }
            chosen = Some((model, kres.jacobian_order, kres.largest_prime_r));
            break;
        }
        let (model, jac_order, r) = chosen.expect("certified Phi_5 curve at p=257");
        let cofactor = jac_order / r;
        let tab = FieldTables::new(p);
        let mut ops = OpCounter::default();
        let (fb, _) = build_degree1_fb(&model.odd_curve, &tab, &mut ops);
        let mut rng = SplitMix64::new(0x1212_3434);
        let g_div = loop {
            let mut sum = Div5::ZERO;
            for _ in 0..7 {
                let (x, y) = fb[rng.gen_range_usize(fb.len())];
                sum = model.odd_curve.add(
                    &sum,
                    &Div5::from_polys(&Poly::x_minus(x, p), &Poly::constant(y, p)),
                    &mut ops,
                );
            }
            let cand = model.odd_curve.scalar_mul(cofactor, &sum, &mut ops);
            if !cand.is_identity() && model.odd_curve.scalar_mul(r, &cand, &mut ops).is_identity() {
                break cand;
            }
        };
        let secret = 1_357_924_681u128 % (r - 2) + 2;
        let target = model.odd_curve.scalar_mul(secret, &g_div, &mut ops);

        let (r4_out, _) = solve_phi5_r4(
            &model,
            &g_div,
            &target,
            r,
            Phi5SolverMode::R4L2AdjointSgeB8,
            0xA5,
        );
        let (r5_out, r5_st) = solve_phi5_r4(
            &model,
            &g_div,
            &target,
            r,
            Phi5SolverMode::R5L2TwoHitDeg2SignSplitB8,
            0xA5,
        );
        assert!(r4_out.verified && r4_out.recovered == Some(secret));
        assert!(r5_out.verified && r5_out.recovered == Some(secret));
        assert!(r5_st.four_node_conic_2hit_deg2_rels > 0);
        assert!(r5_st.deg2_pellet_checked > 0);
        assert!(r5_st.fmuls_saved_signsplit > 0);
        assert!(
            r5_out.total_ops.fpm() < r4_out.total_ops.fpm(),
            "R5-L2 Phi_5 ({}) must beat R4 Phi_5 ({})!",
            r5_out.total_ops.fpm(),
            r4_out.total_ops.fpm(),
        );
    }

    #[test]
    fn test_13_e2e_r5_signsplit_vs_frozen_r4_p73_p131() {
        for &p in &[73u64, 131u64] {
            let (curve, r, g_div) = sample_curve_and_generator(p, 11);
            let mut ops = OpCounter::default();
            let secret = (777_777u128 % (r - 2)) + 2;
            let target = curve.scalar_mul(secret, &g_div, &mut ops);

            let r4 = solve_hecdlp_g5_r4(
                SolverArm::R4L3BiGraySgeBw8Ic,
                &curve,
                &g_div,
                &target,
                r,
                0x31,
            );
            let r5 = solve_hecdlp_g5_r4(
                SolverArm::R5L3BiGraySignSplitBw8Ic,
                &curve,
                &g_div,
                &target,
                r,
                0x31,
            );
            assert!(r4.verified && r4.recovered == Some(secret));
            assert!(r5.verified && r5.recovered == Some(secret));
            assert!(r5.fb_over_sqrt_r < 0.50);
            assert!(r5.fmuls_saved_signsplit > 0);
            assert!(
                r5.la_ops.fpm() < r4.la_ops.fpm(),
                "p={p}: R5 SignSplit LA FPM ({}) must beat Frozen-R4 LA FPM ({})!",
                r5.la_ops.fpm(),
                r4.la_ops.fpm()
            );
        }
    }

    #[test]
    fn test_14_la_four_way_head_to_head_p257() {
        let (curve, r, g_div) = sample_curve_and_generator(257, 19);
        let mut ops = OpCounter::default();
        let secret = (9_876_543u128 % (r - 2)) + 2;
        let target = curve.scalar_mul(secret, &g_div, &mut ops);
        let res = compare_la_3way_on_same_matrix(&curve, &g_div, &target, r, 0x41)
            .expect("4-way LA comparison must succeed");
        assert!(res.scalar_verified);
        assert!(res.bw4_verified);
        assert!(res.sge_bw8_verified);
        assert!(res.r5_signsplit_verified);
        assert!(res.r5_signsplit_fmuls_saved > 0);
        assert!(
            res.r5_signsplit_la_fpm < res.sge_bw8_la_fpm,
            "R5 SignSplit LA FPM ({}) must beat Frozen-R4 BW8 LA FPM ({})!",
            res.r5_signsplit_la_fpm,
            res.sge_bw8_la_fpm,
        );
    }

    #[test]
    fn test_15_order_free_unimodular_sge_multi_target_k32_p73() {
        let (curve, r, g_div) = sample_curve_and_generator(73, 29);
        let mut ops = OpCounter::default();
        let mut rng = SplitMix64::new(0x1515_3232);
        let mut secrets = Vec::with_capacity(32);
        let mut targets = Vec::with_capacity(32);
        for _ in 0..32 {
            let s = 2 + (rng.next_u64() as u128 % (r - 3));
            secrets.push(s);
            targets.push(curve.scalar_mul(s, &g_div, &mut ops));
        }
        let out = solve_order_free_multi_target_r4(&curve, &g_div, &targets, 0x51);
        assert_eq!(out.recovered_order_r, Some(r));
        assert_eq!(out.verified_targets, 32);
        for (i, &s) in secrets.iter().enumerate() {
            assert_eq!(out.recovered_dlogs[i], Some(s));
        }
    }

    #[test]
    fn test_16_negative_controls_and_deterministic_replay() {
        let (curve, r, g_div) = sample_curve_and_generator(73, 37);
        let mut ops = OpCounter::default();
        let secret = (54_321u128 % (r - 2)) + 2;
        let target = curve.scalar_mul(secret, &g_div, &mut ops);

        let bad_order = solve_hecdlp_g5_r4(
            SolverArm::R5L3BiGraySignSplitBw8Ic,
            &curve,
            &g_div,
            &target,
            r.saturating_mul(2),
            0x61,
        );
        assert!(!bad_order.verified);

        let bad_gen = solve_hecdlp_g5_r4(
            SolverArm::R5L3BiGraySignSplitBw8Ic,
            &curve,
            &Div5::ZERO,
            &target,
            r,
            0x61,
        );
        assert!(!bad_gen.verified);

        let a = solve_hecdlp_g5_r4(
            SolverArm::R5L3BiGraySignSplitBw8Ic,
            &curve,
            &g_div,
            &target,
            r,
            0x61,
        );
        let b = solve_hecdlp_g5_r4(
            SolverArm::R5L3BiGraySignSplitBw8Ic,
            &curve,
            &g_div,
            &target,
            r,
            0x61,
        );
        assert!(a.verified && a.recovered == Some(secret));
        assert_eq!(a.recovered, b.recovered);
        assert_eq!(a.total_ops, b.total_ops);
        assert_eq!(a.la_ops, b.la_ops);
        assert_eq!(a.fmuls_saved_signsplit, b.fmuls_saved_signsplit);
    }
}
