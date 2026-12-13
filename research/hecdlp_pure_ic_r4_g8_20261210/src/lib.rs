//! Round-4 Pure Index-Calculus Genus-8 (`g = 8`) Frontier Crate.
//!
//! Strictly pure index calculus (zero generic collision walks or subgroup attacks)
//! on strictly general ordinary non-special genus-8 curves (`j != 0, 1728`, `Aut = {+-1}`,
//! Cartier-Manin rank `8`, non-anomalous, embedding degree `> 12`, `|B| < 0.5 * sqrt(r)`).

pub mod bernstein_tree;
pub mod bi_gray_sge;
pub mod bigint;
pub mod block_wiedemann;
pub mod block_wiedemann_r4;
pub mod curve;
pub mod even_gray_sieve;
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
pub mod solvers;
pub mod splitting;

#[cfg(test)]
mod tests {
    use crate::bernstein_tree::{bernstein_batch_split_odd, FactorBaseProductTree};
    use crate::bi_gray_sge::{backsubstitute_sge_logs, unimodular_markowitz_sge, BiGrayEvenSieve};
    use crate::bigint::{Prng, U256};
    use crate::block_wiedemann_r4::{solve_bw_delayed_const, verify_right_nullvector_int};
    use crate::curve::{
        validate_non_special_elliptic_j, validate_subgroup, Curve8, Div8, DEG_F, GENUS,
    };
    use crate::field::{DPoly, Fp, Poly};
    use crate::linalg::{normalize_int_row, IntRow};
    use crate::ntt_tree::{ntt_batch_split_odd, schoolbook_batch_split_odd, NttFactorBaseProduct};
    use crate::order::sample_ordinary_general_with_r;
    use crate::pade_even::EvenModel8;
    use crate::pellet_ntt::{
        pellet_disc_legendre, pellet_frob_batch_split_odd, pellet_is_fully_split_monic,
        scaled_ntt_batch_split_odd, PelletPrefilterStats, ScaledNttEngine, ScaledNttProductTree,
    };
    use crate::phi8_adjoint_r4::{run_phi8_r4_multi_pencil_census, solve_phi8_r4_dlp};
    use crate::phi8_octic::{certify_octic_prime_subgroup, KhuriMakdisiOctic, PlaneOctic8};
    use crate::solvers::{
        solve_r4_jacobian_logarithm, solve_r4_order_free_multi_target, R4SolverMethod,
    };
    use crate::splitting::{FactorBase1, SplitDecomposition};

    fn eval_decomp_on_jac(curve: &Curve8, fb: &FactorBase1, dec: &SplitDecomposition) -> Div8 {
        let mut acc = Div8::IDENTITY;
        for &(idx, mult) in &dec.deg1_terms {
            if mult == 0 {
                continue;
            }
            let pl = &fb.places[idx];
            let y = if mult > 0 {
                pl.y_canon
            } else {
                curve.k.neg(pl.y_canon)
            };
            let u = Poly::from_slice(&[curve.k.neg(pl.x), 1]);
            let v = Poly::from_slice(&[y]);
            let pt = curve.pack(&u, &v);
            let m_pt = curve.mul_u256_rtl(pt, U256::from_u64(mult.unsigned_abs() as u64));
            acc = curve.add(acc, m_pt);
        }
        for &(qp, mult) in &dec.quad_terms {
            if mult == 0 {
                continue;
            }
            let u = Poly::from_slice(&[qp.q0, qp.q1, 1]);
            let v = if mult > 0 {
                Poly::from_slice(&[qp.v0_canon, qp.v1_canon])
            } else {
                Poly::from_slice(&[curve.k.neg(qp.v0_canon), curve.k.neg(qp.v1_canon)])
            };
            let qd = curve.pack(&u, &v);
            let m_qd = curve.mul_u256_rtl(qd, U256::from_u64(mult.unsigned_abs() as u64));
            acc = curve.add(acc, m_qd);
        }
        acc
    }

    #[test]
    fn test_01_curve_exclusion_and_non_special_guards() {
        assert!(validate_non_special_elliptic_j(103, 0, 7).is_err());
        assert!(validate_non_special_elliptic_j(103, 5, 0).is_err());
        assert!(validate_non_special_elliptic_j(103, 0, 0).is_err());
        assert!(validate_non_special_elliptic_j(103, 2, 5).is_ok());

        let mut c_a = [0u64; DEG_F + 1];
        c_a[0] = 5;
        c_a[17] = 1;
        assert!(Curve8::new_general_ordinary(103, &c_a).is_err());

        let mut c_ax = [0u64; DEG_F + 1];
        c_ax[1] = 3;
        c_ax[17] = 1;
        assert!(Curve8::new_general_ordinary(103, &c_ax).is_err());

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
    fn test_02_r4_l1_pellet_discriminant_legendre_exact() {
        let k = Fp::new(151);
        let mut rng = Prng::new(0x9E11_E702);

        for d in 2..=8usize {
            let mut roots = Vec::with_capacity(d);
            while roots.len() < d {
                let r = rng.next_u64() % k.p;
                if !roots.contains(&r) {
                    roots.push(r);
                }
            }
            let mut u = Poly::ONE;
            for &r in &roots {
                u = k.poly_mul(&u, &Poly::from_slice(&[k.neg(r), 1]));
            }
            let ops_before = k.ops();
            let chi = pellet_disc_legendre(&k, &u);
            let ops_after = k.ops().delta_since(ops_before);
            assert_eq!(ops_after.finv, 0, "Pellet discriminant must use 0 finv!");
            assert_eq!(chi, 1, "split squarefree deg {d} must have (disc/p) == +1");
        }

        let mut quad = Poly::from_slice(&[3, 1, 1]);
        for c0 in 1..k.p {
            let cand = Poly::from_slice(&[c0, 1, 1]);
            if pellet_disc_legendre(&k, &cand) == -1 {
                quad = cand;
                break;
            }
        }
        assert_eq!(pellet_disc_legendre(&k, &quad), -1);
        for d in 3..=8usize {
            let mut u = quad;
            let mut roots = Vec::new();
            while roots.len() < d - 2 {
                let r = rng.next_u64() % k.p;
                if !roots.contains(&r) {
                    roots.push(r);
                }
            }
            for &r in &roots {
                u = k.poly_mul(&u, &Poly::from_slice(&[k.neg(r), 1]));
            }
            assert_eq!(
                pellet_disc_legendre(&k, &u),
                -1,
                "deg {d} (1^{{d-2}}, 2) must have (disc/p) == -1"
            );
        }

        let mut st = PelletPrefilterStats::default();
        for _ in 0..200 {
            let mut coeffs = [0u64; 7];
            for c in coeffs.iter_mut().take(6) {
                *c = rng.next_u64() % k.p;
            }
            coeffs[6] = 1;
            let u = Poly::from_slice(&coeffs);
            let (is_split, _) = pellet_is_fully_split_monic(&k, &u, &mut st);
            if is_split {
                let x_p = k.poly_pow_mod(Poly::X, k.p, &u);
                let g = k.poly_gcd(&k.poly_sub(&x_p, &Poly::X), &u);
                assert!(g.deg() >= 1);
            }
        }
        assert!(
            st.rejected_by_pellet >= 75 && st.rejected_by_pellet <= 125,
            "Pellet must reject ~50% of random deg-6 polys, got {}/200",
            st.rejected_by_pellet
        );
    }

    #[test]
    fn test_03_r4_l1_scaled_2prime_and_3prime_cyclic_ntt_exact() {
        let k = Fp::new(2053);
        let mut rng = Prng::new(0x3977_0003);

        let eng2 = ScaledNttEngine::new(11, false, &k);
        let eng3 = ScaledNttEngine::new(11, true, &k);

        let a = DPoly::from_vec((0..240).map(|_| rng.next_u64() % k.p).collect());
        let mut b_vec: Vec<u64> = (0..115).map(|_| rng.next_u64() % k.p).collect();
        b_vec.push(1);
        let b = DPoly::from_vec(b_vec);

        let prod_ref = k.dpoly_mul(&a, &b);
        let prod_2 = eng2.poly_mul(&k, &a, &b);
        let prod_3 = eng3.poly_mul(&k, &a, &b);
        assert_eq!(prod_2, prod_ref, "2-prime NTT mul mismatch");
        assert_eq!(prod_3, prod_ref, "3-prime NTT mul mismatch");

        let rem_ref = k.dpoly_rem_monic(&a, &b);
        let rem_2 = eng2.poly_rem_cyclic_monic(&k, &a, &b);
        let rem_3 = eng3.poly_rem_cyclic_monic(&k, &a, &b);
        assert_eq!(rem_2, rem_ref, "2-prime cyclic Newton rem mismatch");
        assert_eq!(rem_3, rem_ref, "3-prime cyclic Newton rem mismatch");
    }

    #[test]
    fn test_04_r4_l1_scaled_ntt_100pct_parity_vs_frob_pellet_karatsuba() {
        let p = 151u64;
        let curve = Curve8::sample_general_ordinary(p, 0x1510_0004);
        let fb = FactorBase1::build(&curve);
        let m = 64usize;

        let mut rng = Prng::new(0x1510_BEEF);
        let mut divs = Vec::with_capacity(m);
        for _ in 0..m {
            let d = curve.random_divisor_counted(&mut rng);
            let (u, v) = curve.unpack(&d);
            divs.push((u, v));
        }

        let kar_tree = FactorBaseProductTree::build_odd_full(&curve, &fb);
        let r3_ntt_tree = NttFactorBaseProduct::build_odd_full(&curve, &fb);
        let r4_ntt_tree = ScaledNttProductTree::build_odd_full(&curve, &fb, m);

        let res_sb =
            schoolbook_batch_split_odd(&curve, &fb, &kar_tree.p_fb, &divs, true, &mut Prng::new(1));
        let res_kar =
            bernstein_batch_split_odd(&curve, &fb, &kar_tree, &divs, true, &mut Prng::new(1));
        let res_r3_ntt =
            ntt_batch_split_odd(&curve, &fb, &r3_ntt_tree, &divs, true, &mut Prng::new(1));
        let (res_r4_ntt, _) =
            scaled_ntt_batch_split_odd(&curve, &fb, &r4_ntt_tree, &divs, true, &mut Prng::new(1));
        let mut pstats = PelletPrefilterStats::default();
        let (res_pellet, _) = pellet_frob_batch_split_odd(
            &curve,
            &fb,
            fb.len(),
            &divs,
            &mut Prng::new(1),
            &mut pstats,
        );

        for i in 0..m {
            assert_eq!(res_r4_ntt[i].0, res_sb[i].0, "R4-NTT vs SB mismatch at {i}");
            assert_eq!(
                res_r4_ntt[i].0, res_kar[i].0,
                "R4-NTT vs Kar mismatch at {i}"
            );
            assert_eq!(
                res_r4_ntt[i].0, res_r3_ntt[i].0,
                "R4-NTT vs R3-NTT mismatch at {i}"
            );
            assert_eq!(
                res_pellet[i].0, res_sb[i].0,
                "R4-PelletFrob vs SB mismatch at {i}"
            );
        }
    }

    #[test]
    fn test_05_r4_l3_bi_gray_split_even_sieve_exact_on_jac() {
        let p = 43u64;
        let curve = Curve8::sample_general_ordinary(p, 0x4300_0005);
        let fb = FactorBase1::build(&curve);
        let even = EvenModel8::build(&curve, &fb).expect("even model p=43");
        let affine: Vec<usize> = (0..fb.len())
            .filter(|&i| i != even.p0_fb_idx && even.fb_even_xy[i].is_some())
            .collect();
        let mut bigray = BiGrayEvenSieve::new(p, fb.len());
        let mut rng = Prng::new(0xB16A_0005);
        let mut out = Vec::new();
        for t in 0..6usize {
            let mut idxs = [0usize; GENUS];
            for (slot, val) in idxs.iter_mut().enumerate() {
                *val = affine[(t * 3 + slot) % affine.len()];
            }
            idxs.sort_unstable();
            if idxs.windows(2).any(|w| w[0] == w[1]) {
                continue;
            }
            bigray.sweep_2d_tuple(&curve, &fb, &even, &idxs, 2, 4, 48, &mut rng, &mut out);
        }
        assert!(
            !out.is_empty(),
            "2D Bi-Gray sieve must emit relations at p=43"
        );
        assert_eq!(
            bigray.stats.step_fmul, 0,
            "2D Bi-Gray inner Gray steps must use ZERO fmul!"
        );
        for (ri, dec) in out.iter().enumerate() {
            let sum = eval_decomp_on_jac(&curve, &fb, dec);
            assert!(
                sum.is_identity(),
                "2D Bi-Gray relation {ri} did not sum to 0 on Jac(C_8)!"
            );
        }
    }

    #[test]
    fn test_06_r4_l3_unimodular_markowitz_sge_exact_backsub_and_z_lattice() {
        let (curve, ord) = sample_ordinary_general_with_r(23, 0x2300_1234, 24);
        let r = ord.prime_subgroup_r;
        let fb = FactorBase1::build(&curve);
        let even = EvenModel8::build(&curve, &fb).expect("even p=23");

        let affine: Vec<usize> = (0..fb.len())
            .filter(|&i| i != even.p0_fb_idx && even.fb_even_xy[i].is_some())
            .collect();
        let mut bigray = BiGrayEvenSieve::new(23, fb.len());
        let mut rng = Prng::new(0x56E0_0006);
        let mut decs = Vec::new();
        for _ in 0..240 {
            let mut idxs = [0usize; GENUS];
            let mut c = 0;
            while c < GENUS {
                let cand = affine[(rng.next_u64() as usize) % affine.len()];
                if !idxs[..c].contains(&cand) {
                    idxs[c] = cand;
                    c += 1;
                }
            }
            idxs.sort_unstable();
            bigray.sweep_2d_tuple(&curve, &fb, &even, &idxs, 0, 1, 600, &mut rng, &mut decs);
            if decs.len() >= 450 {
                break;
            }
        }
        let mut lp_map = std::collections::HashMap::new();
        let mut raw_rows: Vec<IntRow> = Vec::new();
        for dec in &decs {
            let mut row = Vec::new();
            for &(i, c) in &dec.deg1_terms {
                row.push((i, i64::from(c)));
            }
            for &(qp, c) in &dec.quad_terms {
                let next_id = fb.len() + lp_map.len();
                let col = *lp_map.entry(qp).or_insert(next_id);
                row.push((col, i64::from(c)));
            }
            let nr = normalize_int_row(&row);
            if !nr.is_empty() {
                raw_rows.push(nr);
            }
        }
        let total_cols = fb.len() + lp_map.len();
        let sge =
            unimodular_markowitz_sge(&raw_rows, fb.len(), total_cols, 4, 4, 12, Some(r), &curve.k);
        assert!(
            sge.sge_stats.unimodular_pivots > 0,
            "Unimodular Markowitz SGE must eliminate pivots"
        );
        for &(_, piv_sgn, _) in &sge.unimodular_pivots {
            assert_eq!(
                piv_sgn.abs(),
                1,
                "Every SGE pivot must be unimodular +/- 1!"
            );
        }
        let n_core = sge.contracted.active_cols.len();
        let bw = solve_bw_delayed_const::<4>(&sge.contracted.rows_int, n_core, r, 0x56E1, &curve.k)
            .expect("BW4 on SGE core");
        let full_logs = backsubstitute_sge_logs(&sge, &bw.nullvec, r, &curve.k);

        let mut checked = 0usize;
        for row in &raw_rows {
            if row.iter().all(|&(c, _)| full_logs.contains_key(&c)) {
                let mut acc = U256::ZERO;
                for &(c, v) in row {
                    acc = acc.add_mod(U256::from_i64_mod(v, r).mul_mod(full_logs[&c], r), r);
                }
                assert!(acc.is_zero(), "Back-substituted SGE log failed row check!");
                checked += 1;
            }
        }
        assert!(checked >= fb.len(), "Must verify >= |FB| original rows");
    }

    #[test]
    fn test_07_r4_l4_delayed_bw8_and_bw4_past_64bits() {
        let k = Fp::new(101);
        let n = 64usize;
        let m = 76usize;
        // 45-bit prime (u128 path) + 65-bit prime 2^64 + 13 (U320 path!)
        let test_primes = [U256::from_u64(19_329_573_726_677), U256([13, 1, 0, 0])];

        for &r in &test_primes {
            let mut rows_int: Vec<IntRow> = Vec::with_capacity(m);
            for ri in 0..m {
                let row = vec![
                    (ri % n, 1),
                    ((ri * 7 + 3) % n, -1),
                    ((ri * 13 + 5) % n, 2),
                    ((ri * 29 + 11) % n, -2),
                    ((ri * 37 + 17) % n, 1),
                    ((ri * 43 + 19) % n, -1),
                ];
                let nr = normalize_int_row(&row);
                if !nr.is_empty() {
                    rows_int.push(nr);
                }
            }

            let bw4 =
                solve_bw_delayed_const::<4>(&rows_int, n, r, 0x4444, &k).expect("Delayed BW4");
            let bw8 =
                solve_bw_delayed_const::<8>(&rows_int, n, r, 0x8888, &k).expect("Delayed BW8");
            assert!(verify_right_nullvector_int(&rows_int, &bw4.nullvec, r));
            assert!(verify_right_nullvector_int(&rows_int, &bw8.nullvec, r));
            assert!(
                bw8.sequential_spmv_passes < bw4.sequential_spmv_passes,
                "BW8 passes ({}) must beat BW4 passes ({}) at N={n}",
                bw8.sequential_spmv_passes,
                bw4.sequential_spmv_passes
            );
        }
    }

    #[test]
    fn test_08_r4_l2_phi8_adjoint_deg5_conic5_and_rational_nodal_cubic_param() {
        let (octic, cert) =
            PlaneOctic8::sample_certified(73, 0x5018_0049, 60).expect("certified Phi_8 at p=73");
        assert_eq!(cert.geometric_genus, 8);
        assert_eq!(cert.certified_ordinary_nodes, 13);
        assert_eq!(cert.extra_singularities_over_fbar, 0);

        let census = run_phi8_r4_multi_pencil_census(&octic, 200, 12);
        assert_eq!(census.conics_scanned, 200);
        assert_eq!(census.nodal_cubics_scanned, 12);
        assert!(
            census.nodal_cubics_param_verified >= 10,
            "Rational nodal cubic explicit univariate s-param must verify C_3(x(s), y(s)) == 0, got {}/12",
            census.nodal_cubics_param_verified
        );
    }

    #[test]
    fn test_09_r4_l2_phi8_live_coordinate_only_dlp_known_and_order_free() {
        let (octic, cert) =
            PlaneOctic8::sample_certified(73, 0x5018_0049, 96).expect("certified Phi_8 at p=73");
        assert_eq!(cert.geometric_genus, 8);
        let km = KhuriMakdisiOctic::build(&octic).expect("KM at p=73");
        let (d1, r, _ord_raw) =
            certify_octic_prime_subgroup(&octic, &km, 0xC073_0049).expect("certify order at p=73");
        assert!(!km.is_zero(&octic.k, &d1));
        assert!(km.is_zero(&octic.k, &km.mul_u256(&octic.k, &d1, r)));

        let d_secret = U256::from_u64(1_234_567_891).div_rem(r).1;
        let d2 = km.mul_u256(&octic.k, &d1, d_secret);

        let rec_known = solve_phi8_r4_dlp(&octic, &km, &d1, &d2, Some(r), 0x5019_0001)
            .unwrap_or_else(|e| {
                panic!(
                    "Phi_8 R4 Known-Order DLP (p=73, m={}, r={}): {e}",
                    octic.smooth_pts.len(),
                    r.to_dec_string()
                )
            });
        assert!(rec_known.verified_on_jac_d8);
        assert_eq!(rec_known.d_hat, d_secret);

        let rec_free = solve_phi8_r4_dlp(&octic, &km, &d1, &d2, None, 0x5019_0002)
            .expect("Phi_8 R4 Order-Free DLP");
        assert!(rec_free.verified_on_jac_d8);
        assert_eq!(rec_free.recovered_order, r);
        assert_eq!(rec_free.d_hat, d_secret);
    }

    #[test]
    fn test_10_r4_all_hyperelliptic_arms_e2e_p23() {
        let (curve, ord) = sample_ordinary_general_with_r(23, 0x2300_1234, 24);
        let r = ord.prime_subgroup_r;
        let cof = ord.cofactor_h;
        let mut rng = Prng::new(0x2300_ABCD);
        let d1 = loop {
            let cand = curve.mul_u256_rtl(curve.random_divisor_counted(&mut rng), cof);
            if !cand.is_identity() {
                break cand;
            }
        };
        let d_secret = U256::from_u64(91_827_364).div_rem(r).1;
        let d2 = curve.mul_u256_rtl(d1, d_secret);

        let arms = [
            R4SolverMethod::FrozenR3OddGrayBw4Dcap3,
            R4SolverMethod::FrozenR3EvenGrayBw4Dcap3,
            R4SolverMethod::R4L3BiGrayBw4Dcap3,
            R4SolverMethod::R4L4OddGraySgeBw8ZeroWalk,
            R4SolverMethod::R4L4BiGraySgeBw8ZeroWalk,
        ];
        for arm in arms {
            let rec = solve_r4_jacobian_logarithm(&curve, d1, d2, r, arm, 0x2300_7777)
                .unwrap_or_else(|e| panic!("arm {} failed: {e}", arm.label()));
            assert!(rec.verified_on_jac);
            assert_eq!(rec.d_hat, d_secret, "arm {} wrong d_hat", arm.label());
        }
    }

    #[test]
    fn test_11_r4_l4_order_free_multi_target_k4_e2e() {
        let (curve, ord) = sample_ordinary_general_with_r(23, 0x2300_1234, 24);
        let r = ord.prime_subgroup_r;
        let cof = ord.cofactor_h;
        let mut rng = Prng::new(0x2300_EEEE);
        let d1 = loop {
            let cand = curve.mul_u256_rtl(curve.random_divisor_counted(&mut rng), cof);
            if !cand.is_identity() {
                break cand;
            }
        };
        let secrets = [11_111u64, 222_222, 3_333_333, 44_444_444];
        let targets: Vec<Div8> = secrets
            .iter()
            .map(|&s| curve.mul_u256_rtl(d1, U256::from_u64(s).div_rem(r).1))
            .collect();

        let rec = solve_r4_order_free_multi_target(&curve, d1, &targets, 0x4444_0011)
            .expect("Order-Free K=4");
        assert!(rec.all_verified_on_jac);
        assert_eq!(rec.recovered_order, r);
        for (i, &s) in secrets.iter().enumerate() {
            assert_eq!(rec.d_hats[i], U256::from_u64(s).div_rem(r).1);
        }
    }

    #[test]
    fn test_12_negative_controls_and_deterministic_replay() {
        let (curve, ord) = sample_ordinary_general_with_r(23, 0x2300_1234, 24);
        let r = ord.prime_subgroup_r;
        let cof = ord.cofactor_h;
        let mut rng = Prng::new(0x2300_C0DE);
        let d1 = loop {
            let cand = curve.mul_u256_rtl(curve.random_divisor_counted(&mut rng), cof);
            if !cand.is_identity() {
                break cand;
            }
        };
        let d_secret = U256::from_u64(7_654_321).div_rem(r).1;
        let d2 = curve.mul_u256_rtl(d1, d_secret);

        assert!(solve_r4_jacobian_logarithm(
            &curve,
            Div8::IDENTITY,
            d2,
            r,
            R4SolverMethod::R4L4BiGraySgeBw8ZeroWalk,
            1
        )
        .is_err());

        let mut bad = d2;
        bad.v[0] = (bad.v[0] + 1) % 23;
        assert!(solve_r4_jacobian_logarithm(
            &curve,
            d1,
            bad,
            r,
            R4SolverMethod::R4L4BiGraySgeBw8ZeroWalk,
            1
        )
        .is_err());

        let r1 = solve_r4_jacobian_logarithm(
            &curve,
            d1,
            d2,
            r,
            R4SolverMethod::R4L4BiGraySgeBw8ZeroWalk,
            0x9999,
        )
        .expect("replay 1");
        let r2 = solve_r4_jacobian_logarithm(
            &curve,
            d1,
            d2,
            r,
            R4SolverMethod::R4L4BiGraySgeBw8ZeroWalk,
            0x9999,
        )
        .expect("replay 2");
        assert_eq!(r1.d_hat, r2.d_hat);
        assert_eq!(r1.total_ops.fpm(), r2.total_ops.fpm());
    }
}
