//! Genus-9 (`g = 9`) Pure Index Calculus & Next-Gen Point Splitting Research Crate (Round 2).
//!
//! Strictly implements Pure Index Calculus (`ZERO` non-IC subroutines anywhere) on strictly
//! ordinary asymmetric non-special genus-9 curves (`Delta != 0`, `j != 0, 1728`,
//! `cartier_manin_rank == 9`, non-anomalous, high embedding degree, `|B| < 0.5 * sqrt(r)`).
//!
//! Modules:
//! - `u256`: `U256`, `BigUint` (Garner CRT + GCD), `ModR` (`Mont128` fast path), deterministic SQUFOF.
//! - `field`: `Fp`, exact `OpCounter` (`fmul`, `fsqr`, `fadd`, `finv`, `FPM`, `jops`, `la_*`), batch inv.
//! - `poly`: Univariate `F_p[x]`, Frobenius composition, Pellet/Yun, Bernstein `SubproductTree`.
//! - `jacobian`: `HypCurve9`, Cantor arithmetic, `9x9` Cartier-Manin rank, policy validation gates.
//! - `order`: Purely algebraic Kedlaya Monsky-Washnitzer `#Jac(C_9)(F_p)` + Weil `L`-polynomial.
//! - `splitting`: Frozen Round-1 splitting oracles + R2-L2 `RemainderTreeOracle` batch smoothness.
//! - `even_pade`: R2-L1 Balanced Split Even-Model Padé deg-`<= 9` sieve + R2-L3 Gray-code sieve.
//! - `phi9_octic`: R2-L3 First end-to-end non-special `Phi_9` plane-octic (`d(9)=8`) IC & DLP.
//! - `wiedemann`: R2-L4 Bounded-degree `D_cap` 2-core contraction + Multi-Prime CRT Wiedemann det.
//! - `solver`: Coordinate-only `solve(curve, d1, d2, r_opt, config, seed)` across all R1 & R2 arms.

pub mod even_pade;
pub mod field;
pub mod jacobian;
pub mod order;
pub mod phi9_octic;
pub mod poly;
pub mod solver;
pub mod splitting;
pub mod u256;
pub mod wiedemann;

#[cfg(test)]
mod tests {
    use crate::even_pade::SplitEvenModel9;
    use crate::field::OpCounter;
    use crate::jacobian::{
        validate_non_special_cubic_cover, CurvePolicyError, Div9, HypCurve9, DEG_F, GENUS,
    };
    use crate::order::kedlaya_order_g9;
    use crate::phi9_octic::{
        construct_ordinary_phi9_family, run_phi9_live_line_section_campaign,
        solve_phi9_plane_octic_dlp,
    };
    use crate::poly::Poly;
    use crate::solver::{solve, PureIcArm, PureIcConfig, SolveError};
    use crate::splitting::{
        benchmark_remainder_tree_crossover, PrimePlace, RemainderTreeOracle, SplitMode,
    };
    use crate::u256::{factor_u256, is_prime_u256, BigUint, ModR, Rng64, U256};
    use crate::wiedemann::{
        crt_primes_61, exact_abs_det_crt_wiedemann, solve_bounded_2core_wiedemann, SparseRelation,
    };

    fn build_prime_subgroup_instance(
        curve: &HypCurve9,
        jac_order: U256,
        r: U256,
        seed: u64,
    ) -> (Div9, Div9, U256) {
        let mut ops = OpCounter::default();
        let mut rng = Rng64::new(seed ^ 0xA11C_E009 ^ curve.fp.p);
        let (cof, rem) = jac_order.div_rem(&r);
        assert!(rem.is_zero());
        let d1 = loop {
            let cand = curve.random_divisor(&mut rng, &mut ops);
            let g = curve.scalar_mul(&cof, &cand, &mut ops);
            if !curve.is_zero(&g) && curve.is_zero(&curve.scalar_mul(&r, &g, &mut ops)) {
                break g;
            }
        };
        let secret_d = rng.next_nonzero_mod_r(&r);
        let d2 = curve.scalar_mul(&secret_d, &d1, &mut ops);
        (d1, d2, secret_d)
    }

    fn point_divisor(curve: &HypCurve9, x: u64, y: u64) -> Div9 {
        let p = curve.fp.p;
        Div9 {
            u: Poly::from_vec(vec![(p - (x % p)) % p, 1], p),
            v: Poly::constant(y % p, p),
        }
    }

    fn reconstruct_even_pade_relation(
        curve: &HypCurve9,
        d_odd: &Div9,
        p0_div: &Div9,
        odd_terms: &[(PrimePlace, i64)],
        reg_p0_coeff: i64,
        ops: &mut OpCounter,
    ) -> Div9 {
        let mut sum = d_odd.clone();
        for (place, coeff) in odd_terms {
            let pd = match place {
                PrimePlace::Deg1 { x, y_canon } => point_divisor(curve, *x, *y_canon),
                PrimePlace::Deg2 {
                    q1,
                    q0,
                    v1_canon,
                    v0_canon,
                } => Div9 {
                    u: Poly::from_vec(vec![*q0, *q1, 1], curve.fp.p),
                    v: Poly::from_vec(vec![*v0_canon, *v1_canon], curve.fp.p),
                },
            };
            let mag = coeff.unsigned_abs();
            let term = curve.scalar_mul(&U256::from_u64(mag), &pd, ops);
            let signed = if *coeff >= 0 {
                term
            } else {
                curve.neg(&term, ops)
            };
            sum = curve.add(&sum, &signed, ops);
        }
        let mag_reg = reg_p0_coeff.unsigned_abs();
        if mag_reg > 0 {
            let reg_term = curve.scalar_mul(&U256::from_u64(mag_reg), p0_div, ops);
            let signed_reg = if reg_p0_coeff >= 0 {
                reg_term
            } else {
                curve.neg(&reg_term, ops)
            };
            sum = curve.add(&sum, &signed_reg, ops);
        }
        sum
    }

    #[test]
    fn test_01_u256_biguint_crt_and_squfof() {
        // Verify Mont128 fast path matches exact ModR on a 71-bit prime (2^71 - 151 is prime? Let's check 10^21 + 117).
        let r = U256::from_u128(1_000_000_000_000_000_000_117u128);
        assert!(is_prime_u256(r));
        let mr = ModR::new(r);
        let a = U256::from_u128(987_654_321_987_654_321_123u128);
        let b = U256::from_u128(123_456_789_123_456_789_456u128);
        let inv_a = mr.inv(a).unwrap();
        assert_eq!(mr.mul(a, inv_a), U256::ONE);
        assert_eq!(mr.mul(mr.mul(a, b), inv_a), mr.reduce(b));

        // Verify deterministic SQUFOF factors 50-60 bit semiprimes cleanly.
        let p1 = 1_000_000_007u128;
        let p2 = 1_000_000_009u128;
        let prod = U256::from_u128(p1 * p2);
        let facs = factor_u256(prod);
        assert_eq!(
            facs,
            vec![(U256::from_u128(p1), 1), (U256::from_u128(p2), 1)]
        );

        // Verify Garner CRT signed reconstruction and BigUint::gcd.
        let crt_primes = crt_primes_61(16);
        assert_eq!(crt_primes.len(), 16);
        for &q in &crt_primes {
            assert!(
                is_prime_u256(U256::from_u64(q)),
                "CRT prime {} is composite!",
                q
            );
        }
        let q1 = crt_primes[0];
        let q2 = crt_primes[1];
        let secret = 123_456_789_012_345_678_901_234_567u128;
        let r1 = (secret % (q1 as u128)) as u64;
        let r2 = (secret % (q2 as u128)) as u64;
        let rec_pos = BigUint::crt_signed_abs(&[(r1, q1), (r2, q2)]);
        assert_eq!(rec_pos.to_u256_checked(), Some(U256::from_u128(secret)));
        let rec_neg = BigUint::crt_signed_abs(&[(q1 - r1, q1), (q2 - r2, q2)]);
        assert_eq!(rec_neg.to_u256_checked(), Some(U256::from_u128(secret)));
        let g = BigUint::gcd(
            BigUint::from_u64(3 * 7 * 13),
            BigUint::from_u64(7 * 13 * 19),
        );
        assert_eq!(g.to_u256_checked(), Some(U256::from_u64(7 * 13)));
    }

    #[test]
    fn test_02_policy_rejects_special_and_degenerate_curves() {
        // 1. Reject j = 0 (a = 0, b != 0) and j = 1728 (a != 0, b = 0) and singular cubics!
        assert_eq!(
            validate_non_special_cubic_cover(199, 0, 5),
            Err(CurvePolicyError::SpecialEllipticJInvariant { j_mod_p: 0 })
        );
        assert_eq!(
            validate_non_special_cubic_cover(199, 7, 0),
            Err(CurvePolicyError::SpecialEllipticJInvariant {
                j_mod_p: 1728 % 199
            })
        );
        // 4*a^3 + 27*b^2 = 0 mod 199 for a = -3 = 196, b = 2 => 4*(-27) + 27*4 = 0.
        assert_eq!(
            validate_non_special_cubic_cover(199, 196, 2),
            Err(CurvePolicyError::SingularDiscriminant)
        );
        assert!(validate_non_special_cubic_cover(199, 3, 5).is_ok());

        // 2. Reject isotrivial cyclic curves y^2 = x^19 + a and y^2 = x^19 + a x!
        let mut c_iso = vec![0u64; DEG_F + 1];
        c_iso[0] = 3;
        c_iso[DEG_F] = 1;
        assert_eq!(
            HypCurve9::try_new_ordinary_asymmetric(191, Poly::from_vec(c_iso, 191)).unwrap_err(),
            CurvePolicyError::IsotrivialOrSpecialAutomorphism
        );
        let mut c_odd_only = vec![0u64; DEG_F + 1];
        c_odd_only[1] = 2;
        c_odd_only[3] = 5;
        c_odd_only[5] = 7;
        c_odd_only[7] = 11;
        c_odd_only[DEG_F] = 1;
        assert_eq!(
            HypCurve9::try_new_ordinary_asymmetric(29, Poly::from_vec(c_odd_only, 29)).unwrap_err(),
            CurvePolicyError::IsotrivialOrSpecialAutomorphism
        );

        // 3. Reject singular degree-19 polynomial (double root at x = 0).
        let mut c_sing = vec![0u64; DEG_F + 1];
        c_sing[2] = 3;
        c_sing[3] = 5;
        c_sing[4] = 7;
        c_sing[5] = 11;
        c_sing[DEG_F] = 1;
        assert_eq!(
            HypCurve9::try_new_ordinary_asymmetric(29, Poly::from_vec(c_sing, 29)).unwrap_err(),
            CurvePolicyError::SingularDiscriminant
        );

        // 4. Reject non-ordinary curve (Cartier-Manin rank < 9) found deterministically at p = 19.
        let mut found_non_ord = false;
        let mut rng = Rng64::new(0x0019_BAD0);
        for _ in 0..2000 {
            let mut c = vec![0u64; DEG_F + 1];
            for slot in c.iter_mut().take(DEG_F) {
                *slot = rng.next_bounded(19);
            }
            c[DEG_F] = 1;
            let f = Poly::from_vec(c, 19);
            if let Err(CurvePolicyError::NotOrdinaryCartierManin { rank }) =
                HypCurve9::try_new_ordinary_asymmetric(19, f)
            {
                assert!(rank < GENUS);
                found_non_ord = true;
                break;
            }
        }
        assert!(found_non_ord, "must observe and reject a non-ordinary C_9");

        // 5. Reject anomalous order, low embedding degree (p^2 == 1 mod r), and oversized FB.
        let curve = HypCurve9::deterministic_ordinary_asymmetric(19, 1);
        let mut p9 = U256::ONE;
        for _ in 0..9 {
            p9 = p9.mul_u64(19);
        }
        assert_eq!(
            curve.validate_order_and_subgroup(p9, U256::from_u64(19)),
            Err(CurvePolicyError::AnomalousOrder)
        );
        // 19^2 - 1 = 360 is divisible by prime 5 => k = 2 low embedding degree.
        assert_eq!(
            curve.validate_order_and_subgroup(U256::from_u64(500), U256::from_u64(5)),
            Err(CurvePolicyError::LowEmbeddingDegree { k: 2 })
        );
        assert_eq!(
            HypCurve9::validate_factor_base_size(10, U256::from_u64(399)),
            Err(CurvePolicyError::FactorBaseTooLarge)
        );
        assert!(HypCurve9::validate_factor_base_size(10, U256::from_u64(401)).is_ok());
    }

    #[test]
    fn test_03_ordinary_asymmetric_kedlaya_orders() {
        for &p in &[19u64, 23, 29, 37] {
            let curve = HypCurve9::deterministic_ordinary_asymmetric(p, 100 + p);
            assert_eq!(curve.cartier_manin_rank, GENUS);
            let cert = kedlaya_order_g9(&curve);
            assert!(is_prime_u256(cert.largest_prime));
            assert!(
                curve
                    .validate_order_and_subgroup(cert.jacobian_order, cert.largest_prime)
                    .is_ok(),
                "p={p} subgroup must be non-anomalous & high embedding degree"
            );
            let mut ops = OpCounter::default();
            let fb = curve.factor_base_deg1(&mut ops);
            assert!(HypCurve9::validate_factor_base_size(fb.len(), cert.largest_prime).is_ok());
        }
    }

    #[test]
    fn test_04_even_pade_deg_le_9_and_principal_divisor_identity() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(29, 42);
        let mut ops = OpCounter::default();
        let fb = curve.factor_base_deg1(&mut ops);
        let even_model = SplitEvenModel9::from_odd_curve(&curve, &fb, &mut ops).unwrap();
        assert!(even_model.f20_minus_yinf_sq.deg() <= GENUS as isize);
        let p0_div = point_divisor(&curve, even_model.x0, even_model.y0);

        let mut rng = Rng64::new(0xE0E0_0009);
        let mut checked_rels = 0usize;
        let mut trials = 0u64;
        for _ in 0..400 {
            let d_odd = curve.random_divisor(&mut rng, &mut ops);
            if d_odd.u.deg() != GENUS as isize {
                continue;
            }
            let rels = even_model.harvest_pade_relations_for_divisor(
                &curve,
                &d_odd,
                SplitMode::EngeGaudryB2,
                &mut rng,
                &mut trials,
                &mut ops,
            );
            for rel in rels {
                assert!(
                    rel.residual_degree <= GENUS,
                    "Padé residual deg must be <= 9, got {}",
                    rel.residual_degree
                );
                let sum = reconstruct_even_pade_relation(
                    &curve,
                    &d_odd,
                    &p0_div,
                    &rel.odd_terms,
                    rel.reg_p0_coeff,
                    &mut ops,
                );
                let dbl = curve.double(&sum, &mut ops);
                assert!(
                    curve.is_zero(&dbl),
                    "R2-L1 Padé relation failed principal-divisor identity (deg_b={}, d_r={}, reg={})!",
                    rel.pade_deg_b,
                    rel.residual_degree,
                    rel.reg_p0_coeff
                );
                checked_rels += 1;
            }
            if checked_rels >= 8 {
                break;
            }
        }
        assert!(
            checked_rels >= 3,
            "expected >= 3 exact Padé relations, got {checked_rels} in {trials} trials"
        );
    }

    #[test]
    fn test_05_gray_code_pade_sieve_identity_and_amortization() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(23, 77);
        let mut ops = OpCounter::default();
        let fb = curve.factor_base_deg1(&mut ops);
        let even_model = SplitEvenModel9::from_odd_curve(&curve, &fb, &mut ops).unwrap();
        let p0_div = point_divisor(&curve, even_model.x0, even_model.y0);

        let mut rng = Rng64::new(0x68A7_0009);
        let mut checked = 0usize;
        let mut trials = 0u64;
        let mut total_fmuls_in_step = 0u64;
        let mut total_fb_updates = 0u64;

        for _ in 0..25 {
            let d_odd = curve.random_divisor(&mut rng, &mut ops);
            let (rels, m) = even_model.gray_code_pade_sieve(
                &curve,
                &d_odd,
                &fb,
                16,
                8,
                8,
                SplitMode::EngeGaudryB2,
                &mut rng,
                &mut trials,
                &mut ops,
            );
            total_fmuls_in_step += m.sieve_update_fmuls;
            total_fb_updates += m.sieve_fb_updates;
            for rel in rels {
                let sum = reconstruct_even_pade_relation(
                    &curve,
                    &d_odd,
                    &p0_div,
                    &rel.odd_terms,
                    rel.reg_p0_coeff,
                    &mut ops,
                );
                assert!(
                    curve.is_zero(&curve.double(&sum, &mut ops)),
                    "R2-L3 Gray-code Padé sieve relation failed exact Jacobian identity!"
                );
                checked += 1;
            }
            if checked >= 6 {
                break;
            }
        }
        assert!(
            checked >= 3,
            "expected >= 3 Gray-code sieve relations, got {checked} in {trials} trials"
        );
        assert!(total_fb_updates > 0);
        assert_eq!(
            total_fmuls_in_step, 0,
            "Rank-1 Gray-code sliding-window step must use ZERO fmuls inside the step loop!"
        );
    }

    #[test]
    fn test_06_remainder_tree_matches_direct_splitting() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(29, 314);
        let mut ops = OpCounter::default();
        let fb = curve.factor_base_deg1(&mut ops);
        let oracle = RemainderTreeOracle::build(&fb, &curve.fp, &mut ops);
        let mut rng = Rng64::new(0xBEEF_0009);
        let mut cands = Vec::with_capacity(64);
        for _ in 0..64 {
            let d = curve.random_divisor(&mut rng, &mut ops);
            cands.push((d.u, d.v));
        }
        let batch_res = oracle.batch_split_candidates(&curve, &cands, true, &mut rng, &mut ops);
        let mut verified_hits = 0usize;
        for ((u, v), (_cls, decomp_opt)) in cands.iter().zip(batch_res.iter()) {
            if let Some(decomp) = decomp_opt {
                let orig = Div9 {
                    u: u.clone(),
                    v: v.clone(),
                };
                let mut sum = curve.zero();
                for (pl, c) in &decomp.terms {
                    let pd = match pl {
                        PrimePlace::Deg1 { x, y_canon } => point_divisor(&curve, *x, *y_canon),
                        PrimePlace::Deg2 {
                            q1,
                            q0,
                            v1_canon,
                            v0_canon,
                        } => Div9 {
                            u: Poly::from_vec(vec![*q0, *q1, 1], curve.fp.p),
                            v: Poly::from_vec(vec![*v0_canon, *v1_canon], curve.fp.p),
                        },
                    };
                    let term = curve.scalar_mul(&U256::from_u64(c.unsigned_abs()), &pd, &mut ops);
                    let signed = if *c >= 0 {
                        term
                    } else {
                        curve.neg(&term, &mut ops)
                    };
                    sum = curve.add(&sum, &signed, &mut ops);
                }
                let neg_sum = curve.neg(&sum, &mut ops);
                let diff = curve.add(&orig, &neg_sum, &mut ops);
                assert!(
                    curve.is_zero(&curve.double(&diff, &mut ops)),
                    "RemainderTreeOracle decomposition must match 2*D on Jac(C_9)"
                );
                verified_hits += 1;
            }
        }
        assert!(verified_hits > 0);
        let sweep = benchmark_remainder_tree_crossover(&curve, 128, 7);
        assert_eq!(sweep.len(), 5);
        assert_eq!(sweep[0].batch_m, 1);
        assert_eq!(sweep[4].batch_m, 256);
    }

    #[test]
    fn test_07_bounded_dcap_contraction_vs_pure_2core() {
        // Construct a sparse linear system mod prime r with 6 FB cols + 8 LP cols of degrees 2..4.
        let r = U256::from_u64(1_000_000_007);
        let mod_r = ModR::new(r);
        let secret_x = vec![
            12345u64, // col 0 = log(D_2) (mapped from beta)
            11, 22, 33, 44, 55, 66, // 6 FB cols (idx 0..6)
            101, 202, 303, 404, 505, 606, // 6 LP cols (idx 6..12)
        ];
        let mut rng = Rng64::new(0xDCAB_0009);
        let mut rels = Vec::new();
        // Create 20 FB-dense relations + LP degree-2/3 chains.
        let patterns: Vec<(u64, Vec<(usize, u64)>)> = vec![
            (1, vec![(0, 1), (1, 1), (6, 1)]),
            (0, vec![(1, 1), (2, 1), (6, 1)]),
            (0, vec![(2, 1), (3, 1), (7, 1)]),
            (1, vec![(3, 1), (4, 1), (7, 1)]),
            (0, vec![(4, 1), (5, 1), (7, 1)]),
            (0, vec![(0, 1), (5, 1), (8, 1)]),
            (0, vec![(1, 2), (4, 1), (8, 1)]),
            (1, vec![(0, 1), (3, 1), (8, 1)]),
            (0, vec![(2, 1), (5, 1), (9, 1)]),
            (0, vec![(0, 1), (4, 1), (9, 1)]),
            (0, vec![(1, 1), (3, 1), (9, 1)]),
            (0, vec![(3, 1), (5, 1), (10, 1)]),
            (1, vec![(0, 1), (2, 1), (10, 1)]),
            (0, vec![(1, 1), (5, 1), (11, 1)]),
            (0, vec![(2, 1), (4, 1), (11, 1)]),
            (0, vec![(0, 2), (1, 1), (3, 1)]),
            (0, vec![(1, 1), (2, 3), (4, 1)]),
            (1, vec![(2, 1), (3, 2), (5, 1)]),
            (0, vec![(0, 1), (4, 2), (5, 1)]),
            (0, vec![(0, 1), (1, 1), (2, 1), (3, 1)]),
        ];
        for (beta_u, terms_u) in patterns {
            let mut sum = mod_r.mul(mod_r.from_u64(beta_u), mod_r.from_u64(secret_x[0]));
            let mut terms = Vec::new();
            for (c, v) in terms_u {
                let cv = mod_r.from_u64(v);
                sum = mod_r.add(sum, mod_r.mul(cv, mod_r.from_u64(secret_x[c + 1])));
                terms.push((c, cv));
            }
            rels.push(SparseRelation {
                alpha: mod_r.neg(sum),
                beta: mod_r.from_u64(beta_u),
                terms,
            });
        }

        let mut ops1 = OpCounter::default();
        let sol1 = solve_bounded_2core_wiedemann(&rels, 6, 1, &mod_r, &mut rng, &mut ops1).unwrap();
        let mut ops3 = OpCounter::default();
        let sol3 = solve_bounded_2core_wiedemann(&rels, 6, 3, &mod_r, &mut rng, &mut ops3).unwrap();
        assert_eq!(sol1.d_hat, U256::from_u64(secret_x[0]));
        assert_eq!(sol3.d_hat, U256::from_u64(secret_x[0]));
        assert!(
            sol3.active_cols < sol1.active_cols,
            "D_cap=3 must shrink active_cols ({}) below pure 2-core ({})",
            sol3.active_cols,
            sol1.active_cols
        );
        assert!(sol3.contracted_lp_cols > 0);
        assert!(sol3.max_row_weight <= 40);
    }

    #[test]
    fn test_08_crt_wiedemann_exact_det() {
        // Sparse 5x5 integer matrix with known exact determinant:
        // Upper-triangular-ish + row swap: det = 2*3*5*7*11 + perturbation.
        // Build exact 4x4:
        // [ 2, 1, 0, 0 ]
        // [ 0, 3, 2, 0 ]
        // [ 0, 0, 5, 1 ]
        // [ 1, 0, 0, 7 ]
        // det = 2*(3*5*7) - 1*(1*2*1) = 210 - 2 = 208!
        let rows = vec![
            vec![(0, 2), (1, 1)],
            vec![(1, 3), (2, 2)],
            vec![(2, 5), (3, 1)],
            vec![(0, 1), (3, 7)],
        ];
        let mut ops = OpCounter::default();
        let d_abs = exact_abs_det_crt_wiedemann(&rows, 4, 123, &mut ops).unwrap();
        assert_eq!(d_abs.to_u256_checked(), Some(U256::from_u64(208)));
    }

    #[test]
    fn test_09_phi9_live_line_section_octic_d8_and_pullback() {
        // At p = 401, P^2(F_401) has ~160,801 lines (~4 * 8!), guaranteeing multiple distinct
        // 8-point plane-octic secant lines plus hundreds of Quad-1LP/Quad-2LP line sections!
        let rec = run_phi9_live_line_section_campaign(401, 17, 15_000)
            .expect("must construct ordinary non-special Phi_9 family at p=401");
        assert_ne!(rec.cubic_j_invariant, 0);
        assert_ne!(rec.cubic_j_invariant, 1728 % 401);
        assert_eq!(rec.cartier_manin_rank, GENUS);
        assert_eq!(rec.exact_plane_degree, 8);
        assert_eq!(rec.octic_monomials, 45);
        assert!(rec.heldout_total >= 10);
        assert_eq!(rec.heldout_vanish, rec.heldout_total);
        assert!(rec.dual_2x_checks >= 5);
        assert_eq!(rec.dual_2x_passed, rec.dual_2x_checks);
        assert!(rec.tetragonal_fiber_checks >= 3);
        assert_eq!(rec.tetragonal_fiber_passed, rec.tetragonal_fiber_checks);
        assert!(
            rec.line_8pt_relations_harvested >= 2,
            "expected >= 2 distinct live 8-point plane-octic secant lines at p=401, got {}",
            rec.line_8pt_relations_harvested
        );
        assert!(
            rec.line_8pt_pullback_passed >= 1,
            "8-point secant line pullback sums must agree on Jac(C_9)"
        );
    }

    #[test]
    fn test_10_e2e_phi9_plane_octic_coordinate_dlp() {
        // Find an ordinary non-special Phi_9 family over p = 59 with >= 60 smooth D'_9 points.
        let p = 59u64;
        let mut ops = OpCounter::default();
        let mut chosen = None;
        for s in 1..60u64 {
            if let Some(fam) = construct_ordinary_phi9_family(p, s, &mut ops) {
                let mut rng = Rng64::new(s ^ 0x5909);
                let (pts, _) = fam.enumerate_d9_and_tetragonal_fibers(&mut rng, &mut ops);
                if pts.len() >= 60 && fam.interpolate_plane_octic(&pts, &mut ops).is_some() {
                    chosen = Some(fam);
                    break;
                }
            }
        }
        let fam =
            chosen.expect("must find p=59 ordinary non-special Phi_9 family with >=60 D'_9 pts");
        assert_ne!(fam.cubic_j_invariant, 0);
        assert_ne!(fam.cubic_j_invariant, 1728 % p);
        assert_eq!(fam.curve_odd.cartier_manin_rank, GENUS);

        let cert = kedlaya_order_g9(&fam.curve_odd);
        assert!(fam
            .curve_odd
            .validate_order_and_subgroup(cert.jacobian_order, cert.largest_prime)
            .is_ok());
        let (d1, d2, secret_d) = build_prime_subgroup_instance(
            &fam.curve_odd,
            cert.jacobian_order,
            cert.largest_prime,
            7,
        );
        let dlp = solve_phi9_plane_octic_dlp(&fam, &d1, &d2, cert.largest_prime, 11)
            .expect("R2-L3 Phi_9 plane-octic coordinate-only DLP must succeed");
        assert!(dlp.verified);
        assert_eq!(dlp.d_hat, secret_d);
        assert!(dlp.plane_8pt_lines_used > 0 || dlp.tetragonal_fibers_used > 0);
        assert!(dlp.phi9_bridge_edges_used > 0);
    }

    #[test]
    fn test_11_e2e_frozen_r1_vs_r2_l1_even_pade() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(19, 101);
        let cert = kedlaya_order_g9(&curve);
        let (d1, d2, secret_d) =
            build_prime_subgroup_instance(&curve, cert.jacobian_order, cert.largest_prime, 1);

        // Frozen R1 B=1 starves under small budget.
        let cfg_b1 = PureIcConfig::default_for(PureIcArm::FrozenR1B1Ic, 400);
        assert!(matches!(
            solve(&curve, &d1, &d2, Some(cert.largest_prime), &cfg_b1, 1),
            Err(SolveError::BudgetExhausted { .. })
        ));

        // Frozen R1 Enge-Gaudry B=2, Frozen R1 Odd Pencil Sieve, and R2-L1 Even Padé Deg<=9 all solve!
        for arm in [
            PureIcArm::FrozenR1EngeGaudryB2Ic,
            PureIcArm::FrozenR1OddPencilSieveIc,
            PureIcArm::R2L1EvenPadeSieve,
        ] {
            let cfg = PureIcConfig::default_for(arm, 250_000);
            let rec = solve(&curve, &d1, &d2, Some(cert.largest_prime), &cfg, 1)
                .unwrap_or_else(|e| panic!("arm {:?} failed: {:?}", arm, e));
            assert!(rec.verified);
            assert_eq!(rec.d_hat, secret_d);
        }
    }

    #[test]
    fn test_12_e2e_r2_l2_remainder_tree_and_r2_l3_gray_sieve() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(19, 101);
        let cert = kedlaya_order_g9(&curve);
        let (d1, d2, secret_d) =
            build_prime_subgroup_instance(&curve, cert.jacobian_order, cert.largest_prime, 2);

        let cfg_l2 = PureIcConfig::default_for(PureIcArm::R2L2RemainderTreeBatch, 250_000);
        let rec_l2 = solve(&curve, &d1, &d2, Some(cert.largest_prime), &cfg_l2, 2).unwrap();
        assert!(rec_l2.verified);
        assert_eq!(rec_l2.d_hat, secret_d);

        let cfg_l3 = PureIcConfig::default_for(PureIcArm::R2L3GrayCodePadeSieve, 250_000);
        let rec_l3 = solve(&curve, &d1, &d2, Some(cert.largest_prime), &cfg_l3, 2).unwrap();
        assert!(rec_l3.verified);
        assert_eq!(rec_l3.d_hat, secret_d);
        let gm = rec_l3
            .gray_metrics
            .expect("Gray-code metrics must be populated");
        assert!(gm.sieve_steps > 0);
        assert_eq!(gm.sieve_update_fmuls, 0);
    }

    #[test]
    fn test_13_e2e_r2_l4_bounded_dcap_2_3_4() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(19, 101);
        let cert = kedlaya_order_g9(&curve);
        let (d1, d2, secret_d) =
            build_prime_subgroup_instance(&curve, cert.jacobian_order, cert.largest_prime, 3);

        for d_cap in [2usize, 3, 4] {
            let cfg = PureIcConfig::default_for(PureIcArm::R2L4BoundedContractDcap(d_cap), 250_000);
            let rec = solve(&curve, &d1, &d2, Some(cert.largest_prime), &cfg, 3).unwrap();
            assert!(rec.verified);
            assert_eq!(rec.d_hat, secret_d);
            assert!(rec.max_row_weight <= 40);
        }
    }

    #[test]
    fn test_14_e2e_r2_l4_order_free_crt_wiedemann() {
        // TRUE ORDER-FREE HECDLP: pass r_opt = None!
        let curve = HypCurve9::deterministic_ordinary_asymmetric(19, 101);
        let cert = kedlaya_order_g9(&curve);
        let (d1, d2, secret_d) =
            build_prime_subgroup_instance(&curve, cert.jacobian_order, cert.largest_prime, 5);

        let cfg = PureIcConfig::default_for(PureIcArm::R2L4OrderFreeCrtWiedemann, 250_000);
        let rec = solve(&curve, &d1, &d2, None, &cfg, 5)
            .expect("R2-L4 Order-Free CRT Sparse-Wiedemann HECDLP must solve with r_opt = None!");
        assert!(rec.verified);
        assert_eq!(rec.recovered_order, cert.largest_prime);
        assert_eq!(rec.d_hat, secret_d);
    }

    #[test]
    fn test_15_negative_controls_reject_cleanly() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(19, 101);
        let cert = kedlaya_order_g9(&curve);
        let (d1, d2, _) =
            build_prime_subgroup_instance(&curve, cert.jacobian_order, cert.largest_prime, 4);
        let cfg = PureIcConfig::default_for(PureIcArm::R2L1EvenPadeSieve, 50_000);

        // 1. Off-curve mutated divisor rejected as InvalidDivisor.
        let mut bad_d2 = d2.clone();
        bad_d2.v.c[0] = (bad_d2.v.c[0] + 1) % 19;
        assert_eq!(
            solve(&curve, &d1, &bad_d2, Some(cert.largest_prime), &cfg, 4).unwrap_err(),
            SolveError::InvalidDivisor
        );

        // 2. Non-prime / even order rejected as InvalidOrder.
        assert_eq!(
            solve(&curve, &d1, &d2, Some(U256::from_u64(100)), &cfg, 4).unwrap_err(),
            SolveError::InvalidOrder
        );

        // 3. Divisor outside prime-r subgroup rejected as NotInPrimeSubgroup.
        let mut ops = OpCounter::default();
        let mut rng = Rng64::new(0xBAD5_0009);
        let out_div = loop {
            let cand = curve.random_divisor(&mut rng, &mut ops);
            if !curve.is_zero(&curve.scalar_mul(&cert.largest_prime, &cand, &mut ops)) {
                break cand;
            }
        };
        assert_eq!(
            solve(&curve, &d1, &out_div, Some(cert.largest_prime), &cfg, 4).unwrap_err(),
            SolveError::NotInPrimeSubgroup
        );
    }

    #[test]
    fn test_16_deterministic_replay_and_aa_control() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(19, 101);
        let cert = kedlaya_order_g9(&curve);
        let (d1, d2, secret_d) =
            build_prime_subgroup_instance(&curve, cert.jacobian_order, cert.largest_prime, 9);
        let cfg = PureIcConfig::default_for(PureIcArm::R2L1EvenPadeSieve, 250_000);

        let r_a = solve(&curve, &d1, &d2, Some(cert.largest_prime), &cfg, 9).unwrap();
        let r_b = solve(&curve, &d1, &d2, Some(cert.largest_prime), &cfg, 9).unwrap();
        assert_eq!(r_a.d_hat, secret_d);
        assert_eq!(r_a.d_hat, r_b.d_hat);
        assert_eq!(r_a.trials, r_b.trials);
        assert_eq!(r_a.relations_collected, r_b.relations_collected);
        assert_eq!(r_a.ops_total.fpm(), r_b.ops_total.fpm());
        assert_eq!(r_a.ops_total.jacobian_ops, r_b.ops_total.jacobian_ops);
        assert_eq!(r_a.active_cols, r_b.active_cols);
        assert_eq!(r_a.active_nnz, r_b.active_nnz);
    }
}
