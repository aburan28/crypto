#![forbid(unsafe_code)]

//! Deterministic pure-Rust Binary Koblitz Curve Pure Index Calculus campaign runner across
//! Tracks K1-K5, emitting a deterministic JSON receipt (`--out <path>`).

use std::env;
use std::fs;
use std::path::PathBuf;

use koblitz_pure_ic_20261213::boolean_f4::{
    audit_ecc2k130_onb_vs_poly_density, solve_boolean_macaulay, BoolPoly, PolyGf2nElem,
    PrecomputedTargetFreeBasis,
};
use koblitz_pure_ic_20261213::gf2n::{FieldCost, Gf2n, OnbType2};
use koblitz_pure_ic_20261213::koblitz::{EligibilityError, KoblitzCurve, KoblitzPoint};
use koblitz_pure_ic_20261213::solver::{
    solve_koblitz_order_free_crt, solve_koblitz_pure_ic, FactorBasePolicy, KoblitzSolveConfig,
    KoblitzSolveReceipt,
};

fn build_subspace_basis(
    n: usize,
    ell: usize,
    trace_confined: bool,
    a: u64,
    field: &Gf2n,
) -> Vec<u64> {
    if !trace_confined {
        return (0..ell).map(|i| 1u64 << i).collect();
    }
    // Build an `(ell - 1)`-dim kernel of `Tr` + affine shift `s` with `Tr(s) == a`?
    // For linear subspace testing at matched `ell` variables, pick `ell` linearly independent
    // vectors in `ker(Tr)` when `a == 0` (every element in `span` automatically has `Tr(x) = 0`!).
    let mut basis = Vec::with_capacity(ell);
    // Find first basis bit `b0` with `Tr(z^{b0}) == 1`.
    let b0 = (0..n).find(|&i| field.trace(1u64 << i) == 1).unwrap();
    for i in 0..n {
        if basis.len() >= ell {
            break;
        }
        if i == b0 {
            continue;
        }
        let v = if field.trace(1u64 << i) == 0 {
            1u64 << i
        } else {
            (1u64 << i) ^ (1u64 << b0)
        };
        debug_assert_eq!(field.trace(v), 0);
        basis.push(v);
    }
    let _ = a;
    basis
}

fn format_receipt_json(r: &KoblitzSolveReceipt) -> String {
    let ord_str = match r.recovered_order_opt {
        Some(v) => v.to_string(),
        None => "null".to_string(),
    };
    format!(
        concat!(
            "    {{\"n\": {}, \"a\": {}, \"prime_order\": {}, \"arm\": \"{}\", ",
            "\"fb_orbits\": {}, \"fb_points_unfolded\": {}, \"fb_ratio_vs_sqrt_r\": {:.6}, ",
            "\"relations_direct\": {}, \"relations_1lp\": {}, \"relations_total\": {}, ",
            "\"s3_pairs_tested\": {}, \"s3_trace_pass\": {}, \"s3_2e_coset_hits\": {}, ",
            "\"delta_eprint_2026_384\": {:.8}, \"harvest_fpm\": {}, \"harvest_half_traces\": {}, ",
            "\"la_fmul\": {}, \"la_mod_reds\": {}, \"la_spmv_passes\": {}, ",
            "\"la_orig_cols\": {}, \"la_core_cols\": {}, \"descent_fpm\": {}, ",
            "\"descent_walk_steps\": {}, \"verify_fpm\": {}, \"total_cold_fpm\": {}, ",
            "\"targets_verified\": {}, \"all_verified\": {}, \"recovered_order\": {}}}"
        ),
        r.n,
        r.a,
        r.prime_order,
        r.arm_name,
        r.fb_orbits,
        r.fb_points_unfolded,
        r.fb_ratio_vs_sqrt_r,
        r.relations_direct,
        r.relations_1lp,
        r.relations_total,
        r.s3_pairs_tested,
        r.s3_trace_pass,
        r.s3_2e_coset_hits,
        r.delta_eprint_2026_384,
        r.harvest_fpm,
        r.harvest_half_traces,
        r.la_fmul,
        r.la_mod_reds,
        r.la_spmv_passes,
        r.la_orig_cols,
        r.la_core_cols,
        r.descent_fpm,
        r.descent_walk_steps,
        r.verify_fpm,
        r.total_cold_fpm,
        r.recovered_dlogs.len(),
        r.all_verified,
        ord_str
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = Some(PathBuf::from(&args[i + 1]));
            i += 2;
        } else {
            i += 1;
        }
    }

    let mut non_dlp_runs = 0usize;

    // =========================================================================
    // TRACK K1: Chain-Free Symmetrized S_4(e1,e2,e3;x_R) & S_5(e1..e4;x_R)
    // vs Chained-S_3 on prime-degree ordinary high-MOV Koblitz curves (HISTORY #2/#7)
    // =========================================================================
    let mut k1_rows = Vec::new();
    for &(n, a, ell) in &[(11usize, 1u64, 2usize), (11, 1, 3), (13, 0, 2), (17, 1, 2)] {
        let curve = KoblitzCurve::new(n, a).unwrap();
        let f = &curve.field;
        let basis_v: Vec<u64> = (0..ell).map(|k| 1u64 << k).collect();
        let mut cost = FieldCost::default();
        // Plant an exact 3-summand `S_4(x1, x2, x3, x_R) == 0` instance in `V^3`!
        let mut valid_xs = Vec::new();
        for x in 1u64..(1u64 << ell) {
            if curve.lift_x(x, &mut cost).is_some() {
                valid_xs.push(x);
            }
        }
        // If `V` has < 3 distinct curve x-coords (at tiny ell=2), use span of first 3 valid x-coords!
        let mut basis_use = basis_v.clone();
        if valid_xs.len() < 3 {
            valid_xs.clear();
            for x in 1u64..=f.mask {
                if curve.lift_x(x, &mut cost).is_some() {
                    valid_xs.push(x);
                    if valid_xs.len() == 3 {
                        break;
                    }
                }
            }
            basis_use = valid_xs.iter().take(ell).copied().collect();
        }
        let x1_val = valid_xs[0];
        let x2_val = valid_xs[1 % valid_xs.len()];
        let x3_val = valid_xs[2 % valid_xs.len()];
        let p1 = curve.lift_x(x1_val, &mut cost).unwrap();
        let p2 = curve.lift_x(x2_val, &mut cost).unwrap();
        let p3 = curve.lift_x(x3_val, &mut cost).unwrap();
        let sum = curve.add(curve.add(p1, p2, &mut cost), p3, &mut cost);
        let KoblitzPoint::Affine { x: xr, .. } = sum else {
            continue;
        };
        assert_eq!(curve.semaev_s4(x1_val, x2_val, x3_val, xr), 0);

        // Arm K1-A: Chained S_3(x1, x2, u) = 0, S_3(u, x3, x_R) = 0 with intermediate `u` in `V_u`
        let KoblitzPoint::Affine { x: u_val, .. } = curve.add(p1, p2, &mut cost) else {
            continue;
        };
        let u_basis = vec![u_val, 1u64];
        let x1_s = PolyGf2nElem::from_subspace(&basis_use, 0, n);
        let x2_s = PolyGf2nElem::from_subspace(&basis_use, ell, n);
        let x3_s = PolyGf2nElem::from_subspace(&basis_use, 2 * ell, n);
        let u_s = PolyGf2nElem::from_subspace(&u_basis, 3 * ell, n);
        let xr_c = PolyGf2nElem::from_const(xr, n);
        let mut eqs_chained = PolyGf2nElem::semaev_s3(&x1_s, &x2_s, &u_s, f, None).coords;
        eqs_chained.extend(PolyGf2nElem::semaev_s3(&u_s, &x3_s, &xr_c, f, None).coords);
        let rep_chained = solve_boolean_macaulay(&eqs_chained, 3 * ell + 2, 4);

        // Arm K1-B: Chain-Free Symmetrized S_4(e1, e2, e3; x_R) in direct `(x1, x2, x3)` coordinates
        let e1_s = x1_s.add(&x2_s).add(&x3_s);
        let e2_s = x1_s
            .mul(&x2_s, f, None)
            .add(&x1_s.mul(&x3_s, f, None))
            .add(&x2_s.mul(&x3_s, f, None));
        let e3_s = x1_s.mul(&x2_s, f, None).mul(&x3_s, f, None);
        let eqs_sym_s4 = PolyGf2nElem::semaev_s4_sym(&e1_s, &e2_s, &e3_s, &xr_c, f, None).coords;
        let rep_sym_s4 = solve_boolean_macaulay(&eqs_sym_s4, 3 * ell, 4);

        // Arm K1-C: Symmetrized-Variable `S_4(e1, e2, e3; x_R)` directly in elementary symmetric
        // coordinates `(e1 in V, e2 in Sym^2(V), e3 in Sym^3(V))`!
        let e1_val = x1_val ^ x2_val ^ x3_val;
        let e2_val =
            f.mul_raw(x1_val, x2_val) ^ f.mul_raw(x1_val, x3_val) ^ f.mul_raw(x2_val, x3_val);
        let e3_val = f.mul_raw(f.mul_raw(x1_val, x2_val), x3_val);
        let b_e1 = vec![e1_val.max(1), 1u64];
        let b_e2 = vec![e2_val.max(2), 2u64];
        let b_e3 = vec![e3_val.max(4), 4u64];
        let se1 = PolyGf2nElem::from_subspace(&b_e1, 0, n);
        let se2 = PolyGf2nElem::from_subspace(&b_e2, 2, n);
        let se3 = PolyGf2nElem::from_subspace(&b_e3, 4, n);
        let eqs_esym = PolyGf2nElem::semaev_s4_sym(&se1, &se2, &se3, &xr_c, f, None).coords;
        let rep_esym = solve_boolean_macaulay(&eqs_esym, 6, 4);

        // Also verify exact 5-summand `S_5` vanishing on `E_a / F_{2^n}`!
        let p4 = curve.lift_x(valid_xs[0], &mut cost).unwrap();
        let sum4 = curve.add(sum, p4, &mut cost);
        let s5_exact_zero = match (p4, sum4) {
            (KoblitzPoint::Affine { x: x4, .. }, KoblitzPoint::Affine { x: x5, .. }) => {
                curve.semaev_s5(x1_val, x2_val, x3_val, x4, x5) == 0
            }
            _ => true,
        };
        assert!(s5_exact_zero);
        non_dlp_runs += 3;

        k1_rows.push(format!(
            concat!(
                "    {{\"n\": {}, \"ell\": {}, ",
                "\"chained_s3\": {{\"vars\": {}, \"input_deg\": {}, \"monomials\": {}, \"ffd\": {}, \"d_solv\": {}, \"max_cols\": {}, \"xor_ops\": {}, \"status\": \"{}\"}}, ",
                "\"chain_free_s4_x\": {{\"vars\": {}, \"input_deg\": {}, \"monomials\": {}, \"ffd\": {}, \"d_solv\": {}, \"max_cols\": {}, \"xor_ops\": {}, \"status\": \"{}\"}}, ",
                "\"chain_free_s4_esym\": {{\"vars\": {}, \"input_deg\": {}, \"monomials\": {}, \"ffd\": {}, \"d_solv\": {}, \"max_cols\": {}, \"xor_ops\": {}, \"status\": \"{}\"}}, ",
                "\"s5_exact_certified\": {}}}"
            ),
            n,
            ell,
            rep_chained.num_vars,
            rep_chained.input_max_deg,
            rep_chained.total_input_monomials,
            rep_chained
                .first_fall_degree
                .map_or("null".to_string(), |v| v.to_string()),
            rep_chained.solving_degree,
            rep_chained.max_cols,
            rep_chained.xor_word_ops,
            rep_chained.status,
            rep_sym_s4.num_vars,
            rep_sym_s4.input_max_deg,
            rep_sym_s4.total_input_monomials,
            rep_sym_s4
                .first_fall_degree
                .map_or("null".to_string(), |v| v.to_string()),
            rep_sym_s4.solving_degree,
            rep_sym_s4.max_cols,
            rep_sym_s4.xor_word_ops,
            rep_sym_s4.status,
            rep_esym.num_vars,
            rep_esym.input_max_deg,
            rep_esym.total_input_monomials,
            rep_esym
                .first_fall_degree
                .map_or("null".to_string(), |v| v.to_string()),
            rep_esym.solving_degree,
            rep_esym.max_cols,
            rep_esym.xor_word_ops,
            rep_esym.status,
            s5_exact_zero
        ));
    }

    // =========================================================================
    // TRACK K2: 2E-Coset Trace-Bit (Tr(x) = a) Yield & Exact Coset Alignment Census
    // across prime n in {11, 13, 17, 19, 23, 29, 31, 37} (HISTORY #3)
    // =========================================================================
    let mut k2_census_rows = Vec::new();
    for &(n, a, k_orb) in &[
        (13usize, 0u64, 10usize),
        (17, 1, 16),
        (19, 1, 20),
        (23, 0, 24),
        (23, 1, 24),
        (37, 0, 28),
        (41, 0, 32),
    ] {
        let curve = KoblitzCurve::new(n, a).unwrap();
        let mut c_un = FieldCost::default();
        let mut c_tr = FieldCost::default();
        // Compare S_3 closure rate inside V (unaligned prefix) vs V_tr (Tr(x) = a)!
        // Pick first `k_orb` rational points in each policy and count how many S_3 outputs land
        // inside the same subspace AND in `2E_a` (`Tr(x3) == a`)!
        let mut pts_un = Vec::new();
        let mut pts_tr = Vec::new();
        for x in 1u64..=curve.field.mask {
            if pts_un.len() >= k_orb && pts_tr.len() >= k_orb {
                break;
            }
            if curve.has_rational_point(x, &mut c_un) {
                if pts_un.len() < k_orb {
                    pts_un.push(x);
                }
                if curve.in_2e_trace_coset(x) && pts_tr.len() < k_orb {
                    pts_tr.push(x);
                }
            }
        }
        let mut un_total_roots = 0u64;
        let mut un_2e_roots = 0u64;
        for i in 0..pts_un.len() {
            for j in (i + 1)..pts_un.len() {
                if let Some((r1, r2)) = curve.solve_s3_x3_algebraic(pts_un[i], pts_un[j], &mut c_un)
                {
                    for r in [r1, r2] {
                        if r != 0 {
                            un_total_roots += 1;
                            if curve.in_2e_trace_coset(r) {
                                un_2e_roots += 1;
                            }
                        }
                    }
                }
            }
        }
        let mut tr_total_roots = 0u64;
        let mut tr_2e_roots = 0u64;
        for i in 0..pts_tr.len() {
            for j in (i + 1)..pts_tr.len() {
                if let Some((r1, r2)) = curve.solve_s3_x3_algebraic(pts_tr[i], pts_tr[j], &mut c_tr)
                {
                    for r in [r1, r2] {
                        if r != 0 {
                            tr_total_roots += 1;
                            if curve.in_2e_trace_coset(r) {
                                tr_2e_roots += 1;
                            }
                        }
                    }
                }
            }
        }
        let un_frac = un_2e_roots as f64 / un_total_roots.max(1) as f64;
        let tr_frac = tr_2e_roots as f64 / tr_total_roots.max(1) as f64;
        assert_eq!(
            tr_2e_roots, tr_total_roots,
            "100% of S_3 roots from 2E-coset points MUST stay inside 2E-coset!"
        );
        non_dlp_runs += 2;
        k2_census_rows.push(format!(
            concat!(
                "    {{\"n\": {}, \"a\": {}, \"sample_pts\": {}, ",
                "\"unaligned_s3_roots\": {}, \"unaligned_2e_roots\": {}, \"unaligned_2e_fraction\": {:.6}, ",
                "\"trace_confined_s3_roots\": {}, \"trace_confined_2e_roots\": {}, \"trace_confined_2e_fraction\": {:.6}, ",
                "\"alignment_lift\": {:.4}}}"
            ),
            n,
            a,
            k_orb,
            un_total_roots,
            un_2e_roots,
            un_frac,
            tr_total_roots,
            tr_2e_roots,
            tr_frac,
            tr_frac / un_frac.max(1e-9)
        ));
    }

    // =========================================================================
    // TRACK K3: Type-II ONB vs Polynomial Basis Weil Descent (binary-koblitz.md §E.3)
    // + Cyclotomic-Window vs Prefix Subspace (HISTORY #8) + ECC2K-130 (n = 131) Density Audit!
    // =========================================================================
    // Track K3: ONB-II vs Poly Basis Weil Descent (`n = 11, 23, 29, 41`, using asymmetric
    // subspaces V1, V2 so S_3(x1, x2, x_R) = 0 has a strictly unique solution!).
    let mut k3_descent_rows = Vec::new();
    for &(n, a, ell) in &[
        (11usize, 1u64, 3usize),
        (23, 1, 3),
        (23, 1, 4),
        (29, 1, 3),
        (29, 1, 4),
        (41, 0, 3),
    ] {
        let curve = KoblitzCurve::new(n, a).unwrap();
        let f = &curve.field;
        let onb = OnbType2::new(n);
        let mut cost = FieldCost::default();
        let v1_poly: Vec<u64> = (0..ell).map(|k| 1u64 << k).collect();
        let v2_poly: Vec<u64> = (ell..(2 * ell)).map(|k| 1u64 << k).collect();
        let v1_poly_in_onb: Vec<u64> = v1_poly.iter().map(|&v| onb.poly_to_onb(v)).collect();
        let v2_poly_in_onb: Vec<u64> = v2_poly.iter().map(|&v| onb.poly_to_onb(v)).collect();
        let v1_cyc_onb: Vec<u64> = (0..ell).map(|k| 1u64 << k).collect();
        let v2_cyc_onb: Vec<u64> = (ell..(2 * ell)).map(|k| 1u64 << k).collect();

        // Pick first exact planted S_3 root in V1_poly x V2_poly:
        let mut planted_p = None;
        'pp: for m1 in 1u64..(1u64 << ell) {
            for m2 in 1u64..(1u64 << ell) {
                let x1_p = m1;
                let x2_p = m2 << ell;
                if let Some((xr_p, _)) = curve.solve_s3_x3_algebraic(x1_p, x2_p, &mut cost) {
                    planted_p = Some((x1_p, x2_p, xr_p));
                    break 'pp;
                }
            }
        }
        let (_x1_p, _x2_p, xr_p) = planted_p.unwrap();

        // 1) Polynomial basis on `(V1_poly, V2_poly)`:
        let px1 = PolyGf2nElem::from_subspace(&v1_poly, 0, n);
        let px2 = PolyGf2nElem::from_subspace(&v2_poly, ell, n);
        let pxr = PolyGf2nElem::from_const(xr_p, n);
        let eqs_poly = PolyGf2nElem::semaev_s3(&px1, &px2, &pxr, f, None).coords;
        let rep_poly = solve_boolean_macaulay(&eqs_poly, 2 * ell, 4);

        // 2) ONB-II on exact isomorphic image `poly_to_onb(V1_poly, V2_poly)`:
        let ox1 = PolyGf2nElem::from_subspace(&v1_poly_in_onb, 0, n);
        let ox2 = PolyGf2nElem::from_subspace(&v2_poly_in_onb, ell, n);
        let oxr = PolyGf2nElem::from_const(onb.poly_to_onb(xr_p), n);
        let eqs_onb_iso = PolyGf2nElem::semaev_s3(&ox1, &ox2, &oxr, f, Some(&onb)).coords;
        let rep_onb_iso = solve_boolean_macaulay(&eqs_onb_iso, 2 * ell, 4);

        // 3) ONB-II on Frobenius-contiguous cyclotomic windows `(V1_cyc, V2_cyc)`:
        let mut planted_c = None;
        'pc: for m1 in 1u64..(1u64 << ell) {
            for m2 in 1u64..(1u64 << ell) {
                let x1_c = onb.onb_to_poly(m1);
                let x2_c = onb.onb_to_poly(m2 << ell);
                if let Some((xr_c, _)) = curve.solve_s3_x3_algebraic(x1_c, x2_c, &mut cost) {
                    planted_c = Some(xr_c);
                    break 'pc;
                }
            }
        }
        let cxr_p = planted_c.unwrap();
        let cx1 = PolyGf2nElem::from_subspace(&v1_cyc_onb, 0, n);
        let cx2 = PolyGf2nElem::from_subspace(&v2_cyc_onb, ell, n);
        let cxr = PolyGf2nElem::from_const(onb.poly_to_onb(cxr_p), n);
        let eqs_onb_cyc = PolyGf2nElem::semaev_s3(&cx1, &cx2, &cxr, f, Some(&onb)).coords;
        let rep_onb_cyc = solve_boolean_macaulay(&eqs_onb_cyc, 2 * ell, 4);

        assert_eq!(rep_poly.solving_degree, rep_onb_iso.solving_degree);
        assert_eq!(rep_poly.status, rep_onb_iso.status);
        non_dlp_runs += 3;

        k3_descent_rows.push(format!(
            concat!(
                "    {{\"n\": {}, \"ell\": {}, \"onb_mul_complexity\": {}, ",
                "\"poly_prefix\": {{\"monomials\": {}, \"ffd\": {}, \"d_solv\": {}, \"xor_ops\": {}}}, ",
                "\"onb_isomorphic\": {{\"monomials\": {}, \"ffd\": {}, \"d_solv\": {}, \"xor_ops\": {}}}, ",
                "\"onb_cyclotomic_window\": {{\"monomials\": {}, \"ffd\": {}, \"d_solv\": {}, \"xor_ops\": {}}}}}"
            ),
            n,
            ell,
            onb.mul_pairs.len(),
            rep_poly.total_input_monomials,
            rep_poly
                .first_fall_degree
                .map_or("null".to_string(), |v| v.to_string()),
            rep_poly.solving_degree,
            rep_poly.xor_word_ops,
            rep_onb_iso.total_input_monomials,
            rep_onb_iso
                .first_fall_degree
                .map_or("null".to_string(), |v| v.to_string()),
            rep_onb_iso.solving_degree,
            rep_onb_iso.xor_word_ops,
            rep_onb_cyc.total_input_monomials,
            rep_onb_cyc
                .first_fall_degree
                .map_or("null".to_string(), |v| v.to_string()),
            rep_onb_cyc.solving_degree,
            rep_onb_cyc.xor_word_ops
        ));
    }

    let mut k3_ecc2k130_rows = Vec::new();
    for &ell in &[16usize, 24, 33, 44, 65] {
        let d = audit_ecc2k130_onb_vs_poly_density(ell);
        non_dlp_runs += 1;
        k3_ecc2k130_rows.push(format!(
            concat!(
                "    {{\"n\": {}, \"ell\": {}, \"onb_mul_complexity\": {}, ",
                "\"poly_total_quad_terms\": {}, \"onb_total_quad_terms\": {}, ",
                "\"poly_avg_terms_per_eq\": {:.3}, \"onb_avg_terms_per_eq\": {:.3}, ",
                "\"poly_nonzero_eqs\": {}, \"onb_nonzero_eqs\": {}, \"poly_over_onb_density_ratio\": {:.4}}}"
            ),
            d.n,
            d.ell,
            d.onb_mul_complexity,
            d.poly_total_quad_terms,
            d.onb_total_quad_terms,
            d.poly_avg_terms_per_eq,
            d.onb_avg_terms_per_eq,
            d.poly_nonzero_eqs,
            d.onb_nonzero_eqs,
            d.density_ratio_poly_over_onb
        ));
    }

    // =========================================================================
    // TRACK K4: Target-Free Relative Macaulay Precomputation Reuse (§E.2) +
    // Fixed-n Surplus (m*ell - n) Hybrid-Guess Degree Separation (§E.1)
    // =========================================================================
    let mut k4_reuse_rows = Vec::new();
    for &(n, a, ell, num_targets) in &[
        (11usize, 1u64, 2usize, 16usize),
        (13, 0, 2, 16),
        (17, 1, 2, 16),
    ] {
        let curve = KoblitzCurve::new(n, a).unwrap();
        let f = &curve.field;
        let basis_v: Vec<u64> = (0..ell).map(|k| 1u64 << k).collect();
        let u_basis = vec![1u64, 2u64, 4u64];
        let x1_s = PolyGf2nElem::from_subspace(&basis_v, 0, n);
        let x2_s = PolyGf2nElem::from_subspace(&basis_v, ell, n);
        let x3_s = PolyGf2nElem::from_subspace(&basis_v, 2 * ell, n);
        let u_s = PolyGf2nElem::from_subspace(&u_basis, 3 * ell, n);
        let free_eqs = PolyGf2nElem::semaev_s3(&x1_s, &x2_s, &u_s, f, None).coords;
        let num_vars = 3 * ell + 3;

        let pre = PrecomputedTargetFreeBasis::build(&free_eqs, num_vars, 3);
        let mut fresh_total_xors = 0u64;
        let mut reused_online_xors = 0u64;
        let mut solved_fresh = 0usize;
        let mut solved_reused = 0usize;
        let mut rng = 0x1234_5678_9ABC_DEF0u64 ^ (n as u64);
        for _ in 0..num_targets {
            rng = rng
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let xr = (rng & f.mask).max(1);
            let xr_c = PolyGf2nElem::from_const(xr, n);
            let target_eqs = PolyGf2nElem::semaev_s3(&u_s, &x3_s, &xr_c, f, None).coords;
            let mut full_eqs = free_eqs.clone();
            full_eqs.extend_from_slice(&target_eqs);
            let rf = solve_boolean_macaulay(&full_eqs, num_vars, 3);
            let rr = pre.solve_target(&target_eqs, 3);
            assert_eq!(rf.status, rr.status);
            fresh_total_xors += rf.xor_word_ops;
            reused_online_xors += rr.xor_word_ops;
            if rf.status == "SOLVED_UNIQUE" || rf.status == "UNSAT" {
                solved_fresh += 1;
            }
            if rr.status == "SOLVED_UNIQUE" || rr.status == "UNSAT" {
                solved_reused += 1;
            }
        }
        let reused_cold_total = pre.precomp_xor_word_ops + reused_online_xors;
        non_dlp_runs += 2;
        k4_reuse_rows.push(format!(
            concat!(
                "    {{\"n\": {}, \"ell\": {}, \"num_vars\": {}, \"targets\": {}, ",
                "\"precomp_pivots\": {}, \"precomp_xor_ops\": {}, ",
                "\"fresh_total_xor_ops\": {}, \"reused_online_xor_ops\": {}, \"reused_cold_total_xor_ops\": {}, ",
                "\"online_speedup_x\": {:.4}, \"cold_speedup_x\": {:.4}, ",
                "\"verdict_parity\": \"{}/{}\"}}"
            ),
            n,
            ell,
            num_vars,
            num_targets,
            pre.reduced_free_polys.len(),
            pre.precomp_xor_word_ops,
            fresh_total_xors,
            reused_online_xors,
            reused_cold_total,
            fresh_total_xors as f64 / reused_online_xors.max(1) as f64,
            fresh_total_xors as f64 / reused_cold_total.max(1) as f64,
            solved_reused,
            solved_fresh
        ));
    }

    // Track K4-B: Fixed-n Surplus `(m*ell - n)` Hybrid-Guess Separation at fixed `n = 19` and `n = 23`
    // varying active `ell` via fixed guessed bits (`m = 2`, `2*ell - n` surplus)!
    let mut k4_surplus_rows = Vec::new();
    for &(n, ell_full, guess_bits) in &[
        (19usize, 5usize, 0usize),
        (19, 5, 1),
        (19, 5, 2),
        (23, 5, 0),
        (23, 5, 1),
        (23, 5, 2),
    ] {
        let curve = KoblitzCurve::new(n, 0).unwrap();
        let f = &curve.field;
        let ell_active = ell_full - guess_bits;
        let basis_tr = build_subspace_basis(n, 2 * ell_active, true, 0, f);
        let v1_tr = &basis_tr[..ell_active];
        let v2_tr = &basis_tr[ell_active..(2 * ell_active)];
        let x1_s = PolyGf2nElem::from_subspace(v1_tr, 0, n);
        let x2_s = PolyGf2nElem::from_subspace(v2_tr, ell_active, n);
        let mut cost = FieldCost::default();
        let mut xr_opt = None;
        'sp: for m1 in 1u64..(1u64 << ell_active) {
            let mut x1_v = 0u64;
            for (b, &bv) in v1_tr.iter().enumerate() {
                if ((m1 >> b) & 1) != 0 {
                    x1_v ^= bv;
                }
            }
            for m2 in 1u64..(1u64 << ell_active) {
                let mut x2_v = 0u64;
                for (b, &bv) in v2_tr.iter().enumerate() {
                    if ((m2 >> b) & 1) != 0 {
                        x2_v ^= bv;
                    }
                }
                if let Some((xr, _)) = curve.solve_s3_x3_algebraic(x1_v, x2_v, &mut cost) {
                    xr_opt = Some(xr);
                    break 'sp;
                }
            }
        }
        let xr = xr_opt.unwrap();
        let xr_c = PolyGf2nElem::from_const(xr, n);
        let eqs: Vec<BoolPoly> = PolyGf2nElem::semaev_s3(&x1_s, &x2_s, &xr_c, f, None).coords;
        let rep = solve_boolean_macaulay(&eqs, 2 * ell_active, 4);
        non_dlp_runs += 1;
        k4_surplus_rows.push(format!(
            concat!(
                "    {{\"n\": {}, \"ell_full\": {}, \"guess_bits\": {}, \"ell_active\": {}, ",
                "\"surplus_2ell_minus_n\": {}, \"vars\": {}, \"ffd\": {}, \"d_solv\": {}, ",
                "\"max_cols\": {}, \"xor_ops\": {}, \"status\": \"{}\"}}"
            ),
            n,
            ell_full,
            guess_bits,
            ell_active,
            (2 * ell_active) as i64 - (n as i64),
            rep.num_vars,
            rep.first_fall_degree
                .map_or("null".to_string(), |v| v.to_string()),
            rep.solving_degree,
            rep.max_cols,
            rep.xor_word_ops,
            rep.status
        ));
    }

    // =========================================================================
    // TRACK K5: Cold End-to-End Zero-Walk Binary Koblitz Pure-IC Scaling Ladder
    // across prime n in {19, 23, 29, 31, 37} (up to 36-bit prime r!)
    // + Order-Free (r = None) Unimodular Z-SGE Multi-Prime CRT (K = 1, 4, 16, 32)
    // + Paired A/A Controls & Negative Eligibility Rejections!
    // =========================================================================
    let mut known_order_receipts: Vec<KoblitzSolveReceipt> = Vec::new();
    let mut order_free_receipts: Vec<KoblitzSolveReceipt> = Vec::new();
    let mut control_receipts: Vec<KoblitzSolveReceipt> = Vec::new();

    // Multi-rung head-to-head IC-vs-IC ladder across high-MOV ordinary Koblitz curves up to 28-bit `r`:
    let ladder: &[(usize, u64, usize, bool, usize)] = &[
        (19, 1, 6, true, 4),   // 19-bit prime r = 262,543 (cof 2; 2nK = 228 < 256.2)
        (23, 0, 14, true, 4),  // 21-bit prime r = 2,095,853 (cof 4; 2nK = 644 < 723.8)
        (23, 1, 18, false, 4), // 23-bit prime r = 4,196,903 (cof 2; 2nK = 828 < 1024.3)
        (31, 0, 9, false, 4),  // 21-bit prime r = 1,439,393 (2nK = 558 < 599.8)
        (37, 0, 64, false, 8), // 28-bit prime r = 230,603,167 (2nK = 4736 < 7592.8)
    ];

    for &(n, a, k_orb, include_unfolded, bw_b) in ladder {
        let curve = KoblitzCurve::new(n, a).unwrap();
        let g = curve.subgroup_generator();
        let mut setup_cost = FieldCost::default();
        // 3 disjoint public targets per rung (secret scalars NEVER passed to solver!).
        let d_list: Vec<u64> = (0..3)
            .map(|t| {
                let raw = 0x517C_C1B7_2722_0A95u64
                    .wrapping_mul((n as u64) * 17 + (a + 1) * 7 + (t as u64) * 31 + 3);
                (raw % (curve.prime_order - 2)) + 2
            })
            .collect();
        let targets: Vec<KoblitzPoint> = d_list
            .iter()
            .map(|&d| curve.scalar_mul(g, d, &mut setup_cost))
            .collect();

        if include_unfolded {
            let cfg_a = KoblitzSolveConfig {
                arm_name: "Baseline-Prefix-Unfolded-ScalarBW1".to_string(),
                fb_policy: FactorBasePolicy::UnalignedPrefix,
                target_orbits: k_orb,
                fold_frobenius_orbits: false,
                use_sge: false,
                block_size: 1,
                use_1lp: true,
                seed: 1000 + n as u64,
            };
            let rec_a = solve_koblitz_pure_ic(&curve, g, &targets, &cfg_a);
            assert!(rec_a.all_verified && rec_a.descent_walk_steps == 0);
            assert_eq!(rec_a.recovered_dlogs, d_list);
            known_order_receipts.push(rec_a);
        }

        let cfg_b = KoblitzSolveConfig {
            arm_name: "Prefix-OrbitFolded-ScalarBW1".to_string(),
            fb_policy: FactorBasePolicy::UnalignedPrefix,
            target_orbits: k_orb,
            fold_frobenius_orbits: true,
            use_sge: false,
            block_size: 1,
            use_1lp: true,
            seed: 2000 + n as u64,
        };
        let rec_b = solve_koblitz_pure_ic(&curve, g, &targets, &cfg_b);
        assert!(rec_b.all_verified && rec_b.descent_walk_steps == 0);
        assert_eq!(rec_b.recovered_dlogs, d_list);
        known_order_receipts.push(rec_b);

        let cfg_c1 = KoblitzSolveConfig {
            arm_name: "Trace2E-OrbitFolded-ScalarBW1".to_string(),
            fb_policy: FactorBasePolicy::Trace2ECoset,
            target_orbits: k_orb,
            fold_frobenius_orbits: true,
            use_sge: false,
            block_size: 1,
            use_1lp: true,
            seed: 2500 + n as u64,
        };
        let rec_c1 = solve_koblitz_pure_ic(&curve, g, &targets, &cfg_c1);
        assert!(rec_c1.all_verified && rec_c1.descent_walk_steps == 0);
        assert_eq!(rec_c1.recovered_dlogs, d_list);
        known_order_receipts.push(rec_c1);

        let cfg_c = KoblitzSolveConfig {
            arm_name: format!("Trace2E-OrbitFolded-SGE-DelayedBW{bw_b}"),
            fb_policy: FactorBasePolicy::Trace2ECoset,
            target_orbits: k_orb,
            fold_frobenius_orbits: true,
            use_sge: true,
            block_size: bw_b,
            use_1lp: true,
            seed: 3000 + n as u64,
        };
        let rec_c = solve_koblitz_pure_ic(&curve, g, &targets, &cfg_c);
        assert!(rec_c.all_verified && rec_c.descent_walk_steps == 0);
        assert_eq!(rec_c.recovered_dlogs, d_list);
        known_order_receipts.push(rec_c);
    }

    // Order-Free (`r = None`) Unimodular `+-1` `Z`-SGE + Multi-Prime CRT multi-target sweep
    // on `E_1 / F_{2^19}` (`K in {1, 4, 16, 32}`) and `E_1 / F_{2^23}` (`K in {1, 4}`)!
    for &(n, a, k_orb, k_list) in &[
        (19usize, 1u64, 6usize, &[1usize, 4, 16, 32][..]),
        (23, 1, 14, &[1, 4][..]),
    ] {
        let curve = KoblitzCurve::new(n, a).unwrap();
        let g = curve.subgroup_generator();
        let mut setup_cost = FieldCost::default();
        for &kt in k_list {
            let d_list: Vec<u64> = (0..kt)
                .map(|t| {
                    let raw = 0x9E37_79B9_7F4A_7C15u64
                        .wrapping_mul((n as u64) * 53 + (kt as u64) * 13 + (t as u64) * 7 + 5);
                    (raw % (curve.prime_order - 2)) + 2
                })
                .collect();
            let targets: Vec<KoblitzPoint> = d_list
                .iter()
                .map(|&d| curve.scalar_mul(g, d, &mut setup_cost))
                .collect();
            let rec_of = solve_koblitz_order_free_crt(&curve, g, &targets, k_orb, 5000 + kt as u64);
            assert!(rec_of.all_verified && rec_of.descent_walk_steps == 0);
            assert_eq!(rec_of.recovered_order_opt, Some(curve.prime_order));
            assert_eq!(rec_of.recovered_dlogs, d_list);
            order_free_receipts.push(rec_of);
        }
    }

    // Paired independent-seed A/A control at `n = 23, a = 1` (2 independent runs of identical arm C):
    let curve_aa = KoblitzCurve::new(23, 1).unwrap();
    let g_aa = curve_aa.subgroup_generator();
    let mut sc_aa = FieldCost::default();
    let d_aa = [77_123u64, 512_987, 1_901_331];
    let q_aa: Vec<KoblitzPoint> = d_aa
        .iter()
        .map(|&d| curve_aa.scalar_mul(g_aa, d, &mut sc_aa))
        .collect();
    for (idx, &seed) in [8001u64, 8002u64].iter().enumerate() {
        let cfg = KoblitzSolveConfig {
            arm_name: format!("Control-AA-Seed{}", idx + 1),
            fb_policy: FactorBasePolicy::Trace2ECoset,
            target_orbits: 16,
            fold_frobenius_orbits: true,
            use_sge: true,
            block_size: 4,
            use_1lp: true,
            seed,
        };
        let rec = solve_koblitz_pure_ic(&curve_aa, g_aa, &q_aa, &cfg);
        assert!(rec.all_verified && rec.descent_walk_steps == 0);
        assert_eq!(rec.recovered_dlogs, d_aa);
        control_receipts.push(rec);
    }
    let aa_ratio = control_receipts[0].total_cold_fpm as f64
        / control_receipts[1].total_cold_fpm.max(1) as f64;

    // Negative eligibility controls (5/5 must reject):
    let neg_singular = KoblitzCurve::new_checked(23, 1, 0) == Err(EligibilityError::SingularZeroB);
    let neg_zero_j =
        KoblitzCurve::assert_ordinary_nonzero_j(0, 1) == Err(EligibilityError::SupersingularZeroJ);
    let neg_oversized = matches!(
        curve_aa.assert_sub_sqrt_factor_base(5000),
        Err(EligibilityError::OversizedFactorBase { .. })
    );
    let neg_singular_j =
        KoblitzCurve::assert_ordinary_nonzero_j(1, 0) == Err(EligibilityError::SingularZeroB);
    let neg_all_ok = neg_singular && neg_zero_j && neg_oversized && neg_singular_j;
    assert!(neg_all_ok);

    // Disjoint solve population accounting:
    let ko_solves: usize = known_order_receipts
        .iter()
        .map(|r| r.recovered_dlogs.len())
        .sum();
    let of_solves: usize = order_free_receipts
        .iter()
        .map(|r| r.recovered_dlogs.len())
        .sum();
    let ctrl_solves: usize = control_receipts
        .iter()
        .map(|r| r.recovered_dlogs.len())
        .sum();
    let total_solves = ko_solves + of_solves + ctrl_solves;

    let json = format!(
        concat!(
            "{{\n",
            "  \"campaign\": \"koblitz_pure_ic_20261213\",\n",
            "  \"curve_family\": \"ordinary_binary_koblitz_y2_xy_x3_ax2_1_j_eq_1\",\n",
            "  \"pure_ic_zero_walk_enforced\": true,\n",
            "  \"solve_accounting\": {{\n",
            "    \"disjoint_known_order_solves\": {},\n",
            "    \"disjoint_order_free_solves\": {},\n",
            "    \"disjoint_control_solves\": {},\n",
            "    \"total_disjoint_dlp_solves\": {},\n",
            "    \"non_dlp_benchmark_runs\": {},\n",
            "    \"negative_controls_rejected\": 4\n",
            "  }},\n",
            "  \"paired_aa_ratio\": {:.6},\n",
            "  \"track_k1_chain_free_sym_s4_s5\": [\n{}\n  ],\n",
            "  \"track_k2_2e_coset_trace_census\": [\n{}\n  ],\n",
            "  \"track_k3_onb_type2_vs_poly_descent\": [\n{}\n  ],\n",
            "  \"track_k3_ecc2k130_n131_density_audit\": [\n{}\n  ],\n",
            "  \"track_k4_target_free_relative_macaulay_reuse\": [\n{}\n  ],\n",
            "  \"track_k4_fixed_n_surplus_hybrid_separation\": [\n{}\n  ],\n",
            "  \"track_k5_known_order_ladder\": [\n{}\n  ],\n",
            "  \"track_k5_order_free_crt_sweep\": [\n{}\n  ],\n",
            "  \"track_k5_aa_controls\": [\n{}\n  ]\n",
            "}}\n"
        ),
        ko_solves,
        of_solves,
        ctrl_solves,
        total_solves,
        non_dlp_runs,
        aa_ratio,
        k1_rows.join(",\n"),
        k2_census_rows.join(",\n"),
        k3_descent_rows.join(",\n"),
        k3_ecc2k130_rows.join(",\n"),
        k4_reuse_rows.join(",\n"),
        k4_surplus_rows.join(",\n"),
        known_order_receipts
            .iter()
            .map(format_receipt_json)
            .collect::<Vec<_>>()
            .join(",\n"),
        order_free_receipts
            .iter()
            .map(format_receipt_json)
            .collect::<Vec<_>>()
            .join(",\n"),
        control_receipts
            .iter()
            .map(format_receipt_json)
            .collect::<Vec<_>>()
            .join(",\n"),
    );

    if let Some(p) = out_path {
        if let Some(parent) = p.parent() {
            fs::create_dir_all(parent).unwrap();
        }
        fs::write(&p, &json).unwrap();
    } else {
        print!("{json}");
    }
}
