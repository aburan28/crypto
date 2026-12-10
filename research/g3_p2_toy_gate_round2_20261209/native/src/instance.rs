//! The frozen round-2 toy instance: the lab's p = 47 affine-(2,2,2) example.
//!
//! Provenance (all values P1-verified in
//! `research/g3_affine_isogeny_points_20261202/data/verify_p47.json`,
//! independently recomputed there in pure Python from the published model):
//!
//! - Source study: `research/g3_affine_isogeny_20261123/RESULTS.md`
//!   ("Example [comp] (p = 47, ..., kernel 0, label Jacobian, #J(F_47) = 90523
//!   (prime))"), quartic re-listed in
//!   `research/g3_affine_isogeny_points_20261202/src/verify_p47.py` (X_TERMS).
//! - C: y^2 = f(x), f = x^7 + 16x^6 + 38x^5 + 29x^4 + 5x^3 + 21x^2 + 20x + 33
//!   over F_47 (monic irreducible septic; Frobenius a 7-cycle on the
//!   Weierstrass points).
//! - Kernel: the affine (2,2,2) kernel "0" of that study, label "Jacobian":
//!   B = J(C)/K is a plane-quartic Jacobian over F_47 (not a twist).
//! - X: the descended plane quartic (model-builder chain: theta nulls ->
//!   Aronhold set -> Frobenius label action -> Hilbert-90 descent),
//!   #X(F_47^k) = 41, 2267, 103469 (k = 1, 2, 3), P_X = P_J, and
//!   #Jac(X)(F_47) = #J(F_47) = 90523 (prime).
//!
//! Round 2 (this crate) consumes these as fixed public data and rebuilds the
//! counting/zeta chain natively; the kernel, the evaluation map and the gate
//! T1-T6 are built on top in later increments.

use crate::count::QuarticTerms;

pub const P: u64 = 47;

/// f, little-endian: f(x) = 33 + 20x + 21x^2 + 5x^3 + 29x^4 + 38x^5 + 16x^6 + x^7.
pub const C_F: [u64; 8] = [33, 20, 21, 5, 29, 38, 16, 1];

/// X, monomial coefficients (i,j,l) of x^i y^j z^l, from RESULTS.md:
/// z^4 + 32 y z^3 + 21 y^2 z^2 + 10 y^3 z + 8 y^4 + 42 x z^3 + 24 x y z^2
/// + 22 x y^2 z + 25 x y^3 + 6 x^2 z^2 + 14 x^2 y z + 5 x^2 y^2 + 31 x^3 z
/// + 41 x^3 y + 42 x^4 = 0 over F_47.
pub fn x_terms() -> QuarticTerms {
    vec![
        ((0, 0, 4), 1),
        ((0, 1, 3), 32),
        ((0, 2, 2), 21),
        ((0, 3, 1), 10),
        ((0, 4, 0), 8),
        ((1, 0, 3), 42),
        ((1, 1, 2), 24),
        ((1, 2, 1), 22),
        ((1, 3, 0), 25),
        ((2, 0, 2), 6),
        ((2, 1, 1), 14),
        ((2, 2, 0), 5),
        ((3, 0, 1), 31),
        ((3, 1, 0), 41),
        ((4, 0, 0), 42),
    ]
}

/// Frozen P1 expected values (verify_p47.json, all checks true there):
/// #C(F_47^k) = #X(F_47^k) = 41, 2267, 103469; #J(F_47) = #Jac(X)(F_47) =
/// 90523 (prime); s = [7, -57, 355]; e = [7, 53, 375];
/// L = [1, -7, 53, -375, 2491, -15463, 103823].
pub const EXPECTED_COUNTS: [u64; 3] = [41, 2267, 103469];
pub const EXPECTED_J_ORDER: i128 = 90523;
pub const EXPECTED_L: [i128; 7] = [1, -7, 53, -375, 2491, -15463, 103823];
