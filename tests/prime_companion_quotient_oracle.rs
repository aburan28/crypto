//! Exhaustive independent Picard-class oracle for both quotients of one
//! nontrivially shifted F5 bielliptic cover.
//!
//! The independent class enumeration, principal-divisor group table, two
//! deck actions, target laws and transfer identities complete before any
//! production object is constructed. This one fixture is not a family-wide
//! theorem, subgroup certificate, scaling result, solver, or
//! computational-advantage claim.

const P: u8 = 5;
const CURVE_COEFFICIENTS: &[u8] = &[4, 0, 2, 0, 4, 0, 1];
const TARGET_A: u8 = 0;
const TARGET_B: u8 = 2;
const COVER_SHIFT: u8 = 3;
const EXTENSION_NON_SQUARE: u8 = 2;
const EXPECTED_SOURCE_FQ_POINTS: usize = 10;
const EXPECTED_SOURCE_FQ2_POINTS: usize = 30;
const EXPECTED_JACOBIAN_ORDER: usize = 60;
const EXPECTED_TARGET_ORDER: usize = 6;
const EXPECTED_PRINCIPAL_ZERO_DIVISORS: Option<usize> = Some(737);
const EXPECTED_SUPPORT_COUNTERS: Option<(usize, usize, usize, usize)> = Some((10, 6, 633, 633));
const MONTGOMERY_MODEL: Option<(u8, u8)> = None;
const TWISTED_EDWARDS_MODEL: Option<(u8, u8)> = None;
const SCALED_EDWARDS_MODEL: Option<(u8, u8)> = None;
// (G coefficients, E2 [a2,a4,a6], #E2(F5), rational Weierstrass root
// selected by the production odd-chart backend).
const COMPANION_EXPECTATION: Option<([u8; 4], [u8; 3], usize, u8)> =
    Some(([4, 2, 4, 1], [2, 1, 1], 10, 2));

#[path = "common/prime_split_sextic_oracle.rs"]
mod prime_split_sextic_oracle;
