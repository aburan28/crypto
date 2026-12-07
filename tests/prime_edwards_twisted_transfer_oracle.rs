//! Exhaustive independent oracle for one normalized twisted-Edwards cover fixture.
//!
//! The independent Picard arithmetic and divisor maps are completed before
//! production objects are constructed. This frozen F7 fixture is not a
//! family-wide theorem, catalog promotion, subgroup certificate, scaling
//! result, solver, or computational-advantage claim.

const P: u8 = 7;
const CURVE_COEFFICIENTS: &[u8] = &[1, 0, 5, 0, 0, 0, 1];
const TARGET_A: u8 = 5;
const TARGET_B: u8 = 1;
const COVER_SHIFT: u8 = 0;
const EXTENSION_NON_SQUARE: u8 = 3;
const EXPECTED_SOURCE_FQ_POINTS: usize = 10;
const EXPECTED_SOURCE_FQ2_POINTS: usize = 58;
const EXPECTED_JACOBIAN_ORDER: usize = 72;
const EXPECTED_TARGET_ORDER: usize = 12;
const EXPECTED_PRINCIPAL_ZERO_DIVISORS: Option<usize> = Some(2_581);
const EXPECTED_SUPPORT_COUNTERS: Option<(usize, usize, usize, usize)> = Some((22, 6, 645, 645));
const MONTGOMERY_MODEL: Option<(u8, u8)> = Some((3, 1));
const TWISTED_EDWARDS_MODEL: Option<(u8, u8)> = Some((5, 1));
const SCALED_EDWARDS_MODEL: Option<(u8, u8)> = None;
const COMPANION_EXPECTATION: Option<([u8; 4], [u8; 3], usize, u8)> = None;

#[path = "common/prime_split_sextic_oracle.rs"]
mod prime_split_sextic_oracle;
