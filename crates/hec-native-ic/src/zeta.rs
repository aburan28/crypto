//! Stub zeta module for plane quartic port.
//!
//! The cryptanalysis version has a full L-polynomial implementation.
//! This is a minimal stub to allow compilation.

use num_bigint::BigUint;
use num_traits::Signed;

use crate::plane_quartic_full::HgError;

/// Report from L-polynomial computation.
#[derive(Clone, Debug)]
pub struct ZetaReport {
    pub poly: Vec<BigUint>,
    pub genus: usize,
    pub work: u64,
    pub point_counts: Vec<i64>,
    pub l_poly: Vec<BigUint>,
    pub jacobian_order: BigUint,
}

/// Compute L-polynomial from point counts (stub).
pub fn l_poly_from_counts(
    _q: &BigUint,
    _counts: &[i64],
) -> Result<Vec<BigUint>, HgError> {
    // Stub: return empty polynomial
    // Full implementation would compute the characteristic polynomial of Frobenius
    Ok(vec![])
}
