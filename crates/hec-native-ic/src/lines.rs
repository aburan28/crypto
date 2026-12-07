//! Line model trait for plane quartic IC integration.
//!
//! Stub module to allow compilation of plane_quartic_full.

use crate::poly::Poly;
use crate::fp::Fp;
use crate::plane_quartic_full::PlaceKey;

pub trait LineModel {
    fn y_exponent(&self) -> u32;
    fn rhs(&self) -> &Poly;
    fn rhs_degree(&self) -> usize;
    fn line_norm(&self, l: &Poly) -> Poly;
    fn ramified_over(&self, pi: &Poly) -> bool;
    fn line_place_r(&self, pi: &Poly, l: &Poly) -> Poly;
    fn polar_place(&self) -> Option<PlaceKey>;
    fn polar_coefficient(&self, norm_degree: usize) -> i64;
}
