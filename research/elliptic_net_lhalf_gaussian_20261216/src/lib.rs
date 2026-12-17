//! Lattice Gaussian sums of Appendix A (Zhang, 16 December 2026) and
//! Appendices F and G (Kiltz, 16 December 2026) for the elliptic-net
//! `L[1/2]` ECDLP algorithms.
//!
//! What is exact: the cosets, their minima and ties, the constants `R, u, v,
//! J, p0`, the Poisson data and the recursion structure.
//!
//! What is approximate: the tables and the sums, in `f64`. The papers' dyadic
//! error budget (`p0` fractional bits, error `2^{-t}`) is not implemented, so
//! this crate makes no accuracy guarantee beyond what its tests measure.
//!
//! What is absent: the Voronoi-cell closest-vector preprocessing (the cosets
//! are enumerated inside certified boxes), the interval-constraint filters of
//! Sections 8 and 9, and any connection to the elliptic-net sphere sums.

pub mod closest;
pub mod error;
pub mod linalg;
pub mod linear;
pub mod quad;
pub mod rat;
pub mod sections;

pub use error::{Error, Res};
pub use linear::{lattice_sum, lattice_sum_direct, params, Lattice, Report, Scheme, C};
pub use quad::{gram_matrix, theta, theta_direct, theta_with_t, Quad, QuadReport};

/// The names a caller needs.
pub mod prelude {
    pub use crate::closest::{closest, closest_blocks, Closest};
    pub use crate::error::{Error, Res};
    pub use crate::linalg::Mat;
    pub use crate::linear::{
        gauss, last_tables, lattice_sum, lattice_sum_direct, params, phase, tables_direct,
        with_stop_at, Lattice, Params, Report, Scheme, C,
    };
    pub use crate::quad::{
        child_direct, gram_matrix, theta, theta_direct, theta_with_t, Quad, QuadReport,
    };
    pub use crate::rat::Rat;
}
