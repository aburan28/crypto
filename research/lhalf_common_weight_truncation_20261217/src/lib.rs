//! The leading constant of the elliptic-net `L[1/2]` ECDLP bound.
//!
//! Two questions, in the notation of Kiltz (2026), *ECDLP in L[1/2, 2]
//! Time*, Sections 1 and 2 and Appendices A, B, J.
//!
//! 1. [`cost`]: the bound evaluated with its hidden constants left explicit.
//!    At which bit length `n` of the group order does it fall below Pollard
//!    rho, `2^{n/2}`?
//! 2. [`tables`], [`span`]: the common-weight tables of Lemma A.1 (Zhang's
//!    Lemma 6.1). One Fourier frequency per table entry is what makes the
//!    digit cost `Y^2`; the table length is `H_d = floor(4 d B^2 / 3)`, a
//!    valence bound. [`least_degree`] computes the least `H` for which the
//!    weights exist, which says whether that length is real or pessimistic.
//!
//! Everything here is exact integer arithmetic modulo a 61-bit prime, with
//! independent oracles. Nothing here is a theorem about large `B`.

pub mod cost;
pub mod span;
pub mod tables;

pub use cost::{best_split, bound_of_split, Bound, Frequencies, Hidden, Parameters, Split};
pub use span::{least_degree, weights_exact, Outcome};
