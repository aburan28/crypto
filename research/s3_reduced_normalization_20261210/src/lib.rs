//! Reduced-S₃ normalization for the Kummer m=2 tower over F₁₇ and the
//! re-measured D_sol.
//!
//! Fixes the broken S₃ measurement of PR #7622 (`research/l1_a4_20261209/
//! toy_macaulay_tower.py`, branch `research/iteration-10-20261209`): the
//! elimination form `f_elim` carries the extra double-diagonal component
//! `(x₂−x₁)²` beyond the reduced S₃, and the script's rank function
//! overcounts at saturation. This crate
//!
//! 1. verifies the reduced-S₃ normalization
//!       f_red = (a − e₂)² − 4·e₁·(e₃ + b)
//!    by an F₁₇ zero test (valid triples P₃ = −(P₁+P₂) via the crate's own
//!    group law; invalid triples certified by the quadratic-root argument),
//! 2. verifies the exact identity f_elim = (x₂−x₁)²·f_red exhaustively,
//! 3. re-measures the evaluation-rank profile on the frozen script's grid
//!    (μ_K × μ_K, K = 2^t, p = 17, same instances, same threshold rank = K²)
//!    with a correct mod-p rank, reproducing the frozen (buggy) curves to pin
//!    the diagnosis.
//!
//! All numbers are toy tier and tagged `[pcc:unverified]`. See NOTES.md and
//! RESULTS.md in this directory.

pub mod curve;
pub mod f17;
pub mod json;
pub mod measure;
pub mod rank;
pub mod s3;
pub mod sha256;
pub mod zerotest;
