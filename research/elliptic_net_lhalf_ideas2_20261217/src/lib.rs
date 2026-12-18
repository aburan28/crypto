//! Finite checks behind `IDEAS.md`, the second ranked idea list for the
//! elliptic-net `L[1/2]` ECDLP line (Zhang, Hexagon `2612.02490v1`).
//!
//! The statements that are exact are checked in exact arithmetic (rationals
//! on 128-bit integers, through the two sibling crates). `f64` appears only in
//! [`gap`], a diagnostic of Appendix A. Nothing here is an ECDLP claim, a
//! speedup claim or a `PCC-*` claim.

#![forbid(unsafe_code)]

pub mod digits;
pub mod gap;
// The exact Sections 3 and 4 port, included by path so that no code is
// copied. It is left out of this crate's own unit-test build, where
// `cfg(test)` would also compile the port's tests.
#[cfg(not(test))]
#[path = "../../../src/cryptanalysis/elliptic_net_lhalf.rs"]
pub mod port;
pub mod weights;
/// Needs the port, so it is gated the same way.
#[cfg(not(test))]
pub mod witness;
