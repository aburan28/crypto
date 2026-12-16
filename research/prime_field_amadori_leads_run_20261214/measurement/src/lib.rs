//! Independent measurement layer for the frozen Amadori lead protocols
//! L1-L6 (crypto PR #8328 follow-up).
//!
//! Two tools live here:
//!
//! - `amo_replay`   — replays 100% of the accepted scalars/tuples/sets in the
//!   run's raw records with an independent implementation of the arithmetic
//!   and the protocol semantics, and re-derives the oracles.
//! - `amo_metrics`  — generates the iteration-2 `metrics.json` beside each
//!   run, from the raw records, the replay receipts and the git/session
//!   evidence, with the six field groups of the iteration-2 plan. Nulls stay
//!   null: a field that no record carries is reported as missing, never
//!   invented.

pub mod curve;
pub mod fp;
pub mod metrics;
pub mod records;
pub mod replay;