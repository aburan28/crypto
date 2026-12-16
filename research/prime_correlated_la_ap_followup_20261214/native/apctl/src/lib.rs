//! Controls for the `ap_chain` m = 2 relation-matrix deviation reported by isogeny-labs/crypto#8148.
//!
//! Protocol: `../../PROTOCOL.md`; seeds: `../../SEEDS.json` (both frozen before any statistic here was
//! measured). Every number this crate produces is an unverified assertion, `[pcc:unverified]`, until CI
//! signs a verdict. No `PCC-*` claim id is minted: no coordinate-input evaluator is built.
pub mod diag;
pub mod ec;
pub mod figure;
pub mod graph;
pub mod harvest;
pub mod json;
pub mod linalg;
pub mod rho;
pub mod rng;
pub mod run;
pub mod sha256;
pub mod stats;
