//! Mechanism of the AP-chain m = 2 relation-matrix effect: difference set (H1), walk coefficients (H2),
//! row linkage (H3) — follow-up to isogeny-labs/crypto#8170. Zero dependencies.
//!
//! Protocol: `../../PROTOCOL.md`; seeds: `../../SEEDS.json` (both frozen before any statistic here was
//! measured). Every number this crate produces is an unverified assertion, `[pcc:unverified]`, until CI
//! signs a verdict. No `PCC-*` claim id is minted: no coordinate-input evaluator is built.
pub mod carrier;
pub mod diffset;
pub mod ec;
pub mod figure;
pub mod graph;
pub mod harvest;
pub mod json;
pub mod jsonparse;
pub mod linalg;
pub mod links;
pub mod run;
pub mod rng;
pub mod sha256;
pub mod stats;
