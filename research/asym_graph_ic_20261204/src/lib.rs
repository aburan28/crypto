//! Verified components salvaged from the audited SqDH note (PR #6776).
//!
//! * `graph`  -- the deterministic short-cycle (low-diameter) partition lemma,
//!   the one oracle-independent idea (dense regime `E >= 4V` => `>= E/2` short
//!   cycles, cut `<= E/4` always).
//! * `ledger` -- the secp256k1 sampling-budget integer certificate.
//! * `bigint` -- a minimal unsigned big integer used by `ledger`.
//!
//! Nothing here claims a speedup or an ECDLP result; the weighted-contraction
//! oracle the asymmetric construction depends on remains uncharged and unsolved.

pub mod bigint;
pub mod graph;
pub mod ledger;
