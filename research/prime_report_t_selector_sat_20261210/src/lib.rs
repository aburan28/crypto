//! Exact source for the two-selector `Report_T` discriminator.
//!
//! Candidate emitters consume only the public typed query.  The explicit
//! Cartesian scan is kept in `truth` for independent controls and is never
//! called by formula construction.

pub mod emitter;
pub mod fixture;
pub mod ir;
pub mod mersenne;
pub mod mutations;
pub mod runner;
pub mod scorer;

pub use emitter::{
    blocking_assertion, emit_incremental_base, emit_query, ArithmeticStyle, Backend, EmittedQuery,
    MuxStyle, Rewrite,
};
pub use fixture::{load_f8191_seed0_fixture, toy_control_spec, F8191_CENSUS_DECOMPRESSED_SHA256};
pub use ir::{homogeneous_matches, truth_pairs, PublicPoint, ReportTSpec};
pub use mutations::{run_mutation_controls, MutationControl, MutationReport};
pub use runner::{enumerate_models, EnumerationResult, ResourceUsage};
pub use scorer::{score_rewrite_product, RewriteScore, RewriteScoreReport, StructuralMetrics};
