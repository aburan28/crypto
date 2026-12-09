//! Solver-free source for the complete-RCB weighted-selector experiment.
//!
//! This crate consumes the frozen `prime31.selector-relation/v1` object from
//! the historical selector study.  It parses the pinned EFD programs, rather
//! than transcribing their formulae, and provides native and Boolean lowerings
//! over the same instruction stream.  No SAT solver is linked or invoked.

pub mod boolean;
pub mod controls;
pub mod experiment;
pub mod formula;
pub mod native;
pub mod seed;
pub mod topology;

pub use boolean::{
    RcbArithmeticCounts, RcbBooleanEncoding, RcbEncodingStatistics, RcbForbiddenCounters,
    RCB_ENCODING_SCHEMA,
};
pub use experiment::{run_static_b4_sequential, StaticB4Report};
pub use formula::{PinnedFormulae, Program, ProgramBackend};
pub use native::{evaluate_tree, ProjectivePoint};
pub use topology::{ordered_eight_leaf_trees, TopologyRecord, Tree};
