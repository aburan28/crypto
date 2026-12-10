//! Solver-free source for the complete-RCB weighted-selector experiment.
//!
//! This crate consumes the frozen `prime31.selector-relation/v1` object from
//! the historical selector study.  It parses the pinned EFD programs, rather
//! than transcribing their formulae, and provides native and Boolean lowerings
//! over the same instruction stream.  No SAT solver is linked or invoked.

pub mod arithmetic_dag;
pub mod boolean;
pub mod census;
pub mod controls;
pub mod elimination;
pub mod experiment;
pub mod factor_graph;
pub mod fixtures;
pub mod formula;
pub mod native;
pub mod seed;
pub mod topology;

pub use arithmetic_dag::{
    ArithmeticDag, ArithmeticDagOperationCounts, ArithmeticDagOrderSummary,
    ArithmeticDagStatistics, ArithmeticDagStructuralMeasurement, ArithmeticNodeKind,
    ARITHMETIC_DAG_SCHEMA,
};
pub use boolean::{
    RcbArithmeticCounts, RcbBooleanEncoding, RcbEncodingStatistics, RcbForbiddenCounters,
    RCB_ENCODING_SCHEMA,
};
pub use census::{
    run_prime31_static_census_summary, run_small_static_census, run_small_static_census_summary,
    Prime31StaticCensusSummary, SmallStaticCensusReport, SmallStaticCensusSummary,
    TopologyStaticRecord,
};
pub use elimination::{
    EliminationHeuristic, EliminationOrder, EliminationOrderSummary, FactorTableCostSummary,
    PrimalGraph, FACTOR_TABLE_OPERATION_PEAK_LOG2_CEILING,
};
pub use experiment::{
    run_arithmetic_dag_smoke, run_elimination_smoke, run_factor_graph_smoke,
    run_static_b4_sequential, run_structural_width_development, run_structural_width_holdout,
    ArithmeticDagSmokeReport, EliminationSmokeReport, FactorGraphSmokeReport, StaticB4Report,
    StructuralCircuitArithmetic, StructuralCircuitSummary, StructuralWidthCandidateRow,
    StructuralWidthComparison, StructuralWidthReport, StructuralWidthSplit,
};
pub use factor_graph::{
    BooleanFactor, BooleanFactorGraph, BooleanFactorGraphStatistics, BooleanFactorKind,
    BOOLEAN_FACTOR_GRAPH_SCHEMA,
};
pub use fixtures::{
    structural_fixture_control_witness, structural_fixture_relation,
    verify_structural_fixture_amendment, StructuralFixture, StructuralFixtureAudit,
};
pub use formula::{PinnedFormulae, Program, ProgramBackend};
pub use native::{evaluate_tree, ProjectivePoint};
pub use topology::{ordered_eight_leaf_trees, TopologyRecord, Tree};
