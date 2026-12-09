pub mod algebra;
pub mod circuit;
pub mod ir;

pub use algebra::{AffinePoint, Curve};
pub use circuit::{
    validate_dimacs, ArithmeticCounts, BooleanEncoding, EncodingStatistics, ForbiddenCounters,
    SelectorWitness,
};
pub use ir::{RelationSpec, RELATION_SCHEMA, SLOTS};
