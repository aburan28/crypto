#![allow(clippy::needless_range_loop, clippy::should_implement_trait, clippy::inherent_to_string, clippy::type_complexity)]
// Style lints allowed crate-wide: index loops mirror the matrix notation of the protocol; J::to_string is the serializer.
pub mod analysis;
pub mod diag;
pub mod ec;
pub mod figure;
pub mod json;
pub mod rho;
pub mod rows;
pub mod run;
pub mod sha256;
pub mod stats;
