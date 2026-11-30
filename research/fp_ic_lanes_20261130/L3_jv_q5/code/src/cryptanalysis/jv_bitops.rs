// Stub of src/cryptanalysis/jv_bitops.rs: bit-operation accounting disabled.
// The F_p multiplication counters (Fp5::muls, F4 field_ops) are unaffected.
#[derive(Clone, Copy)]
pub enum Kind { FieldInv, FieldMul, FieldAdd, WordOp }
pub fn enabled() -> bool { false }
pub fn words(_n: u64) {}
pub fn probes(_n: u64, _w: u64) {}
pub fn row_ops(_n: u64) {}
pub fn charge(_k: Kind, _n: u64) {}
pub fn sort_cost(_n: usize) -> u64 { 0 }
