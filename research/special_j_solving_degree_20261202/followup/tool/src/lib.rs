//! Thin wrapper: the repository's own engines, included verbatim by path
//! (no copy, no edit), so this study measures with exactly the tested code.
#![allow(dead_code, unused_imports, clippy::all)]
pub mod cryptanalysis {
    #[path = "/home/user/crypto/src/cryptanalysis/f4_fp_tower.rs"]
    pub mod f4_fp_tower;
    #[path = "/home/user/crypto/src/cryptanalysis/hky_fp_tower.rs"]
    pub mod hky_fp_tower;
    /// Stub: f4_fp_tower names `sig_fp_tower::SigStep` only as an optional
    /// callback type; this study never sets it.
    pub mod sig_fp_tower {
        pub struct SigStep;
    }
}
