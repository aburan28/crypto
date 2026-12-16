//! # crypto-lib — a comprehensive educational cryptography library
//!
//! Implemented-from-scratch algorithms across all major cryptographic families:
//!
//! | Module         | Algorithms                                              |
//! |----------------|---------------------------------------------------------|
//! | `ecc`          | secp256k1/P-256/SM2/GOST-3410-2012 field ops, ECDSA, ECDH, SM2 sig/enc, GOST sig |
//! | `symmetric`    | AES, ChaCha20-Poly1305, Serpent, Threefish, SM4, Kuznyechik, GOST Magma |
//! | `asymmetric`   | RSA (keygen/enc/sig, CRT-CT), Paillier + ElGamal + EC-ElGamal HE |
//! | `benchfmt`     | Go benchmark format reader/writer + `testing.B`-style harness |
//! | `hash`         | SHA-256, SHA-3 (Keccak), BLAKE3, SM3, Streebog          |
//! | `kdf`          | HKDF-SHA256, PBKDF2-HMAC-SHA256                         |
//! | `pqc`          | Simplified Kyber/ML-KEM and binary-Goppa McEliece       |
//! | `keys`         | Unified key management                                  |
//! | `cryptanalysis`| LLL/BKZ + HNP + multi-key-HNP + ρ-variants + Bleichenbacher + Smart + corpus-sweep |
//! | `isogeny`      | CM theory, class groups, Vélu's formulas, isogeny graphs/volcanoes, secp256k1 case study |
//! | `ecc_safety`   | ECDH/ECDSA curve-parameter safety auditor               |
//! | `utils`        | Modular arithmetic, randomness, encoding                |
//! | `zk`           | Schnorr ZKP, Pedersen commitments, Chaum-Pedersen, Merkle tree |

// Lets source shared with the standalone tools (which name this crate
// `crypto_lib`) compile inside it: `ic_framework::genroot` includes the
// generalized root-finder's solver.
extern crate self as crypto_lib;

pub mod asymmetric;
pub mod benchfmt;
pub mod binary_ecc;
pub mod bls12_381;
pub mod build_provenance;
pub mod cryptanalysis;
pub mod cryptopals;
pub mod ct_bignum;
pub mod ecc;
pub mod ecc_safety;
pub mod encoding;
pub mod gcd;
pub mod hash;
pub mod isogeny;
pub mod kdf;
pub mod keys;
pub mod ml_dataset;
pub mod pqc;
pub mod prime_ecc;
pub mod prime_hyperelliptic;
pub mod store;
pub mod symmetric;
pub mod tls13;
pub mod torsionguard;
pub mod utils;
pub mod visualize;
pub mod zk;

#[cfg(test)]
mod test_process;

// Full original Root module declarations above are preserved byte-for-byte.
#[path = "../workers/full-root-qualified-tree-v1.rs"]
mod full_root_qualification;
fn main() -> std::result::Result<(), Box<dyn std::error::Error>> { full_root_qualification::run() }
