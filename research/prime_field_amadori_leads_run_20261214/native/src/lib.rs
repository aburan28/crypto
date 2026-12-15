//! Shared native instrument code for the frozen Amadori lead protocols
//! `EXP-AMO-L1..L6` (`research/prime_field_amadori_leads_20261214/experiments/`).
//!
//! Everything here runs on the root crate's native arithmetic
//! (`prime_fast::{Fp64, FastCurve}`, `aps_single_relation`, `f4_fp`); this
//! module only adds the frozen seed streams of `SEED_MANIFEST.json`, an
//! operation ledger with the phases and primitives of `EXPERIMENTS.md` §0,
//! and the fixture checks the protocols require before any call.
#![forbid(unsafe_code)]

pub mod aps;
pub mod curve;
pub mod fixtures;
pub mod json;
pub mod ledger;
pub mod stream;

pub use json::{ledger_json, ops_json};

use std::time::{SystemTime, UNIX_EPOCH};

/// sha256 of the bytes, lowercase hex.
pub fn sha256_hex(bytes: &[u8]) -> String {
    use sha2::{Digest, Sha256};
    let mut h = Sha256::new();
    h.update(bytes);
    h.finalize().iter().map(|b| format!("{b:02x}")).collect()
}

pub fn utc_now() -> String {
    let secs = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0);
    let days = secs / 86_400;
    let rem = secs % 86_400;
    // Civil-from-days (Howard Hinnant's algorithm); valid for the Gregorian range.
    let z = days as i64 + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = if m <= 2 { y + 1 } else { y };
    format!(
        "{y:04}-{m:02}-{d:02}T{:02}:{:02}:{:02}Z",
        rem / 3600,
        (rem % 3600) / 60,
        rem % 60
    )
}

/// Deterministic Miller–Rabin, exact for `n < 3.3e24` with these bases.
pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for q in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n % q == 0 {
            return n == q;
        }
    }
    let mut d = n - 1;
    let mut s = 0;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    let pow = |mut b: u64, mut e: u64| -> u64 {
        let mut acc = 1u128;
        b %= n;
        let b = b as u128;
        let mut cur = b;
        let n128 = n as u128;
        while e > 0 {
            if e & 1 == 1 {
                acc = acc * cur % n128;
            }
            cur = cur * cur % n128;
            e >>= 1;
        }
        acc as u64
    };
    'outer: for a in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let mut x = pow(a, d);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 0..s - 1 {
            x = ((x as u128) * (x as u128) % (n as u128)) as u64;
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

/// Smallest quadratic non-residue `ν(p)` (frozen rule of EXP-AMO-L4).
pub fn smallest_non_residue(fp: &crypto_lib::cryptanalysis::prime_fast::Fp64) -> u64 {
    let p = fp.p;
    let mut z = 2u64;
    while fp.pow(fp.to_mont(z), (p - 1) / 2) != fp.neg(fp.one) {
        z += 1;
    }
    z
}

/// `x^e mod m` on `u128`.
pub fn pow_mod(mut x: u64, mut e: u64, m: u64) -> u64 {
    let mut acc = 1u128;
    x %= m;
    let mut cur = x as u128;
    let m128 = m as u128;
    while e > 0 {
        if e & 1 == 1 {
            acc = acc * cur % m128;
        }
        cur = cur * cur % m128;
        e >>= 1;
    }
    acc as u64
}

/// `a^{-1} mod m` for prime `m` (`a != 0`).
pub fn inv_mod(a: u64, m: u64) -> u64 {
    pow_mod(a, m - 2, m)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn primes_and_inverses() {
        assert!(is_prime(101) && is_prime(4_294_967_291) && is_prime(16_782_299));
        assert!(!is_prime(100) && !is_prime(1));
        assert_eq!(inv_mod(3, 7), 5);
    }

    #[test]
    fn manifest_master_seed_matches() {
        let got = sha256_hex(b"isogeny-labs/crypto/prime-field-amadori-leads/2026-12-14/v1");
        assert_eq!(
            got,
            "85b1e2a3c3a82d1bcacf901ddfda7e346677840ec9f37e8a4dc62ba2561db4f6"
        );
    }
}

/// Provenance block required by `EXPERIMENTS.md` §0 for every record:
/// source commit, source/protocol/seed-manifest hashes. `AMO_REPO_ROOT`
/// points at the worktree; `AMO_SOURCE_COMMIT` at the commit being run.
pub fn provenance(experiment_id: &str, protocol_path: &str) -> serde_json::Value {
    let root = std::env::var("AMO_REPO_ROOT").unwrap_or_default();
    let read = |rel: &str| std::fs::read(format!("{root}/{rel}")).ok();
    let hex_of = |b: Option<Vec<u8>>| b.map(|v| sha256_hex(&v));
    let mut files: Vec<std::path::PathBuf> = Vec::new();
    fn walk(dir: &std::path::Path, out: &mut Vec<std::path::PathBuf>) {
        let Ok(rd) = std::fs::read_dir(dir) else { return };
        for e in rd.flatten() {
            let path = e.path();
            if path.is_dir() {
                walk(&path, out);
            } else if path.extension().is_some_and(|x| x == "rs") {
                out.push(path);
            }
        }
    }
    walk(std::path::Path::new(&format!("{root}/research/prime_field_amadori_leads_run_20261214/native/src")), &mut files);
    files.sort();
    let mut combined: Vec<u8> = Vec::new();
    let mut per_file = serde_json::Map::new();
    for f in &files {
        let bytes = std::fs::read(f).unwrap_or_default();
        combined.extend_from_slice(&bytes);
        per_file.insert(
            f.to_string_lossy().replace(&format!("{root}/"), ""),
            serde_json::Value::String(sha256_hex(&bytes)),
        );
    }
    serde_json::json!({
        "schema": "prime-field-ecdlp-experiment-record/v1 (EXPERIMENTS.md §0)",
        "experiment_id": experiment_id,
        "source_commit": std::env::var("AMO_SOURCE_COMMIT").unwrap_or_else(|_| "unknown".into()),
        "source_sha256": hex_of(Some(combined)),
        "source_files": per_file,
        "protocol_path": protocol_path,
        "protocol_sha256": hex_of(read(protocol_path)),
        "seed_manifest_sha256": hex_of(read("research/prime_field_amadori_leads_20261214/SEED_MANIFEST.json")),
        "recorded_utc": utc_now(),
    })
}
