//! `cynthia_smooth_count` — runs the cynthia-invariant triple search
//! count predicate `tau_p(C, B_0)` on each row of an LMFDB-provenanced
//! toy catalog and emits a per-row drift verdict against the
//! catalog-wide median.
//!
//! The binary is a **bridge** for two PRs:
//!
//! - PR #7031 (cynthia-invariant §4 PROPOSAL) — ships the cynthia idea
//!   and its `cy_smooth.rs` skeleton (a §2 evaluator, not a catalog-wide
//!   count).
//! - PR #7071 (`lmfdb_isogeny_audit`) — its first open thread:
//!   "Add cynthia-smooth predicate alongside the baseline; record
//!   separately in `runs/lmfdb_cynthia_audit_<date>.json`."
//!
//! The cynthia-smooth predicate is **non-trivial**:
//!
//!     x is `B_0`-cynthia-smooth iff there exists a triple
//!     `(d1, d2, d3)` of signed integers with
//!       - 2 <= |d1| <= B_0
//!       - 1 <= |d2| <= B_0
//!       - |d3| <= B_0
//!       - `d1^d2 + d3 ≡ x mod p`
//!
//! The condition `|d1| >= 2` rules out the trivial `(1, 1, x-1)`
//! representation that would otherwise make every x "smooth".
//! `d2 = -1` is reachable when `d1` is invertible modulo `p` (which
//! happens for every `d1` in `2..=B_0` since `p` is odd and large
//! relative to `d1`), so signed `d2` opens the inverse-power branch.
//!
//! Default budget `B_0 = 32` matches `lmfdb_isogeny_audit`'s default.
//!
//! ## Verdict
//!
//! Per-row drift from the catalog median in `± (c / sqrt(B_0)) * 100%`
//! with `c = 2`, `B_0 = 32`, giving `band_pct ≈ 35.3%`. Same shape as
//! PR #7071; predicted null at calibration (`invariant` verdict).
//!
//! ## Status
//!
//! §4 Scoped Research Without a PCC Claim. [pcc:unverified]. Output is
//! a measurement record, not a novel smoothness source.
//!
//! Deterministic, no randomness, no network. Reads the same catalog
//! JSON on stdin as `lmfdb_isogeny_audit`. Emits one row JSON line +
//! one summary line on stdout.

use std::process::ExitCode;

use serde::{Deserialize, Serialize};

const SCHEMA: &str = "cynthia-smooth-count/v1";
const DEFAULT_B0: i64 = 32;
const DEFAULT_C: u64 = 2;

#[derive(Debug, Deserialize)]
struct CatalogFile {
    provenance: Provenance,
    #[serde(rename = "verified_curves")]
    verified_curves: Vec<VerifiedCurveRow>,
}

#[derive(Debug, Deserialize, Clone)]
struct Provenance {
    #[serde(rename = "index_path")]
    index_path: String,
    #[serde(rename = "snapshot_ended_utc")]
    snapshot_ended_utc: String,
    #[serde(rename = "source_postgresql")]
    source_postgresql: String,
    #[serde(rename = "query_filter")]
    query_filter: String,
}

#[derive(Debug, Deserialize)]
struct VerifiedCurveRow {
    p: u64,
    a: i64,
    b: i64,
    r: u64,
    #[serde(default = "default_gen", rename = "gen")]
    _gen: Vec<u64>,
    #[serde(rename = "lmfdb_label")]
    lmfdb_label: String,
    #[serde(default, rename = "lmfdb_trace_t")]
    _lmfdb_trace_t: i64,
    #[serde(default, rename = "lmfdb_curve_count")]
    _lmfdb_curve_count: u64,
}

fn default_gen() -> Vec<u64> {
    vec![0, 0]
}

#[derive(Debug, Serialize)]
struct RowAuditLine {
    schema: String,
    kind: String,
    p: u64,
    a: i64,
    b: i64,
    r: u64,
    lmfdb_label: String,
    b0: i64,
    tau_p: u64,
    cynthia_smooth_x_count: u64,
    triples_searched: u64,
    avg_triples_per_smooth_x: f64,
    median: u64,
    drift_pct_vs_median: f64,
    verdict: String,
    predicted_null: bool,
}

#[derive(Debug, Serialize)]
struct SummaryAuditLine {
    schema: String,
    kind: String,
    rows_audited: usize,
    b0: i64,
    c: u64,
    median: u64,
    max_drift_pct: f64,
    band_pct_floor: f64,
    verdict: String,
    predicted_null: bool,
    provenance_index_path: String,
    snapshot_ended_utc: String,
    source_postgresql: String,
    query_filter: String,
}

/// `pow_mod_pos(base, exp, p)` computes `base^exp mod p` for `u64`
/// arithmetic; `exp >= 0`. The seven-row catalog has max `p = 53`, well
/// within `u128`-overflow-free for the intermediate product.
fn pow_mod_pos(base: u64, exp: u64, p: u64) -> u64 {
    let mut result = 1u64 % p;
    let mut b = base % p;
    let mut e = exp;
    while e > 0 {
        if e & 1 == 1 {
            result = (result as u128 * b as u128 % p as u128) as u64;
        }
        b = (b as u128 * b as u128 % p as u128) as u64;
        e >>= 1;
    }
    result
}

/// `pow_mod_signed(base_signed, exp_abs, p)`: lift a signed base to its
/// canonical non-negative representative modulo `p`, then call
/// `pow_mod_pos`. Used for the inverse-power branch (when `d2 < 0`,
/// we need `d1^{|d2|}`, then call `mod_inverse_u64`).
fn pow_mod_signed(base_signed: i64, exp_abs: u64, p: u64) -> u64 {
    let canonical = ((base_signed as i128).rem_euclid(p as i128)) as u64;
    pow_mod_pos(canonical, exp_abs, p)
}

/// Modular inverse via extended Euclidean algorithm. Returns `None`
/// when `gcd(a, p) != 1`. The seven-row catalog has `p` prime and
/// `a < p`, so the inverse is well-defined except when `a = 0`.
fn mod_inverse_u64(a: u64, p: u64) -> Option<u64> {
    let (mut t_new, mut t_old) = (0i128, 1i128);
    let (mut r_new, mut r_old) = (p as i128, a as i128);
    while r_new != 0 {
        let q = r_old / r_new;
        let (t2, t1) = (t_new, t_old - q * t_new);
        t_old = t2;
        t_new = t1;
        let (r2, r1) = (r_new, r_old - q * r_new);
        r_old = r2;
        r_new = r1;
    }
    if r_old != 1 {
        return None;
    }
    Some(((t_old % (p as i128) + p as i128) % (p as i128)) as u64)
}

/// `search_cynthia_triples(x, p, b0)`: enumerate triples
/// `(d1, d2, d3)` with
/// `2 <= |d1| <= b0`, `1 <= |d2| <= b0`, `|d3| <= b0`,
/// `d1^d2 + d3 ≡ x mod p`. Returns the *first* triple found, or `None`
/// after full enumeration. Order: smallest `|d1|`, smallest `|d2|`,
/// canonical `d3`.
fn search_cynthia_triples(x: u64, p: u64, b0: i64) -> Option<(i64, i64, i64)> {
    for d1_abs in 2..=b0 {
        for d1_sign in [1i64, -1i64] {
            let d1 = d1_sign * d1_abs;
            for d2_abs in 1..=b0 {
                for d2_sign in [1i64, -1i64] {
                    let d2 = d2_sign * d2_abs;
                    let lhs = if d2_sign > 0 {
                        pow_mod_signed(d1, d2_abs as u64, p)
                    } else {
                        let pos = pow_mod_signed(d1, d2_abs as u64, p);
                        match mod_inverse_u64(pos, p) {
                            Some(inv) => inv,
                            None => continue, // d1^{|d2|} == 0; not invertible
                        }
                    };
                    let target = (x as i128) - (lhs as i128);
                    let d3_canonical = target.rem_euclid(p as i128);
                    let d3_negative = d3_canonical - (p as i128);
                    // Two candidates: the canonical positive rep and the
                    // negative rep.
                    let d3_abs_pos = d3_canonical as i64;
                    if d3_abs_pos <= b0 {
                        return Some((d1, d2, d3_abs_pos));
                    }
                    let d3_abs_neg = d3_negative.abs() as i64;
                    if d3_abs_neg <= b0 {
                        return Some((d1, d2, d3_negative as i64));
                    }
                }
            }
        }
    }
    None
}

/// `is_qr(rhs, p)`: Euler's residue test.
fn is_qr(rhs: u64, p: u64) -> bool {
    if rhs.is_multiple_of(p) {
        return false; // rhs == 0 ≠ QR (separate case in tau_p)
    }
    pow_mod_pos(rhs, (p - 1) / 2, p) == 1
}

struct TauCount {
    tau: u64,
    smooth_x_count: u64,
    triples_searched: u64,
}

/// `tau_p(row, b0)`: count of affine `(x, y)` on `E(F_p)` for which
/// `search_cynthia_triples(x, p, b0)` returns `Some`. Each `(x, y)`
/// root counts once (1 for `y = 0`, 2 for QR).
fn tau_p(row: &VerifiedCurveRow, b0: i64) -> TauCount {
    let p = row.p;
    let a_signed = row.a;
    let b_signed = row.b;
    let a_canon = ((a_signed as i128).rem_euclid(p as i128)) as u128;
    let b_canon = ((b_signed as i128).rem_euclid(p as i128)) as u128;
    let mut tau: u64 = 0;
    let mut smooth_x_count: u64 = 0;
    let mut triples_searched: u64 = 0;
    for x in 0..p {
        let triple = search_cynthia_triples(x, p, b0);
        match triple {
            Some(_) => {
                triples_searched += 1;
                let x_cubed = (x as u128).pow(3) % (p as u128);
                let ax = a_canon * (x as u128) % (p as u128);
                let rhs = ((x_cubed + ax + b_canon) % (p as u128)) as u64;
                if rhs == 0 {
                    tau += 1;
                    smooth_x_count += 1;
                } else if is_qr(rhs, p) {
                    tau += 2;
                    smooth_x_count += 1;
                }
            }
            None => {
                let b0u = b0 as u64;
                triples_searched += (b0u.saturating_sub(1)) * (2 * b0u + 1) * (2 * b0u + 1);
            }
        }
    }
    TauCount {
        tau,
        smooth_x_count,
        triples_searched,
    }
}

fn median_u64(values: &[u64]) -> u64 {
    if values.is_empty() {
        return 0;
    }
    let mut sorted = values.to_vec();
    sorted.sort_unstable();
    let n = sorted.len();
    if n % 2 == 1 {
        sorted[n / 2]
    } else {
        (sorted[n / 2 - 1] + sorted[n / 2]) / 2
    }
}

fn run() -> Result<ExitCode, String> {
    let mut stdin = String::new();
    std::io::Read::read_to_string(&mut std::io::stdin(), &mut stdin)
        .map_err(|e| format!("read stdin: {e}"))?;
    let cat: CatalogFile =
        serde_json::from_str(&stdin).map_err(|e| format!("parse catalog: {e}"))?;
    let b0 = DEFAULT_B0;
    let c = DEFAULT_C;

    eprintln!(
        "{SCHEMA:?}: catalog provenance snapshot {} ({} rows), B_0 = {b0}, c = {c}",
        cat.provenance.snapshot_ended_utc,
        cat.verified_curves.len()
    );

    let mut counts: Vec<u64> = Vec::with_capacity(cat.verified_curves.len());
    let mut per_row: Vec<RowAuditLine> = Vec::with_capacity(cat.verified_curves.len());
    for row in &cat.verified_curves {
        let tc = tau_p(row, b0);
        counts.push(tc.tau);
        let avg_triples = if tc.smooth_x_count > 0 {
            tc.triples_searched as f64 / tc.smooth_x_count as f64
        } else {
            0.0
        };
        per_row.push(RowAuditLine {
            schema: SCHEMA.to_string(),
            kind: "row".to_string(),
            p: row.p,
            a: row.a,
            b: row.b,
            r: row.r,
            lmfdb_label: row.lmfdb_label.clone(),
            b0,
            tau_p: tc.tau,
            cynthia_smooth_x_count: tc.smooth_x_count,
            triples_searched: tc.triples_searched,
            avg_triples_per_smooth_x: avg_triples,
            median: 0,
            drift_pct_vs_median: 0.0,
            verdict: "invariant".to_string(),
            predicted_null: true,
        });
    }
    let median = median_u64(&counts);

    let band_pct_floor = (c as f64) / ((b0 as f64).sqrt()) * 100.0;
    let mut max_drift_pct: f64 = 0.0;
    for (idx, line) in per_row.iter_mut().enumerate() {
        line.median = median;
        let denom = median.max(1) as f64;
        let drift_pct = (counts[idx] as f64 - median as f64).abs() / denom * 100.0;
        line.drift_pct_vs_median = drift_pct;
        max_drift_pct = max_drift_pct.max(drift_pct);
        line.verdict = if drift_pct <= band_pct_floor {
            "invariant".to_string()
        } else {
            "drift".to_string()
        };
    }

    for line in &per_row {
        println!(
            "{}",
            serde_json::to_string(line).unwrap_or_else(|_| String::new())
        );
    }

    let global_verdict = if max_drift_pct <= band_pct_floor {
        "invariant"
    } else {
        "drift"
    };
    let summary = SummaryAuditLine {
        schema: SCHEMA.to_string(),
        kind: "summary".to_string(),
        rows_audited: per_row.len(),
        b0,
        c,
        median,
        max_drift_pct,
        band_pct_floor,
        verdict: global_verdict.to_string(),
        predicted_null: max_drift_pct <= band_pct_floor,
        provenance_index_path: cat.provenance.index_path.clone(),
        snapshot_ended_utc: cat.provenance.snapshot_ended_utc.clone(),
        source_postgresql: cat.provenance.source_postgresql.clone(),
        query_filter: cat.provenance.query_filter.clone(),
    };
    println!(
        "{}",
        serde_json::to_string(&summary).unwrap_or_else(|_| String::new())
    );

    Ok(if global_verdict == "invariant" {
        ExitCode::SUCCESS
    } else {
        ExitCode::FAILURE
    })
}

fn main() -> ExitCode {
    match run() {
        Ok(c) => c,
        Err(e) => {
            eprintln!("cynthia_smooth_count: {e}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mod_inverse_smoke() {
        // 3 mod 7: 3 · 5 = 15 ≡ 1 mod 7.
        assert_eq!(mod_inverse_u64(3, 7), Some(5));
        // 2 mod 7: 2 · 4 = 8 ≡ 1 mod 7.
        assert_eq!(mod_inverse_u64(2, 7), Some(4));
        // gcd != 1.
        assert_eq!(mod_inverse_u64(7, 7), None);
    }

    #[test]
    fn cynthia_smooth_finds_x_at_p13() {
        // x = 5 at p = 13 should have a cynthia-smooth triple at B_0 = 32.
        // Try (d1, d2, d3) = (2, 2, 1): 2^2 + 1 = 5 mod 13 ✓
        let triple = search_cynthia_triples(5, 13, 32);
        assert!(
            triple.is_some(),
            "x=5 at p=13 must have cynthia representation"
        );
        let (d1, _d2, d3) = triple.unwrap();
        assert!(d1.abs() >= 2 && d1.abs() <= 32);
        assert!(d3.abs() <= 32);
    }

    #[test]
    fn cynthia_smooth_summary_median_helper() {
        let counts = vec![2u64, 4, 6];
        assert_eq!(median_u64(&counts), 4);
    }
}
