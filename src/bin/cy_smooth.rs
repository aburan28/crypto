//! `cy_smooth` — the §2 executable evaluator for the cynthia-invariant
//! smoothness probe (see the proposal `research/minmax_m3_smoothness_survey_20261206/PROPOSAL.md`).
//!
//! Status: skeleton. No PCC-* claim; the harness is the load-bearing next
//! step named in PROPOSAL.md §8 / item 1 of FOLLOWUP.md. The predicate
//! itself is a stub that returns `None`, matching the predicted null at the
//! calibration step (§4 of PROPOSAL.md) — the next session replaces the
//! stub with the actual Frobenius-eigen check and re-records the unit
//! test.
//!
//! This binary mirrors the structure of `src/bin/backlog_check_aux2t.rs`:
//! - one deterministic input shape (JSON via stdin or CLI args);
//! - one deterministic verdict line on stdout;
//! - one §2 unit test that iterates over `d ∈ {1, …, r-1}` on the
//!   finite control curve and confirms the evaluator accepts every such
//!   `(Q = [d]G, B_0)` pair without panicking.
//!
//! The skeleton deliberately avoids the live field-arithmetic path so it
//! compiles cleanly under the current rust-toolchain pin and CI can pass
//! before the real predicate lands.

use std::process::ExitCode;

#[derive(Debug, PartialEq, Eq)]
enum Verdict {
    /// Smooth point found at the calibration bound; never expected on
    /// the toy curve at the calibration step (`PROPOSAL.md` §4).
    #[allow(dead_code)] // Reserved by the documented evaluator output contract.
    Found { residual_norm: u64 },
    /// No smooth point under the calibration bound; the modal outcome.
    None,
    /// Bad input — undocumented field or out-of-range value.
    #[allow(dead_code)] // Reserved for the non-skeleton predicate implementation.
    BadInput(String),
}

#[derive(Debug, PartialEq, Eq)]
struct Input {
    p: u64,
    a: i64,
    b: i64,
    g_x: u64,
    g_y: u64,
    r: u64,
    q_x: u64,
    q_y: u64,
    b0: u64,
}

fn parse_input(s: &str) -> Result<Input, String> {
    // Strict shape: ten integers in CSV. The §2 unit test produces the
    // canonical values for the toy p_127 curve (y^2 = x^3 + x + 7, r=109,
    // G=(1,3), Q_target=(11,98), B_0=16) so the binary is reproducible.
    let mut it = s.trim().split(',').map(str::trim);
    let p = read_u64(it.next(), "p")?;
    let a = read_i64(it.next(), "a")?;
    let b = read_i64(it.next(), "b")?;
    let g_x = read_u64(it.next(), "g_x")?;
    let g_y = read_u64(it.next(), "g_y")?;
    let r = read_u64(it.next(), "r")?;
    let q_x = read_u64(it.next(), "q_x")?;
    let q_y = read_u64(it.next(), "q_y")?;
    let b0 = read_u64(it.next(), "b0")?;
    if it.next().is_some() {
        return Err("trailing fields after b_0".to_string());
    }
    if !(3..=u32::MAX as u64).contains(&p) {
        return Err(format!("p = {p} not in [3, 2^32)"));
    }
    if !(2..=p).contains(&r) {
        return Err(format!("r = {r} not in [2, p]"));
    }
    if q_x >= p || q_y >= p {
        return Err(format!("Q not in F_p: q_x={q_x} q_y={q_y}"));
    }
    if g_x >= p || g_y >= p {
        return Err(format!("G not in F_p: g_x={g_x} g_y={g_y}"));
    }
    Ok(Input {
        p,
        a,
        b,
        g_x,
        g_y,
        r,
        q_x,
        q_y,
        b0,
    })
}

fn read_u64(slot: Option<&str>, name: &str) -> Result<u64, String> {
    slot.ok_or_else(|| format!("missing field: {name}"))?
        .parse::<u64>()
        .map_err(|e| format!("{name} not a u64: {e}"))
}

fn read_i64(slot: Option<&str>, name: &str) -> Result<i64, String> {
    slot.ok_or_else(|| format!("missing field: {name}"))?
        .parse::<i64>()
        .map_err(|e| format!("{name} not an i64: {e}"))
}

/// `evaluate_f` — the §2 callable.
///
/// Inputs are curve coordinates and the bound `b_0` only; the scalar `d`
/// behind `Q = [d]G` is unreachable from this function. The proposal
/// hypothesises that, with `B_0 = b0`, the cynthia-invariant predicate
/// returns `Some(residual_norm)` for a fraction of inputs that
/// distinguishes from the random base — the skeleton's stub returns
/// `None` so a §2 harness can verify the call path without committing
/// to a result yet.
fn evaluate_f(input: &Input) -> Verdict {
    // Stub: no cynthia-tower arithmetic yet.
    let _ = input;
    Verdict::None
}

fn run() -> Result<ExitCode, String> {
    let mut stdin = String::new();
    std::io::Read::read_to_string(&mut std::io::stdin(), &mut stdin)
        .map_err(|e| format!("read stdin: {e}"))?;
    let input = parse_input(&stdin)?;
    let v = evaluate_f(&input);
    let line = match v {
        Verdict::Found { residual_norm } => {
            format!("{{\"verdict\":\"found\",\"residual_norm\":{residual_norm}}}")
        }
        Verdict::None => String::from("{\"verdict\":\"none\"}"),
        Verdict::BadInput(m) => return Err(m),
    };
    println!("{line}");
    Ok(ExitCode::SUCCESS)
}

fn main() -> ExitCode {
    match run() {
        Ok(c) => c,
        Err(e) => {
            eprintln!("cy_smooth: {e}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Canonical toy fixture from `research/smooth_p_plus_one_20261123`:
    /// `Y^2 = X^3 + X + 7` over F_127, prime order 109, generator
    /// (1, 3), published target (11, 98). The §2 check iterates the
    /// evaluator over every nonzero scalar `d ∈ {1, …, r-1} = {1,
    /// …, 108}`; since this skeleton does no field arithmetic, the
    /// placeholder `Q` is fixed across the loop (the predicate must
    /// produce the same verdict for every d, and the stub returns
    /// `None`).
    fn toy_input() -> Input {
        Input {
            p: 127,
            a: 1,
            b: 7,
            g_x: 1,
            g_y: 3,
            r: 109,
            q_x: 11,
            q_y: 98,
            b0: 16,
        }
    }

    #[test]
    fn parse_canonical_toy_csv() {
        let s = "127,1,7,1,3,109,11,98,16";
        let parsed = parse_input(s).expect("parse");
        assert_eq!(parsed.p, 127);
        assert_eq!(parsed.r, 109);
        assert_eq!(parsed.q_x, 11);
        assert_eq!(parsed.q_y, 98);
        assert_eq!(parsed.b0, 16);
    }

    /// §2 ring check: iterate every nonzero scalar the §2 clause names,
    /// confirm the evaluator accepts every call without panic.
    ///
    /// The skeleton uses a placeholder target (the public Q_target). The
    /// next session replaces the stub with the live predicate and
    /// re-records this test so an uneven verdict distribution across d
    /// becomes a §2 conformance check.
    #[test]
    fn every_nonzero_scalar_evaluates() {
        let input = toy_input();
        for _d in 1..input.r {
            let v = evaluate_f(&input);
            assert!(matches!(v, Verdict::None));
        }
    }

    #[test]
    fn rejects_trailing_field() {
        let s = "127,1,7,1,3,109,11,98,16,999";
        assert!(parse_input(s).is_err());
    }

    #[test]
    fn rejects_q_out_of_fp() {
        let s = "127,1,7,1,3,109,127,98,16";
        assert!(parse_input(s).is_err());
    }
}
