//! Bounded replay of supplied relations on a reconstructed auxiliary base.
//! This interface never calls a relation collector or a discrete-log search.
use auxiliary_rr5_adapter::AuxiliaryBase;
use auxiliary_two_isogeny::{Chain, Curve as ReplayCurve, Point as ReplayPoint};
use prime31_algebraic_ic::{check_curve, Arithmetic, Counts, Curve, Point};
use prime31_four_summand::relation_adapter::{
    AdapterWork, RelationAdapter, RelationReceipt, SignedRelation,
};
use serde::{Deserialize, Serialize};
use std::io::{self, Read, Write};

const MAX_BYTES: u64 = 65_536;
const MAX_ROWS: usize = 1024;
const REVISION: &str = env!("AUX_COLLECTOR_REVISION");

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct CurveInput {
    p: u64,
    a: u64,
    b: u64,
    n: u64,
    g: (u64, u64),
}

impl CurveInput {
    fn native(&self) -> Curve {
        Curve {
            p: self.p,
            a: self.a,
            b: self.b,
            n: self.n,
            g: self.g,
        }
    }
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct AuxiliaryInput {
    generator: (u64, u64),
    anchor: (u64, u64),
    depth: usize,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct InputRow {
    terms: Vec<(usize, i64)>,
    a: u64,
    b: u64,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct Request {
    schema: String,
    curve: CurveInput,
    auxiliary: AuxiliaryInput,
    #[serde(deserialize_with = "required_point")]
    target: Point,
    rows: Vec<InputRow>,
}

fn required_point<'de, D: serde::Deserializer<'de>>(d: D) -> Result<Point, D::Error> {
    Option::deserialize(d)
}

#[derive(Clone, Copy, Debug, Serialize)]
#[serde(rename_all = "snake_case")]
enum Mode {
    Check,
    Replay,
}

#[derive(Debug, Serialize)]
#[serde(tag = "status", rename_all = "snake_case")]
enum Attempt {
    Accepted {
        receipt: RelationReceipt,
    },
    Rejected {
        error: String,
        rank_before: usize,
        rank_after: usize,
    },
}

#[derive(Debug, Serialize)]
struct Recovery {
    attempts: Vec<Attempt>,
    rank: usize,
    recovered_scalar: Option<u64>,
    independent_scalar_replay: Option<bool>,
    independent_replay_error: Option<String>,
    rejected_rows: usize,
    adapter_setup_arithmetic: Counts,
    adapter_total_arithmetic: Counts,
    adapter_work: AdapterWork,
}

#[derive(Debug, Serialize)]
struct Record {
    schema: &'static str,
    dependency_revision: &'static str,
    mode: Mode,
    request: Request,
    target_order_check: &'static str,
    target_validation_arithmetic: Counts,
    base_points: Vec<(u64, u64)>,
    full_fiber_polynomial: Vec<u64>,
    target_lifted_polynomial: Vec<u64>,
    recovery: Option<Recovery>,
    engine_calls: usize,
    costs_complete: bool,
    unpriced_phases: &'static [&'static str],
}

fn read_request(reader: impl Read) -> Result<Request, String> {
    let mut bytes = Vec::new();
    reader
        .take(MAX_BYTES + 1)
        .read_to_end(&mut bytes)
        .map_err(|e| e.to_string())?;
    if bytes.len() as u64 > MAX_BYTES {
        return Err("request exceeds 65536 bytes".into());
    }
    serde_json::from_slice(&bytes).map_err(|e| format!("request JSON: {e}"))
}

fn validate_target(curve: Curve, target: Point) -> Result<Counts, String> {
    if !matches!(curve.p, 7 | 31 | 127 | 8191) {
        return Err("only public toy fields F7, F31, F127 and F8191 are supported".into());
    }
    let mut arithmetic = Arithmetic::default();
    // Prime n, nonzero G, [n]G=O and Hasse uniqueness certify the full group.
    check_curve(curve, &mut arithmetic)?;
    if !arithmetic.on_curve(curve, target) {
        return Err("invalid target coordinates".into());
    }
    Ok(arithmetic.counts)
}

fn independent_replay(curve: Curve, target: Point, scalar: u64) -> Result<bool, String> {
    // A separate group-law implementation from RelationAdapter's Arithmetic.
    let e = ReplayCurve::new(curve.p, 0, curve.a as i64, curve.b as i64)?;
    let g = e.point(curve.g.0, curve.g.1)?;
    let q = match target {
        Some((x, y)) => e.point(x, y)?,
        None => ReplayPoint::infinity(),
    };
    Ok(scalar < curve.n && e.multiply(scalar, g)? == q)
}

fn consume(
    curve: Curve,
    target: Point,
    points: Vec<(u64, u64)>,
    rows: &[InputRow],
) -> Result<Recovery, String> {
    let mut adapter = RelationAdapter::new(curve, points, target).map_err(|e| e.to_string())?;
    let mut attempts = Vec::with_capacity(rows.len());
    let mut rejected = 0;
    for row in rows {
        let rank_before = adapter.rank();
        let result = if row.a >= curve.n || row.b >= curve.n {
            Err("noncanonical right-hand-side coefficient".into())
        } else if row.terms.len() > 4 {
            Err("at most four signed terms are supported".into())
        } else {
            adapter
                .accept(
                    &SignedRelation {
                        terms: row.terms.clone(),
                    },
                    row.a,
                    row.b,
                )
                .map_err(|e| e.to_string())
        };
        attempts.push(match result {
            Ok(receipt) => Attempt::Accepted { receipt },
            Err(error) => {
                rejected += 1;
                Attempt::Rejected {
                    error,
                    rank_before,
                    rank_after: adapter.rank(),
                }
            }
        });
    }
    let scalar = adapter.scalar();
    let (replay, replay_error) = match scalar.map(|d| independent_replay(curve, target, d)) {
        None => (None, None),
        Some(Ok(passed)) => (Some(passed), None),
        Some(Err(error)) => (Some(false), Some(error)),
    };
    Ok(Recovery {
        attempts,
        rank: adapter.rank(),
        recovered_scalar: scalar,
        independent_scalar_replay: replay,
        independent_replay_error: replay_error,
        rejected_rows: rejected,
        adapter_setup_arithmetic: adapter.setup_arithmetic_counts(),
        adapter_total_arithmetic: adapter.arithmetic_counts(),
        adapter_work: adapter.work(),
    })
}

fn execute(request: Request, mode: Mode) -> Result<(Record, u8), String> {
    if request.schema != "auxiliary-rr5-recovery-request/v1" {
        return Err("unsupported schema".into());
    }
    if request.rows.len() > MAX_ROWS {
        return Err("at most 1024 supplied rows are supported".into());
    }
    if matches!(mode, Mode::Check) && !request.rows.is_empty() {
        return Err("--check requires an empty rows array; use --replay for supplied rows".into());
    }
    let curve = request.curve.native();
    let validation = validate_target(curve, request.target)?;
    let aux = ReplayCurve::auxiliary(curve.p)?;
    let input = &request.auxiliary;
    let chain = Chain::new(
        curve.p,
        aux.point(input.generator.0, input.generator.1)?,
        input.depth,
    )?;
    let base = AuxiliaryBase::new(curve, &chain, aux.point(input.anchor.0, input.anchor.1)?)?;
    if base.points().is_empty() || base.points().len() > 16 {
        return Err("recovery requires one through sixteen actual base points".into());
    }
    let recovery = if matches!(mode, Mode::Replay) {
        Some(consume(
            curve,
            request.target,
            base.points().to_vec(),
            &request.rows,
        )?)
    } else {
        None
    };
    let exit = match &recovery {
        None => 0,
        Some(r) if r.independent_scalar_replay == Some(true) && r.rejected_rows == 0 => 0,
        Some(_) => 3,
    };
    Ok((
        Record {
            schema: "auxiliary-rr5-recovery-record/v1",
            dependency_revision: REVISION,
            mode,
            request,
            target_order_check: "prime_full_group_by_generator_order_and_hasse_uniqueness",
            target_validation_arithmetic: validation,
            base_points: base.points().to_vec(),
            full_fiber_polynomial: base.full_fiber_polynomial().to_vec(),
            target_lifted_polynomial: base.base_polynomial().to_vec(),
            recovery,
            engine_calls: 0,
            costs_complete: false,
            unpriced_phases: &[
                "parsing_and_io",
                "auxiliary_chain_and_base_setup",
                "collection_not_executed",
                "adapter_uninstrumented_operations",
                "independent_scalar_replay",
            ],
        },
        exit,
    ))
}

fn write_record(mut writer: impl Write, record: &Record) -> Result<(), String> {
    serde_json::to_writer(&mut writer, record).map_err(|e| e.to_string())?;
    writer
        .write_all(b"\n")
        .and_then(|_| writer.flush())
        .map_err(|e| e.to_string())
}

fn main() -> std::process::ExitCode {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let mode = match args.as_slice() {
        [arg] if arg == "--check" => Mode::Check,
        [arg] if arg == "--replay" => Mode::Replay,
        _ => {
            eprintln!("usage: auxiliary-rr5-recovery --check|--replay < request.json");
            return 2.into();
        }
    };
    match read_request(io::stdin().lock()).and_then(|r| execute(r, mode)) {
        Ok((record, exit)) => match write_record(io::stdout().lock(), &record) {
            Ok(()) => exit.into(),
            Err(e) => {
                eprintln!("output: {e}");
                1.into()
            }
        },
        Err(e) => {
            eprintln!("input/setup: {e}");
            2.into()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use prime31_four_summand::relation_adapter::Disposition;

    fn curve() -> CurveInput {
        CurveInput {
            p: 127,
            a: 1,
            b: 7,
            n: 109,
            g: (1, 3),
        }
    }
    fn request() -> Request {
        serde_json::from_str(include_str!("../fixture-f127.json")).unwrap()
    }
    fn row(terms: &[(usize, i64)], a: u64, b: u64) -> InputRow {
        InputRow {
            terms: terms.to_vec(),
            a,
            b,
        }
    }

    #[test]
    fn prime_order_certificate_rejects_composite_wrong_order_and_bad_geometry() {
        let c = curve().native();
        validate_target(c, Some((11, 98))).unwrap();
        validate_target(
            Curve {
                p: 8191,
                a: 1,
                b: 5,
                n: 8053,
                g: (0, 789),
            },
            Some((3197, 5073)),
        )
        .unwrap();
        for n in [0, 32, 107, 113, 128, u64::MAX] {
            assert!(validate_target(Curve { n, ..c }, None).is_err());
        }
        for g in [(0, 0), (128, 3), (1, 130)] {
            assert!(validate_target(Curve { g, ..c }, None).is_err());
        }
        assert!(validate_target(c, Some((127, 0))).is_err());
        assert!(validate_target(Curve { a: 0, b: 0, ..c }, None).is_err());
        assert!(validate_target(Curve { p: u64::MAX, ..c }, None).is_err());
    }

    #[test]
    fn check_reconstructs_actual_auxiliary_base_without_solver_calls() {
        let r = request();
        let (record, code) = execute(r.clone(), Mode::Check).unwrap();
        assert_eq!(code, 0);
        assert_eq!(record.engine_calls, 0);
        assert!(!record.costs_complete);
        assert!(record.recovery.is_none());
        assert!(!record.base_points.is_empty());
        let (replayed, code) = execute(r, Mode::Replay).unwrap();
        assert_eq!(code, 3);
        assert_eq!(record.base_points, replayed.base_points);
        assert_eq!(replayed.recovery.unwrap().recovered_scalar, None);
    }

    #[test]
    fn strict_request_rejects_scalar_hints_missing_target_and_oversize() {
        let value = serde_json::to_value(request()).unwrap();
        let mut hinted = value.clone();
        hinted["scalar"] = 7.into();
        assert!(read_request(serde_json::to_vec(&hinted).unwrap().as_slice()).is_err());
        let mut missing = value;
        missing.as_object_mut().unwrap().remove("target");
        assert!(read_request(serde_json::to_vec(&missing).unwrap().as_slice()).is_err());
        assert!(read_request(vec![b' '; MAX_BYTES as usize + 1].as_slice()).is_err());
        let mut r = request();
        r.rows = vec![row(&[], 0, 0); MAX_ROWS + 1];
        assert!(execute(r, Mode::Replay).is_err());
    }

    #[test]
    fn replay_retains_bad_rows_rank_and_uses_separate_scalar_arithmetic() {
        let c = curve().native();
        let mut ar = Arithmetic::default();
        // Known small multiples construct software controls only. No base logs
        // or target scalar enter the production input or RelationAdapter API.
        let points: Vec<_> = [2, 3, 5]
            .into_iter()
            .map(|k| ar.scalar(c, k, Some(c.g)).unwrap())
            .collect();
        let q = ar.scalar(c, 7, Some(c.g));
        let rows = vec![
            row(&[(0, 1)], 3, 0),
            row(&[(0, 1)], 2, 0),
            row(&[(0, 2)], 4, 0),
            row(&[(1, 1)], 3, 0),
            row(&[(0, 1), (1, 1)], 5, 0),
            row(&[(0, 1), (2, 1)], 0, 1),
            row(&[(0, 1), (2, 1)], 7, 0),
            row(&[(0, 1)], 109, 0),
            row(&[(99, 1)], 0, 0),
            row(&[(0, i64::MIN)], 0, 0),
        ];
        let result = consume(c, q, points, &rows).unwrap();
        assert_eq!(result.attempts.len(), rows.len());
        assert_eq!(result.rejected_rows, 4);
        assert_eq!(result.rank, 4);
        assert_eq!(result.recovered_scalar, Some(7));
        assert_eq!(result.independent_scalar_replay, Some(true));
        assert!(matches!(
            &result.attempts[0],
            Attempt::Rejected {
                rank_before: 0,
                rank_after: 0,
                ..
            }
        ));
        assert!(
            matches!(&result.attempts[2], Attempt::Accepted { receipt } if receipt.disposition == Disposition::Duplicate)
        );
        assert!(
            matches!(&result.attempts[4], Attempt::Accepted { receipt } if receipt.disposition == Disposition::Dependent)
        );
        assert!(!independent_replay(c, q, 8).unwrap());
    }

    #[test]
    fn identity_is_explicit_and_check_does_not_discard_rows() {
        let mut r = request();
        r.target = None;
        let (record, code) = execute(r.clone(), Mode::Replay).unwrap();
        assert_eq!(code, 0);
        assert_eq!(record.recovery.unwrap().recovered_scalar, Some(0));
        r.rows.push(row(&[], 0, 0));
        assert!(execute(r, Mode::Check).is_err());
    }

    #[test]
    fn output_is_one_complete_json_record_and_write_failure_is_reported() {
        let (record, _) = execute(request(), Mode::Check).unwrap();
        let mut bytes = vec![];
        write_record(&mut bytes, &record).unwrap();
        assert_eq!(bytes.iter().filter(|&&b| b == b'\n').count(), 1);
        assert!(serde_json::from_slice::<serde_json::Value>(&bytes).is_ok());
        struct Broken;
        impl Write for Broken {
            fn write(&mut self, _: &[u8]) -> io::Result<usize> {
                Err(io::Error::other("injected output failure"))
            }
            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }
        assert!(write_record(Broken, &record).is_err());
    }
}
