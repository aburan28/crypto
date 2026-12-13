//! Transport for the existing bounded public-toy collector. No scalar input.
use auxiliary_rr5_adapter::{AuxiliaryBase, Presentation};
use auxiliary_rr5_collector::{collect, Collection, Limits};
use auxiliary_two_isogeny::{Chain, Curve};
use prime31_algebraic_ic::Curve as NativeCurve;
use serde::{Deserialize, Serialize};
use std::io::{self, Read, Write};
use std::time::Duration;

const MAX_INPUT_BYTES: usize = 65_536;
const OUTPUT_SCHEMA: &str = "auxiliary-rr5-record/v1";
const COLLECTOR_REVISION: &str = env!("AUX_COLLECTOR_REVISION");

#[derive(Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct Request {
    schema: String,
    curve: CurveInput,
    auxiliary: AuxiliaryInput,
    #[serde(deserialize_with = "required_target")]
    target: Option<(u64, u64)>,
    presentation: Form,
    limits: InputLimits,
}

fn required_target<'de, D: serde::Deserializer<'de>>(
    deserializer: D,
) -> Result<Option<(u64, u64)>, D::Error> {
    Option::deserialize(deserializer)
}

#[derive(Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct CurveInput {
    p: u64,
    a: u64,
    b: u64,
    n: u64,
    g: (u64, u64),
}

#[derive(Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct AuxiliaryInput {
    generator: (u64, u64),
    anchor: (u64, u64),
    depth: usize,
}

#[derive(Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct InputLimits {
    budget_ms: u64,
    max_terms: usize,
    max_assignments: usize,
}

#[derive(Clone, Copy, Debug, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
enum Form {
    Chained,
    Dense,
}

#[derive(Clone, Copy, Debug, Serialize)]
#[serde(rename_all = "snake_case")]
enum Mode {
    Check,
    Collect,
}

#[derive(Serialize)]
struct BaseRecord {
    /// Canonical y, ordered by x, as used for signed relation labels.
    points: Vec<(u64, u64)>,
    full_fiber_polynomial: Vec<u64>,
    target_lifted_polynomial: Vec<u64>,
}

#[derive(Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
enum Outcome {
    InputChecked { engine_calls: usize },
    Collected { result: Box<Collection> },
}

#[derive(Serialize)]
struct Record {
    schema: &'static str,
    collector_revision: &'static str,
    mode: Mode,
    request: Request,
    base: BaseRecord,
    outcome: Outcome,
}

fn read_request(reader: impl Read) -> Result<Request, String> {
    let mut bytes = Vec::new();
    reader
        .take((MAX_INPUT_BYTES + 1) as u64)
        .read_to_end(&mut bytes)
        .map_err(|e| format!("input read: {e}"))?;
    if bytes.len() > MAX_INPUT_BYTES {
        return Err("request exceeds 65536 bytes".into());
    }
    serde_json::from_slice(&bytes).map_err(|e| format!("request JSON: {e}"))
}

fn prepare_base(request: &Request) -> Result<AuxiliaryBase, String> {
    if request.schema != "auxiliary-rr5-request/v1" {
        return Err("unsupported request schema".into());
    }
    let limits = &request.limits;
    if !(1..=60_000).contains(&limits.budget_ms)
        || !(1..=20_000).contains(&limits.max_terms)
        || !(1..=4096).contains(&limits.max_assignments)
    {
        return Err("invalid bounded collector limits".into());
    }
    let c = &request.curve;
    // The existing auxiliary implementation enforces its four toy primes.
    let auxiliary = Curve::auxiliary(c.p)?;
    if c.a >= c.p || c.b >= c.p || c.n == 0 {
        return Err("noncanonical curve coefficient or zero order metadata".into());
    }
    let target_curve = Curve::new(c.p, 0, c.a as i64, c.b as i64)?;
    target_curve.point(c.g.0, c.g.1)?;
    if let Some((x, y)) = request.target {
        target_curve.point(x, y)?;
    }
    let a = &request.auxiliary;
    let generator = auxiliary.point(a.generator.0, a.generator.1)?;
    let anchor = auxiliary.point(a.anchor.0, a.anchor.1)?;
    let chain = Chain::new(c.p, generator, a.depth)?;
    AuxiliaryBase::new(
        NativeCurve {
            p: c.p,
            a: c.a,
            b: c.b,
            n: c.n,
            g: c.g,
        },
        &chain,
        anchor,
    )
}

fn execute(request: Request, mode: Mode) -> Result<(Record, u8), String> {
    let base = prepare_base(&request)?;
    let base_record = BaseRecord {
        points: base.points().to_vec(),
        full_fiber_polynomial: base.full_fiber_polynomial().to_vec(),
        target_lifted_polynomial: base.base_polynomial().to_vec(),
    };
    let (outcome, exit_code) = match mode {
        Mode::Check => (Outcome::InputChecked { engine_calls: 0 }, 0),
        Mode::Collect => {
            let result = collect(
                &base,
                request.target,
                match request.presentation {
                    Form::Chained => Presentation::Chained,
                    Form::Dense => Presentation::Dense,
                },
                Limits {
                    budget: Duration::from_millis(request.limits.budget_ms),
                    max_terms: request.limits.max_terms,
                    max_assignments: request.limits.max_assignments,
                },
            );
            let exit_code = if result.is_complete() { 0 } else { 3 };
            (
                Outcome::Collected {
                    result: Box::new(result),
                },
                exit_code,
            )
        }
    };
    Ok((
        Record {
            schema: OUTPUT_SCHEMA,
            collector_revision: COLLECTOR_REVISION,
            mode,
            request,
            base: base_record,
            outcome,
        },
        exit_code,
    ))
}

fn write_record(writer: &mut impl Write, record: &impl Serialize) -> io::Result<()> {
    serde_json::to_writer(&mut *writer, record).map_err(io::Error::other)?;
    writer.write_all(b"\n")?;
    writer.flush()
}

fn main() -> std::process::ExitCode {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    let mode = match args.as_slice() {
        [arg] if arg == "--check" => Ok(Mode::Check),
        [arg] if arg == "--collect" => Ok(Mode::Collect),
        _ => Err("usage: auxiliary-rr5-cli (--check|--collect) < request.json".to_string()),
    };
    let result = mode.and_then(|m| read_request(io::stdin().lock()).and_then(|r| execute(r, m)));
    let mut stdout = io::stdout().lock();
    let (written, code) = match result {
        Ok((record, code)) => (write_record(&mut stdout, &record), code),
        Err(error) => (
            write_record(
                &mut stdout,
                &serde_json::json!({"schema": OUTPUT_SCHEMA, "error": error}),
            ),
            2,
        ),
    };
    if let Err(error) = written {
        eprintln!("output write: {error}");
        return std::process::ExitCode::from(1);
    }
    std::process::ExitCode::from(code)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::{json, Value};

    fn fixture() -> Value {
        serde_json::from_str(include_str!("../fixture-f31.json")).unwrap()
    }
    fn request(value: Value) -> Request {
        read_request(value.to_string().as_bytes()).unwrap()
    }

    #[test]
    fn check_preserves_public_input_and_matched_base_without_solver_output() {
        for form in ["chained", "dense"] {
            let mut input = fixture();
            input["presentation"] = json!(form);
            let (record, code) = execute(request(input.clone()), Mode::Check).unwrap();
            let output = serde_json::to_value(record).unwrap();
            assert_eq!(code, 0);
            assert_eq!(output["request"], input);
            assert_eq!(
                output["base"]["points"],
                json!([
                    [6, 6],
                    [11, 3],
                    [12, 2],
                    [13, 3],
                    [17, 1],
                    [23, 10],
                    [26, 5],
                    [27, 5]
                ])
            );
            assert_eq!(
                output["outcome"],
                json!({"kind":"input_checked","engine_calls":0})
            );
            assert!(output["outcome"].get("result").is_none());
        }
    }

    #[test]
    fn distinct_target_filters_auxiliary_x_coordinates_before_serialization() {
        let input: Value =
            serde_json::from_str(include_str!("../fixture-distinct-f31.json")).unwrap();
        // Coordinate scaling (x,y) -> (4x,8y) sends y^2=x^3+x to
        // y^2=x^3+16x over F31. Verify the public toy metadata natively.
        let target = Curve::new(31, 0, 16, 0).unwrap();
        let g = target.point(24, 17).unwrap();
        assert_eq!(target.multiply(32, g).unwrap().coordinates(), None);
        assert!(target.multiply(16, g).unwrap().coordinates().is_some());
        let count = (0..31)
            .flat_map(|x| (0..31).map(move |y| (x, y)))
            .filter(|&(x, y)| target.point(x, y).is_ok())
            .count()
            + 1;
        assert_eq!(count, 32);
        for form in ["chained", "dense"] {
            let mut input = input.clone();
            input["presentation"] = json!(form);
            let (record, code) = execute(request(input.clone()), Mode::Check).unwrap();
            assert_eq!(code, 0);
            assert_eq!(record.base.points, vec![(6, 8), (11, 9), (13, 7), (17, 15)]);
            assert_eq!(record.base.full_fiber_polynomial.len(), 9);
            assert_eq!(record.base.target_lifted_polynomial.len(), 5);
            let output = serde_json::to_value(record).unwrap();
            assert_eq!(output["request"], input);
            assert_eq!(
                output["outcome"],
                json!({"kind":"input_checked","engine_calls":0})
            );
        }
    }

    #[test]
    fn unknown_fields_including_scalar_hints_are_rejected_at_every_level() {
        for path in ["", "curve", "auxiliary", "limits"] {
            let mut input = fixture();
            let object = if path.is_empty() {
                &mut input
            } else {
                &mut input[path]
            };
            object["scalar"] = json!(28);
            assert!(read_request(input.to_string().as_bytes()).is_err());
        }
    }

    #[test]
    fn missing_target_malformed_json_duplicates_and_trailing_input_are_rejected() {
        let mut input = fixture();
        input.as_object_mut().unwrap().remove("target");
        assert!(read_request(input.to_string().as_bytes()).is_err());
        for bytes in [&b"{"[..], &b"\xff"[..], &b"{} {}"[..]] {
            assert!(read_request(bytes).is_err());
        }
        let duplicate = include_str!("../fixture-f31.json").replacen(
            "\"target\": [2, 14]",
            "\"target\": [2, 14], \"target\": null",
            1,
        );
        assert!(read_request(duplicate.as_bytes()).is_err());
    }

    #[test]
    fn input_read_stops_at_the_byte_limit() {
        let mut input = io::Cursor::new(vec![b' '; MAX_INPUT_BYTES * 2]);
        assert!(read_request(&mut input).unwrap_err().contains("exceeds"));
        assert_eq!(input.position(), (MAX_INPUT_BYTES + 1) as u64);
    }

    #[test]
    fn invalid_limits_and_public_geometry_are_rejected_before_collection() {
        for (pointer, value) in [
            ("/schema", json!("unknown")),
            ("/curve/p", json!(101)),
            ("/curve/a", json!(31)),
            ("/curve/n", json!(0)),
            ("/curve/g", json!([0, 1])),
            ("/target", json!([0, 1])),
            ("/auxiliary/generator", json!([0, 0])),
            ("/auxiliary/anchor", json!([31, 0])),
            ("/auxiliary/depth", json!(7)),
            ("/limits/budget_ms", json!(0)),
            ("/limits/budget_ms", json!(60_001)),
            ("/limits/max_terms", json!(0)),
            ("/limits/max_terms", json!(20_001)),
            ("/limits/max_assignments", json!(0)),
            ("/limits/max_assignments", json!(4097)),
        ] {
            let mut input = fixture();
            *input.pointer_mut(pointer).unwrap() = value;
            assert!(execute(request(input), Mode::Collect).is_err(), "{pointer}");
        }
    }

    #[test]
    fn unsupported_charts_keep_native_status_and_zero_engine_calls() {
        for target in [Value::Null, json!([6, 6])] {
            let mut input = fixture();
            input["target"] = target;
            let (record, code) = execute(request(input), Mode::Collect).unwrap();
            assert_eq!(code, 3);
            let Outcome::Collected { result } = record.outcome else {
                panic!("collector output missing")
            };
            assert!(!result.is_complete());
            assert_eq!(format!("{:?}", result.status), "UnsupportedChart");
            assert_eq!(result.engine_calls, 0);
            assert!(result.input.is_none());
            assert!(result.assignments.is_empty());
        }
    }

    #[test]
    fn output_is_one_flushed_json_line_and_io_errors_propagate() {
        struct Sink {
            bytes: Vec<u8>,
            flushed: bool,
        }
        impl Write for Sink {
            fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
                self.bytes.extend(bytes);
                Ok(bytes.len())
            }
            fn flush(&mut self) -> io::Result<()> {
                self.flushed = true;
                Ok(())
            }
        }
        let (record, _) = execute(request(fixture()), Mode::Check).unwrap();
        let mut sink = Sink {
            bytes: vec![],
            flushed: false,
        };
        write_record(&mut sink, &record).unwrap();
        assert!(sink.flushed);
        assert_eq!(sink.bytes.iter().filter(|&&b| b == b'\n').count(), 1);
        assert!(serde_json::from_slice::<Value>(&sink.bytes).is_ok());
        let mut too_short = [0_u8; 1];
        assert!(write_record(&mut too_short.as_mut_slice(), &record).is_err());
    }
}
