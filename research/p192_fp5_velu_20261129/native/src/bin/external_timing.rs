//! Matched full-point evaluator matrix. Existing arithmetic modules are unchanged.
use num_bigint::BigUint;
use num_traits::Zero;
use p192_fp5_velu::base_polynomial::BasePolynomial;
use p192_fp5_velu::*;
use serde_json::{json, Value};
use std::ffi::{c_char, c_int, c_long, CStr, CString};
use std::hint::black_box;
use std::io::Write;
use std::time::Instant;

const REFERENCE: &str = include_str!("../../../runs/local-20261129T1954Z/result.json");
const POLYNOMIAL: &str = include_str!("../../../basefield/local-20261129-a/result.json");
const REPLAY: &str = include_str!("../../../replay/runs/local-20261129-a/result.json");
const FAMILIES: [&str; 11] = [
    "rust_direct",
    "rust_paired",
    "rust_trace",
    "rust_polynomial",
    "gmp_direct",
    "gmp_rational",
    "pari",
    "rust_affine",
    "gmp_affine",
    "pari_affine",
    "openssl_affine",
];
const MIN_CALLS: [usize; 11] = [4, 8, 16, 128, 8, 512, 512, 1024, 4096, 4096, 4096];
const ARMS: usize = FAMILIES.len() * 2;
#[link(name = "p192_external")]
extern "C" {
    fn ext_error() -> *const c_char;
    fn ext_info() -> *const c_char;
    fn ext_self_test() -> c_int;
    fn ext_prepare(a: *const c_char, b: *const c_char, c: *const c_char) -> c_int;
    fn ext_batch(
        family: u32,
        indices: *const u32,
        count: usize,
        sweeps: usize,
        out: *mut u8,
    ) -> c_int;
    fn ext_finish();
}
#[repr(C)]
struct Timespec {
    sec: c_long,
    nsec: c_long,
}
extern "C" {
    fn clock_gettime(clock: c_int, out: *mut Timespec) -> c_int;
}
fn cpu_ns() -> u64 {
    let mut t = Timespec { sec: 0, nsec: 0 };
    assert_eq!(unsafe { clock_gettime(3, &mut t) }, 0);
    (t.sec as u64) * 1_000_000_000 + t.nsec as u64
}
fn check_ffi(ok: c_int) {
    assert_eq!(
        ok,
        1,
        "{}",
        unsafe { CStr::from_ptr(ext_error()) }.to_string_lossy()
    );
}
fn integer(v: &Value) -> BigUint {
    v.as_str().unwrap().parse().unwrap()
}
fn fp5(v: &Value) -> F {
    std::array::from_fn(|i| integer(&v[i]))
}
fn point(v: &Value) -> Point {
    if v.is_null() {
        None
    } else {
        Some((fp5(&v[0]), fp5(&v[1])))
    }
}
fn canonical(q: &Point, p: &BigUint) -> bool {
    q.as_ref()
        .is_none_or(|(x, y)| Field::is_base(x) && Field::is_base(y) && &x[0] < p && &y[0] < p)
}
fn target_guard(q: &Point, map: &Velu<'_>) -> bool {
    let Some((x, y)) = q else {
        return true;
    };
    let p = &map.curve.f.p;
    canonical(q, p)
        && (&y[0] * &y[0]) % p
            == ((&x[0] * &x[0] + &map.target_a[0]) * &x[0] + &map.target_b[0]) % p
}
fn encode(q: &Point) -> [u8; 49] {
    let mut out = [0; 49];
    let Some((x, y)) = q else {
        return out;
    };
    out[0] = 4;
    for (i, z) in [&x[0], &y[0]].iter().enumerate() {
        let b = z.to_bytes_be();
        assert!(b.len() <= 24);
        out[1 + i * 24 + 24 - b.len()..1 + (i + 1) * 24].copy_from_slice(&b);
    }
    out
}
fn affine_add(q: &Point, v: &Point, p: &BigUint, a: &BigUint) -> Point {
    let (Some((x, y)), Some((u, w))) = (q, v) else {
        return if q.is_none() { v.clone() } else { q.clone() };
    };
    if x == u && (&y[0] + &w[0]) % p == BigUint::zero() {
        return None;
    }
    let sub = |x: &BigUint, y: &BigUint| (x + p - y) % p;
    let (num, den) = if q == v {
        ((&x[0] * &x[0] * 3u32 + a) % p, (&y[0] * 2u32) % p)
    } else {
        (sub(&w[0], &y[0]), sub(&u[0], &x[0]))
    };
    let slope = num * den.modpow(&(p - 2u32), p) % p;
    let xx = sub(&sub(&(&slope * &slope % p), &x[0]), &u[0]);
    let yy = sub(&(&slope * sub(&x[0], &xx) % p), &y[0]);
    let mut out_x = Field::zero();
    let mut out_y = Field::zero();
    out_x[0] = xx;
    out_y[0] = yy;
    Some((out_x, out_y))
}
fn source_guard(q: &Point, map: &Velu<'_>) -> bool {
    let Some((x, y)) = q else {
        return true;
    };
    let p = &map.curve.f.p;
    canonical(q, p)
        && (&y[0] * &y[0]) % p == ((&x[0] * &x[0] + &map.curve.a[0]) * &x[0] + &map.curve.b[0]) % p
}
fn rust_apply(
    family: usize,
    map: &Velu<'_>,
    poly: &BasePolynomial,
    q: &Point,
    addend: &Point,
) -> [u8; 49] {
    assert!(canonical(q, &map.curve.f.p));
    let out = match family {
        0 => map.direct(q),
        1 => map.paired(q),
        2 => map.traced(q).unwrap(),
        3 => poly.evaluate(q).unwrap(),
        7 => {
            assert!(source_guard(q, map));
            affine_add(q, addend, &map.curve.f.p, &map.curve.a[0])
        }
        _ => unreachable!(),
    };
    assert!(if family == 7 {
        source_guard(&out, map)
    } else {
        target_guard(&out, map)
    });
    encode(&out)
}
fn memory() -> Value {
    let s = std::fs::read_to_string("/proc/self/status").unwrap();
    let value = |prefix: &str| {
        s.lines()
            .find(|l| l.starts_with(prefix))
            .unwrap()
            .split_whitespace()
            .nth(1)
            .unwrap()
            .parse::<u64>()
            .unwrap()
    };
    json!({"VmRSS_kib":value("VmRSS:"),"VmHWM_kib":value("VmHWM:")})
}
fn stage<T>(name: &str, stages: &mut Vec<Value>, f: impl FnOnce() -> T) -> T {
    let c = cpu_ns();
    let w = Instant::now();
    let out = f();
    stages.push(json!({"stage":name,"wall_ns":w.elapsed().as_nanos() as u64,"thread_cpu_ns":cpu_ns()-c,"memory":memory()}));
    out
}
fn stats(values: &[f64]) -> Value {
    let mut s = values.to_vec();
    s.sort_by(f64::total_cmp);
    assert!(!s.is_empty());
    json!({"n":s.len(),"min":s[0],"median":s[s.len()/2],"max":s[s.len()-1]})
}
fn median(values: &[f64]) -> f64 {
    stats(values)["median"].as_f64().unwrap()
}
fn arm_name(arm: usize) -> String {
    format!(
        "{}_{}",
        FAMILIES[arm / 2],
        if arm % 2 == 0 { "a" } else { "b" }
    )
}
struct Workload {
    name: &'static str,
    indices: Vec<u32>,
}
struct Inputs {
    points: Vec<Point>,
    expected: Vec<[u8; 49]>,
    add_expected: Vec<[u8; 49]>,
    addend: Point,
}
fn batch(
    arm: usize,
    workload: &Workload,
    inputs: &Inputs,
    map: &Velu<'_>,
    poly: &BasePolynomial,
    round: usize,
    warmup: bool,
) -> Value {
    let family = arm / 2;
    let count = workload.indices.len();
    let sweeps = MIN_CALLS[family].div_ceil(count);
    let mut last = vec![0u8; count * 49];
    let c = cpu_ns();
    let w = Instant::now();
    if family < 4 || family == 7 {
        for _ in 0..sweeps {
            for (i, &index) in workload.indices.iter().enumerate() {
                let out = black_box(rust_apply(
                    family,
                    map,
                    poly,
                    black_box(&inputs.points[index as usize]),
                    &inputs.addend,
                ));
                last[i * 49..(i + 1) * 49].copy_from_slice(&out);
            }
        }
    } else {
        check_ffi(unsafe {
            ext_batch(
                (if family >= 8 { family - 5 } else { family - 4 }) as u32,
                workload.indices.as_ptr(),
                count,
                sweeps,
                last.as_mut_ptr(),
            )
        });
    }
    let wall = w.elapsed().as_nanos() as u64;
    let cpu = cpu_ns() - c;
    for (i, &index) in workload.indices.iter().enumerate() {
        assert_eq!(
            &last[i * 49..(i + 1) * 49],
            &(if family >= 7 {
                inputs.add_expected[index as usize]
            } else {
                inputs.expected[index as usize]
            }),
            "last output {} {}",
            arm_name(arm),
            index
        );
    }
    json!({"arm":arm_name(arm),"family":FAMILIES[family],"workload":workload.name,"input_count":count,"sweeps":sweeps,"calls":count*sweeps,"round":round,"warmup":warmup,"wall_ns":wall,"thread_cpu_ns":cpu,"wall_ns_per_call":wall as f64/(count*sweeps)as f64,"thread_cpu_ns_per_call":cpu as f64/(count*sweeps)as f64,"all_last_outputs_checked":true})
}
fn emit(file: &mut std::fs::File, row: &Value) {
    writeln!(file, "{}", row).unwrap();
    file.flush().unwrap();
}
fn run(out_path: &str, samples_path: &str) {
    let mut samples = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(samples_path)
        .unwrap();
    let out_file = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out_path)
        .unwrap();
    let mut stages = Vec::new();
    let start = Instant::now();
    let start_cpu = cpu_ns();
    let (reference, saved, replay): (Value, Value, Value) =
        stage("rust_input_json_loading", &mut stages, || {
            (
                serde_json::from_str(REFERENCE).unwrap(),
                serde_json::from_str(POLYNOMIAL).unwrap(),
                serde_json::from_str(REPLAY).unwrap(),
            )
        });
    let p = integer(&reference["p"]);
    assert_eq!(
        p.to_str_radix(10),
        "6277101735386680763835789423207666416083908700390324961279"
    );
    let f = stage(
        "rust_fixed_field_validation_and_frobenius",
        &mut stages,
        || Field::new(p.clone(), 8).unwrap(),
    );
    let curve = Curve {
        f: &f,
        a: fp5(&reference["source"]["a"]),
        b: fp5(&reference["source"]["b"]),
    };
    let map = stage(
        "rust_kernel_and_direct_paired_trace_preparation",
        &mut stages,
        || Velu::new(curve, point(&reference["kernel"]["generator"]), 311, 6).unwrap(),
    );
    assert_eq!(map.target_a, fp5(&reference["codomain"]["a"]));
    assert_eq!(map.target_b, fp5(&reference["codomain"]["b"]));
    let poly = stage("rust_D_construction_and_descent", &mut stages, || {
        BasePolynomial::from_velu(&map).unwrap()
    });
    stage(
        "rust_certificate_and_frozen_coefficients",
        &mut stages,
        || {
            let c = poly.rational_certificate();
            assert_eq!(c["identity_zero"], true);
            for key in ["D", "N", "M"] {
                assert_eq!(c[key], saved["rational_certificate"][key]);
            }
        },
    );
    let inputs = stage("rust_fixture_import", &mut stages, || {
        let mut points = Vec::new();
        let mut expected = Vec::new();
        for row in saved["qualification"]["fixtures"]
            .as_array()
            .unwrap()
            .iter()
            .chain(replay["fresh_outputs"].as_array().unwrap())
        {
            points.push(point(&row["input"]));
            expected.push(encode(&point(&row["output"])));
        }
        assert_eq!(points.len(), 40);
        let addend = map.curve.mul(
            &point(&reference["evaluations"][1]["input"]),
            &BigUint::from(17u32),
        );
        let add_expected = points
            .iter()
            .map(|q| encode(&map.curve.add(q, &addend)))
            .collect();
        Inputs {
            points,
            expected,
            add_expected,
            addend,
        }
    });
    let native = stage(
        "native_GMP_PARI_context_and_validation",
        &mut stages,
        || {
            let names = [
                "runs/local-20261129T1954Z/result.json",
                "basefield/local-20261129-a/result.json",
                "replay/runs/local-20261129-a/result.json",
            ]
            .map(|s| CString::new(s).unwrap());
            check_ffi(unsafe {
                ext_prepare(names[0].as_ptr(), names[1].as_ptr(), names[2].as_ptr())
            });
            let s = unsafe { CStr::from_ptr(ext_info()) }.to_str().unwrap();
            serde_json::from_str::<Value>(s).unwrap()
        },
    );
    let qualification = stage("all_40_inputs_all_eleven_families", &mut stages, || {
        let mut records = Vec::new();
        for (i, q) in inputs.points.iter().enumerate() {
            let mut counts = Vec::new();
            for family in 0..4 {
                f.reset_counts();
                poly.reset_counts();
                assert_eq!(
                    rust_apply(family, &map, &poly, q, &inputs.addend),
                    inputs.expected[i]
                );
                counts.push(json!({"family":FAMILIES[family],"core_extension_counts":f.counts().json(),"core_base_polynomial_counts":poly.counts().json()}));
            }
            assert_eq!(
                rust_apply(7, &map, &poly, q, &inputs.addend),
                inputs.add_expected[i]
            );
            for family in 0..6 {
                let mut b = [0; 49];
                check_ffi(unsafe { ext_batch(family, [i as u32].as_ptr(), 1, 1, b.as_mut_ptr()) });
                assert_eq!(
                    b,
                    if family >= 3 {
                        inputs.add_expected[i]
                    } else {
                        inputs.expected[i]
                    }
                );
            }
            records.push(json!({"index":i,"input":point_code(q),"expected_output_bytes":inputs.expected[i].to_vec(),"expected_addition_bytes":inputs.add_expected[i].to_vec(),"rust_core_counts":counts}));
        }
        json!({"fixtures":records,"map_families_checked":7,"addition_families_checked":4,"full_output_bytes_equal":true,"counter_scope":"original Rust evaluator counters only; wrapper validation/encoding and native-library internals not expanded"})
    });
    let legacy: Vec<u32> = reference["evaluations"]
        .as_array()
        .unwrap()
        .iter()
        .skip(1)
        .map(|r| {
            let q = point(&r["input"]);
            inputs.points.iter().position(|p| p == &q).unwrap() as u32
        })
        .collect();
    assert_eq!(legacy.len(), 6);
    let workloads = [
        Workload {
            name: "single",
            indices: vec![0],
        },
        Workload {
            name: "legacy6",
            indices: legacy,
        },
        Workload {
            name: "signed40",
            indices: (0..40).collect(),
        },
    ];
    let setup = json!({"wall_ns":start.elapsed().as_nanos() as u64,"thread_cpu_ns":cpu_ns()-start_cpu,"stages":stages,"native_stage_detail":native,"scope":"one observed setup/qualification of this combined harness; stages are not a repeated cold-latency distribution"});
    emit(
        &mut samples,
        &json!({"event":"setup_complete","setup":setup}),
    );
    let mut warmups = Vec::new();
    for workload in &workloads {
        for arm in 0..ARMS {
            let row = batch(arm, workload, &inputs, &map, &poly, 0, true);
            emit(&mut samples, &row);
            warmups.push(row);
        }
    }
    let mut rows = Vec::new();
    for round in 0..9 {
        for wi in 0..3 {
            let workload = &workloads[(wi + round) % 3];
            let mut arms: Vec<_> = (0..ARMS).map(|i| (i + round + wi) % ARMS).collect();
            if (round + wi) % 2 == 1 {
                arms.reverse();
            }
            for arm in arms {
                let row = batch(arm, workload, &inputs, &map, &poly, round, false);
                emit(&mut samples, &row);
                rows.push(row);
            }
        }
        eprintln!("completed paired round {}/9", round + 1);
    }
    let mut summaries = Vec::new();
    let mut controls = Vec::new();
    let mut comparisons = Vec::new();
    let mut conditional_models = Vec::new();
    for workload in &workloads {
        for clock in ["thread_cpu_ns_per_call", "wall_ns_per_call"] {
            let values = |arm: &str| -> Vec<f64> {
                rows.iter()
                    .filter(|r| r["workload"] == workload.name && r["arm"] == arm)
                    .map(|r| r[clock].as_f64().unwrap())
                    .collect()
            };
            for arm in 0..ARMS {
                let name = arm_name(arm);
                summaries.push(json!({"workload":workload.name,"arm":name,"clock":clock,"summary":stats(&values(&name))}));
            }
            for family in 0..FAMILIES.len() {
                let a = values(&arm_name(2 * family));
                let b = values(&arm_name(2 * family + 1));
                let ratios: Vec<_> = a.iter().zip(b).map(|(a, b)| a / b).collect();
                assert_eq!(ratios.len(), 9);
                let accepted = (0.90..=1.10).contains(&median(&ratios))
                    && ratios.iter().all(|r| (0.75..=1.25).contains(r));
                controls.push(json!({"workload":workload.name,"family":FAMILIES[family],"clock":clock,"paired_ratios":ratios,"summary":stats(&ratios),"accepted":accepted}));
            }
            for family in 0..6 {
                let ours = values(&arm_name(2 * family));
                let external = values("pari_a");
                let ratios: Vec<_> = ours.iter().zip(external).map(|(a, b)| a / b).collect();
                comparisons.push(json!({"workload":workload.name,"family":FAMILIES[family],"reference":"pari_a","clock":clock,"ratio_definition":"family_a / pari_a; values above one mean PARI is faster","paired_ratios":ratios,"summary":stats(&ratios)}));
            }
            for family in 0..7 {
                for addition in 7..FAMILIES.len() {
                    let ratios: Vec<_> = values(&arm_name(2 * family))
                        .iter()
                        .zip(values(&arm_name(2 * addition)))
                        .map(|(a, b)| a / b)
                        .collect();
                    let k = median(&ratios);
                    let aa = [FAMILIES[family], FAMILIES[addition]].iter().all(|name| {
                        controls.iter().any(|c| {
                            c["workload"] == workload.name
                                && c["clock"] == clock
                                && c["family"] == *name
                                && c["accepted"] == true
                        })
                    });
                    conditional_models.push(json!({"workload":workload.name,"family":FAMILIES[family],
                        "addition":FAMILIES[addition],"clock":clock,"paired_ratios":ratios,
                        "summary":stats(&ratios),"aa_controls_pass":aa,
                        "m_for_at_most_10_percent_extra":(k/0.10).ceil(),
                        "m_for_at_most_1_percent_extra":(k/0.01).ceil(),
                        "scope":"derived one-map-per-m-additions overhead only; excludes setup, carrier, return map, routing and mixing; not an optimized cadence"}));
                }
            }
        }
    }
    assert_eq!(rows.len(), 594);
    assert_eq!(warmups.len(), 66);
    let result = json!({"schema":"p192-degree311-external-matrix/v1","status":"completed_output_checks_passed","families":FAMILIES,"workloads":workloads.iter().map(|w|json!({"name":w.name,"indices":w.indices})).collect::<Vec<_>>(),"minimum_calls_per_batch":MIN_CALLS,"rounds":rows,"warmups":warmups,"summary":summaries,"aa_controls":controls,"paired_comparisons":comparisons,"conditional_models":conditional_models,"setup":setup,"qualification":qualification,"memory_after":memory(),"scope":"single-thread degree-311 evaluator and affine-addition calls with canonical base input, source and target validation, native allocation and canonical 49-byte output; no walk timing","input_conversion":"native inputs imported before queries; output encoding included in each call; one FFI transition per native batch","rust_instrumentation":"existing Rust field/point operation counters remain enabled","no_performance_admission_inferred_from_exit":true});
    serde_json::to_writer_pretty(out_file, &result).unwrap();
    unsafe { ext_finish() };
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    if args.len() == 2 && args[1] == "--self-test" {
        check_ffi(unsafe { ext_self_test() });
        println!(
            "{}",
            unsafe { CStr::from_ptr(ext_info()) }.to_string_lossy()
        );
        return;
    }
    assert!(
        args.len() == 5 && args[1] == "--out" && args[3] == "--samples",
        "usage: external_timing --out NEW_JSON --samples NEW_JSONL"
    );
    run(&args[2], &args[4]);
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn affine_reference_exhaustive_f7() {
        let f = (1..=32)
            .find_map(|c| Field::new(7u32.into(), c).ok())
            .unwrap();
        let curve = Curve {
            f: &f,
            a: Field::zero(),
            b: f.one(),
        };
        let mut points = vec![None];
        for x in 0..7 {
            for y in 0..7 {
                let q = Some((f.constant(x), f.constant(y)));
                if curve.on(&q) {
                    points.push(q);
                }
            }
        }
        assert_eq!(points.len(), 12);
        for u in &points {
            for v in &points {
                assert_eq!(affine_add(u, v, &f.p, &BigUint::zero()), curve.add(u, v));
            }
        }
    }
    #[test]
    fn native_toys_and_encoding() {
        check_ffi(unsafe { ext_self_test() });
        let v: Value =
            serde_json::from_str(unsafe { CStr::from_ptr(ext_info()) }.to_str().unwrap()).unwrap();
        assert_eq!(v["pari_points"], 12);
        assert_eq!(v["pari_additive_pairs"], 144);
        assert_eq!(v["encoding_boundary_cases"], 8);
    }
    #[test]
    fn rust_canonical_encoding() {
        let mut x = Field::zero();
        x[0] = BigUint::from(256u32);
        let mut y = Field::zero();
        y[0] = BigUint::from(255u32);
        let encoded = encode(&Some((x, y)));
        assert_eq!(encoded[0], 4);
        assert_eq!(&encoded[23..25], &[1, 0]);
        assert_eq!(encoded[48], 255);
        assert_eq!(encode(&None), [0; 49]);
    }
}
