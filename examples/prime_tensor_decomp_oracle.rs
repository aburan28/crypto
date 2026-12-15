//! Decomposition-oracle comparison on the frozen prime-field toy fixture:
//! the repository's Gröbner engine (`cryptanalysis::f4_fp`) against exact
//! tensor counting (`cryptanalysis::hashed_ecdl::tensor`) on the same
//! point-decomposition instances.  `research/prime_field_tensor_decomposition_oracle_20261214/`.
//!
//! All instances live on the short-Weierstrass form of the public fixture
//! `curve25519-shaped-fp1019-a5-r251-v1` (`cryptanalysis::ic_coordinate_degree`):
//! `v² = u³ + 5u² + u` over `F_1019`, order-251 subgroup, generator `(328, 796)`.
//! An instance is `(m, FB, x_T)`: find the ordered `x`-tuples in `FB^m` with
//! `S_{m+1}(x_1..x_m, x_T) = 0`; a tuple is *verified* when signs exist with
//! `Σ ε_i P_i = Q`.
//!
//! ```text
//! cargo run --release --example prime_tensor_decomp_oracle -- --list
//! cargo run --release --example prime_tensor_decomp_oracle -- --selftest
//! cargo run --release --example prime_tensor_decomp_oracle -- --instance F2 --method brute
//! cargo run --release --example prime_tensor_decomp_oracle -- --instance F2 --method gb
//! cargo run --release --example prime_tensor_decomp_oracle -- --instance F2 --method t1
//! cargo run --release --example prime_tensor_decomp_oracle -- --instance F2 --method t2
//! cargo run --release --example prime_tensor_decomp_oracle -- --instance F2 --method w1 --rank 16
//! ```
//!
//! Methods: `brute` (ground truth over `FB^m`), `gb` (F4 + substitution on the
//! same equations), `t1` (tensor count of the same equations, built-in
//! functional contraction), `t2` (tensor count of the group-law encoding with
//! signs), `w1`/`w2` (bounded exact variable elimination of the `t1`/`t2`
//! networks).  One JSON line per run.  Toy sizes only.

use crypto_lib::cryptanalysis::f4_fp::{solve, F4Options, Ordering, Poly, Verdict};
use crypto_lib::cryptanalysis::hashed_ecdl::tensor::contraction::Counter;
use crypto_lib::cryptanalysis::hashed_ecdl::tensor::curve::{Curve, Point};
use crypto_lib::cryptanalysis::hashed_ecdl::tensor::encoding::Encoder;
use crypto_lib::cryptanalysis::hashed_ecdl::tensor::width;
use crypto_lib::cryptanalysis::hashed_ecdl::tensor::{BigUint, Limits, Meter};
use crypto_lib::cryptanalysis::ic_coordinate_degree::{
    degree_cas_systems, FIXTURE_A, FIXTURE_P, DEGREE_STUDY_PROTOCOL_SHA256,
};
use crypto_lib::cryptanalysis::semaev_prime_poly::Curve as SummationCurve;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::time::{Duration, Instant};

const GENERATOR: (u64, u64) = (328, 796);
const SUBGROUP_ORDER: u64 = 251;
const COFACTOR: u64 = 4;
const TIME_LIMIT_SECS: u64 = 20 * 60;

struct Instance {
    id: &'static str,
    m: usize,
    /// Short-Weierstrass abscissae of the factor-base points.
    fb: Vec<u64>,
    /// Short-Weierstrass abscissa of the target.
    target_x: u64,
    /// Frozen repository system, when one exists.
    frozen: Option<Vec<Poly>>,
}

fn add(a: u64, b: u64) -> u64 {
    ((a as u128 + b as u128) % FIXTURE_P as u128) as u64
}
fn sub(a: u64, b: u64) -> u64 {
    add(a, FIXTURE_P - b % FIXTURE_P)
}
fn mul(a: u64, b: u64) -> u64 {
    ((a as u128 * b as u128) % FIXTURE_P as u128) as u64
}
fn inv(a: u64) -> u64 {
    let mut result = 1u64;
    let mut base = a % FIXTURE_P;
    let mut exponent = FIXTURE_P - 2;
    while exponent != 0 {
        if exponent & 1 == 1 {
            result = mul(result, base);
        }
        base = mul(base, base);
        exponent >>= 1;
    }
    result
}

/// Short-Weierstrass coefficients of the fixture curve, as in
/// `ic_coordinate_degree::short_weierstrass_system`.
fn short_curve() -> (u64, u64, u64) {
    let shift = mul(FIXTURE_A, inv(3));
    let a2 = mul(FIXTURE_A, FIXTURE_A);
    let a3 = mul(a2, FIXTURE_A);
    let short_a = sub(1, mul(a2, inv(3)));
    let short_b = sub(
        mul(mul(2, a3), inv(27)),
        mul(mul(FIXTURE_A, 1), inv(3)),
    );
    (shift, short_a, short_b)
}

fn on_curve(x: u64, y: u64) -> bool {
    let (_, a, b) = short_curve();
    mul(y, y) == add(add(mul(mul(x, x), x), mul(a, x)), b)
}

fn point_add(p: Option<(u64, u64)>, q: Option<(u64, u64)>) -> Option<(u64, u64)> {
    let (x1, y1) = match p {
        Some(point) => point,
        None => return q,
    };
    let (x2, y2) = match q {
        Some(point) => point,
        None => return p,
    };
    if x1 == x2 && add(y1, y2) == 0 {
        return None;
    }
    let (_, a, _) = short_curve();
    let lambda = if x1 == x2 {
        let num = add(mul(3, mul(x1, x1)), a);
        mul(num, inv(mul(2, y1)))
    } else {
        mul(sub(y2, y1), inv(sub(x2, x1)))
    };
    let x3 = sub(mul(lambda, lambda), add(x1, x2));
    let y3 = sub(mul(lambda, sub(x1, x3)), y1);
    Some((x3, y3))
}

fn scalar_mult(k: u64, p: (u64, u64)) -> Option<(u64, u64)> {
    let mut result = None;
    let mut base = Some(p);
    let mut k = k;
    while k != 0 {
        if k & 1 == 1 {
            result = point_add(result, base);
        }
        base = point_add(base, base);
        k >>= 1;
    }
    result
}

/// The subgroup point with abscissa `x` (short coordinates), preferring the
/// smaller ordinate; `None` when `x` is not on the curve.
fn point_with_x(x: u64) -> Option<(u64, u64)> {
    let (_, a, b) = short_curve();
    let rhs = add(add(mul(mul(x, x), x), mul(a, x)), b);
    let root = (0..FIXTURE_P).find(|&y| mul(y, y) == rhs)?;
    Some((x, root))
}

/// Montgomery fixture coordinates -> short-Weierstrass abscissa.
fn to_x(u: u64) -> u64 {
    add(u, short_curve().0)
}

fn instances() -> Vec<Instance> {
    let (_, a, b) = short_curve();
    let _ = (a, b);
    let mut out = Vec::new();
    // Frozen repository system `weierstrass-x-semaev` (FB = the fixture's two
    // factor points, target [36]G, planted relation [9]G + [27]G = [36]G).
    let frozen = degree_cas_systems()
        .into_iter()
        .find(|system| system.name == "weierstrass-x-semaev")
        .expect("frozen weierstrass-x-semaev system");
    out.push(Instance {
        id: "F2",
        m: 2,
        fb: vec![to_x(60), to_x(134)],
        target_x: to_x(426),
        frozen: Some(frozen.equations.clone()),
    });
    // Deterministic ladder on the same curve: FB = x([i]G), i = 1..v.
    for (id, m, v) in [
        ("L4", 2usize, 4usize),
        ("L8", 2, 8),
        ("L16", 2, 16),
        ("M3L4", 3, 4),
        ("M3L8", 3, 8),
    ] {
        let points: Vec<(u64, u64)> = (1..=v as u64)
            .map(|i| scalar_mult(i, (to_x(GENERATOR.0), GENERATOR.1)).expect("subgroup point"))
            .collect();
        let fb: Vec<u64> = points.iter().map(|p| p.0).collect();
        assert!(fb.iter().all(|&x| on_curve(x, point_with_x(x).unwrap().1)));
        let planted_sum = points.iter().take(m).copied().fold(None, |acc, p| point_add(acc, Some(p)));
        let other = scalar_mult(100, (to_x(GENERATOR.0), GENERATOR.1)).expect("subgroup point");
        for planted in [true, false] {
            let target = if planted { planted_sum.expect("planted sum") } else { other };
            assert!(on_curve(target.0, target.1));
            out.push(Instance {
                id: if planted {
                    match (id, m, v) {
                        ("L4", 2, 4) => "L4",
                        ("L8", 2, 8) => "L8",
                        ("L16", 2, 16) => "L16",
                        ("M3L4", 3, 4) => "M3L4",
                        ("M3L8", 3, 8) => "M3L8",
                        _ => unreachable!(),
                    }
                } else {
                    match (id, m, v) {
                        ("L4", 2, 4) => "L4o",
                        ("L8", 2, 8) => "L8o",
                        ("L16", 2, 16) => "L16o",
                        ("M3L4", 3, 4) => "M3L4o",
                        ("M3L8", 3, 8) => "M3L8o",
                        _ => unreachable!(),
                    }
                },
                m,
                fb: fb.clone(),
                target_x: target.0,
                frozen: None,
            });
        }
    }
    out
}

/// Build the same polynomial system the Gröbner engine solves:
/// `F(x_i) = 0` for every summand and `S_{m+1}(x_1..x_m, x_T) = 0`.
fn build_system(instance: &Instance) -> Vec<Poly> {
    let (_, a, b) = short_curve();
    let summation = SummationCurve::new(FIXTURE_P, a, b);
    let m = instance.m;
    let mut polys: Vec<Poly> = Vec::new();
    for i in 0..m {
        // F(X) = prod (X - r), expanded coefficient-wise, lowest first.
        let mut coeffs = vec![1u64];
        for &r in &instance.fb {
            let mut next = vec![0u64; coeffs.len() + 1];
            for (d, &c) in coeffs.iter().enumerate() {
                next[d + 1] = add(next[d + 1], c);
                next[d] = sub(next[d], mul(c, r));
            }
            coeffs = next;
        }
        polys.push(
            coeffs
                .iter()
                .enumerate()
                .filter(|(_, &c)| c != 0)
                .map(|(d, &c)| {
                    let mut exps = vec![0u32; m];
                    exps[i] = d as u32;
                    (exps, c)
                })
                .collect(),
        );
    }
    let dense = summation.summation_poly(m, instance.target_x);
    polys.push(
        dense
            .support()
            .into_iter()
            .filter(|e| dense.coeff(e) != 0)
            .map(|e| (e.iter().map(|&x| x as u32).collect(), dense.coeff(&e)))
            .collect(),
    );
    polys
}

/// Ground truth over `FB^m`: system solutions, verified tuples, signed tuples.
fn brute_force(instance: &Instance) -> (u64, u64, u64, Vec<Vec<u64>>) {
    let (_, a, b) = short_curve();
    let summation = SummationCurve::new(FIXTURE_P, a, b);
    let target = point_with_x(instance.target_x).expect("target on curve");
    let m = instance.m;
    let v = instance.fb.len();
    let mut system = 0u64;
    let mut verified = 0u64;
    let mut signed = 0u64;
    let mut witnesses = Vec::new();
    let mut tuple = vec![0usize; m];
    loop {
        let xs: Vec<u64> = tuple.iter().map(|&i| instance.fb[i]).collect();
        if summation.summation(&xs, instance.target_x) == 0 {
            system += 1;
            let mut signs = 0u64;
            for mask in 0..(1u64 << m) {
                let mut acc = None;
                for i in 0..m {
                    let p = point_with_x(xs[i]).expect("factor-base point");
                    let p = if mask >> i & 1 == 1 { (p.0, sub(0, p.1)) } else { p };
                    acc = point_add(acc, Some(p));
                }
                if acc == Some(target) {
                    signs += 1;
                }
            }
            if signs > 0 {
                verified += 1;
                signed += signs;
                witnesses.push(xs);
            }
        }
        // mixed-radix odometer over FB^m
        let mut carry = true;
        for slot in tuple.iter_mut() {
            if carry {
                if *slot + 1 < v {
                    *slot += 1;
                    carry = false;
                } else {
                    *slot = 0;
                }
            }
        }
        if carry {
            break;
        }
    }
    (system, verified, signed, witnesses)
}

fn tensor_curve(meter: &mut Meter) -> Curve {
    let (shift, a, b) = short_curve();
    Curve::with_cofactor(
        FIXTURE_P.into(),
        a.into(),
        b.into(),
        SUBGROUP_ORDER.into(),
        COFACTOR.into(),
        Point::Affine {
            x: to_x(GENERATOR.0).into(),
            y: GENERATOR.1.into(),
        },
        meter,
    )
    .expect("fixture curve certificate")
}

fn membership(encoder: &mut Encoder, x: &crypto_lib::cryptanalysis::hashed_ecdl::tensor::network::Word, fb: &[u64], meter: &Meter) -> crypto_lib::cryptanalysis::hashed_ecdl::tensor::Result<()> {
    let p: BigUint = FIXTURE_P.into();
    let width = 10;
    let mut product = encoder
        .modular_subtract(x, &Encoder::constant(width, &fb[0].into())?, &p, meter)?;
    for &r in &fb[1..] {
        let factor = encoder.modular_subtract(x, &Encoder::constant(width, &r.into())?, &p, meter)?;
        product = encoder.modular_multiply(&product, &factor, &p, meter)?;
    }
    let zero = encoder.zero_test(&product, meter)?;
    encoder.assert_equal(&zero, &Encoder::constant(1, &1u8.into())?, meter)
}

fn canonical(encoder: &mut Encoder, x: &crypto_lib::cryptanalysis::hashed_ecdl::tensor::network::Word, meter: &Meter) -> crypto_lib::cryptanalysis::hashed_ecdl::tensor::Result<()> {
    let less = encoder.less_than(x, &Encoder::constant(10, &FIXTURE_P.into())?, meter)?;
    encoder.assert_equal(&less, &Encoder::constant(1, &1u8.into())?, meter)
}

/// `t1`: the same equations as the Gröbner system, as a Boolean network.
fn network_t1(instance: &Instance, meter: &mut Meter) -> crypto_lib::cryptanalysis::hashed_ecdl::tensor::Result<crypto_lib::cryptanalysis::hashed_ecdl::tensor::network::Network> {
    assert_eq!(instance.m, 2, "t1 encodes S_3 only");
    let curve = tensor_curve(meter);
    let mut encoder = Encoder::new();
    let x1 = encoder.input_word(10, meter)?;
    let x2 = encoder.input_word(10, meter)?;
    for x in [&x1, &x2] {
        canonical(&mut encoder, x, meter)?;
        membership(&mut encoder, x, &instance.fb, meter)?;
    }
    let target = Encoder::constant(10, &instance.target_x.into())?;
    encoder.semaev_s3_zero(&curve, &x1, &x2, &target, meter)?;
    encoder.mark_interface(&x1, meter)?;
    encoder.mark_interface(&x2, meter)?;
    encoder.finish(meter)
}

/// `t2`: the group law with signs: `P_1 + ... + P_m = Q`, `x(P_i) in FB`.
fn network_t2(instance: &Instance, meter: &mut Meter) -> crypto_lib::cryptanalysis::hashed_ecdl::tensor::Result<crypto_lib::cryptanalysis::hashed_ecdl::tensor::network::Network> {
    let curve = tensor_curve(meter);
    let target = point_with_x(instance.target_x).expect("target on curve");
    let mut encoder = Encoder::new();
    let mut points = Vec::new();
    for _ in 0..instance.m {
        let point = encoder.input_point(&curve, false, meter)?;
        membership(&mut encoder, &point.x, &instance.fb, meter)?;
        encoder.mark_interface(&point.x, meter)?;
        points.push(point);
    }
    let mut acc = points[0].clone();
    for point in &points[1..] {
        acc = encoder.point_add(&curve, &acc, point, meter)?;
    }
    let constant = Encoder::constant_point(&curve, &Point::Affine {
        x: target.0.into(),
        y: target.1.into(),
    })?;
    encoder.assert_point_equal(&acc, &constant, meter)?;
    encoder.finish(meter)
}

fn word_value(bits: &[bool]) -> u64 {
    bits.iter().rev().fold(0u64, |acc, &b| acc << 1 | u64::from(b))
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let flag = |name: &str| args.iter().position(|a| a == name).and_then(|i| args.get(i + 1)).cloned();
    let all = instances();
    if args.contains(&"--list".to_string()) {
        for instance in &all {
            let system = build_system(instance);
            println!(
                "{}",
                json!({
                    "id": instance.id, "m": instance.m, "fb_size": instance.fb.len(),
                    "fb": instance.fb, "target_x": instance.target_x,
                    "terms": system.iter().map(|p| p.len()).collect::<Vec<_>>(),
                    "system_sha256": system_hash(&system),
                    "frozen": instance.frozen.is_some(),
                })
            );
        }
        return;
    }
    if args.contains(&"--selftest".to_string()) {
        selftest();
        return;
    }
    if let Some(dir) = flag("--table") {
        return table(&dir);
    }
    let id = flag("--instance").expect("--instance");
    let method = flag("--method").expect("--method");
    let instance = all.iter().find(|i| i.id == id).expect("unknown instance");
    let rank: usize = flag("--rank").and_then(|r| r.parse().ok()).unwrap_or(16);
    let started = Instant::now();
    let mut record = json!({
        "instance": instance.id, "method": method, "m": instance.m,
        "fb_size": instance.fb.len(), "target_x": instance.target_x,
        "system_sha256": system_hash(&build_system(instance)),
        "fixture": "curve25519-shaped-fp1019-a5-r251-v1",
        "degree_study_protocol_sha256": DEGREE_STUDY_PROTOCOL_SHA256,
        "time_limit_s": TIME_LIMIT_SECS,
    });
    let limits = Limits {
        steps: 4_000_000_000,
        vector: 1_000_000_000,
        bits: 1_000_000,
    };
    match method.as_str() {
        "brute" => {
            let (system, verified, signed, witnesses) = brute_force(instance);
            record["system_solutions"] = system.into();
            record["verified_tuples"] = verified.into();
            record["signed_tuples"] = signed.into();
            record["witnesses"] = json!(witnesses);
        }
        "gb" => {
            let system = match &instance.frozen {
                Some(frozen) => {
                    // The frozen repository system must equal the rebuilt one.
                    assert_eq!(normalize(frozen), normalize(&build_system(instance)));
                    frozen.clone()
                }
                None => build_system(instance),
            };
            let mut options = F4Options::new(Ordering::Grevlex, 16);
            options.deadline = Some(started + Duration::from_secs(TIME_LIMIT_SECS));
            let report = solve(&system, instance.m, FIXTURE_P, &options);
            let solutions = match &report.verdict {
                Verdict::Solutions(s) => s.clone(),
                _ => Vec::new(),
            };
            let (_, _, _, witnesses) = brute_force(instance);
            let verified = solutions
                .iter()
                .filter(|s| witnesses.iter().any(|w| w.as_slice() == s.as_slice()))
                .count();
            record["verdict"] = json!(match report.verdict {
                Verdict::Solutions(_) => "solutions",
                Verdict::Inconsistent => "inconsistent",
                Verdict::Undetermined => "undetermined",
            });
            record["system_solutions"] = solutions.len().into();
            record["solutions"] = json!(solutions);
            record["verified_tuples"] = verified.into();
            record["field_ops"] = report.field_ops.into();
            record["solving_degree"] = report.solving_degree.into();
            record["max_rows"] = report.max_rows.into();
            record["max_cols"] = report.max_cols.into();
            record["f4_runs"] = report.f4_runs.into();
            record["timed_out"] = report.timed_out.into();
            record["candidates_rejected"] = report.candidates_rejected.into();
            record["wall_ms"] = (report.recursion_total_ns / 1_000_000).into();
        }
        "t1" | "t2" => {
            let mut meter = Meter::new(limits.clone());
            let build_start = Instant::now();
            let network = match method.as_str() {
                "t1" => network_t1(instance, &mut meter),
                _ => network_t2(instance, &mut meter),
            };
            let network = match network {
                Ok(network) => network,
                Err(error) => {
                    record["error"] = format!("{error}").into();
                    record["phase"] = "build".into();
                    println!("{record}");
                    return;
                }
            };
            record["build_ms"] = (build_start.elapsed().as_millis() as u64).into();
            record["edges"] = network.edge_count().into();
            record["vertices"] = network.vertex_count().into();
            record["max_degree"] = network.maximum_degree().into();
            let pins = vec![None; network.edge_count()];
            let mut counter = Counter::default();
            let count_start = Instant::now();
            match counter.count(&network, &pins, &mut meter) {
                Ok(count) => {
                    record["count"] = count.to_string().into();
                    record["count_ms"] = (count_start.elapsed().as_millis() as u64).into();
                }
                Err(error) => record["error"] = format!("{error}").into(),
            }
            record["backend"] = format!("{:?}", counter.statistics.last_backend).into();
            record["meter_steps"] = meter.used.into();
            record["functional_assignments"] = counter.statistics.functional_assignments.into();
            record["functional_pruned_blocks"] = counter.statistics.functional_pruned_blocks.into();
            record["edge_assignments"] = counter.statistics.edge_assignments.into();
            // One witness through the same counter, decoded to x-coordinates.
            let mut witness_meter = Meter::new(limits.clone());
            let mut witness_counter = Counter::default();
            // `witness` returns the least interface word: the marked x words.
            match witness_counter.witness(&network, &pins, &mut witness_meter) {
                Ok(Some(assignment)) => {
                    let xs: Vec<u64> = (0..instance.m)
                        .map(|i| word_value(&assignment[i * 10..i * 10 + 10]))
                        .collect();
                    record["witness_x"] = json!(xs);
                    record["witness_verified"] = verify_tuple(instance, &xs).into();
                }
                Ok(None) => record["witness_x"] = Value::Null,
                Err(error) => record["witness_error"] = format!("{error}").into(),
            }
        }
        "w1" | "w2" => {
            let mut meter = Meter::new(limits.clone());
            let network = match method.as_str() {
                "w1" => network_t1(instance, &mut meter),
                _ => network_t2(instance, &mut meter),
            };
            let network = match network {
                Ok(network) => network,
                Err(error) => {
                    record["error"] = format!("{error}").into();
                    record["phase"] = "build".into();
                    println!("{record}");
                    return;
                }
            };
            record["edges"] = network.edge_count().into();
            record["vertices"] = network.vertex_count().into();
            let pins = vec![None; network.edge_count()];
            let policy = width::Policy {
                maximum_rank: rank,
                maximum_slices: 16,
            };
            let plan_start = Instant::now();
            match width::plan(&network, &pins, &policy, &mut meter) {
                Ok(plan) => {
                    record["plan_rank"] = plan.maximum_rank.into();
                    record["plan_slices"] = plan.slices.len().into();
                    record["plan_ms"] = (plan_start.elapsed().as_millis() as u64).into();
                    let count_start = Instant::now();
                    match width::count(&network, &pins, &plan, &mut meter) {
                        Ok(count) => {
                            record["count"] = count.to_string().into();
                            record["count_ms"] = (count_start.elapsed().as_millis() as u64).into();
                        }
                        Err(error) => record["error"] = format!("{error}").into(),
                    }
                }
                Err(error) => {
                    record["plan_error"] = format!("{error}").into();
                }
            }
            record["policy_rank"] = rank.into();
            record["meter_steps"] = meter.used.into();
        }
        other => panic!("unknown method {other}"),
    }
    record["total_ms"] = (started.elapsed().as_millis() as u64).into();
    println!("{record}");
}

/// Markdown table of one `runs/` directory (the report's table), from the raw
/// JSON records only. Missing, empty or failed records are printed as such.
fn table(dir: &str) {
    // A record that exists but holds no JSON line is a run that produced no
    // output before its limit; it is kept distinct from a run that was not made.
    let present = |name: &str| -> bool { std::path::Path::new(dir).join(format!("{name}.json")).exists() };
    let load = |name: &str| -> Option<Value> {
        std::fs::read_to_string(std::path::Path::new(dir).join(format!("{name}.json")))
            .ok()
            .and_then(|text| serde_json::from_str(&text).ok())
    };
    let missing = |name: &str| -> String {
        if present(name) { "no output before the 1200 s limit".into() } else { "not run".into() }
    };
    let n = |v: &Value, key: &str| -> String {
        match v.get(key) {
            Some(Value::Number(number)) => number.to_string(),
            Some(Value::String(text)) => text.clone(),
            _ => "-".into(),
        }
    };
    println!("| instance | m | FB | reference (system / verified / signed) | Gröbner `f4_fp`: solutions, agree, F_p multiplies, degree, wall ms | tensor `t1` (same equations): count, agree, assignments, meter steps, wall ms | tensor `t2` (group law, signs): count, agree, assignments, meter steps, wall ms | exact elimination `w1` / `w2` |");
    println!("|:--|--:|--:|:--|:--|:--|:--|:--|");
    for instance in instances() {
        let id = instance.id;
        let brute = load(&format!("{id}.brute"));
        let gb = load(&format!("{id}.gb"));
        let t1 = load(&format!("{id}.t1"));
        let t2 = load(&format!("{id}.t2"));
        let reference = brute
            .as_ref()
            .map(|b| format!("{} / {} / {}", n(b, "system_solutions"), n(b, "verified_tuples"), n(b, "signed_tuples")))
            .unwrap_or_else(|| missing(&format!("{id}.brute")));
        let agree = |v: &Option<Value>, key: &str, expected: &Option<Value>, expected_key: &str| -> String {
            match (v, expected) {
                (Some(v), Some(e)) if !v.get("error").is_some() && v.get(key).is_some() && e.get(expected_key).is_some() => {
                    if n(v, key) == n(e, expected_key) { "yes".into() } else { "NO".into() }
                }
                _ => "-".into(),
            }
        };
        let cell = |v: &Option<Value>, key: &str| -> String {
            v.as_ref().map(|v| n(v, key)).unwrap_or_else(|| "missing".into())
        };
        let status = |name: &str| -> String {
            let v = load(name);
            match &v {
                None => missing(name),
                Some(v) => match (v.get("error"), v.get("plan_error")) {
                    (Some(e), _) | (_, Some(e)) => e.as_str().unwrap_or("").to_string(),
                    _ => format!("rank {} with {} cut bits", n(v, "plan_rank"), n(v, "plan_slices")),
                },
            }
        };
        let gb_cell = match &gb {
            Some(g) => format!("{}, {}, {}, {}, {}", n(g, "system_solutions"), agree(&gb, "system_solutions", &brute, "system_solutions"), n(g, "field_ops"), n(g, "solving_degree"), n(g, "total_ms")),
            None => missing(&format!("{id}.gb")),
        };
        let t1_cell = match &t1 {
            Some(t) => format!("{}, {}, {}, {}, {}", n(t, "count"), agree(&t1, "count", &brute, "system_solutions"), n(t, "functional_assignments"), n(t, "meter_steps"), n(t, "count_ms")),
            None => missing(&format!("{id}.t1")),
        };
        let t2_cell = match &t2 {
            Some(t) => format!("{}, {}, {}, {}, {}", n(t, "count"), agree(&t2, "count", &brute, "signed_tuples"), n(t, "functional_assignments"), n(t, "meter_steps"), n(t, "count_ms")),
            None => missing(&format!("{id}.t2")),
        };
        let w = |method: &str| -> String {
            format!(
                "{}; rank 20: {}",
                status(&format!("{id}.{method}")),
                status(&format!("{id}.{method}r20"))
            )
        };
        println!(
            "| `{id}` | {} | {} | {} | {} | {} | {} | {} / {} |",
            instance.m,
            instance.fb.len(),
            reference,
            gb_cell,
            t1_cell,
            t2_cell,
            if instance.m == 2 { w("w1") } else { "not encoded (no S_4 gadget)".into() },
            w("w2")
        );
    }
}

fn verify_tuple(instance: &Instance, xs: &[u64]) -> bool {
    let target = point_with_x(instance.target_x).expect("target on curve");
    let m = instance.m;
    (0..(1u64 << m)).any(|mask| {
        let mut acc = None;
        for i in 0..m {
            if instance.fb.iter().any(|&f| f == xs[i]) {
                let p = point_with_x(xs[i]).expect("factor-base point");
                let p = if mask >> i & 1 == 1 { (p.0, sub(0, p.1)) } else { p };
                acc = point_add(acc, Some(p));
            } else {
                return false;
            }
        }
        acc == Some(target)
    })
}

fn normalize(polys: &[Poly]) -> Vec<Poly> {
    let mut out: Vec<Poly> = polys
        .iter()
        .map(|p| {
            let mut p: Poly = p.iter().filter(|(_, c)| *c != 0).cloned().collect();
            p.sort();
            // leading coefficient 1
            let lead = p.last().expect("nonempty").1;
            p.iter().map(|(e, c)| (e.clone(), mul(*c, inv(lead)))).collect()
        })
        .collect();
    out.sort();
    out
}

fn system_hash(system: &[Poly]) -> String {
    let mut hasher = Sha256::new();
    for poly in system {
        for (exps, coeff) in poly {
            hasher.update(format!("{}:{};", exps.iter().map(u32::to_string).collect::<Vec<_>>().join(","), coeff));
        }
        hasher.update("|");
    }
    hex::encode(hasher.finalize())
}

fn selftest() {
    let g = (to_x(GENERATOR.0), GENERATOR.1);
    assert!(on_curve(g.0, g.1), "generator on the short-Weierstrass curve");
    let left = scalar_mult(9, g).expect("[9]G");
    let right = scalar_mult(27, g).expect("[27]G");
    let target = scalar_mult(36, g).expect("[36]G");
    assert_eq!(left, (to_x(60), 848), "fixture [9]G");
    assert_eq!(right, (to_x(134), 660), "fixture [27]G");
    assert_eq!(target, (to_x(426), 192), "fixture [36]G");
    assert_eq!(point_add(Some(left), Some(right)), Some(target), "[9]G + [27]G = [36]G");
    assert_eq!(scalar_mult(SUBGROUP_ORDER, g), None, "[251]G = O");
    let (_, a, b) = short_curve();
    let summation = SummationCurve::new(FIXTURE_P, a, b);
    assert_eq!(summation.s3(left.0, right.0, target.0), 0, "S_3 on the planted relation");
    // S_3 vanishes on every collinear triple checked against the group law.
    let mut checked = 0;
    for i in 1..40u64 {
        for j in 1..40u64 {
            let p = scalar_mult(i, g).unwrap();
            let q = scalar_mult(j, g).unwrap();
            if let Some(r) = point_add(Some(p), Some(q)) {
                assert_eq!(summation.s3(p.0, q.0, r.0), 0);
                checked += 1;
            }
        }
    }
    assert!(checked > 1000);
    println!("{}", json!({"selftest": "ok", "collinear_triples": checked}));
}
