//! Index-and-sign tensor encoding of point decomposition on the PR #8327 toy
//! instances, measured beside the Gröbner figures recorded there.
//! `research/prime_field_tensor_index_sign_20261214/`.
//!
//! Each summand is a factor-base index (a free binary word, or a free one-hot
//! vector) and a free sign bit. A table lookup built from the
//! `hashed-ecdl-tensor` `Encoder` Boolean gadgets maps the index to the
//! coordinates of the factor-base point, the sign bit selects `±P`, and the
//! group law (`Encoder::point_add`) is evaluated on the looked-up coordinates.
//! The count of the network is the number of signed tuples
//! `(x_1..x_m, ε_1..ε_m)` with `Σ ε_i P_i = Q`, the answer definition of PR
//! #8327.  Instances and fixture are those of `prime_tensor_decomp_oracle`.
//!
//! ```text
//! cargo run --release --example prime_tensor_index_sign -- --selftest
//! cargo run --release --example prime_tensor_index_sign -- --instance F2 --method brute
//! cargo run --release --example prime_tensor_index_sign -- --instance F2 --method ix
//! cargo run --release --example prime_tensor_index_sign -- --instance F2 --method oh
//! cargo run --release --example prime_tensor_index_sign -- --instance M3L8 --method ixd
//! cargo run --release --example prime_tensor_index_sign -- --table research/prime_field_tensor_index_sign_20261214/runs
//! ```
//!
//! Methods: `brute` (reference over `FB^m` and all sign vectors), `ix` (binary
//! index), `oh` (one-hot index), `ixd` (binary index, distinct tuples listed
//! by blocking, each verified on the curve).  One JSON line per run.  Toy
//! sizes only; no crate source is changed.

use crypto_lib::cryptanalysis::hashed_ecdl::tensor::contraction::Counter;
use crypto_lib::cryptanalysis::hashed_ecdl::tensor::curve::{Curve, Point};
use crypto_lib::cryptanalysis::hashed_ecdl::tensor::encoding::{Encoder, PointWords};
use crypto_lib::cryptanalysis::hashed_ecdl::tensor::network::{Network, Word};
use crypto_lib::cryptanalysis::hashed_ecdl::tensor::{BigUint, Limits, Meter};
use crypto_lib::cryptanalysis::ic_coordinate_degree::{FIXTURE_A, FIXTURE_P};
use crypto_lib::cryptanalysis::semaev_prime_poly::Curve as SummationCurve;
use serde_json::{json, Value};
use std::time::{Duration, Instant};

const GENERATOR: (u64, u64) = (328, 796);
const SUBGROUP_ORDER: u64 = 251;
const COFACTOR: u64 = 4;
const TIME_LIMIT_SECS: u64 = 20 * 60;
/// Bit width of a coordinate word on the fixture (`p = 1019` needs 10).
const WIDTH: usize = 10;

/// How the free index of a summand is represented.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Index {
    /// `ceil(log2 |FB|)` free bits; a minterm per table row.
    Binary,
    /// `|FB|` free bits constrained to exactly one.
    OneHot,
}

impl Index {
    fn name(self) -> &'static str {
        match self {
            Index::Binary => "ix",
            Index::OneHot => "oh",
        }
    }
    fn parse(name: &str) -> Option<(Index, bool)> {
        match name {
            "ix" => Some((Index::Binary, false)),
            "oh" => Some((Index::OneHot, false)),
            "ixd" => Some((Index::Binary, true)),
            _ => None,
        }
    }
    /// Free bits of the index word of one summand.
    fn bits(self, base_size: usize) -> usize {
        match self {
            Index::Binary => usize::max((base_size - 1).max(1).leading_zeros().wrapping_neg() as usize, 1) if base_size > 2 else 1,
            Index::OneHot => base_size,
        }
    }
}

struct Instance {
    id: &'static str,
    m: usize,
    /// Factor-base points on the short-Weierstrass form, index order.
    fb: Vec<(u64, u64)>,
    /// Target point (the one with the smaller ordinate, as in PR #8327).
    target: (u64, u64),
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
    let short_b = sub(mul(mul(2, a3), inv(27)), mul(FIXTURE_A, inv(3)));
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
        mul(add(mul(3, mul(x1, x1)), a), inv(mul(2, y1)))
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

/// The curve point with abscissa `x`, smaller ordinate; `None` if none.
fn point_with_x(x: u64) -> Option<(u64, u64)> {
    let (_, a, b) = short_curve();
    let rhs = add(add(mul(mul(x, x), x), mul(a, x)), b);
    (0..FIXTURE_P).find(|&y| mul(y, y) == rhs).map(|y| (x, y))
}

/// Montgomery fixture abscissa -> short-Weierstrass abscissa.
fn to_x(u: u64) -> u64 {
    add(u, short_curve().0)
}

fn generator() -> (u64, u64) {
    (to_x(GENERATOR.0), GENERATOR.1)
}

/// The eleven instances of PR #8327, `PROTOCOL.md` there.
fn instances() -> Vec<Instance> {
    let g = generator();
    let mut out = Vec::new();
    let fixture = Instance {
        id: "F2",
        m: 2,
        fb: vec![scalar_mult(9, g).unwrap(), scalar_mult(27, g).unwrap()],
        target: scalar_mult(36, g).unwrap(),
    };
    out.push(fixture);
    let other = scalar_mult(100, g).expect("subgroup point");
    for (m, v) in [(2usize, 4usize), (2, 8), (2, 16), (3, 4), (3, 8)] {
        let fb: Vec<(u64, u64)> = (1..=v as u64).map(|i| scalar_mult(i, g).unwrap()).collect();
        let planted = fb.iter().take(m).copied().fold(None, |acc, p| point_add(acc, Some(p)));
        let mut push = |id: &'static str, target: (u64, u64)| {
            assert!(on_curve(target.0, target.1));
            assert!(fb.iter().all(|&p| p == point_with_x(p.0).unwrap() || p.1 == sub(0, point_with_x(p.0).unwrap().1)));
            out.push(Instance { id, m, fb: fb.clone(), target });
        };
        let (planted_id, other_id) = match (m, v) {
            (2, 4) => ("L4", "L4o"),
            (2, 8) => ("L8", "L8o"),
            (2, 16) => ("L16", "L16o"),
            (3, 4) => ("M3L4", "M3L4o"),
            (3, 8) => ("M3L8", "M3L8o"),
            _ => unreachable!(),
        };
        push(planted_id, planted.expect("planted sum"));
        push(other_id, other);
    }
    out
}

/// Reference: every signed tuple `(indices, signs)` with `Σ ε_i P_i = Q`.
/// Returns (signed tuples, distinct index tuples, the tuples in order).
fn brute_force(instance: &Instance) -> (u64, u64, Vec<Vec<usize>>) {
    let mut signed = 0u64;
    let mut tuples = Vec::new();
    let m = instance.m;
    let mut tuple = vec![0usize; m];
    loop {
        let mut hits = 0u64;
        for mask in 0..(1u64 << m) {
            let mut acc = None;
            for (i, &j) in tuple.iter().enumerate() {
                let mut p = instance.fb[j];
                if mask >> i & 1 == 1 {
                    p.1 = sub(0, p.1);
                }
                acc = point_add(acc, Some(p));
            }
            if acc == Some(instance.target) {
                hits += 1;
            }
        }
        if hits > 0 {
            signed += hits;
            tuples.push(tuple.clone());
        }
        let mut carry = true;
        for slot in tuple.iter_mut() {
            if carry {
                if *slot + 1 < instance.fb.len() {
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
    (signed, tuples.len() as u64, tuples)
}

fn tensor_curve(meter: &mut Meter) -> Curve {
    let (_, a, b) = short_curve();
    Curve::with_cofactor(
        FIXTURE_P.into(),
        a.into(),
        b.into(),
        SUBGROUP_ORDER.into(),
        COFACTOR.into(),
        Point::Affine { x: to_x(GENERATOR.0).into(), y: GENERATOR.1.into() },
        meter,
    )
    .expect("fixture curve certificate")
}

fn one() -> Result<Word, crypto_lib::cryptanalysis::hashed_ecdl::tensor::Error> {
    Encoder::constant(1, &1u8.into())
}
fn zero() -> Result<Word, crypto_lib::cryptanalysis::hashed_ecdl::tensor::Error> {
    Encoder::constant(1, &0u8.into())
}

type Result<T> = crypto_lib::cryptanalysis::hashed_ecdl::tensor::Result<T>;

/// OR of a list of one-bit words, empty = 0.
fn or_all(encoder: &mut Encoder, bits: &[Word], meter: &Meter) -> Result<Word> {
    let mut acc = zero()?;
    for bit in bits {
        acc = encoder.or(&acc, bit, meter)?;
    }
    Ok(acc)
}

/// AND of a list of one-bit words, empty = 1.
fn and_all(encoder: &mut Encoder, bits: &[Word], meter: &Meter) -> Result<Word> {
    let mut acc = one()?;
    for bit in bits {
        acc = encoder.and(&acc, bit, meter)?;
    }
    Ok(acc)
}

/// Free index word of one summand and, for every table row `j`, a one-bit word
/// `sel_j` that is 1 exactly when the index is `j`.
fn index_selectors(
    encoder: &mut Encoder,
    index: Index,
    base_size: usize,
    meter: &Meter,
) -> Result<(Word, Vec<Word>)> {
    let width = index.bits(base_size);
    let word = encoder.input_word(width, meter)?;
    let selectors = match index {
        Index::Binary => {
            if base_size < (1 << width) {
                // The index must name a table row.
                let less = encoder.less_than(&word, &Encoder::constant(width, &base_size.into())?, meter)?;
                encoder.assert_equal(&less, &one()?, meter)?;
            }
            let negated: Vec<Word> = (0..width)
                .map(|k| encoder.not(&word.bit(k).expect("bit"), meter))
                .collect::<Result<_>>()?;
            (0..base_size)
                .map(|j| {
                    let literals: Vec<Word> = (0..width)
                        .map(|k| if j >> k & 1 == 1 { word.bit(k).expect("bit") } else { negated[k].clone() })
                        .collect();
                    and_all(encoder, &literals, meter)
                })
                .collect::<Result<_>>()?
        }
        Index::OneHot => {
            let bits: Vec<Word> = (0..width).map(|_| encoder.input_word(1, meter)).collect();
            // Exactly one selector is set: their sum as integers is 1.
            let mut sum = Encoder::constant(1, &0u8.into())?;
            let mut sum_width = 1usize;
            for bit in &bits {
                let padded = Encoder::pad(bit, sum_width)?;
                let next = encoder.integer_add(&sum, &padded, meter)?;
                sum_width = next.width();
                sum = next;
            }
            encoder.assert_equal(&sum, &Encoder::constant(sum_width, &1u8.into())?, meter)?;
            bits
        }
    };
    Ok((word, selectors))
}

/// Table lookup: coordinate bit `k` of the selected row. With one-bit
/// selectors `sel_j` and public table bits `t_{j,k}` the bit is
/// `OR_j (sel_j AND t_{j,k})`; `Encoder::and` folds a constant operand, so a
/// row contributes its selector or nothing.
fn lookup(encoder: &mut Encoder, selectors: &[Word], table: &[Vec<u64>], meter: &Meter) -> Result<Word> {
    let mut bits = Vec::with_capacity(WIDTH);
    for k in 0..WIDTH {
        let chosen: Vec<Word> = selectors
            .iter()
            .zip(table)
            .filter(|(_, value)| value >> k & 1 == 1)
            .map(|(sel, _)| sel.clone())
            .collect();
        let bit = if chosen.len() == table.len() { one()? } else { or_all(encoder, &chosen, meter)? };
        bits.push(bit);
    }
    Ok(Word(bits))
}

/// The summand point: the looked-up row, with `y` replaced by `-y` when the
/// free sign bit is 1.  Returns the index word, the sign bit and the point.
fn summand(encoder: &mut Encoder, index: Index, fb: &[(u64, u64)], meter: &Meter) -> Result<(Word, Word, PointWords)> {
    let (word, selectors) = index_selectors(encoder, index, fb.len(), meter)?;
    let sign = encoder.input_word(1, meter)?;
    let xs: Vec<u64> = fb.iter().map(|p| p.0).collect();
    let ys: Vec<u64> = fb.iter().map(|p| p.1).collect();
    let negated: Vec<u64> = ys.iter().map(|&y| sub(0, y)).collect();
    let x = lookup(encoder, &selectors, &xs, meter)?;
    let y = lookup(encoder, &selectors, &ys, meter)?;
    let minus_y = lookup(encoder, &selectors, &negated, meter)?;
    let not_sign = encoder.not(&sign, meter)?;
    let chosen = |encoder: &mut Encoder, k: usize| -> Result<Word> {
        let a = encoder.and(&sign, &minus_y.bit(k).expect("bit"), meter)?;
        let b = encoder.and(&not_sign, &y.bit(k).expect("bit"), meter)?;
        encoder.or(&a, &b, meter)
    };
    let mut y_bits = Vec::with_capacity(WIDTH);
    for k in 0..WIDTH {
        y_bits.push(chosen(encoder, k)?);
    }
    let point = PointWords { infinity: zero()?, x, y: Word(y_bits) };
    Ok((word, sign, point))
}

/// Constraint: `word != tuple` (bitwise).  All-constant words are rejected,
/// since the caller always blocks against a free index.
fn block(encoder: &mut Encoder, word: &Word, tuple: &[usize], meter: &Meter) -> Result<()> {
    let mut differences = Vec::new();
    for k in 0..word.width() {
        let bit = word.bit(k).expect("bit");
        differences.push(if tuple.iter().any(|t| t >> k & 1 == 1) {
            encoder.not(&bit, meter)?
        } else {
            bit
        });
    }
    let differs = or_all(encoder, &differences, meter)?;
    encoder.assert_equal(&differs, &one()?, meter)
}

/// The network of an instance: `m` summands, added, required to equal `Q`.
/// `blocked` tuples are excluded (distinct-tuple listing).
fn network(instance: &Instance, index: Index, blocked: &[Vec<usize>], meter: &mut Meter) -> Result<(Network, Vec<Word>, Vec<Word>)> {
    let curve = tensor_curve(meter);
    let mut encoder = Encoder::new();
    let mut words = Vec::new();
    let mut signs = Vec::new();
    let mut points = Vec::new();
    for _ in 0..instance.m {
        let (word, sign, point) = summand(&mut encoder, index, &instance.fb, meter)?;
        encoder.mark_interface(&word, meter)?;
        encoder.mark_interface(&sign, meter)?;
        words.push(word);
        signs.push(sign);
        points.push(point);
    }
    let mut acc = points[0].clone();
    for point in &points[1..] {
        acc = encoder.point_add(&curve, &acc, point, meter)?;
    }
    let constant = Encoder::constant_point(&curve, &Point::Affine { x: instance.target.0.into(), y: instance.target.1.into() })?;
    encoder.assert_point_equal(&acc, &constant, meter)?;
    for tuple in blocked {
        for (word, &t) in words.iter().zip(tuple) {
            block(&mut encoder, word, &[t], meter)?;
        }
    }
    Ok((encoder.finish(meter)?, words, signs))
}

/// Sum of `±P` over one signed tuple, checked against the target on the curve.
fn tuple_holds(instance: &Instance, tuple: &[usize], signs: &[bool]) -> bool {
    let mut acc = None;
    for (&j, &s) in tuple.iter().zip(signs) {
        let mut p = instance.fb[j];
        if s {
            p.1 = sub(0, p.1);
        }
        acc = point_add(acc, Some(p));
    }
    acc == Some(instance.target)
}

fn word_value(bits: &[bool]) -> u64 {
    bits.iter().rev().fold(0u64, |acc, &b| acc << 1 | u64::from(b))
}

/// Read the interface word: `(index, sign)` per summand, in marked order.
fn decode(assignment: &[bool], m: usize, index: Index, base_size: usize) -> (Vec<usize>, Vec<bool>) {
    let width = index.bits(base_size);
    let mut tuples = Vec::new();
    let mut signs = Vec::new();
    for i in 0..m {
        let at = i * (width + 1);
        let value = word_value(&assignment[at..at + width]);
        let j = match index {
            Index::Binary => value as usize,
            // One-hot: the set bit.
            Index::OneHot => (0..width).find(|k| assignment[at + k]).expect("one-hot witness"),
        };
        tuples.push(j);
        signs.push(assignment[at + width]);
    }
    (tuples, signs)
}

fn limits() -> Limits {
    Limits { steps: 4_000_000_000, vector: 1_000_000_000, bits: 1_000_000 }
}

fn solve(instance: &Instance, index: Index, list: bool, record: &mut Value) {
    let m = instance.m;
    let base_size = instance.fb.len();
    record["encoding"] = index.name().into();
    record["free_bits_per_summand"] = (index.bits(base_size) + 1).into();
    record["free_bits"] = (m * (index.bits(base_size) + 1)).into();
    let build_start = Instant::now();
    let mut meter = Meter::new(limits());
    let (base, words, _) = match network(instance, index, &[], &mut meter) {
        Ok(built) => built,
        Err(error) => {
            record["error"] = format!("{error}").into();
            record["phase"] = "build".into();
            return;
        }
    };
    record["build_ms"] = (build_start.elapsed().as_millis() as u64).into();
    record["edges"] = base.edge_count().into();
    record["vertices"] = base.vertex_count().into();
    record["max_degree"] = base.maximum_degree().into();
    record["network_input_bits"] = base.input_bit_count().map(|n| json!(n)).unwrap_or(Value::Null);
    let deadline = Instant::now() + Duration::from_secs(TIME_LIMIT_SECS);
    let count_start = Instant::now();
    let pins = vec![None; base.edge_count()];
    let mut counter = Counter::default();
    match counter.count(&base, &pins, &mut meter) {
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
    // One witness through the same counter, decoded and checked on the curve.
    let mut witness_meter = Meter::new(limits());
    let mut witness_counter = Counter::default();
    match witness_counter.witness(&base, &pins, &mut witness_meter) {
        Ok(Some(assignment)) => {
            let (tuple, signs) = decode(&assignment, m, index, base_size);
            record["witness"] = json!({ "tuple": tuple, "signs": signs });
            record["witness_verified"] = tuple_holds(instance, &tuple, &signs).into();
        }
        Ok(None) => record["witness"] = Value::Null.into(),
        Err(error) => record["witness_error"] = format!("{error}").into(),
    }
    if !list {
        return;
    }
    // Distinct tuples by blocking; each is checked on the curve.
    let list_start = Instant::now();
    let mut blocked: Vec<Vec<usize>> = Vec::new();
    let mut all_verified = true;
    let complete = loop {
        if Instant::now() > deadline {
            break false;
        }
        let mut meter = Meter::new(limits());
        let Ok((net, words, _)) = network(instance, index, &blocked, &mut meter) else {
            record["list_error"] = "build".into();
            break false;
        };
        let pins = vec![None; net.edge_count()];
        let mut counter = Counter::default();
        match counter.witness(&net, &pins, &mut meter) {
            Ok(Some(assignment)) => {
                let (tuple, signs) = decode(&assignment, m, index, base_size);
                all_verified &= tuple_holds(instance, &tuple, &signs);
                record["list_meter_steps"] = (record["list_meter_steps"].as_u64().unwrap_or(0) + meter.used).into();
                blocked.push(tuple);
            }
            Ok(None) => break true,
            Err(error) => {
                record["list_error"] = format!("{error}").into();
                break false;
            }
        }
    };
    record["list_complete"] = complete.into();
    record["distinct_tuples"] = blocked.len().into();
    record["tuples"] = json!(blocked);
    record["tuples_verified"] = all_verified.into();
    record["list_ms"] = (list_start.elapsed().as_millis() as u64).into();
}

/// Markdown table of one `runs/` directory, from the raw JSON records and the
/// PR #8327 records copied beside them (`<id>.gb.json`).  Missing, empty or
/// failed records are printed as such.
fn table(dir: &str) {
    let load = |name: &str| -> Option<Value> {
        std::fs::read_to_string(std::format!("{dir}/{name}.json")).ok().and_then(|t| serde_json::from_str(&t).ok())
    };
    let exists = |name: &str| std::path::Path::new(&format!("{dir}/{name}.json")).exists();
    let missing = |name: &str| -> String {
        if exists(name) { "no output before the 1200 s limit".into() } else { "not run".into() }
    };
    let n = |v: &Value, key: &str| -> String {
        match v.get(key) {
            Some(Value::Number(k)) => k.to_string(),
            Some(Value::String(s)) => s.clone(),
            _ => "-".into(),
        }
    };
    let cell = |name: &str, reference: &Value, key: &str, ref_key: &str| -> String {
        match load(name) {
            Some(v) if v.get("error").is_none() && v.get(key).is_some() => {
                let agree = if n(&v, key) == n(reference, ref_key) { "yes" } else { "NO" };
                let mut parts = vec![
                    n(&v, key),
                    agree,
                    format!("{} bits", n(&v, "free_bits")),
                    n(&v, "edges"),
                    n(&v, "functional_assignments"),
                    n(&v, "meter_steps"),
                ];
                if let Some(t) = v.get("distinct_tuples") {
                    parts.push(format!("distinct {} (list complete: {})", n(&v, "distinct_tuples"), n(&v, "list_complete")));
                }
                parts.push(format!("{} ms", n(&v, "total_ms")));
                parts.join(", ")
            }
            Some(v) => format!("error: {}", v.get("error").or(v.get("witness_error")).and_then(|e| e.as_str()).unwrap_or("unknown").chars().take(60).collect::<String>()),
            None => missing(name),
        }
    };
    println!("| instance | m | FB | free bits per summand (`ix` / `oh`) | reference: signed tuples / distinct tuples | Gröbner `f4_fp` (PR #8327): solutions, verified tuples, F_p multiplies, wall ms | binary index `ix`: signed count, agrees with reference, free bits, edges, assignments, meter steps, wall ms | one-hot `oh`: same | distinct tuples `ixd`: count, list complete, verified, wall ms |");
    println!("|:--|--:|--:|:--|:--|:--|:--|:--|:--|");
    for instance in instances() {
        let id = instance.id;
        let brute = load(&format!("{id}.brute")).unwrap_or_else(|| json!({}));
        let gb = load(&format!("{id}.gb"));
        let gb_cell = gb
            .as_ref()
            .map(|g| format!("{}, {}, {}, {}", n(g, "system_solutions"), n(g, "verified_tuples"), n(g, "field_ops"), n(g, "total_ms")))
            .unwrap_or_else(|| "not recorded".into());
        let bits = (instance.fb.len() - 1).count_ones().max(1) as usize;
        println!(
            "| `{id}` | {} | {} | {} / {} | {} / {} | {} | {} | {} | {} |",
            instance.m,
            instance.fb.len(),
            bits + 1,
            instance.fb.len() + 1,
            n(&brute, "signed_tuples"),
            n(&brute, "distinct_tuples"),
            gb_cell,
            cell(&format!("{id}.ix"), &brute, "count", "signed_tuples"),
            cell(&format!("{id}.oh"), &brute, "count", "signed_tuples"),
            match load(&format!("{id}.ixd")) {
                Some(v) if v.get("list_error").is_none() => format!("{}, {}, {}, {}", n(&v, "distinct_tuples"), n(&v, "list_complete"), n(&v, "tuples_verified"), n(&v, "list_ms")),
                Some(v) => format!("error: {}", n(&v, "list_error")),
                None => missing(&format!("{id}.ixd")),
            },
        );
    }
}

/// Encoding check before any timed run.
///
/// 1. Fixture: `[9]G`, `[27]G`, `[36]G` equal the published coordinates and
///    `[9]G + [27]G = [36]G`; `[251]G = O`.
/// 2. Lookup on its own: for every table row and sign of every instance, the
///    network restricted to that `(index, sign)` has count 1 and its witness
///    decodes to the row's coordinates with the chosen sign.
/// 3. `[9]G + [27]G = [36]G` as an instance: the count is at least 1 and a
///    witness is the signed tuple `((0, 1), (+, +))`.
/// 4. Both encodings equal the reference on every instance.
fn selftest() -> Value {
    let g = generator();
    assert!(on_curve(g.0, g.1), "generator on the short-Weierstrass curve");
    let left = scalar_mult(9, g).unwrap();
    let right = scalar_mult(27, g).unwrap();
    let target = scalar_mult(36, g).unwrap();
    assert_eq!(left, (to_x(60), 848), "fixture [9]G");
    assert_eq!(right, (to_x(134), 660), "fixture [27]G");
    assert_eq!(target, (to_x(426), 192), "fixture [36]G");
    assert_eq!(point_add(Some(left), Some(right)), Some(target), "[9]G + [27]G = [36]G");
    assert_eq!(scalar_mult(SUBGROUP_ORDER, g), None, "[251]G = O");
    let (_, a, b) = short_curve();
    let summation = SummationCurve::new(FIXTURE_P, a, b);
    assert_eq!(summation.s3(left.0, right.0, target.0), 0, "S_3 on the planted relation");

    let all = instances();
    let mut lookup_rows = 0usize;
    let mut agree = Vec::new();
    let mut f2_witness = json!({});
    for instance in &all {
        let (signed, distinct, _) = brute_force(instance);
        let width = instance.fb.len();
        for index in [Index::Binary, Index::OneHot] {
            // 2. Every (row, sign) of the bare lookup, forced by constants.
            for j in 0..width {
                for s in [false, true] {
                    let mut meter = Meter::new(limits());
                    let curve = tensor_curve(&mut meter);
                    let mut encoder = Encoder::new();
                    let (word, sign, point) = summand(&mut encoder, index, &instance.fb, &meter).expect("summand");
                    let index_width = index.bits(width);
                    let expected: Vec<u64> = match index {
                        Index::Binary => (0..index_width).map(|k| u64::from(j >> k & 1 == 1)).collect(),
                        Index::OneHot => (0..index_width).map(|k| u64::from(k == j)).collect(),
                    };
                    for (k, e) in expected.into_iter().enumerate() {
                        encoder.assert_equal(&word.bit(k).expect("bit"), &Encoder::constant(1, &e.into())?, &meter).expect("pin index");
                    }
                    encoder.assert_equal(&sign, &Encoder::constant(1, &u64::from(s).into())?, &meter).expect("pin sign");
                    let mut y = instance.fb[j].1;
                    if s {
                        y = sub(0, y);
                    }
                    let expected_point = Encoder::constant_point(&curve, &Point::Affine { x: instance.fb[j].0.into(), y: y.into() }).expect("constant point");
                    encoder.assert_point_equal(&point, &expected_point, &meter).expect("assert lookup");
                    let net = encoder.finish(&meter).expect("network");
                    let mut counter = Counter::default();
                    let count = counter.count(&net, &vec![None; net.edge_count()], &mut meter).expect("lookup count");
                    assert_eq!(count, BigUint::from(1u8), "{} {:?} row {j} sign {s}: lookup count", instance.id, index);
                    lookup_rows += 1;
                }
            }
            // 4. The encoding against the reference.
            let mut record = json!({});
            solve(instance, index, false, &mut record);
            assert!(record.get("error").is_none(), "{} {:?}: {:?}", instance.id, index, record);
            let count = record["count"].as_str().and_then(|c| c.parse::<u64>().ok()).expect("count");
            let ok = count == signed && record["witness_verified"] == json!(true);
            assert!(ok, "{} {:?}: count {count}, reference {signed}, record {record}", instance.id, index);
            agree.push(json!({ "instance": instance.id, "encoding": index.name(), "count": count, "reference_signed": signed, "reference_distinct": distinct, "ms": record["total_ms"] }));
            if instance.id == "F2" {
                f2_witness[index.name()] = record["witness"].clone();
            }
        }
    }
    // 3. The known relation `[9]G + [27]G = [36]G`: with both indices and
    //    signs pinned to it, the network admits exactly that assignment.
    let f2 = &all[0];
    assert_eq!(f2.id, "F2");
    let mut relation = json!({});
    for index in [Index::Binary, Index::OneHot] {
        let mut meter = Meter::new(limits());
        let curve = tensor_curve(&mut meter);
        let mut encoder = Encoder::new();
        let mut points = Vec::new();
        for j in 0..2u64 {
            let (word, sign, point) = summand(&mut encoder, index, &f2.fb, &meter).expect("summand");
            for k in 0..index.bits(2) {
                let e = match index { Index::Binary => j >> k & 1 == 1, Index::OneHot => u64::from(k) == j };
                encoder.assert_equal(&word.bit(k).expect("bit"), &Encoder::constant(1, &u64::from(e).into())?, &meter).expect("pin index");
            }
            encoder.assert_equal(&sign, &Encoder::constant(1, &0u8.into())?, &meter).expect("pin sign");
            points.push(point);
        }
        let acc = encoder.point_add(&curve, &points[0], &points[1], &meter).expect("add");
        let q = Encoder::constant_point(&curve, &Point::Affine { x: f2.target.0.into(), y: f2.target.1.into() }).expect("constant point");
        encoder.assert_point_equal(&acc, &q, &meter).expect("assert sum");
        let net = encoder.finish(&meter).expect("network");
        let count = Counter::default().count(&net, &vec![None; net.edge_count()], &mut meter).expect("relation count");
        assert_eq!(count, BigUint::from(1u8), "[9]G + [27]G = [36]G as {:?}: count {count}", index);
        relation[index.name()] = json!({"count": count.to_string(), "edges": net.edge_count(), "free_bits": net.input_bit_count()});
    }
    json!({ "selftest": "ok", "lookup_rows_checked": lookup_rows, "planted_relation": relation, "least_witness_F2": f2_witness, "encodings": agree })
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let flag = |name: &str| args.iter().position(|a| a == name).and_then(|i| args.get(i + 1)).cloned();
    if args.contains(&"--selftest".to_string()) {
        println!("{}", selftest());
        return;
    }
    if let Some(dir) = flag("--table") {
        table(&dir);
        return;
    }
    let id = flag("--instance").expect("--instance");
    let method = flag("--method").expect("--method");
    let instance = instances().into_iter().find(|i| i.id == id).expect("unknown instance");
    let started = Instant::now();
    let mut record = json!({
        "instance": instance.id, "method": method, "m": instance.m,
        "fb_size": instance.fb.len(), "target": [instance.target.0, instance.target.1],
        "fb": instance.fb.iter().map(|p| [p.0, p.1]).collect::<Vec<_>>(),
        "fixture": "curve25519-shaped-fp1019-a5-r251-v1",
        "time_limit_s": TIME_LIMIT_SECS,
    });
    match method.as_str() {
        "brute" => {
            let (signed, distinct, tuples) = brute_force(&instance);
            record["signed_tuples"] = signed.into();
            record["distinct_tuples"] = distinct.into();
            record["tuples"] = json!(tuples);
        }
        other => match Index::parse(other) {
            Some((index, list)) => solve(&instance, index, list, &mut record),
            None => panic!("unknown method {other}"),
        },
    }
    record["total_ms"] = (started.elapsed().as_millis() as u64).into();
    println!("{record}");
}
