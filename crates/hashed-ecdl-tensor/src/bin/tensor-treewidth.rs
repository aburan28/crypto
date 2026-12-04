//! Treewidth and contraction-cost census of ECDLP relation networks on toy
//! prime-order curves.
//!
//! For each bit size a prime-order short-Weierstrass curve is found (random
//! `p ≡ 3 mod 4`, baby-step giant-step point counting, both checked by the
//! crate's `Curve::new`), a target is planted as a sum of factor-base points,
//! and each (relation, multiplier) network is built by the crate's encoder.
//! The primal graph of the finished network is measured: clique and MMD+ lower
//! bounds, min-degree and min-fill elimination widths with their `log2` table
//! work. At small sizes every network is also checked against direct field
//! arithmetic on all positives and random negatives. One JSON row per network.

use hashed_ecdl_tensor::curve::{Curve, Point};
use hashed_ecdl_tensor::encoding::Multiplier;
use hashed_ecdl_tensor::reduction::{FactorBase, HashSeed};
use hashed_ecdl_tensor::relations::{self, Relation};
use hashed_ecdl_tensor::treewidth::{
    analyse, read_pace, verify_tree_decomposition, write_pace, PrimalGraph,
};
use hashed_ecdl_tensor::{BigUint, Limits, Meter};
use num_traits::{ToPrimitive, Zero};
use serde_json::{json, Value};
use std::collections::HashMap;
use std::time::Instant;

// ---------------------------------------------------------------------------
// Toy curve search in machine words (p < 2^62).
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
struct ToyCurve {
    p: u64,
    a: u64,
    b: u64,
    order: u64,
    generator: (u64, u64),
}

type Pt = Option<(u64, u64)>;

fn mulmod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}
fn addmod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 + b as u128) % p as u128) as u64
}
fn submod(a: u64, b: u64, p: u64) -> u64 {
    addmod(a, p - b % p, p)
}
fn powmod(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1 % p;
    a %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = mulmod(r, a, p);
        }
        a = mulmod(a, a, p);
        e >>= 1;
    }
    r
}
fn invmod(a: u64, p: u64) -> u64 {
    powmod(a, p - 2, p)
}
fn isqrt(n: u64) -> u64 {
    let mut x = (n as f64).sqrt() as u64;
    while x * x > n {
        x -= 1;
    }
    while (x + 1) * (x + 1) <= n {
        x += 1;
    }
    x
}

fn is_prime(n: u64) -> bool {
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
    while d % 2 == 0 {
        d /= 2;
        s += 1;
    }
    'witness: for a in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let mut x = powmod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mulmod(x, x, n);
            if x == n - 1 {
                continue 'witness;
            }
        }
        return false;
    }
    true
}

fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    // p ≡ 3 (mod 4) only.
    let r = powmod(a, (p + 1) / 4, p);
    (mulmod(r, r, p) == a % p).then_some(r)
}

fn pt_neg(c: &ToyCurve, q: Pt) -> Pt {
    q.map(|(x, y)| (x, if y == 0 { 0 } else { c.p - y }))
}

fn pt_add(c: &ToyCurve, q: Pt, r: Pt) -> Pt {
    let p = c.p;
    match (q, r) {
        (None, _) => r,
        (_, None) => q,
        (Some((x1, y1)), Some((x2, y2))) => {
            if x1 == x2 && addmod(y1, y2, p) == 0 {
                return None;
            }
            let lambda = if x1 == x2 {
                mulmod(
                    addmod(mulmod(3, mulmod(x1, x1, p), p), c.a, p),
                    invmod(addmod(y1, y1, p), p),
                    p,
                )
            } else {
                mulmod(submod(y2, y1, p), invmod(submod(x2, x1, p), p), p)
            };
            let x3 = submod(submod(mulmod(lambda, lambda, p), x1, p), x2, p);
            let y3 = submod(mulmod(lambda, submod(x1, x3, p), p), y1, p);
            Some((x3, y3))
        }
    }
}

fn pt_mul(c: &ToyCurve, mut k: u64, mut q: Pt) -> Pt {
    let mut acc = None;
    while k > 0 {
        if k & 1 == 1 {
            acc = pt_add(c, acc, q);
        }
        q = pt_add(c, q, q);
        k >>= 1;
    }
    acc
}

fn rhs(c: &ToyCurve, x: u64) -> u64 {
    let p = c.p;
    addmod(
        addmod(mulmod(mulmod(x, x, p), x, p), mulmod(c.a, x, p), p),
        c.b,
        p,
    )
}

fn lift(c: &ToyCurve, x: u64) -> Option<(u64, u64)> {
    sqrt_mod(rhs(c, x), c.p).map(|y| (x, y))
}

struct SplitMix(u64);
impl SplitMix {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

/// Multiples of `point` in the Hasse interval that vanish, by baby-step
/// giant-step. Several candidates mean the point has small order.
fn vanishing_multiples(c: &ToyCurve, point: Pt) -> Vec<u64> {
    let p = c.p;
    let s = isqrt(p);
    let lo = (p + 1).saturating_sub(2 * s + 2).max(1);
    let hi = p + 1 + 2 * s + 2;
    let m = isqrt(4 * s + 5) + 1;
    let mut table: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut baby = point;
    for j in 1..=m {
        if let Some((x, y)) = baby {
            table.entry(x).or_insert((j, y));
        }
        baby = pt_add(c, baby, point);
    }
    let step = pt_mul(c, m, point);
    let mut giant = pt_mul(c, lo, point);
    let mut found = Vec::new();
    let mut i = 0;
    while lo + i * m <= hi + m {
        let base = lo + i * m;
        match giant {
            None => found.push(base),
            Some((x, y)) => {
                if let Some(&(j, yj)) = table.get(&x) {
                    if y == yj {
                        found.push(base - j);
                    } else {
                        found.push(base + j);
                    }
                }
            }
        }
        giant = pt_add(c, giant, step);
        i += 1;
    }
    found.sort_unstable();
    found.dedup();
    found
        .into_iter()
        .filter(|&n| n >= lo && n <= hi && pt_mul(c, n, point).is_none())
        .collect()
}

fn find_curve(bits: u32, rng: &mut SplitMix) -> ToyCurve {
    assert!((7..=60).contains(&bits), "bits must be in 7..=60");
    loop {
        let p = (1u64 << (bits - 1)) | rng.below(1u64 << (bits - 1)) | 3;
        if p % 4 != 3 || !is_prime(p) {
            continue;
        }
        for _ in 0..4000 {
            let a = rng.below(p);
            let b = rng.below(p);
            let disc = addmod(
                mulmod(4, mulmod(mulmod(a, a, p), a, p), p),
                mulmod(27, mulmod(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            let mut curve = ToyCurve {
                p,
                a,
                b,
                order: 0,
                generator: (0, 0),
            };
            let generator = loop {
                if let Some(point) = lift(&curve, rng.below(p)) {
                    break point;
                }
            };
            let candidates = vanishing_multiples(&curve, Some(generator));
            if candidates.len() != 1 {
                continue;
            }
            let order = candidates[0];
            if !is_prime(order) || order <= 4 * isqrt(p) + 4 {
                continue;
            }
            let other = loop {
                if let Some(point) = lift(&curve, rng.below(p)) {
                    break point;
                }
            };
            if pt_mul(&curve, order, Some(other)).is_some() {
                continue;
            }
            curve.order = order;
            curve.generator = generator;
            return curve;
        }
    }
}

fn big(n: u64) -> BigUint {
    BigUint::from(n)
}

fn to_point(q: Pt) -> Point {
    match q {
        None => Point::Infinity,
        Some((x, y)) => Point::Affine {
            x: big(x),
            y: big(y),
        },
    }
}

fn from_point(q: &Point) -> Pt {
    match q {
        Point::Infinity => None,
        Point::Affine { x, y } => Some((x.to_u64().unwrap(), y.to_u64().unwrap())),
    }
}

// ---------------------------------------------------------------------------
// Options.
// ---------------------------------------------------------------------------

struct Options {
    bits: Vec<u32>,
    out: Option<String>,
    relations: Vec<Relation>,
    multipliers: Vec<Multiplier>,
    minfill_max_bits: u32,
    minfill_max_arity: usize,
    restarts: usize,
    validate_max_bits: u32,
    seed: u64,
    export_gr: Option<String>,
    spurious_samples: usize,
}

const USAGE: &str = "tensor-treewidth --bits B[,B...] [--out rows.json] \
[--relations grouplaw-hash,grouplaw-smallx,semaev-s3-smallx,chained-s3-smallx,neq-witness,prod-bb,prod-bh,prod-hh,thue-skel,cm-rand,cm-one,cm-two,cm-neg,cf-lin-shape,prod-modq-3,prod-modq-7,prod-modq-251,prod-modq-65537,prod-crt-small,prod-crt-medium,prod-crt-two,prod-batch-1,prod-batch-4,prod-batch-16,prod-batch-64] \
[--multipliers fourier,schoolbook] [--minfill-max-bits 24] [--minfill-max-arity 16] \
[--restarts 1] [--validate-max-bits 12] [--seed 20261111] [--export-gr DIR] \
[--spurious-samples 0]\n\
tensor-treewidth --verify-td FILE.td --gr FILE.gr";

fn parse(args: &[String]) -> Result<Options, String> {
    let mut options = Options {
        bits: Vec::new(),
        out: None,
        relations: Relation::ALL.to_vec(),
        multipliers: vec![Multiplier::Fourier, Multiplier::Schoolbook],
        minfill_max_bits: 24,
        minfill_max_arity: 16,
        restarts: 1,
        validate_max_bits: 12,
        seed: 20_261_111,
        export_gr: None,
        spurious_samples: 0,
    };
    let mut i = 0;
    while i < args.len() {
        let value = args
            .get(i + 1)
            .ok_or_else(|| format!("{} needs a value", args[i]))?;
        match args[i].as_str() {
            "--bits" => {
                options.bits = value
                    .split(',')
                    .map(|b| b.parse().map_err(|_| format!("bad bits {b}")))
                    .collect::<Result<_, _>>()?;
            }
            "--out" => options.out = Some(value.clone()),
            "--relations" => {
                options.relations = value
                    .split(',')
                    .map(|r| Relation::parse(r).ok_or_else(|| format!("unknown relation {r}")))
                    .collect::<Result<_, _>>()?;
            }
            "--multipliers" => {
                options.multipliers = value
                    .split(',')
                    .map(|m| match m {
                        "fourier" => Ok(Multiplier::Fourier),
                        "schoolbook" => Ok(Multiplier::Schoolbook),
                        "auto" => Ok(Multiplier::Auto),
                        other => Err(format!("unknown multiplier {other}")),
                    })
                    .collect::<Result<_, _>>()?;
            }
            "--minfill-max-bits" => {
                options.minfill_max_bits = value.parse().map_err(|_| "bad bits".to_string())?;
            }
            "--minfill-max-arity" => {
                options.minfill_max_arity = value.parse().map_err(|_| "bad arity".to_string())?;
            }
            "--restarts" => {
                options.restarts = value.parse().map_err(|_| "bad restarts".to_string())?;
            }
            "--export-gr" => options.export_gr = Some(value.clone()),
            "--validate-max-bits" => {
                options.validate_max_bits = value.parse().map_err(|_| "bad bits".to_string())?;
            }
            "--seed" => options.seed = value.parse().map_err(|_| "bad seed".to_string())?,
            "--spurious-samples" => {
                options.spurious_samples = value.parse().map_err(|_| "bad sample count".to_string())?;
            }
            other => return Err(format!("unknown option {other}\n{USAGE}")),
        }
        i += 2;
    }
    if options.bits.is_empty() {
        return Err(USAGE.to_string());
    }
    Ok(options)
}

fn multiplier_name(multiplier: Multiplier) -> &'static str {
    match multiplier {
        Multiplier::Fourier => "fourier",
        Multiplier::Schoolbook => "schoolbook",
        Multiplier::Auto => "auto",
    }
}

fn meter() -> Meter {
    Meter::new(Limits {
        steps: u64::MAX / 4,
        vector: 1 << 34,
        bits: 1 << 30,
    })
}

// ---------------------------------------------------------------------------
// Targets, hash bases and validation.
// ---------------------------------------------------------------------------

fn random_small_x_point(c: &ToyCurve, low_bits: usize, rng: &mut SplitMix) -> (u64, u64) {
    loop {
        let x = rng.below(1u64 << low_bits);
        if let Some(point) = lift(c, x) {
            return if rng.next() & 1 == 1 {
                point
            } else {
                (point.0, c.p - point.1)
            };
        }
    }
}

fn hash_bases(curve: &Curve, c: &ToyCurve, meter: &mut Meter) -> (Vec<FactorBase>, Value) {
    let mut s = 2 * c.p + 1;
    while !is_prime(s) {
        s += 2;
    }
    assert!(s <= 4 * c.p);
    let root = isqrt(c.order) + 1;
    let tau = ((s as u128 * root as u128).div_ceil(c.order as u128) as u64).clamp(1, s);
    let seeds = [(3u64, 1u64), (5, 2)];
    let bases = seeds
        .iter()
        .map(|&(alpha, beta)| {
            FactorBase::new(
                curve,
                big(s),
                big(tau),
                HashSeed {
                    alpha: big(alpha),
                    beta: big(beta),
                },
                meter,
            )
            .expect("factor base")
        })
        .collect();
    (
        bases,
        json!({"s": s, "tau": tau, "seeds": seeds.iter().map(|(a, b)| json!([a, b])).collect::<Vec<_>>()}),
    )
}

fn plant_target(
    relation: Relation,
    curve: &Curve,
    c: &ToyCurve,
    bases: &[FactorBase],
    low_bits: usize,
    rng: &mut SplitMix,
    validate: bool,
    meter: &mut Meter,
) -> Pt {
    if relation.is_pure_combinatorial() {
        // Pure combinatorial controls: the target plays no role.
        let k = 1 + rng.below(c.order - 1);
        return pt_mul(c, k, Some(c.generator));
    }
    loop {
        let mut sum: Pt = None;
        for slot in 0..relation.slots() {
            let point = if relation.uses_hash() {
                if !validate {
                    // Any subgroup point serves as a target for the graph.
                    let k = 1 + rng.below(c.order - 1);
                    return pt_mul(c, k, Some(c.generator));
                }
                loop {
                    if let Some(point) = lift(c, rng.below(c.p)) {
                        let point = if rng.next() & 1 == 1 {
                            point
                        } else {
                            (point.0, c.p - point.1)
                        };
                        if bases[slot]
                            .contains(curve, &to_point(Some(point)), meter)
                            .unwrap()
                        {
                            break point;
                        }
                    }
                }
            } else {
                random_small_x_point(c, low_bits, rng)
            };
            sum = pt_add(c, sum, Some(point));
        }
        if sum.is_some() {
            return sum;
        }
    }
}

struct Validation {
    evaluated: usize,
    positives: usize,
    accepted: usize,
    mismatches: usize,
}

/// The moduli of a `prod-modq-*` or `prod-crt-*` relation at this width.
fn relation_moduli(relation: Relation, width: usize) -> Vec<u64> {
    if let Some(q) = relation.mod_q() {
        return vec![q];
    }
    relation
        .crt_kind()
        .map(|kind| {
            relations::crt_moduli(kind, width)
                .unwrap_or_default()
                .into_iter()
                .map(|q| q.to_u64().expect("small modulus"))
                .collect()
        })
        .unwrap_or_default()
}

/// Parameters of the product-check relations, recorded with every row.
fn relation_params(relation: Relation, width: usize, p: u64) -> Value {
    if let Some(q) = relation.mod_q() {
        return json!({
            "q": q,
            "chunk_bits": (q - 1).ilog2() as usize + 1,
            "log2_q": (q as f64).log2(),
        });
    }
    if let Some(kind) = relation.crt_kind() {
        let moduli = relation_moduli(relation, width);
        let product: u128 = moduli.iter().map(|&q| q as u128).product();
        let range: u128 = ((1u128 << width) - 1).pow(2);
        return json!({
            "kind": format!("{kind:?}").to_lowercase(),
            "moduli": moduli,
            "count": moduli.len(),
            "sum_log2_q": moduli.iter().map(|&q| (q as f64).log2()).sum::<f64>(),
            "log2_Q": (product as f64).log2(),
            "Q": product.to_string(),
            "range": range.to_string(),
            "p_squared": (p as u128 * p as u128).to_string(),
            "exceeds_range": product > range,
            "at_least_p_squared": product >= p as u128 * p as u128,
        });
    }
    if let Some(targets) = relation.batch_targets() {
        return json!({
            "targets": targets,
            "index_bits": targets.trailing_zeros() as usize,
        });
    }
    Value::Null
}

fn check(
    network: &hashed_ecdl_tensor::network::Network,
    bits: &[bool],
    expected: bool,
    v: &mut Validation,
    meter: &mut Meter,
) {
    let accepted = relations::accepts(network, bits, meter).expect("evaluation");
    v.evaluated += 1;
    v.positives += usize::from(expected);
    v.accepted += usize::from(accepted);
    v.mismatches += usize::from(accepted != expected);
}

fn validate(
    relation: Relation,
    network: &hashed_ecdl_tensor::network::Network,
    curve: &Curve,
    c: &ToyCurve,
    bases: &[FactorBase],
    target: Pt,
    low_bits: usize,
    rng: &mut SplitMix,
    meter: &mut Meter,
) -> Validation {
    let width = c.p.next_power_of_two().trailing_zeros() as usize;
    let width = if (1u64 << width) == c.p {
        width + 1
    } else {
        width
    };
    debug_assert_eq!(width, curve.modulus().bits() as usize);
    let mut v = Validation {
        evaluated: 0,
        positives: 0,
        accepted: 0,
        mismatches: 0,
    };
    let bound = 1u64 << low_bits;
    let target_point = to_point(target);
    let target_x = from_point(&target_point).unwrap().0;
    let is_small = |q: Pt| matches!(q, Some((x, _)) if x < bound);
    match relation {
        Relation::GroupLawSmallX => {
            for x in 0..bound {
                let Some((_, y)) = lift(c, x) else { continue };
                for y in [y, c.p - y] {
                    let other = pt_add(c, target, pt_neg(c, Some((x, y))));
                    let mut bits = relations::bits_of(&big(x), low_bits);
                    bits.extend(relations::bits_of(&big(y), width));
                    check(network, &bits, is_small(other), &mut v, meter);
                }
            }
            for _ in 0..64 {
                let x = rng.below(bound);
                let y = rng.below(c.p);
                if mulmod(y, y, c.p) == rhs(c, x) {
                    continue;
                }
                let mut bits = relations::bits_of(&big(x), low_bits);
                bits.extend(relations::bits_of(&big(y), width));
                check(network, &bits, false, &mut v, meter);
            }
        }
        Relation::SemaevS3SmallX => {
            for x1 in 0..bound {
                for x2 in 0..bound {
                    let expected =
                        relations::semaev_s3(curve, &big(x1), &big(x2), &big(target_x)).is_zero();
                    let mut bits = relations::bits_of(&big(x1), low_bits);
                    bits.extend(relations::bits_of(&big(x2), low_bits));
                    check(network, &bits, expected, &mut v, meter);
                }
            }
        }
        Relation::ChainedS3SmallX => {
            let holds = |x1: u64, x2: u64, x3: u64, t: u64| {
                relations::semaev_s3(curve, &big(x1), &big(x2), &big(t)).is_zero()
                    && relations::semaev_s3(curve, &big(t), &big(x3), &big(target_x)).is_zero()
            };
            let feed = |x1: u64, x2: u64, x3: u64, t: u64| {
                let mut bits = relations::bits_of(&big(x1), low_bits);
                bits.extend(relations::bits_of(&big(x2), low_bits));
                bits.extend(relations::bits_of(&big(x3), low_bits));
                bits.extend(relations::bits_of(&big(t), width));
                bits
            };
            for x1 in 0..bound {
                for x2 in 0..bound {
                    for t in 0..c.p {
                        if !relations::semaev_s3(curve, &big(x1), &big(x2), &big(t)).is_zero() {
                            continue;
                        }
                        for x3 in 0..bound {
                            let expected =
                                relations::semaev_s3(curve, &big(t), &big(x3), &big(target_x))
                                    .is_zero();
                            check(network, &feed(x1, x2, x3, t), expected, &mut v, meter);
                        }
                    }
                }
            }
            for _ in 0..200 {
                let (x1, x2, x3, t) = (
                    rng.below(bound),
                    rng.below(bound),
                    rng.below(bound),
                    rng.below(c.p),
                );
                check(
                    network,
                    &feed(x1, x2, x3, t),
                    holds(x1, x2, x3, t),
                    &mut v,
                    meter,
                );
            }
        }
        Relation::ProductBB | Relation::ProductBH | Relation::ProductHH => {
            let (left, right) = match relation {
                Relation::ProductBB => (width, width),
                Relation::ProductBH => (width, width.div_ceil(2)),
                _ => (width.div_ceil(2), width.div_ceil(2)),
            };
            let feed = |x: u64, y: u64, z: u64| {
                let mut bits = relations::bits_of(&big(x), left);
                bits.extend(relations::bits_of(&big(y), right));
                bits.extend(relations::bits_of(&big(z), left + right));
                bits
            };
            let exhaustive = left + right <= 13;
            if exhaustive {
                for x in 0..1u64 << left {
                    for y in 0..1u64 << right {
                        check(network, &feed(x, y, x * y), true, &mut v, meter);
                        check(network, &feed(x, y, x * y + 1), false, &mut v, meter);
                    }
                }
            } else {
                for _ in 0..2000 {
                    let x = rng.below(1u64 << left);
                    let y = rng.below(1u64 << right);
                    check(network, &feed(x, y, x * y), true, &mut v, meter);
                    check(network, &feed(x, y, x * y ^ 1), false, &mut v, meter);
                }
            }
        }
        Relation::CfLinShape => {
            // Free bits: x1, x2, x3 (low bits each); accept iff the generic
            // 125-monomial polynomial vanishes mod p (computed directly).
            let low = width.div_ceil(4);
            let p = c.p as u128;
            let feed = |v: [u64; 3]| {
                let mut bits = Vec::new();
                for x in v {
                    bits.extend(relations::bits_of(&big(x), low));
                }
                bits
            };
            let poly = |v: [u64; 3]| -> u128 {
                let mut acc: u128 = 0;
                for d1 in 0u32..=4 {
                    for d2 in 0u32..=4 {
                        for d3 in 0u32..=4 {
                            if d1 == 0 && d2 == 0 && d3 == 0 {
                                continue;
                            }
                            let cd = ((c.p - 1) as u128)
                                / (7 + 3 * d1 as u128 + 5 * d2 as u128 + 11 * d3 as u128);
                            let mut m: u128 = 1;
                            for _ in 0..d1 {
                                m = m * v[0] as u128 % p;
                            }
                            for _ in 0..d2 {
                                m = m * v[1] as u128 % p;
                            }
                            for _ in 0..d3 {
                                m = m * v[2] as u128 % p;
                            }
                            acc = (acc + cd * m) % p;
                        }
                    }
                }
                acc
            };
            let bound = 1u64 << low;
            // Exhaustive over the small-x cube at b = 8 (low = 2).
            if low <= 2 {
                for x1 in 0..bound {
                    for x2 in 0..bound {
                        for x3 in 0..bound {
                            let expected = poly([x1, x2, x3]) == 0;
                            check(network, &feed([x1, x2, x3]), expected, &mut v, meter);
                        }
                    }
                }
            }
            for _ in 0..3000 {
                let triple = [rng.below(bound), rng.below(bound), rng.below(bound)];
                check(network, &feed(triple), poly(triple) == 0, &mut v, meter);
            }
        }
        Relation::ConstMultRand | Relation::ConstMultOne | Relation::ConstMultTwo | Relation::ConstMultNeg => {
            let k: u64 = match relation {
                Relation::ConstMultRand => (c.p - 1) / 3,
                Relation::ConstMultOne => 1,
                Relation::ConstMultTwo => 2,
                _ => c.p - 1,
            };
            let feed = |y: u64, z: u64| {
                let mut bits = relations::bits_of(&big(y), width);
                bits.extend(relations::bits_of(&big(z), width));
                bits
            };
            for _ in 0..2000 {
                let y = rng.below(c.p);
                let z = k * y % c.p;
                check(network, &feed(y, z), true, &mut v, meter);
                check(network, &feed(y, (z + 1) % c.p), false, &mut v, meter);
            }
            // Non-canonical inputs (y >= p) are rejected by the canonical check.
            for _ in 0..200 {
                let y = c.p + rng.below((1u64 << width) - c.p);
                check(network, &feed(y, k * y % c.p), false, &mut v, meter);
            }
        }
        Relation::ThueSkel => {
            // Free bits: a1, a2, b1, b2, c1, c2 (w each), q (w+2), Z.
            // u1 = a1*b1*c2 (5th operand), u2 = a2*b2*c1 (6th operand).
            let w = width.div_ceil(2) + 2;
            let q_bits = w + 2;
            let total = 3 * w + 4 + 2;
            let p = c.p as u128;
            let feed = |ops: &[u64], q: u64, z: u64| {
                let mut bits = Vec::new();
                for &value in ops {
                    bits.extend(relations::bits_of(&big(value), w));
                }
                bits.extend(relations::bits_of(&big(q), q_bits));
                bits.extend(relations::bits_of(&big(z), total));
                bits
            };
            for _ in 0..2000 {
                let ops: Vec<u64> = (0..6).map(|_| rng.below(1u64 << (w - 1))).collect();
                let q = rng.below(1u64 << (q_bits - 1));
                let u1 = (ops[0] as u128 * ops[1] as u128 % (1u128 << (2 * w)))
                    * ops[4] as u128;
                let u2 = (ops[2] as u128 * ops[3] as u128 % (1u128 << (2 * w)))
                    * ops[5] as u128;
                let qp = q as u128 * p;
                let z = u1 + u2 + qp;
                check(network, &feed(&ops, q, z as u64), true, &mut v, meter);
                check(network, &feed(&ops, q, z as u64 + 1), false, &mut v, meter);
            }
        }
        Relation::ProdModQ3
        | Relation::ProdModQ7
        | Relation::ProdModQ251
        | Relation::ProdModQ65537
        | Relation::ProdCrtSmall
        | Relation::ProdCrtMedium
        | Relation::ProdCrtTwo => {
            // Free bits: x, y, z (width each). Accept iff (x*y - z) ≡ 0 mod
            // q for every modulus, computed directly in u128.
            let moduli = relation_moduli(relation, width);
            let bound = 1u64 << width;
            let feed = |x: u64, y: u64, z: u64| {
                let mut bits = relations::bits_of(&big(x), width);
                bits.extend(relations::bits_of(&big(y), width));
                bits.extend(relations::bits_of(&big(z), width));
                bits
            };
            let expected = |x: u64, y: u64, z: u64| {
                let product = x as u128 * y as u128;
                moduli.iter().all(|&q| {
                    let q = q as u128;
                    (product % q + q - z as u128 % q) % q == 0
                })
            };
            // Exact small products x*y < 2^b pass every modulus; x*y + 1
            // passes a single modulus only when q | 1, never a cascade.
            let low = width / 2;
            for _ in 0..300 {
                let x = rng.below(1u64 << low);
                let y = rng.below(1u64 << (width - low));
                let z = x * y;
                check(network, &feed(x, y, z), true, &mut v, meter);
                if z + 1 < bound {
                    check(network, &feed(x, y, z + 1), expected(x, y, z + 1), &mut v, meter);
                }
            }
            // Random triples, plus spurious witnesses z ≡ x*y (mod q).
            for _ in 0..500 {
                let x = rng.below(bound);
                let y = rng.below(bound);
                let z = rng.below(bound);
                check(network, &feed(x, y, z), expected(x, y, z), &mut v, meter);
                let q = moduli[rng.below(moduli.len() as u64) as usize] as u128;
                let z = (x as u128 * y as u128 % q) as u64;
                check(network, &feed(x, y, z), expected(x, y, z), &mut v, meter);
            }
        }
        Relation::ProdBatch1 | Relation::ProdBatch4 | Relation::ProdBatch16 | Relation::ProdBatch64 => {
            // Free bits: x, y (width each), the selector (log2 J bits), then
            // z_0 .. z_{J-1}. Accept iff x*y ≡ z_s (mod p) with x, y < p.
            let targets = relation.batch_targets().expect("batch relation");
            let index_bits = targets.trailing_zeros() as usize;
            let feed = |x: u64, y: u64, s: u64, zs: &[u64]| {
                let mut bits = relations::bits_of(&big(x), width);
                bits.extend(relations::bits_of(&big(y), width));
                bits.extend(relations::bits_of(&big(s), index_bits));
                for &z in zs {
                    bits.extend(relations::bits_of(&big(z), width));
                }
                bits
            };
            let bound = 1u64 << width;
            for _ in 0..1000 {
                let x = rng.below(c.p);
                let y = rng.below(c.p);
                let product = mulmod(x, y, c.p);
                let s = rng.below(targets as u64);
                let mut good: Vec<u64> = (0..targets).map(|_| rng.below(bound)).collect();
                good[s as usize] = product;
                check(network, &feed(x, y, s, &good), true, &mut v, meter);
                // The selected word is wrong: reject.
                let mut wrong = good.clone();
                wrong[s as usize] = (product + 1) % bound;
                check(network, &feed(x, y, s, &wrong), false, &mut v, meter);
                // The product sits only in a non-selected word: reject.
                if targets > 1 {
                    let other = ((s + 1) % targets as u64) as usize;
                    let mut misplaced = good.clone();
                    misplaced[other] = product;
                    misplaced[s as usize] = (product + rng.below(bound - 1) + 1) % bound;
                    check(network, &feed(x, y, s, &misplaced), false, &mut v, meter);
                }
            }
            // Every selector value accepts when its word holds the product.
            for _ in 0..50 {
                let x = rng.below(c.p);
                let y = rng.below(c.p);
                let product = mulmod(x, y, c.p);
                let base: Vec<u64> = (0..targets).map(|_| rng.below(bound)).collect();
                for s in 0..targets as u64 {
                    let mut good = base.clone();
                    good[s as usize] = product;
                    check(network, &feed(x, y, s, &good), true, &mut v, meter);
                }
            }
            // Non-canonical operands (x >= p or y >= p) are rejected.
            let zeros = vec![0u64; targets];
            if c.p < bound {
                check(network, &feed(c.p, 1, 0, &zeros), false, &mut v, meter);
                check(network, &feed(1, c.p, 0, &zeros), false, &mut v, meter);
            }
        }
        Relation::NeqWitness => {
            let index_bits = (1usize..)
                .find(|&k| (1usize << k) >= width)
                .expect("width >= 2");
            let index_space = 1u64 << index_bits;
            // Free bits in creation order: x, y, index, then the carry chain.
            let feed = |x: u64, y: u64, i: u64, carries: &[bool]| {
                let mut bits = relations::bits_of(&big(x), width);
                bits.extend(relations::bits_of(&big(y), width));
                bits.extend(relations::bits_of(&big(i), index_bits));
                bits.extend(carries.iter().copied());
                bits
            };
            // The carry chain is uniquely determined: c_j = c_{j-1} or
            // (i == j and x_j != y_j).
            let carries_of = |x: u64, y: u64, i: u64| -> Vec<bool> {
                let mut carried = false;
                let mut carries = Vec::with_capacity(width);
                for j in 0..width {
                    let differs = ((x >> j) & 1) != ((y >> j) & 1);
                    carried = carried || (i == j as u64 && differs);
                    carries.push(carried);
                }
                carries
            };
            let expected = |x: u64, y: u64, i: u64| {
                i < width as u64 && ((x >> i) & 1) != ((y >> i) & 1)
            };
            if width <= 8 {
                // Exhaustive: every pair, every index, with the forced carries.
                for x in 0..1u64 << width {
                    for y in 0..1u64 << width {
                        for i in 0..index_space {
                            let carries = carries_of(x, y, i);
                            check(
                                network,
                                &feed(x, y, i, &carries),
                                expected(x, y, i),
                                &mut v,
                                meter,
                            );
                        }
                    }
                }
            } else {
                for _ in 0..2000 {
                    let x = rng.below(1u64 << width);
                    let y = rng.below(1u64 << width);
                    let i = rng.below(index_space);
                    let carries = carries_of(x, y, i);
                    check(
                        network,
                        &feed(x, y, i, &carries),
                        expected(x, y, i),
                        &mut v,
                        meter,
                    );
                }
                // Diagonal: x == y rejects every index.
                for _ in 0..100 {
                    let x = rng.below(1u64 << width);
                    for i in 0..index_space {
                        let carries = carries_of(x, x, i);
                        check(network, &feed(x, x, i, &carries), false, &mut v, meter);
                    }
                }
                // Hamming distance one: the differing position accepts.
                for _ in 0..100 {
                    let x = rng.below(1u64 << width);
                    let i = rng.below(width as u64);
                    let carries = carries_of(x, x ^ (1 << i), i);
                    check(
                        network,
                        &feed(x, x ^ (1 << i), i, &carries),
                        true,
                        &mut v,
                        meter,
                    );
                }
            }
            // The carry chain is forced: flipping any carry bit rejects.
            for _ in 0..200 {
                let x = rng.below(1u64 << width);
                let y = rng.below(1u64 << width);
                let i = rng.below(index_space);
                let mut carries = carries_of(x, y, i);
                let j = rng.below(width as u64) as usize;
                carries[j] = !carries[j];
                check(network, &feed(x, y, i, &carries), false, &mut v, meter);
            }
        }
        Relation::GroupLawHash => {
            for x in 0..c.p {
                let Some((_, y)) = lift(c, x) else { continue };
                for y in [y, c.p - y] {
                    let first = to_point(Some((x, y)));
                    let other = to_point(pt_add(c, target, pt_neg(c, Some((x, y)))));
                    let expected = bases[0].contains(curve, &first, meter).unwrap()
                        && bases[1].contains(curve, &other, meter).unwrap();
                    let mut bits = relations::bits_of(&big(x), width);
                    bits.extend(relations::bits_of(&big(y), width));
                    check(network, &bits, expected, &mut v, meter);
                }
            }
        }
    }
    v
}

/// Spurious-solution rate of a Monte-Carlo check (delphi a5 escape class 1).
/// `samples` uniform triples (`x, y < p`, `z` a uniform `width`-bit word) go
/// through the built network and through the direct predicate; `samples`
/// targeted triples draw `z` from the passing words of their `(x, y)` to
/// confirm the circuit accepts spurious witnesses; a further 2^20 uniform
/// triples go through the direct predicate only (the network is too slow to
/// see ~1/65537 by uniform sampling). `spurious_rate_vs_modp` is the
/// fraction of triples with `z != x*y mod p` that pass (prediction `1/q`).
fn spurious(
    network: &hashed_ecdl_tensor::network::Network,
    c: &ToyCurve,
    width: usize,
    moduli: &[u64],
    samples: usize,
    rng: &mut SplitMix,
    meter: &mut Meter,
) -> Value {
    let started = Instant::now();
    let bound = 1u64 << width;
    let product_of_moduli: u128 = moduli.iter().map(|&q| q as u128).product();
    let direct = |x: u64, y: u64, z: u64| {
        let product = x as u128 * y as u128;
        moduli.iter().all(|&q| {
            let q = q as u128;
            (product % q + q - z as u128 % q) % q == 0
        })
    };
    let run = |x: u64, y: u64, z: u64, meter: &mut Meter| {
        let mut bits = relations::bits_of(&big(x), width);
        bits.extend(relations::bits_of(&big(y), width));
        bits.extend(relations::bits_of(&big(z), width));
        relations::accepts(network, &bits, meter).expect("evaluation")
    };
    let (mut total, mut true_modp, mut mismatches) = (0usize, 0usize, 0usize);
    let (mut accepted, mut accepted_nontrue_modp) = (0usize, 0usize);
    let mut expected_pass_sum = 0f64;
    for _ in 0..samples {
        let x = rng.below(c.p);
        let y = rng.below(c.p);
        let z = rng.below(bound);
        let pass = run(x, y, z, meter);
        if pass != direct(x, y, z) {
            mismatches += 1;
        }
        let product = x as u128 * y as u128;
        let is_true_modp = product % c.p as u128 == z as u128;
        // Exactly floor((2^b - 1 - r) / Q) + 1 words z' < 2^b pass, r = x*y mod Q.
        let r = product % product_of_moduli;
        expected_pass_sum += ((bound as u128 - 1 - r) / product_of_moduli + 1) as f64 / bound as f64;
        total += 1;
        true_modp += usize::from(is_true_modp);
        accepted += usize::from(pass);
        accepted_nontrue_modp += usize::from(pass && !is_true_modp);
    }
    let uniform_seconds = started.elapsed().as_secs_f64();
    // Targeted: z drawn from the passing words of (x, y).
    let (mut targeted, mut targeted_accepted, mut targeted_nontrue_modp) = (0usize, 0usize, 0usize);
    for _ in 0..samples {
        let x = rng.below(c.p);
        let y = rng.below(c.p);
        let product = x as u128 * y as u128;
        let r = product % product_of_moduli;
        let count = (bound as u128 - 1 - r) / product_of_moduli + 1;
        let z = (r + rng.below(count as u64) as u128 * product_of_moduli) as u64;
        let pass = run(x, y, z, meter);
        targeted += 1;
        targeted_accepted += usize::from(pass);
        targeted_nontrue_modp += usize::from(product % c.p as u128 != z as u128);
    }
    // Direct predicate only: 2^20 uniform triples.
    let direct_samples = 1usize << 20;
    let (mut direct_passes, mut direct_nontrue_modp) = (0usize, 0usize);
    for _ in 0..direct_samples {
        let x = rng.below(c.p);
        let y = rng.below(c.p);
        let z = rng.below(bound);
        let pass = direct(x, y, z);
        direct_passes += usize::from(pass);
        direct_nontrue_modp += usize::from(pass && (x as u128 * y as u128) % c.p as u128 != z as u128);
    }
    json!({
        "samples": total,
        "true_modp": true_modp,
        "accepted": accepted,
        "accept_rate": accepted as f64 / total as f64,
        "expected_accept_rate_uniform_z": expected_pass_sum / total as f64,
        "accepted_nontrue_modp": accepted_nontrue_modp,
        "spurious_rate_vs_modp": accepted_nontrue_modp as f64 / (total - true_modp) as f64,
        "network_direct_mismatches": mismatches,
        "targeted_samples": targeted,
        "targeted_accepted": targeted_accepted,
        "targeted_nontrue_modp": targeted_nontrue_modp,
        "direct_samples": direct_samples,
        "direct_passes": direct_passes,
        "direct_accept_rate": direct_passes as f64 / direct_samples as f64,
        "direct_spurious_rate_vs_modp": direct_nontrue_modp as f64 / direct_samples as f64,
        "one_over_q": (moduli.len() == 1).then(|| 1.0 / moduli[0] as f64),
        "one_over_Q_log2": -(product_of_moduli as f64).log2(),
        "seconds": {
            "uniform_network": uniform_seconds,
            "total": started.elapsed().as_secs_f64(),
        },
    })
}

// ---------------------------------------------------------------------------
// Main.
// ---------------------------------------------------------------------------

fn run() -> Result<(), String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.iter().any(|a| a == "--help") {
        println!("{USAGE}");
        return Ok(());
    }
    if let Some(position) = args.iter().position(|a| a == "--verify-td") {
        let td_path = args.get(position + 1).ok_or("--verify-td needs a file")?;
        let gr_position = args
            .iter()
            .position(|a| a == "--gr")
            .ok_or("--verify-td needs --gr")?;
        let gr_path = args.get(gr_position + 1).ok_or("--gr needs a file")?;
        let graph = read_pace(&std::fs::read_to_string(gr_path).map_err(|e| e.to_string())?)?;
        let td = std::fs::read_to_string(td_path).map_err(|e| e.to_string())?;
        let verdict = verify_tree_decomposition(&graph, &td);
        println!(
            "{}",
            json!({
                "gr": gr_path, "td": td_path,
                "variables": graph.variable_count(), "primal_edges": graph.edge_count(),
                "width": verdict.as_ref().ok(), "valid": verdict.is_ok(),
                "error": verdict.as_ref().err(),
            })
        );
        return verdict
            .map(|_| ())
            .map_err(|e| format!("invalid tree decomposition: {e}"));
    }
    let options = parse(&args)?;
    if let Some(dir) = &options.export_gr {
        std::fs::create_dir_all(dir).map_err(|e| format!("create {dir}: {e}"))?;
    }
    let mut rows = Vec::new();
    for &bits in &options.bits {
        let mut rng = SplitMix(options.seed ^ (u64::from(bits) << 32));
        let toy = find_curve(bits, &mut rng);
        let mut meter = meter();
        let curve = Curve::new(
            big(toy.p),
            big(toy.a),
            big(toy.b),
            big(toy.order),
            to_point(Some(toy.generator)),
            &mut meter,
        )
        .map_err(|e| format!("curve certification: {e}"))?;
        let width = curve.modulus().bits() as usize;
        assert_eq!(width as u32, bits);
        let (bases, hash_json) = hash_bases(&curve, &toy, &mut meter);
        let validating = bits <= options.validate_max_bits;
        for &relation in &options.relations {
            let low_bits = relation.low_bits(width);
            let target = plant_target(
                relation, &curve, &toy, &bases, low_bits, &mut rng, validating, &mut meter,
            );
            let target_point = to_point(target);
            for &multiplier in &options.multipliers {
                let started = Instant::now();
                let (network, layout) = match relation {
                    Relation::NeqWitness => {
                        let width = curve.modulus().bits() as usize;
                        let built = relations::neq_witness_with_layout(width, &mut meter)
                            .map_err(|e| format!("{}: {e}", relation.name()))?;
                        (built.0, Some(built.1))
                    }
                    _ => (
                        relations::build(
                            relation,
                            &curve,
                            &bases,
                            &target_point,
                            multiplier,
                            &mut meter,
                        )
                        .map_err(|e| {
                            format!("{} {}: {e}", relation.name(), multiplier_name(multiplier))
                        })?,
                        None,
                    ),
                };
                let build_seconds = started.elapsed().as_secs_f64();
                let edges = network.edge_count();
                let started = Instant::now();
                let graph = PrimalGraph::from_network(&network);
                let primal_seconds = started.elapsed().as_secs_f64();
                let started = Instant::now();
                let arity_ok = graph.maximum_arity() <= options.minfill_max_arity;
                let analysis = analyse(
                    &graph,
                    options.restarts,
                    arity_ok && bits <= options.minfill_max_bits,
                    arity_ok,
                );
                let analysis_seconds = started.elapsed().as_secs_f64();
                let upper_bound = [
                    Some(analysis.min_degree.width),
                    analysis.min_fill.as_ref().map(|r| r.width),
                    analysis.min_fill_lazy.as_ref().map(|r| r.width),
                ]
                .into_iter()
                .flatten()
                .min();
                let gr_file = options.export_gr.as_ref().map(|dir| {
                    let name = format!(
                        "{}/{}-{}-b{}.gr",
                        dir,
                        relation.name(),
                        multiplier_name(multiplier),
                        bits
                    );
                    let mut out =
                        std::io::BufWriter::new(std::fs::File::create(&name).expect("gr file"));
                    write_pace(&graph, &mut out).expect("gr write");
                    name
                });
                let validation = validating.then(|| {
                    let started = Instant::now();
                    let v = validate(
                        relation, &network, &curve, &toy, &bases, target, low_bits, &mut rng,
                        &mut meter,
                    );
                    json!({
                        "evaluated": v.evaluated,
                        "positives": v.positives,
                        "accepted": v.accepted,
                        "mismatches": v.mismatches,
                        "passed": v.mismatches == 0 && v.positives >= 1,
                        "seconds": started.elapsed().as_secs_f64(),
                    })
                });
                let log2_s = (edges as f64).log2();
                let params = relation_params(relation, width, toy.p);
                // Sum-of-log-q accounting: measure every cascade part alone.
                let parts = relation
                    .crt_kind()
                    .map(|_| {
                        let started = Instant::now();
                        let mut list = Vec::new();
                        for q in relation_moduli(relation, width) {
                            let part = relations::prod_mod_q(width, &big(q), &mut meter)
                                .map_err(|e| format!("prod-modq part {q}: {e}"))?;
                            let graph = PrimalGraph::from_network(&part);
                            let arity_ok = graph.maximum_arity() <= options.minfill_max_arity;
                            let analysis = analyse(
                                &graph,
                                options.restarts,
                                arity_ok && bits <= options.minfill_max_bits,
                                arity_ok,
                            );
                            list.push(json!({
                                "q": q,
                                "chunk_bits": (q - 1).ilog2() as usize + 1,
                                "log2_q": (q as f64).log2(),
                                "lower_bound": analysis.lower_bound,
                                "min_degree": analysis.min_degree.width,
                                "min_fill": analysis.min_fill.as_ref().map(|r| r.width),
                                "min_fill_lazy": analysis.min_fill_lazy.as_ref().map(|r| r.width),
                            }));
                        }
                        let sum = |key: &str| {
                            list.iter().filter_map(|v| v[key].as_u64()).sum::<u64>()
                        };
                        let max = |key: &str| list.iter().filter_map(|v| v[key].as_u64()).max();
                        Ok::<Value, String>(json!({
                            "parts": list,
                            "sum_lower_bound": sum("lower_bound"),
                            "sum_min_degree": sum("min_degree"),
                            "sum_min_fill": sum("min_fill"),
                            "min_fill_parts": list.iter().filter(|v| !v["min_fill"].is_null()).count(),
                            "sum_min_fill_lazy": sum("min_fill_lazy"),
                            "max_part_lower_bound": max("lower_bound"),
                            "max_part_min_degree": max("min_degree"),
                            "seconds": started.elapsed().as_secs_f64(),
                        }))
                    })
                    .transpose()?;
                let spurious_json = (options.spurious_samples > 0
                    && (relation.mod_q().is_some() || relation.crt_kind().is_some()))
                .then(|| {
                    spurious(
                        &network,
                        &toy,
                        width,
                        &relation_moduli(relation, width),
                        options.spurious_samples,
                        &mut rng,
                        &mut meter,
                    )
                });
                let signal_certification = layout.as_ref().map(|l| {
                    let (graph, td, claimed) = relations::neq_signal_certification(l);
                    let verdict = verify_tree_decomposition(&graph, &td);
                    let analysis = analyse(&graph, options.restarts, true, false);
                    json!({
                        "variables": l.variables,
                        "index_bits": l.index_bits,
                        "certified_width": claimed,
                        "td_verified": verdict.is_ok(),
                        "verified_width": verdict.as_ref().ok().copied(),
                        "verify_error": verdict.err(),
                        "clique_lower": graph.clique_lower_bound(),
                        "lower_bound": analysis.lower_bound,
                        "min_degree": analysis.min_degree.width,
                        "min_fill": analysis.min_fill.as_ref().map(|r| r.width),
                    })
                });
                let row = json!({
                    "bits": bits,
                    "relation": relation.name(),
                    "multiplier": multiplier_name(multiplier),
                    "slots": relation.slots(),
                    "low_bits": low_bits,
                    "curve": {
                        "p": toy.p, "a": toy.a, "b": toy.b, "order": toy.order,
                        "generator": [toy.generator.0, toy.generator.1],
                        "target": target.map(|(x, y)| json!([x, y])).unwrap_or(Value::Null),
                    },
                    "hash": if relation.uses_hash() { hash_json.clone() } else { Value::Null },
                    "edges": edges,
                    "vertices": network.vertex_count(),
                    "max_degree": network.maximum_degree(),
                    "max_arity": graph.maximum_arity(),
                    "free_bits": network.input_bit_count(),
                    "interface_bits": network.interface().len(),
                    "primal_edges": graph.edge_count(),
                    "lower_bound_clique": graph.clique_lower_bound(),
                    "lower_bound": analysis.lower_bound,
                    "core_variables": analysis.core_variables,
                    "core_edges": analysis.core_edges,
                    "reduction_width": analysis.reduction_width,
                    "core_mmd_plus": analysis.core_mmd_plus,
                    "exact": analysis.exact,
                    "min_degree": {
                        "width": analysis.min_degree.width,
                        "log2_cost": analysis.min_degree.log2_cost,
                    },
                    "min_fill": analysis.min_fill.as_ref().map(|run| json!({
                        "width": run.width,
                        "log2_cost": run.log2_cost,
                    })).unwrap_or(Value::Null),
                    "min_fill_lazy": analysis.min_fill_lazy.as_ref().map(|run| json!({
                        "width": run.width,
                        "log2_cost": run.log2_cost,
                    })).unwrap_or(Value::Null),
                    "upper_bound": upper_bound,
                    "restarts": options.restarts,
                    "gr_file": gr_file,
                    "d1_exponent_c1": edges as f64 / log2_s.sqrt(),
                    "brute_force_exponent": edges,
                    "enumeration_exponent": (relation.slots() - 1) as f64 * width as f64 / relation.slots() as f64,
                    "rho_exponent": width as f64 / 2.0,
                    "signal_certification": signal_certification.unwrap_or(Value::Null),
                    "params": params,
                    "parts": parts.unwrap_or(Value::Null),
                    "spurious": spurious_json.unwrap_or(Value::Null),
                    "validation": validation.unwrap_or(Value::Null),
                    "seconds": {
                        "build": build_seconds,
                        "primal": primal_seconds,
                        "analysis": analysis_seconds,
                    },
                });
                println!("{row}");
                rows.push(row);
            }
        }
    }
    if let Some(out) = &options.out {
        std::fs::write(out, serde_json::to_string_pretty(&rows).unwrap() + "\n")
            .map_err(|e| format!("write {out}: {e}"))?;
    }
    Ok(())
}

fn main() {
    if let Err(message) = run() {
        eprintln!("tensor-treewidth: {message}");
        std::process::exit(1);
    }
}
