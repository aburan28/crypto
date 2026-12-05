#![recursion_limit = "256"]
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
use hashed_ecdl_tensor::relations::{self, Relation, ThueLayout, ThueStart};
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
[--relations grouplaw-hash,grouplaw-smallx,semaev-s3-smallx,chained-s3-smallx,neq-witness,prod-bb,prod-bh,prod-hh,thue-skel,thue-signed,thue-s3-step,thue-chain-3,thue-chain-4,cm-rand,cm-one,cm-two,cm-neg,cf-lin-shape,prod-modq-3,prod-modq-7,prod-modq-251,prod-modq-65537,prod-crt-small,prod-crt-medium,prod-crt-two,prod-batch-1,prod-batch-4,prod-batch-16,prod-batch-64,xonly-smallx,xonly-hash,s3-universal,chained-s4-smallx,chained-s5-smallx,xonly-smalld] \
[--multipliers fourier,schoolbook,karatsuba] [--minfill-max-bits 24] [--minfill-max-arity 16] \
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
                        "karatsuba" => Ok(Multiplier::Karatsuba),
                        "karatsuba4" => Ok(Multiplier::Karatsuba4),
                        "karatsuba16" => Ok(Multiplier::Karatsuba16),
                        "karatsuba3" => Ok(Multiplier::Karatsuba3),
                        "karatsuba4split" => Ok(Multiplier::KaratsubaSplit4),
                        "carrysave" => Ok(Multiplier::CarrySave),
                        "booth" => Ok(Multiplier::Booth),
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
        Multiplier::Karatsuba => "karatsuba",
        Multiplier::Karatsuba4 => "karatsuba4",
        Multiplier::Karatsuba16 => "karatsuba16",
        Multiplier::Karatsuba3 => "karatsuba3",
        Multiplier::KaratsubaSplit4 => "karatsuba4split",
        Multiplier::CarrySave => "carrysave",
        Multiplier::Booth => "booth",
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

// ---------------------------------------------------------------------------
// Thue-relayed relations (X3 exp 3): normalised curve, Thue pairs, witnesses.
// ---------------------------------------------------------------------------

/// Normalise `E: y^2 = x^3 + ax + b` by `(x, y) -> (t^2 x, t^3 y)` so that
/// `a' = a t^4 mod p` is a small positive integer. Returns `(t, trials, a',
/// b' = b t^6 mod p)`.
fn normalise(curve: &ToyCurve) -> (u64, u64, i64, u64) {
    let p = curve.p;
    let mut t = 0u64;
    let mut trials = 0u64;
    loop {
        t += 1;
        trials += 1;
        let t2 = mulmod(t, t, p);
        let t4 = mulmod(t2, t2, p);
        let value = mulmod(curve.a, t4, p);
        let centered = if value <= p / 2 {
            value as i64
        } else {
            value as i64 - p as i64
        };
        if (1..=15).contains(&centered) {
            return (t, trials, centered, mulmod(curve.b, mulmod(t4, t2, p), p));
        }
        assert!(trials < 1 << 34, "no normalising scalar found");
    }
}

/// A Thue pair of `z`: `(u, v)` with `u = z v (mod p)`, `|u|, |v| <= bound`
/// (best-v scan, `v > 0`).
fn thue_pair(p: u64, z: u64, bound: u64) -> Option<(i64, i64)> {
    (1..=bound).find_map(|v| {
        let r = mulmod(z % p, v, p);
        let u = if r <= p / 2 {
            r as i64
        } else {
            r as i64 - p as i64
        };
        (u.unsigned_abs() <= bound).then_some((u, v as i64))
    })
}

/// Every Thue pair with `0 < |v| <= bound`.
fn all_thue_pairs(p: u64, z: u64, bound: u64) -> Vec<(i64, i64)> {
    let mut pairs = Vec::new();
    for v in -(bound as i64)..=(bound as i64) {
        if v == 0 {
            continue;
        }
        let r = mulmod(z % p, v.unsigned_abs(), p);
        let r = if v < 0 { (p - r) % p } else { r };
        let u = if r <= p / 2 {
            r as i64
        } else {
            r as i64 - p as i64
        };
        if u.unsigned_abs() <= bound {
            pairs.push((u, v));
        }
    }
    pairs
}

/// The field element carried by a Thue pair (`v` nonzero).
fn pair_value(p: u64, pair: (i64, i64)) -> u64 {
    let (u, v) = (pair.0.rem_euclid(p as i64) as u64, pair.1.rem_euclid(p as i64) as u64);
    mulmod(u, invmod(v, p), p)
}

/// Semaev's S3 on a curve, evaluated directly in the field.
fn s3_direct(curve: &ToyCurve, z: u64, x: u64, zp: u64) -> u64 {
    let p = curve.p;
    let (a, b) = (curve.a, curve.b % p);
    let two_b = (b as u128 * 2 % p as u128) as u64;
    let four_b = (b as u128 * 4 % p as u128) as u64;
    let sub = |u: u64, v: u64| submod(u, v, p);
    let difference = sub(z, x);
    let big_a = mulmod(difference, difference, p);
    let sum = addmod(z, x, p);
    let product = mulmod(z, x, p);
    let inner = addmod(mulmod(sum, addmod(product, a, p), p), two_b, p);
    let product_minus_a = sub(product, a);
    let big_c = sub(
        mulmod(product_minus_a, product_minus_a, p),
        mulmod(four_b, sum, p),
    );
    sub(
        addmod(mulmod(big_a, mulmod(zp, zp, p), p), big_c, p),
        mulmod(mulmod(inner, zp, p), 2, p),
    )
}

/// Driver-side inputs of one step.
#[derive(Clone, Copy, Debug)]
struct StepInput {
    z: (i64, i64),
    x: u64,
    zp: (i64, i64),
}

/// Integer witnesses of one step, computed independently of the encoder.
/// `valid` is false when an identity failed; the then-unset words stay zero.
#[derive(Clone, Copy, Debug, Default)]
struct StepWitness {
    a: (i64, i64),
    qa: i128,
    b: (i64, i64),
    qb: i128,
    c: (i64, i64),
    qc: i128,
    t1: (i64, i64),
    qt1: i128,
    t1p: (i64, i64),
    qt2: i128,
    qclose: i128,
    valid: bool,
}

fn exact_quotient(lhs: i128, p: i128) -> Option<i128> {
    (lhs % p == 0).then(|| lhs / p)
}

/// Witness words of one step from the integer identities:
/// `(u - xv)^2 A2 = v^2 A1 + q p`, `N_B B2 = v^2 beta2 B1 + q p` with
/// `N_B = (u + xv)(ux + a'v) beta2 + 2 beta1 v^2`, `N_C C2 = v^2 beta2 C1 + q p`
/// with `N_C = (ux - a'v)^2 beta2 - 4 beta1 v (u + xv)`, `A1 u'^2 T2 = A2 v'^2 T1 + q p`,
/// `B1 u' T2' = B2 v' T1' + q p` and
/// `T1 T2' C2 - 2 T1' T2 C2 + C1 T2 T2' = q p`; the pairs `(A1, A2)`, ... are
/// Thue pairs of the field values `A = (z - x)^2`, `B`, `C`, `A z'^2`, `B z'`.
fn step_witness(
    curve: &ToyCurve,
    beta: (i64, i64),
    step: &StepInput,
    pair: &dyn Fn(u64) -> Option<(i64, i64)>,
) -> StepWitness {
    let p = curve.p;
    let big_p = p as i128;
    let a_prime = curve.a as i128;
    let (u, v) = (step.z.0 as i128, step.z.1 as i128);
    let (up, vp) = (step.zp.0 as i128, step.zp.1 as i128);
    let (beta1, beta2) = (beta.0 as i128, beta.1 as i128);
    let x = step.x as i128;
    let mut witness = StepWitness::default();
    if v == 0 || vp == 0 || beta2 == 0 {
        return witness;
    }
    let field = |numerator: i128, denominator: i128| -> u64 {
        let n = numerator.rem_euclid(big_p) as u64;
        let d = denominator.rem_euclid(big_p) as u64;
        mulmod(n, invmod(d, p), p)
    };
    let n_minus = u - x * v;
    let n_plus = u + x * v;
    let n_a = u * x + a_prime * v;
    let n_m = u * x - a_prime * v;
    let (zi, zpi) = (field(u, v), field(up, vp));
    let big_a = mulmod(submod(zi, step.x, p), submod(zi, step.x, p), p);
    let Some((a1, a2)) = pair(big_a) else {
        return witness;
    };
    let Some(qa) = exact_quotient(
        n_minus * n_minus * a2 as i128 - v * v * a1 as i128,
        big_p,
    ) else {
        return witness;
    };
    witness.a = (a1, a2);
    witness.qa = qa;
    let nb = n_plus * n_a * beta2 + 2 * beta1 * v * v;
    let big_b = field(nb, v * v * beta2);
    let Some((b1, b2)) = pair(big_b) else {
        return witness;
    };
    let Some(qb) = exact_quotient(
        nb * b2 as i128 - v * v * beta2 * b1 as i128,
        big_p,
    ) else {
        return witness;
    };
    witness.b = (b1, b2);
    witness.qb = qb;
    let nc = n_m * n_m * beta2 - 4 * beta1 * v * n_plus;
    let big_c = field(nc, v * v * beta2);
    let Some((c1, c2)) = pair(big_c) else {
        return witness;
    };
    let Some(qc) = exact_quotient(
        nc * c2 as i128 - v * v * beta2 * c1 as i128,
        big_p,
    ) else {
        return witness;
    };
    witness.c = (c1, c2);
    witness.qc = qc;
    let Some((t1, t2)) = pair(mulmod(big_a, mulmod(zpi, zpi, p), p)) else {
        return witness;
    };
    let Some(qt1) = exact_quotient(
        a1 as i128 * up * up * t2 as i128 - a2 as i128 * vp * vp * t1 as i128,
        big_p,
    ) else {
        return witness;
    };
    witness.t1 = (t1, t2);
    witness.qt1 = qt1;
    let Some((t1p, t2p)) = pair(mulmod(big_b, zpi, p)) else {
        return witness;
    };
    let Some(qt2) = exact_quotient(
        b1 as i128 * up * t2p as i128 - b2 as i128 * vp * t1p as i128,
        big_p,
    ) else {
        return witness;
    };
    witness.t1p = (t1p, t2p);
    witness.qt2 = qt2;
    let Some(qclose) = exact_quotient(
        t1 as i128 * t2p as i128 * c2 as i128
            - 2 * t1p as i128 * t2 as i128 * c2 as i128
            + c1 as i128 * t2 as i128 * t2p as i128,
        big_p,
    ) else {
        return witness;
    };
    witness.qclose = qclose;
    witness.valid = true;
    witness
}

/// Little-endian two's-complement bits.
fn signed_bits(value: i128, width: usize) -> Vec<bool> {
    let pattern = value.rem_euclid(1i128 << width);
    (0..width).map(|i| (pattern >> i) & 1 == 1).collect()
}

/// Free-word values in the layout's allocation order.
fn thue_values(
    layout: &ThueLayout,
    xs: &[u64],
    steps: &[StepInput],
    witnesses: &[StepWitness],
    start: ThueStart,
    free_target: bool,
) -> Vec<i128> {
    let mut values: Vec<i128> = xs.iter().map(|&x| x as i128).collect();
    for (index, (step, witness)) in steps.iter().zip(witnesses).enumerate() {
        if index == 0 && start == ThueStart::Free {
            values.extend([step.z.0 as i128, step.z.1 as i128]);
        }
        let last = index + 1 == steps.len();
        if !(last && !free_target) {
            values.extend([step.zp.0 as i128, step.zp.1 as i128]);
        }
        values.extend([
            witness.a.0 as i128,
            witness.a.1 as i128,
            witness.qa,
            witness.b.0 as i128,
            witness.b.1 as i128,
            witness.qb,
            witness.c.0 as i128,
            witness.c.1 as i128,
            witness.qc,
            witness.t1.0 as i128,
            witness.t1.1 as i128,
            witness.qt1,
            witness.t1p.0 as i128,
            witness.t1p.1 as i128,
            witness.qt2,
            witness.qclose,
        ]);
    }
    debug_assert_eq!(values.len(), layout.free.len());
    values
}

/// The free input bits of a Thue network for these values.
fn thue_feed(layout: &ThueLayout, values: &[i128]) -> Vec<bool> {
    assert_eq!(layout.free.len(), values.len(), "Thue free-word layout");
    let mut bits = Vec::new();
    for ((_, width), value) in layout.free.iter().zip(values) {
        bits.extend(signed_bits(*value, *width));
    }
    bits
}

/// Everything the driver needs about one Thue-relayed network.
struct ThueContext {
    spec: relations::ThueSpec,
    layout: relations::ThueLayout,
    normalized: ToyCurve,
    target: (i64, i64),
    trials: u64,
    slots: usize,
    start: relations::ThueStart,
    free_target: bool,
    /// Small-x points (abscissae) whose sum is the target point.
    planted: Vec<(u64, u64)>,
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
    if relation.is_pure_combinatorial() {        // Pure combinatorial controls: the target plays no role.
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
    if accepted != expected && v.mismatches < 3 && std::env::var_os("THUE_DEBUG").is_some() {
        let mut tags = relations::rejecting_tags(network, bits, meter).expect("evaluation");
        tags.sort();
        tags.dedup();
        let first = relations::first_program_rejection(network, bits, meter).expect("evaluation");
        eprintln!("debug reject expected={expected} tags={} first={:?} program={first:?}", tags.len(), tags.first());
    }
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
    thue: Option<&ThueContext>,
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
        Relation::ThueSigned => {
            // Free bits: a1, a2, b1, b2, c2, c1 (w each), q (w + 2), all two's
            // complement. Expected semantics: the exact big-integer identity.
            let w = width.div_ceil(2) + 2;
            let q_bits = w + 2;
            let big_p = c.p as i128;
            let bound = isqrt(c.p);
            let limit = 1i64 << (w - 1);
            let q_limit = 1i128 << (q_bits - 1);
            let feed = |ops: &[i64; 6], q: i128| {
                let mut bits = Vec::new();
                for value in ops {
                    bits.extend(signed_bits(*value as i128, w));
                }
                bits.extend(signed_bits(q, q_bits));
                bits
            };
            let identity = |ops: &[i64; 6], q: i128| {
                let o: Vec<i128> = ops.iter().map(|&value| value as i128).collect();
                o[0] * o[1] * o[4] - o[2] * o[3] * o[5] == q * big_p
            };
            // A positive and its perturbations (quotient +-1, each operand +-1).
            let positive = |ops: [i64; 6], v: &mut Validation, meter: &mut Meter| {
                let Some(q) = exact_quotient(
                    ops[0] as i128 * ops[1] as i128 * ops[4] as i128
                        - ops[2] as i128 * ops[3] as i128 * ops[5] as i128,
                    big_p,
                ) else {
                    return;
                };
                if q.abs() >= q_limit {
                    return;
                }
                check(network, &feed(&ops, q), true, v, meter);
                for delta in [-1i128, 1] {
                    if (q + delta).abs() < q_limit {
                        check(network, &feed(&ops, q + delta), false, v, meter);
                    }
                }
                for index in 0..6 {
                    let mut perturbed = ops;
                    perturbed[index] = if perturbed[index] + 1 < limit {
                        perturbed[index] + 1
                    } else {
                        perturbed[index] - 1
                    };
                    check(network, &feed(&perturbed, q), false, v, meter);
                }
            };
            let residue = |value: i64| value.rem_euclid(c.p as i64) as u64;
            let nonzero_below = |rng: &mut SplitMix, bound: u64| loop {
                let value = rng.below(bound + 1) as i64;
                if value != 0 {
                    break if rng.next() & 1 == 1 { value } else { -value };
                }
            };
            // Thue-shaped positives, type 1: (a1/a2)(b1/b2) = c1/c2 with every
            // pair a Thue pair of random field elements.
            for _ in 0..400 {
                let alpha = 1 + rng.below(c.p - 1);
                let gamma = 1 + rng.below(c.p - 1);
                let (a1, a2) = thue_pair(c.p, alpha, bound).unwrap();
                let (b1, b2) = thue_pair(c.p, gamma, bound).unwrap();
                let Some((c1, c2)) = thue_pair(c.p, mulmod(alpha, gamma, c.p), bound) else {
                    continue;
                };
                positive([a1, a2, b1, b2, c2, c1], &mut v, meter);
            }
            // Type 2: random numerators in the Thue range, the second pair a
            // Thue pair of a1 b1 c2 / c1.
            for _ in 0..400 {
                let (a1, b1, c2, c1) = (
                    nonzero_below(rng, bound),
                    nonzero_below(rng, bound),
                    nonzero_below(rng, bound),
                    nonzero_below(rng, bound),
                );
                let rho = mulmod(
                    mulmod(
                        mulmod(residue(a1), residue(b1), c.p),
                        residue(c2),
                        c.p,
                    ),
                    invmod(residue(c1), c.p),
                    c.p,
                );
                let Some((a2, b2)) = thue_pair(c.p, rho, bound) else {
                    continue;
                };
                positive([a1, a2, b1, b2, c2, c1], &mut v, meter);
            }
            // Random full-range tuples and the extremes: expected is the
            // exact big-integer identity itself (aliasing probe).
            for _ in 0..2000 {
                let mut ops = [0i64; 6];
                for value in &mut ops {
                    *value = rng.below(1u64 << w) as i64 - limit;
                }
                let q = rng.below(1u64 << q_bits) as i128 - q_limit;
                check(network, &feed(&ops, q), identity(&ops, q), &mut v, meter);
            }
            for pattern in 0..64u32 {
                let mut ops = [0i64; 6];
                for (index, value) in ops.iter_mut().enumerate() {
                    *value = if pattern >> index & 1 == 1 {
                        limit - 1
                    } else {
                        -limit
                    };
                }
                for q in [0i128, -q_limit, q_limit - 1] {
                    check(network, &feed(&ops, q), identity(&ops, q), &mut v, meter);
                }
            }
        }
        Relation::ThueS3Step | Relation::ThueChain3 | Relation::ThueChain4 => {
            let context = thue.expect("Thue context");
            let layout = &context.layout;
            let e = &context.normalized;
            let p = e.p;
            let bound = isqrt(p) + 1;
            let beta = context.spec.beta;
            let pair = |value: u64| thue_pair(p, value, bound);
            let c_bits = layout.c_bits;
            let start = context.start;
            let free_target = context.free_target;
            let small_point = |rng: &mut SplitMix| loop {
                let x = rng.below(1u64 << c_bits);
                if let Some(point) = lift(e, x) {
                    break if rng.next() & 1 == 1 {
                        point
                    } else {
                        (point.0, p - point.1)
                    };
                }
            };
            // Expected semantics, independent of the witnesses: every step
            // has nonzero denominators and S3(z, x, z') = 0 in the field.
            // `expect_witness` is false for a perturbed-witness feed: a
            // single-field perturbation breaks at least one gadget identity
            // exactly (the changed term enters with a nonzero coefficient of
            // magnitude far below 2^N), so the network must reject such a
            // feed whatever the field identity says.
            let evaluate = |xs: &[u64],
                            steps: &[StepInput],
                            witnesses: &[StepWitness],
                            expect_witness: bool,
                            v: &mut Validation,
                            meter: &mut Meter| {
                let field_identity = steps.iter().all(|step| {
                    step.z.1 != 0
                        && step.zp.1 != 0
                        && s3_direct(
                            e,
                            pair_value(p, step.z),
                            step.x,
                            pair_value(p, step.zp),
                        ) == 0
                });
                // The network's language is "S3 = 0 with a Thue certificate
                // inside the word widths". An honest step for which
                // `step_witness` finds no certificate (it returns its
                // default) lies outside that language.
                let certifiable = witnesses.iter().all(|witness| witness.valid);
                let expected = expect_witness && field_identity && certifiable;
                let values = thue_values(layout, xs, steps, witnesses, start, free_target);
                if std::env::var_os("THUE_DEBUG").is_some() && v.evaluated < 6 {
                    for (step, witness) in steps.iter().zip(witnesses) {
                        eprintln!(
                            "debug step z=({},{}) x={} zp=({},{}) s3={} valid={} qa={} qb={} qc={} qt1={} qt2={} qclose={}",
                            step.z.0, step.z.1, step.x, step.zp.0, step.zp.1,
                            s3_direct(e, pair_value(p, step.z), step.x, pair_value(p, step.zp)),
                            witness.valid, witness.qa, witness.qb, witness.qc, witness.qt1, witness.qt2, witness.qclose,
                        );
                    }
                    eprintln!("debug expected={} free={:?}", expected, layout.free);
                }
                check(network, &thue_feed(layout, &values), expected, v, meter);
            };
            let witnesses_of = |steps: &[StepInput]| -> Vec<StepWitness> {
                steps
                    .iter()
                    .map(|step| step_witness(e, beta, step, &pair))
                    .collect()
            };
            let evaluate_steps = |xs: &[u64],
                                 steps: &[StepInput],
                                 v: &mut Validation,
                                 meter: &mut Meter| {
                let witnesses = witnesses_of(steps);
                evaluate(xs, steps, &witnesses, true, v, meter);
                witnesses
            };
            if free_target {
                for _ in 0..80 {
                    let x = small_point(rng).0;
                    let z = loop {
                        let candidate = rng.below(p);
                        if lift(e, candidate).is_some() {
                            break candidate;
                        }
                    };
                    let (t_point, p_point) = (lift(e, z).unwrap(), lift(e, x).unwrap());
                    let sums = [
                        pt_add(e, Some(t_point), Some(p_point)),
                        pt_add(e, Some(t_point), pt_neg(e, Some(p_point))),
                    ];
                    if sums.iter().any(Option::is_none) {
                        continue;
                    }
                    let mut roots: Vec<u64> = sums.iter().map(|sum| sum.unwrap().0).collect();
                    // Independent root count: S3(z, x, .) vanishes exactly on x(T +- P).
                    let mut all_roots: Vec<u64> =
                        (0..p).filter(|&zp| s3_direct(e, z, x, zp) == 0).collect();
                    roots.sort_unstable();
                    all_roots.sort_unstable();
                    assert_eq!(roots, all_roots, "S3 roots differ from x(T +- P)");
                    let z_pairs = all_thue_pairs(p, z, bound);
                    let xs = [x];
                    // Every Thue representation of a root is accepted.
                    for root in &roots {
                        for zp in all_thue_pairs(p, *root, bound) {
                            for (count, z_pair) in z_pairs.iter().enumerate() {
                                let steps = [StepInput { z: *z_pair, x, zp }];
                                let witnesses = witnesses_of(&steps);
                                evaluate(&xs, &steps, &witnesses, true, &mut v, meter);
                                if count == 0 {
                                    // Perturbed witnesses reject, except a
                                    // denominator change under a zero
                                    // numerator: `T1' = (0, T2')` stays 0.
                                    for field in 0..4 {
                                        let mut perturbed = witnesses.clone();
                                        match field {
                                            0 => perturbed[0].a.0 += 1,
                                            1 => perturbed[0].qa += 1,
                                            2 if witnesses[0].t1p.0 != 0 => {
                                                perturbed[0].t1p.1 += 1
                                            }
                                            2 => continue,
                                            _ => perturbed[0].qclose += 1,
                                        }
                                        evaluate(&xs, &steps, &perturbed, false, &mut v, meter);
                                    }
                                }
                            }
                        }
                    }
                    // Non-roots: every representation rejects.
                    let mut non_roots = Vec::new();
                    let mut candidate = roots[0] + 1;
                    while non_roots.len() < 8 {
                        candidate %= p;
                        if !roots.contains(&candidate) {
                            non_roots.push(candidate);
                        }
                        candidate += 1;
                    }
                    for zp_value in non_roots {
                        for zp in all_thue_pairs(p, zp_value, bound).into_iter().take(2) {
                            let steps = [StepInput {
                                z: z_pairs[0],
                                x,
                                zp,
                            }];
                            evaluate_steps(&xs, &steps, &mut v, meter);
                        }
                    }
                    // A perturbed x, and the degenerate pair (0, 0), reject
                    // unless S3 still holds.
                    let perturbed_x = (x + 1) % (1u64 << c_bits);
                    for root in &roots {
                        let Some(zp) = thue_pair(p, *root, bound) else {
                            continue;
                        };
                        let steps = [StepInput {
                            z: z_pairs[0],
                            x: perturbed_x,
                            zp,
                        }];
                        // The fed `x` word is the step's `x`.
                        evaluate_steps(&[perturbed_x], &steps, &mut v, meter);
                        let steps = [StepInput { z: (0, 0), x, zp }];
                        evaluate_steps(&xs, &steps, &mut v, meter);
                    }
                }
            } else {
                let planted = context.planted.clone();
                let target = context.target;
                // The chain of a point ordering: abscissae and per-step pairs.
                let chain = |points: &[(u64, u64)]| -> Option<(Vec<u64>, Vec<StepInput>)> {
                    let mut acc: Pt = None;
                    let mut intermediates = Vec::new();
                    for point in points {
                        acc = pt_add(e, acc, Some(*point));
                        intermediates.push(acc?);
                    }
                    if pair_value(p, target) != intermediates.last().unwrap().0 {
                        return None;
                    }
                    if std::env::var_os("THUE_DEBUG").is_some() {
                        eprintln!("debug chain points={points:?} intermediates={intermediates:?} target={target:?} p={p} a={} b={}", e.a, e.b);
                    }
                    let xs: Vec<u64> = points.iter().map(|point| point.0).collect();
                    let mut steps = Vec::new();
                    for index in 0..points.len() - 1 {
                        let z = if index == 0 {
                            (xs[0] as i64, 1)
                        } else {
                            thue_pair(p, intermediates[index].0, bound)?
                        };
                        let zp = if index + 2 == points.len() {
                            target
                        } else {
                            thue_pair(p, intermediates[index + 1].0, bound)?
                        };
                        steps.push(StepInput {
                            z,
                            x: xs[index + 1],
                            zp,
                        });
                    }
                    Some((xs, steps))
                };
                // Positives: the planted chain and permutations of it.
                let mut orders = vec![planted.clone()];
                for _ in 0..150 {
                    let mut order = planted.clone();
                    for index in (1..order.len()).rev() {
                        order.swap(index, rng.below(index as u64 + 1) as usize);
                    }
                    orders.push(order);
                }
                let mut honest = None;
                for order in &orders {
                    if let Some((xs, steps)) = chain(order) {
                        evaluate_steps(&xs, &steps, &mut v, meter);
                        honest = Some((xs, steps));
                    }
                }
                if let Some((xs, steps)) = honest {
                    // Each x perturbed: expected by the direct chain check.
                    for index in 0..xs.len() {
                        let perturbed_x = (xs[index] + 1) % (1u64 << c_bits);
                        let perturbed_xs: Vec<u64> = xs
                            .iter()
                            .enumerate()
                            .map(|(k, &x)| if k == index { perturbed_x } else { x })
                            .collect();
                        // `x_1` is the first step's `z` (the pair `(x_1, 1)`): it
                        // moves with the perturbation, as in `chain`.
                        let perturbed_steps: Vec<StepInput> = steps
                            .iter()
                            .enumerate()
                            .map(|(k, step)| StepInput {
                                z: if k == 0 {
                                    (perturbed_xs[0] as i64, 1)
                                } else {
                                    step.z
                                },
                                x: perturbed_xs[k + 1],
                                ..*step
                            })
                            .collect();
                        evaluate_steps(&perturbed_xs, &perturbed_steps, &mut v, meter);
                    }
                    // A shared intermediate pair perturbed or zeroed in both
                    // of its steps, and a perturbed witness, reject.
                    for middle in 1..steps.len() {
                        for zero in [false, true] {
                            let mut perturbed = steps.clone();
                            let value = if zero {
                                (0, 0)
                            } else {
                                (steps[middle].z.0 + 1, steps[middle].z.1)
                            };
                            perturbed[middle].z = value;
                            perturbed[middle - 1].zp = value;
                            evaluate_steps(&xs, &perturbed, &mut v, meter);
                        }
                    }
                    let witnesses = witnesses_of(&steps);
                    // The same exception: `B = (0, B2)` stays 0.
                    for field in 0..3 {
                        let mut perturbed = witnesses.clone();
                        match field {
                            0 => perturbed[0].a.0 += 1,
                            1 if witnesses[0].b.0 != 0 => perturbed[0].b.1 += 1,
                            1 => continue,
                            _ => perturbed[0].qclose += 1,
                        }
                        evaluate(&xs, &steps, &perturbed, false, &mut v, meter);
                    }
                }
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
                // The witness value must be clamped to the terminal width:
                // a z >= 2^width wraps in the feed, and the circuit then
                // checks (xy - z mod 2^width) = 0, a different triple.
                let z = ((x as u128 * y as u128 % q) as u64) % bound;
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
            }        }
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
        Relation::XOnlySmallX | Relation::XOnlyHash | Relation::XOnlySmallD => {
            // No independent oracle in this harness; the x-only width
            // measurement does not use the validation loop.
        }
        Relation::ChainedS4SmallX | Relation::ChainedS5SmallX => {
            // No independent oracle; the width measurement does not use it.
        }
        Relation::S3Universal => {
            for x1 in 0..bound {
                for x2 in 0..bound {
                    for x3 in 0..bound {
                        let expected =
                            relations::semaev_s3(curve, &big(x1), &big(x2), &big(x3)).is_zero();
                        let mut bits = relations::bits_of(&big(x1), low_bits);
                        bits.extend(relations::bits_of(&big(x2), low_bits));
                        bits.extend(relations::bits_of(&big(x3), low_bits));
                        check(network, &bits, expected, &mut v, meter);
                    }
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
            // Normalised curve, Thue constants and planted small-x points of
            // the Thue-relayed relations (the layout follows the build).
            let mut thue = matches!(
                relation,
                Relation::ThueS3Step | Relation::ThueChain3 | Relation::ThueChain4
            )
            .then(|| {
                let (t, trials, a_prime, b_prime) = normalise(&toy);
                let p = toy.p;
                let bound = isqrt(p) + 1;
                let beta = thue_pair(p, b_prime, bound).expect("Thue pair of b'");
                let t2 = mulmod(t, t, p);
                let normalized = ToyCurve {
                    p,
                    a: a_prime as u64 % p,
                    b: b_prime,
                    order: toy.order,
                    generator: (
                        mulmod(t2, toy.generator.0, p),
                        mulmod(mulmod(t2, t, p), toy.generator.1, p),
                    ),
                };
                let (slots, start, free_target) = match relation {
                    Relation::ThueS3Step => (2, relations::ThueStart::Free, true),
                    Relation::ThueChain3 => (3, relations::ThueStart::Small, false),
                    _ => (4, relations::ThueStart::Small, false),
                };
                let small_point = |rng: &mut SplitMix| loop {
                    let x = rng.below(1u64 << low_bits);
                    if let Some(point) = lift(&normalized, x) {
                        break if rng.next() & 1 == 1 {
                            point
                        } else {
                            (point.0, p - point.1)
                        };
                    }
                };
                let any_small_x = (0..1u64 << low_bits).any(|x| lift(&normalized, x).is_some());
                let (planted, target) = if any_small_x {
                    loop {
                        let mut planted = Vec::new();
                        let mut sum: Pt = None;
                        for _ in 0..slots {
                            let point = small_point(&mut rng);
                            sum = pt_add(&normalized, sum, Some(point));
                            planted.push(point);
                        }
                        if let Some(total) = sum {
                            break (
                                planted,
                                thue_pair(p, total.0, bound).expect("Thue pair of the target"),
                            );
                        }
                    }
                } else {
                    let z = loop {
                        let candidate = rng.below(p);
                        if lift(&normalized, candidate).is_some() {
                            break candidate;
                        }
                    };
                    (
                        Vec::new(),
                        thue_pair(p, z, bound).expect("Thue pair of a point"),
                    )
                };
                ThueContext {
                    spec: relations::ThueSpec {
                        width,
                        w: width.div_ceil(2) + 2,
                        p: big(p),
                        t: big(t),
                        a_prime,
                        a_bits: 5,
                        b_prime: big(b_prime),
                        beta,
                    },
                    layout: relations::ThueLayout {
                        w: 0,
                        c_bits: low_bits,
                        free: Vec::new(),
                        quotients: Vec::new(),
                    },
                    normalized,
                    target,
                    trials,
                    slots,
                    start,
                    free_target,
                    planted,
                }
            });
            for &multiplier in &options.multipliers {
                let started = Instant::now();
                let (network, layout) = match relation {
                    Relation::NeqWitness => {
                        let width = curve.modulus().bits() as usize;
                        let built = relations::neq_witness_with_layout(width, &mut meter)
                            .map_err(|e| format!("{}: {e}", relation.name()))?;
                        (built.0, Some(built.1))
                    }
                    Relation::ThueS3Step | Relation::ThueChain3 | Relation::ThueChain4 => {
                        let context = thue.as_mut().expect("Thue context");
                        let (network, layout) = relations::thue_chain(
                            &context.spec,
                            context.slots,
                            low_bits,
                            context.start,
                            context.target,
                            context.free_target,
                            &mut meter,
                        )
                        .map_err(|e| format!("{}: {e}", relation.name()))?;
                        context.layout = layout;
                        (network, None)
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
                        &mut meter, thue.as_ref(),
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
                let thue_json = thue.as_ref().map(|context| {
                    json!({
                        "t": context.spec.t,
                        "trials": context.trials,
                        "a_prime": context.spec.a_prime,
                        "b_prime": context.spec.b_prime,
                        "beta": [context.spec.beta.0, context.spec.beta.1],
                        "target": [context.target.0, context.target.1],
                        "w": context.spec.w,
                        "c_bits": context.layout.c_bits,
                        "slots": context.slots,
                        "free_target": context.free_target,
                        "quotient_bits": context.layout.quotients,
                        "free_words": context.layout.free.len(),
                        "terminal_bits": context.layout.free.iter()
                            .filter(|(label, _)| label.starts_with('x') || label == "u" || label == "v" || label == "u'" || label == "v'")
                            .map(|(_, bits)| bits).sum::<usize>(),
                        "witness_bits": context.layout.free.iter()
                            .filter(|(label, _)| !(label.starts_with('x') || label == "u" || label == "v" || label == "u'" || label == "v'"))
                            .map(|(_, bits)| bits).sum::<usize>(),
                    })
                });
                let signed_json = (relation == Relation::ThueSigned).then(|| {
                    let w = width.div_ceil(2) + 2;
                    json!({"w": w, "q_bits": w + 2, "modulus": 3 * w,
                           "terminals": 6 * w + w + 2})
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
                    "interface": network.interface(),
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
                    "thue": thue_json.unwrap_or(Value::Null),
                    "signed": signed_json.unwrap_or(Value::Null),
                    "params": params,
                    "parts": parts.unwrap_or(Value::Null),
                    "spurious": spurious_json.unwrap_or(Value::Null),                    "validation": validation.unwrap_or(Value::Null),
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
