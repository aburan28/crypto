//! Separate post-run design checks. This code never enumerates relations,
//! invokes the frozen census, or modifies its scientific source.

use serde_json::json;
use sha2::{Digest, Sha256};
use std::fs;
use std::path::Path;

const SOURCE_MAIN: &[u8] = include_bytes!("main.rs");
const SOURCE_TOML: &[u8] = include_bytes!("../Cargo.toml");
const SOURCE_LOCK: &[u8] = include_bytes!("../Cargo.lock");
const M61_P: u64 = (1u64 << 61) - 1;
const M61_N: u64 = 2_305_843_009_662_956_113;
const M61_R: u64 = 329_406_144_237_565_159;

fn source_hash() -> Result<String, String> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let sources = [
        ("src/main.rs", SOURCE_MAIN),
        ("Cargo.toml", SOURCE_TOML),
        ("Cargo.lock", SOURCE_LOCK),
    ];
    let mut hash = Sha256::new();
    for (i, (name, embedded)) in sources.iter().enumerate() {
        let current = fs::read(root.join(name)).map_err(|e| format!("{name}: {e}"))?;
        if current != *embedded {
            return Err(format!("source changed after build: {name}"));
        }
        if i != 0 {
            hash.update([0]);
        }
        hash.update(embedded);
    }
    Ok(format!("{:x}", hash.finalize()))
}

fn add(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 + b as u128) % p as u128) as u64
}

fn sub(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 + p as u128 - b as u128) % p as u128) as u64
}

fn mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

fn pow(mut base: u64, mut exponent: u64, p: u64) -> u64 {
    let mut out = 1;
    while exponent != 0 {
        if exponent & 1 != 0 {
            out = mul(out, base, p);
        }
        base = mul(base, base, p);
        exponent >>= 1;
    }
    out
}

fn curve_rhs(x: u64, p: u64) -> u64 {
    add(sub(mul(mul(x, x, p), x, p), mul(3, x, p), p), 40 % p, p)
}

fn lift_count(x: u64, p: u64) -> u64 {
    let rhs = curve_rhs(x, p);
    if rhs == 0 {
        1
    } else if pow(rhs, (p - 1) / 2, p) == 1 {
        2
    } else {
        0
    }
}

fn dickson(x: u64, degree: u64, p: u64) -> u64 {
    if degree == 0 {
        return 2 % p;
    }
    let (mut previous, mut current) = (2 % p, x % p);
    for _ in 2..=degree {
        let next = sub(mul(x, current, p), previous, p);
        previous = current;
        current = next;
    }
    current
}

fn signed_tuple_counts(signs: &[u64]) -> [u128; 9] {
    // Coefficients of the elementary generating polynomial
    // product over lifted columns of (1 + s_i z), truncated at degree eight.
    let mut coefficients = [0u128; 9];
    coefficients[0] = 1;
    for (i, sign_choices) in signs.iter().enumerate() {
        for degree in (1..=8.min(i + 1)).rev() {
            coefficients[degree] += coefficients[degree - 1] * *sign_choices as u128;
        }
    }
    coefficients
}

#[derive(Debug, PartialEq, Eq)]
struct Size {
    p: u64,
    b: u64,
    curve_order: u64,
    dickson_roots: u64,
    columns: u64,
    zero_y_columns: u64,
    signed_four_tuples: u128,
    signed_eight_tuples: u128,
}

fn sizing(p: u64, b: u64) -> Size {
    let mut n = 1;
    let mut roots = 0;
    let mut signs = Vec::new();
    let mut zero_y = 0;
    for x in 0..p {
        let lifts = lift_count(x, p);
        n += lifts;
        if dickson(x, b, p) == 0 {
            roots += 1;
            if lifts != 0 {
                signs.push(lifts);
                if lifts == 1 {
                    zero_y += 1;
                }
            }
        }
    }
    let counts = signed_tuple_counts(&signs);
    Size {
        p,
        b,
        curve_order: n,
        dickson_roots: roots,
        columns: signs.len() as u64,
        zero_y_columns: zero_y,
        signed_four_tuples: counts[4],
        signed_eight_tuples: counts[8],
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Point {
    x: u64,
    y: u64,
}

fn on_curve(point: Point, p: u64) -> bool {
    mul(point.y, point.y, p) == curve_rhs(point.x, p)
}

fn add_distinct(p1: Point, p2: Point, p: u64) -> Result<Point, String> {
    if p1.x == p2.x || !on_curve(p1, p) || !on_curve(p2, p) {
        return Err("distinct on-curve affine points required".into());
    }
    let dx = sub(p2.x, p1.x, p);
    let dy = sub(p2.y, p1.y, p);
    let slope = mul(dy, pow(dx, p - 2, p), p);
    let x3 = sub(sub(mul(slope, slope, p), p1.x, p), p2.x, p);
    let y3 = sub(mul(slope, sub(p1.x, x3, p), p), p1.y, p);
    let sum = Point { x: x3, y: y3 };
    if !on_curve(sum, p) {
        return Err("computed sum is off curve".into());
    }
    Ok(sum)
}

fn gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

fn wagner_values() -> Result<(Point, u64, u64, u64, u64), String> {
    let p = 8191;
    let p1 = Point { x: 0, y: 2791 };
    let p2 = Point { x: 1, y: 1857 };
    let sum = add_distinct(p1, p2, p)?;
    let mod64_sum = sum.x % 64;
    let mod64_additive = (p1.x + p2.x) % 64;
    let b_squared = 4096u64 * 4096;
    if M61_N != 7 * M61_R || M61_P != 2_305_843_009_213_693_951 {
        return Err("M61 constants inconsistent".into());
    }
    Ok((
        sum,
        mod64_sum,
        mod64_additive,
        M61_R % b_squared,
        gcd(M61_N, b_squared),
    ))
}

fn run(command: &str) -> Result<(), String> {
    let source = source_hash()?;
    let value = match command {
        "sizing" => {
            let rows = [(131_071, 32), (131_071, 64), (8191, 32)]
                .into_iter()
                .map(|(p, b)| sizing(p, b))
                .collect::<Vec<_>>();
            json!({"schema":"m61-dickson-m8-design-sizing/v1",
                "source_sha256":source,"method":"scan every x; Dickson recurrence, Legendre lift, elementary signed-tuple polynomial; no relation enumeration",
                "cases":rows.iter().map(|row|json!({"p":row.p,"b":row.b,
                    "curve_order":row.curve_order,"dickson_roots":row.dickson_roots,
                    "columns":row.columns,"zero_y_columns":row.zero_y_columns,
                    "signed_four_tuples":row.signed_four_tuples.to_string(),
                    "signed_eight_tuples":row.signed_eight_tuples.to_string()})).collect::<Vec<_>>()})
        }
        "wagner" => {
            let (sum, actual, additive, remainder, gcd_value) = wagner_values()?;
            json!({"schema":"m61-dickson-m8-design-wagner/v1",
                "source_sha256":source,"toy_p":8191,"toy_curve":"y^2=x^3-3x+40",
                "p_point":{"x":0,"y":2791},"q_point":{"x":1,"y":1857},
                "sum":{"x":sum.x,"y":sum.y},"bucket_modulus":64,
                "sum_x_mod_64":actual,"additive_x_bucket":additive,
                "coordinate_bucket_homomorphic":actual==additive,
                "m61_curve_order":M61_N,"m61_subgroup_order":M61_R,
                "m61_b_squared":4096u64*4096,"subgroup_order_mod_b_squared":remainder,
                "gcd_curve_order_b_squared":gcd_value,
                "scalar_wrap_residue":((M61_R-1)% (4096u64*4096)+1)%(4096u64*4096)})
        }
        _ => return Err("usage: m61-dickson-m8-design-probe sizing | wagner".into()),
    };
    println!("{value}");
    Ok(())
}

fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let result = match args.as_slice() {
        [command] => run(command),
        _ => Err("usage: m61-dickson-m8-design-probe sizing | wagner".into()),
    };
    if let Err(e) = result {
        eprintln!("M8_DESIGN_PROBE_ERROR {e}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn independent_sizing_reproduces_frozen_input_decision() {
        let sparse = sizing(131_071, 32);
        assert_eq!(
            (
                sparse.columns,
                sparse.signed_eight_tuples,
                sparse.signed_four_tuples
            ),
            (11, 42_240, 5_280)
        );
        let dense_large = sizing(131_071, 64);
        assert_eq!(
            (dense_large.columns, dense_large.signed_four_tuples),
            (38, 1_181_040)
        );
        let dense_toy = sizing(8191, 32);
        assert_eq!(
            (
                dense_toy.columns,
                dense_toy.signed_eight_tuples,
                dense_toy.signed_four_tuples,
                dense_toy.curve_order
            ),
            (18, 11_202_048, 48_960, 8_024)
        );
        assert_eq!(
            sparse.zero_y_columns + dense_large.zero_y_columns + dense_toy.zero_y_columns,
            0
        );
    }

    #[test]
    fn wagner_coordinate_bucket_and_scalar_wrap_fail() {
        let (sum, actual, additive, remainder, gcd_value) = wagner_values().unwrap();
        assert_eq!(sum, Point { x: 4109, y: 1627 });
        assert_eq!(
            (actual, additive, remainder, gcd_value),
            (13, 1, 1_864_935, 1)
        );
        assert_ne!(actual, additive);
        assert_ne!(remainder, 0);
    }

    #[test]
    fn signed_polynomial_handles_single_sign_column() {
        let counts = signed_tuple_counts(&[2, 2, 1, 2]);
        assert_eq!(counts[4], 8);
        assert_eq!(counts[8], 0);
    }
}
