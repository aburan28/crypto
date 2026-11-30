//! Native boundary/control vectors for the guarded FLINT primitive; no timing claim.
extern crate self as crypto_lib;
pub mod store {
    use sha2::{Digest, Sha256};
    use std::{fs, path::Path};
    pub fn hash_file(path: &Path) -> Result<(String, u64), String> {
        let bytes = fs::read(path).map_err(|e| e.to_string())?;
        Ok((hex::encode(Sha256::digest(&bytes)), bytes.len() as u64))
    }
}
#[allow(dead_code)]
#[path = "../../../src/cryptanalysis/ecbench/isolation.rs"]
pub mod runtime_isolation;
#[allow(dead_code)]
#[path = "../../../src/cryptanalysis/ecbench/signals.rs"]
pub mod runtime_signals;
pub mod cryptanalysis {
    pub mod ecbench {
        pub use crate::runtime_isolation as isolation;
        pub use crate::runtime_signals as signals;
    }
}
#[allow(dead_code)]
#[path = "../../../src/bin/ecbench/isogeny_eval/flint.rs"]
mod flint;

use flint::{Api, Context, Poly};
use num_bigint::BigUint;
use num_traits::Zero;
use serde_json::json;
use std::{fs, io::Write, path::Path};

fn number(n: &BigUint) -> serde_json::Value {
    serde_json::from_str(&n.to_string()).unwrap()
}
fn coefficients(p: &Poly) -> Vec<serde_json::Value> {
    (0..p.len())
        .map(|i| number(&p.coefficient(i).unwrap()))
        .collect()
}
fn write(path: impl AsRef<Path>, value: &serde_json::Value) {
    let mut out = fs::OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(path)
        .unwrap();
    serde_json::to_writer(&mut out, value).unwrap();
    out.write_all(b"\n").unwrap();
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert_eq!(args.len(), 4, "library, SHA256, fresh output directory");
    let _lock =
        runtime_isolation::BenchLock::acquire(runtime_isolation::DEFAULT_LOCK, false).unwrap();
    let out = Path::new(&args[3]);
    fs::create_dir(out).expect("fresh output directory");
    let api = Api::load(Path::new(&args[1]), &args[2]).unwrap();
    let mut rows = Vec::new();
    let mut newton = 0u128;
    let mut generic = 0u128;
    let mut cancellations = 0u128;
    let mut trivial = 0u64;
    let mut rejects = 0u64;
    let fields: Vec<BigUint> = [
        "5",
        "7",
        "11",
        "71",
        "2305843009213693951",
        "48800384694425925204753139",
        "170141183460469231731687303715884105727",
        "4794168233664648458988367110514316682522236917173341621535751",
    ]
    .into_iter()
    .map(|s| s.parse().unwrap())
    .collect();
    let mut original_cases = 0usize;
    for (field_index, pr) in fields.iter().enumerate() {
        let ctx = Context::new(api.clone(), pr).unwrap();
        let coefficient = |value: usize| {
            let value = BigUint::from(value) % pr;
            if pr.bits() > 64 && !value.is_zero() {
                pr - value
            } else {
                value
            }
        };
        for degree in 1..=12usize {
            for repeated in [false, true] {
                let h = if repeated {
                    Poly::roots(ctx.clone(), &vec![BigUint::from(1u8); degree]).unwrap()
                } else {
                    let mut h = Poly::zero(ctx.clone());
                    for i in 0..degree {
                        h.set_coefficient(i, &coefficient(3 * i * i + 7 * i + 5));
                    }
                    h.set_coefficient(degree, &BigUint::from(1u8));
                    h
                };
                let hi = h.reverse(degree + 1).inverse_series(degree);
                for length in 0..=3 * degree + 12 {
                    let mut a = Poly::zero(ctx.clone());
                    for i in 0..length {
                        a.set_coefficient(i, &coefficient((i + 1) * 17 + length * 11 + degree * 7));
                    }
                    if length > 0 {
                        a.set_coefficient(length - 1, &BigUint::from(1u8));
                    }
                    let old = a.remainder(&h);
                    let (new, work) = a.remainder_preinv(&h, &hi).unwrap();
                    assert_eq!(
                        coefficients(&old),
                        coefficients(&new),
                        "p={pr},n={degree},len={length},repeated={repeated}"
                    );
                    newton += work.newton_calls;
                    generic += work.generic_calls;
                    cancellations += work.leading_cancellations;
                    if length < h.len() {
                        trivial += 1;
                    }
                    rows.push(json!([
                        number(pr),
                        coefficients(&h),
                        coefficients(&a),
                        coefficients(&new),
                        work.newton_calls,
                        work.generic_calls,
                        work.leading_cancellations
                    ]));
                    if field_index < 4 {
                        original_cases += 1;
                    }
                }
            }
        }
        let mut nonmonic = Poly::zero(ctx.clone());
        nonmonic.set_coefficient(2, &BigUint::from(2u8));
        let one = Poly::constant(ctx.clone(), &BigUint::from(1u8));
        for bad in [Poly::zero(ctx.clone()), one.clone(), nonmonic] {
            assert!(one.remainder_preinv(&bad, &one).is_err());
            rejects += 1;
        }
    }
    assert!(newton > 0 && generic > 0 && cancellations > 0 && trivial > 0);
    let count = rows.len();
    write(out.join("vectors.gpvec"), &json!(rows));
    assert_eq!(original_cases, 3120);
    assert_eq!(count, 6240);
    let summary = json!({"schema":"conductor.preinverse-control/v1",
        "polynomial_cases":count,"original_small_field_cases":original_cases,
        "additional_large_field_cases":count-original_cases,
        "fields":fields.iter().map(number).collect::<Vec<_>>(),
        "field_bits":fields.iter().map(BigUint::bits).collect::<Vec<_>>(),
        "newton_calls":newton,"explicit_generic_calls":generic,
        "monic_leading_cancellations":cancellations,
        "trivial_inputs":trivial,"bad_modulus_rejections":rejects,
        "scope":"native generic/preinverse comparison only; independent PARI and complete map qualification still required"});
    write(out.join("summary.json"), &summary);
    println!("{summary}");
}
