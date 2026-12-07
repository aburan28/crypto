//! Separate, direct finite-field replay of the two saved certificate trees.
//! The certificate library checks IDs and its own seeded points; this file
//! independently evaluates the expression trees at an unrelated point stream.

use crypto_lib::cryptanalysis::identity_certificate::{
    check_with_extra, Expr, IdentityCertificate, Verdict,
};
use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::path::Path;

const P: u64 = (1u64 << 61) - 1;

fn add(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 + b as u128) % p as u128) as u64
}
fn mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}
fn neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}
fn fconst(x: i64, p: u64) -> u64 {
    (x as i128).rem_euclid(p as i128) as u64
}

fn eval(expr: &Expr, values: &BTreeMap<String, u64>, p: u64) -> u64 {
    match expr {
        Expr::Var(name) => values[name],
        Expr::Const(value) => fconst(*value, p),
        Expr::Neg(term) => neg(eval(term, values, p), p),
        Expr::Add(terms) => terms
            .iter()
            .fold(0, |out, term| add(out, eval(term, values, p), p)),
        Expr::Mul(terms) => terms
            .iter()
            .fold(1, |out, term| mul(out, eval(term, values, p), p)),
    }
}

fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

fn independent_points(cert: &IdentityCertificate) -> Result<(), String> {
    let mut stream = 0xB19B_2026_1204_6731u64;
    for index in 0..128 {
        let values: BTreeMap<String, u64> = cert
            .statement
            .variables
            .iter()
            .map(|name| (name.clone(), splitmix64(&mut stream) % P))
            .collect();
        let lhs = eval(&cert.statement.lhs, &values, P);
        let rhs = eval(&cert.statement.rhs, &values, P);
        if lhs != rhs {
            return Err(format!(
                "{}: direct replay failed at point {index}: {lhs} != {rhs}",
                cert.id
            ));
        }
    }
    Ok(())
}

fn root_guard(p: u64, ys: [u64; 4]) -> (u64, u64) {
    let h3 = neg(ys.iter().fold(0, |z, &y| add(z, y, p)), p);
    let mut h2 = 0;
    let mut triples = 0;
    let mut pair_sum_product = 1;
    for i in 0..4 {
        for j in i + 1..4 {
            h2 = add(h2, mul(ys[i], ys[j], p), p);
            pair_sum_product = mul(pair_sum_product, add(ys[i], ys[j], p), p);
            for k in j + 1..4 {
                triples = add(triples, mul(mul(ys[i], ys[j], p), ys[k], p), p);
            }
        }
    }
    let h1 = neg(triples, p);
    let h0 = ys.iter().fold(1, |z, &y| mul(z, y, p));
    let g = add(
        add(mul(h1, h1, p), neg(mul(mul(h1, h2, p), h3, p), p), p),
        mul(h0, mul(h3, h3, p), p),
        p,
    );
    (g, neg(pair_sum_product, p))
}

fn fixed_controls() -> Result<(), String> {
    for (p, roots, expected) in [
        (8191, [284, 4981, 6577, 7148], 2121),
        (8191, [284, 1043, 1614, 7148], 0),
        (31, [0, 6, 7, 12], 20),
        (31, [0, 6, 7, 25], 0),
    ] {
        let (from_coefficients, from_pairs) = root_guard(p, roots);
        if from_coefficients != expected || from_pairs != expected {
            return Err(format!(
                "fixed root guard mismatch for p={p}: {from_coefficients}/{from_pairs}"
            ));
        }
    }
    let (p, a, b, r, s, v, c_expected) = (8191, 1557, 1926, 5653, 7768, 7501, 6294);
    let c = add(
        add(mul(s, add(r, v, p), p), neg(mul(a, mul(r, r, p), p), p), p),
        neg(mul(b, r, p), p),
        p,
    );
    let direct = add(add(mul(a, mul(v, v, p), p), neg(mul(b, v, p), p), p), c, p);
    let factored = mul(
        add(r, v, p),
        add(add(s, neg(b, p), p), mul(a, add(v, neg(r, p), p), p), p),
        p,
    );
    if c != c_expected || direct != 2301 || factored != 2301 {
        return Err(format!(
            "fixed section guard mismatch c={c} direct={direct} factored={factored}"
        ));
    }
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let dir = env::args()
        .nth(1)
        .ok_or("usage: independent_check OUTPUT_DIR")?;
    if env::args().count() != 2 {
        return Err("unexpected argument".into());
    }
    fixed_controls()?;
    let dir = Path::new(&dir);
    for (name, expected_vars, degree) in [
        ("section-factor", vec!["a", "b", "r", "s", "v"], 3),
        ("opposite-root", vec!["y0", "y1", "y2", "y3"], 6),
    ] {
        let path = dir.join(format!("{name}.identity.certificate.json"));
        let cert: IdentityCertificate = serde_json::from_slice(&fs::read(path)?)?;
        if cert.proof.is_some()
            || cert.statement.degree_bound != degree
            || cert.statement.variables != expected_vars
            || !cert
                .statement
                .source
                .contains("m61_dickson_y_matrix_20261204/PROTOCOL.md")
        {
            return Err(format!("{name}: unexpected statement domain or proof status").into());
        }
        match check_with_extra(&cert, Some((0x1D3A_2026_1204_6731, 80)))? {
            Verdict::Accept { .. } => (),
            other => return Err(format!("{name}: certificate rejected: {other:?}").into()),
        }
        independent_points(&cert)?;
        println!(
            "INDEPENDENT_ACCEPT {name} {} direct_points=128 extra_points=80",
            cert.id
        );
        if name == "opposite-root" {
            let mut tampered = cert.clone();
            let first = tampered.value_digest.as_bytes()[0];
            tampered
                .value_digest
                .replace_range(0..1, if first == b'0' { "1" } else { "0" });
            match check_with_extra(&tampered, Some((0x1D3A_2026_1204_6731, 80)))? {
                Verdict::DigestMismatch { .. } => {
                    println!("INDEPENDENT_DIGEST_MUTATION_REJECT {}", cert.id)
                }
                other => return Err(format!("digest mutation was accepted: {other:?}").into()),
            }
        }
    }
    println!("INDEPENDENT_FIXED_CONTROLS_OK cases=5");
    Ok(())
}
