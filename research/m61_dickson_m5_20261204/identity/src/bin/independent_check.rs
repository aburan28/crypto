//! Separate finite-field replay for the m5 polynomial identity records.
//! It evaluates certificate trees on a fresh stream and compares them with
//! direct coefficient-array arithmetic, including off-curve remainders.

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
fn sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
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
fn f(x: u64, p: u64) -> u64 {
    add(sub(mul(mul(x, x, p), x, p), mul(3, x, p), p), 40 % p, p)
}
fn eval(expr: &Expr, values: &BTreeMap<String, u64>, p: u64) -> u64 {
    match expr {
        Expr::Var(name) => values[name],
        Expr::Const(value) => (*value as i128).rem_euclid(p as i128) as u64,
        Expr::Neg(term) => neg(eval(term, values, p), p),
        Expr::Add(terms) => terms
            .iter()
            .fold(0, |out, e| add(out, eval(e, values, p), p)),
        Expr::Mul(terms) => terms
            .iter()
            .fold(1, |out, e| mul(out, eval(e, values, p), p)),
    }
}
fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}
fn poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut out = vec![0; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        for (j, &bj) in b.iter().enumerate() {
            out[i + j] = add(out[i + j], mul(ai, bj, p), p);
        }
    }
    out
}
fn poly_at(a: &[u64], x: u64, p: u64) -> u64 {
    a.iter().rev().fold(0, |z, &c| add(mul(z, x, p), c, p))
}
fn generic_numeric(values: &BTreeMap<String, u64>, p: u64) -> (u64, u64, [u64; 6]) {
    let get = |s: &str| values[s];
    let (x, r, s, b, c, u, v) = (
        get("x"),
        get("r"),
        get("s"),
        get("b"),
        get("c"),
        get("u"),
        get("v"),
    );
    let r2 = mul(r, r, p);
    let d = sub(
        sub(mul(s, add(mul(u, r, p), v, p), p), mul(r2, r, p), p),
        add(mul(b, r2, p), mul(c, r, p), p),
        p,
    );
    let a = [d, c, b, 1];
    let line = [v, u];
    let curve = [40, p - 3, 0, 1];
    let aa = poly_mul(&a, &a, p);
    let fb = poly_mul(&curve, &poly_mul(&line, &line, p), p);
    let mut w = [0; 7];
    for i in 0..7 {
        w[i] = sub(aa[i], *fb.get(i).unwrap_or(&0), p)
    }
    let mut q = [0; 6];
    q[5] = 1;
    for i in (1..=5).rev() {
        q[i - 1] = add(w[i], mul(r, q[i], p), p)
    }
    let error = mul(
        sub(mul(s, s, p), f(r, p), p),
        mul(add(mul(u, r, p), v, p), add(mul(u, r, p), v, p), p),
        p,
    );
    assert_eq!(w[0], add(neg(mul(r, q[0], p), p), error, p));
    let lhs = poly_at(&w, x, p);
    let rhs = add(mul(sub(x, r, p), poly_at(&q, x, p), p), error, p);
    (lhs, rhs, q)
}
fn specialization_numeric(values: &BTreeMap<String, u64>, p: u64) -> (u64, u64) {
    let get = |s: &str| values[s];
    let (x, r, s, w) = (get("x"), get("r"), get("s"), get("w"));
    let gamma = sub(s, mul(r, r, p), p);
    let xpw = add(x, w, p);
    let xpw2 = mul(xpw, xpw, p);
    let inner = sub(
        mul(add(mul(x, x, p), gamma, p), add(mul(x, x, p), gamma, p), p),
        f(x, p),
        p,
    );
    let lhs = mul(xpw2, inner, p);
    let c2 = sub(r, 1, p);
    let c1 = add(mul(2, gamma, p), mul(r, c2, p), p);
    let c0 = add(3, mul(r, c1, p), p);
    let cubic = poly_at(&[c0, c1, c2, 1], x, p);
    let error = sub(mul(s, s, p), f(r, p), p);
    let rhs = add(
        mul(mul(sub(x, r, p), xpw2, p), cubic, p),
        mul(xpw2, error, p),
        p,
    );
    (lhs, rhs)
}
fn direct_points(cert: &IdentityCertificate, name: &str) -> Result<(), String> {
    let mut stream = 0xB19B_2026_1204_6742;
    for index in 0..128 {
        let values: BTreeMap<String, u64> = cert
            .statement
            .variables
            .iter()
            .map(|key| (key.clone(), splitmix64(&mut stream) % P))
            .collect();
        let from_tree = (
            eval(&cert.statement.lhs, &values, P),
            eval(&cert.statement.rhs, &values, P),
        );
        let direct = if name == "quintic-division" {
            let (lhs, rhs, _) = generic_numeric(&values, P);
            (lhs, rhs)
        } else {
            specialization_numeric(&values, P)
        };
        if from_tree != direct || direct.0 != direct.1 {
            return Err(format!(
                "{name}: independent mismatch at {index}: tree={from_tree:?}, direct={direct:?}"
            ));
        }
    }
    Ok(())
}
fn fixed_controls() -> Result<(), String> {
    let p = 8191;
    let mut vals = BTreeMap::new();
    for (key, value) in [
        ("x", 1294),
        ("r", 7706),
        ("s", 1806),
        ("b", 6050),
        ("c", 2776),
        ("u", 7992),
        ("v", 5988),
    ] {
        vals.insert(key.to_owned(), value);
    }
    let (lhs, rhs, q) = generic_numeric(&vals, p);
    if lhs != rhs || q != [6379, 7324, 5307, 2839, 4778, 1] {
        return Err("fixed on-curve quintic factorization differs".into());
    }
    vals.insert("s".to_owned(), 1807);
    let (lhs, rhs, _) = generic_numeric(&vals, p);
    if lhs != rhs || sub(mul(1807, 1807, p), f(7706, p), p) == 0 {
        return Err("off-curve remainder control failed".into());
    }
    let r = 7706;
    let s = 1806;
    let w = 123;
    let gamma = sub(s, mul(r, r, p), p);
    let mut special = BTreeMap::new();
    for (key, value) in [("x", 1294), ("r", r), ("s", s), ("w", w)] {
        special.insert(key.to_owned(), value);
    }
    let (lhs, rhs) = specialization_numeric(&special, p);
    if lhs != rhs {
        return Err("specialized on-curve factorization failed".into());
    }
    let mut generic = BTreeMap::new();
    for (key, value) in [
        ("x", 1294),
        ("r", r),
        ("s", s),
        ("b", w),
        ("c", gamma),
        ("u", 1),
        ("v", w),
    ] {
        generic.insert(key.to_owned(), value);
    }
    let (_, _, q) = generic_numeric(&generic, p);
    if poly_at(&q, neg(w, p), p) != 0 {
        return Err("specialized quintic missed repeated root".into());
    }
    let derivative = [
        q[1],
        mul(2, q[2], p),
        mul(3, q[3], p),
        mul(4, q[4], p),
        mul(5, q[5], p),
    ];
    if poly_at(&derivative, neg(w, p), p) != 0 {
        return Err("specialized quintic root was not doubled".into());
    }
    Ok(())
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = env::args().collect();
    if args.len() != 2 {
        return Err("usage: independent_check OUTPUT_DIR".into());
    }
    let dir = Path::new(&args[1]);
    fixed_controls()?;
    for (name, vars, degree) in [
        (
            "quintic-division",
            vec!["b", "c", "r", "s", "u", "v", "x"],
            7,
        ),
        ("repeated-specialization", vec!["r", "s", "w", "x"], 6),
    ] {
        let cert: IdentityCertificate = serde_json::from_slice(&fs::read(
            dir.join(format!("{name}.identity.certificate.json")),
        )?)?;
        if cert.proof.is_some()
            || cert.statement.degree_bound != degree
            || cert.statement.variables != vars
            || !cert
                .statement
                .source
                .contains("m61_dickson_m5_20261204/PROTOCOL.md")
        {
            return Err(format!("{name}: unexpected statement metadata").into());
        }
        match check_with_extra(&cert, Some((0x1D3A_2026_1204_6742, 80)))? {
            Verdict::Accept { .. } => (),
            other => return Err(format!("{name}: library replay rejected {other:?}").into()),
        }
        direct_points(&cert, name)?;
        println!(
            "INDEPENDENT_ACCEPT {name} {} direct_points=128 extra_points=80",
            cert.id
        );
        if name == "repeated-specialization" {
            let mut bad = cert.clone();
            let first = bad.value_digest.as_bytes()[0];
            bad.value_digest
                .replace_range(0..1, if first == b'0' { "1" } else { "0" });
            match check_with_extra(&bad, Some((0x1D3A_2026_1204_6742, 80)))? {
                Verdict::DigestMismatch { .. } => {
                    println!("INDEPENDENT_DIGEST_MUTATION_REJECT {}", cert.id)
                }
                other => return Err(format!("changed digest was accepted: {other:?}").into()),
            }
        }
    }
    println!("INDEPENDENT_FIXED_CONTROLS_OK on_curve=1 off_curve=1 double_root=1");
    Ok(())
}
