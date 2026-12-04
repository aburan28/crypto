//! Bounded finite-field identity certificates for the Dickson y-chart guards.
//! A null proof pointer does not turn evaluation into a universal proof.

use crypto_lib::cryptanalysis::identity_certificate::{
    check_with_extra, issue, Expr, IdentityCertificate, IdentityStatement, IssueError, Verdict,
};
use std::env;
use std::fs;
use std::path::{Path, PathBuf};

fn var(name: &str) -> Expr {
    Expr::Var(name.to_owned())
}
fn c(value: i64) -> Expr {
    Expr::Const(value)
}
fn add(terms: Vec<Expr>) -> Expr {
    Expr::Add(terms)
}
fn mul(terms: Vec<Expr>) -> Expr {
    Expr::Mul(terms)
}
fn neg(term: Expr) -> Expr {
    Expr::Neg(Box::new(term))
}
fn sub(left: Expr, right: Expr) -> Expr {
    add(vec![left, neg(right)])
}
fn square(x: Expr) -> Expr {
    mul(vec![x.clone(), x])
}

fn section_guard_factor() -> IdentityStatement {
    let (a, b, r, s, v) = (var("a"), var("b"), var("r"), var("s"), var("v"));
    let c_section = add(vec![
        mul(vec![s.clone(), add(vec![r.clone(), v.clone()])]),
        neg(mul(vec![a.clone(), square(r.clone())])),
        neg(mul(vec![b.clone(), r.clone()])),
    ]);
    let lhs = add(vec![
        mul(vec![a.clone(), square(v.clone())]),
        neg(mul(vec![b.clone(), v.clone()])),
        c_section,
    ]);
    let rhs = mul(vec![
        add(vec![r.clone(), v.clone()]),
        add(vec![s, neg(b), mul(vec![a, sub(v, r)])]),
    ]);
    IdentityStatement {
        name: "E40 y-chart section guard factorization".to_owned(),
        source: "research/m61_dickson_y_matrix_20261204/PROTOCOL.md, section 2".to_owned(),
        variables: vec!["a", "b", "r", "s", "v"]
            .into_iter()
            .map(str::to_owned)
            .collect(),
        degree_bound: 3,
        lhs,
        rhs,
    }
}

fn quartic_opposite_guard() -> IdentityStatement {
    let ys: Vec<Expr> = (0..4).map(|i| var(&format!("y{i}"))).collect();
    // For H(Y)=prod_i (Y-y_i)=Y^4+h3 Y^3+h2 Y^2+h1 Y+h0.
    let h3 = neg(add(ys.clone()));
    let mut pairs = Vec::new();
    let mut triples = Vec::new();
    let mut pair_sums = Vec::new();
    for i in 0..4 {
        for j in i + 1..4 {
            pairs.push(mul(vec![ys[i].clone(), ys[j].clone()]));
            pair_sums.push(add(vec![ys[i].clone(), ys[j].clone()]));
            for k in j + 1..4 {
                triples.push(mul(vec![ys[i].clone(), ys[j].clone(), ys[k].clone()]));
            }
        }
    }
    let h2 = add(pairs);
    let h1 = neg(add(triples));
    let h0 = mul(ys);
    let lhs = add(vec![
        square(h1.clone()),
        neg(mul(vec![h1, h2, h3.clone()])),
        mul(vec![h0, square(h3)]),
    ]);
    let rhs = neg(mul(pair_sums));
    IdentityStatement {
        name: "Monic quartic opposite-root coefficient guard".to_owned(),
        source: "research/m61_dickson_y_matrix_20261204/PROTOCOL.md, section 2".to_owned(),
        variables: (0..4).map(|i| format!("y{i}")).collect(),
        degree_bound: 6,
        lhs,
        rhs,
    }
}

fn statements() -> [(&'static str, IdentityStatement); 2] {
    [
        ("section-factor", section_guard_factor()),
        ("opposite-root", quartic_opposite_guard()),
    ]
}

fn certificate_path(dir: &Path, short_name: &str) -> PathBuf {
    dir.join(format!("{short_name}.identity.certificate.json"))
}

fn replay(cert: &IdentityCertificate, name: &str) -> Result<(), String> {
    match check_with_extra(cert, Some((0x2026_1204_D1C5_6731, 64)))
        .map_err(|error| error.to_string())?
    {
        Verdict::Accept {
            points,
            extra_points,
            false_accept_log2,
        } => {
            println!(
                "IDENTITY_ACCEPT {name} {} issued={points} extra={extra_points} false_accept_log2={false_accept_log2:.1} proof=null",
                cert.id,
            );
            Ok(())
        }
        other => Err(format!("identity {name} rejected: {other:?}")),
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args().skip(1);
    let mode = args
        .next()
        .ok_or("usage: identity issue|verify OUTPUT_DIR")?;
    let output = args.next().ok_or("missing OUTPUT_DIR")?;
    if args.next().is_some() {
        return Err("unexpected argument".into());
    }
    let dir = Path::new(&output);
    match mode.as_str() {
        "issue" => {
            fs::create_dir_all(dir)?;
            for (name, statement) in statements() {
                let cert = issue(
                    statement,
                    0x2026_1204_6731,
                    32,
                    "Issuer: y-chart Rust binary; replay: repository checker with 64 extra points and separate direct Rust evaluator; no formal proof",
                    None,
                )?;
                replay(&cert, name)?;
                fs::write(
                    certificate_path(dir, name),
                    format!("{}\n", serde_json::to_string_pretty(&cert)?),
                )?;
            }
            let mut wrong = quartic_opposite_guard();
            wrong.rhs = add(vec![wrong.rhs, c(1)]);
            match issue(wrong, 0x2026_1204_6731, 32, "one-term mutation", None) {
                Err(IssueError::False(point)) => println!(
                    "IDENTITY_MUTATION_REJECT index={} lhs={} rhs={}",
                    point.index, point.lhs, point.rhs,
                ),
                other => {
                    return Err(format!("mutated guard identity was accepted: {other:?}").into())
                }
            }
        }
        "verify" => {
            for (name, statement) in statements() {
                let cert: IdentityCertificate =
                    serde_json::from_slice(&fs::read(certificate_path(dir, name))?)?;
                if cert.statement != statement || cert.proof.is_some() {
                    return Err(format!("{name}: unexpected statement or proof pointer").into());
                }
                replay(&cert, name)?;
            }
        }
        _ => return Err(format!("unknown mode: {mode}").into()),
    }
    Ok(())
}
