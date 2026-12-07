//! Issue and independently replay bounded polynomial identities used by the
//! quartic report. These finite-field certificates do not prove its
//! all-dyadic-B support theorem.

use crypto_lib::cryptanalysis::identity_certificate::{
    check_with_extra, issue, Expr, IdentityCertificate, IdentityStatement, IssueError, Verdict,
};
use std::env;
use std::fs;
use std::path::Path;

fn var(s: &str) -> Expr {
    Expr::Var(s.to_owned())
}
fn c(n: i64) -> Expr {
    Expr::Const(n)
}
fn add(xs: Vec<Expr>) -> Expr {
    Expr::Add(xs)
}
fn mul(xs: Vec<Expr>) -> Expr {
    Expr::Mul(xs)
}
fn neg(x: Expr) -> Expr {
    Expr::Neg(Box::new(x))
}
fn power(x: Expr, n: usize) -> Expr {
    mul(vec![x; n])
}
fn scaled(k: i64, x: Expr) -> Expr {
    mul(vec![c(k), x])
}
fn cubic(x: Expr) -> Expr {
    add(vec![power(x.clone(), 3), scaled(-3, x), c(40)])
}

fn quartic_specialization() -> IdentityStatement {
    let x = var("x");
    let r = var("r");
    let v = var("v");
    let xv2 = power(add(vec![x.clone(), v]), 2);
    let quotient = add(vec![
        power(x.clone(), 2),
        mul(vec![r.clone(), x.clone()]),
        power(r.clone(), 2),
        c(-3),
    ]);
    IdentityStatement {
        name: "E40 quartic specialized cubic factorization".to_owned(),
        source:
            "research/m61_dickson_quartic_solver_20261203/REPORT.md, Exact expanded-input bound"
                .to_owned(),
        variables: vec!["x".to_owned(), "r".to_owned(), "v".to_owned()],
        degree_bound: 5,
        lhs: mul(vec![
            add(vec![x.clone(), neg(r.clone())]),
            xv2.clone(),
            quotient,
        ]),
        rhs: mul(vec![xv2, add(vec![cubic(x), neg(cubic(r))])]),
    }
}

fn d16_expansion() -> IdentityStatement {
    let x = var("x");
    let d8 = add(vec![
        power(x.clone(), 8),
        scaled(-8, power(x.clone(), 6)),
        scaled(20, power(x.clone(), 4)),
        scaled(-16, power(x.clone(), 2)),
        c(2),
    ]);
    let rhs = add(vec![
        power(x.clone(), 16),
        scaled(-16, power(x.clone(), 14)),
        scaled(104, power(x.clone(), 12)),
        scaled(-352, power(x.clone(), 10)),
        scaled(660, power(x.clone(), 8)),
        scaled(-672, power(x.clone(), 6)),
        scaled(336, power(x.clone(), 4)),
        scaled(-64, power(x.clone(), 2)),
        c(2),
    ]);
    IdentityStatement {
        name: "Dyadic Dickson D16 coefficient expansion".to_owned(),
        source: "research/m61_dickson_quartic_solver_20261203/REPORT.md, Exact expanded-input bound (B=16 instance)".to_owned(),
        variables: vec!["x".to_owned()],
        degree_bound: 16,
        lhs: add(vec![power(d8, 2), c(-2)]),
        rhs,
    }
}

fn checked(cert: &IdentityCertificate, name: &str) -> Result<(), String> {
    match check_with_extra(cert, Some((0xD1C5_0A04_2026_1204, 64))).map_err(|e| e.to_string())? {
        Verdict::Accept {
            points,
            extra_points,
            false_accept_log2,
        } => {
            println!(
                "IDENTITY_ACCEPT {name} {} issued={} extra={} false_accept_log2={false_accept_log2:.1}",
                cert.id, points, extra_points
            );
            Ok(())
        }
        other => Err(format!("identity {name} rejected: {other:?}")),
    }
}

fn path(dir: &Path, name: &str) -> std::path::PathBuf {
    dir.join(format!("{name}.identity.certificate.json"))
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args().skip(1);
    let mode = args
        .next()
        .ok_or("usage: identity issue|verify OUTPUT_DIR")?;
    let dir = args.next().ok_or("missing OUTPUT_DIR")?;
    if args.next().is_some() {
        return Err("unexpected extra argument".into());
    }
    let dir = Path::new(&dir);
    let statements = [
        ("quartic-specialization", quartic_specialization()),
        ("d16-expansion", d16_expansion()),
    ];
    match mode.as_str() {
        "issue" => {
            fs::create_dir_all(dir)?;
            for (name, statement) in statements {
                let cert = issue(
                    statement,
                    2026120416,
                    32,
                    "Issuer: study Rust binary; checker: repository check_with_extra with 64 extra points; no separate implementation or formal proof",
                    None,
                )?;
                checked(&cert, name)?;
                fs::write(
                    path(dir, name),
                    format!("{}\n", serde_json::to_string_pretty(&cert)?),
                )?;
            }
            let mut wrong = d16_expansion();
            if let Expr::Add(ref mut terms) = wrong.rhs {
                terms.push(c(1));
            }
            match issue(wrong, 2026120416, 32, "negative control", None) {
                Err(IssueError::False(cx)) => println!(
                    "IDENTITY_MUTATION_REJECT index={} lhs={} rhs={}",
                    cx.index, cx.lhs, cx.rhs
                ),
                other => {
                    return Err(format!("false D16 identity was not rejected: {other:?}").into())
                }
            }
        }
        "verify" => {
            for (name, expected_statement) in statements {
                let bytes = fs::read(path(dir, name))?;
                let cert: IdentityCertificate = serde_json::from_slice(&bytes)?;
                if cert.statement != expected_statement {
                    return Err(format!("unexpected source statement for {name}").into());
                }
                checked(&cert, name)?;
            }
        }
        _ => return Err(format!("unknown mode {mode}").into()),
    }
    Ok(())
}
