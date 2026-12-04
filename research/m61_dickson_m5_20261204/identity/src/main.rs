//! Finite identity certificates for the m5 quintic section's two polynomial
//! divisions. Their proof fields are null; conditional on-curve consequences
//! and any coordinate search remain outside these certificates.

use crypto_lib::cryptanalysis::identity_certificate::{
    check_with_extra, issue, Expr, IdentityCertificate, IdentityStatement, IssueError, Verdict,
};
use std::env;
use std::fs;
use std::path::{Path, PathBuf};

fn v(name: &str) -> Expr {
    Expr::Var(name.to_owned())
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
fn sub(x: Expr, y: Expr) -> Expr {
    add(vec![x, neg(y)])
}
fn square(x: Expr) -> Expr {
    mul(vec![x.clone(), x])
}
fn power(x: Expr, n: usize) -> Expr {
    if n == 0 {
        c(1)
    } else {
        mul(vec![x; n])
    }
}
fn scaled(n: i64, x: Expr) -> Expr {
    mul(vec![c(n), x])
}
fn f(x: Expr) -> Expr {
    add(vec![power(x.clone(), 3), scaled(-3, x), c(40)])
}

fn d(r: Expr, s: Expr, b: Expr, c_var: Expr, u: Expr, v: Expr) -> Expr {
    sub(
        sub(
            mul(vec![s, add(vec![mul(vec![u, r.clone()]), v])]),
            power(r.clone(), 3),
        ),
        add(vec![mul(vec![b, square(r.clone())]), mul(vec![c_var, r])]),
    )
}
fn generic() -> IdentityStatement {
    let (x, r, s, b, cv, u, vv) = (v("x"), v("r"), v("s"), v("b"), v("c"), v("u"), v("v"));
    let dd = d(
        r.clone(),
        s.clone(),
        b.clone(),
        cv.clone(),
        u.clone(),
        vv.clone(),
    );
    let a = add(vec![
        power(x.clone(), 3),
        mul(vec![b.clone(), square(x.clone())]),
        mul(vec![cv.clone(), x.clone()]),
        dd.clone(),
    ]);
    let linear = add(vec![mul(vec![u.clone(), x.clone()]), vv.clone()]);
    let lhs = sub(square(a), mul(vec![f(x.clone()), square(linear)]));
    // Coefficients of W=A²−f(ux+v)², from degree 0 upward. W_6=1.
    let w0 = sub(square(dd.clone()), scaled(40, square(vv.clone())));
    let w1 = add(vec![
        scaled(2, mul(vec![cv.clone(), dd.clone()])),
        scaled(3, square(vv.clone())),
        scaled(-80, mul(vec![u.clone(), vv.clone()])),
    ]);
    let w2 = add(vec![
        square(cv.clone()),
        scaled(2, mul(vec![b.clone(), dd.clone()])),
        scaled(6, mul(vec![u.clone(), vv.clone()])),
        scaled(-40, square(u.clone())),
    ]);
    let w3 = add(vec![
        scaled(2, dd),
        scaled(2, mul(vec![b.clone(), cv.clone()])),
        neg(square(vv.clone())),
        scaled(3, square(u.clone())),
    ]);
    let w4 = add(vec![
        square(b.clone()),
        scaled(2, cv),
        scaled(-2, mul(vec![u.clone(), vv.clone()])),
    ]);
    let w5 = sub(scaled(2, b), square(u.clone()));
    let w = [w0, w1, w2, w3, w4, w5, c(1)];
    let mut q: Vec<Expr> = (0..6).map(|_| c(0)).collect();
    q[5] = c(1);
    for i in (1..=5).rev() {
        q[i - 1] = add(vec![w[i].clone(), mul(vec![r.clone(), q[i].clone()])]);
    }
    let quintic = add((0..=5)
        .map(|i| mul(vec![q[i].clone(), power(x.clone(), i)]))
        .collect());
    let curve_error = sub(square(s), f(r.clone()));
    let remainder = mul(vec![
        curve_error,
        square(add(vec![mul(vec![u, r.clone()]), vv])),
    ]);
    let rhs = add(vec![mul(vec![sub(x, r), quintic]), remainder]);
    IdentityStatement {
        name: "E40 m5 normalized quintic division with curve-equation remainder".into(),
        source: "research/m61_dickson_m5_20261204/PROTOCOL.md, sections 1 and 4".into(),
        variables: ["b", "c", "r", "s", "u", "v", "x"]
            .into_iter()
            .map(str::to_owned)
            .collect(),
        degree_bound: 7,
        lhs,
        rhs,
    }
}
fn specialized() -> IdentityStatement {
    let (x, r, s, w) = (v("x"), v("r"), v("s"), v("w"));
    let gamma = sub(s.clone(), square(r.clone()));
    let xplusw = add(vec![x.clone(), w]);
    let core = sub(
        square(add(vec![square(x.clone()), gamma.clone()])),
        f(x.clone()),
    );
    let rminusone = sub(r.clone(), c(1));
    let c2 = rminusone.clone();
    let c1 = add(vec![scaled(2, gamma), mul(vec![r.clone(), c2.clone()])]);
    let c0 = add(vec![c(3), mul(vec![r.clone(), c1.clone()])]);
    let cubic = add(vec![
        power(x.clone(), 3),
        mul(vec![c2, square(x.clone())]),
        mul(vec![c1, x.clone()]),
        c0,
    ]);
    let lhs = mul(vec![square(xplusw.clone()), core]);
    let curve_error = sub(square(s), f(r.clone()));
    let rhs = add(vec![
        mul(vec![sub(x, r), square(xplusw.clone()), cubic]),
        mul(vec![square(xplusw), curve_error]),
    ]);
    IdentityStatement {
        name: "E40 m5 repeated-root specialization with curve-equation remainder".into(),
        source: "research/m61_dickson_m5_20261204/PROTOCOL.md, section 4".into(),
        variables: ["r", "s", "w", "x"]
            .into_iter()
            .map(str::to_owned)
            .collect(),
        degree_bound: 6,
        lhs,
        rhs,
    }
}
fn statements() -> [(&'static str, IdentityStatement); 2] {
    [
        ("quintic-division", generic()),
        ("repeated-specialization", specialized()),
    ]
}
fn path(dir: &Path, name: &str) -> PathBuf {
    dir.join(format!("{name}.identity.certificate.json"))
}
fn replay(cert: &IdentityCertificate, name: &str) -> Result<(), String> {
    match check_with_extra(cert, Some((0x2026_1204_D1C5_6742, 64))).map_err(|e| e.to_string())? {
        Verdict::Accept {
            points,
            extra_points,
            false_accept_log2,
        } => {
            println!("IDENTITY_ACCEPT {name} {} issued={points} extra={extra_points} false_accept_log2={false_accept_log2:.1} proof=null",cert.id);
            Ok(())
        }
        other => Err(format!("{name}: rejected {other:?}")),
    }
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args().skip(1);
    let mode = args
        .next()
        .ok_or("usage: identity issue|verify OUTPUT_DIR")?;
    let output = args.next().ok_or("missing OUTPUT_DIR")?;
    if args.next().is_some() {
        return Err("unexpected extra argument".into());
    }
    let dir = Path::new(&output);
    match mode.as_str() {
        "issue" => {
            fs::create_dir_all(dir)?;
            for (name, statement) in statements() {
                let cert=issue(statement,0x2026_1204_6742,32,
                    "Issuer: m5 Rust binary; replay: library checker plus separate direct evaluator; no formal proof",None)?;
                replay(&cert, name)?;
                fs::write(
                    path(dir, name),
                    format!("{}\n", serde_json::to_string_pretty(&cert)?),
                )?;
            }
            let mut wrong = specialized();
            wrong.rhs = add(vec![wrong.rhs, c(1)]);
            match issue(
                wrong,
                0x2026_1204_6742,
                32,
                "one-term negative control",
                None,
            ) {
                Err(IssueError::False(point)) => println!(
                    "IDENTITY_MUTATION_REJECT index={} lhs={} rhs={}",
                    point.index, point.lhs, point.rhs
                ),
                other => return Err(format!("mutated identity was accepted: {other:?}").into()),
            }
        }
        "verify" => {
            for (name, statement) in statements() {
                let cert: IdentityCertificate =
                    serde_json::from_slice(&fs::read(path(dir, name))?)?;
                if cert.statement != statement || cert.proof.is_some() {
                    return Err(format!("{name}: unexpected statement or proof pointer").into());
                }
                replay(&cert, name)?;
            }
        }
        _ => return Err(format!("unknown mode {mode}").into()),
    }
    Ok(())
}
