//! Issue the generic residual discriminant check with the lab's native checker.
#[allow(dead_code)]
#[path = "../../../src/cryptanalysis/identity_certificate.rs"]
mod id;
#[path = "../../../src/hash/sha256.rs"]
pub mod sha256;
mod hash {
    pub use crate::sha256;
}
use id::Expr::{self, Add, Const, Mul};
fn main() {
    let [u, x, y, a] = ["u", "x", "y", "a"].map(Expr::var);
    let sq = |v: Expr| Mul(vec![v.clone(), v]);
    // Divide the substituted cubic by X-x, writing B=y^2-x^3-ax.
    let linear = Add(vec![x.clone(), Expr::minus(sq(u.clone()))]);
    let constant = Add(vec![
        a.clone(),
        sq(x.clone()),
        Mul(vec![sq(u.clone()), x.clone()]),
        Mul(vec![Const(2), u.clone(), y.clone()]),
    ]);
    let statement = id::IdentityStatement {
        name: "Residual chord discriminant for a trace section".into(),
        source: "smoothness_k3_panel_20261211/REPORT.tex, discovery".into(),
        variables: ["u", "x", "y", "a"].map(String::from).to_vec(),
        degree_bound: 4,
        lhs: Add(vec![sq(linear), Mul(vec![Const(-4), constant])]),
        rhs: Add(vec![
            sq(sq(u.clone())),
            Mul(vec![Const(-6), x.clone(), sq(u.clone())]),
            Mul(vec![Const(-8), y, u]),
            Mul(vec![Const(-3), sq(x)]),
            Mul(vec![Const(-4), a]),
        ]),
    };
    let record = id::issue(statement, 7004, 32, "Codex producer check only", None).unwrap();
    assert!(matches!(
        id::check_with_extra(&record, Some((7832, 32))).unwrap(),
        id::Verdict::Accept { .. }
    ));
    println!("{}", serde_json::to_string_pretty(&record).unwrap());
}
