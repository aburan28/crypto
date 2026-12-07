//! Emit the polynomial identity certificate for the direct plane-quartic
//! cover used by `plane_quartic_transfer`.
//!
//! The certificate checks the cleared homogeneous equation identity
//!
//! ```text
//! target_residual([XZ:V^2:Z^2])
//!   = Z^2 * (V^4-X^3Z-aXZ^3-bZ^4).
//! ```
//!
//! It records 32 reproducible Schwartz--Zippel evaluations over the checker's
//! `2^61-1` field; with no formal proof payload, it is not a formal polynomial
//! proof. It does not certify the local extension at infinity, divisor-class
//! maps, subgroup preservation, a solver, or a performance claim.

use crypto_lib::cryptanalysis::identity_certificate::{
    check, issue, Expr, IdentityStatement, Verdict,
};

fn pow(variable: &str, exponent: usize) -> Expr {
    Expr::product((0..exponent).map(|_| Expr::var(variable)).collect())
}

fn statement() -> IdentityStatement {
    let v4z2 = Expr::product(vec![pow("V", 4), pow("Z", 2)]);
    let x3z3 = Expr::product(vec![pow("X", 3), pow("Z", 3)]);
    let axz5 = Expr::product(vec![Expr::var("a"), Expr::var("X"), pow("Z", 5)]);
    let bz6 = Expr::product(vec![Expr::var("b"), pow("Z", 6)]);

    let source_residual = Expr::sum(vec![
        pow("V", 4),
        Expr::minus(Expr::product(vec![pow("X", 3), Expr::var("Z")])),
        Expr::minus(Expr::product(vec![
            Expr::var("a"),
            Expr::var("X"),
            pow("Z", 3),
        ])),
        Expr::minus(Expr::product(vec![Expr::var("b"), pow("Z", 4)])),
    ]);

    IdentityStatement {
        name: "direct plane-quartic cover cleared equation".into(),
        source: "research/plane_quartic_picard_transfer_20261207/README.md; elementary substitution used by src/cryptanalysis/plane_quartic_transfer.rs".into(),
        variables: ["X", "V", "Z", "a", "b"]
            .into_iter()
            .map(str::to_string)
            .collect(),
        degree_bound: 7,
        lhs: Expr::sum(vec![
            v4z2,
            Expr::minus(x3z3),
            Expr::minus(axz5),
            Expr::minus(bz6),
        ]),
        rhs: Expr::product(vec![pow("Z", 2), source_residual]),
    }
}

fn main() {
    let certificate = issue(
        statement(),
        0x2026_1207_0000_0001,
        32,
        "issued by examples/identity_certificate_plane_quartic_cover.rs; checked by cryptanalysis::identity_certificate::check from the sealed statement id and seed; no independent divisor-map implementation is claimed",
        None,
    )
    .expect("the cleared cover identity holds");
    match check(&certificate).expect("certificate is well formed") {
        Verdict::Accept { .. } => {}
        other => panic!("certificate self-check failed: {other:?}"),
    }
    println!(
        "{}",
        serde_json::to_string_pretty(&certificate).expect("certificate serializes")
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn committed_certificate_replays() {
        let certificate = serde_json::from_str(include_str!(
            "../research/plane_quartic_picard_transfer_20261207/identity-certificate.json"
        ))
        .expect("committed plane-quartic identity certificate parses");
        assert!(matches!(
            check(&certificate).expect("committed certificate is well formed"),
            Verdict::Accept { .. }
        ));
    }
}
