//! Issue the selected-section coefficient identity certificate.
use crypto_lib::cryptanalysis::identity_certificate::{
    check_with_extra, issue, Expr, IdentityStatement, ProofRef, Verdict,
};
use crypto_lib::hash::sha256::sha256;

fn constant(value: i64) -> Expr {
    Expr::Const(value)
}
fn power(name: &str, exponent: usize) -> Expr {
    Expr::product((0..exponent).map(|_| Expr::var(name)).collect())
}
fn scaled(coefficient: i64, factors: Vec<Expr>) -> Expr {
    let mut terms = vec![constant(coefficient)];
    terms.extend(factors);
    Expr::product(terms)
}

fn statement() -> IdentityStatement {
    let r = || Expr::var("r");
    let _alpha = || Expr::var("alpha");
    let beta = || Expr::var("beta");
    let x_r = || Expr::var("xR");
    let alpha_squared = || power("alpha", 2);
    let lhs = Expr::sum(vec![
        scaled(-2, vec![power("r", 3), x_r()]),
        scaled(-2, vec![power("r", 2), beta()]),
        Expr::product(vec![
            r(),
            Expr::sum(vec![r(), constant(1)]),
            alpha_squared(),
        ]),
        scaled(-2, vec![power("r", 2), alpha_squared()]),
        Expr::product(vec![
            r(),
            Expr::sum(vec![r(), constant(-1)]),
            alpha_squared(),
        ]),
        scaled(2, vec![power("r", 2), beta()]),
        scaled(2, vec![power("r", 3), x_r()]),
    ]);
    IdentityStatement {
        name: "selected-section substituted second jet equation".into(),
        source: "research/prime_field_new_leads_execution_20261210/PROOF_MAP.md; \
                 v=-alpha/r and u=-xR-beta/r+(r+1)*alpha^2/(2*r^2), \
                 substituted into 2*r^2 times the second local-frame equation"
            .into(),
        variables: ["r", "alpha", "beta", "xR"].map(str::to_string).to_vec(),
        degree_bound: 4,
        lhs,
        rhs: constant(0),
    }
}

fn main() {
    let proof_path = "research/prime_field_new_leads_execution_20261210/lean/SelectedSection.lean";
    let proof_bytes = std::fs::read(proof_path).expect("read Lean proof");
    let proof_digest = sha256(&proof_bytes)
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect::<String>();
    if std::env::var_os("IDENTITY_DEBUG").is_some() {
        eprintln!("{}", serde_json::to_string_pretty(&statement()).unwrap());
    }
    let certificate = issue(
        statement(),
        0x2026_1210_5a11_0001,
        32,
        "issued by examples/identity_certificate_prime_lead_section.rs; \
         replayed by identity_certificate::check_with_extra with an independent stream",
        Some(ProofRef {
            kind: "lean4".into(),
            path: proof_path.into(),
            sha256: proof_digest,
        }),
    )
    .expect("the substituted coefficient identity holds");
    match check_with_extra(&certificate, Some((0x5eed_2026_1210, 16))).expect("well-formed") {
        Verdict::Accept { .. } => {}
        other => panic!("independent certificate replay failed: {other:?}"),
    }
    println!(
        "{}",
        serde_json::to_string_pretty(&certificate).expect("serialize certificate")
    );
}
