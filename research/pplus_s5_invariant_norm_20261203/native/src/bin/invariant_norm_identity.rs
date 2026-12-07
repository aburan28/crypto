//! Issue or independently replay the canonical identity certificate for
//! `(2n)(2n+1)+2n = 4n(n+1)`, the division-free form of
//! `U(2n)+n=4U(n)` after substituting `2U(n)=n(n+1)`.

#[path = "../../../../../src/hash/sha256.rs"]
mod canonical_sha256;

mod hash {
    pub mod sha256 {
        pub use crate::canonical_sha256::*;
    }
}

#[path = "../../../../../src/cryptanalysis/identity_certificate.rs"]
mod identity_certificate;

use identity_certificate::{
    check_with_extra, issue, Expr, IdentityCertificate, IdentityStatement, ProofRef, Verdict,
};
use std::fs::{self, OpenOptions};
use std::io::Write as _;

fn variable(name: &str) -> Expr {
    Expr::var(name)
}

fn constant(value: i64) -> Expr {
    Expr::Const(value)
}

fn add(parts: Vec<Expr>) -> Expr {
    Expr::sum(parts)
}

fn multiply(parts: Vec<Expr>) -> Expr {
    Expr::product(parts)
}

fn statement() -> IdentityStatement {
    let n = variable("n");
    let two_n = multiply(vec![constant(2), n.clone()]);
    IdentityStatement {
        name: "Division-free symmetric-pair doubling identity".to_string(),
        source: "research/pplus_s5_invariant_norm_20261203/PROTOCOL.md section 3; the certificate covers only the polynomial identity obtained after substituting 2U(n)=n(n+1)".to_string(),
        variables: vec!["n".to_string()],
        degree_bound: 2,
        lhs: add(vec![
            multiply(vec![
                two_n.clone(),
                add(vec![two_n.clone(), constant(1)]),
            ]),
            two_n,
        ]),
        rhs: multiply(vec![
            constant(4),
            n.clone(),
            add(vec![n, constant(1)]),
        ]),
    }
}

fn hex(bytes: &[u8]) -> String {
    const DIGITS: &[u8; 16] = b"0123456789abcdef";
    let mut out = String::with_capacity(bytes.len() * 2);
    for byte in bytes {
        out.push(DIGITS[(byte >> 4) as usize] as char);
        out.push(DIGITS[(byte & 15) as usize] as char);
    }
    out
}

fn issue_mode(lean_path: &str, output_path: &str) -> Result<(), Box<dyn std::error::Error>> {
    let proof_bytes = fs::read(lean_path)?;
    let proof = ProofRef {
        kind: "lean4".to_string(),
        path: "research/pplus_s5_invariant_norm_20261203/lean/InvariantNorm.lean".to_string(),
        sha256: hex(&canonical_sha256::sha256(&proof_bytes)),
    };
    let certificate = issue(
        statement(),
        20261203,
        32,
        "Issued by the study producer with the canonical repository identity-certificate implementation; independent extra-point replay is recorded separately; Lean proof pointer is hash-bound but checked by the proof gate, not by this certificate.",
        Some(proof),
    )?;
    let encoded = format!("{}\n", serde_json::to_string_pretty(&certificate)?);
    let mut output = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output_path)?;
    output.write_all(encoded.as_bytes())?;
    println!("issued={}", certificate.id);
    println!("output={output_path}");
    Ok(())
}

fn check_mode(
    path: &str,
    checker_seed: u64,
    output_path: &str,
) -> Result<(), Box<dyn std::error::Error>> {
    let certificate: IdentityCertificate = serde_json::from_slice(&fs::read(path)?)?;
    if certificate.statement != statement() {
        return Err("certificate statement differs from the frozen issuer statement".into());
    }
    match check_with_extra(&certificate, Some((checker_seed, 64)))? {
        Verdict::Accept {
            points,
            extra_points,
            false_accept_log2,
        } => {
            let receipt = format!(
                "schema=pplus-s5-invariant-norm-identity-check/v1\n\
checked={}\n\
checker_seed={}\n\
points={}\n\
extra_points={}\n\
false_accept_log2={}\n",
                certificate.id, checker_seed, points, extra_points, false_accept_log2
            );
            let mut output = OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(output_path)?;
            output.write_all(receipt.as_bytes())?;
            println!("checked={}", certificate.id);
            println!("output={output_path}");
            Ok(())
        }
        other => Err(format!("identity certificate rejected: {other:?}").into()),
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args.as_slice() {
        [flag, lean_path, output_path] if flag == "--issue" => {
            issue_mode(lean_path, output_path)
        }
        [flag, path, checker_seed, output_path] if flag == "--check" => {
            check_mode(path, checker_seed.parse()?, output_path)
        }
        _ => Err("usage: invariant_norm_identity --issue LEAN_FILE OUTPUT.json | --check CERT.json CHECKER_SEED OUTPUT.txt".into()),
    }
}
