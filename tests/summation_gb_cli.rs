//! Exercise both actual clap dispatchers, including ic's global report handling.
use serde_json::{json, Value};
use std::process::{Command, Output};

const CRYPTO: &str = env!("CARGO_BIN_EXE_crypto");
const IC: &str = env!("CARGO_BIN_EXE_ic");

fn invoke(bin: &str, args: &[&str]) -> Output {
    Command::new(bin)
        .arg("summation-gb")
        .args(args)
        .output()
        .unwrap()
}

fn report(bin: &str, args: &[&str]) -> Value {
    let out = invoke(bin, args);
    assert!(
        out.status.success(),
        "{} {}",
        String::from_utf8_lossy(&out.stderr),
        String::from_utf8_lossy(&out.stdout)
    );
    serde_json::from_slice(&out.stdout).unwrap()
}

#[test]
fn both_binaries_share_the_same_full_lex_report() {
    let args = ["--p", "5", "--target-x", "0", "--domain", "0", "--json"];
    for bin in [CRYPTO, IC] {
        let v = report(bin, &args);
        assert_eq!(v["operation"], "summation-gb");
        assert_eq!(v["order"], "lex");
        assert_eq!(v["points"], 1);
        assert_eq!(
            v["basis"],
            json!([[[[0, 0, 1], 1]], [[[0, 1, 0], 1]], [[[1, 0, 0], 1]]])
        );
        assert_eq!(
            v["field_operations"]["grid"],
            json!({
                "multiplications":24,"subtractions":9,"additions":6,"inversions":0
            })
        );
        let out = invoke(bin, &args[..args.len() - 1]);
        assert!(out.status.success());
        let text = String::from_utf8(out.stdout).unwrap();
        assert!(text.contains("lex x > y > z") && text.contains("interpolation"));
    }
}

#[test]
fn a_shared_domain_can_be_repeated_and_exceed_the_old_point_limit() {
    let p = 23u64;
    let domain: Vec<_> = (0..p)
        .filter(|&x| (0..p).any(|y| y * y % p == (x * x * x + x + 1) % p))
        .map(|x| x.to_string())
        .collect();
    let joined = domain.join(",");
    let mut repeated = Vec::new();
    repeated.extend(["--p", "23", "--target-x", "0", "--json"]);
    for x in &domain {
        repeated.extend(["--domain", x.as_str()]);
    }
    let a = report(CRYPTO, &repeated);
    let b = report(
        IC,
        &[
            "--p",
            "23",
            "--a",
            "1",
            "--b",
            "1",
            "--target-x",
            "0",
            "--domain",
            &joined,
            "--json",
        ],
    );
    assert_eq!(a["points"], 629);
    assert_eq!(a["basis_count"], 12);
    assert_eq!(a["grid_cells"], 2744);
    assert_eq!(a["grid_evaluations"], 560);
    assert_eq!(a["basis"], b["basis"]);
    assert_eq!(a["field_operations"], b["field_operations"]);
}

#[test]
fn errors_fail_the_command() {
    for bin in [IC, CRYPTO] {
        for (p, d) in [
            ("9", "1"),
            ("31", "1"),
            ("7", "0,0"),
            ("7", "8"),
            ("7", "x"),
        ] {
            let out = invoke(bin, &["--p", p, "--target-x", "1", "--domain", d]);
            assert!(!out.status.success(), "{bin} {p} {d}");
        }
    }
}
