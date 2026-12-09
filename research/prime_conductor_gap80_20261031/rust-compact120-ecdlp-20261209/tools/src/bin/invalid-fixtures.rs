//! Negative decoder contract fixtures; no cryptographic arithmetic.
use conductor120_endpoint_tools::*;
use serde_json::{json, Value};
use std::{fs, path::Path};
fn run() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    need(a.len() == 3, "invalid-fixtures fixture.json fresh-dir")?;
    let base: Value = serde_json::from_slice(&fs::read(&a[1])?)?;
    let out = Path::new(&a[2]);
    fs::create_dir(out)?;
    for tag in [
        "source-query-in-parameters",
        "unknown-scalar",
        "origin-extra-fields",
        "outside-field",
        "nondecimal",
    ] {
        let mut v = base.clone();
        match tag {
            "source-query-in-parameters" => {
                v["cases"][64]["parameters"]["points"] = json!([["0", "0"]])
            }
            "unknown-scalar" => v["cases"][64]["points"][1]["scalar"] = json!(7),
            "origin-extra-fields" => v["cases"][64]["points"][0]["extra"] = json!(1),
            "outside-field" => {
                v["cases"][64]["points"][1]["coordinates"][0] =
                    v["cases"][64]["parameters"]["p"].clone()
            }
            "nondecimal" => v["cases"][64]["points"][1]["coordinates"][0] = json!("2+3"),
            _ => unreachable!(),
        };
        create(
            &out.join(format!("{tag}.json")),
            &serde_json::to_vec_pretty(&v)?,
        )?;
    }
    println!("PASS5negative actual120 decoder fixtures");
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("ERROR:{e}");
        std::process::exit(2);
    }
}
