//! Strict literal JSON-to-GP copy for unchanged independent replay contracts.
use conductor120_endpoint_tools::*;
use serde_json::Value;
use std::{fs, path::Path};
fn dec(v: &Value) -> Result<String> {
    let s = v
        .as_str()
        .map(str::to_owned)
        .unwrap_or_else(|| v.to_string());
    need(
        !s.is_empty() && s.bytes().all(|c| c.is_ascii_digit()),
        "unsigned decimal literal",
    )?;
    Ok(s)
}
fn vec(v: &Value) -> Result<String> {
    if v.is_null() {
        return Ok("[0]".into());
    }
    Ok(format!(
        "[{}]",
        v.as_array()
            .ok_or("coordinate array")?
            .iter()
            .map(dec)
            .collect::<Result<Vec<_>>>()?
            .join(",")
    ))
}
fn cp(v: &Value) -> Result<String> {
    if v["kind"] == "origin" {
        need(
            v.as_object().ok_or("origin map")?.len() == 1,
            "no origin payload",
        )?;
        return Ok("[0]".into());
    }
    need(v["kind"] == "finite", "finite kind")?;
    vec(&v["coordinates"])
}
fn rows(path: &Path) -> Result<Vec<Value>> {
    fs::read_to_string(path)?
        .lines()
        .map(|s| Ok(serde_json::from_str(s)?))
        .collect()
}
fn run() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    need(a.len() == 4, "audit-copy point|wide raw-path output")?;
    let output = if a[1] == "point" {
        let mut positive = Vec::new();
        for r in rows(&Path::new(&a[2]).join("records.jsonl"))? {
            positive.push(format!(
                "[{},{},{},{},{}]",
                dec(&r["case"])?,
                dec(&r["point"])?,
                vec(&r["projection"])?,
                cp(&r["lifted"])?,
                cp(&r["reference_lifted"])?
            ));
        }
        let mut negative = Vec::new();
        for r in rows(&Path::new(&a[2]).join("negative-records.jsonl"))? {
            need(
                r["error"].as_str().is_some_and(|s| !s.is_empty()),
                "retained rejection",
            )?;
            negative.push(format!(
                "[{},{},{},{}]",
                dec(&r["case"])?,
                dec(&r["point"])?,
                dec(&r["component"])?,
                cp(&r["input"])?
            ));
        }
        need(
            positive.len() == 1025 && negative.len() == 1920,
            "exact full point coverage",
        )?;
        format!(
            "compact_rows=[{}];\ncompact_negatives=[{}];\n",
            positive.join(","),
            negative.join(",")
        )
    } else {
        need(a[1] == "wide", "known mode")?;
        let mut copied = Vec::new();
        for r in rows(Path::new(&a[2]))? {
            copied.push(format!(
                "[{},{},{},{},{},{},{}]",
                dec(&r["model"])?,
                dec(&r["point"])?,
                dec(&r["scalar"])?,
                vec(&r["output"])?,
                vec(&r["low64_output"])?,
                vec(&r["low128_output"])?,
                dec(&r["group_ops"]["scalar_mults"])?
            ));
        }
        format!("projector_rows=[{}];\n", copied.join(","))
    };
    create(Path::new(&a[3]), output.as_bytes())?;
    println!("PASS strict literal {} replay copy; no arithmetic", a[1]);
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("ERROR:{e}");
        std::process::exit(2);
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;
    #[test]
    fn rejects_nonliteral_and_origin_payload() {
        assert!(dec(&json!("2+3")).is_err());
        assert!(cp(&json!({"kind":"origin","extra":1})).is_err());
        assert_eq!(vec(&Value::Null).unwrap(), "[0]");
    }
}
