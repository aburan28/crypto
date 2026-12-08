use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::fs;
use std::path::{Path, PathBuf};

pub const AS_LIMIT: u64 = 2 * 1024 * 1024 * 1024;
pub const VERIFIER_PARTIAL_LIMIT: u64 = 300;
pub const VERIFIER_FULL_LIMIT: u64 = 600;
pub const CONTROLS: [&str; 8] = [
    "planted",
    "duplicate_column",
    "nonrational_fibre",
    "noninvertible",
    "prime_class",
    "zero_y_valid",
    "zero_y_duplicate",
    "guard_miss",
];

#[derive(Clone, Copy)]
pub struct Fixture {
    pub id: &'static str,
    pub p: u64,
    pub b: u64,
    pub x: u64,
    pub y: u64,
    pub deadline: u64,
}

pub const FIXTURES: [Fixture; 13] = [
    Fixture {
        id: "p367_b4_pos",
        p: 367,
        b: 4,
        x: 26,
        y: 350,
        deadline: 120,
    },
    Fixture {
        id: "p367_b4_miss",
        p: 367,
        b: 4,
        x: 4,
        y: 183,
        deadline: 120,
    },
    Fixture {
        id: "p8191_b4_miss",
        p: 8191,
        b: 4,
        x: 0,
        y: 2791,
        deadline: 120,
    },
    Fixture {
        id: "p131071_b4_miss",
        p: 131071,
        b: 4,
        x: 0,
        y: 49533,
        deadline: 120,
    },
    Fixture {
        id: "p8191_b8_pos",
        p: 8191,
        b: 8,
        x: 6414,
        y: 4782,
        deadline: 120,
    },
    Fixture {
        id: "p8191_b8_miss",
        p: 8191,
        b: 8,
        x: 0,
        y: 2791,
        deadline: 120,
    },
    Fixture {
        id: "p8191_b8_legacy",
        p: 8191,
        b: 8,
        x: 5653,
        y: 7768,
        deadline: 120,
    },
    Fixture {
        id: "p131071_b8_pos",
        p: 131071,
        b: 8,
        x: 108224,
        y: 47405,
        deadline: 120,
    },
    Fixture {
        id: "p131071_b8_miss",
        p: 131071,
        b: 8,
        x: 0,
        y: 49533,
        deadline: 120,
    },
    Fixture {
        id: "p8191_b16_pos",
        p: 8191,
        b: 16,
        x: 8109,
        y: 7732,
        deadline: 180,
    },
    Fixture {
        id: "p8191_b16_miss",
        p: 8191,
        b: 16,
        x: 1,
        y: 1857,
        deadline: 180,
    },
    Fixture {
        id: "p131071_b16_pos",
        p: 131071,
        b: 16,
        x: 127649,
        y: 31352,
        deadline: 180,
    },
    Fixture {
        id: "p131071_b16_miss",
        p: 131071,
        b: 16,
        x: 0,
        y: 49533,
        deadline: 180,
    },
];

pub fn study_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .expect("crate in study")
        .to_path_buf()
}

pub fn fixture(id: &str) -> Option<Fixture> {
    FIXTURES.iter().find(|fixture| fixture.id == id).copied()
}

pub fn sha256(path: &Path) -> Result<String, String> {
    let bytes = fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(format!("{:x}", Sha256::digest(bytes)))
}

pub fn source_sha256(paths: &[PathBuf]) -> Result<String, String> {
    let mut hasher = Sha256::new();
    for path in paths {
        hasher.update(fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?);
        hasher.update([0]);
    }
    Ok(format!("{:x}", hasher.finalize()))
}

pub fn producer_source_sha256(here: &Path) -> Result<String, String> {
    let producer = here.join("producer");
    let mut rust_sources = Vec::new();
    collect_rs(&producer, &producer, &mut rust_sources)?;
    rust_sources.sort();
    if rust_sources != ["src/main.rs"] || producer.join("build.rs").exists() {
        return Err(format!(
            "producer source manifest changed: {rust_sources:?}"
        ));
    }
    let mut hasher = Sha256::new();
    let files = [
        producer.join("src/main.rs"),
        producer.join("Cargo.toml"),
        producer.join("Cargo.lock"),
    ];
    for (index, path) in files.iter().enumerate() {
        hasher.update(fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?);
        if index + 1 != files.len() {
            hasher.update([0]);
        }
    }
    Ok(format!("{:x}", hasher.finalize()))
}

pub fn native_source_sha256(here: &Path) -> Result<String, String> {
    let crate_dir = here.join("native_panel");
    let mut rust_sources = Vec::new();
    collect_rs(&crate_dir, &crate_dir, &mut rust_sources)?;
    rust_sources.sort();
    let expected = [
        "src/analyzer.rs",
        "src/main.rs",
        "src/runner.rs",
        "src/shared.rs",
    ];
    if rust_sources != expected || crate_dir.join("build.rs").exists() {
        return Err(format!(
            "native panel source manifest changed: {rust_sources:?}"
        ));
    }
    source_sha256(&[
        crate_dir.join("src/main.rs"),
        crate_dir.join("src/runner.rs"),
        crate_dir.join("src/shared.rs"),
        crate_dir.join("src/analyzer.rs"),
        crate_dir.join("Cargo.toml"),
        crate_dir.join("Cargo.lock"),
    ])
}

fn collect_rs(root: &Path, directory: &Path, out: &mut Vec<String>) -> Result<(), String> {
    for entry in fs::read_dir(directory).map_err(|e| format!("{}: {e}", directory.display()))? {
        let path = entry.map_err(|e| e.to_string())?.path();
        if path.is_dir() {
            if path.file_name().and_then(|name| name.to_str()) != Some("target") {
                collect_rs(root, &path, out)?;
            }
        } else if path.extension().and_then(|extension| extension.to_str()) == Some("rs") {
            out.push(
                path.strip_prefix(root)
                    .map_err(|e| e.to_string())?
                    .to_string_lossy()
                    .replace('\\', "/"),
            );
        }
    }
    Ok(())
}

pub fn read_object(path: &Path) -> Option<Value> {
    let value: Value = serde_json::from_slice(&fs::read(path).ok()?).ok()?;
    value.is_object().then_some(value)
}

pub fn atomic_json(path: &Path, value: &Value) -> Result<(), String> {
    let temporary = PathBuf::from(format!("{}.tmp", path.display()));
    let mut bytes = serde_json::to_vec_pretty(value).map_err(|e| e.to_string())?;
    bytes.push(b'\n');
    fs::write(&temporary, bytes).map_err(|e| format!("{}: {e}", temporary.display()))?;
    fs::rename(&temporary, path).map_err(|e| format!("{}: {e}", path.display()))
}

pub fn parse_case(path: &Path, id: &str) -> Option<Value> {
    let source = fs::read_to_string(path).ok()?;
    let lines: Vec<_> = source.lines().collect();
    let first: Vec<_> = lines.first()?.split('\t').collect();
    let fixture = fixture(id)?;
    if first.len() != 9
        || first[..6]
            != [
                "case",
                id,
                &fixture.p.to_string(),
                &fixture.b.to_string(),
                &fixture.x.to_string(),
                &fixture.y.to_string(),
            ]
    {
        return None;
    }
    let verdict = first[6];
    let count: usize = first[7].parse().ok()?;
    let complete = match first[8] {
        "0" => false,
        "1" => true,
        _ => return None,
    };
    if ![
        "solutions",
        "miss",
        "geometric_refusal",
        "undetermined",
        "construction_only",
    ]
    .contains(&verdict)
        || first[7].chars().any(|c| !c.is_ascii_digit())
        || count != lines.len() - 1
        || lines[1..].iter().any(|line| {
            let fields: Vec<_> = line.split('\t').collect();
            fields.len() != 22 || fields[..2] != ["candidate", id]
        })
        || (complete && !["solutions", "miss", "geometric_refusal"].contains(&verdict))
        || (!complete && ["solutions", "miss", "geometric_refusal"].contains(&verdict))
        || (verdict == "solutions" && count == 0)
        || (["geometric_refusal", "construction_only"].contains(&verdict) && count != 0)
    {
        return None;
    }
    Some(json!({ "verdict": verdict, "candidate_count": count, "complete": complete }))
}

pub fn suffix(prefix: &Path, extension: &str) -> PathBuf {
    PathBuf::from(format!("{}.{extension}", prefix.display()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn producer_digest_matches_frozen_native_receipt() {
        assert_eq!(
            producer_source_sha256(&study_dir()).unwrap(),
            "bcef69e514faadc565bea866bbb274871f5fd9ad0ebca257501b5a93523a5c4d"
        );
    }

    #[test]
    fn case_parser_rejects_status_inconsistency() {
        let path = std::env::temp_dir().join(format!("m61-y-parse-{}.tsv", std::process::id()));
        fs::write(&path, "case\tp367_b4_miss\t367\t4\t4\t183\tmiss\t0\t1\n").unwrap();
        assert_eq!(parse_case(&path, "p367_b4_miss").unwrap()["complete"], true);
        fs::write(&path, "case\tp367_b4_miss\t367\t4\t4\t183\tmiss\t0\t0\n").unwrap();
        assert!(parse_case(&path, "p367_b4_miss").is_none());
        fs::remove_file(path).unwrap();
    }
}
