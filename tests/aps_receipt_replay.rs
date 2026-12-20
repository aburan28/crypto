//! EXP-AMO-RH integration test (frozen test plan,
//! `experiments/EXP-AMO-RH-PROTOCOL.md`): the replay tool on a synthetic
//! run directory built by the receipts writer (the `rh` subcommand of
//! `examples/aps_pair_root_join_check.rs`) — PASS untampered; REJECT on
//! each of the eight frozen tampers:
//! {record field flip, ledger count flip, base-point flip, seed flip,
//! digest flip, inventory-entry-hash flip, file deletion, inventory
//! signature flip}.
//!
//! The panel is the test-size one: A3-31, one replicate, a reduced native
//! wall budget (the record carries the budget it ran under), plus the toy
//! receipt demonstrations. No PCC claim, leaderboard row or speed claim.

use std::path::{Path, PathBuf};
use std::process::Command;

/// The receipts writer: the `rh` subcommand of the driver example. Cargo
/// does not build examples for `cargo test`, so build it here (nested cargo
/// releases the target lock before test binaries are spawned). Prefers the
/// release binary; falls back to debug.
fn example_exe() -> PathBuf {
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let status = std::process::Command::new("cargo")
        .args([
            "build",
            "--release",
            "--example",
            "aps_pair_root_join_check",
        ])
        .current_dir(manifest)
        .status()
        .expect("failed to spawn cargo to build the example binary");
    assert!(status.success(), "cargo build --example failed");
    let p = manifest
        .join("target")
        .join("release")
        .join("examples")
        .join("aps_pair_root_join_check");
    assert!(
        p.exists(),
        "example binary missing after build: {}",
        p.display()
    );
    p
}

fn replay_bin() -> PathBuf {
    PathBuf::from(env!("CARGO_BIN_EXE_aps_receipt_replay"))
}

fn scratch_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "rh-it-{}-{}-{}",
        name,
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_nanos())
            .unwrap_or(0)
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn copy_dir(src: &Path, dst: &Path) {
    std::fs::create_dir_all(dst).unwrap();
    for entry in std::fs::read_dir(src).unwrap() {
        let entry = entry.unwrap();
        let from = entry.path();
        let to = dst.join(entry.file_name());
        if from.is_dir() {
            copy_dir(&from, &to);
        } else {
            std::fs::copy(&from, &to).unwrap();
        }
    }
}

/// Build the test panel with the receipts writer.
fn build_panel(dir: &Path) {
    let output = Command::new(example_exe())
        .args(["rh", "--out"])
        .arg(dir)
        .args(["--fixture", "A3-31", "--replicate", "0"])
        .args(["--native-budget-ms", "2000", "--toy"])
        .output()
        .expect("failed to run the rh driver example");
    assert!(
        output.status.success(),
        "rh driver failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
}

fn replay(dir: &Path) -> (bool, String) {
    let output = Command::new(replay_bin())
        .arg(dir)
        .output()
        .expect("failed to run the replay tool");
    let text = format!(
        "{}{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    (output.status.success(), text)
}

fn read_json(path: &Path) -> serde_json::Value {
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
}

fn write_json(path: &Path, value: &serde_json::Value) {
    std::fs::write(path, serde_json::to_vec_pretty(value).unwrap()).unwrap();
}

/// One tamper: copy the untampered panel, flip one thing, require REJECT
/// with the expected reason.
fn tamper_rejects(panel: &Path, name: &str, expect_reason: &str, flip: impl FnOnce(&Path)) {
    let dir = scratch_dir(name);
    copy_dir(panel, &dir);
    flip(&dir);
    let (ok, text) = replay(&dir);
    assert!(
        !ok && text.contains("RESULT: FAIL") && text.contains(expect_reason),
        "tamper {name}: expected REJECT with {expect_reason:?}, got ok={ok}\n{text}"
    );
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn rh_replay_pass_and_frozen_tampers() {
    // Build the synthetic run directory with the receipts writer.
    let panel = scratch_dir("panel");
    build_panel(&panel);

    // Untampered: PASS.
    let (ok, text) = replay(&panel);
    assert!(ok, "untampered panel must PASS:\n{text}");
    assert!(
        text.contains("RESULT: PASS"),
        "missing RESULT: PASS\n{text}"
    );

    let a3_rec = panel.join("rh_A3-31_rep0_hybrid.json");

    // 1. Record field flip: attempts_used disagrees with the ledger count.
    tamper_rejects(
        &panel,
        "record_field_flip",
        "per_attempt_ledgers has",
        |dir| {
            let p = dir.join("rh_A3-31_rep0_hybrid.json");
            let mut v = read_json(&p);
            v["attempts_used"] = serde_json::Value::from(v["attempts_used"].as_u64().unwrap() + 1);
            write_json(&p, &v);
        },
    );

    // 2. Ledger count flip (total-preserving, so the cold-cost fold passes
    //    and the field-by-field ledger comparison must catch it).
    tamper_rejects(&panel, "ledger_count_flip", "ledger mismatch", |dir| {
        let p = dir.join("rh_A3-31_rep0_hybrid.json");
        let mut v = read_json(&p);
        v["per_attempt_ledgers"][0]["field_mul"] =
            serde_json::Value::from(v["per_attempt_ledgers"][0]["field_mul"].as_u64().unwrap() + 1);
        v["per_attempt_ledgers"][0]["field_add"] =
            serde_json::Value::from(v["per_attempt_ledgers"][0]["field_add"].as_u64().unwrap() - 1);
        write_json(&p, &v);
    });

    // 3. Base-point flip: the stream re-derivation must catch it.
    tamper_rejects(
        &panel,
        "base_point_flip",
        "base mismatch at attempt 0",
        |dir| {
            let p = dir.join("rh_A3-31_rep0_hybrid.json");
            let mut v = read_json(&p);
            let x = v["derived_streams"]["attempts"][0]["base_points"][0]["x"]
                .as_u64()
                .unwrap();
            v["derived_streams"]["attempts"][0]["base_points"][0]["x"] =
                serde_json::Value::from(x + 1);
            write_json(&p, &v);
        },
    );

    // 4. Seed flip.
    tamper_rejects(&panel, "seed_flip", "seed mismatch at attempt 0", |dir| {
        let p = dir.join("rh_A3-31_rep0_hybrid.json");
        let mut v = read_json(&p);
        let s = v["derived_streams"]["attempts"][0]["seed"]
            .as_u64()
            .unwrap();
        v["derived_streams"]["attempts"][0]["seed"] = serde_json::Value::from(s + 1);
        write_json(&p, &v);
    });

    // 5. Digest flip (join arm's pair-table digest).
    tamper_rejects(&panel, "digest_flip", "digest_t1 mismatch", |dir| {
        let p = dir.join("rh_A3-31_rep0_join.json");
        let mut v = read_json(&p);
        v["pair_workload"][0]["digest_t1"] = serde_json::Value::from("00".repeat(32));
        write_json(&p, &v);
    });

    // 6. Inventory-entry hash flip.
    tamper_rejects(
        &panel,
        "inventory_entry_flip",
        "INVENTORY.json: FAIL",
        |dir| {
            let p = dir.join("INVENTORY.json");
            let mut v = read_json(&p);
            v["entries"][0]["sha256"] = serde_json::Value::from("00".repeat(32));
            write_json(&p, &v);
        },
    );

    // 7. File deletion.
    tamper_rejects(&panel, "file_deletion", "rh_T101_rep0_hybrid.json", |dir| {
        std::fs::remove_file(dir.join("rh_T101_rep0_hybrid.json")).unwrap();
    });

    // 8. Inventory signature flip.
    tamper_rejects(
        &panel,
        "signature_flip",
        "ed25519 signature does not verify",
        |dir| {
            let p = dir.join("INVENTORY.json");
            let mut v = read_json(&p);
            v["signature_hex"] = serde_json::Value::from("00".repeat(64));
            write_json(&p, &v);
        },
    );

    // The A3 record must exist and carry the v2 schema (sanity on the
    // writer side; `a3_rec` is otherwise only a path anchor).
    let v = read_json(&a3_rec);
    assert_eq!(v["schema"], "exp-amo-rh/case/v1");
    assert_eq!(v["fixture"]["generator_spec"]["kind"], "a3");

    std::fs::remove_dir_all(&panel).unwrap();
}
