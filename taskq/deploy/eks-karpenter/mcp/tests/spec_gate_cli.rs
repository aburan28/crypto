use std::process::Command;

#[test]
fn standalone_gate_accepts_the_original_spec_and_refuses_bad_input() {
    let gate = env!("CARGO_BIN_EXE_isolab-ecbench-spec-gate");
    let spec = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../../../research/pkm_native_rootfinder_e2e_20261127/spec-20261185.json"
    );
    let output = Command::new(gate).arg(spec).output().unwrap();
    assert!(output.status.success(), "{:?}", output);
    assert!(
        String::from_utf8_lossy(&output.stdout).contains("measurement admission remains required")
    );

    let dir = std::env::temp_dir().join(format!(
        "isolab-spec-gate-test-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    std::fs::create_dir(&dir).unwrap();
    let path = dir.join("spec.json");
    for bytes in [
        b"{invalid json".to_vec(),
        b"{}".to_vec(),
        vec![b' '; 1024 * 1024 + 1],
    ] {
        std::fs::write(&path, bytes).unwrap();
        let output = Command::new(gate).arg(&path).output().unwrap();
        assert_eq!(output.status.code(), Some(2));
        assert!(output.stdout.is_empty());
    }
    assert_eq!(Command::new(gate).output().unwrap().status.code(), Some(2));
    std::fs::remove_dir_all(dir).unwrap();
}
