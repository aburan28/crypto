//! EXP-AMO-L5 — source-extraction gate. The gate did not pass (see
//! `research/prime_field_amadori_leads_run_20261214/L5/SOURCE_GATE.md`), so
//! this binary runs no block construction and computes no coverage. It only
//! copies the gate record into the output directory and exits with status 3.
#![forbid(unsafe_code)]

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let out = std::path::Path::new(args.get(1).expect("usage: amo_l5 <out_dir>"));
    let src = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../L5/SOURCE_GATE.md");
    let text = std::fs::read_to_string(&src).expect("L5/SOURCE_GATE.md beside the crate");
    amo_native::json::write(&out.join("L5/summary.json"), &serde_json::json!({
        "experiment_id": "EXP-AMO-L5",
        "status": "not_runnable_as_specified",
        "reason": "source-extraction gate not passed: ePrint 2026/3020 and 2026/3145 PDFs return HTTP 403 from this host; audited copy a3dce4f9... not available; EXP-AMO-L5-PARAMS.json not frozen",
        "record": "research/prime_field_amadori_leads_run_20261214/L5/SOURCE_GATE.md",
        "record_sha256": amo_native::sha256_hex(text.as_bytes()),
    })).unwrap();
    eprintln!("EXP-AMO-L5: source gate not passed; nothing run (status 3)");
    std::process::exit(3);
}
