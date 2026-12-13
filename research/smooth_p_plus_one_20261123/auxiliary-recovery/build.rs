//! Bind this transport to the qualified historical source tree.
use std::{env, path::Path, process::Command};

const REVISION: &str = "bcd25017ba85f8926d9b9e2b6ce585bd9bcf2c91";
const INPUTS: &[&str] = &[
    "src",
    "crates",
    "examples/prime31_rr5_quartic.rs",
    "research/prime31_f4_admission_20261121/RUN66_Y7_EXTRA168.csv",
    "research/prime31_four_summand_20261122/scaling-b677/PROTOCOL.md",
    "research/prime31_ic_20261115/native",
    "research/prime31_four_summand_20261122/native",
    "research/smooth_p_plus_one_20261123/auxiliary-isogeny",
    "research/smooth_p_plus_one_20261123/auxiliary-rr5",
    "research/smooth_p_plus_one_20261123/auxiliary-collector",
];

fn main() {
    let manifest = env::var("CARGO_MANIFEST_DIR").expect("manifest directory");
    let root = Path::new(&manifest)
        .ancestors()
        .nth(3)
        .expect("source root");
    let head = Command::new("git")
        .current_dir(root)
        .args(["rev-parse", "HEAD"])
        .output()
        .expect("git is required to identify the source snapshot");
    assert!(
        head.status.success() && String::from_utf8_lossy(&head.stdout).trim() == REVISION,
        "build in the qualified source snapshot; follow this crate's README overlay recipe"
    );
    let status = Command::new("git")
        .current_dir(root)
        .args(["diff", "--quiet", REVISION, "--"])
        .args(INPUTS)
        .status()
        .expect("check the qualified dependency files");
    assert!(status.success(), "qualified dependency files have changed");
    for input in INPUTS {
        println!("cargo:rerun-if-changed={}", root.join(input).display());
    }
    let head_path = Command::new("git")
        .current_dir(root)
        .args(["rev-parse", "--path-format=absolute", "--git-path", "HEAD"])
        .output()
        .expect("resolve worktree HEAD");
    assert!(head_path.status.success());
    println!(
        "cargo:rerun-if-changed={}",
        String::from_utf8_lossy(&head_path.stdout).trim()
    );
    println!("cargo:rustc-env=AUX_COLLECTOR_REVISION={REVISION}");
}
