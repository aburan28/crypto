use conductor120_endpoint_tools::*;
use std::{collections::BTreeMap, fs, path::Path, process::Command};
fn run() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    need(a.len() == 3, "materialize repository destination")?;
    let repo = Path::new(&a[1]);
    let root = Path::new(&a[2]);
    let mut pending: Vec<String> = [
        "src/cryptanalysis/ic_boundary.rs",
        "src/cryptanalysis/residual_walk.rs",
        "src/cryptanalysis/ecbench/canonical.rs",
        "src/binary_ecc/f2m.rs",
        "src/ecc/mont_vt.rs",
        "src/cryptanalysis/curve_id.rs",
        "src/cryptanalysis/ecbench/generic.rs",
        "src/cryptanalysis/ecbench/isolation.rs",
        "src/cryptanalysis/ecbench/prime_mont4.rs",
        "src/cryptanalysis/ecbench/signals.rs",
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    let mut blobs = BTreeMap::new();
    while let Some(name) = pending.pop() {
        if blobs.contains_key(&name) {
            continue;
        }
        need(
            !name.starts_with('/') && !name.starts_with("../"),
            "relative source",
        )?;
        let out = Command::new("git")
            .arg("-C")
            .arg(repo)
            .args(["show", &format!("{REVISION}:{name}")])
            .output()?;
        need(
            out.status.success(),
            &format!(
                "Git blob unavailable: {name}:{}",
                String::from_utf8_lossy(&out.stderr)
            ),
        )?;
        if name.ends_with(".rs") {
            for dep in dependencies(std::str::from_utf8(&out.stdout)?)? {
                pending.push(resolve(&name, &dep)?);
            }
        }
        blobs.insert(name, out.stdout);
    }
    let mut manifest = String::new();
    for (name, data) in &blobs {
        let p = root.join(name);
        if p.exists() {
            need(fs::read(&p)? == *data, "existing frozen blob differs")?;
        } else {
            create(&p, data)?;
        }
        manifest.push_str(&format!("{}  {}\n", digest(data), p.display()));
    }
    let p = root.join("SHA256SUMS");
    if p.exists() {
        need(
            fs::read_to_string(&p)? == manifest,
            "existing manifest differs",
        )?;
    } else {
        create(&p, manifest.as_bytes())?;
    }
    println!(
        "PASS exact Git dependency closure: {} blobs at {} revision{REVISION}",
        blobs.len(),
        root.display()
    );
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("ERROR:{e}");
        std::process::exit(2);
    }
}
