//! Whole-fixture compiler probe, not Root or performance qualification.
use std::{env, fs, path::Path, process::Command};

fn copy_tree(source: &Path, target: &Path) -> std::result::Result<(), Box<dyn std::error::Error>> {
    fs::create_dir(target)?;
    for entry in fs::read_dir(source)? {
        let entry = entry?;
        let metadata = fs::symlink_metadata(entry.path())?;
        require(!metadata.is_symlink(), "predecessor has no symlinks")?;
        let destination = target.join(entry.file_name());
        if metadata.is_dir() {
            copy_tree(&entry.path(), &destination)?;
        } else {
            fs::copy(entry.path(), &destination)?;
            fs::set_permissions(&destination, metadata.permissions())?;
        }
    }
    Ok(())
}

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

fn require(condition: bool, message: &str) -> Result<()> {
    if condition {
        Ok(())
    } else {
        Err(message.into())
    }
}

fn decimal(bytes: &[u8]) -> Result<usize> {
    Ok(std::str::from_utf8(bytes)?.trim().parse()?)
}

// Parse the entire ordinary ar container, including long-name tables. No member
// is sliced out to construct a replacement library. The archive itself is linked.
fn members(raw: &[u8]) -> Result<Vec<(String, &[u8])>> {
    require(raw.starts_with(b"!<arch>\n"), "ordinary ar magic")?;
    let mut offset = 8usize;
    let mut names = &[][..];
    let mut result = Vec::new();
    while offset < raw.len() {
        require(result.len() < 64, "member count bound")?;
        let header = raw.get(offset..offset + 60).ok_or("truncated ar header")?;
        require(&header[58..] == b"`\n", "ar header terminator")?;
        let size = decimal(&header[48..58])?;
        offset = offset.checked_add(60).ok_or("ar offset overflow")?;
        let end = offset.checked_add(size).ok_or("ar member overflow")?;
        let mut data = raw.get(offset..end).ok_or("truncated ar payload")?;
        let label = std::str::from_utf8(&header[..16])?.trim();
        let name = if label == "//" {
            names = data;
            label.to_owned()
        } else if let Some(n) = label.strip_prefix("#1/") {
            let length: usize = n.parse()?;
            let value = data.get(..length).ok_or("BSD name length")?;
            data = &data[length..];
            std::str::from_utf8(value)?
                .trim_end_matches('\0')
                .to_owned()
        } else if let Some(n) = label.strip_prefix('/').filter(|n| !n.is_empty()) {
            let start: usize = n.parse()?;
            let value = names.get(start..).ok_or("GNU name index")?;
            let length = value
                .iter()
                .position(|b| *b == b'\n')
                .ok_or("GNU name terminator")?;
            std::str::from_utf8(&value[..length])?
                .trim_end_matches('/')
                .to_owned()
        } else {
            label.trim_end_matches('/').to_owned()
        };
        result.push((name, data));
        offset = end;
        if offset % 2 == 1 {
            require(raw.get(offset) == Some(&b'\n'), "ar alignment byte")?;
            offset += 1;
        }
    }
    require(offset == raw.len(), "ar trailing bytes")?;
    Ok(result)
}

fn bitcode(raw: &[u8]) -> bool {
    raw.starts_with(b"BC\xc0\xde") || raw.starts_with(&[0xde, 0xc0, 0x17, 0x0b])
}

fn directory_bytes(path: &Path) -> Result<u64> {
    let mut size = 0u64;
    for entry in fs::read_dir(path)? {
        let entry = entry?;
        let metadata = fs::symlink_metadata(entry.path())?;
        require(!metadata.is_symlink(), "no symlinks in fresh output")?;
        size = size
            .checked_add(if metadata.is_dir() {
                directory_bytes(&entry.path())?
            } else {
                metadata.len()
            })
            .ok_or("output size overflow")?;
    }
    Ok(size)
}

fn run(out: &Path, label: &str, program: &str, args: &[String]) -> Result<Vec<u8>> {
    fs::write(
        out.join(format!("{label}.argv.txt")),
        format!("{program:?}\n{args:#?}\n"),
    )?;
    let output = Command::new(program)
        .args(args)
        .current_dir(out)
        .env("TMPDIR", out.join("tmp"))
        .output()?;
    require(
        output.stdout.len() < 16 << 20 && output.stderr.len() < 16 << 20,
        "command log bound",
    )?;
    fs::write(out.join(format!("{label}.stdout")), &output.stdout)?;
    fs::write(out.join(format!("{label}.stderr")), &output.stderr)?;
    fs::write(
        out.join(format!("{label}.exit")),
        format!("{:?}\n", output.status),
    )?;
    require(
        directory_bytes(out)? <= 64 << 20,
        "64MiB fixture output bound",
    )?;
    require(
        output.status.success(),
        &format!("{label} failed; raw logs retained"),
    )?;
    Ok(output.stdout)
}

fn args(values: &[&str]) -> Vec<String> {
    values.iter().map(|v| (*v).to_owned()).collect()
}

fn main() -> Result<()> {
    let cli: Vec<_> = env::args().collect();
    require(
        cli.len() == 4,
        "usage: compiler-probe fresh-output-dir rust-toolchain-root predecessor-v1-output",
    )?;
    let out = Path::new(&cli[1]);
    require(out.is_absolute(), "absolute fresh output path required")?;
    fs::create_dir(out)?; // Refuse accidental reruns/overwriting old evidence.
    fs::create_dir(out.join("tmp"))?;
    let toolchain = Path::new(&cli[2]);
    let rustc = toolchain.join("bin/rustc");
    let linker_dir = toolchain.join("lib/rustlib/x86_64-unknown-linux-gnu/bin/gcc-ld");
    let lld = toolchain.join("lib/rustlib/x86_64-unknown-linux-gnu/bin/rust-lld");
    let version = run(
        out,
        "rustc-version",
        rustc.to_str().ok_or("rustc path")?,
        &args(&["-vV"]),
    )?;
    require(
        String::from_utf8_lossy(&version).contains("0ef1bc386059596dada8fb65b50425aab2ea637a"),
        "compiler commit pin",
    )?;
    let version = run(
        out,
        "lld-version",
        lld.to_str().ok_or("lld path")?,
        &args(&["-flavor", "gnu", "--version"]),
    )?;
    require(
        String::from_utf8_lossy(&version).contains("LLD 23.1.5"),
        "linker version pin",
    )?;
    fs::write(
        out.join("library.rs"),
        include_bytes!("probe-library-v1.rs"),
    )?;
    fs::write(out.join("caller.rs"), include_bytes!("probe-caller-v1.rs"))?;
    fs::create_dir(out.join("prelink"))?;
    fs::create_dir(out.join("opt0-control"))?;
    copy_tree(Path::new(&cli[3]), &out.join("predecessor-v1"))?;
    fs::write(
        out.join("PRIOR_OUTPUTS_V1.sha256"),
        include_bytes!("PRIOR_OUTPUTS_V1.sha256"),
    )?;
    run(
        out,
        "verify-all-predecessor-bytes",
        "sha256sum",
        &args(&["-c", "PRIOR_OUTPUTS_V1.sha256"]),
    )?;
    copy_tree(
        &out.join("predecessor-v1/opt0-control"),
        &out.join("opt0-control-reused"),
    )?;
    let common = args(&[
        "--edition=2024",
        "-Cdebuginfo=0",
        "-Ccodegen-units=2",
        "-Cllvm-args=-threads=1",
        "-Clto=off",
        "-Clinker-plugin-lto",
    ]);
    let mut library = common.clone();
    library.extend(args(&[
        "--crate-name=late_link_probe",
        "--crate-type=rlib",
        "-Copt-level=0",
        "-Cdebug-assertions=off",
        "-Coverflow-checks=off",
        "-Cno-prepopulate-passes",
        "--emit=link,llvm-ir",
        "--out-dir=prelink",
        "library.rs",
    ]));
    run(
        out,
        "whole-library-opt0-release-semantics",
        rustc.to_str().unwrap(),
        &library,
    )?;
    let archive = fs::read(out.join("prelink/liblate_link_probe.rlib"))?;
    let entries = members(&archive)?;
    let objects: Vec<_> = entries
        .iter()
        .filter(|(name, _)| name.ends_with(".o"))
        .collect();
    require(
        !objects.is_empty() && objects.len() <= 2,
        "complete fixture CG roster",
    )?;
    require(
        objects.iter().all(|(_, bytes)| bitcode(bytes)),
        "every codegen member is bitcode",
    )?;
    require(
        entries
            .iter()
            .any(|(name, data)| name.ends_with(".rmeta") && !data.is_empty()),
        "complete metadata member",
    )?;
    let mut ir = String::new();
    for entry in fs::read_dir(out.join("prelink"))? {
        let path = entry?.path();
        if path.extension().is_some_and(|ext| ext == "ll") {
            ir.push_str(&fs::read_to_string(path)?);
        }
    }
    require(
        ir.contains("@late_link_identity(") && ir.contains("@late_link_unreachable("),
        "both whole-library functions in prelink IR",
    )?;
    require(
        ir.contains("br i1") && !ir.contains("optnone"),
        "loop remains before LTO and optnone absent",
    )?;
    let mut control_ir = String::new();
    for entry in fs::read_dir(out.join("opt0-control-reused"))? {
        control_ir.push_str(&fs::read_to_string(entry?.path())?);
    }
    require(
        control_ir.contains("@late_link_identity(") && control_ir.contains("br i1"),
        "stored opt0 diagnostic IR complete",
    )?;
    // Pinned attributes.rs adds OptimizeNone for an explicit DoNotOptimize
    // attribute, not the global opt0 setting. V1's contrary expectation failed.
    require(
        !control_ir.contains("optnone"),
        "preserved actual opt0 marker observation",
    )?;
    let mut caller = common;
    caller.extend(args(&[
        "--crate-name=late_link_caller",
        "-Copt-level=3",
        "-Cno-prepopulate-passes",
        "--extern=late_link_probe=prelink/liblate_link_probe.rlib",
        "-o",
        "caller",
        "caller.rs",
    ]));
    caller.push(format!("-Clink-arg=-B{}", linker_dir.display()));
    caller.extend(args(&[
        "-Clink-arg=-fuse-ld=lld",
        "-Clink-arg=-Wl,--threads=1,--thinlto-jobs=1,--lto-O3,--save-temps",
    ]));
    run(out, "standard-final-link", rustc.to_str().unwrap(), &caller)?;
    let output = run(
        out,
        "caller-execution",
        out.join("caller").to_str().ok_or("caller path")?,
        &[],
    )?;
    require(
        output == b"compiler-only caller: 8 identity checks pass\n",
        "exact fixture output",
    )?;
    let symbols = run(
        out,
        "final-symbols",
        "nm",
        &args(&["--defined-only", "caller"]),
    )?;
    let symbols = String::from_utf8(symbols)?;
    require(
        symbols.contains("late_link_identity") && !symbols.contains("late_link_unreachable"),
        "reachable retained/unreachable eliminated at standard final link",
    )?;
    let assembly = run(
        out,
        "final-identity",
        "objdump",
        &args(&["-d", "--disassemble=late_link_identity", "caller"]),
    )?;
    let assembly = String::from_utf8(assembly)?;
    let body = assembly
        .split("<late_link_identity>:")
        .nth(1)
        .ok_or("identity assembly body")?;
    let instructions: Vec<_> = body
        .lines()
        .filter_map(|line| line.split('\t').nth(2))
        .collect();
    require(
        !instructions.is_empty() && instructions.len() <= 8,
        "identity loop folded at final link",
    )?;
    require(
        instructions
            .iter()
            .all(|line| !line.trim_start().starts_with('j') && !line.contains("call")),
        "no identity loop/call remains",
    )?;
    fs::write(
        out.join("archive-members.txt"),
        entries
            .iter()
            .map(|(name, data)| format!("{name}\t{}\tbitcode={}\n", data.len(), bitcode(data)))
            .collect::<String>(),
    )?;
    fs::write(
        out.join("OUTCOME_V3.json"),
        format!(
            concat!(
                "{{\n  \"schema\": \"whole-fixture-opt0-frontend-late-link/v3\",\n  \"V1_probe_failure_preserved\": true,\n  \"prelink_compiles_repeated\": 0,\n  \"new_opt0_release_library_compiles\": 1,\n  \"codegen_bitcode_members\": {},\n",
                "  \"all_codegen_members_bitcode\": true,\n  \"metadata_member_present\": true,\n  \"whole_prelink_functions\": 2,\n  \"prelink_loop_present\": true,\n  \"prelink_optnone\": false,\n  \"opt0_control_optnone\": false,\n  \"standard_final_link_pass\": true,\n  \"caller_identity_checks\": 8,\n  \"identity_assembly_instructions\": {},\n  \"unreachable_symbol_removed\": true,\n  \"Root_builds\": 0,\n  \"production_qualification\": false,\n  \"comparison_clocks\": 0,\n  \"original15x_achieved\": false\n}}\n"
            ),
            objects.len(),
            instructions.len()
        ),
    )?;
    println!("whole-fixture late-link mechanism passes; Root/production unqualified");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    fn archive(payload: &[u8]) -> Vec<u8> {
        let mut out = b"!<arch>\n".to_vec();
        out.extend(
            format!(
                "{:<16}{:<12}{:<6}{:<6}{:<8}{:<10}`\n",
                "test.o/",
                0,
                0,
                0,
                "644",
                payload.len()
            )
            .bytes(),
        );
        out.extend(payload);
        if payload.len() % 2 == 1 {
            out.push(b'\n');
        }
        out
    }
    #[test]
    fn valid_bitcode_archive() {
        let raw = archive(b"BC\xc0\xde");
        let m = members(&raw).unwrap();
        assert_eq!(m[0].0, "test.o");
        assert!(bitcode(m[0].1));
    }
    #[test]
    fn wrong_magic_rejected() {
        let mut raw = archive(b"BC\xc0\xde");
        raw[0] = b'?';
        assert!(members(&raw).is_err());
    }
    #[test]
    fn truncated_header_rejected() {
        assert!(members(b"!<arch>\nshort").is_err());
    }
    #[test]
    fn truncated_payload_rejected() {
        let mut raw = archive(b"BC\xc0\xde");
        raw.pop();
        assert!(members(&raw).is_err());
    }
    #[test]
    fn bad_alignment_rejected() {
        let mut raw = archive(b"odd");
        *raw.last_mut().unwrap() = 0;
        assert!(members(&raw).is_err());
    }
    #[test]
    fn object_not_bitcode_rejected() {
        assert!(!bitcode(b"\x7fELF"));
        assert!(!bitcode(b"BC"));
    }
}
