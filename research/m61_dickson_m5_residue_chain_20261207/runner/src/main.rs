//! Native, source-frozen compact m5 residue-chain panel.
//! Build with `cargo build --release --offline --manifest-path runner/Cargo.toml`.
//! Run with `m61-dickson-m5-residue-chain-runner SOLVER BASELINE NEW_OUTPUT_DIR`
//! under an already-open bench.record/v1. This binary never retries a cell.

use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File, OpenOptions};
use std::io::{Read, Write};
use std::os::unix::fs::PermissionsExt;
use std::os::unix::process::CommandExt;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::thread;
use std::time::{Duration, Instant};

const AS_LIMIT: u64 = 2 * 1024 * 1024 * 1024;
const STUDY: &str = "research/m61_dickson_m5_residue_chain_20261207";
const PARENT: &str = "research/m61_dickson_m5_20261204";

#[derive(Clone, Copy, Debug)]
struct Case {
    label: &'static str,
    p: u64,
    b: u64,
    r: u64,
    s: u64,
    expected: &'static str,
    columns: u64,
    triples: u64,
    pairs: u64,
}

const CASES: [Case; 8] = [
    Case {
        label: "p8191_b8_pos",
        p: 8191,
        b: 8,
        r: 7706,
        s: 1806,
        expected: "relation",
        columns: 5,
        triples: 80,
        pairs: 40,
    },
    Case {
        label: "p8191_b8_miss",
        p: 8191,
        b: 8,
        r: 0,
        s: 2791,
        expected: "miss",
        columns: 5,
        triples: 80,
        pairs: 40,
    },
    Case {
        label: "p8191_b16_pos",
        p: 8191,
        b: 16,
        r: 1283,
        s: 3333,
        expected: "relation",
        columns: 9,
        triples: 672,
        pairs: 144,
    },
    Case {
        label: "p8191_b16_miss",
        p: 8191,
        b: 16,
        r: 1,
        s: 1857,
        expected: "miss",
        columns: 9,
        triples: 672,
        pairs: 144,
    },
    Case {
        label: "p131071_b16_pos",
        p: 131071,
        b: 16,
        r: 79498,
        s: 55590,
        expected: "relation",
        columns: 8,
        triples: 448,
        pairs: 112,
    },
    Case {
        label: "p131071_b16_miss",
        p: 131071,
        b: 16,
        r: 0,
        s: 81538,
        expected: "miss",
        columns: 8,
        triples: 448,
        pairs: 112,
    },
    Case {
        label: "p131071_b32_pos",
        p: 131071,
        b: 32,
        r: 48707,
        s: 113968,
        expected: "relation",
        columns: 11,
        triples: 1320,
        pairs: 220,
    },
    Case {
        label: "p131071_b32_miss",
        p: 131071,
        b: 32,
        r: 0,
        s: 81538,
        expected: "miss",
        columns: 11,
        triples: 1320,
        pairs: 220,
    },
];

fn file_hash(path: &Path) -> Result<String, String> {
    let mut file = File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut hasher = Sha256::new();
    let mut buffer = [0_u8; 64 * 1024];
    loop {
        let n = file.read(&mut buffer).map_err(|e| e.to_string())?;
        if n == 0 {
            break;
        }
        hasher.update(&buffer[..n]);
    }
    Ok(format!("{:x}", hasher.finalize()))
}

fn embedded_solver_source_hash() -> String {
    let mut hasher = Sha256::new();
    hasher.update(include_bytes!("../../solver/src/main.rs"));
    hasher.update([0]);
    hasher.update(include_bytes!("../../solver/Cargo.toml"));
    hasher.update([0]);
    hasher.update(include_bytes!("../../PROTOCOL.md"));
    format!("{:x}", hasher.finalize())
}

fn raw_file_hashes(root: &Path) -> Result<BTreeMap<String, Value>, String> {
    fn visit(root: &Path, dir: &Path, files: &mut BTreeMap<String, Value>) -> Result<(), String> {
        let mut entries: Vec<_> = fs::read_dir(dir)
            .map_err(|e| e.to_string())?
            .collect::<Result<_, _>>()
            .map_err(|e| e.to_string())?;
        entries.sort_by_key(|entry| entry.path());
        for entry in entries {
            let path = entry.path();
            let kind = fs::symlink_metadata(&path)
                .map_err(|e| e.to_string())?
                .file_type();
            if kind.is_dir() {
                visit(root, &path, files)?;
            } else if kind.is_file() {
                let name = path
                    .strip_prefix(root)
                    .map_err(|e| e.to_string())?
                    .to_str()
                    .ok_or("non-UTF8 raw evidence path")?
                    .to_owned();
                files.insert(
                    name,
                    json!({"sha256":file_hash(&path)?,
                           "bytes":fs::metadata(&path).map_err(|e|e.to_string())?.len()}),
                );
            } else {
                return Err(format!("unexpected raw evidence type: {}", path.display()));
            }
        }
        Ok(())
    }
    let mut files = BTreeMap::new();
    visit(root, root, &mut files)?;
    Ok(files)
}

fn public_id(case: Case) -> String {
    let input = format!(
        "m5-residue-chain-input/v1|{}|{}|{}|{}",
        case.p, case.b, case.r, case.s
    );
    let hash = format!("{:x}", Sha256::digest(input.as_bytes()));
    format!("q{}", &hash[..16])
}

fn git(repo: &Path, args: &[&str]) -> Result<String, String> {
    let output = Command::new("git")
        .args(args)
        .current_dir(repo)
        .output()
        .map_err(|e| format!("git {:?}: {e}", args))?;
    if !output.status.success() {
        return Err(format!(
            "git {:?}: {}",
            args,
            String::from_utf8_lossy(&output.stderr)
        ));
    }
    String::from_utf8(output.stdout).map_err(|e| e.to_string())
}

fn source_custody(repo: &Path) -> Result<(String, BTreeMap<String, String>), String> {
    let fixed = [
        format!("{STUDY}/PROTOCOL.md"),
        format!("{STUDY}/runner/Cargo.toml"),
        format!("{STUDY}/runner/Cargo.lock"),
        format!("{STUDY}/runner/src/main.rs"),
        format!("{PARENT}/PROTOCOL.md"),
        format!("{PARENT}/baseline/baseline.rs"),
        format!("{PARENT}/control/producer.rs"),
        format!("{PARENT}/control/verifier.rs"),
    ];
    let solver_dir = format!("{STUDY}/solver");
    let solver_files = git(repo, &["ls-files", "--", &solver_dir])?;
    let mut files: Vec<String> = fixed.to_vec();
    files.extend(solver_files.lines().map(str::to_owned));
    if !files
        .iter()
        .any(|p| p.starts_with(&solver_dir) && p.ends_with(".rs"))
    {
        return Err("no committed coordinate-solver Rust source".into());
    }
    for file in &files {
        let tracked = git(repo, &["ls-files", "--error-unmatch", "--", file])?;
        if tracked.trim() != file {
            return Err(format!("source not tracked: {file}"));
        }
    }
    let dirty = git(
        repo,
        &[
            "status",
            "--porcelain",
            "--untracked-files=all",
            "--",
            &format!("{STUDY}/PROTOCOL.md"),
            &format!("{STUDY}/runner"),
            &format!("{PARENT}/PROTOCOL.md"),
            &format!("{PARENT}/baseline"),
            &format!("{PARENT}/control/producer.rs"),
            &format!("{PARENT}/control/verifier.rs"),
            &solver_dir,
        ],
    )?;
    if !dirty.trim().is_empty() {
        return Err(format!("scientific source not frozen: {}", dirty.trim()));
    }
    let head = git(repo, &["rev-parse", "HEAD"])?.trim().to_owned();
    let mut hashes = BTreeMap::new();
    for file in files {
        hashes.insert(file.clone(), file_hash(&repo.join(file))?);
    }
    Ok((head, hashes))
}

fn write_new_json(path: &Path, value: &Value) -> Result<(), String> {
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .map_err(|e| format!("{}: {e}", path.display()))?;
    serde_json::to_writer_pretty(&mut file, value).map_err(|e| e.to_string())?;
    file.write_all(b"\n").map_err(|e| e.to_string())
}

fn write_checkpoint(path: &Path, value: &Value) -> Result<(), String> {
    let tmp = path.with_extension("tmp");
    let mut file = File::create(&tmp).map_err(|e| e.to_string())?;
    serde_json::to_writer_pretty(&mut file, value).map_err(|e| e.to_string())?;
    file.write_all(b"\n").map_err(|e| e.to_string())?;
    fs::rename(tmp, path).map_err(|e| e.to_string())
}

fn prefix_path(prefix: &Path, extension: &str) -> PathBuf {
    PathBuf::from(format!("{}.{}", prefix.display(), extension))
}

fn tv_ns(value: libc::timeval) -> u64 {
    let nanos = value.tv_sec as i128 * 1_000_000_000 + value.tv_usec as i128 * 1_000;
    u64::try_from(nanos).unwrap_or(u64::MAX)
}

fn external_call(command: &[String], prefix: &Path, deadline: u64) -> Result<Value, String> {
    let stdout_path = prefix_path(prefix, "stdout");
    let stderr_path = prefix_path(prefix, "stderr");
    let stdout = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&stdout_path)
        .map_err(|e| e.to_string())?;
    let stderr = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&stderr_path)
        .map_err(|e| e.to_string())?;
    let start = Instant::now();
    let mut cmd = Command::new(&command[0]);
    cmd.args(&command[1..])
        .stdout(Stdio::from(stdout))
        .stderr(Stdio::from(stderr))
        .env("RAYON_NUM_THREADS", "1")
        .env("OMP_NUM_THREADS", "1")
        .env("OPENBLAS_NUM_THREADS", "1")
        .env("RUST_TEST_THREADS", "1");
    unsafe {
        cmd.pre_exec(|| {
            let limit = libc::rlimit {
                rlim_cur: AS_LIMIT,
                rlim_max: AS_LIMIT,
            };
            if libc::setrlimit(libc::RLIMIT_AS, &limit) != 0 {
                return Err(std::io::Error::last_os_error());
            }
            if libc::setpgid(0, 0) != 0 {
                return Err(std::io::Error::last_os_error());
            }
            Ok(())
        });
    }
    let mut returncode: Option<i32> = None;
    let mut error: Option<String> = None;
    let mut timed_out = false;
    let mut usage: Option<libc::rusage> = None;
    match cmd.spawn() {
        Err(e) => error = Some(format!("spawn: {e}")),
        Ok(child) => {
            let pid = child.id() as i32;
            loop {
                let mut status = 0_i32;
                let mut one: libc::rusage = unsafe { std::mem::zeroed() };
                let waited = unsafe { libc::wait4(pid, &mut status, libc::WNOHANG, &mut one) };
                if waited == pid {
                    returncode = Some(if libc::WIFEXITED(status) {
                        libc::WEXITSTATUS(status)
                    } else if libc::WIFSIGNALED(status) {
                        -libc::WTERMSIG(status)
                    } else {
                        -255
                    });
                    usage = Some(one);
                    break;
                }
                if waited < 0 {
                    error = Some(format!("wait4: {}", std::io::Error::last_os_error()));
                    break;
                }
                if start.elapsed() >= Duration::from_secs(deadline) {
                    timed_out = true;
                    unsafe {
                        libc::kill(-pid, libc::SIGKILL);
                    }
                    let waited = unsafe { libc::wait4(pid, &mut status, 0, &mut one) };
                    if waited == pid {
                        returncode = Some(if libc::WIFSIGNALED(status) {
                            -libc::WTERMSIG(status)
                        } else if libc::WIFEXITED(status) {
                            libc::WEXITSTATUS(status)
                        } else {
                            -255
                        });
                        usage = Some(one);
                    } else {
                        error = Some(format!(
                            "wait4 after kill: {}",
                            std::io::Error::last_os_error()
                        ));
                    }
                    break;
                }
                thread::sleep(Duration::from_millis(20));
            }
        }
    }
    let record = json!({
        "schema":"m5-residue-chain-external-call/v1", "command":command,
        "deadline_seconds":deadline, "rlimit_as_bytes":AS_LIMIT,
        "thread_env":{"RAYON_NUM_THREADS":"1","OMP_NUM_THREADS":"1",
                      "OPENBLAS_NUM_THREADS":"1","RUST_TEST_THREADS":"1"},
        "wall_ns":u64::try_from(start.elapsed().as_nanos()).unwrap_or(u64::MAX),
        "returncode":returncode,
        "timed_out":timed_out, "error":error,
        "user_cpu_ns":usage.map(|u| tv_ns(u.ru_utime)),
        "system_cpu_ns":usage.map(|u| tv_ns(u.ru_stime)),
        "peak_rss_kib":usage.map(|u| u.ru_maxrss),
        "stdout_sha256":file_hash(&stdout_path)?, "stderr_sha256":file_hash(&stderr_path)?,
    });
    write_new_json(&prefix_path(prefix, "call.json"), &record)?;
    Ok(record)
}

fn add(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 + b as u128) % p as u128) as u64
}
fn sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}
fn mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}
fn pow(mut a: u64, mut n: u64, p: u64) -> u64 {
    let mut out = 1;
    while n > 0 {
        if n & 1 != 0 {
            out = mul(out, a, p);
        }
        n >>= 1;
        if n > 0 {
            a = mul(a, a, p);
        }
    }
    out
}
fn rhs(x: u64, p: u64) -> u64 {
    add(sub(mul(mul(x, x, p), x, p), mul(3, x, p), p), 40, p)
}
fn dickson(x: u64, b: u64, p: u64) -> u64 {
    let mut value = x;
    for _ in 0..b.trailing_zeros() {
        value = sub(mul(value, value, p), 2, p);
    }
    value
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Point {
    x: u64,
    y: u64,
}
#[derive(Clone, Copy)]
struct Jacob {
    x: u64,
    y: u64,
    z: u64,
}

fn jac_add(a: Option<Jacob>, b: Option<Jacob>, p: u64) -> Option<Jacob> {
    let (Some(a), Some(b)) = (a, b) else {
        return a.or(b);
    };
    let z1sq = mul(a.z, a.z, p);
    let z2sq = mul(b.z, b.z, p);
    let u1 = mul(a.x, z2sq, p);
    let u2 = mul(b.x, z1sq, p);
    let s1 = mul(mul(a.y, z2sq, p), b.z, p);
    let s2 = mul(mul(b.y, z1sq, p), a.z, p);
    if u1 == u2 {
        if s1 != s2 || a.y == 0 {
            return None;
        }
        let yy = mul(a.y, a.y, p);
        let m = sub(
            mul(3, mul(a.x, a.x, p), p),
            mul(3, mul(z1sq, z1sq, p), p),
            p,
        );
        let t = mul(4, mul(a.x, yy, p), p);
        let xx = sub(mul(m, m, p), mul(2, t, p), p);
        let yy2 = mul(yy, yy, p);
        let y3 = sub(mul(m, sub(t, xx, p), p), mul(8, yy2, p), p);
        return Some(Jacob {
            x: xx,
            y: y3,
            z: mul(2, mul(a.y, a.z, p), p),
        });
    }
    let h = sub(u2, u1, p);
    let d = sub(s2, s1, p);
    let h2 = mul(h, h, p);
    let h3 = mul(h2, h, p);
    let xx = sub(sub(mul(d, d, p), h3, p), mul(2, mul(u1, h2, p), p), p);
    let y3 = sub(mul(d, sub(mul(u1, h2, p), xx, p), p), mul(s1, h3, p), p);
    let z3 = mul(h, mul(a.z, b.z, p), p);
    Some(Jacob {
        x: xx,
        y: y3,
        z: z3,
    })
}

fn to_affine(j: Option<Jacob>, p: u64) -> Option<Point> {
    let j = j?;
    let zi = pow(j.z, p - 2, p);
    let z2 = mul(zi, zi, p);
    Some(Point {
        x: mul(j.x, z2, p),
        y: mul(j.y, mul(z2, zi, p), p),
    })
}

fn get_u64(value: &Value, key: &str) -> Result<u64, String> {
    value
        .get(key)
        .and_then(Value::as_u64)
        .ok_or_else(|| format!("missing {key} u64"))
}

fn get_str<'a>(value: &'a Value, key: &str) -> Result<&'a str, String> {
    value
        .get(key)
        .and_then(Value::as_str)
        .ok_or_else(|| format!("missing {key} string"))
}

fn require_points(raw: &Value, case: Case) -> Result<Vec<Point>, String> {
    let arr = raw.as_array().ok_or("witness points not an array")?;
    if arr.len() != 5 {
        return Err("witness must contain five points".into());
    }
    let mut points = Vec::with_capacity(5);
    let mut xs = BTreeSet::new();
    let mut sum = None;
    for raw_point in arr {
        let pair = raw_point.as_array().ok_or("point not pair array")?;
        if pair.len() != 2 {
            return Err("point is not an x/y pair".into());
        }
        let x = pair[0].as_u64().ok_or("noninteger witness x")?;
        let y = pair[1].as_u64().ok_or("noninteger witness y")?;
        if x >= case.p || y >= case.p {
            return Err("noncanonical witness point".into());
        }
        if mul(y, y, case.p) != rhs(x, case.p) || dickson(x, case.b, case.p) != 0 {
            return Err("witness point outside curve or Dickson base".into());
        }
        if !xs.insert(x) {
            return Err("witness repeats an x column".into());
        }
        points.push(Point { x, y });
        sum = jac_add(sum, Some(Jacob { x, y, z: 1 }), case.p);
    }
    if to_affine(sum, case.p)
        != Some(Point {
            x: case.r,
            y: case.s,
        })
    {
        return Err("witness group sum mismatch".into());
    }
    Ok(points)
}

fn poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut out = vec![0; a.len() + b.len() - 1];
    for (i, av) in a.iter().enumerate() {
        for (j, bv) in b.iter().enumerate() {
            out[i + j] = add(out[i + j], mul(*av, *bv, p), p);
        }
    }
    out
}

fn poly_mod(mut a: Vec<u64>, q: &[u64], p: u64) -> Vec<u64> {
    while a.len() >= q.len() {
        let leading = a.pop().unwrap_or(0);
        if leading != 0 {
            let offset = a.len() + 1 - q.len();
            for j in 0..q.len() - 1 {
                a[offset + j] = sub(a[offset + j], mul(leading, q[j], p), p);
            }
        }
    }
    a
}

fn require_section(witness: &Value, points: &[Point], case: Case) -> Result<(), String> {
    let values = witness
        .get("values")
        .and_then(Value::as_array)
        .ok_or("section values missing")?;
    let q_values = witness
        .get("q")
        .and_then(Value::as_array)
        .ok_or("quintic missing")?;
    if values.len() != 4 || q_values.len() != 6 {
        return Err("section/quintic length".into());
    }
    let mut vals = [0_u64; 4];
    for (i, value) in values.iter().enumerate() {
        vals[i] = value.as_u64().ok_or("noninteger section parameter")?;
        if vals[i] >= case.p {
            return Err("noncanonical section parameter".into());
        }
    }
    let mut q = [0_u64; 6];
    for (i, value) in q_values.iter().enumerate() {
        q[i] = value.as_u64().ok_or("noninteger quintic coefficient")?;
        if q[i] >= case.p {
            return Err("noncanonical quintic coefficient".into());
        }
    }
    if q[5] != 1 {
        return Err("nonmonic quintic".into());
    }
    let d = get_u64(witness, "d")?;
    let (bb, cc, u, v) = (vals[0], vals[1], vals[2], vals[3]);
    let p = case.p;
    let r2 = mul(case.r, case.r, p);
    let r3 = mul(r2, case.r, p);
    let urv = add(mul(u, case.r, p), v, p);
    let d_expected = sub(
        sub(sub(mul(case.s, urv, p), r3, p), mul(bb, r2, p), p),
        mul(cc, case.r, p),
        p,
    );
    if d != d_expected {
        return Err("section target normalization mismatch".into());
    }
    let a = [d, cc, bb, 1];
    let ycoef = [v, u];
    let f = [40, p - 3, 0, 1];
    let aa = poly_mul(&a, &a, p);
    let fb2 = poly_mul(&f, &poly_mul(&ycoef, &ycoef, p), p);
    let w: Vec<u64> = (0..aa.len())
        .map(|i| sub(aa[i], *fb2.get(i).unwrap_or(&0), p))
        .collect();
    let product = poly_mul(&[if case.r == 0 { 0 } else { p - case.r }, 1], &q, p);
    if w != product {
        return Err("section resultant/quintic mismatch".into());
    }
    let mut roots_q = vec![1_u64];
    for point in points {
        let x = point.x;
        let x2 = mul(x, x, p);
        let x3 = mul(x2, x, p);
        let ax = add(add(add(x3, mul(bb, x2, p), p), mul(cc, x, p), p), d, p);
        let denom = add(mul(u, x, p), v, p);
        if denom == 0 {
            return Err("section recovery denominator zero".into());
        }
        if add(ax, mul(denom, point.y, p), p) != 0 {
            return Err("point does not lie on supplied section".into());
        }
        roots_q = poly_mul(&roots_q, &[if x == 0 { 0 } else { p - x }, 1], p);
    }
    if roots_q != q {
        return Err("quintic does not have witness roots".into());
    }
    let mut rem = vec![0, 1];
    for _ in 0..case.b.trailing_zeros() {
        rem = poly_mod(poly_mul(&rem, &rem, p), &q, p);
        rem[0] = sub(rem[0], 2, p);
    }
    if rem.iter().any(|v| *v != 0) {
        return Err("Dickson quotient remainder nonzero".into());
    }
    Ok(())
}

fn expected_target(case: Case) -> Value {
    json!([case.r, case.s])
}

fn validate_public_case(case: Case) -> Result<(), String> {
    if case.r >= case.p || case.s >= case.p || !case.b.is_power_of_two() || case.b < 8 {
        return Err("public case outside canonical dyadic toy domain".into());
    }
    if mul(case.s, case.s, case.p) != rhs(case.r, case.p) {
        return Err("public target is off E40".into());
    }
    if dickson(case.r, case.b, case.p) == 0 {
        return Err("public target lies in the Dickson base".into());
    }
    let mut roots = 0_u64;
    let mut columns = 0_u64;
    for x in 0..case.p {
        if dickson(x, case.b, case.p) != 0 {
            continue;
        }
        roots += 1;
        let y2 = rhs(x, case.p);
        if y2 == 0 || pow(y2, (case.p - 1) / 2, case.p) == 1 {
            columns += 1;
        }
    }
    if roots != case.b || columns != case.columns {
        return Err(format!(
            "independent Dickson census mismatch: roots={roots} columns={columns}"
        ));
    }
    Ok(())
}

fn validate_baseline(data: &Value, case: Case) -> Result<(), String> {
    validate_public_case(case)?;
    if get_str(data, "schema")? != "m5-2plus3/v1"
        || get_u64(data, "p")? != case.p
        || get_u64(data, "B")? != case.b
        || data.get("target") != Some(&expected_target(case))
        || get_u64(data, "L")? != case.columns
        || get_u64(data, "dickson_roots")? != case.b
        || get_u64(data, "triple_entries")? != case.triples
        || get_u64(data, "pair_probes_full")? != case.pairs
    {
        return Err("baseline public input or table/probe census mismatch".into());
    }
    let expected_count = if case.expected == "relation" { 1 } else { 0 };
    if get_u64(data, "unique_witnesses")? != expected_count
        || get_str(data, "verdict")?
            != if expected_count == 1 {
                "solutions"
            } else {
                "miss"
            }
    {
        return Err("baseline verdict differs from frozen exact truth".into());
    }
    let first_probe = get_u64(data, "pair_probes_first")?;
    if first_probe == 0
        || first_probe > case.pairs
        || (expected_count == 0 && first_probe != case.pairs)
    {
        return Err("baseline first/full probe accounting mismatch".into());
    }
    if expected_count == 1 {
        require_points(
            data.get("first_witness")
                .ok_or("missing baseline first witness")?,
            case,
        )?;
    } else if data.get("first_witness") != Some(&Value::Null) {
        return Err("baseline miss includes a witness".into());
    }
    for phase in [
        "root_setup_ops",
        "triple_setup_ops",
        "query_first_ops",
        "query_full_ops",
    ] {
        let ops = data.get(phase).ok_or(format!("baseline {phase} absent"))?;
        for key in ["adds", "muls", "invs", "group_calls"] {
            get_u64(ops, key)?;
        }
    }
    Ok(())
}

fn validate_solver(data: &Value, id: &str, case: Case) -> Result<(String, Option<String>), String> {
    validate_public_case(case)?;
    if get_str(data, "schema")? != "m5-residue-chain-solver/v1"
        || get_str(data, "id")? != id
        || get_str(data, "source_sha256")? != embedded_solver_source_hash()
        || get_u64(data, "p")? != case.p
        || get_u64(data, "B")? != case.b
        || data.get("target") != Some(&expected_target(case))
    {
        return Err("solver receipt disagrees with public coordinate input".into());
    }
    let status = get_str(data, "status")?;
    if !["relation", "miss", "undetermined"].contains(&status) {
        return Err("unknown solver status".into());
    }
    let complete = data
        .get("complete")
        .and_then(Value::as_bool)
        .ok_or("missing complete flag")?;
    let witnesses = data
        .get("witnesses")
        .and_then(Value::as_array)
        .ok_or("solver witness list absent")?;
    let expected_state_blocks = case.b.trailing_zeros() as usize - 3;
    let expected_aux_values = 5 * expected_state_blocks;
    let mut valid = 0_usize;
    for witness in witnesses {
        let admitted = witness
            .get("valid")
            .and_then(Value::as_bool)
            .ok_or("witness missing valid flag")?;
        if admitted {
            if witness
                .get("polynomial_system_valid")
                .and_then(Value::as_bool)
                != Some(true)
            {
                return Err("admitted witness lacks successful polynomial replay".into());
            }
            let aux = witness
                .get("aux_values")
                .and_then(Value::as_array)
                .ok_or("admitted witness lacks auxiliary values")?;
            if aux.len() != expected_aux_values
                || aux
                    .iter()
                    .any(|value| value.as_u64().is_none_or(|x| x >= case.p))
            {
                return Err("admitted witness has malformed auxiliary state".into());
            }
            let points = require_points(
                witness.get("points").ok_or("valid witness lacks points")?,
                case,
            )?;
            require_section(witness, &points, case)?;
            valid += 1;
        }
    }
    if !complete || status == "undetermined" {
        let reason = data
            .get("censor_reason")
            .and_then(Value::as_str)
            .filter(|s| !s.is_empty())
            .unwrap_or("solver_incomplete");
        return Ok(("censored".into(), Some(reason.into())));
    }
    if !data.get("censor_reason").unwrap_or(&Value::Null).is_null()
        && data.get("censor_reason").and_then(Value::as_str) != Some("")
    {
        return Err("complete solver reports censor reason".into());
    }
    let construction = data
        .get("construction")
        .ok_or("complete solver lacks construction receipt")?;
    if get_u64(construction, "n_vars")? != (4 + expected_aux_values) as u64
        || get_u64(construction, "state_blocks")? != expected_state_blocks as u64
    {
        return Err("compact-system variable census mismatch".into());
    }
    if status != case.expected
        || (status == "relation" && valid == 0)
        || (status == "miss" && valid != 0)
    {
        return Err("solver verdict conflicts with exact toy truth or replay".into());
    }
    let preflight = data
        .get("f4_preflight")
        .ok_or("complete solver lacks F4 preflight")?;
    let preflight_inconsistent = preflight
        .get("inconsistent")
        .and_then(Value::as_bool)
        .ok_or("complete solver lacks F4 inconsistency flag")?;
    if preflight.get("timed_out").and_then(Value::as_bool) != Some(false)
        || preflight.get("resource_limit") != Some(&Value::Null)
    {
        return Err("complete solver has censored F4 preflight".into());
    }
    let solve = data
        .get("solve")
        .ok_or("complete solver lacks solve field")?;
    if status == "relation" {
        if preflight_inconsistent
            || solve.get("verdict").and_then(Value::as_str) != Some("solutions")
            || solve.get("timed_out").and_then(Value::as_bool) != Some(false)
        {
            return Err("complete relation lacks finished F4 solutions".into());
        }
    } else {
        if !witnesses.is_empty() {
            return Err("complete miss contains attempted witnesses".into());
        }
        if preflight_inconsistent {
            if !solve.is_null() {
                return Err("preflight inconsistency followed by a solve receipt".into());
            }
        } else if solve.get("verdict").and_then(Value::as_str) != Some("inconsistent")
            || solve.get("timed_out").and_then(Value::as_bool) != Some(false)
        {
            return Err("complete miss lacks finished F4 inconsistency".into());
        }
    }
    Ok(("complete".into(), None))
}

fn load_json(path: &Path) -> Result<Value, String> {
    let bytes = fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    serde_json::from_slice(&bytes).map_err(|e| format!("{}: {e}", path.display()))
}

fn load_baseline_line(path: &Path) -> Result<Value, String> {
    let text = fs::read_to_string(path).map_err(|e| e.to_string())?;
    let lines: Vec<_> = text.lines().collect();
    if lines.len() != 1 {
        return Err("baseline must emit one JSON line".into());
    }
    serde_json::from_str(lines[0]).map_err(|e| e.to_string())
}

fn call_ok(call: &Value) -> bool {
    call.get("returncode").and_then(Value::as_i64) == Some(0)
        && call.get("timed_out").and_then(Value::as_bool) == Some(false)
        && call.get("error") == Some(&Value::Null)
}

fn qualifier_call_finished(call: &Value) -> bool {
    matches!(call.get("returncode").and_then(Value::as_i64), Some(0 | 1))
        && call.get("timed_out").and_then(Value::as_bool) == Some(false)
        && call.get("error") == Some(&Value::Null)
}

fn gate_passed(rows: &[Value]) -> bool {
    rows.len() == 2
        && rows.iter().all(|row| {
            row.get("baseline_verified").and_then(Value::as_bool) == Some(true)
                && row.get("candidate_state").and_then(Value::as_str) == Some("complete")
                && row.get("candidate_reason").is_some_and(Value::is_null)
        })
}

fn qualifier_self_check() -> Result<(), String> {
    let case = CASES[0];
    let points = json!([
        [1294, 1614],
        [1594, 284],
        [2037, 1043],
        [6897, 3210],
        [7973, 3502]
    ]);
    let witness = json!({
        "valid":true, "values":[6050,2776,7992,5988], "d":8012,
        "q":[6379,7324,5307,2839,4778,1], "points":points,
        "polynomial_system_valid":true, "aux_values":[]
    });
    let valid_points = require_points(&points, case)?;
    require_section(&witness, &valid_points, case)?;
    let id = public_id(case);
    let solver = json!({
        "schema":"m5-residue-chain-solver/v1", "id":id, "p":case.p,
        "source_sha256":embedded_solver_source_hash(),
        "B":case.b, "target":[case.r,case.s], "status":"relation",
        "complete":true, "censor_reason":null, "witnesses":[witness],
        "construction":{"n_vars":4,"state_blocks":0},
        "f4_preflight":{"inconsistent":false,"timed_out":false,"resource_limit":null},
        "solve":{"verdict":"solutions","timed_out":false}
    });
    if validate_solver(&solver, &id, case)?.0 != "complete" {
        return Err("self-check planted candidate incomplete".into());
    }
    let baseline = json!({
        "schema":"m5-2plus3/v1", "p":case.p, "B":case.b,
        "target":[case.r,case.s], "L":case.columns, "dickson_roots":case.b,
        "triple_entries":case.triples, "pair_probes_full":case.pairs,
        "pair_probes_first":1, "unique_witnesses":1, "verdict":"solutions",
        "first_witness":points,
        "root_setup_ops":{"adds":0,"muls":0,"invs":0,"group_calls":0},
        "triple_setup_ops":{"adds":0,"muls":0,"invs":0,"group_calls":0},
        "query_first_ops":{"adds":0,"muls":0,"invs":0,"group_calls":0},
        "query_full_ops":{"adds":0,"muls":0,"invs":0,"group_calls":0}
    });
    validate_baseline(&baseline, case)?;
    let absent = CASES[1];
    let absent_id = public_id(absent);
    let absent_solver = json!({
        "schema":"m5-residue-chain-solver/v1", "id":absent_id, "p":absent.p,
        "source_sha256":embedded_solver_source_hash(),
        "B":absent.b, "target":[absent.r,absent.s], "status":"miss",
        "complete":true, "censor_reason":null, "witnesses":[],
        "construction":{"n_vars":4,"state_blocks":0},
        "f4_preflight":{"inconsistent":true,"timed_out":false,"resource_limit":null},
        "solve":null
    });
    if validate_solver(&absent_solver, &absent_id, absent)?.0 != "complete" {
        return Err("self-check absent solver incomplete".into());
    }
    let absent_baseline = json!({
        "schema":"m5-2plus3/v1", "p":absent.p, "B":absent.b,
        "target":[absent.r,absent.s], "L":absent.columns, "dickson_roots":absent.b,
        "triple_entries":absent.triples, "pair_probes_full":absent.pairs,
        "pair_probes_first":absent.pairs, "unique_witnesses":0,
        "verdict":"miss", "first_witness":null,
        "root_setup_ops":{"adds":0,"muls":0,"invs":0,"group_calls":0},
        "triple_setup_ops":{"adds":0,"muls":0,"invs":0,"group_calls":0},
        "query_first_ops":{"adds":0,"muls":0,"invs":0,"group_calls":0},
        "query_full_ops":{"adds":0,"muls":0,"invs":0,"group_calls":0}
    });
    validate_baseline(&absent_baseline, absent)?;
    let mut incomplete = absent_solver.clone();
    incomplete["status"] = json!("undetermined");
    incomplete["complete"] = json!(false);
    incomplete["censor_reason"] = json!("resource_limit");
    if validate_solver(&incomplete, &absent_id, absent)?
        != ("censored".to_owned(), Some("resource_limit".to_owned()))
    {
        return Err("self-check did not preserve incomplete censor".into());
    }
    let mut target_in_base = case;
    target_in_base.r = 1294;
    target_in_base.s = 1614;
    if validate_public_case(target_in_base).is_ok() {
        return Err("self-check failed to reject target-in-base mutation".into());
    }
    if serde_json::from_slice::<Value>(b"{").is_ok() {
        return Err("self-check failed to reject malformed JSON".into());
    }
    for (label, changed) in [
        ("source_hash", {
            let mut v = solver.clone();
            v["source_sha256"] = json!("00");
            v
        }),
        ("target", {
            let mut v = solver.clone();
            v["target"][0] = json!(case.r + 1);
            v
        }),
        ("point", {
            let mut v = solver.clone();
            v["witnesses"][0]["points"][0][0] = json!(1295);
            v
        }),
        ("duplicate_column", {
            let mut v = solver.clone();
            let duplicate = v["witnesses"][0]["points"][0].clone();
            v["witnesses"][0]["points"][1] = duplicate;
            v
        }),
        ("quintic", {
            let mut v = solver.clone();
            v["witnesses"][0]["q"][0] = json!(6380);
            v
        }),
        ("polynomial_replay", {
            let mut v = solver.clone();
            v["witnesses"][0]["polynomial_system_valid"] = json!(false);
            v
        }),
        ("auxiliary_length", {
            let mut v = solver.clone();
            v["witnesses"][0]["aux_values"] = json!([1]);
            v
        }),
        ("verdict", {
            let mut v = solver.clone();
            v["status"] = json!("miss");
            v
        }),
        ("relation_f4_verdict", {
            let mut v = solver.clone();
            v["solve"]["verdict"] = json!("inconsistent");
            v
        }),
        ("relation_f4_timeout", {
            let mut v = solver.clone();
            v["f4_preflight"]["timed_out"] = json!(true);
            v
        }),
    ] {
        if validate_solver(&changed, &id, case).is_ok() {
            return Err(format!("self-check failed to reject {label} mutation"));
        }
    }
    for (label, changed) in [
        ("miss_attempted_witness", {
            let mut v = absent_solver.clone();
            v["witnesses"] = json!([{"valid":false,"reason":"recovery_failed"}]);
            v
        }),
        ("miss_without_f4_inconsistency", {
            let mut v = absent_solver.clone();
            v["f4_preflight"]["inconsistent"] = json!(false);
            v
        }),
    ] {
        if validate_solver(&changed, &absent_id, absent).is_ok() {
            return Err(format!("self-check failed to reject {label} mutation"));
        }
    }
    println!(
        "QUALIFIER_SELF_CHECK_OK planted=1 absent=1 baseline=2 censor=1 mutations_rejected=14"
    );
    Ok(())
}

fn qualify_case(args: &[String]) -> Result<i32, String> {
    if args.len() != 9 {
        return Err("usage: --qualify-case LABEL QID BASELINE_CALL BASELINE_STDOUT CANDIDATE_CALL CANDIDATE_RECEIPT OUTPUT_JSON".into());
    }
    let case = CASES
        .iter()
        .copied()
        .find(|c| c.label == args[2])
        .ok_or("unknown frozen fixture label")?;
    if args[3] != public_id(case) {
        return Err("public ID mismatch".into());
    }
    let baseline_call = load_json(Path::new(&args[4]))?;
    let baseline_stdout = Path::new(&args[5]);
    let candidate_call = load_json(Path::new(&args[6]))?;
    let candidate_receipt = Path::new(&args[7]);
    let baseline_check = if call_ok(&baseline_call) {
        load_baseline_line(baseline_stdout).and_then(|v| validate_baseline(&v, case))
    } else {
        Err("baseline process incomplete".into())
    };
    let baseline_verified = baseline_check.is_ok();
    let baseline_reason = baseline_check.err();
    let (candidate_state, candidate_reason) = if !call_ok(&candidate_call) {
        (
            "censored".to_owned(),
            Some("candidate_process_failure".to_owned()),
        )
    } else if !candidate_receipt.is_file() {
        (
            "censored".to_owned(),
            Some("candidate_receipt_missing".to_owned()),
        )
    } else {
        match load_json(candidate_receipt).and_then(|v| validate_solver(&v, &args[3], case)) {
            Ok(pair) => pair,
            Err(e) => (
                "censored".into(),
                Some(format!("independent_replay_failure: {e}")),
            ),
        }
    };
    let outcome = json!({
        "schema":"m5-residue-chain-native-qualification/v1", "fixture_id":case.label,
        "public_input_id":args[3], "baseline_verified":baseline_verified,
        "baseline_reason":baseline_reason, "candidate_state":candidate_state,
        "candidate_reason":candidate_reason,
        "baseline_stdout_sha256":file_hash(baseline_stdout)?,
        "candidate_receipt_sha256":if candidate_receipt.is_file() {
            Some(file_hash(candidate_receipt)?) } else { None },
    });
    write_new_json(Path::new(&args[8]), &outcome)?;
    println!(
        "QUALIFIED {} baseline={} candidate={}",
        case.label, baseline_verified, candidate_state
    );
    Ok(
        if baseline_verified
            && !outcome["candidate_reason"]
                .as_str()
                .is_some_and(|s| s.starts_with("independent_replay_failure"))
        {
            0
        } else {
            1
        },
    )
}

fn copy_immutable_qualifier(output: &Path) -> Result<(PathBuf, String, String), String> {
    let executable = fs::canonicalize(std::env::current_exe().map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())?;
    let runner_hash = file_hash(&executable)?;
    let name_material = format!(
        "m5-residue-chain-qualifier/v1|{}|{}",
        output.display(),
        runner_hash
    );
    let name_hash = format!("{:x}", Sha256::digest(name_material.as_bytes()));
    let directory = PathBuf::from(format!(
        "/tmp/m5-residue-chain-qualifier-{}",
        &name_hash[..20]
    ));
    fs::create_dir(&directory)
        .map_err(|e| format!("qualifier directory {}: {e}", directory.display()))?;
    let copy = directory.join("qualifier");
    fs::copy(&executable, &copy).map_err(|e| format!("qualifier copy: {e}"))?;
    let mut permissions = fs::metadata(&copy)
        .map_err(|e| e.to_string())?
        .permissions();
    permissions.set_mode(0o555);
    fs::set_permissions(&copy, permissions).map_err(|e| e.to_string())?;
    let copy_hash = file_hash(&copy)?;
    if copy_hash != runner_hash {
        return Err("qualifier copy hash mismatch".into());
    }
    Ok((copy, runner_hash, copy_hash))
}

fn run(args: &[String]) -> Result<i32, String> {
    if args.len() != 4 {
        return Err(
            "usage: m61-dickson-m5-residue-chain-runner SOLVER BASELINE NEW_OUTPUT_DIR".into(),
        );
    }
    let solver = fs::canonicalize(&args[1]).map_err(|e| format!("solver path: {e}"))?;
    let baseline = fs::canonicalize(&args[2]).map_err(|e| format!("baseline path: {e}"))?;
    let output = PathBuf::from(&args[3]);
    if output.exists() {
        return Err("output directory already exists".into());
    }
    let current = std::env::current_dir().map_err(|e| e.to_string())?;
    let repo = PathBuf::from(git(&current, &["rev-parse", "--show-toplevel"])?.trim());
    let (head, sources) = source_custody(&repo)?;
    let solver_hash = file_hash(&solver)?;
    let baseline_hash = file_hash(&baseline)?;
    fs::create_dir_all(&output).map_err(|e| e.to_string())?;
    let output = fs::canonicalize(output).map_err(|e| e.to_string())?;
    let (qualifier, runner_hash, qualifier_hash) = copy_immutable_qualifier(&output)?;
    let build_manifest = json!({
        "schema":"m5-residue-chain-build/v1", "source_head":head,
        "source_sha256":sources, "candidate_sha256":solver_hash,
        "candidate_embedded_source_sha256":embedded_solver_source_hash(),
        "baseline_sha256":baseline_hash, "runner_executable_sha256":runner_hash,
        "qualifier_copy_sha256":qualifier_hash,
        "qualifier_copy_path":qualifier.display().to_string(),
        "note":"Build/source custody written before the scientific calls. The qualifier is a separate read-only run-scoped /tmp copy."
    });
    write_new_json(&output.join("build_manifest.json"), &build_manifest)?;
    let precall_cases: Vec<Value> = CASES
        .iter()
        .map(|case| {
            json!({
                "public_input_id":public_id(*case), "p":case.p,
                "B":case.b, "target":[case.r,case.s],
                "wall_cap_seconds":if case.b == 32 {180} else {120},
                "solver_budget_seconds":if case.b == 32 {178} else {118}
            })
        })
        .collect();
    let precall = json!({
        "schema":"m5-residue-chain-pre-call/v1", "source_head":head,
        "source_sha256":sources, "candidate_sha256":solver_hash,
        "candidate_embedded_source_sha256":embedded_solver_source_hash(),
        "baseline_sha256":baseline_hash, "rlimit_as_bytes":AS_LIMIT,
        "runner_executable_sha256":runner_hash,
        "qualifier_copy_sha256":qualifier_hash,
        "qualifier_copy_path":qualifier.display().to_string(),
        "thread_env":{"RAYON_NUM_THREADS":"1","OMP_NUM_THREADS":"1",
                      "OPENBLAS_NUM_THREADS":"1","RUST_TEST_THREADS":"1"},
        "cases":precall_cases,
        "note":"Immutable pre-call manifest. Fixture labels and expected truth are absent here and never reach the candidate command or output path."
    });
    write_new_json(&output.join("pre_call_manifest.json"), &precall)?;
    let qualifier_selfcheck_dir = output.join("qualifier").join("self_check");
    fs::create_dir_all(&qualifier_selfcheck_dir).map_err(|e| e.to_string())?;
    let selfcheck = external_call(
        &[qualifier.display().to_string(), "--self-check".into()],
        &qualifier_selfcheck_dir.join("process"),
        30,
    )?;
    if !call_ok(&selfcheck) {
        return Err("immutable qualifier self-check failed before panel".into());
    }
    let mut rows = Vec::<Value>::new();
    for (index, case) in CASES.iter().copied().enumerate() {
        if index > 0 && index % 2 == 0 && !gate_passed(&rows[index - 2..index]) {
            break;
        }
        let qid = public_id(case);
        let deadline = if case.b == 32 { 180 } else { 120 };
        let budget = deadline - 2;
        let candidate_dir = output.join("candidate").join(&qid);
        let baseline_dir = output.join("baseline").join(&qid);
        fs::create_dir_all(&candidate_dir).map_err(|e| e.to_string())?;
        fs::create_dir_all(&baseline_dir).map_err(|e| e.to_string())?;
        let candidate_receipt = candidate_dir.join("receipt.json");
        let solver_cmd = vec![
            solver.display().to_string(),
            qid.clone(),
            case.p.to_string(),
            case.b.to_string(),
            case.r.to_string(),
            case.s.to_string(),
            budget.to_string(),
            candidate_receipt.display().to_string(),
        ];
        let baseline_cmd = vec![
            baseline.display().to_string(),
            case.p.to_string(),
            case.b.to_string(),
            case.r.to_string(),
            case.s.to_string(),
        ];
        let order = if index % 2 == 0 {
            ["candidate", "baseline"]
        } else {
            ["baseline", "candidate"]
        };
        let mut calls = BTreeMap::<&str, Value>::new();
        for arm in order {
            let (command, prefix) = if arm == "candidate" {
                (&solver_cmd, candidate_dir.join("process"))
            } else {
                (&baseline_cmd, baseline_dir.join("process"))
            };
            calls.insert(arm, external_call(command, &prefix, deadline)?);
        }
        let baseline_call = &calls["baseline"];
        let candidate_call = &calls["candidate"];
        let baseline_stdout = baseline_dir.join("process.stdout");
        let baseline_call_path = prefix_path(&baseline_dir.join("process"), "call.json");
        let candidate_call_path = prefix_path(&candidate_dir.join("process"), "call.json");
        let qualifier_dir = output.join("qualifier").join(&qid);
        fs::create_dir_all(&qualifier_dir).map_err(|e| e.to_string())?;
        let qualifier_receipt = qualifier_dir.join("verification.json");
        if file_hash(&qualifier)? != qualifier_hash {
            return Err("read-only qualifier changed after pre-call hash".into());
        }
        let qualifier_cmd = vec![
            qualifier.display().to_string(),
            "--qualify-case".into(),
            case.label.into(),
            qid.clone(),
            baseline_call_path.display().to_string(),
            baseline_stdout.display().to_string(),
            candidate_call_path.display().to_string(),
            candidate_receipt.display().to_string(),
            qualifier_receipt.display().to_string(),
        ];
        let qualifier_call = external_call(&qualifier_cmd, &qualifier_dir.join("process"), 30)?;
        let qualification =
            if qualifier_call_finished(&qualifier_call) && qualifier_receipt.is_file() {
                let v = load_json(&qualifier_receipt)?;
                if get_str(&v, "schema")? != "m5-residue-chain-native-qualification/v1"
                    || get_str(&v, "fixture_id")? != case.label
                    || get_str(&v, "public_input_id")? != qid
                    || v["baseline_stdout_sha256"].as_str() != Some(&file_hash(&baseline_stdout)?)
                    || (candidate_receipt.is_file()
                        && v["candidate_receipt_sha256"].as_str()
                            != Some(&file_hash(&candidate_receipt)?))
                {
                    return Err(format!(
                        "qualifier receipt custody mismatch: {}",
                        case.label
                    ));
                }
                Some(v)
            } else {
                None
            };
        let baseline_verified = qualification
            .as_ref()
            .and_then(|v| v["baseline_verified"].as_bool())
            .unwrap_or(false);
        let baseline_reason = qualification
            .as_ref()
            .and_then(|v| v["baseline_reason"].as_str())
            .map(str::to_owned)
            .or_else(|| {
                if baseline_verified {
                    None
                } else {
                    Some("qualifier_process_or_receipt_failure".into())
                }
            });
        let candidate_state = qualification
            .as_ref()
            .and_then(|v| v["candidate_state"].as_str())
            .filter(|s| ["complete", "censored"].contains(s))
            .unwrap_or("censored")
            .to_owned();
        let candidate_reason = qualification
            .as_ref()
            .and_then(|v| v["candidate_reason"].as_str())
            .map(str::to_owned)
            .or_else(|| {
                if candidate_state == "complete" {
                    None
                } else {
                    Some("qualifier_process_or_receipt_failure".into())
                }
            });
        let receipt_rel = candidate_receipt
            .strip_prefix(&output)
            .unwrap_or(&candidate_receipt);
        let row = json!({
            "fixture_id":case.label, "public_input_id":qid, "p":case.p, "B":case.b,
            "gate":format!("G{}",index / 2),
            "target":[case.r,case.s], "expected_truth":case.expected,
            "wall_cap_seconds":deadline, "solver_budget_seconds":budget,
            "launch_order":order, "baseline_call":baseline_call,
            "baseline_stdout_sha256":file_hash(&baseline_stdout)?,
            "baseline_verified":baseline_verified, "baseline_reason":baseline_reason,
            "candidate_call":candidate_call,
            "candidate_receipt_path":if candidate_receipt.exists() {
                Some(receipt_rel.display().to_string()) } else { None },
            "candidate_receipt_sha256":if candidate_receipt.exists() {
                Some(file_hash(&candidate_receipt)?) } else { None },
            "candidate_state":candidate_state, "candidate_reason":candidate_reason,
            "qualifier_call":qualifier_call,
            "qualifier_receipt_path":if qualifier_receipt.is_file() {
                Some(qualifier_receipt.strip_prefix(&output).unwrap_or(&qualifier_receipt)
                     .display().to_string()) } else { None },
            "qualifier_receipt_sha256":if qualifier_receipt.is_file() {
                Some(file_hash(&qualifier_receipt)?) } else { None },
        });
        rows.push(row);
        write_checkpoint(
            &output.join("post_call_checkpoint.json"),
            &json!({"schema":"m5-residue-chain-post-call-checkpoint/v1","cases":rows}),
        )?;
        println!(
            "{}: baseline={} candidate={}",
            case.label,
            if baseline_verified { "ok" } else { "failed" },
            candidate_state
        );
    }
    let baseline_all = rows.iter().all(|r| r["baseline_verified"] == true);
    let censors = rows
        .iter()
        .filter(|r| r["candidate_state"] != "complete")
        .count();
    let rejected = rows
        .iter()
        .filter(|r| {
            r["candidate_reason"]
                .as_str()
                .is_some_and(|s| s.starts_with("independent_replay_failure"))
        })
        .count();
    let skipped = CASES.len() - rows.len();
    let stopped_after_gate = if skipped == 0 {
        None
    } else {
        Some(format!("G{}", rows.len() / 2 - 1))
    };
    let skipped_cases = CASES[rows.len()..]
        .iter()
        .enumerate()
        .map(|(offset, case)| {
            let absolute = rows.len() + offset;
            json!({
                "fixture_id":case.label,
                "public_input_id":public_id(*case),
                "p":case.p,
                "B":case.b,
                "target":[case.r,case.s],
                "gate":format!("G{}",absolute / 2),
                "reason":"previous_gate_not_complete"
            })
        })
        .collect::<Vec<_>>();
    let post_source = source_custody(&repo);
    let source_unchanged = post_source
        .as_ref()
        .is_ok_and(|(after_head, after_sources)| after_head == &head && after_sources == &sources);
    let post_solver_hash = file_hash(&solver).ok();
    let post_baseline_hash = file_hash(&baseline).ok();
    let post_runner_hash = file_hash(
        &fs::canonicalize(std::env::current_exe().map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?,
    )
    .ok();
    let post_qualifier_hash = file_hash(&qualifier).ok();
    let custody_ok = source_unchanged
        && post_solver_hash.as_ref() == Some(&solver_hash)
        && post_baseline_hash.as_ref() == Some(&baseline_hash)
        && post_runner_hash.as_ref() == Some(&runner_hash)
        && post_qualifier_hash.as_ref() == Some(&qualifier_hash);
    let custody = json!({
        "source_head_after":post_source.as_ref().ok().map(|(h,_)|h),
        "source_sha256_after":post_source.as_ref().ok().map(|(_,s)|s),
        "source_recheck_error":post_source.as_ref().err(),
        "source_unchanged":source_unchanged,
        "candidate_sha256_after":post_solver_hash,
        "baseline_sha256_after":post_baseline_hash,
        "runner_executable_sha256_after":post_runner_hash,
        "qualifier_copy_sha256_after":post_qualifier_hash,
        "all_unchanged":custody_ok,
    });
    let status = if !custody_ok {
        "invalid_post_call_custody"
    } else if !baseline_all {
        "invalid_baseline"
    } else if rejected > 0 {
        "candidate_replay_rejected"
    } else if censors > 0 || skipped > 0 {
        "verified_with_censors"
    } else {
        "verified"
    };
    let launched = rows.len();
    let summary = json!({
        "schema":"m5-residue-chain-paired-panel/v1", "source_head":head,
        "source_sha256":sources, "candidate_sha256":solver_hash,
        "baseline_sha256":baseline_hash,
        "runner_executable_sha256":runner_hash,
        "qualifier_copy_sha256":qualifier_hash,
        "qualifier_copy_path":qualifier.display().to_string(),
        "build_manifest_sha256":file_hash(&output.join("build_manifest.json"))?,
        "pre_call_manifest_sha256":file_hash(&output.join("pre_call_manifest.json"))?,
        "post_call_custody":custody,
        "qualifier_self_check_call":selfcheck,
        "runner_platform":{"os":std::env::consts::OS,"arch":std::env::consts::ARCH,
            "logical_cpus":thread::available_parallelism().map(|n|n.get()).ok()},
        "rlimit_as_bytes":AS_LIMIT, "cases":rows,
        "skipped_cases":skipped_cases,"stopped_after_gate":stopped_after_gate,
        "complete_coordinate_cases":launched-censors,
        "censored_coordinate_cases":censors,"skipped_coordinate_cases":skipped,
        "candidate_replay_rejections":rejected, "status":status,
        "raw_file_hashes":raw_file_hashes(&output)?,
        "cost_limit":"Candidate F4 row-reduction field_ops are partial; complete F4 work, rank, descent and matched rho remain unpriced unless separately measured."
    });
    write_new_json(&output.join("post_call_manifest.json"), &summary)?;
    println!(
        "{status}: {} paired cells, {censors} candidate censors, {skipped} gated skips",
        launched
    );
    Ok(if custody_ok && baseline_all && rejected == 0 {
        0
    } else {
        1
    })
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let result = match args.get(1).map(String::as_str) {
        Some("--self-check") if args.len() == 2 => qualifier_self_check().map(|_| 0),
        Some("--source-check") if args.len() == 2 => {
            let current = std::env::current_dir().map_err(|e| e.to_string());
            current.and_then(|current| {
                let repo = PathBuf::from(git(&current, &["rev-parse", "--show-toplevel"])?.trim());
                let (head, sources) = source_custody(&repo)?;
                println!("SOURCE_CHECK_OK head={head} files={}", sources.len());
                Ok(0)
            })
        }
        Some("--qualify-case") => qualify_case(&args),
        _ => run(&args),
    };
    match result {
        Ok(code) => std::process::exit(code),
        Err(e) => {
            eprintln!("m5-residue-chain-runner refused: {e}");
            std::process::exit(2);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn native_qualifier_replays_and_rejects_mutations() {
        qualifier_self_check().expect("fixed point/section control");
    }

    #[test]
    fn wait4_receipt_distinguishes_exit_and_wall_censor() {
        let dir = std::env::temp_dir().join(format!("m5-runner-developer-{}", std::process::id()));
        fs::create_dir(&dir).expect("unique test dir");
        let good = external_call(&["/bin/true".into()], &dir.join("good"), 2)
            .expect("successful child receipt");
        assert!(call_ok(&good));
        assert_eq!(good["rlimit_as_bytes"].as_u64(), Some(AS_LIMIT));
        let slow = external_call(&["/bin/sleep".into(), "2".into()], &dir.join("slow"), 1)
            .expect("capped child receipt");
        assert_eq!(slow["timed_out"].as_bool(), Some(true));
        assert_ne!(slow["returncode"].as_i64(), Some(0));
        fs::remove_dir_all(dir).expect("remove developer receipts");
    }

    #[test]
    fn qualifier_process_gate_rejects_timeout_signal_and_error() {
        for code in [0, 1] {
            assert!(qualifier_call_finished(&json!({
                "returncode":code,"timed_out":false,"error":null
            })));
        }
        for call in [
            json!({"returncode":0,"timed_out":true,"error":null}),
            json!({"returncode":-9,"timed_out":false,"error":null}),
            json!({"returncode":2,"timed_out":false,"error":null}),
            json!({"returncode":0,"timed_out":false,"error":"wait4 failed"}),
        ] {
            assert!(!qualifier_call_finished(&call));
        }
    }

    #[test]
    fn sequential_gate_requires_two_clean_qualified_cells() {
        let clean = json!({
            "baseline_verified":true,
            "candidate_state":"complete",
            "candidate_reason":null
        });
        assert!(gate_passed(&[clean.clone(), clean.clone()]));
        assert!(!gate_passed(&[clean.clone()]));
        for changed in [
            json!({"baseline_verified":false,"candidate_state":"complete","candidate_reason":null}),
            json!({"baseline_verified":true,"candidate_state":"censored","candidate_reason":"deadline"}),
            json!({"baseline_verified":true,"candidate_state":"complete","candidate_reason":"replay"}),
        ] {
            assert!(!gate_passed(&[clean.clone(), changed]));
        }
    }
}
