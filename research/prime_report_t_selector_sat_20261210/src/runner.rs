use crate::emitter::{
    blocking_assertion, emit_incremental_base, Backend, QueryStatistics, Rewrite,
};
use crate::ir::{homogeneous_matches, truth_pairs, ReportTSpec};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Write};
use std::path::Path;
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicI32, Ordering};
use std::thread;
use std::time::{Duration, Instant};

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct EnumerationResult {
    pub schema: String,
    pub spec_id: String,
    pub rewrite: Rewrite,
    pub left_size: usize,
    pub right_size: usize,
    pub backend: Backend,
    pub formula_sha256: String,
    pub query_statistics: QueryStatistics,
    pub solver_binary_sha256: String,
    pub models: Vec<(usize, usize)>,
    pub truth_pairs: usize,
    pub blocking_clauses: usize,
    pub verifier_replays: usize,
    pub truth_cells: usize,
    pub final_status: String,
    pub complete_exact_output: bool,
    pub solver_stderr: String,
    pub solver_stderr_sha256: String,
    pub formula_construction_ns: u64,
    pub model_replay_ns: u64,
    pub truth_scan_ns: u64,
    pub solver_process_wall_ns: u64,
    pub complete_runner_wall_ns: u64,
    pub resources: ResourceUsage,
    pub candidate_pair_enumerations: u64,
    pub pcc: String,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ResourceUsage {
    pub runner_user_ns: u64,
    pub runner_system_ns: u64,
    pub solver_children_user_ns: u64,
    pub solver_children_system_ns: u64,
    pub runner_max_rss_kib: u64,
    pub solver_children_max_rss_kib: u64,
    pub charged_rss_upper_bound_kib: u64,
}

static ACTIVE_SOLVER_PID: AtomicI32 = AtomicI32::new(0);

pub fn enumerate_models(
    spec: &ReportTSpec,
    rewrite: Rewrite,
    cvc5: &Path,
) -> Result<EnumerationResult, String> {
    let complete_start = Instant::now();
    install_sigterm_forwarder()?;
    let initial_self_usage = rusage(libc::RUSAGE_SELF)?;
    let initial_children_usage = rusage(libc::RUSAGE_CHILDREN)?;
    spec.validate()?;
    let formula_start = Instant::now();
    let emitted = emit_incremental_base(spec, rewrite)?;
    let formula_construction_ns = elapsed_ns(formula_start.elapsed());
    let solver_binary_sha256 = hash_file(cvc5)?;
    let solver_process_start = Instant::now();
    let mut command = Command::new(cvc5);
    command
        .arg("--lang=smt2")
        .arg("--incremental")
        .arg("--stats")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    match rewrite.backend {
        Backend::QfffGb => {
            command.arg("--ff-solver=gb");
        }
        Backend::QfffSplit => {
            command.arg("--ff-solver=split");
        }
        Backend::QfbvMersenneCadical => {
            command.arg("--bv-solver=bitblast");
        }
    }
    let mut child = command
        .spawn()
        .map_err(|error| format!("spawn {}: {error}", cvc5.display()))?;
    let solver_pid: i32 = child
        .id()
        .try_into()
        .map_err(|_| "cvc5 PID does not fit in a signed process identifier")?;
    ACTIVE_SOLVER_PID.store(solver_pid, Ordering::SeqCst);
    let stderr = child.stderr.take().ok_or("cvc5 stderr pipe missing")?;
    let stderr_reader = thread::spawn(move || {
        let mut bytes = Vec::new();
        let mut reader = BufReader::new(stderr);
        reader.read_to_end(&mut bytes).map(|_| bytes)
    });
    let mut stdin = child.stdin.take().ok_or("cvc5 stdin pipe missing")?;
    let stdout = child.stdout.take().ok_or("cvc5 stdout pipe missing")?;
    let mut stdout = BufReader::new(stdout);
    let maximum_models = spec
        .left
        .len()
        .checked_mul(spec.right.len())
        .and_then(|value| value.checked_add(1))
        .ok_or("model bound overflow")?;
    let mut model_replay_ns = 0_u64;
    let mut interaction = (|| -> Result<(BTreeSet<(usize, usize)>, String), String> {
        writeln!(stdin, "{}", emitted.text).map_err(|error| error.to_string())?;
        stdin.flush().map_err(|error| error.to_string())?;
        let mut models = BTreeSet::new();
        loop {
            writeln!(stdin, "(check-sat)").map_err(|error| error.to_string())?;
            stdin.flush().map_err(|error| error.to_string())?;
            let status = read_nonempty_line(&mut stdout)?;
            match status.as_str() {
                "sat" => {
                    writeln!(stdin, "(get-value ({}))", emitted.model_names.join(" "))
                        .map_err(|error| error.to_string())?;
                    stdin.flush().map_err(|error| error.to_string())?;
                    let model_text = read_sexpression(&mut stdout)?;
                    let (left, right) = parse_indices(
                        &model_text,
                        spec.left_index_bits(),
                        spec.right_index_bits(),
                    )?;
                    if left >= spec.left.len() || right >= spec.right.len() {
                        return Err(format!(
                            "solver returned out-of-range model ({left},{right})"
                        ));
                    }
                    let replay_start = Instant::now();
                    let valid = homogeneous_matches(
                        &spec.curve,
                        spec.dickson_degree,
                        spec.left[left].point,
                        spec.right[right].point,
                    );
                    model_replay_ns =
                        model_replay_ns.saturating_add(elapsed_ns(replay_start.elapsed()));
                    if !valid {
                        return Err(format!("solver returned false model ({left},{right})"));
                    }
                    if !models.insert((left, right)) {
                        return Err(format!("solver repeated blocked model ({left},{right})"));
                    }
                    if models.len() >= maximum_models {
                        return Err("solver exceeded the complete assignment bound".into());
                    }
                    writeln!(stdin, "{}", blocking_assertion(spec, left, right)?)
                        .map_err(|error| error.to_string())?;
                    stdin.flush().map_err(|error| error.to_string())?;
                }
                "unsat" | "unknown" => return Ok((models, status)),
                other => return Err(format!("unexpected cvc5 status line {other:?}")),
            }
        }
    })();
    if interaction.is_ok() {
        if let Err(error) = writeln!(stdin, "(exit)") {
            interaction = Err(format!("write cvc5 exit: {error}"));
        }
    }
    if interaction.is_err() {
        let _ = child.kill();
    }
    drop(stdin);
    drop(stdout);
    let exit = child
        .wait()
        .map_err(|error| format!("wait for cvc5: {error}"))?;
    ACTIVE_SOLVER_PID.store(0, Ordering::SeqCst);
    let solver_process_wall_ns = elapsed_ns(solver_process_start.elapsed());
    let stderr_bytes = stderr_reader
        .join()
        .map_err(|_| "cvc5 stderr reader panicked")?
        .map_err(|error| format!("read cvc5 stderr: {error}"))?;
    if let Err(error) = &interaction {
        return Err(format!(
            "{error}; cvc5 stderr: {}",
            String::from_utf8_lossy(&stderr_bytes)
        ));
    }
    if !exit.success() {
        return Err(format!(
            "cvc5 exited {exit}; stderr: {}",
            String::from_utf8_lossy(&stderr_bytes)
        ));
    }
    let (models, final_status) = interaction.unwrap();
    let truth_start = Instant::now();
    let truth = truth_pairs(spec)?;
    let truth_scan_ns = elapsed_ns(truth_start.elapsed());
    let model_vector = models.into_iter().collect::<Vec<_>>();
    let complete_exact_output = final_status == "unsat" && model_vector == truth;
    let solver_stderr = String::from_utf8(stderr_bytes)
        .map_err(|error| format!("cvc5 stderr is not UTF-8: {error}"))?;
    let solver_stderr_sha256 = format!("{:x}", Sha256::digest(solver_stderr.as_bytes()));
    let truth_cells = spec
        .left
        .len()
        .checked_mul(spec.right.len())
        .ok_or("truth-cell count overflow")?;
    let final_self_usage = rusage(libc::RUSAGE_SELF)?;
    let final_children_usage = rusage(libc::RUSAGE_CHILDREN)?;
    let runner_max_rss_kib = final_self_usage.maximum_rss_kib;
    let solver_children_max_rss_kib = final_children_usage.maximum_rss_kib;
    let resources = ResourceUsage {
        runner_user_ns: final_self_usage
            .user_ns
            .saturating_sub(initial_self_usage.user_ns),
        runner_system_ns: final_self_usage
            .system_ns
            .saturating_sub(initial_self_usage.system_ns),
        solver_children_user_ns: final_children_usage
            .user_ns
            .saturating_sub(initial_children_usage.user_ns),
        solver_children_system_ns: final_children_usage
            .system_ns
            .saturating_sub(initial_children_usage.system_ns),
        runner_max_rss_kib,
        solver_children_max_rss_kib,
        charged_rss_upper_bound_kib: runner_max_rss_kib.saturating_add(solver_children_max_rss_kib),
    };
    Ok(EnumerationResult {
        schema: "prime.report-t-selector-enumeration/v2".into(),
        spec_id: spec.id.clone(),
        rewrite,
        left_size: spec.left.len(),
        right_size: spec.right.len(),
        backend: rewrite.backend,
        formula_sha256: emitted.statistics.formula_sha256.clone(),
        query_statistics: emitted.statistics,
        solver_binary_sha256,
        blocking_clauses: model_vector.len(),
        verifier_replays: model_vector.len(),
        truth_cells,
        models: model_vector,
        truth_pairs: truth.len(),
        final_status,
        complete_exact_output,
        solver_stderr,
        solver_stderr_sha256,
        formula_construction_ns,
        model_replay_ns,
        truth_scan_ns,
        solver_process_wall_ns,
        complete_runner_wall_ns: elapsed_ns(complete_start.elapsed()),
        resources,
        candidate_pair_enumerations: 0,
        pcc: "unverified".into(),
    })
}

extern "C" fn forward_sigterm_to_solver(_signal: libc::c_int) {
    let pid = ACTIVE_SOLVER_PID.load(Ordering::SeqCst);
    if pid > 0 {
        // SAFETY: `kill` is async-signal-safe and the positive PID was read
        // atomically from the active child set immediately after `spawn`.
        unsafe {
            libc::kill(pid, libc::SIGTERM);
        }
    }
}

fn install_sigterm_forwarder() -> Result<(), String> {
    // SAFETY: every field is initialized before `sigaction` reads the value.
    let mut action = unsafe { std::mem::zeroed::<libc::sigaction>() };
    action.sa_sigaction = forward_sigterm_to_solver as *const () as libc::sighandler_t;
    action.sa_flags = 0;
    // SAFETY: `sa_mask` points to valid writable storage in `action`.
    if unsafe { libc::sigemptyset(&mut action.sa_mask) } != 0 {
        return Err(format!(
            "sigemptyset failed: {}",
            std::io::Error::last_os_error()
        ));
    }
    // SAFETY: `action` is fully initialized, and no previous action is read.
    if unsafe { libc::sigaction(libc::SIGTERM, &action, std::ptr::null_mut()) } != 0 {
        return Err(format!(
            "install SIGTERM forwarder: {}",
            std::io::Error::last_os_error()
        ));
    }
    Ok(())
}

#[derive(Clone, Copy)]
struct ResourceSnapshot {
    user_ns: u64,
    system_ns: u64,
    maximum_rss_kib: u64,
}

fn rusage(who: libc::c_int) -> Result<ResourceSnapshot, String> {
    let mut usage = std::mem::MaybeUninit::<libc::rusage>::uninit();
    // SAFETY: `getrusage` initializes the pointed-to `rusage` on a zero return,
    // and `usage` is not read on the error path.
    let status = unsafe { libc::getrusage(who, usage.as_mut_ptr()) };
    if status != 0 {
        return Err(format!(
            "getrusage({who}) failed: {}",
            std::io::Error::last_os_error()
        ));
    }
    // SAFETY: the successful call above initialized every field of `usage`.
    let usage = unsafe { usage.assume_init() };
    Ok(ResourceSnapshot {
        user_ns: timeval_ns(usage.ru_utime)?,
        system_ns: timeval_ns(usage.ru_stime)?,
        maximum_rss_kib: usage
            .ru_maxrss
            .try_into()
            .map_err(|_| "getrusage returned a negative maximum RSS")?,
    })
}

fn timeval_ns(value: libc::timeval) -> Result<u64, String> {
    let seconds: u64 = value
        .tv_sec
        .try_into()
        .map_err(|_| "getrusage returned negative seconds")?;
    let microseconds: u64 = value
        .tv_usec
        .try_into()
        .map_err(|_| "getrusage returned negative microseconds")?;
    seconds
        .checked_mul(1_000_000_000)
        .and_then(|result| result.checked_add(microseconds.saturating_mul(1_000)))
        .ok_or_else(|| "getrusage nanoseconds overflow".into())
}

fn hash_file(path: &Path) -> Result<String, String> {
    let file = File::open(path).map_err(|error| format!("open {}: {error}", path.display()))?;
    let mut reader = BufReader::new(file);
    let mut digest = Sha256::new();
    let mut buffer = [0_u8; 64 * 1024];
    loop {
        let count = reader
            .read(&mut buffer)
            .map_err(|error| format!("hash {}: {error}", path.display()))?;
        if count == 0 {
            break;
        }
        digest.update(&buffer[..count]);
    }
    Ok(format!("{:x}", digest.finalize()))
}

fn elapsed_ns(duration: Duration) -> u64 {
    duration.as_nanos().try_into().unwrap_or(u64::MAX)
}

fn read_nonempty_line(reader: &mut impl BufRead) -> Result<String, String> {
    loop {
        let mut line = String::new();
        let bytes = reader
            .read_line(&mut line)
            .map_err(|error| format!("read cvc5 stdout: {error}"))?;
        if bytes == 0 {
            return Err("unexpected EOF from cvc5".into());
        }
        let line = line.trim();
        if !line.is_empty() {
            return Ok(line.to_owned());
        }
    }
}

fn read_sexpression(reader: &mut impl BufRead) -> Result<String, String> {
    let mut result = String::new();
    let mut balance = 0_i64;
    let mut started = false;
    loop {
        let line = read_nonempty_line(reader)?;
        for byte in line.bytes() {
            match byte {
                b'(' => {
                    balance += 1;
                    started = true;
                }
                b')' => balance -= 1,
                _ => {}
            }
            if balance < 0 {
                return Err("malformed cvc5 S-expression".into());
            }
        }
        if !result.is_empty() {
            result.push(' ');
        }
        result.push_str(&line);
        if started && balance == 0 {
            return Ok(result);
        }
    }
}

fn parse_indices(
    text: &str,
    left_bits: usize,
    right_bits: usize,
) -> Result<(usize, usize), String> {
    let flattened = text.replace(['(', ')'], " ");
    let tokens = flattened.split_whitespace().collect::<Vec<_>>();
    if tokens.len() % 2 != 0 {
        return Err(format!("malformed Boolean model {text:?}"));
    }
    let values = tokens
        .as_chunks::<2>()
        .0
        .iter()
        .map(|pair| {
            let value = match pair[1] {
                "true" => true,
                "false" => false,
                other => return Err(format!("non-Boolean model value {other:?}")),
            };
            Ok((pair[0].to_owned(), value))
        })
        .collect::<Result<BTreeMap<_, _>, String>>()?;
    let decode = |prefix: &str, bits: usize| -> Result<usize, String> {
        let mut value = 0;
        for bit in 0..bits {
            let name = format!("{prefix}{bit}");
            if *values
                .get(&name)
                .ok_or_else(|| format!("model omits {name}"))?
            {
                value |= 1 << bit;
            }
        }
        Ok(value)
    };
    if values.len() != left_bits + right_bits {
        return Err("model contains an unexpected symbol".into());
    }
    Ok((decode("li", left_bits)?, decode("ri", right_bits)?))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn boolean_model_parser_is_total_on_expected_shape() {
        assert_eq!(
            parse_indices("((li0 true) (li1 false) (ri0 false) (ri1 true))", 2, 2).unwrap(),
            (1, 2)
        );
        assert!(parse_indices("((li0 maybe))", 1, 0).is_err());
        assert!(parse_indices("((li0 true) (extra false))", 1, 0).is_err());
    }
}
