use crate::emitter::{blocking_assertion, emit_query, Backend, Encoding, QueryStatistics, Rewrite};
use crate::ir::{direct_support_matches, for_each_support, truth_supports, SparseJetQuery, ARITY};
use crate::linear::solve_rows;
use crate::system::{system_from_query, SparseSystem};
use prime31_selector_sat::Curve;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Write};
use std::os::unix::process::CommandExt;
use std::path::Path;
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicI32, Ordering};
use std::thread;
use std::time::{Duration, Instant};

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

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct RunLimits {
    pub wall_milliseconds: u64,
    pub virtual_memory_bytes: u64,
    pub solver_threads: usize,
}

impl RunLimits {
    pub const fn development() -> Self {
        Self {
            wall_milliseconds: 120_000,
            virtual_memory_bytes: 4 * 1024 * 1024 * 1024,
            solver_threads: 1,
        }
    }

    pub const fn heldout() -> Self {
        Self {
            wall_milliseconds: 300_000,
            ..Self::development()
        }
    }
}

#[derive(Clone, Debug, Default, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SolverCounters {
    pub conflicts: u64,
    pub decisions: u64,
    pub propagations: u64,
    pub finite_field_conflicts: u64,
    pub finite_field_gb_calls: u64,
    pub raw_numeric: BTreeMap<String, u64>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct EnumerationResult {
    pub schema: String,
    pub query_id: String,
    pub rewrite: Rewrite,
    pub base_size: usize,
    pub formula_sha256: String,
    pub query_statistics: QueryStatistics,
    pub solver_binary_sha256: String,
    pub limits: RunLimits,
    pub block_policy: String,
    pub models: Vec<[usize; ARITY]>,
    pub duplicate_support: Option<[usize; ARITY]>,
    pub truth_supports: usize,
    pub blocking_clauses: usize,
    pub verifier_replays: usize,
    pub final_status: String,
    pub censored: bool,
    pub censor_reason: Option<String>,
    pub complete_exact_output: bool,
    pub solver_stderr: String,
    pub solver_stderr_sha256: String,
    pub solver_counters: SolverCounters,
    pub formula_construction_ns: u64,
    pub model_replay_ns: u64,
    pub truth_scan_ns: u64,
    pub solver_process_wall_ns: u64,
    pub complete_runner_wall_ns: u64,
    pub resources: ResourceUsage,
    pub pcc: String,
}

static ACTIVE_SOLVER_PID: AtomicI32 = AtomicI32::new(0);

#[derive(Clone, Copy, Eq, PartialEq)]
enum BlockPolicy {
    Correct,
    RepeatFirstAfterSecond,
}

type InteractionOutcome = (String, Option<[usize; ARITY]>);

impl BlockPolicy {
    fn label(self) -> &'static str {
        match self {
            Self::Correct => "semantic-support",
            Self::RepeatFirstAfterSecond => "mutation-repeat-first-after-second",
        }
    }
}

pub fn enumerate_query(
    query: &SparseJetQuery,
    rewrite: Rewrite,
    cvc5: &Path,
    limits: RunLimits,
) -> Result<EnumerationResult, String> {
    query.validate()?;
    let system = system_from_query(query)?;
    enumerate(
        &system,
        rewrite,
        cvc5,
        limits,
        BlockPolicy::Correct,
        |support| direct_support_matches(query, support),
        || truth_supports(query),
    )
}

pub fn enumerate_random_system(
    system: &SparseSystem,
    rewrite: Rewrite,
    cvc5: &Path,
    limits: RunLimits,
) -> Result<EnumerationResult, String> {
    system.validate()?;
    let curve = Curve {
        p: system.p,
        a: 0,
        b: 1,
        order: None,
    };
    enumerate(
        system,
        rewrite,
        cvc5,
        limits,
        BlockPolicy::Correct,
        |support| {
            crate::ir::validate_support(system.rows.len(), support)?;
            let rows = std::array::from_fn(|position| system.rows[support[position]]);
            Ok(solve_rows(&curve, &rows, system.target)
                .is_some_and(|coefficients| coefficients.iter().all(|&value| value != 0)))
        },
        || native_system_supports(system),
    )
}

pub fn duplicate_block_control(
    query: &SparseJetQuery,
    rewrite: Rewrite,
    cvc5: &Path,
    limits: RunLimits,
) -> Result<EnumerationResult, String> {
    query.validate()?;
    let truth = truth_supports(query)?;
    if truth.len() != 2 {
        return Err("duplicate-block control requires exactly two true supports".into());
    }
    let system = system_from_query(query)?;
    let result = enumerate(
        &system,
        rewrite,
        cvc5,
        limits,
        BlockPolicy::RepeatFirstAfterSecond,
        |support| direct_support_matches(query, support),
        || Ok(truth),
    )?;
    if result.final_status != "duplicate-model" || result.duplicate_support.is_none() {
        return Err("mutated block policy did not expose a duplicate model".into());
    }
    Ok(result)
}

fn enumerate(
    system: &SparseSystem,
    rewrite: Rewrite,
    cvc5: &Path,
    limits: RunLimits,
    block_policy: BlockPolicy,
    replay: impl Fn(&[usize; ARITY]) -> Result<bool, String>,
    truth: impl FnOnce() -> Result<Vec<[usize; ARITY]>, String>,
) -> Result<EnumerationResult, String> {
    if limits.solver_threads != 1 {
        return Err("only the frozen one-thread solver configuration is supported".into());
    }
    let complete_start = Instant::now();
    install_sigterm_forwarder()?;
    let initial_self_usage = rusage(libc::RUSAGE_SELF)?;
    let initial_children_usage = rusage(libc::RUSAGE_CHILDREN)?;
    let formula_start = Instant::now();
    let emitted = emit_query(system, rewrite, &[])?;
    let formula_construction_ns = elapsed_ns(formula_start.elapsed());
    let solver_binary_sha256 = hash_file(cvc5)?;
    let solver_process_start = Instant::now();
    let mut command = Command::new(cvc5);
    command
        .arg("--lang=smt2")
        .arg("--incremental")
        .arg("--stats")
        .arg("--stats-internal")
        .arg(format!("--tlimit={}", limits.wall_milliseconds))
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
    let virtual_memory_bytes = limits.virtual_memory_bytes;
    // SAFETY: this closure runs in the child after fork and before exec. It
    // only invokes setrlimit with a fully initialized value.
    unsafe {
        command.pre_exec(move || {
            let limit = libc::rlimit {
                rlim_cur: virtual_memory_bytes,
                rlim_max: virtual_memory_bytes,
            };
            if libc::setrlimit(libc::RLIMIT_AS, &limit) != 0 {
                return Err(std::io::Error::last_os_error());
            }
            Ok(())
        });
    }
    let mut child = command
        .spawn()
        .map_err(|error| format!("spawn {}: {error}", cvc5.display()))?;
    let solver_pid: i32 = child
        .id()
        .try_into()
        .map_err(|_| "cvc5 PID does not fit in signed process identifier")?;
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
    let maximum_models = binomial(system.rows.len(), ARITY)
        .checked_add(1)
        .ok_or("model limit overflow")?;
    let mut model_replay_ns = 0_u64;
    let mut verifier_replays = 0_usize;
    let mut blocking_clauses = 0_usize;
    let mut models = BTreeSet::new();
    let mut first_support = None;
    let interaction = (|| -> Result<InteractionOutcome, String> {
        writeln!(stdin, "{}", emitted.text).map_err(|error| error.to_string())?;
        stdin.flush().map_err(|error| error.to_string())?;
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
                    let support = decode_support(
                        &model_text,
                        &emitted.model_names,
                        rewrite.encoding,
                        system.rows.len(),
                    )?;
                    let replay_start = Instant::now();
                    let valid = replay(&support)?;
                    verifier_replays += 1;
                    model_replay_ns =
                        model_replay_ns.saturating_add(elapsed_ns(replay_start.elapsed()));
                    if !valid {
                        return Err(format!("solver returned false support {support:?}"));
                    }
                    if models.contains(&support) {
                        if block_policy == BlockPolicy::RepeatFirstAfterSecond {
                            return Ok(("duplicate-model".into(), Some(support)));
                        }
                        return Err(format!("solver repeated blocked support {support:?}"));
                    }
                    models.insert(support);
                    first_support.get_or_insert(support);
                    if models.len() >= maximum_models {
                        return Err("solver exceeded complete support bound".into());
                    }
                    let support_to_block = if block_policy == BlockPolicy::RepeatFirstAfterSecond
                        && models.len() == 2
                    {
                        first_support.expect("first support is set after first model")
                    } else {
                        support
                    };
                    writeln!(
                        stdin,
                        "{}",
                        blocking_assertion(system.rows.len(), rewrite.encoding, &support_to_block,)?
                    )
                    .map_err(|error| error.to_string())?;
                    blocking_clauses += 1;
                    stdin.flush().map_err(|error| error.to_string())?;
                }
                "unsat" | "unknown" => return Ok((status, None)),
                other => return Err(format!("unexpected cvc5 status line {other:?}")),
            }
        }
    })();
    if interaction.is_err() {
        let _ = child.kill();
    } else {
        let _ = writeln!(stdin, "(exit)");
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
    let stderr_lossy = String::from_utf8_lossy(&stderr_bytes);
    let timeout_interrupted = stderr_lossy.contains("interrupted by timeout")
        || stderr_lossy.contains("interrupted by SIGTERM");
    let (final_status, duplicate_support) = match interaction {
        Ok(outcome) => outcome,
        Err(_) if timeout_interrupted => ("timeout".into(), None),
        Err(error) => return Err(format!("{error}; cvc5 stderr: {stderr_lossy}")),
    };
    if !exit.success() && !timeout_interrupted {
        return Err(format!("cvc5 exited {exit}; stderr: {}", stderr_lossy));
    }
    let truth_start = Instant::now();
    let truth = truth()?;
    let truth_scan_ns = elapsed_ns(truth_start.elapsed());
    let model_vector = models.into_iter().collect::<Vec<_>>();
    let complete_exact_output =
        final_status == "unsat" && duplicate_support.is_none() && model_vector == truth;
    let solver_stderr = String::from_utf8(stderr_bytes)
        .map_err(|error| format!("cvc5 stderr is not UTF-8: {error}"))?;
    let solver_stderr_sha256 = format!("{:x}", Sha256::digest(solver_stderr.as_bytes()));
    let solver_counters = parse_solver_counters(&solver_stderr);
    let censored = matches!(final_status.as_str(), "unknown" | "timeout");
    let censor_reason = censored.then(|| match final_status.as_str() {
        "timeout" => "solver-wall-limit".to_string(),
        _ => "solver-unknown".to_string(),
    });
    let final_self_usage = rusage(libc::RUSAGE_SELF)?;
    let final_children_usage = rusage(libc::RUSAGE_CHILDREN)?;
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
        runner_max_rss_kib: final_self_usage.maximum_rss_kib,
        solver_children_max_rss_kib: final_children_usage.maximum_rss_kib,
        charged_rss_upper_bound_kib: final_self_usage
            .maximum_rss_kib
            .saturating_add(final_children_usage.maximum_rss_kib),
    };
    Ok(EnumerationResult {
        schema: "prime.sixterm-sparse-jet-enumeration/v1".into(),
        query_id: system.id.clone(),
        rewrite,
        base_size: system.rows.len(),
        formula_sha256: emitted.statistics.formula_sha256.clone(),
        query_statistics: emitted.statistics,
        solver_binary_sha256,
        limits,
        block_policy: block_policy.label().into(),
        duplicate_support,
        blocking_clauses,
        verifier_replays,
        models: model_vector,
        truth_supports: truth.len(),
        final_status,
        censored,
        censor_reason,
        complete_exact_output,
        solver_stderr,
        solver_stderr_sha256,
        solver_counters,
        formula_construction_ns,
        model_replay_ns,
        truth_scan_ns,
        solver_process_wall_ns,
        complete_runner_wall_ns: elapsed_ns(complete_start.elapsed()),
        resources,
        pcc: "unverified".into(),
    })
}

fn parse_solver_counters(stderr: &str) -> SolverCounters {
    let mut counters = SolverCounters::default();
    for line in stderr.lines() {
        let Some((name, value)) = line.split_once(" = ") else {
            continue;
        };
        let numeric = if let Some(contents) = value
            .strip_prefix("{ ")
            .and_then(|value| value.strip_suffix(" }"))
        {
            contents
                .split(',')
                .filter_map(|entry| entry.rsplit_once(':'))
                .filter_map(|(_, count)| count.trim().parse::<u64>().ok())
                .sum()
        } else {
            value.parse::<u64>().unwrap_or(0)
        };
        if numeric == 0 {
            continue;
        }
        counters.raw_numeric.insert(name.to_string(), numeric);
        let lower = name.to_ascii_lowercase();
        if lower.contains("decision") {
            counters.decisions = counters.decisions.saturating_add(numeric);
        }
        if lower.contains("propagat") {
            counters.propagations = counters.propagations.saturating_add(numeric);
        }
        if lower.contains("conflict") {
            counters.conflicts = counters.conflicts.saturating_add(numeric);
        }
        if lower.contains("theory::ff") && lower.contains("conflict") {
            counters.finite_field_conflicts =
                counters.finite_field_conflicts.saturating_add(numeric);
        }
        if lower.contains("theory::ff") && lower.contains("gb") {
            counters.finite_field_gb_calls = counters.finite_field_gb_calls.saturating_add(numeric);
        }
    }
    counters
}

pub fn native_system_supports(system: &SparseSystem) -> Result<Vec<[usize; ARITY]>, String> {
    system.validate()?;
    let curve = Curve {
        p: system.p,
        a: 0,
        b: 1,
        order: None,
    };
    let mut result = Vec::new();
    for_each_support(system.rows.len(), |support| {
        let rows = std::array::from_fn(|position| system.rows[support[position]]);
        if solve_rows(&curve, &rows, system.target)
            .is_some_and(|coefficients| coefficients.iter().all(|&value| value != 0))
        {
            result.push(*support);
        }
    });
    Ok(result)
}

fn decode_support(
    text: &str,
    model_names: &[String],
    encoding: Encoding,
    size: usize,
) -> Result<[usize; ARITY], String> {
    let flattened = text.replace(['(', ')'], " ");
    let tokens = flattened.split_whitespace().collect::<Vec<_>>();
    if tokens.len() % 2 != 0 {
        return Err(format!("malformed Boolean model {text:?}"));
    }
    let mut values = BTreeMap::new();
    for pair in tokens.as_chunks::<2>().0 {
        let value = match pair[1] {
            "true" => true,
            "false" => false,
            other => return Err(format!("non-Boolean model value {other:?}")),
        };
        values.insert(pair[0], value);
    }
    for name in model_names {
        if !values.contains_key(name.as_str()) {
            return Err(format!("model omitted {name}"));
        }
    }
    let support = match encoding {
        Encoding::SupportMask => {
            let active = model_names
                .iter()
                .enumerate()
                .filter_map(|(index, name)| values[name.as_str()].then_some(index))
                .collect::<Vec<_>>();
            if active.len() != ARITY {
                return Err(format!("support mask has weight {}", active.len()));
            }
            active.try_into().map_err(|_| "support width mismatch")?
        }
        Encoding::OrderedSelectors => {
            let bits = crate::emitter::index_bits(size);
            if model_names.len() != ARITY * bits {
                return Err("ordered-selector model width mismatch".into());
            }
            std::array::from_fn(|slot| {
                (0..bits).fold(0_usize, |value, bit| {
                    value | (usize::from(values[model_names[slot * bits + bit].as_str()]) << bit)
                })
            })
        }
    };
    crate::ir::validate_support(size, &support)?;
    Ok(support)
}

fn read_nonempty_line(reader: &mut impl BufRead) -> Result<String, String> {
    loop {
        let mut line = String::new();
        let count = reader
            .read_line(&mut line)
            .map_err(|error| format!("read cvc5 stdout: {error}"))?;
        if count == 0 {
            return Err("unexpected EOF from cvc5".into());
        }
        let line = line.trim();
        if !line.is_empty() {
            return Ok(line.into());
        }
    }
}

fn read_sexpression(reader: &mut impl BufRead) -> Result<String, String> {
    let mut output = String::new();
    let mut depth = 0_i64;
    let mut started = false;
    loop {
        let line = read_nonempty_line(reader)?;
        for character in line.chars() {
            if character == '(' {
                depth += 1;
                started = true;
            } else if character == ')' {
                depth -= 1;
                if depth < 0 {
                    return Err("unbalanced cvc5 model".into());
                }
            }
        }
        if !output.is_empty() {
            output.push(' ');
        }
        output.push_str(&line);
        if started && depth == 0 {
            return Ok(output);
        }
    }
}

fn binomial(n: usize, k: usize) -> usize {
    let k = k.min(n.saturating_sub(k));
    (0..k).fold(1_usize, |value, index| value * (n - index) / (index + 1))
}

fn hash_file(path: &Path) -> Result<String, String> {
    let mut file = File::open(path).map_err(|error| format!("open {}: {error}", path.display()))?;
    let mut digest = Sha256::new();
    let mut buffer = [0_u8; 65_536];
    loop {
        let count = file
            .read(&mut buffer)
            .map_err(|error| format!("read {}: {error}", path.display()))?;
        if count == 0 {
            break;
        }
        digest.update(&buffer[..count]);
    }
    Ok(format!("{:x}", digest.finalize()))
}

#[derive(Clone, Copy)]
struct RUsage {
    user_ns: u64,
    system_ns: u64,
    maximum_rss_kib: u64,
}

fn rusage(who: libc::c_int) -> Result<RUsage, String> {
    let mut usage = std::mem::MaybeUninit::<libc::rusage>::uninit();
    // SAFETY: getrusage initializes the provided rusage object on success.
    let status = unsafe { libc::getrusage(who, usage.as_mut_ptr()) };
    if status != 0 {
        return Err(format!(
            "getrusage({who}) failed: {}",
            std::io::Error::last_os_error()
        ));
    }
    // SAFETY: the successful getrusage call initialized this object.
    let usage = unsafe { usage.assume_init() };
    Ok(RUsage {
        user_ns: timeval_ns(usage.ru_utime),
        system_ns: timeval_ns(usage.ru_stime),
        maximum_rss_kib: usage.ru_maxrss.max(0) as u64,
    })
}

fn timeval_ns(value: libc::timeval) -> u64 {
    (value.tv_sec.max(0) as u64)
        .saturating_mul(1_000_000_000)
        .saturating_add((value.tv_usec.max(0) as u64).saturating_mul(1_000))
}

fn elapsed_ns(duration: Duration) -> u64 {
    duration.as_nanos().try_into().unwrap_or(u64::MAX)
}

extern "C" fn forward_sigterm(_: libc::c_int) {
    let pid = ACTIVE_SOLVER_PID.load(Ordering::SeqCst);
    if pid > 0 {
        // SAFETY: kill is async-signal-safe; pid is the active child process.
        unsafe {
            libc::kill(pid, libc::SIGTERM);
        }
    }
}

fn install_sigterm_forwarder() -> Result<(), String> {
    // SAFETY: installing a process-wide SIGTERM handler is intentional for the
    // one-runner-per-process CLI. The handler only performs atomic load + kill.
    let previous = unsafe {
        libc::signal(
            libc::SIGTERM,
            forward_sigterm as *const () as libc::sighandler_t,
        )
    };
    if previous == libc::SIG_ERR {
        return Err(format!(
            "install SIGTERM handler: {}",
            std::io::Error::last_os_error()
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_both_semantic_model_shapes() {
        let names = (0..8).map(|index| format!("z{index}")).collect::<Vec<_>>();
        let text =
            "((z0 true) (z1 true) (z2 true) (z3 false) (z4 true) (z5 true) (z6 false) (z7 true))";
        assert_eq!(
            decode_support(text, &names, Encoding::SupportMask, 8).unwrap(),
            [0, 1, 2, 4, 5, 7]
        );

        let names = (0..ARITY)
            .flat_map(|slot| (0..3).map(move |bit| format!("s{slot}b{bit}")))
            .collect::<Vec<_>>();
        let values = [0_usize, 1, 2, 4, 5, 7];
        let text = format!(
            "({})",
            names
                .iter()
                .enumerate()
                .map(|(index, name)| {
                    let slot = index / 3;
                    let bit = index % 3;
                    format!(
                        "({name} {})",
                        if values[slot] >> bit & 1 == 1 {
                            "true"
                        } else {
                            "false"
                        }
                    )
                })
                .collect::<Vec<_>>()
                .join(" ")
        );
        assert_eq!(
            decode_support(&text, &names, Encoding::OrderedSelectors, 8).unwrap(),
            values
        );
    }

    #[test]
    fn parses_solver_counter_maps() {
        let stderr = "theory::ff::inferencesConflict = { FF_LEMMA: 27 }\n\
sat::decisions = 19\n\
sat::propagations = 31\n";
        let counters = parse_solver_counters(stderr);
        assert_eq!(counters.conflicts, 27);
        assert_eq!(counters.finite_field_conflicts, 27);
        assert_eq!(counters.decisions, 19);
        assert_eq!(counters.propagations, 31);
    }
}
