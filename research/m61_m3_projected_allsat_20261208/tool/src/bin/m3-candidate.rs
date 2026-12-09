use cadical_sys::{CaDiCal, Status as CadicalStatus, Terminator};
use cryptominisat::{Lbool, Lit as CmsLit, Solver as CmsSolver};
use e40_m3_projected_allsat::{
    BooleanEncoding, EncodingStatistics, ForbiddenCounters, RelationSpec, SelectorWitness,
};
use serde::Serialize;
use sha2::{Digest, Sha256};
use std::collections::BTreeSet;
use std::fs;
use std::path::Path;
use std::time::{Duration, Instant};

const RESULT_SCHEMA: &str = "e40.m3-projected-allsat-result/v1";
const FORMULA_SCHEMA: &str = "e40.m3-projected-formula-manifest/v1";

fn sha256(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

fn read_relation(path: &Path) -> Result<(RelationSpec, Vec<u8>), String> {
    let bytes = fs::read(path).map_err(|error| format!("read {}: {error}", path.display()))?;
    let relation: RelationSpec =
        serde_json::from_slice(&bytes).map_err(|error| format!("parse relation: {error}"))?;
    relation.validate()?;
    Ok((relation, bytes))
}

fn write_json(path: &Path, value: &impl Serialize) -> Result<(), String> {
    let mut bytes = serde_json::to_vec_pretty(value).map_err(|error| error.to_string())?;
    bytes.push(b'\n');
    fs::write(path, bytes).map_err(|error| format!("write {}: {error}", path.display()))
}

fn process_cpu_ns() -> Result<u128, String> {
    let mut value = libc::timespec {
        tv_sec: 0,
        tv_nsec: 0,
    };
    if unsafe { libc::clock_gettime(libc::CLOCK_PROCESS_CPUTIME_ID, &mut value) } != 0 {
        return Err("clock_gettime(CLOCK_PROCESS_CPUTIME_ID) failed".into());
    }
    let seconds = u128::try_from(value.tv_sec).map_err(|_| "negative process CPU seconds")?;
    let nanos = u128::try_from(value.tv_nsec).map_err(|_| "negative process CPU nanos")?;
    Ok(seconds * 1_000_000_000 + nanos)
}

fn peak_rss_bytes() -> Option<u64> {
    let mut usage: libc::rusage = unsafe { std::mem::zeroed() };
    if unsafe { libc::getrusage(libc::RUSAGE_SELF, &mut usage) } != 0 {
        return None;
    }
    let raw = u64::try_from(usage.ru_maxrss).ok()?;
    #[cfg(target_os = "macos")]
    return Some(raw);
    #[cfg(not(target_os = "macos"))]
    raw.checked_mul(1024)
}

fn set_address_limit(bytes: u64) -> Result<(), String> {
    let limit = libc::rlimit {
        rlim_cur: bytes,
        rlim_max: bytes,
    };
    if unsafe { libc::setrlimit(libc::RLIMIT_AS, &limit) } != 0 {
        return Err(format!(
            "setrlimit(RLIMIT_AS={bytes}) failed: {}",
            std::io::Error::last_os_error()
        ));
    }
    Ok(())
}

#[derive(Serialize)]
struct FormulaManifest {
    schema: &'static str,
    case_id: String,
    relation_file_sha256: String,
    relation_canonical_sha256: String,
    formula_sha256: String,
    formula_bytes: usize,
    encoding: EncodingStatistics,
    forbidden: ForbiddenCounters,
    pcc: &'static str,
}

fn render(relation_path: &Path, formula_path: &Path, manifest_path: &Path) -> Result<(), String> {
    let (relation, relation_bytes) = read_relation(relation_path)?;
    let encoding = BooleanEncoding::from_relation(&relation)?;
    let formula = encoding.to_dimacs();
    encoding.verify_rendering(&formula, false)?;
    fs::write(formula_path, formula.as_bytes())
        .map_err(|error| format!("write {}: {error}", formula_path.display()))?;
    let relation_canonical_sha256 =
        sha256(&serde_json::to_vec(&relation).map_err(|error| error.to_string())?);
    let manifest = FormulaManifest {
        schema: FORMULA_SCHEMA,
        case_id: relation.case_id,
        relation_file_sha256: sha256(&relation_bytes),
        relation_canonical_sha256,
        formula_sha256: sha256(formula.as_bytes()),
        formula_bytes: formula.len(),
        encoding: encoding.statistics(),
        forbidden: ForbiddenCounters::default(),
        pcc: "unverified",
    };
    write_json(manifest_path, &manifest)
}

#[derive(Clone, Serialize)]
struct SolveStep {
    call: usize,
    status: &'static str,
    conflicts: i64,
    decisions: i64,
    propagations: i64,
    restarts: i64,
    wall_ns: u128,
}

#[derive(Serialize)]
struct ModelRecord {
    ordinal: usize,
    semantic_prefix: String,
    witness: SelectorWitness,
    blocker: Vec<i32>,
    blocker_literals: usize,
    circuit_replay: bool,
    affine_replay: bool,
}

#[derive(Default)]
struct SolverTotals {
    conflicts: i64,
    decisions: i64,
    propagations: i64,
    restarts: i64,
}

type AllSatRun = (
    &'static str,
    &'static str,
    String,
    Vec<ModelRecord>,
    Vec<SolveStep>,
    SolverTotals,
);

#[derive(Serialize)]
struct AllSatResult {
    schema: &'static str,
    case_id: String,
    backend: String,
    backend_version: String,
    status: &'static str,
    terminal_solver_status: &'static str,
    relation_file_sha256: String,
    formula_sha256: String,
    formula_bytes: usize,
    semantic_variable_ids: Vec<u32>,
    semantic_bits: usize,
    models: Vec<ModelRecord>,
    projected_models: usize,
    projected_duplicates: usize,
    blocking_clauses: usize,
    blocking_literals: usize,
    blocking_payload_bytes: usize,
    model_payload_bytes: usize,
    solve_calls: usize,
    conflicts: i64,
    decisions: i64,
    propagations: i64,
    restarts: i64,
    steps: Vec<SolveStep>,
    wall_ns: u128,
    process_cpu_ns: u128,
    peak_rss_bytes: Option<u64>,
    limit_seconds: u64,
    address_space_limit_bytes: u64,
    formula_output_limit_bytes: u64,
    encoding: EncodingStatistics,
    forbidden: ForbiddenCounters,
    pcc: &'static str,
}

fn verified_model(
    encoding: &BooleanEncoding,
    relation: &RelationSpec,
    assignment: &[bool],
    ordinal: usize,
) -> Result<ModelRecord, String> {
    let prefix = encoding.semantic_prefix_from_assignment(assignment)?;
    let witness = encoding.decode_semantic_prefix(relation, &prefix)?;
    let circuit_replay = encoding.evaluate_witness(&witness)?;
    let affine_replay = encoding.replay_witness(relation, &witness)?;
    if !circuit_replay || !affine_replay {
        return Err("decoded model failed required replay".into());
    }
    let blocker = encoding.projected_blocker_from_assignment(assignment)?;
    if blocker.len() != encoding.semantic_variable_ids().len() {
        return Err("projected blocker width mismatch".into());
    }
    Ok(ModelRecord {
        ordinal,
        semantic_prefix: prefix,
        witness,
        blocker_literals: blocker.len(),
        blocker,
        circuit_replay,
        affine_replay,
    })
}

struct Deadline {
    at: Instant,
}

impl Terminator for Deadline {
    fn terminated(&mut self) -> bool {
        Instant::now() >= self.at
    }
}

fn cadical_allsat(
    encoding: &BooleanEncoding,
    relation: &RelationSpec,
    deadline: Instant,
) -> Result<AllSatRun, String> {
    let clauses = encoding.ordinary_clauses()?;
    let mut solver = CaDiCal::new();
    solver.resize(i32::try_from(encoding.max_variable()).map_err(|_| "variable overflow")?);
    for clause in &clauses {
        for &literal in clause {
            solver.add(literal);
        }
        solver.add(0);
    }
    solver.connect_terminator(Deadline { at: deadline });
    let mut models = Vec::new();
    let mut steps = Vec::new();
    let mut prefixes = BTreeSet::new();
    let mut before = SolverTotals::default();
    let terminal;
    loop {
        let call_start = Instant::now();
        let status = solver.solve();
        let after = SolverTotals {
            conflicts: solver.get_statistic_value("conflicts"),
            decisions: solver.get_statistic_value("decisions"),
            propagations: solver.get_statistic_value("propagations"),
            restarts: solver.get_statistic_value("restarts"),
        };
        let label = match status {
            CadicalStatus::SATISFIABLE => "sat",
            CadicalStatus::UNSATISFIABLE => "unsat",
            CadicalStatus::UNKNOWN => "unknown",
        };
        steps.push(SolveStep {
            call: steps.len() + 1,
            status: label,
            conflicts: after.conflicts - before.conflicts,
            decisions: after.decisions - before.decisions,
            propagations: after.propagations - before.propagations,
            restarts: after.restarts - before.restarts,
            wall_ns: call_start.elapsed().as_nanos(),
        });
        before = after;
        match status {
            CadicalStatus::SATISFIABLE => {
                let mut assignment = vec![false; encoding.max_variable() as usize + 1];
                for id in encoding.semantic_variable_ids() {
                    assignment[id as usize] = solver.val(id as i32) > 0;
                }
                let model = verified_model(encoding, relation, &assignment, models.len() + 1)?;
                if !prefixes.insert(model.semantic_prefix.clone()) {
                    return Err("solver returned a duplicate projected model".into());
                }
                for &literal in &model.blocker {
                    solver.add(literal);
                }
                solver.add(0);
                models.push(model);
            }
            CadicalStatus::UNSATISFIABLE => {
                terminal = "unsat";
                break;
            }
            CadicalStatus::UNKNOWN => {
                terminal = "unknown";
                break;
            }
        }
    }
    let status = if terminal == "unsat" {
        "exhausted"
    } else {
        "unknown"
    };
    Ok((status, terminal, CaDiCal::version(), models, steps, before))
}

fn cms_literal(literal: i32) -> Result<CmsLit, String> {
    CmsLit::new(literal.unsigned_abs() - 1, literal < 0)
        .ok_or_else(|| format!("invalid CMS literal {literal}"))
}

fn cms_allsat(
    encoding: &BooleanEncoding,
    relation: &RelationSpec,
    seconds: u64,
) -> Result<AllSatRun, String> {
    let clauses = encoding.ordinary_clauses()?;
    let mut solver = CmsSolver::new();
    solver.set_num_threads(1);
    solver.new_vars(encoding.max_variable() as usize);
    for clause in &clauses {
        let converted = clause
            .iter()
            .copied()
            .map(cms_literal)
            .collect::<Result<Vec<_>, _>>()?;
        // A false return means the valid clause made the accumulated formula
        // inconsistent.  The next explicit solve must still return UNSAT;
        // never classify exhaustion from this insertion return alone.
        let _ = solver.add_clause(&converted);
    }
    solver.set_max_time(seconds as f64);
    let mut models = Vec::new();
    let mut steps = Vec::new();
    let mut prefixes = BTreeSet::new();
    let mut prior = SolverTotals::default();
    let terminal;
    loop {
        let call_start = Instant::now();
        let solve_status = solver.solve();
        let after = SolverTotals {
            conflicts: solver.sum_conflicts() as i64,
            decisions: solver.sum_decisions() as i64,
            propagations: solver.sum_propagations() as i64,
            restarts: 0,
        };
        let label = match solve_status {
            Lbool::True => "sat",
            Lbool::False => "unsat",
            Lbool::Undef => "unknown",
        };
        steps.push(SolveStep {
            call: steps.len() + 1,
            status: label,
            conflicts: after.conflicts - prior.conflicts,
            decisions: after.decisions - prior.decisions,
            propagations: after.propagations - prior.propagations,
            restarts: 0,
            wall_ns: call_start.elapsed().as_nanos(),
        });
        prior = after;
        match solve_status {
            Lbool::True => {
                let raw = solver.get_model();
                let mut assignment = vec![false; encoding.max_variable() as usize + 1];
                for id in encoding.semantic_variable_ids() {
                    assignment[id as usize] = match raw[(id - 1) as usize] {
                        Lbool::True => true,
                        Lbool::False => false,
                        Lbool::Undef => {
                            return Err(format!("semantic variable {id} is undefined in CMS model"))
                        }
                    };
                }
                let model = verified_model(encoding, relation, &assignment, models.len() + 1)?;
                if !prefixes.insert(model.semantic_prefix.clone()) {
                    return Err("solver returned a duplicate projected model".into());
                }
                let blocker = model
                    .blocker
                    .iter()
                    .copied()
                    .map(cms_literal)
                    .collect::<Result<Vec<_>, _>>()?;
                // As above, an immediate contradiction is confirmed by the
                // next solve call so every exhausted result has a terminal
                // UNSAT step in the transcript.
                let _ = solver.add_clause(&blocker);
                models.push(model);
            }
            Lbool::False => {
                terminal = "unsat";
                break;
            }
            Lbool::Undef => {
                terminal = "unknown";
                break;
            }
        }
    }
    let status = if terminal == "unsat" {
        "exhausted"
    } else {
        "unknown"
    };
    Ok((status, terminal, "5.8.0-rust1".into(), models, steps, prior))
}

fn solve(
    backend: &str,
    relation_path: &Path,
    formula_path: &Path,
    seconds: u64,
    output_path: &Path,
) -> Result<(), String> {
    const ADDRESS_LIMIT: u64 = 2_147_483_648;
    const FILE_LIMIT: u64 = 2_147_483_648;
    set_address_limit(ADDRESS_LIMIT)?;
    let started = Instant::now();
    let cpu_started = process_cpu_ns()?;
    let (relation, relation_bytes) = read_relation(relation_path)?;
    let formula = fs::read(formula_path)
        .map_err(|error| format!("read {}: {error}", formula_path.display()))?;
    if formula.len() as u64 > FILE_LIMIT {
        return Err("formula exceeds frozen file-size limit".into());
    }
    let formula_text = std::str::from_utf8(&formula).map_err(|_| "formula is not UTF-8")?;
    let encoding = BooleanEncoding::from_relation(&relation)?;
    encoding.verify_rendering(formula_text, false)?;
    let deadline = started + Duration::from_secs(seconds);
    let (status, terminal, version, models, steps, totals) = match backend {
        "cadical" => cadical_allsat(&encoding, &relation, deadline)?,
        "cms" => cms_allsat(&encoding, &relation, seconds)?,
        _ => return Err("backend must be cadical or cms".into()),
    };
    let blocking_literals = models
        .iter()
        .map(|model| model.blocker.len())
        .sum::<usize>();
    let blocking_payload_bytes = models
        .iter()
        .flat_map(|model| model.blocker.iter())
        .map(|literal| literal.to_string().len() + 1)
        .sum();
    let model_payload_bytes = models.iter().map(|model| model.semantic_prefix.len()).sum();
    let result = AllSatResult {
        schema: RESULT_SCHEMA,
        case_id: relation.case_id,
        backend: backend.into(),
        backend_version: version,
        status,
        terminal_solver_status: terminal,
        relation_file_sha256: sha256(&relation_bytes),
        formula_sha256: sha256(&formula),
        formula_bytes: formula.len(),
        semantic_variable_ids: encoding.semantic_variable_ids(),
        semantic_bits: encoding.semantic_variable_ids().len(),
        projected_models: models.len(),
        projected_duplicates: 0,
        blocking_clauses: models.len(),
        blocking_literals,
        blocking_payload_bytes,
        model_payload_bytes,
        solve_calls: steps.len(),
        conflicts: totals.conflicts,
        decisions: totals.decisions,
        propagations: totals.propagations,
        restarts: totals.restarts,
        models,
        steps,
        wall_ns: started.elapsed().as_nanos(),
        process_cpu_ns: process_cpu_ns()? - cpu_started,
        peak_rss_bytes: peak_rss_bytes(),
        limit_seconds: seconds,
        address_space_limit_bytes: ADDRESS_LIMIT,
        formula_output_limit_bytes: FILE_LIMIT,
        encoding: encoding.statistics(),
        forbidden: ForbiddenCounters::default(),
        pcc: "unverified",
    };
    write_json(output_path, &result)
}

fn usage() -> String {
    "usage:\n  m3-candidate render RELATION FORMULA MANIFEST\n  m3-candidate solve cadical|cms RELATION FORMULA SECONDS OUTPUT".into()
}

fn run() -> Result<(), String> {
    let args = std::env::args().collect::<Vec<_>>();
    match args.get(1).map(String::as_str) {
        Some("render") if args.len() == 5 => render(
            Path::new(&args[2]),
            Path::new(&args[3]),
            Path::new(&args[4]),
        ),
        Some("solve") if args.len() == 7 => solve(
            &args[2],
            Path::new(&args[3]),
            Path::new(&args[4]),
            args[5]
                .parse::<u64>()
                .map_err(|_| "SECONDS must be an integer")?,
            Path::new(&args[6]),
        ),
        _ => Err(usage()),
    }
}

fn main() {
    if let Err(error) = run() {
        eprintln!("m3-candidate: {error}");
        std::process::exit(2);
    }
}
