//! EXP-AMO-RH receipt replay tool (mechanism A5, frozen protocol
//! `experiments/EXP-AMO-RH-PROTOCOL.md`): the external independent verifier
//! of `exp-amo-rh/case/v1` records. This binary never calls the producer
//! driver: for every v2 record it, from the fixture alone,
//!
//! 1. regenerates the fixture from its generator spec (a3 via
//!    `prime_fast::find_a3_curve`; frozen fixtures from the recorded
//!    fields) and asserts equality with the recorded fixture fields;
//! 2. re-derives the target scalar and every base (A1/R1);
//! 3. re-runs the arm's solver on the re-derived bases with fresh ledgers
//!    and compares the verified tuple sets, ledger totals, counters,
//!    fallback completeness, gate verdicts and witness recomputation
//!    (`d` from the labels, `[d]G = Q`);
//! 4. rebuilds the pair tables and recomputes the digests (A2/R2) where the
//!    arm has them;
//! 5. verifies the signed inventory (A4/R6) when one is present.
//!
//! Exit code 0 only when every record verifies. v1 L2B records
//! (`exp-amo-l2b/cell/v1`, `exp-amo-l2b/rung/v1`) are read as "receipts
//! absent" (reported, not failed); any other unknown schema fails.
//!
//! No PCC claim, leaderboard row or speed claim is produced here.

use std::{
    collections::{BTreeMap, HashSet},
    fs,
    path::{Path, PathBuf},
    time::{Duration, Instant},
};

use clap::Parser;
use crypto_lib::cryptanalysis::{
    aps_hybrid::{hybrid_solve, HybridOutcome},
    aps_pair_root_join::{
        affine_oracle, affine_oracle_all, join_base, ladder_base_size, validate_fixture,
        CandidateOutcome, Fixture, GroupCtx, Ledger, LADDER_CAP,
    },
    aps_receipts::{
        pair_table_digest, verify_inventory, GeneratorSpec, RhCaseRecord, INVENTORY_FILE,
    },
    aps_rr_divisor::{DecodedRoot, RootClass},
    aps_rr_native::{native_solve_whole_v, solve_subset, FallbackEvent, NativeCounters},
    prime_fast::{find_a3_curve, inv_mod_u64, FastCurve, Pt},
};
use sha2::{Digest, Sha256};

#[derive(Parser)]
#[command(
    about = "EXP-AMO-RH receipt replay: independent verification of exp-amo-rh/case/v1 records"
)]
struct Args {
    /// Run directory containing the records (and optionally INVENTORY.json).
    dir: PathBuf,
}

const SCHEMA_CASE: &str = "exp-amo-rh/case/v1";
const SCHEMA_RUN_SUMMARY: &str = "exp-amo-rh/run-summary/v1";
const SCHEMA_L2B_CELL_V1: &str = "exp-amo-l2b/cell/v1";
const SCHEMA_L2B_RUNG_V1: &str = "exp-amo-l2b/rung/v1";

/// SHA-256 of the empty input: the RECORDS.sha256 self-entry convention
/// (v1 precedent `runs/rr-native-20261216-postaudit/RECORDS.sha256`).
const EMPTY_SHA256: &str = "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855";

/// Toy parity fixture ids (exhaustive hybrid records, s = 16).
const TOY_IDS: [&str; 3] = ["T101", "T211", "T1009"];

fn main() {
    let args = Args::parse();
    match replay(&args.dir) {
        Ok(true) => {}
        Ok(false) => std::process::exit(1),
        Err(e) => {
            eprintln!("replay error: {e}");
            std::process::exit(1);
        }
    }
}

/// The balanced 4-part profile (frozen convention): part p is the index
/// range `[p·s/4, (p+1)·s/4)`. Mirrors the receipts test helper and the
/// driver; s is a multiple of 4 (`ladder_base_size`, or the frozen toy s=16).
fn balanced_parts(s: usize) -> Vec<Vec<usize>> {
    let part = s / 4;
    (0..4)
        .map(|i| (i * part..(i + 1) * part).collect())
        .collect()
}

fn hex32(digest: &[u8; 32]) -> String {
    digest.iter().map(|b| format!("{b:02x}")).collect()
}

fn sha256_file(path: &Path) -> Result<String, String> {
    let bytes = fs::read(path).map_err(|e| format!("read {}: {e}", path.display()))?;
    Ok(hex32(&Sha256::digest(&bytes).into()))
}

/// Sorted base-index tuple: the parity comparisons are set equalities over
/// sorted idx tuples (frozen test convention).
fn norm_idx(mut idx: [usize; 4]) -> [usize; 4] {
    idx.sort();
    idx
}

fn idx_set_from_outcomes(
    outcomes: &[CandidateOutcome],
    informative_only: bool,
) -> HashSet<[usize; 4]> {
    outcomes
        .iter()
        .filter(|o| !informative_only || o.informative)
        .map(|o| norm_idx(o.idx))
        .collect()
}

fn replay(dir: &Path) -> Result<bool, String> {
    if !dir.is_dir() {
        return Err(format!("{} is not a directory", dir.display()));
    }

    // Collect the record files (every *.json except the inventory itself).
    let mut json_files: Vec<String> = Vec::new();
    for entry in fs::read_dir(dir).map_err(|e| e.to_string())? {
        let entry = entry.map_err(|e| e.to_string())?;
        let name = entry.file_name().to_string_lossy().to_string();
        if name.ends_with(".json") && name != INVENTORY_FILE {
            json_files.push(name);
        }
    }
    json_files.sort();

    let mut ok = true;

    // RECORDS.sha256 when present (v1 format: `<sha256>  ./path`, sorted,
    // self-entry = empty-input hash).
    match check_records_sha256(dir, &json_files) {
        Ok(Some(report)) => println!("{report}"),
        Ok(None) => println!("RECORDS.sha256: absent (not required; inventory governs)"),
        Err(e) => {
            println!("RECORDS.sha256: FAIL: {e}");
            ok = false;
        }
    }

    // Per-record verification.
    let mut case_records: Vec<(String, RhCaseRecord)> = Vec::new();
    let mut n_fail = 0;
    let mut n_skip = 0;
    for name in &json_files {
        let path = dir.join(name);
        let raw = match fs::read_to_string(&path) {
            Ok(r) => r,
            Err(e) => {
                println!("{name}: FAIL: read error: {e}");
                n_fail += 1;
                ok = false;
                continue;
            }
        };
        let value: serde_json::Value = match serde_json::from_str(&raw) {
            Ok(v) => v,
            Err(e) => {
                println!("{name}: FAIL: json parse: {e}");
                n_fail += 1;
                ok = false;
                continue;
            }
        };
        let schema = value
            .get("schema")
            .and_then(|v| v.as_str())
            .unwrap_or("<missing>")
            .to_string();
        match schema.as_str() {
            SCHEMA_CASE => match verify_case(&value) {
                Ok(rec) => {
                    println!("{name}: OK");
                    case_records.push((name.clone(), rec));
                }
                Err(reasons) => {
                    println!("{name}: FAIL: {}", reasons.join("; "));
                    n_fail += 1;
                    ok = false;
                }
            },
            SCHEMA_L2B_CELL_V1 | SCHEMA_L2B_RUNG_V1 => {
                println!(
                    "{name}: SKIP v1 record: receipts absent (governed by the L2B audit-response)"
                );
                n_skip += 1;
            }
            SCHEMA_RUN_SUMMARY => {
                println!("{name}: DESCRIBE run summary (descriptive; covered by RECORDS.sha256 and the inventory)");
            }
            other => {
                println!("{name}: FAIL: unknown schema {other}");
                n_fail += 1;
                ok = false;
            }
        }
    }

    // Fixture-level acceptance consistency + recomputation (R2 "gates").
    if let Err(e) = check_acceptance(&case_records) {
        println!("acceptance: FAIL: {e}");
        ok = false;
    }

    // Inventory when present (A4/R6).
    if dir.join(INVENTORY_FILE).exists() {
        match verify_inventory(dir) {
            Ok(errors) if errors.is_empty() => println!("INVENTORY.json: OK"),
            Ok(errors) => {
                println!("INVENTORY.json: FAIL: {}", errors.join("; "));
                ok = false;
            }
            Err(e) => {
                println!("INVENTORY.json: FAIL: {e}");
                ok = false;
            }
        }
    } else {
        println!("INVENTORY.json: absent (not required)");
    }

    println!(
        "RESULT: {} ({} verified, {} skipped, {} failed)",
        if ok { "PASS" } else { "FAIL" },
        case_records.len(),
        n_skip,
        n_fail
    );
    Ok(ok)
}

/// `RECORDS.sha256` verification. Returns `Ok(Some(report))` when the file
/// is present and correct, `Ok(None)` when absent; every mismatch fails.
fn check_records_sha256(dir: &Path, json_files: &[String]) -> Result<Option<String>, String> {
    let path = dir.join("RECORDS.sha256");
    if !path.exists() {
        return Ok(None);
    }
    let content = fs::read_to_string(&path).map_err(|e| format!("read RECORDS.sha256: {e}"))?;
    let mut listed: HashSet<String> = HashSet::new();
    let mut errors: Vec<String> = Vec::new();
    let mut n = 0;
    for line in content.lines().filter(|l| !l.trim().is_empty()) {
        let Some((sha, rel)) = line.split_once("  ") else {
            errors.push(format!("malformed line: {line}"));
            continue;
        };
        n += 1;
        let rel = rel.strip_prefix("./").unwrap_or(rel);
        if !rel.is_empty() {
            listed.insert(rel.to_string());
        }
        if rel == "RECORDS.sha256" {
            // self-entry: the empty-input hash by convention.
            if sha != EMPTY_SHA256 {
                errors.push("self-entry is not the empty-input hash".into());
            }
            continue;
        }
        let full = dir.join(rel);
        match sha256_file(&full) {
            Ok(actual) if actual == sha => {}
            Ok(actual) => errors.push(format!(
                "{rel}: sha256 mismatch (recorded {sha}, actual {actual})"
            )),
            Err(e) => errors.push(format!("{rel}: {e}")),
        }
    }
    // Every record json on disk must be listed.
    for name in json_files {
        if !listed.contains(name.as_str()) {
            errors.push(format!("{name}: present but not listed in RECORDS.sha256"));
        }
    }
    if !errors.is_empty() {
        return Err(errors.join("; "));
    }
    Ok(Some(format!("RECORDS.sha256: OK ({n} entries)")))
}

/// One v2 case record: full A1–A5 verification. Returns the parsed record
/// on success, or every failure reason collected during verification.
fn verify_case(value: &serde_json::Value) -> Result<RhCaseRecord, Vec<String>> {
    let rec: RhCaseRecord = serde_json::from_value(value.clone())
        .map_err(|e| vec![format!("record schema parse: {e}")])?;
    let mut errs: Vec<String> = Vec::new();

    // ── basic field consistency ──
    if rec.arm != "hybrid" && rec.arm != "join" && rec.arm != "native" {
        errs.push(format!("unknown arm {}", rec.arm));
    }
    if rec.replicate != rec.derived_streams.replicate {
        errs.push("replicate disagrees with derived_streams.replicate".into());
    }
    if rec.fixture.id != rec.derived_streams.fixture_id {
        errs.push("fixture id disagrees with derived_streams.fixture_id".into());
    }
    if rec.attempts_used == 0 {
        errs.push("attempts_used is 0".into());
    }
    if rec.per_attempt_ledgers.len() != rec.attempts_used as usize {
        errs.push(format!(
            "per_attempt_ledgers has {} entries, attempts_used = {}",
            rec.per_attempt_ledgers.len(),
            rec.attempts_used
        ));
    }
    if rec.costs.censored != rec.censored {
        errs.push("costs.censored disagrees with censored".into());
    }

    let is_toy = TOY_IDS.contains(&rec.fixture.id.as_str());
    let expected_attempts: u64 = if is_toy { 1 } else { LADDER_CAP };
    if rec.derived_streams.attempts.len() as u64 != expected_attempts {
        errs.push(format!(
            "derived_streams has {} attempts, expected {expected_attempts} ({} convention)",
            rec.derived_streams.attempts.len(),
            if is_toy { "toy" } else { "A3 ladder" }
        ));
    }
    if rec.derived_streams.base_size != rec.base_size {
        errs.push("derived_streams.base_size disagrees with base_size".into());
    }
    let expected_s = if is_toy {
        16
    } else {
        ladder_base_size(rec.fixture.r)
    };
    if rec.base_size != expected_s {
        errs.push(format!(
            "base_size {} != expected {expected_s}",
            rec.base_size
        ));
    }
    for (i, a) in rec.derived_streams.attempts.iter().enumerate() {
        if a.attempt != i as u32 {
            errs.push(format!("attempt stream {} is out of order", a.attempt));
            break;
        }
        if a.base_points.len() != rec.base_size as usize {
            errs.push(format!(
                "attempt {} has {} base points, base_size = {}",
                a.attempt,
                a.base_points.len(),
                rec.base_size
            ));
            break;
        }
    }
    if rec.censored && rec.arm != "native" {
        errs.push("censored record on a non-native arm".into());
    }
    if rec.censored && rec.found_informative {
        errs.push("censored record claims a verified informative relation".into());
    }
    // A censored native record legitimately stops before LADDER_CAP (the
    // 300 s wall budget cut the attempt short with the subsets completed).
    if !is_toy && !rec.found_informative && !rec.censored && rec.attempts_used as u64 != LADDER_CAP
    {
        errs.push("unfound A3 ladder record stopped before LADDER_CAP".into());
    }
    if is_toy && rec.attempts_used != 1 {
        errs.push("toy record must be the single exhaustive attempt".into());
    }
    match rec.arm.as_str() {
        "native" => {
            if rec.costs.budget_ms == 0 {
                errs.push("native record without a wall budget".into());
            }
            if rec.pair_workload.is_some() {
                errs.push("native record carries pair tables".into());
            }
        }
        "hybrid" | "join" => {
            if rec.costs.budget_ms != 0 {
                errs.push("hybrid/join record with a wall budget".into());
            }
        }
        _ => {}
    }

    // Cold-cost accounting: the recorded cold costs must equal the sum over
    // the recorded per-attempt ledgers.
    let (cf, cg): (u128, u128) = rec.per_attempt_ledgers.iter().fold((0, 0), |(a, b), l| {
        (
            a + l.total_field_ops() as u128,
            b + l.total_group_ops() as u128,
        )
    });
    if rec.costs.cold_field != cf || rec.costs.cold_group != cg || rec.costs.cold_total != cf + cg {
        errs.push(format!(
            "cold costs disagree with the per-attempt ledgers (recorded {}/{}/{}, recomputed {cf}/{cg}/{ct})",
            rec.costs.cold_field,
            rec.costs.cold_group,
            rec.costs.cold_total,
            cf = cf,
            cg = cg,
            ct = cf + cg
        ));
    }

    if !errs.is_empty() {
        return Err(errs);
    }

    // ── fixture regeneration (A5 step 1) ──
    let (curve, g) = match regenerate_fixture(&rec.fixture, &mut errs) {
        Ok(v) => v,
        Err(e) => {
            errs.push(e);
            return Err(errs);
        }
    };

    // ── target scalar and Q re-derivation ──
    let mut q_led = Ledger::default();
    let mut ctx = GroupCtx {
        f: &curve.f,
        a: curve.a,
        led: &mut q_led,
    };
    let q = match ctx.mul(g, rec.derived_streams.target_scalar) {
        Some(p) => p,
        None => return Err(vec!["target scalar multiplication returned infinity".into()]),
    };
    if curve.canonical(q) != rec.fixture.q_placeholder {
        errs.push("q_placeholder mismatch (re-derived [d]G differs)".into());
    }

    // ── stream re-derivation (A1/R1) ──
    let mut red_led = Ledger::default();
    match rec
        .derived_streams
        .verify_rederivation(&curve, g, q, &mut red_led)
    {
        Ok(mismatches) => {
            for m in mismatches {
                errs.push(format!("stream: {m}"));
            }
        }
        Err(e) => errs.push(format!("stream re-derivation: {e}")),
    }

    // ── arm re-runs on the recorded bases (A5 step 3) ──
    let parts = balanced_parts(rec.base_size as usize);
    let stop = !is_toy;
    let r = rec.fixture.r;
    let mut all_fb_events: Vec<FallbackEvent> = Vec::new();
    let mut all_ledger_complete = true;
    let mut found_any = false;
    let mut found_last = false;
    let mut hybrid_out_last: Option<HybridOutcome> = None;
    let mut join_outcomes_last: Vec<CandidateOutcome> = Vec::new();
    let mut native_roots_last: Vec<DecodedRoot> = Vec::new();

    for (i, led_rec) in rec.per_attempt_ledgers.iter().enumerate() {
        let base = &rec.derived_streams.attempts[i].base_points;
        let mut led = Ledger::default();
        let mut ctr = NativeCounters::default();
        let mut found_this = false;

        match rec.arm.as_str() {
            "hybrid" => {
                match hybrid_solve(&curve, g, q, base, &parts, r, &mut led, &mut ctr, stop) {
                    Ok(out) => {
                        found_this = !out.informative_tuples.is_empty();
                        match &rec.pair_workload {
                            None => errs
                                .push(format!("attempt {i}: hybrid record without pair_workload")),
                            Some(pw) => {
                                if pw.len() != rec.attempts_used as usize {
                                    errs.push(format!(
                                        "pair_workload has {} entries, attempts_used = {}",
                                        pw.len(),
                                        rec.attempts_used
                                    ));
                                } else {
                                    let w = &pw[i];
                                    if w.attempt != i as u32 {
                                        errs.push(format!(
                                            "pair_workload attempt {} != {i}",
                                            w.attempt
                                        ));
                                    }
                                    if w.digest_t1 != out.digest_t1 {
                                        errs.push(format!("attempt {i}: digest_t1 mismatch"));
                                    }
                                    if w.digest_t2 != out.digest_t2 {
                                        errs.push(format!("attempt {i}: digest_t2 mismatch"));
                                    }
                                    if w.table_inserts != led.table_inserts {
                                        errs.push(format!("attempt {i}: table_inserts mismatch"));
                                    }
                                    if w.common_keys != out.common_keys {
                                        errs.push(format!("attempt {i}: common_keys mismatch"));
                                    }
                                }
                            }
                        }
                        all_fb_events.extend(ctr.fallback_events.iter().cloned());
                        all_ledger_complete &= ctr.ledger_complete();
                        if i + 1 == rec.attempts_used as usize {
                            hybrid_out_last = Some(out);
                        }
                    }
                    Err(e) => errs.push(format!("attempt {i}: hybrid_solve: {e}")),
                }
            }
            "join" => {
                match join_base(&curve, g, q, base, &parts, r, &mut led, stop) {
                    Ok((t1, t2, outcomes, summ)) => {
                        found_this = outcomes.iter().any(|o| o.informative);
                        match &rec.pair_workload {
                            None => {
                                errs.push(format!("attempt {i}: join record without pair_workload"))
                            }
                            Some(pw) => {
                                if pw.len() != rec.attempts_used as usize {
                                    errs.push(format!(
                                        "pair_workload has {} entries, attempts_used = {}",
                                        pw.len(),
                                        rec.attempts_used
                                    ));
                                } else {
                                    let w = &pw[i];
                                    if w.attempt != i as u32 {
                                        errs.push(format!(
                                            "pair_workload attempt {} != {i}",
                                            w.attempt
                                        ));
                                    }
                                    let d1 = hex32(&pair_table_digest(&t1));
                                    let d2 = hex32(&pair_table_digest(&t2));
                                    if w.digest_t1 != d1 {
                                        errs.push(format!("attempt {i}: digest_t1 mismatch"));
                                    }
                                    if w.digest_t2 != d2 {
                                        errs.push(format!("attempt {i}: digest_t2 mismatch"));
                                    }
                                    if w.table_inserts != led.table_inserts {
                                        errs.push(format!("attempt {i}: table_inserts mismatch"));
                                    }
                                    if w.common_keys != summ.common_keys as u64 {
                                        errs.push(format!("attempt {i}: common_keys mismatch"));
                                    }
                                }
                            }
                        }
                        // The join arm has no root-finding fallback path: the
                        // vacuous completeness convention.
                        if !rec.fallback_events.is_empty() {
                            errs.push("join record carries fallback events".into());
                        }
                        if !rec.ledger_complete {
                            errs.push("join record ledger_complete is false".into());
                        }
                        if i + 1 == rec.attempts_used as usize {
                            join_outcomes_last = outcomes;
                        }
                    }
                    Err(e) => errs.push(format!("attempt {i}: join_base: {e}")),
                }
            }
            "native" => {
                // Re-run exactly k = recorded candidate_tuples subsets of the
                // frozen i<j<k<l order (the censored record's ledger is the
                // prefix of exactly k subsets; deterministic, no deadline).
                let k = led_rec.candidate_tuples;
                let n = base.len();
                let mut done: u64 = 0;
                let start = Instant::now();
                // Generous runaway guard: the re-run is deterministic, so
                // this should never fire; it only bounds a pathological
                // record.
                let guard = Duration::from_secs(3600).max(Duration::from_millis(
                    rec.costs.budget_ms.saturating_mul(30),
                ));
                let mut roots: Vec<DecodedRoot> = Vec::new();
                'subsets: for i1 in 0..n {
                    for j in (i1 + 1)..n {
                        for k2 in (j + 1)..n {
                            for l in (k2 + 1)..n {
                                if done >= k {
                                    break 'subsets;
                                }
                                if done & 1023 == 0 && start.elapsed() > guard {
                                    errs.push(format!(
                                        "attempt {i}: runaway guard exceeded ({done} subsets)"
                                    ));
                                    break 'subsets;
                                }
                                led.candidate_tuples += 1;
                                done += 1;
                                let x = [base[i1].x, base[j].x, base[k2].x, base[l].x];
                                roots.extend(solve_subset(
                                    &curve, g, q, base, r, x, &mut led, &mut ctr,
                                ));
                            }
                        }
                    }
                }
                if done != k {
                    errs.push(format!(
                        "attempt {i}: enumerated {done} subsets, recorded candidate_tuples = {k}"
                    ));
                }
                if ctr.subsets_enumerated != k {
                    errs.push(format!(
                        "attempt {i}: subsets_enumerated {} != {k}",
                        ctr.subsets_enumerated
                    ));
                }
                found_this = roots
                    .iter()
                    .any(|d| matches!(d.class, RootClass::Verified { informative: true }));
                all_fb_events.extend(ctr.fallback_events.iter().cloned());
                all_ledger_complete &= ctr.ledger_complete();
                if i + 1 == rec.attempts_used as usize {
                    native_roots_last = roots;
                }
            }
            _ => {}
        }

        // Ledger comparison (field-by-field via the serde encoding).
        if serde_json::to_value(&led).ok() != serde_json::to_value(led_rec).ok() {
            errs.push(format!("attempt {i}: ledger mismatch"));
        }

        found_any |= found_this;
        if found_this && i + 1 == rec.attempts_used as usize {
            found_last = true;
        }
    }

    // Fallback stream completeness (A3/R5; hybrid/native arms).
    if rec.arm != "join" {
        if rec.fallback_events != all_fb_events {
            errs.push("fallback event stream mismatch".into());
        }
        if rec.ledger_complete != all_ledger_complete {
            errs.push("ledger_complete mismatch".into());
        }
    }

    // found_informative recomputation: ladder arms stop at their own first
    // success, so the flag must equal the last attempt's outcome; toy
    // records are the single exhaustive attempt.
    let found_recomputed = if is_toy { found_any } else { found_last };
    if rec.found_informative != found_recomputed {
        errs.push(format!(
            "found_informative {} != recomputed {found_recomputed}",
            rec.found_informative
        ));
    }

    // ── witness recomputation ──
    if rec.found_informative {
        let witness: Option<(u64, u64, Option<u64>)> = match rec.arm.as_str() {
            "hybrid" => hybrid_out_last.as_ref().and_then(|out| {
                out.roots
                    .iter()
                    .find(|d| matches!(d.class, RootClass::Verified { informative: true }))
                    .map(|d| (d.a_label, d.b_label, Some(d.d)))
            }),
            "join" => join_outcomes_last
                .iter()
                .find(|o| o.informative)
                .map(|o| (o.a_label, o.b_label, o.recovered_scalar)),
            "native" => native_roots_last
                .iter()
                .find(|d| matches!(d.class, RootClass::Verified { informative: true }))
                .map(|d| (d.a_label, d.b_label, Some(d.d))),
            _ => None,
        };
        match witness {
            None => errs.push("witness: no verified informative relation in the re-run".into()),
            Some((a_label, b_label, stored)) => {
                let nb = (r - b_label % r) % r;
                if nb == 0 {
                    errs.push("witness: b_label ≡ 0 mod r".into());
                } else {
                    let dinv = inv_mod_u64(nb, r);
                    let d_rec = ((a_label as u128 * dinv as u128) % r as u128) as u64;
                    if d_rec != rec.derived_streams.target_scalar {
                        errs.push("witness: d_rec != target scalar".into());
                    }
                    if let Some(stored) = stored {
                        if d_rec != stored {
                            errs.push("witness: d_rec != stored scalar".into());
                        }
                    }
                    let mut w_led = Ledger::default();
                    let mut wctx = GroupCtx {
                        f: &curve.f,
                        a: curve.a,
                        led: &mut w_led,
                    };
                    match wctx.mul(g, d_rec) {
                        Some(p) if curve.canonical(p) == rec.fixture.q_placeholder => {}
                        Some(_) => errs.push("witness: [d_rec]G != Q".into()),
                        None => errs.push("witness: [d_rec]G = infinity".into()),
                    }
                    if rec.arm == "join" {
                        if let Some(o) = join_outcomes_last.iter().find(|o| o.informative) {
                            if !o.verified_group_identity {
                                errs.push(
                                    "witness: join outcome not group-identity verified".into(),
                                );
                            }
                        }
                    }
                }
            }
        }
    }

    // ── parity gate recomputation (frozen conventions) ──
    let parity_expected = recompute_parity(&rec, &curve, g, q, &parts, &hybrid_out_last);
    let parity_errs = match (&parity_expected, rec.verdicts.parity) {
        (Ok(Some(b)), Some(rb)) if *b == rb => Vec::new(),
        (Ok(Some(b)), None) => vec![format!("parity: recomputed {b}, recorded null")],
        (Ok(Some(b)), Some(rb)) => vec![format!("parity: recomputed {b}, recorded {rb}")],
        (Ok(None), None) => Vec::new(),
        (Ok(None), Some(rb)) => vec![format!("parity: recomputed null, recorded {rb}")],
        (Err(e), _) => vec![format!("parity recompute: {e}")],
    };
    errs.extend(parity_errs);

    if errs.is_empty() {
        Ok(rec)
    } else {
        Err(errs)
    }
}

/// Regenerate the fixture from its generator spec and assert equality with
/// the recorded fields. Returns `(curve, g)` where `g` is the point
/// representation the producer used for arithmetic (the Montgomery `Pt` for
/// a3 fixtures, `curve.point(x, y)` for frozen ones).
fn regenerate_fixture(
    fx: &crypto_lib::cryptanalysis::aps_receipts::RhFixture,
    errs: &mut Vec<String>,
) -> Result<(FastCurve, Pt), String> {
    match &fx.generator_spec {
        GeneratorSpec::A3 {
            bits,
            residue_mod_4,
        } => {
            let (curve, g) = find_a3_curve(*bits, *residue_mod_4 as u64)
                .ok_or("find_a3_curve regeneration failed")?;
            if curve.f.p != fx.p {
                errs.push(format!("a3 regeneration: p {} != {}", curve.f.p, fx.p));
            }
            if curve.f.from_mont(curve.a) != fx.a {
                errs.push("a3 regeneration: curve a mismatch".into());
            }
            if curve.f.from_mont(curve.b) != fx.b {
                errs.push("a3 regeneration: curve b mismatch".into());
            }
            if curve.n != fx.r {
                errs.push(format!("a3 regeneration: r {} != {}", curve.n, fx.r));
            }
            if curve.canonical(g) != fx.g {
                errs.push("a3 regeneration: generator mismatch".into());
            }
            Ok((curve, g))
        }
        GeneratorSpec::Frozen => {
            let fixture = Fixture {
                id: Box::leak(fx.id.clone().into_boxed_str()),
                p: fx.p,
                a: fx.a,
                b: fx.b,
                r: fx.r,
                g: fx.g,
                q: fx.q_placeholder,
            };
            let mut led = Ledger::default();
            let curve = validate_fixture(&fixture, true, &mut led)?;
            if curve.f.p != fx.p || curve.n != fx.r {
                errs.push("frozen fixture: curve parameters mismatch".into());
            }
            let g = curve.point(fx.g.0, fx.g.1);
            Ok((curve, g))
        }
    }
}

/// Parity gate recomputation per the frozen conventions:
/// - toy records: the exhaustive hybrid verified set must equal the
///   transversal `affine_oracle` set (H-parity);
/// - A3 hybrid and A3 join: exhaustive-vs-exhaustive on the same successful
///   base — the join arm's exhaustive informative set (`join_base` with
///   `stop_on_success = false`) equals the hybrid's exhaustive informative
///   set (`hybrid_solve` with `stop_on_success = false`), per the frozen
///   T16 test precedent;
/// - A3 native, uncensored at 31 bits: the whole-V verified set equals
///   `affine_oracle_all` on the successful base;
/// - `None` everywhere else (40/48-bit join/native, censored native,
///   unfound ladders).
fn recompute_parity(
    rec: &RhCaseRecord,
    curve: &FastCurve,
    g: Pt,
    q: Pt,
    parts: &[Vec<usize>],
    hybrid_out_last: &Option<HybridOutcome>,
) -> Result<Option<bool>, String> {
    let is_toy = TOY_IDS.contains(&rec.fixture.id.as_str());
    let r = rec.fixture.r;

    if is_toy {
        let out = hybrid_out_last
            .as_ref()
            .ok_or("toy record: no hybrid outcome captured")?;
        let base = &rec.derived_streams.attempts[0].base_points;
        let mut oled = Ledger::default();
        let oracle = affine_oracle(curve, base, parts, r, &mut oled)?;
        let oracle_set = idx_set_from_outcomes(&oracle, false);
        return Ok(Some(out.verified_tuples == oracle_set));
    }

    let a3_bits = match &rec.fixture.generator_spec {
        GeneratorSpec::A3 { bits, .. } => *bits,
        GeneratorSpec::Frozen => return Ok(None),
    };

    if !rec.found_informative {
        return Ok(None);
    }
    let last = (rec.attempts_used - 1) as usize;
    let base = &rec.derived_streams.attempts[last].base_points;

    match rec.arm.as_str() {
        "hybrid" => {
            // Cross-arm exhaustive-vs-exhaustive on the same successful base
            // (frozen T16 test precedent).
            let mut jled = Ledger::default();
            let (_t1, _t2, outcomes, _summ) =
                join_base(curve, g, q, base, parts, r, &mut jled, false)?;
            let join_set = idx_set_from_outcomes(&outcomes, true);
            let mut hled = Ledger::default();
            let mut hctr = NativeCounters::default();
            let hybrid = hybrid_solve(curve, g, q, base, parts, r, &mut hled, &mut hctr, false)?;
            let hybrid_set: HashSet<[usize; 4]> = hybrid
                .informative_tuples
                .iter()
                .copied()
                .map(norm_idx)
                .collect();
            Ok(Some(join_set == hybrid_set))
        }
        "join" => {
            // Symmetric exhaustive-vs-exhaustive reading on the join arm's
            // successful base: a fresh exhaustive join re-run (the ladder
            // run's stop=true outcomes are not the parity reference) vs the
            // hybrid's exhaustive informative set.
            let mut jled = Ledger::default();
            let (_t1, _t2, outcomes, _summ) =
                join_base(curve, g, q, base, parts, r, &mut jled, false)?;
            let join_set = idx_set_from_outcomes(&outcomes, true);
            let mut hled = Ledger::default();
            let mut hctr = NativeCounters::default();
            let hybrid = hybrid_solve(curve, g, q, base, parts, r, &mut hled, &mut hctr, false)?;
            let hybrid_set: HashSet<[usize; 4]> = hybrid
                .informative_tuples
                .iter()
                .copied()
                .map(norm_idx)
                .collect();
            Ok(Some(join_set == hybrid_set))
        }
        "native" => {
            if rec.censored {
                return Ok(None);
            }
            if a3_bits != 31 {
                return Ok(None);
            }
            // Whole-V re-run on the successful base vs the exhaustive oracle.
            let mut led = Ledger::default();
            let mut ctr = NativeCounters::default();
            let (verified, _roots) = native_solve_whole_v(curve, base, g, q, r, &mut led, &mut ctr);
            let mut oled = Ledger::default();
            let oracle = affine_oracle_all(curve, base, r, &mut oled)?;
            let oracle_set = idx_set_from_outcomes(&oracle, false);
            Ok(Some(verified == oracle_set))
        }
        _ => Ok(None),
    }
}

/// Fixture-level acceptance consistency, and recomputation where every
/// record of an A3 fixture is present (3 arms × 3 replicates): the median
/// hybrid cold cost must be below the minimum of the medians of the other
/// two arms, a censored native arm counting as "high" (frozen §4.2). Toy
/// records carry `acceptance: None`.
fn check_acceptance(records: &[(String, RhCaseRecord)]) -> Result<(), String> {
    let mut groups: BTreeMap<&str, Vec<&RhCaseRecord>> = BTreeMap::new();
    for (_, rec) in records {
        groups.entry(rec.fixture.id.as_str()).or_default().push(rec);
    }
    let mut errors: Vec<String> = Vec::new();
    for (id, recs) in &groups {
        let stamped: Option<Option<bool>> = recs.iter().fold(None, |acc, rec| match acc {
            None => Some(rec.verdicts.acceptance),
            Some(Some(v)) if rec.verdicts.acceptance == Some(v) => Some(Some(v)),
            Some(None) if rec.verdicts.acceptance.is_none() => Some(None),
            _ => None,
        });
        let consistent = match &stamped {
            None => false,
            Some(v) => v.is_some() || recs.iter().all(|rec| rec.verdicts.acceptance.is_none()),
        };
        if !consistent {
            errors.push(format!(
                "{id}: acceptance verdicts disagree across the fixture's records"
            ));
        }
        if TOY_IDS.contains(id) {
            if recs.iter().any(|rec| rec.verdicts.acceptance.is_some()) {
                errors.push(format!(
                    "{id}: toy record carries an acceptance verdict (must be null)"
                ));
            }
            continue;
        }
        // Recompute when the full 3 × 3 panel is present.
        let by_arm: BTreeMap<&str, Vec<&RhCaseRecord>> =
            recs.iter().fold(BTreeMap::new(), |mut m, rec| {
                m.entry(rec.arm.as_str()).or_default().push(rec);
                m
            });
        let complete = ["hybrid", "join", "native"].iter().all(|arm| {
            by_arm
                .get(*arm)
                .map(|v| v.len() == 3 && v.iter().all(|rec| rec.verdicts.acceptance.is_some()))
                .unwrap_or(false)
        }) && recs.len() == 9;
        if !complete {
            continue;
        }
        let median = |arm: &str| -> u128 {
            let mut v: Vec<u128> = by_arm[arm]
                .iter()
                .map(|rec| {
                    if rec.arm == "native" && rec.censored {
                        u128::MAX
                    } else {
                        rec.costs.cold_total
                    }
                })
                .collect();
            v.sort();
            v[1]
        };
        let acceptance = median("hybrid") < median("native").min(median("join"));
        for rec in recs {
            if rec.verdicts.acceptance != Some(acceptance) {
                errors.push(format!(
                    "{} rep{}: acceptance stamped {:?}, recomputed {acceptance}",
                    rec.fixture.id, rec.replicate, rec.verdicts.acceptance
                ));
            }
        }
    }
    if errors.is_empty() {
        Ok(())
    } else {
        Err(errors.join("; "))
    }
}
