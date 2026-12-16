#!/usr/bin/env python3
"""Progress-metrics exporter for the `crypto` repo (Rust ECDLP / index-calculus lab).

Sources (all committed, read at --ref unless noted):
  research/prime_conductor_gap80_20261031/published-lucas{,-9551}-20261118/summary.json
                                fixed prime Frobenius conductor, not an evaluated crossing
  research/prime_conductor_gap80_20261031/memory-frontier-20261118/summary.json
                                exact necessary source-model bounds, not RSS or timings
  docs/ic/leaderboard.json        IC leaders per regime (S, ratio_rho, largest log2 r); history via git log
  docs/ic/progress-timeline.json  dated headline series (ec-cold etc.); points carry their own dates
  docs/perf/history.json          on branch origin/perf-history: chained Ir performance index per push
  benchmarks/README.md            append-only benchmark entries (one row per study)
  docs/ic/ci/runs/*.json          ic e2e history records
  docs/curves/jacobian-transfers.json
                                exact catalog coverage counts, not attack-performance claims
  research/nist_skipped_curve_dissection_20261021/factorization/progress.json
                                certified factorization status and recorded raw relation counts
  research/nist_skip_criterion_20261025/factor_followup_20261026/results/factor-summary.json
                                proved complete integer records in the all-21 selection census
  research/nist_skip_criterion_20261025/period_ecpp_20261026/results/summary.json
                                retained original orders in the period-software trial
  research/nist_skip_criterion_20261025/freelip_replay_20261027/results/summary.json
                                distinct original orders in the recovered FreeLIP replay
  research/nist_skip_criterion_20261025/period_work_20261027/results/verification.json
                                independently checked saved work-count cells, not security
  research/nist_skip_criterion_20261025/generator_b_execution_20261029/results/verification.json
                                verified point-trait cells on 21 choices; repeated controls, not security
  research/nist_skip_criterion_20261025/expanded_cutoff_reanalysis_20261030/results/verification.json
                                verified fixed-cohort cutoff coverage, not random sampling or security
  research/nist_skip_criterion_20261025/broader_census_reanalysis_20261030/results/verification.json
                                verified broader recorded-census coverage, not historical use or security
  research/nist_skip_criterion_20261025/exact_pair_audit_20261030/results/verification.json
                                exact fixed-score allocation coverage, not sampled curves or security
  research/ic_aimed_gather_20261023/aa2_20261029/summary-corrected.json
                                IC collect-phase component: paired native ratio and its A/A floor
  research/ic_stride_renew_prime_20261029/P{20,24,28,32}/analysis/compare-*.json
                                stride-renew / walk and stride-renew / matched rho, recorded ratios
  research/explicit_relations_e2e_20261030/results-v*/
                                exact recovery counts and bounded two-target frontier; no L0 timing rank
  research/koblitz_n83_factor_base_sweep_20261008/verification/d18-full-orbit-20261025/ordered-cms-vsids-20261114/evidence/audit.json
                                bounded D18 solver-policy gate on the a=0 N83 curve; no complete-cost rank
  research/fp_ic_p25_20261129/goal_engine/round3_orbit_hash/evidence/report.json
                                finite additive-defect support exponent on the public j=0 control
Run: python3 tools/progress_metrics.py [--ref origin/main] [--since YYYY-MM-DD]
"""
# ---- progress-metrics exporter boilerplate (copied verbatim into each repo's tools/progress_metrics.py) ----
# Contract: print one JSON object per line to stdout. Fields: metric, value, date (YYYY-MM-DD),
# problem, unit, better (higher|lower|neutral), kind (gauge|event), label, source.
# Reads committed state at --ref via `git show`; never the working tree. stdlib only.
import argparse
import atexit
import datetime as dt
import json
import os
import posixpath
import subprocess
import sys
from pathlib import Path

REPO = Path(os.environ.get("PM_REPO_PATH") or Path(__file__).resolve().parents[1])
TODAY = dt.date.today().isoformat()


def _git(*args, check=True):
    p = subprocess.run(["git", "-C", str(REPO), *args], capture_output=True, text=True)
    if check and p.returncode != 0:
        raise RuntimeError(f"git {' '.join(args)}: {p.stderr.strip()[:200]}")
    return p.stdout


_object_reader = None


def _close_object_reader():
    global _object_reader
    if _object_reader is not None:
        _object_reader.stdin.close()
        _object_reader.stdout.close()
        _object_reader.wait()
        _object_reader = None


atexit.register(_close_object_reader)


def show(ref, path):
    """Read committed blobs through one Git process, preserving missing=None."""
    global _object_reader
    if _object_reader is None:
        _object_reader = subprocess.Popen(
            ["git", "-C", str(REPO), "cat-file", "--batch"],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    reader = _object_reader
    reader.stdin.write(f"{ref}:{path}\n".encode())
    reader.stdin.flush()
    header = reader.stdout.readline().split()
    if header and header[-1] == b"missing":
        return None
    if len(header) != 3 or header[1] != b"blob":
        raise RuntimeError(f"invalid committed metrics source: {path}")
    size = int(header[2])
    data = reader.stdout.read(size)
    if len(data) != size or reader.stdout.read(1) != b"\n":
        raise RuntimeError(f"truncated committed metrics source: {path}")
    return data.decode()


def ls(ref, path=""):
    return [l for l in _git("ls-tree", "-r", "--name-only", ref, "--", path, check=False).splitlines() if l]


def file_history(ref, path, since):
    """Yield (date, commit, text) for the newest commit per day touching `path`, newest first."""
    out = _git("log", "--first-parent", ref, f"--since={since}", "--format=%H %cs", "--", path, check=False)
    seen = set()
    for line in out.splitlines():
        h, d = line.split()
        if d in seen:
            continue
        seen.add(d)
        txt = show(h, path)
        if txt is not None:
            yield d, h[:12], txt


def emit(metric, value, *, date=None, problem="misc", unit="", better="neutral", kind="gauge", label="", source=""):
    if value is None:
        return
    try:
        v = float(value)
    except (TypeError, ValueError):
        return
    if v != v:
        return
    print(json.dumps({"metric": metric, "value": v, "date": date or TODAY, "problem": problem, "unit": unit,
                      "better": better, "kind": kind, "label": label or metric, "source": source}))


def args():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", default=os.environ.get("PM_REF", "origin/main"))
    ap.add_argument("--since", default=os.environ.get("PM_SINCE") or (dt.date.today() - dt.timedelta(days=90)).isoformat())
    return ap.parse_args()
# ---- end boilerplate ----

P_IC = "ecdlp-index-calculus"
P_PERF = "crypto-performance"


def jacobian_catalog(ref, since):
    path = "docs/curves/jacobian-transfers.json"
    for date, commit, text in file_history(ref, path, since):
        summary = json.loads(text).get("summary") or {}
        source = f"{path}@{commit}"
        for field, label in (("curves", "screened registry entries"),
                             ("routes", "enumerated model routes")):
            emit(f"jacobian.catalog.{field}", summary.get(field), date=date,
                 problem="jacobian-transfer-catalog", unit="count", better="neutral",
                 label=f"Jacobian catalog: {label}", source=source)
        emit("jacobian.catalog.boundary_entries", (summary.get("by_class") or {}).get("boundary"),
             date=date, problem="jacobian-transfer-catalog", unit="count", better="neutral",
             label="Jacobian catalog: boundary classifications", source=source)


def leaderboard(ref, since):
    for date, commit, txt in file_history(ref, "docs/ic/leaderboard.json", since):
        try:
            d = json.loads(txt)
        except json.JSONDecodeError:
            continue
        src = f"docs/ic/leaderboard.json@{commit}"
        for regime, L in (d.get("leaders") or {}).items():
            if not isinstance(L, dict):
                continue
            emit(f"ic.leader.{regime}.ratio_rho", L.get("ratio_rho"), date=date, problem=P_IC, unit="IC/rho",
                 better="lower", label=f"IC leader {regime}: cost ratio to rho (whole pipeline)", source=src)
            emit(f"ic.leader.{regime}.s", L.get("s"), date=date, problem=P_IC, unit="S",
                 better="lower", label=f"IC leader {regime}: S = ops/sqrt(n)", source=src)
            emit(f"ic.leader.{regime}.log2_r", L.get("log2_r"), date=date, problem=P_IC, unit="bits",
                 better="higher", label=f"IC leader {regime}: curve size of best ratio", source=src)
            big = L.get("largest") or {}
            emit(f"ic.leader.{regime}.largest_log2_r", big.get("log2_r"), date=date, problem=P_IC, unit="bits",
                 better="higher", label=f"IC {regime}: largest curve priced end to end", source=src)
            emit(f"ic.leader.{regime}.largest_ratio_rho", big.get("ratio_rho"), date=date, problem=P_IC, unit="IC/rho",
                 better="lower", label=f"IC {regime}: ratio to rho on the largest curve", source=src)
            if L.get("online_speedup") is not None:
                emit(f"ic.leader.{regime}.online_speedup", L.get("online_speedup"), date=date, problem=P_IC, unit="x",
                     better="higher", label=f"IC leader {regime}: online speedup vs rho", source=src)
        emit("ic.leaderboard.board_rows", len(d.get("board") or []), date=date, problem=P_IC, unit="count",
             better="higher", label="IC leaderboard: priced board rows", source=src)
        emit("ic.leaderboard.roster", len(d.get("roster") or []), date=date, problem=P_IC, unit="count",
             better="higher", label="IC leaderboard: curves in roster", source=src)


def timeline(ref):
    txt = show(ref, "docs/ic/progress-timeline.json")
    if not txt:
        return
    d = json.loads(txt)
    for s in d.get("series", []):
        sid = s.get("id", "").replace("_", "-")
        if not sid:
            continue
        last_per_day = {}
        for p in s.get("points", []):
            if p.get("date") and p.get("value") is not None:
                last_per_day[p["date"]] = p
        for date, p in last_per_day.items():
            emit(f"ic.timeline.{sid}", p["value"], date=date, problem=P_IC, unit=p.get("unit") or "IC/rho",
                 better="lower", label=f"timeline {s.get('label', sid)} ({s.get('role','')})",
                 source=f"docs/ic/progress-timeline.json point {p.get('label','')[:40]} [{p.get('class','')}]")


def perf_history(since):
    txt = show("origin/perf-history", "docs/perf/history.json")
    if not txt:
        return
    d = json.loads(txt)
    last = {}
    for snap in d.get("snapshots", []):
        day = (snap.get("committed_at") or "")[:10]
        if day >= since:
            last[day] = snap
    for day, snap in last.items():
        src = f"perf-history docs/perf/history.json rev {str(snap.get('rev',''))[:12]}"
        emit("perf.index.overall", snap.get("overall"), date=day, problem=P_PERF, unit="x",
             better="higher", label="performance index, overall (chained callgrind Ir; <5% is noise)", source=src)
        for area, v in (snap.get("areas") or {}).items():
            emit(f"perf.index.{area}", v, date=day, problem=P_PERF, unit="x", better="higher",
                 label=f"performance index: {area}", source=src)


def benchmarks(ref, since):
    for date, commit, txt in file_history(ref, "benchmarks/README.md", since):
        n = sum(1 for l in txt.splitlines() if l.startswith("| 20"))
        emit("benchmarks.entries", n, date=date, problem=P_IC, unit="count", better="higher",
             label="benchmark studies recorded (benchmarks/README.md rows)", source=f"benchmarks/README.md@{commit}")


def e2e_runs(ref):
    n = len([p for p in ls(ref, "docs/ic/ci/runs") if p.endswith(".json")])
    emit("ic.e2e.history_runs", n, problem=P_IC, unit="count", better="higher",
         label="ic e2e gate history records", source="docs/ic/ci/runs/")


def algebraic_stage(ref, since):
    """Coverage of finite native panels, kept separate from pipeline ratios."""
    path = "research/ic_algebraic_crossover_20261023/report-data.json"
    for date, commit, txt in file_history(ref, path, since):
        d = json.loads(txt)
        if d.get("schema") != "ic-campaign-report-data/v1" or d.get("status") != "recomputed_from_raw":
            continue
        for panel in d.get("panels", []):
            degree = panel.get("degree")
            for field, label in (("paired_queries", "completed direct/symmetric pairs"),
                                 ("symmetric_lower_words", "pairs with lower symmetric solver words")):
                emit(f"ic.algebraic.closure-d{degree}.{field}", panel.get(field), date=date,
                     problem=P_IC, unit="count", better="neutral",
                     label=f"finite closure cap {degree}: {label}; stage only",
                     source=f"{path}@{commit}")


def algebraic_audits(ref, since):
    """Recorded finite correctness/relevance counts, never a performance index."""
    study = "research/ic_algebraic_crossover_20261023/pipeline-receipts/"
    sources = [
        ("fresh-target-relevance-20261025/receipt.json", "ic-fresh-target-relevance/v1",
         "status", "all_target_roots_and_trace_criteria_agree", [
             (("totals", field), f"ic.algebraic.fresh-target.{field}",
              f"fresh Boolean fixtures: {label} on E0 reference; this audit checks lifts only")
             for field, label in [
                 ("sat_liftable", "SAT, target liftable"),
                 ("sat_nonliftable", "SAT, target nonliftable"),
                 ("unsat_liftable", "UNSAT, target liftable"),
                 ("unsat_nonliftable", "UNSAT, target nonliftable"),
             ]]),
        ("quartic-smoke-20261025-02.json", "ecbench.audit/v1", "ok", True, [
            (("verified_records",), "ic.algebraic.quartic-smoke.verified_records",
             "quartic m6/8/10/12 smoke: verified records; counted L0 only")]),
        ("external-cas-strengthened-20261025/replay.json", "ic-cas-correctness-replay/v1",
         "status", "all_external_zero_sets_equal", [
             (("cases",), "ic.algebraic.external-cas.correctness_cases",
              "finite systems with equal Singular/native Boolean zero sets; no speed comparison")]),
        ("fixture-subgroups-enumerated-20261025/receipt.json", "ic-fixture-subgroups/v2",
         "status", "all_lifts_trace_orders_and_membership_checks_agree", [
             (("totals", field), f"ic.algebraic.fixture-subgroups.{field}", label)
             for field, label in [
                 ("in_generated_subgroup", "original/fresh targets inside declared reference/twist G"),
                 ("outside_generated_subgroup", "original/fresh targets outside declared reference/twist G"),
                 ("generated_subgroup_unknown", "original/fresh targets with unresolved declared subgroup membership"),
             ]]),
        ("qualified-queries-20261025/summary.json", "ic-qualified-query-summary/v1",
         "status", "all_2048_finite_chain_counts_and_paired_targets_verified", [
             ((field,), f"ic.algebraic.qualified-queries.{field}", label)
             for field, label in [
                 ("rows", "additional qualified a0/full-degree-b query draws"),
                 ("boolean_sat", "additional qualified queries with finite-chain roots"),
                 ("point_sat", "additional qualified queries with actual subgroup point decompositions"),
                 ("independent_point_arithmetic_rows_verified", "qualified point counts checked by independent arithmetic"),
                 ("paired_target_count", "underlying public targets paired across qualified basis families"),
             ]]),
        *[(f"wide-core-audit-20261025/m{m}/output.json", "ic-quartic-wide-core-audit/v1",
           "status", "verified", [
               ((field,), f"ic.algebraic.wide-core.m{m}.{field}", f"m{m} wide-core {label}; full IC unmeasured")
               for field, label in [
                   ("independent_field_products", "independent field-product controls"),
                   ("independent_scalar_controls", "independent full-width scalar controls"),
               ]]) for m in (16, 17, 18)],
    ]
    for relative, schema, key, expected, fields in sources:
        path = study + relative
        for date, commit, txt in file_history(ref, path, since):
            data = json.loads(txt)
            if data.get("schema") != schema or data.get(key) != expected:
                continue
            for keys, metric, label in fields:
                value = data
                for part in keys:
                    value = value.get(part) if isinstance(value, dict) else None
                emit(metric, value, date=date, problem=P_IC, unit="count", better="neutral",
                     label=label, source=f"{path}@{commit}")
    path = study + "qualified-closure-replay-20261025/summary.json"
    for date, commit, txt in file_history(ref, path, since):
        data = json.loads(txt)
        if data.get("schema") != "ic-qualified-closure-summary/v1":
            continue
        for group in data.get("groups", []):
            degree = group.get("degree")
            kind = "positive" if group.get("sat_control") else "negative"
            for field in ("nonrefuting", "independent_hky_verified"):
                emit(f"ic.algebraic.qualified-closure.d{degree}.{kind}.{field}", group.get(field),
                     date=date, problem=P_IC, unit="count", better="neutral",
                     label=f"qualified {kind} D{degree} {field}; finite closure only",
                     source=f"{path}@{commit}")


def completed_guess(ref, since):
    """Frozen producer counts; separate from independent HKY and full IC price."""
    study = "research/ic_algebraic_crossover_20261023/pipeline-receipts/"
    path = study + "guess-completion-20261025-01/summary.json"
    for date, commit, txt in file_history(ref, path, since):
        data = json.loads(txt)
        if data.get("status") != "all_registered_attempts_terminated_native_raw_accounting_recomputed":
            continue
        for field in ("producer_refuted", "producer_saturated_nonrefuting", "producer_unknown"):
            emit(f"ic.algebraic.completed-guess.{field}", data.get(field), date=date,
                 problem=P_IC, unit="count", better="neutral",
                 label=f"registered original Boolean branches: {field}; producer classification",
                 source=f"{path}@{commit}")
        for row in data.get("draws", []):
            for field, unit in (("balanced_prefix_minimum", "count"),
                                ("passing_set_solver_words", "solver_word_ops"),
                                ("search_through_first_passing_set_solver_words", "solver_word_ops")):
                emit(f"ic.algebraic.completed-guess.draw{row['draw']}.{field}", row.get(field),
                     date=date, problem=P_IC, unit=unit, better="neutral",
                     label=f"draw {row['draw']} registered balanced prefix: {field}; no global minimum or full price",
                     source=f"{path}@{commit}")
    path = study + "cofactor-projection-20261025/receipt.json"
    for date, commit, txt in file_history(ref, path, since):
        data = json.loads(txt)
        if data.get("status") != "all_finite_projected_membership_and_relation_checks_agree":
            continue
        for field in ("selected_projected_witness_relations", "selected_all_summands_in_prime_subgroup_relations"):
            emit(f"ic.algebraic.cofactor-projection.{field}", data.get(field), date=date,
                 problem=P_IC, unit="count", better="neutral",
                 label=f"one canonical-sign witness per original SAT draw: {field}; no base logs or full IC",
                 source=f"{path}@{commit}")


def photo_volcano(ref):
    path = 'research/photo_volcano_restart_20261017/reports/completion_20261025/completion.json'
    txt = show(ref, path)
    if not txt:
        return
    data = json.loads(txt)
    for metric, keys, unit in [
        ('graph.curves', ('graph', 'curves'), 'curves'),
        ('rho.verified', ('native_verified', 'rho'), 'cases'),
        ('bsgs.verified', ('native_verified', 'bsgs'), 'cases'),
        ('rho.counted_replays', ('field_replay_verified', 'rho'), 'cases'),
        ('bsgs.counted_replays', ('field_replay_verified', 'bsgs'), 'cases'),
        ('regularity.certified', ('regularity_certified_systems',), 'systems'),
        ('ic.random_recoveries', ('IC_random_corpus_recoveries',), 'cases'),
    ]:
        value = data
        for key in keys:
            value = value.get(key) if isinstance(value, dict) else None
        emit('photo_volcano.' + metric, value, date=data.get('snapshot_date'),
             problem=P_IC, unit=unit, better='higher',
             label='Photographed selected 2-volcano: ' + metric,
             source=path + '@' + ref)

def nist_factorization(ref, since):
    path = "research/nist_skipped_curve_dissection_20261021/factorization/progress.json"
    txt = show(ref, path)
    if not txt:
        return
    data = json.loads(txt)
    for row in data.get("observations", []):
        date = row.get("date")
        if not date or date < since:
            continue
        source = f"{path}: {row.get('source', '')}"
        for field, better, unit, label in (
            ("complete_targets", "higher", "count", "NIST timeout integers completely prime-certified"),
            ("resolved_timeout_fields", "higher", "count", "NIST timeout fields resolved"),
            ("largest_residual_bits", "lower", "bits", "Remaining skipped-P256 cofactor size"),
            ("main_raw_relation_lines", "neutral", "lines", "Skipped-P256 raw relation lines; no dedup/rank claim"),
            ("filter_unique_relations", "neutral", "relations", "Native unique relations, including generated free relations"),
            ("filter_singleton_survivors", "neutral", "relations", "Native relations surviving singleton removal; no rank claim"),
        ):
            emit(f"nist.factorization.{field}", row.get(field), date=date,
                 problem="nist-skipped-curve-factorization", unit=unit, better=better,
                 label=label, source=source)

def publication_followup(ref, since):
    """Native retained-profile/scalar diagnostics; no full IC performance index."""
    path = "research/ic_algebraic_crossover_20261023/pipeline-receipts/publication-followup-audit-v3-20261026/output.json"
    for date, commit, txt in file_history(ref, path, since):
        data = json.loads(txt)
        if data.get("status") != "native_profile_accounting_and_partial_scalar_checks_pass":
            continue
        for arm in data.get("constructor", {}).get("arms", []):
            emit(f"ic.algebraic.narrow-constructor.{arm['arm']}.ir", arm.get("whole_process_ir"),
                 date=date, problem=P_IC, unit="simulated_Ir", better="neutral",
                 label=f"narrow6 {arm['arm']}: simulated whole-process Ir including loader/Valgrind; no native speedup",
                 source=f"{path}@{commit}")
        for row in data.get("partial_quartics", []):
            for field in ("recorded", "missing_registered_executions", "independent_scalar_checks"):
                emit(f"ic.algebraic.partial-quartic.m{row['m']}.{field}", row.get(field),
                     date=date, problem=P_IC, unit="count", better="neutral",
                     label=f"interrupted m{row['m']}: {field}; no completed IC comparison",
                     source=f"{path}@{commit}")
            for arm, statuses in row.get("counts", {}).items():
                for status, value in statuses.items():
                    emit(f"ic.algebraic.partial-quartic.m{row['m']}.{arm}.{status}", value,
                         date=date, problem=P_IC, unit="count", better="neutral",
                         label=f"interrupted m{row['m']} {arm}: {status}; missing/censored costs unknown",
                         source=f"{path}@{commit}")
def nist_selection_factor_census(ref, since):
    path = "research/nist_skip_criterion_20261025/factor_followup_20261026/results/factor-summary.json"
    for date, commit, text in file_history(ref, path, since):
        data = json.loads(text)
        source = f"{path}@{commit}"
        emit("nist.selection_factor_census.complete_targets", data.get("complete_and_proven"),
             date=date, problem="nist-candidate-selection", unit="integers", better="higher",
             label="NIST all-21 census: proved complete factorization records", source=source)
        for family, count in (data.get("complete_by_family") or {}).items():
            emit(f"nist.selection_factor_census.{family}.complete_targets", count,
                 date=date, problem="nist-candidate-selection", unit="integers", better="higher",
                 label=f"NIST all-21 census: complete {family} records", source=source)


def nist_selection_period_ecpp(ref, since):
    path = "research/nist_skip_criterion_20261025/period_ecpp_20261026/results/summary.json"
    for date, commit, text in file_history(ref, path, since):
        data = json.loads(text)
        emit("nist.selection_period_ecpp.retained_rows", data.get("rows"),
             date=date, problem="nist-candidate-selection", unit="orders", better="neutral",
             label="Period ECPP trial: original cohort rows retained, including indeterminate",
             source=f"{path}@{commit}")


def nist_selection_exact_embedding(ref, since):
    path = "research/nist_skip_criterion_20261025/exact_embedding_20261026/results/verification.json"
    for date, commit, text in file_history(ref, path, since):
        data = json.loads(text)
        emit("nist.selection_exact_embedding.certified_rows", data.get("passed"),
             date=date, problem="nist-candidate-selection", unit="curves", better="higher",
             label="NIST all-21 census: exact embedding degrees with direct-power certificates",
             source=f"{path}@{commit}")


def nist_selection_freelip(ref, since):
    path = "research/nist_skip_criterion_20261025/freelip_replay_20261027/results/summary.json"
    for date, commit, text in file_history(ref, path, since):
        data = json.loads(text)
        emit("nist.selection_freelip.distinct_orders", data.get("distinct_orders"),
             date=date, problem="nist-candidate-selection", unit="orders", better="neutral",
             label="Recovered FreeLIP replay: distinct original orders, not repeated-call count",
             source=f"{path}@{commit}")


def nist_selection_period_work(ref, since):
    path = "research/nist_skip_criterion_20261025/period_work_20261027/results/verification.json"
    for date, commit, text in file_history(ref, path, since):
        data = json.loads(text)
        emit("nist.selection_period_work.verified_cells", data.get("cells_checked"),
             date=date, problem="nist-candidate-selection", unit="cells", better="neutral",
             label="Saved ECPP work: independently checked count cells; no historical-rule claim",
             source=f"{path}@{commit}")




def nist_selection_generator_traits(ref, since):
    """Export recorded coverage only; do not compute curve traits or estimates."""
    path = "research/nist_skip_criterion_20261025/generator_b_execution_20261029/results/verification.json"
    for date, commit, text in file_history(ref, path, since):
        data = json.loads(text)
        emit("nist.selection_generator_traits.verified_cells", data.get("trait_cells_checked"),
             date=date, problem="nist-candidate-selection", unit="cells", better="neutral",
             label="21 curve choices: verified point-trait cells under repeated controls; not security",
             source=f"{path}@{commit}")


def nist_selection_strict_elkies(ref, since):
    """Export recorded exact-character coverage, without recomputing a result."""
    path = "research/nist_skip_criterion_20261025/strict_elkies_20261029/results/verification.json"
    for date, commit, text in file_history(ref, path, since):
        data = json.loads(text)
        emit("nist.selection_strict_elkies.verified_character_cells",
             data.get("odd_prime_character_cells_checked"), date=date,
             problem="nist-candidate-selection", unit="cells", better="neutral",
             label="21 curve choices: strict-character cells verified; no historical-use or security claim",
             source=f"{path}@{commit}")


def nist_selection_expanded_cutoff(ref, since):
    """Export independently verified coverage from committed records only."""
    path = "research/nist_skip_criterion_20261025/expanded_cutoff_reanalysis_20261030/results/verification.json"
    for date, commit, text in file_history(ref, path, since):
        data = json.loads(text)
        if data.get("all_five_files_equal") is not True:
            continue
        for field, unit in (("character_cells", "cells"), ("integer_cutoffs", "cutoffs")):
            emit(f"nist.selection_expanded_cutoff.verified_{field}", data.get(field),
                 date=date, problem="nist-candidate-selection", unit=unit, better="neutral",
                 label="Fixed 21-curve cohort: independently verified coverage; not security or sampling",
                 source=f"{path}@{commit}")


def nist_selection_broader_census(ref, since):
    """Export recorded exact coverage only, without computing a new curve trait."""
    path = "research/nist_skip_criterion_20261025/broader_census_reanalysis_20261030/results/verification.json"
    for date, commit, text in file_history(ref, path, since):
        data = json.loads(text)
        if data.get("all_six_files_equal") is not True:
            continue
        for field, unit in (("character_cells", "cells"), ("seed_positions", "positions")):
            emit(f"nist.selection_broader_census.verified_{field}", data.get(field),
                 date=date, problem="nist-candidate-selection", unit=unit, better="neutral",
                 label="Broader recorded census: independently verified coverage; not security or sampling",
                 source=f"{path}@{commit}")


def nist_selection_exact_pair_audit(ref, since):
    """Export the verified allocation inventory; do not compute a statistic."""
    path = "research/nist_skip_criterion_20261025/exact_pair_audit_20261030/results/verification.json"
    for date, commit, text in file_history(ref, path, since):
        data = json.loads(text)
        if data.get("all_five_files_equal") is not True:
            continue
        emit("nist.selection_exact_pair_audit.verified_assignments", data.get("assignments"),
             date=date, problem="nist-candidate-selection", unit="label assignments", better="neutral",
             label="Verified fixed-score allocation inventory; not sampled curves or security",
             source=f"{path}@{commit}")


def koblitz_modular_augmentation(ref, since):
    """Export the recorded scalar for the fixed n=5 augmentation presentation."""
    path = "research/koblitz_modular_ic_20261018/rounds/22/ledger.json"
    for date, commit, text in file_history(ref, path, since):
        record = json.loads(text)
        value = record.get("native", {}).get("recovery", {}).get("augmentation_target_least_scalar")
        emit("koblitz_modular.n5_augmentation_recovery_scalar", value, date=date,
             problem=P_IC, unit="integer scalar", better="lower",
             label="Exact equivariant recovery scalar on the n=5 augmentation targets; no cost claim",
             source=f"{path}@{commit}")


def koblitz_modular_geometry(ref, since):
    """Export exact recorded certificate counts, never cost or subgroup rank."""
    base = "research/koblitz_modular_ic_20261018/rounds/"
    for round_id in (24, 25, 26):
        path = f"{base}{round_id}/results.json"
        for date, commit, text in file_history(ref, path, since):
            record = json.loads(text)
            if round_id == 24:
                geometry = record.get("written_geometric_consequences", {})
                if not geometry.get("proper_infinity_fiber_complete"):
                    continue
                value = len(record.get("points", []))
                metric = "koblitz_modular.infinity_source_points"
                label = "Original infinity fiber points under the written normalization bridge; no cost claim"
                unit = "closed points"
            elif round_id == 25:
                quotient = record.get("registered_quotient", {})
                if not (quotient.get("accepted") and quotient.get("all_pullback_residuals_zero")):
                    continue
                value = quotient.get("pullback_certificates")
                metric = "koblitz_modular.registered_quotient_pullbacks"
                label = "Exact original-source pullback identities on the registered b-unit quotient; no rank claim"
                unit = "identities"
            else:
                transport = record.get("normalization_transport", {})
                if not (transport.get("accepted") and transport.get("source_fifth_iterate_residuals_zero")):
                    continue
                value = len(transport.get("rational_base_cusps", []))
                metric = "koblitz_modular.rational_cusp_fibers_with_charts"
                label = "Rational base cusp fibers with transported charts under the written normalization bridge"
                unit = "base cusps"
            emit(metric, value, date=date, problem=P_IC, unit=unit,
                 better="neutral", label=label, source=f"{path}@{commit}")


    # Exact construction counters in the later Koblitz batches. These are
    # recorded certificate sizes, not attack rank or comparative cost.
    for round_id in (27, 28, 29):
        path = f"{base}{round_id}/results.json"
        for date, commit, text in file_history(ref, path, since):
            record = json.loads(text)
            counters = []
            if round_id == 27:
                rr = record.get("complete_RR", {})
                models = record.get("projective_models", {})
                if rr.get("accepted") and rr.get("complete_serialized_exports"):
                    counters.append(("koblitz_modular.complete_rr_sections", rr.get("sections"),
                                     "sections", "Complete prescribed source RR basis; written geometry bridge"))
                if models.get("accepted") and models.get("all_kernel_vectors_and_pivots_recombined"):
                    counters.append(("koblitz_modular.proper_source_quadrics", models.get("source_quadrics"),
                                     "homogeneous equations", "Complete source I2 basis; no IC relation-rank claim"))
                    counters.append(("koblitz_modular.proper_quotient_quadrics", models.get("quotient_quadrics"),
                                     "homogeneous equations", "Complete invariant quotient I2 basis; old coupled saturation remains separate"))
            else:
                images = record.get("ordinary_images", {})
                if images.get("accepted"):
                    count = images.get("selected_supports_cumulative", images.get("selected_supports"))
                    counters.append(("koblitz_modular.ordinary_supports_with_selected_hecke_images", count,
                                     "closed first-image supports", "Selected ordinary Hecke images under written norm bridge; C5 lifts and IC rank separate"))
            for metric, value, unit, label in counters:
                emit(metric, value, date=date, problem=P_IC, unit=unit,
                     better="neutral", label=label, source=f"{path}@{commit}")


    path = f"{base}30/results.json"
    for date, commit, text in file_history(ref, path, since):
        record = json.loads(text)
        if record.get("accepted_native") != 5 or record.get("native_failures") != 0:
            continue
        if not record.get("finite_middle_enumeration", {}).get("complete"):
            continue
        scale = record.get("scale", {}).get("records", [])
        descent = record.get("constant_extension", {}).get("records", [])
        if scale:
            value = max((r["n"] for r in scale if r.get("d") == 1), default=None)
            emit("koblitz_modular.formal_recovery_max_cyclic_length", value,
                 date=date, problem=P_IC, unit="formal cyclic length", better="neutral",
                 label="Certified generalized recovery family; larger-n geometric transfers not constructed",
                 source=f"{path}@{commit}")
        if descent:
            value = max(r["absolute_algebra_degree"] for r in descent)
            emit("koblitz_modular.ordinary_kernel_max_absolute_algebra_degree", value,
                 date=date, problem=P_IC, unit="dimension over F2", better="neutral",
                 label="Actual ordinary finite kernel algebra; no Jacobian image or IC-rank claim",
                 source=f"{path}@{commit}")


def ghs_ipsec_archive(ref, since):
    """Export recorded archive counters; no cryptographic computation or estimates."""
    path = "research/ghs_ipsec_isogeny_class_20261023/historical_python/search_snapshot.json"
    txt = show(ref, path)
    if not txt:
        return
    data = json.loads(txt)
    date = data.get("snapshot_date_utc")
    if not date or date < since:
        return
    for key in ("discovered", "screened", "expanded"):
        emit("ghs.ipsec155.archive." + key + "_frobenius_orbits",
             data.get("counters", {}).get(key), date=date,
             problem="ghs-ipsec155-isogeny-class", unit="Frobenius orbits",
             better="higher", label="Historical IPsec GHS archive: " + key + " orbits",
             source=path + "@" + ref)
def fall_degree(ref):
    """HKY last fall degree d_F of Weil-descended chained Semaev systems (unsatisfiable draws,
    research/fall_degree_bounds_20261008, E7 onward). Counts of recorded draws only; a draw not
    refuted at its cap is counted as censored, never as a value."""
    base = "research/fall_degree_bounds_20261008/"
    files = [f for f in ls(ref, base) if f.endswith(".jsonl") and (
        f.startswith(base + "e7/E7_") or f.startswith(base + "e8/E8_")
        or f == base + "e12/completed-20261028/E_3-24-7.jsonl"
        or ("/out/E_" in f and (f.startswith(base + "e9/") or f.startswith(base + "e10/") or f.startswith(base + "e12/"))))]
    draws = censored = 0
    max_n = min_censored_n = None
    for f in files:
        for line in (show(ref, f) or "").splitlines():
            if not line.startswith("{"):
                continue
            r = json.loads(line)
            if r.get("solutions") != 0 or "n_vars" not in r:
                continue
            draws += 1
            n = r["n_vars"]
            max_n = n if max_n is None else max(max_n, n)
            if r.get("d_f") is None:
                censored += 1
                min_censored_n = n if min_censored_n is None else min(min_censored_n, n)
    if not draws:
        return
    src = base + "{e7,e8,e9,e10,e12}"
    emit("fall_degree.draws_measured", draws, problem="fall-degree", unit="draws", label="Unsatisfiable chained Semaev draws with a recorded d_F (E7 onward)", source=src)
    emit("fall_degree.draws_censored", censored, problem="fall-degree", unit="draws", label="Draws whose closure did not reach 1 at its cap (d_F above the cap)", source=src)
    emit("fall_degree.max_n_vars_measured", max_n, problem="fall-degree", unit="variables", better="higher", label="Largest N with a recorded d_F draw", source=src)
    emit("fall_degree.min_n_vars_censored", min_censored_n, problem="fall-degree", unit="variables", label="Smallest N with a draw censored above its cap", source=src)


def curve_traits(ref):
    """End(E) and Frobenius-discriminant status counts in the committed curve-trait catalogue
    (docs/curves/traits.json, built by curve_traits from the registry and the factor hints)."""
    path = "docs/curves/traits.json"
    txt = show(ref, path)
    if not txt:
        return
    curves = json.loads(txt).get("curves", [])
    end = {}
    for r in curves:
        st = (r.get("endomorphism") or {}).get("status")
        end[st] = end.get(st, 0) + 1
    unfactored = sum(1 for r in curves if (r.get("frobenius") or {}).get("status") == "bounded")
    hints = sum(1 for l in (show(ref, "docs/curves/factor-hints.txt") or "").splitlines() if l.strip().isdigit())
    emit("curve_traits.curves", len(curves), problem="curve-traits", unit="curves", label="Curves in the trait catalogue", source=path)
    for st, better, label in (
        ("proved", "neutral", "Curves with End(E) proved"),
        ("probable", "neutral", "Curves with End(E) exact if every probable prime under it is prime"),
        ("bounded", "lower", "Curves with End(E) only bounded (open volcano levels)"),
        ("unknown", "lower", "Curves with End(E) unknown (Frobenius discriminant not factored)"),
    ):
        emit(f"curve_traits.end.{st}", end.get(st, 0), problem="curve-traits", unit="curves", better=better, label=label, source=path)
    emit("curve_traits.disc_unfactored", unfactored, problem="curve-traits", unit="curves", better="lower",
         label="Curves whose Frobenius discriminant has an unsplit composite", source=path)
    emit("curve_traits.factor_hints", hints, problem="curve-traits", unit="primes", better="neutral",
         label="Proved primes in docs/curves/factor-hints.txt", source="docs/curves/factor-hints.txt")


def pencil_gate_observations(ref, since):
    """Copy committed native gate counts; do not derive costs or clock admission."""
    path = "research/pencil_large_prime_20261029/validation/actual_gate_results_20261030/analysis-receipt.json"
    for date, commit, text in file_history(ref, path, since):
        record = json.loads(text)
        if record.get("schema") != "pencil-actual-gate-analysis-receipt/v1":
            continue
        for field, unit in (
            ("observed_executions", "execution records including warmups"),
            ("observed_warmup_executions", "warmup execution records"),
        ):
            emit("pencil.p739_gate." + field, record.get(field), date=date,
                 problem=P_IC, unit=unit, better="neutral",
                 label="Recorded synthetic p739 gate; no wall-time qualification",
                 source=f"{path}@{commit}")
        if record.get("all_expected_records_present") is True:
            emit("pencil.p739_gate.observed_workloads", record.get("expected_workloads"),
                 date=date, problem=P_IC, unit="distinct prescribed workloads",
                 better="neutral", label="Complete 60-target gate inventory; not the 1260-target cohort",
                 source=f"{path}@{commit}")
def ic_aimed_gather(ref, since):
    """The aimed-subset gather component (a stage measurement, not a whole-pipeline row):
    the 42-round paired collect-phase ratio main / candidate and the lower end of its
    corrected 95% interval, with the same-session A/A's upper end beside it."""
    path = "research/ic_aimed_gather_20261023/aa2_20261029/summary-corrected.json"
    for date, commit, text in file_history(ref, path, since):
        s = json.loads(text).get("sessions", {}).get("2026-10-29", {})
        ab, aa = s.get("ab_collect", {}), s.get("aa_collect", {})
        src = f"{path}@{commit}"
        emit("ic_component.aimed_gather.collect_ratio", ab.get("median"), date=date, problem=P_IC,
             unit="ratio", better="higher", label="IC collect phase, main / aimed-gather candidate, median of 42 paired rounds (stage)",
             source=src)
        emit("ic_component.aimed_gather.collect_ratio_ci95_lo", (ab.get("ci95") or {}).get("lo"), date=date, problem=P_IC,
             unit="ratio", better="higher", label="IC collect phase, main / candidate: lower end of the corrected 95% interval (stage)",
             source=src)
        emit("ic_component.aimed_gather.aa_ci95_hi", (aa.get("ci95") or {}).get("hi"), date=date, problem=P_IC,
             unit="ratio", better="lower", label="IC collect phase, same-session A/A upper end of the corrected 95% interval (stage)",
             source=src)


def ic_stride_renew(ref, since):
    """Prime-field IC baseline, relation targets stride-renew against walk
    (XP-20261029-stride-renew-prime), per size: the measured ratio
    sum S_srenew / sum S_walk and the distance remaining to the matched rho,
    sum S_srenew / sum S_rho-neg, at each 5a band weight, with the upper end
    of each recorded 95% cluster-bootstrap interval. Values are the `ops`
    block `ecbench compare` recorded; nothing is recomputed. 20 and 28 bits
    are validated improvements; 24 and 32 bits are nulls."""
    study = "research/ic_stride_renew_prime_20261029"
    for bits in (20, 24, 28, 32):
        for w in ("0", "0.1", "1"):
            for pair, name, label in (
                    ("walk__srenew", "srenew_over_walk", "stride-renew / walk (the baseline target source)"),
                    ("rho-neg__srenew", "srenew_over_rho", "stride-renew / matched rho.negation (distance remaining)")):
                path = f"{study}/P{bits}/analysis/compare-{pair}-w{w}.json"
                for date, commit, text in file_history(ref, path, since):
                    ops = json.loads(text).get("ops", {})
                    ci = ops.get("ci95_bootstrap") or [None, None]
                    metric = f"ic_baseline.stride_renew.p{bits}.{name}.w{w}"
                    what = f"Prime-field IC {bits}-bit, {label}, sum S at w = {w}"
                    src = f"{path}@{commit}"
                    emit(metric, ops.get("ratio_b_over_a"), date=date, problem=P_IC, unit="ratio of S",
                         better="lower", label=what, source=src)
                    emit(f"{metric}.ci95_hi", ci[1], date=date, problem=P_IC, unit="ratio of S",
                         better="lower", label=f"{what}: upper end of the 95% cluster-bootstrap interval",
                         source=src)
def ic_packed_filter(ref, since):
    """The membership filter on the packed pair table (a wall component, not a whole-pipeline row):
    at 32 bits, the corrected whole-solve wall per charged GAE dgbf / dgb and its 95% upper end,
    from the native `ecbench compare` output; beside it the counted distance to the same-session
    rho.negation at w = 0, copied from the validator's j4.json."""
    study = "research/ic_packed_filter_20261029"
    path = f"{study}/P32/wall/analysis/compare-dgb__dgbf-w0.json"
    for date, commit, text in file_history(ref, path, since):
        w = json.loads(text).get("wall", {})
        src = f"{path}@{commit}"
        emit("ic_component.packed_filter.p32.wall_ratio", w.get("corrected_ratio"), date=date, problem=P_IC,
             unit="ratio", better="lower", label="IC packed-table filter, corrected wall per charged GAE dgbf / dgb, 32 bits (component)",
             source=src)
        emit("ic_component.packed_filter.p32.wall_ratio_ci95_hi", (w.get("corrected_ci95") or [None, None])[1], date=date,
             problem=P_IC, unit="ratio", better="lower",
             label="IC packed-table filter, upper end of the corrected 95% interval, 32 bits (component)", source=src)
    path = f"{study}/validation/code/out/j4.json"
    for date, commit, text in file_history(ref, path, since):
        j = json.loads(text).get("P32-counted", {}).get("dgbf/rho-neg", {}).get("0.0", {})
        emit("ic_component.packed_filter.p32.dgbf_over_rho_neg_w0", j.get("ratio_b_over_a"), date=date, problem=P_IC,
             unit="ratio", better="lower", label="IC packed-table filter, counted S' dgbf / rho-neg at w = 0, 32 bits (distance remaining)",
             source=f"{path}@{commit}")


def explicit_gpu_frontier(ref, since, study="research/explicit_relations_e2e_20261030",
                          metric_prefix="gpu.explicit_relations"):
    """Exact completed-panel counts; no timing or global-maximum claims."""
    revision = _git("rev-parse", ref).strip()[:12]
    paths = [p for p in ls(ref, study) if p.endswith("/coverage.json")]
    requested = [f"{p.rsplit('/', 1)[0]}/{name}" for p in paths
                 for name in ("coverage.json", "export.json", "frontier.txt")]
    # One Git process avoids per-file process and remote-filesystem overhead.
    batch = subprocess.run(["git", "-C", str(REPO), "cat-file", "--batch"],
                           input="".join(f"{ref}:{p}\n" for p in requested).encode(),
                           capture_output=True, check=True).stdout
    blobs, offset = {}, 0
    for path in requested:
        end = batch.index(b"\n", offset)
        header = batch[offset:end].split()
        offset = end + 1
        if header[-1] == b"missing":
            continue
        if len(header) != 3 or header[1] != b"blob":
            raise ValueError(f"invalid committed GPU source: {path}")
        size = int(header[2])
        blobs[path] = batch[offset:offset + size].decode()
        if batch[offset + size:offset + size + 1] != b"\n":
            raise ValueError(f"truncated committed GPU source: {path}")
        offset += size + 1
    for path in paths:
        directory = path.rsplit("/", 1)[0]
        name = directory.rsplit("/", 1)[-1]
        if not name.startswith("results-v") or not name[9:].isdigit():
            continue
        coverage_text = blobs.get(path)
        export_text = blobs.get(f"{directory}/export.json")
        if not coverage_text or not export_text:
            continue
        coverage, export = json.loads(coverage_text), json.loads(export_text)
        date = export.get("created", "")[:10]
        if len(date) != 10 or date < since:
            continue
        runs = export.get("runs", [])
        verified = sum(r.get("status") == "succeeded" and
                       r.get("verification", {}).get("status") == "verified" for r in runs)
        if len(runs) != coverage.get("attempted") or verified != coverage.get("verified_recoveries"):
            raise ValueError(f"inconsistent completed GPU panel: {path}")
        prefix = f"{metric_prefix}.{name[8:]}"
        source = f"{path}@{revision}"
        for suffix, value, label in (
            ("attempted", coverage["attempted"], "recorded executions"),
            ("verified_recoveries", verified, "fresh CPU-replayed recoveries"),
            ("timeouts", sum(r.get("status") == "timeout" for r in runs), "retained solve timeouts"),
        ):
            emit(f"{prefix}.{suffix}", value, date=date, problem="gpu-generic-decomposition",
                 unit="count", better="neutral", label=f"GPU {name}: {label}; fixed bounded panel, L0",
                 source=source)
        frontier = blobs.get(f"{directory}/frontier.txt")
        if frontier:
            key, _, value = frontier.strip().partition("=")
            if key == "largest_complete_bits" and value.isdigit():
                emit(f"{prefix}.complete_field_bits", int(value), date=date,
                     problem="gpu-generic-decomposition", unit="field bits", better="neutral",
                     label=f"GPU {name}: complete two-target rung under fixed limits; not a global maximum",
                     source=f"{directory}/frontier.txt@{revision}")



def explicit_gpu_profile(ref, since):
    """Committed diagnostic coverage only; no recovery or timing promotion."""
    study = "research/explicit_relations_profile_20261031"
    revision = _git("rev-parse", ref).strip()[:12]
    for version in (1, 2):
        path = f"{study}/results-v{version}/export.json"
        text = show(ref, path)
        if text is None:
            continue
        export = json.loads(text)
        date = export.get("created", "")[:10]
        if len(date) != 10 or date < since:
            continue
        runs = export.get("runs", [])
        if len(runs) != export.get("flow", {}).get("attempted"):
            raise ValueError(f"inconsistent GPU profile coverage: {path}")
        verified = [r for r in runs if r.get("status") == "succeeded" and
                    r.get("verification", {}).get("status") == "verified"]
        if version == 1:
            samples = (
                ("verified_cells", len(verified), "byte-exact query replay cells"),
                ("verified_queries", sum(r["measurements"]["counted"]["verified_queries"]
                                         for r in verified), "byte-exact query replies"),
            )
        else:
            samples = (
                ("timeline_profiles", sum(r["arm"] == "t" for r in verified),
                 "successful Nsight Systems traces"),
                ("counter_unavailable", sum(r["measurements"]["counters"].get("native_status")
                                             == "unsupported" for r in runs),
                 "retained unavailable hardware-counter profiles"),
            )
        for suffix, value, label in samples:
            emit(f"gpu.explicit_relations.profile.v{version}.{suffix}", value,
                 date=date, problem="gpu-query-diagnostics", unit="count",
                 better="neutral", label=f"GPU profile v{version}: {label}; fixed prefixes",
                 source=f"{path}@{revision}")


def explicit_gpu_fullcache(ref, since):
    """Read both committed strata; retain preflight failures separately."""
    study = "research/explicit_relations_fullcache_20261101"
    revision = _git("rev-parse", ref).strip()[:12]
    for path in ls(ref, study):
        directory, _, name = path.rpartition("/")
        version = directory.rsplit("/", 1)[-1]
        if not version.startswith("results-v") or not version[9:].isdigit():
            continue
        if name not in ("failure.json", "export-small.json", "export.json"):
            continue
        record = json.loads(show(ref, path))
        date = record.get("created", record.get("observed_at", ""))[:10]
        if len(date) != 10 or date < since:
            continue
        prefix = f"gpu.explicit_relations.fullcache.{version[8:]}"
        if name == "failure.json":
            if record.get("kind") != "preflight_failure" or record.get("attempted_recovery_cells") != 0:
                raise ValueError(f"invalid GPU preflight record: {path}")
            samples = [("preflight_failures", 1, "retained preflight failure; zero recovery attempts")]
        else:
            runs = record.get("runs", [])
            attempted = sum(r.get("attempts", 0) >= 1 for r in runs)
            if attempted != record.get("flow", {}).get("attempted"):
                raise ValueError(f"inconsistent GPU full-cache coverage: {path}")
            protocol_path = posixpath.normpath(f"{directory}/{record['protocol']['path']}")
            protocol = json.loads(show(ref, protocol_path))
            sample = protocol["sample_size"]
            planned = len(protocol["arms"]) * sample["instances"] * (
                sample["replicates"] + sample.get("warmups", 0))
            if attempted > planned:
                raise ValueError(f"GPU full-cache attempts exceed protocol: {path}")
            prefix += ".small" if name == "export-small.json" else ".large"
            samples = [
                ("planned", planned, "protocol-planned executions"),
                ("attempted", attempted, "recorded complete-recovery executions"),
                ("verified_recoveries", sum(r.get("status") == "succeeded" and
                    r.get("verification", {}).get("status") == "verified" for r in runs),
                 "fresh CPU-replayed recoveries"),
                ("timeouts", sum(r.get("status") == "timeout" for r in runs),
                 "retained solve timeouts"),
                ("failed", sum(r.get("status") == "failed" for r in runs),
                 "retained failed or resource-limited executions"),
                ("interrupted", sum(r.get("status") == "interrupted" for r in runs),
                 "retained interrupted executions; no complete clock"),
                ("not_attempted", planned - attempted,
                 "planned cells not started after infrastructure stop"),
            ]
        for suffix, value, label in samples:
            emit(f"{prefix}.{suffix}", value, date=date,
                 problem="gpu-generic-decomposition", unit="count", better="neutral",
                 label=f"Full-cache {version}: {label}; fixed bounded panel, L0",
                 source=f"{path}@{revision}")


def n83_d18_vsids_gate(ref, since):
    path = ("research/koblitz_n83_factor_base_sweep_20261008/verification/"
            "d18-full-orbit-20261025/ordered-cms-vsids-20261114/evidence/audit.json")
    for date, commit, text in file_history(ref, path, since):
        record = json.loads(text)
        if record.get("schema") != "n83.d18-vsids-raw-audit/v1":
            continue
        if record.get("status") != "PASS_CENSORED_NATURAL":
            continue
        positive = record.get("positive", {})
        natural = record.get("natural", {})
        if positive.get("status") != "SAT_PENDING_XCNF_REPLAY" or natural.get("status") != "INDETERMINATE":
            continue
        source = f"{path}@{commit}"
        emit("n83.a0.d18_vsids.positive_conflicts", positive.get("conflicts"),
             date=date, problem=P_IC, unit="conflicts", better="neutral",
             label="Constructed D18 positive, VSIDS-only branching; L0 local, PCC unverified",
             source=source)
        emit("n83.a0.d18_vsids.natural_censored_queries", 1,
             date=date, problem=P_IC, unit="queries", better="neutral",
             label="One public natural D18 query capped without a model; no relation-yield estimate, PCC unverified",
             source=source)


def vieta_component(ref, since):
    """Export stored native observations; censored records do not imply admission."""
    for slug in ("20261115T2104Z-vieta-coset-local-scale",
                 "20261115T2147Z-vieta-three-fixture-repair",
                 "20261116T1553Z-vieta-polynomial-backends",
                 "20261116T1646Z-vieta-polynomial-registration",
                 "20261116T1938Z-vieta-half-gcd-rational"):
        path = f"benchmarks/records/{slug}.json"
        for date, commit, text in file_history(ref, path, since):
            record = json.loads(text)
            for metric in record.get("metrics", []):
                emit(f"vieta.component.{metric['name']}", metric.get("value"),
                     date=date, problem=("vieta-rational-component" if slug == "20261116T1938Z-vieta-half-gcd-rational" else "vieta-coset-component"),
                     unit=metric.get("unit", ""), better="neutral",
                     label="Generic-reference operation counts; censored epoch, PCC unverified",
                     source=f"{path}@{commit}")


def vieta_native_speedup(ref, since):
    """Copy frozen Rust medians only: no Python estimates or timing admission."""
    # Git date-only --since retains the current time; use the UTC day boundary.
    since_day = since + "T00:00:00Z" if len(since) == 10 else since
    root = "research/vieta_coset_rust_20261115/speedup-20261117/evidence"
    for panel, filename in (("primary", "primary-summary.json"),
                            ("budget8b", "budget-summary.json")):
        path = f"{root}/{filename}"
        for date, commit, text in file_history(ref, path, since_day):
            data = json.loads(text)
            source = f"{path}@{commit}"
            emit(f"vieta.native.{panel}.failed_calls", data.get("failed"),
                 date=date, problem="vieta-relation-component", unit="calls",
                 better="neutral", label="Stored failed-call count; PCC unverified",
                 source=source)
            for group in data.get("groups", []):
                identity = group["group"].replace(":", "_").replace("-", "_")
                ratio = group["paired_ratios"].get("newton/fiber-half:cold_ns", {})
                if "median" in ratio:
                    emit(f"vieta.native.{panel}.{identity}.cold_newton_ratio",
                         ratio["median"], date=date,
                         problem="vieta-relation-component", unit="ratio",
                         better="higher",
                         label="Stored native paired median, full cold; below L2, PCC unverified",
                         source=source)
                query = group["arms"].get("fiber-half", {}).get("query_work_muls", {})
                if "median" in query:
                    emit(f"vieta.native.{panel}.{identity}.query_muls",
                         query["median"], date=date,
                         problem="vieta-relation-component", unit="field multiplications",
                         better="lower",
                         label="Stored native evaluator query median; native field constructor ops unpriced, PCC unverified",
                         source=source)


def trace_local_runtime(ref, since):
    """Export already-computed native observations, without re-estimating them."""
    path = "research/trace_incidence_20261116/measure_20261117/results/report-data.json"
    for date, commit, text in file_history(ref, path, since):
        data = json.loads(text)
        source = f"{path}@{commit}"
        for row in data.get("table", []):
            if row.get("B") != 128:
                continue
            arm = row["arm"]
            if arm not in ("known", "compose", "pairs", "first-bloom", "rho"):
                continue
            emit(f"trace.local.b128.{arm.replace('-', '_')}.wall_s",
                 row["wall_seconds"]["median"], date=date,
                 problem="prime-labelled-pool-recovery", unit="wall_s", better="neutral",
                 label="B128 complete target median; shared local host, PCC unverified",
                 source=source)
        for comparison in ("pairs/first-bloom", "window-horner/compose", "first-bloom/rho"):
            metric = comparison.replace("-", "_").replace("/", "_over_")
            emit(f"trace.local.b128.{metric}.paired_ratio",
                 data["paired_completed_only"][comparison]["128"]["wall_ratio"]["median"],
                 date=date, problem="prime-labelled-pool-recovery", unit="ratio", better="neutral",
                 label="Median of paired completed-target ratios; local provisional, PCC unverified",
                 source=source)



def trace_complete_cost(ref, since):
    """Copy native stored observations; shared-host wall data are provisional."""
    root = "research/trace_incidence_20261116/setup_20261123/results"
    since_day = since + "T00:00:00Z" if len(since) == 10 else since
    for stage, filename in (("setup", "summary-a1.json"),
                            ("target", "summary-target-a1.json"),
                            ("progression", "summary-ap-a1.json"),
                            ("holdout", "summary-holdout-a1.json"),
                            ("flat", "summary-flat-a1.json"),
                            ("field", "summary-field-a1.json"),
                            ("scaling", "summary-scaling-a1.json"),
                            ("hot", "summary-hot-a1.json")):
        path = f"{root}/{filename}"
        for date, commit, text in file_history(ref, path, since_day):
            data = json.loads(text)
            source = f"{path}@{commit}"
            size = "640" if stage in ("scaling", "hot") else "128"
            for group, row in data.get("groups", {}).items():
                if not group.endswith("/" + size):
                    continue
                arm = group.rsplit("/", 1)[0].replace("/", "_").replace("-", "_")
                prefix = f"trace.complete.{stage}.b{size}.{arm}"
                emit(prefix + ".wall_s", row["complete_wall_s"]["median"],
                     date=date, problem="prime-labelled-pool-recovery",
                     unit="wall_s", better="neutral",
                     label="Stored complete-adapter median; includes bounded censors; local PCC unverified",
                     source=source)
                emit(prefix + ".mean_wall_s", row["complete_wall_s"]["mean"],
                     date=date, problem="prime-labelled-pool-recovery",
                     unit="wall_s", better="neutral",
                     label="Stored native complete-cost mean; bounded censors retained, PCC unverified",
                     source=source)
                emit(prefix + ".censored", row.get("censored"), date=date,
                     problem="prime-labelled-pool-recovery", unit="target-round units",
                     better="neutral", label="Retained bounded censors; PCC unverified",
                     source=source)
            for group, row in data.get("target_cluster_mean_ratios", {}).items():
                reference = "native-tuned64" if stage == "hot" else "current-tuned8"
                if not group.endswith("_over_" + reference + "/" + size):
                    continue
                arm = group.split("_over_", 1)[0].replace("-", "_")
                reference_id = "native_rho64" if stage == "hot" else "rho8"
                prefix = f"trace.complete.{stage}.b{size}.{arm}.over_{reference_id}"
                for suffix, field in (("mean_ratio", "ratio"),
                                      ("upper95", "bootstrap_q95")):
                    emit(prefix + "." + suffix, row[field], date=date,
                         problem="prime-labelled-pool-recovery", unit="cost_ratio",
                         better="neutral",
                         label="Stored native cluster ratio; fixed curves, bounded costs; PCC unverified",
                         source=source)


def relation_native_symbolic_inventory(ref, since):
    """Stored exact diagnostic counts; no runtime/degree or improvement metric."""
    path = "research/relation_native_symbolic_inventory_20261215/CENSUS_ANALYSIS_V1.json"
    for date, commit, text in file_history(ref, path, since):
        data = json.loads(text)
        if data.get("schema") != "independent-stored-native-census-readback/v1" or data.get("clock_observations") != 0:
            continue
        source = f"{path}@{commit}"
        for key in ("configurations_verified", "independent_stored_proof_replays"):
            emit(f"relation.native_symbolic_inventory.{key}", data.get(key), date=date,
                 problem="fixed-six-native-symbolic-diagnostic", unit="configurations", better="neutral",
                 label="Executed fixed-six diagnostic coverage; no timing or degree claim", source=source)
        for row in data.get("groups", []):
            prefix = f"relation.native_symbolic_inventory.p{row['prime']}.n{row['n']}.{row['native_kind']}"
            for bound in ("min", "max"):
                for key in ("requests", "distinct_requests", "repeated_shift_terms", "requested_shift_terms"):
                    emit(f"{prefix}.{key}.{bound}", row[f"counts_{bound}"].get(key), date=date,
                         problem="fixed-six-native-symbolic-diagnostic", unit="requests", better="neutral",
                         label="Stored native-scope frequency; coefficients/checks remain charged", source=source)


def relation_fusion_observations(ref, since):
    """Export raw declared-call observations, without computing ratios."""
    path = "research/relation_fusion_20261117/CANDIDATE_SUMMARY_84.json"
    for date, commit, text in file_history(ref, path, since):
        data = json.loads(text)
        for row in data.get("outcomes", []):
            if row.get("status") != "complete":
                continue
            key = f"p{row['prime']}.n{row['n']}.{row['kind']}.{row['kernel']}"
            emit(f"relation.fusion.scan.{key}.parent_ns", row["parent_ns"], date=date,
                 problem="complete-certificate-replay", unit="ns", better="neutral",
                 label="Single declared call including controller replay; PCC unverified",
                 source=f"{path}@{commit}")


def relation_fusion_repeated(ref, since):
    """Export recorded component medians with their actual admission status."""
    path = "research/relation_fusion_20261117/MATCHED_ANALYSIS_85.json"
    for date, commit, text in file_history(ref, path, since):
        data = json.loads(text)
        for case in data.get("cases", []):
            for arm in case.get("arms", []):
                key = f"p{case['prime']}.n{case['n']}.{arm['arm']}"
                emit(f"relation.fusion.repeated.{key}.parent_ns", arm["median_parent_ns"],
                     date=date, problem="complete-certificate-replay", unit="ns", better="neutral",
                     label="Five-call median; contended85, no timing admission; PCC unverified",
                     source=f"{path}@{commit}")


def relation_fusion_root_dag(ref, since):
    """Export the recorded96 medians; no admitted improvement is implied."""
    path = "research/relation_fusion_20261117/ROOT_DAG_ANALYSIS_96.json"
    for date, commit, text in file_history(ref, path, since):
        data = json.loads(text)
        for case in data.get("cases", []):
            for arm in case.get("arms", []):
                key = f"p{case['prime']}.n{case['n']}.{arm['arm']}"
                emit(f"relation.fusion.root_dag.{key}.parent_ns", arm["median_parent_ns"],
                     date=date, problem="complete-certificate-replay", unit="ns", better="neutral",
                     label="Five-call96 median; no gain admitted beyond A/A; PCC unverified",
                     source=f"{path}@{commit}")


def fixed_lucas_conductor(ref, since):
    """Track recorded conductor primes separately from evaluated crossings."""
    cases = ((7351, "published-lucas-20261118"),
             (9551, "published-lucas-9551-20261118"))
    for index, directory in cases:
        path = f"research/prime_conductor_gap80_20261031/{directory}/summary.json"
        for date, commit, text in file_history(ref, path, since):
            data = json.loads(text)
            if (data.get("schema") != "fixed-lucas-qualification/v1"
                    or data.get("fixed_published_index") != index
                    or data.get("certificate_generated") is not True
                    or data.get("certificate_replayed") is not True
                    or data.get("changed_subject_reject") is not True):
                continue
            emit(f"conductor.fixed_lucas.n{index}.prime_bits", data.get("conductor_bits"),
                 date=date, problem="ordinary-prime-conductor-crossing", unit="bits",
                 better="higher",
                 label="Fixed Frobenius conductor prime; no evaluated crossing; PCC unverified",
                 source=f"{path}@{commit}")


def evaluated_prime_end_conductor(ref, since):
    """Copy completed crossing certificates, separate from Frobenius parameters."""
    cases = (
        (40, "841409508619", "rust-local-20261130/conductor40-certificate.json"),
        (42, "3124112184107", "rust-candidate42-20261130/conductor42-certificate.json"),
        (44, "12201618579739", "rust-candidate44-20261130/conductor44-certificate.json"),
    )
    for bits, ratio, relative in cases:
        path = f"research/prime_conductor_gap80_20261031/{relative}"
        for date, commit, text in file_history(ref, path, since):
            data = json.loads(text)
            if (data.get("schema") != "conductor.evaluated-crossing-evidence/v1"
                    or data.get("prime_End_conductor_ratio") != ratio
                    or data.get("source_End_conductor") != "1"
                    or data.get("target_End_conductor") != ratio
                    or data.get("explicit_quotient_and_nonkernel_images") != 3
                    or data.get("independently_checked_normalized_dual_compositions") != 3
                    or data.get("prime_ratio_bits") != bits):
                continue
            emit("conductor.evaluated_prime_end_ratio.bits", data["prime_ratio_bits"],
                 date=date, problem="ordinary-prime-conductor-crossing", unit="bits",
                 better="higher", label="Actual quotient and three PARI-checked dual compositions; PCC unverified",
                 source=f"{path}@{commit}")

    # Forward milestones remain separate from full dual/endpoint evidence.
    forward_cases = (
        (42, "3124112184107", "rust-candidate42-20261130/forward42-evidence.json"),
        (44, "12201618579739", "rust-candidate44-20261130/forward44-evidence.json"),
    )
    for bits, ratio, relative in forward_cases:
        path = f"research/prime_conductor_gap80_20261031/{relative}"
        for date, commit, text in file_history(ref, path, since):
            data = json.loads(text)
            if (data.get("schema") != "conductor.evaluated-forward-evidence/v1"
                    or data.get("prime_End_conductor_ratio") != ratio
                    or data.get("source_End_conductor") != "1"
                    or data.get("target_End_conductor") != ratio
                    or data.get("explicit_quotient_and_nonkernel_images") != 3
                    or data.get("independent_main_check_passed") is not True
                    or data.get("prime_ratio_bits") != bits):
                continue
            emit("conductor.evaluated_forward_prime_end_ratio.bits", data["prime_ratio_bits"],
                 date=date, problem="ordinary-prime-conductor-crossing", unit="bits",
                 better="higher", label="Actual quotient and three PARI-checked forward images; full-cycle status separate; PCC unverified",
                 source=f"{path}@{commit}")


def conductor_preinverse_controls(ref, since):
    """Copy declared completed control counts; never infer timing admission."""
    path = "research/prime_conductor_gap80_20261031/rust-preinverse-reduction-20261130/qualified-controls.json"
    for date, commit, text in file_history(ref, path, since):
        data = json.loads(text)
        if (data.get("schema") != "conductor.preinverse-qualified-controls/v1"
                or data.get("corrected_replay") != "polycheck-b"
                or data.get("generic_default") is not True):
            continue
        for field, suffix, label in (
                ("independent_PARI_polynomial_cases", "pari_polynomial_cases", "Independent PARI polynomial cases"),
                ("complete_map_mode_panels", "complete_map_mode_panels", "Completed frozen full-map mode panels"),
                ("full33_point_repeats", "full33_point_repeats", "Full33-image exact-reference construction repeats")):
            emit(f"conductor.preinverse_controls.{suffix}", data.get(field),
                 date=date, problem="ordinary-prime-conductor-crossing", unit="count",
                 better="neutral", label=label + "; timing unadmitted, PCC unverified",
                 source=f"{path}@{commit}")


def conductor_measured_endpoints(ref, since):
    """Recorded endpoint work counts only; independent of conductor-gap size."""
    for bits, expected in [(42, "3124112184107"), (44, "12201618579739")]:
        path = f"research/prime_conductor_gap80_20261031/rust-candidate{bits}-20261130/endpoint{bits}-evidence.json"
        for date, commit, text in file_history(ref, path, since):
            data = json.loads(text)
            if (data.get("schema") != "conductor.measured-endpoints-evidence/v1"
                    or data.get("independent_PARI_replay_passed") is not True
                    or data.get("prime_End_conductor_ratio") != expected):
                continue
            for field in ("measured_targets", "measured_rounds", "native_recovered_including_warmup_AA", "scalar_multiplications_including_warmup"):
                emit(f"conductor.endpoint{bits}.{field}", data.get(field),
                     date=date, problem="ordinary-prime-conductor-crossing", unit="count",
                     better="neutral", label="Recorded endpoint panel count; L0 wall unadmitted, PCC unverified",
                     source=f"{path}@{commit}")


def conductor_compact_point_qualification(ref, since):
    """Exact independently replayed point-control counts, not an End crossing."""
    path = "research/prime_conductor_gap80_20261031/rust-compact-point-20261130/results-v2-b/evidence.json"
    for date, commit, text in file_history(ref, path, since):
        data = json.loads(text)
        if (data.get("schema") != "conductor.compact-point-qualification/v1"
                or data.get("status") != "passed"
                or data.get("independent_replay_passed") is not True):
            continue
        for field in ("contexts", "point_queries", "finite_roundtrips", "origin_queries",
                      "altered_root_rejections", "malformed_api_rejections"):
            emit(f"conductor.compact_point.{field}", data.get(field),
                 date=date, problem="ordinary-prime-conductor-crossing", unit="count",
                 better="neutral", label="Replayed compact-point control count; global End and endpoint timing separate; PCC unverified",
                 source=f"{path}@{commit}")


def conductor_compact_parameter80_endpoints(ref, since):
    """Replayed work counts, separate from certified End ratios and timing ranks."""
    path = "research/prime_conductor_gap80_20261031/rust-compact-endpoints-20261130/endpoint80-compact-evidence.json"
    for date, commit, text in file_history(ref, path, since):
        data = json.loads(text)
        if (data.get("schema") != "conductor.compact-endpoint-measurement/v1"
                or data.get("independent_replay_passed") is not True
                or data.get("parameter_prime") != "604462909808096348171963"
                or data.get("parameter_bits") != 80 or data.get("subgroup_bits") != 32):
            continue
        for field in ("measured_targets", "measured_rounds", "raw_rows",
                      "native_recovered_including_warmup_AA",
                      "scalar_multiplications_including_warmup",
                      "compact_scalar_lifts_including_warmup",
                      "paired_solver_core_checks", "paired_scalar_core_checks",
                      "independent_endpoint_checks", "independent_compact_checks"):
            emit(f"conductor.compact_parameter80.{field}", data.get(field),
                 date=date, problem="ordinary-prime-conductor-crossing", unit="count",
                 better="neutral", label="Replayed compact panel count; 80-bit prime parameter/32-bit subgroup; End certificate separate, L0 clocks unadmitted; PCC unverified",
                 source=f"{path}@{commit}")



def conductor_compact_global_binding(ref, since):
    """Exact geometry/divisor counts; unreviewed End inference is not a gap record."""
    path = "research/prime_conductor_gap80_20261031/rust-compact-global-certificate-20261130/evidence.json"
    for date, commit, text in file_history(ref, path, since):
        data = json.loads(text)
        if (data.get("schema") != "conductor.compact-global-binding/v1"
                or data.get("controls_passed") is not True
                or data.get("parameter_prime") != "604462909808096348171963"):
            continue
        for field in ("actual_miller_prefixes", "exact_cubic_norm_identities",
                      "changed_input_rejections", "degree3_polynomial_identities",
                      "degree3_point_checks", "degree3_group_pairs",
                      "degree5_horizontal_lines", "degree5_descending_lines"):
            emit(f"conductor.compact_geometry.{field}", data.get(field),
                 date=date, problem="ordinary-prime-conductor-crossing", unit="count",
                 better="neutral", label="Exact compact geometry control count; global proof independent review pending; not a certified End-gap or timing record",
                 source=f"{path}@{commit}")



def conductor_fixed80_multifield_qualification(ref, since):
    """Exact field/input controls; no promotion of conductor or timing records."""
    path = "research/prime_conductor_gap80_20261031/rust-compact-fields80-20261130/reports/qualification/qualification-evidence.json"
    for date, commit, text in file_history(ref, path, since):
        data = json.loads(text)
        if (data.get("schema") != "conductor.fixed80-multifield-qualification/v1"
                or data.get("all_qualification_passed") is not True
                or data.get("fixed_prime_parameter_bits") != 80
                or data.get("fixed_ECDLP_subgroup_bits") != 32):
            continue
        fields = data.get("fields", [])
        emit("conductor.fixed80_multifield.qualified_fields", len(fields),
             date=date, problem="ordinary-prime-conductor-crossing", unit="count",
             better="neutral", label="Additional fields with native and GP point qualification; global End proof review and full timings separate",
             source=f"{path}@{commit}")
        for field in fields:
            for name, unit in (("field_bits", "bits"),
                               ("native_constructor_queries", "count"),
                               ("native_Miller_steps", "count"),
                               ("new_random_targets", "count"),
                               ("new_origin_queries", "count"),
                               ("new_random_root_rejections", "count")):
                emit(f"conductor.fixed80_multifield.field{field['field_index']}.{name}",
                     field.get(name), date=date, problem="ordinary-prime-conductor-crossing",
                     unit=unit, better="neutral",
                     label="Verified additional-field control; fixed ell80/q32; field width is not certified End gap or ECDLP security",
                     source=f"{path}@{commit}")


def conductor_fixed80_multifield_endpoints(ref, since):
    """Copy native completed-work counts, separately from timing and End-gap series."""
    for run in ("20261130T1807Z", "20261130T1846Z"):
        path = f"research/prime_conductor_gap80_20261031/rust-compact-fields80-20261130/reports/run-{run}/endpoint-evidence.json"
        for date, commit, text in file_history(ref, path, since):
            data = json.loads(text)
            if (data.get("schema") != "conductor.fixed80-multifield-completed-endpoint/v1"
                    or data.get("execution_complete") is not True
                    or data.get("isogeny_parameter_bits") != 80
                    or data.get("ECDLP_subgroup_bits") != 32):
                continue
            for name in ("raw_rows", "recoveries_including_warmup_AA",
                         "scalar_calls_including_warmup", "compact_scalar_lifts_including_warmup",
                         "paired_solver_core_comparisons", "paired_scalar_core_comparisons"):
                emit(f"conductor.fixed80_multifield.field{data['field_index']}.endpoint.{name.lower()}",
                     data.get(name), date=date, problem="ordinary-prime-conductor-crossing",
                     unit="count", better="neutral",
                     label="Completed native and GP-replayed work count; fixed ell80/q32, L0 clocks unadmitted; End proof independent review open",
                     source=f"{path}@{commit}")


def conductor_compact120_qualification(ref, since):
    """Qualified construction counts only; no conductor-size or timing promotion."""
    path = "research/prime_conductor_gap80_20261031/rust-compact120-20261130/results/evidence.json"
    for date, commit, text in file_history(ref, path, since):
        data = json.loads(text)
        if (data.get("schema") != "conductor.compact120-qualified-construction/v1"
                or data.get("qualification_passed") is not True
                or data.get("parameter_prime_bits") != 120
                or data.get("ECDLP_subgroup_bits") != 32):
            continue
        for name in ("native_images", "independent_miller_steps",
                     "rejected_corrupted_roots", "native_miller_step_calls"):
            emit(f"conductor.compact120.qualification.{name}", data.get(name),
                 date=date, problem="ordinary-prime-conductor-crossing", unit="count",
                 better="neutral", label="Independently replayed compact-construction count; prime degree120/q32; global conductor review and endpoint measurements remain open",
                 source=f"{path}@{commit}")


def conductor_source_candidate_sizes(ref, since):
    """Native candidate sizes are separate from actually crossed End ratios."""
    path = "research/prime_conductor_gap80_20261031/rust-candidate44-20261130/native-candidate.json"
    for date, commit, text in file_history(ref, path, since):
        data = json.loads(text)
        if data.get("schema") != "conductor.native-coordinate-candidate/v1":
            continue
        for field in ("ell_bits", "field_bits", "r_bits"):
            emit(f"conductor.source_candidate.{field}", data.get(field),
                 date=date, problem="ordinary-prime-conductor-crossing", unit="bits",
                 better="neutral", label="Native coordinate candidate size; no evaluated crossing; PCC unverified",
                 source=f"{path}@{commit}")


def conductor_memory_frontier(ref, since):
    """Exact source-model bounds; neither RSS nor an evaluated crossing."""
    path = "research/prime_conductor_gap80_20261031/memory-frontier-20261118/summary.json"
    for date, commit, text in file_history(ref, path, since):
        data = json.loads(text)
        checks = data.get("native_integer_controls", {})
        if (checks.get("optimizer_equals_exhaustive") is not True
                or checks.get("all_bounds_hold") is not True
                or data.get("recorded_schedule_qualification", {}).get("passed") is not True):
            continue
        cases = data.get("target_cases", [])
        if not cases:
            continue
        case = cases[0]
        if (case.get("schema") != "complete-memory-frontier/v1"
                or case.get("ell") != "729845429276318409687041"
                or case.get("cap_bytes") != "137438953472"):
            continue
        for suffix, field, unit in (
            ("full_rectangle_min_slot_bytes", "all_window_single_rectangle_minimum_bytes", "bytes"),
            ("contexts_min_under_example_cap", "all_window_contexts_minimum_under_cap", "count"),
            ("rectangles_min_under_example_cap", "all_window_rectangles_minimum_under_cap", "count"),
        ):
            emit(f"conductor.pinned_evaluator.{suffix}", case.get(field),
                 date=date, problem="isogeny-construction-source-model", unit=unit,
                 better="neutral",
                 label="Exact necessary source-model bound; not RSS/timing/crossing; PCC unverified",
                 source=f"{path}@{commit}")


def ecc2k_halftrace_setup(ref, since):
    """Copy stored fixed-query instruction medians; producer evidence only."""
    path = "research/trace_zero_halftrace_elimination_20261123/summary.json"
    since_day = since + "T00:00:00Z" if len(since) == 10 else since
    for date, commit, text in file_history(ref, path, since_day):
        data = json.loads(text)
        for degree in (83, 131):
            for arm in ("baseline", "elimination", "baseline-aa"):
                cell = data.get("cells", {}).get(f"scale-n{degree}-d12-uniform/{arm}")
                if cell is None:
                    continue
                for phase, field in (("cold", "instructions"),
                                     ("setup", "setup_instructions"),
                                     ("oracle", "oracle_instructions")):
                    emit(f"ecc2k.halftrace.n{degree}.{arm.replace('-', '_')}.{phase}_ir",
                         cell["metrics"][field]["median"], date=date,
                         problem="ecc2k130-ic-halftrace-setup", unit="simulated instructions",
                         better="lower", label="Stored d12 uniform median; cold cache study, PCC unverified",
                         source=f"{path}@{commit}")


def ecc2k_cold50(ref, since):
    """Copy stored fixed-query medians; no re-estimation or admission."""
    path = "research/trace_zero_cold50_20261123/candidate3/summary.json"
    since_day = since + "T00:00:00Z" if len(since) == 10 else since
    for date, commit, text in file_history(ref, path, since_day):
        data = json.loads(text)
        for degree in (83, 131):
            for arm in ("baseline", "incumbent", "elimination"):
                cell = data.get("cells", {}).get(f"scale-n{degree}-d12-uniform/{arm}")
                if cell is None:
                    continue
                for phase, field in (("cold", "instructions"), ("setup", "setup_instructions"),
                                     ("oracle", "oracle_instructions")):
                    emit(f"ecc2k.cold50.n{degree}.{arm}.{phase}_ir",
                         cell["metrics"][field]["median"], date=date,
                         problem="ecc2k130-ic-cold50", unit="simulated instructions",
                         better="lower", label="Stored d12 uniform median; PCC unverified",
                         source=f"{path}@{commit}")


def ecc2k_cold50x(ref, since):
    """Copy stored fixed-query medians; no re-estimation or admission."""
    path = "research/trace_zero_cold50x_20261124/inline/summary.json"
    since_day = since + "T00:00:00Z" if len(since) == 10 else since
    for date, commit, text in file_history(ref, path, since_day):
        data = json.loads(text)
        for degree in (83, 131):
            for arm in ("baseline", "incumbent", "elimination"):
                cell = data.get("cells", {}).get(f"scale-n{degree}-d12-uniform/{arm}")
                if cell is None:
                    continue
                for phase, field in (("cold", "instructions"), ("setup", "setup_instructions"),
                                     ("oracle", "oracle_instructions")):
                    emit(f"ecc2k.cold50x.n{degree}.{arm}.{phase}_ir",
                         cell["metrics"][field]["median"], date=date,
                         problem="ecc2k130-ic-cold50x", unit="simulated instructions",
                         better="lower", label="Stored d12 uniform median; PCC unverified",
                         source=f"{path}@{commit}")


def ecc2k_cold15m(ref, since):
    """Copy stored fixed-query medians; no re-estimation or admission."""
    path = "research/trace_zero_cold15m_20261124/candidate3/summary.json"
    since_day = since + "T00:00:00Z" if len(since) == 10 else since
    for date, commit, text in file_history(ref, path, since_day):
        data = json.loads(text)
        for degree in (83, 131):
            for arm in ("baseline", "incumbent", "elimination"):
                cell = data.get("cells", {}).get(f"scale-n{degree}-d12-uniform/{arm}")
                if cell is None:
                    continue
                for phase, field in (("cold", "instructions"), ("setup", "setup_instructions"),
                                     ("oracle", "oracle_instructions")):
                    emit(f"ecc2k.cold15m.n{degree}.{arm}.{phase}_ir",
                         cell["metrics"][field]["median"], date=date,
                         problem="ecc2k130-ic-cold15m", unit="simulated instructions",
                         better="lower", label="Stored d12 uniform median; PCC unverified",
                         source=f"{path}@{commit}")


def p192_fixed_synthesis(ref, since):
    """Copy measured fixed-input replay costs; no historical-cost estimates."""
    path = "research/nist_cover_three_tests_20261116/synthesis_costs_20261126/summary.json"
    since_day = since + "T00:00:00Z" if len(since) == 10 else since
    for date, commit, text in file_history(ref, path, since_day):
        data = json.loads(text)
        for suffix, field, unit in (
                ("attempts", "attempt_count", "count"),
                ("complete_chains", "complete_chain_count", "count"),
                ("artifact_matches", "artifact_match_count", "count"),
                ("executed_wrapper_seconds", "executed_wrapper_seconds", "seconds"),
                ("nested_build_seconds", "nested_build_seconds", "seconds"),
                ("nested_native_seconds", "nested_native_seconds", "seconds")):
            emit(f"p192.fixed_synthesis.{suffix}", data.get(field), date=date,
                 problem="p192-genus3-map-verification", unit=unit, better="neutral",
                 label="Measured fixed-input replay; torsion generation excluded; PCC unverified",
                 source=f"{path}@{commit}")


def p192_degree311_local_timing(ref, since):
    """Copy admitted local CPU metrics; keep failed wall controls out of the series."""
    path = "benchmarks/records/20261129T2143Z-p192-degree311-local-timing.json"
    since_day = since + "T00:00:00Z" if len(since) == 10 else since
    for date, commit, text in file_history(ref, path, since_day):
        record = json.loads(text)
        if record.get("schema") != "bench.record/v1" or record.get("status") != "measured":
            continue
        for metric in record.get("metrics", []):
            if metric.get("unit") not in ("cpu_s", "ratio"):
                continue
            emit(f"p192.degree311.local_cpu.{metric['name']}", metric["value"],
                 date=date, problem="p192-degree311-evaluator", unit=metric["unit"],
                 better=metric.get("better", "neutral"),
                 label="Local thread CPU, nine rounds; wall A/A failed, no L2 admission; PCC unverified",
                 source=f"{path}@{commit}")


def p192_degree311_pari_qualification(ref, since):
    """External implementation correctness coverage, not a performance series."""
    path = "research/p192_fp5_velu_20261129/pari/runs/local-20261129-a/result.json"
    since_day = since + "T00:00:00Z" if len(since) == 10 else since
    for date, commit, text in file_history(ref, path, since_day):
        result = json.loads(text)
        if (result.get("schema") != "p192-degree311-pari-qualification/v1"
                or result.get("status") != "all_qualification_checks_passed"
                or not result.get("checks")
                or not all(value is True for value in result["checks"].values())):
            continue
        for name, value in (("named_checks", len(result["checks"])),
                            ("stored_signed_fixtures", len(result["stored_outputs"])),
                            ("additional_signed_fixtures", len(result["additional_outputs"]))):
            emit(f"p192.degree311.pari_qualification.{name}", value, date=date,
                 problem="p192-degree311-external-correctness", unit="count", better="neutral",
                 label="PARI 2.19.1 external implementation; same author/host; correctness only",
                 source=f"{path}@{commit}")


def p192_degree311_external_matrix(ref, since):
    """Copy native audit rows and admission flags, including rejected controls."""
    path = "research/p192_fp5_velu_20261129/external/AUDIT.json"
    since_day = since + "T00:00:00Z" if len(since) == 10 else since
    for date, commit, text in file_history(ref, path, since_day):
        audit = json.loads(text)
        if audit.get("status") != "native_replay_passed":
            continue
        for row in audit["rows"]:
            if not row["arm"].endswith("_a"):
                continue
            clock = "cpu" if row["clock"] == "thread_cpu_ns_per_call" else "wall"
            name = f"{row['workload']}.{row['arm'][:-2]}.{clock}"
            emit(f"p192.degree311.external.{name}", row["summary"]["median"], date=date,
                 problem="p192-degree311-fullpoint-component", unit="ns/call", better="neutral",
                 label=("Native median, nine rounds; local control " +
                        ("passed" if row["admitted"] else "FAILED; not admitted") +
                        "; complete output boundary; no L2/walk claim"), source=f"{path}@{commit}")


def p192_degree311_resultant_matrix(ref, since):
    """Copy the native resultant audit's values and admission flags unchanged."""
    path = "research/p192_fp5_velu_20261129/resultant/AUDIT.json"
    since_day = since + "T00:00:00Z" if len(since) == 10 else since
    for date, commit, text in file_history(ref, path, since_day):
        audit = json.loads(text)
        if audit.get("status") != "native_replay_passed":
            continue
        for row in audit["rows"]:
            if not row["arm"].endswith("_a"):
                continue
            clock = "cpu" if row["clock"] == "thread_cpu_ns_per_call" else "wall"
            emit(f"p192.degree311.resultant.{row['workload']}.{row['family']}.{clock}",
                 row["summary"]["median"], date=date, problem="p192-degree311-resultant-component",
                 unit="ns/call", better="neutral", label=("Native median, nine rounds; local control " +
                 ("passed" if row["admitted"] else "FAILED; not admitted") +
                 "; full signed boundary; no L2/walk claim"), source=f"{path}@{commit}")


def p192_degree311_gmp_replay(ref, since):
    """Record completed fixture replay coverage; never export resource time as speed."""
    path = "research/p192_fp5_velu_20261129/replay/runs/local-20261129-a/result.json"
    since_day = since + "T00:00:00Z" if len(since) == 10 else since
    for date, commit, text in file_history(ref, path, since_day):
        result = json.loads(text)
        if (result.get("schema") != "p192-degree311-gmp-replay/v1"
                or result.get("status") != "all_replay_checks_passed"):
            continue
        for name, value in (("named_checks", len(result["checks"])),
                            ("stored_signed_fixtures", len(result["fixture_outputs"])),
                            ("additional_signed_fixtures", len(result["fresh_outputs"]))):
            emit(f"p192.degree311.gmp_replay.{name}", value, date=date,
                 problem="p192-degree311-correctness-replay", unit="count", better="neutral",
                 label="Separate GMP replay; same author/host, no external signature or timing claim",
                 source=f"{path}@{commit}")


def p192_degree311_basefield(ref, since):
    """Copy this run's admitted native CPU/wall observations, not cadence models."""
    path = "benchmarks/records/20261129T2219Z-p192-degree311-basefield-local.json"
    since_day = since + "T00:00:00Z" if len(since) == 10 else since
    for date, commit, text in file_history(ref, path, since_day):
        record = json.loads(text)
        if record.get("schema") != "bench.record/v1" or record.get("status") != "measured":
            continue
        for metric in record.get("metrics", []):
            emit(f"p192.degree311.basefield.{metric['name']}", metric["value"],
                 date=date, problem="p192-degree311-basefield-evaluator",
                 unit=metric["unit"], better=metric.get("better", "neutral"),
                 label="Local base-field evaluator; nine rounds, all A/A pass; no L2 admission, PCC unverified",
                 source=f"{path}@{commit}")


def p192_round72_extractor(ref, since):
    """Export exact native scope counts, never wrapper time as solver speed."""
    path = "benchmarks/records/20261130T0302Z-p192-round72-extractor.json"
    since_day = since + "T00:00:00Z" if len(since) == 10 else since
    for date, commit, text in file_history(ref, path, since_day):
        record = json.loads(text)
        if record.get("schema") != "bench.record/v1" or record.get("status") != "measured":
            continue
        for metric in record.get("metrics", []):
            emit(f"p192.round72.extractor.{metric['name']}", metric["value"],
                 date=date, problem="p192-round72-coordinate-extractor",
                 unit=metric["unit"], better="neutral",
                 label="Complete tiny controls and fixed P192 prefix; exact counts, no timing claim",
                 source=f"{path}@{commit}")


def p192_round72_tail_multipoint(ref, since):
    """Copy qualified F211 component ratios and exact native verification counts."""
    path = "benchmarks/records/20261130T0447Z-p192-round72-tail-multipoint.json"
    since_day = since + "T00:00:00Z" if len(since) == 10 else since
    for date, commit, text in file_history(ref, path, since_day):
        record = json.loads(text)
        if record.get("schema") != "bench.record/v1" or record.get("status") != "measured":
            continue
        for metric in record.get("metrics", []):
            emit(f"p192.round72.tail_multipoint.{metric['name']}", metric["value"],
                 date=date, problem="p192-round72-tail-multipoint-component",
                 unit=metric["unit"], better=metric.get("better", "neutral"),
                 label="A/A-qualified F211 two-target engineering batches and native checks; P192 timing excluded; no L2/PCC admission",
                 source=f"{path}@{commit}")


def orbit_hash_support(ref, since):
    """Export the frozen confirmation-panel support measurements."""
    path = "research/fp_ic_p25_20261129/goal_engine/round3_orbit_hash/evidence/report.json"
    for date, commit, text in file_history(ref, path, since):
        report = json.loads(text)
        if report.get("schema") != "isogeny-labs/orbit-additive-hash-check/v1":
            continue
        confirmation = ((report.get("summary") or {}).get("orbit_X") or {}).get("confirmation") or {}
        source = f"{path}@{commit}"
        emit("primefield.decomposition.orbit_hash.support_exponent",
             confirmation.get("median_slope"), date=date, problem=P_IC,
             unit="kappa", better="lower",
             label="j=0 quotient-label additive-defect support exponent; bounded public control",
             source=source)
        emit("primefield.decomposition.orbit_hash.k999_fraction_m1024",
             confirmation.get("median_k999_ratio_m1024"), date=date, problem=P_IC,
             unit="fraction", better="lower",
             label="j=0 quotient-label bins needed for 99.9% defect mass at M=1024",
             source=source)


def p192_degree311_quadratic_bridge(ref, since):
    """Copy native scope/call counters; never promote descriptive timings."""
    path = "benchmarks/records/20261130T0635Z-p192-degree311-quadratic-bridge.json"
    since_day = since + "T00:00:00Z" if len(since) == 10 else since
    for date, commit, text in file_history(ref, path, since_day):
        record = json.loads(text)
        if record.get("schema") != "bench.record/v1" or record.get("status") != "measured":
            continue
        for metric in record.get("metrics", []):
            emit(f"p192.degree311.quadratic_bridge.{metric['name']}", metric["value"],
                 date=date, problem="p192-degree311-quadratic-bridge",
                 unit=metric["unit"], better="neutral",
                 label="Coordinate bridge: exact native counts; local controls, no S-score or timing admission",
                 source=f"{path}@{commit}")


def p192_degree311_endpoint_invalid_attempt(ref, since):
    """Record a closed failed qualification, never its unqualified performance counters."""
    path = "benchmarks/records/20261130T1656Z-p192-degree311-round72-endpoint.json"
    since_day = since + "T00:00:00Z" if len(since) == 10 else since
    for date, commit, text in file_history(ref, path, since_day):
        record = json.loads(text)
        if record.get("schema") == "bench.record/v1" and record.get("status") == "invalid":
            emit("p192.degree311.round72_endpoint.invalid_qualification", 1,
                 date=date, problem="p192-degree311-round72-endpoint",
                 unit="count", better="neutral", kind="event",
                 label="First qualification invalid: incomplete byte bindings; no performance admission",
                 source=f"{path}@{commit}")


def p192_degree311_endpoint_requalified(ref, since):
    """Copy qualified retained-output counters; do not reinterpret timing."""
    path = "benchmarks/records/20261130T1716Z-p192-degree311-round72-requalified.json"
    since_day = since + "T00:00:00Z" if len(since) == 10 else since
    for date, commit, text in file_history(ref, path, since_day):
        record = json.loads(text)
        if record.get("schema") != "bench.record/v1" or record.get("status") != "measured":
            continue
        for metric in record.get("metrics", []):
            emit(f"p192.degree311.round72_endpoint.requalified.{metric['name']}",
                 metric["value"], date=date, problem="p192-degree311-round72-endpoint",
                 unit=metric["unit"], better="neutral",
                 label="Requalified retained outputs; six planted targets, shared arithmetic; no timing or S-score admission",
                 source=f"{path}@{commit}")


def p192_degree311_basex_carrier(ref, since):
    """Copy native component counts; no timing or full-solver inference."""
    path = "benchmarks/records/20261130T1749Z-p192-degree311-basex-carrier.json"
    since_day = since + "T00:00:00Z" if len(since) == 10 else since
    for date, commit, text in file_history(ref, path, since_day):
        record = json.loads(text)
        if record.get("schema") != "bench.record/v1" or record.get("status") != "measured":
            continue
        for metric in record.get("metrics", []):
            emit(f"p192.degree311.basex_carrier.{metric['name']}", metric["value"],
                 date=date, problem="p192-degree311-basex-carrier",
                 unit=metric["unit"], better="neutral",
                 label="Signed map and carrier coordinates: exact native counts; no timing or scalar-extraction admission",
                 source=f"{path}@{commit}")


def p192_degree311_guarded_jet(ref, since):
    """Copy qualified native jet call counts, including the toy cost increase."""
    path = "benchmarks/records/20261130T1815Z-p192-degree311-guarded-jet.json"
    since_day = since + "T00:00:00Z" if len(since) == 10 else since
    for date, commit, text in file_history(ref, path, since_day):
        record = json.loads(text)
        if record.get("schema") != "bench.record/v1" or record.get("status") != "measured":
            continue
        for metric in record.get("metrics", []):
            emit(f"p192.degree311.guarded_jet.{metric['name']}", metric["value"],
                 date=date, problem="p192-degree311-guarded-jet",
                 unit=metric["unit"], better="neutral",
                 label="Guarded jets: fixed signed-coordinate call counts; toy regression retained, no timing or extraction admission",
                 source=f"{path}@{commit}")


def p192_degree311_signed_extension_jet(ref, since):
    """Copy recorded native counters; retain separate units and toy regression."""
    path = "benchmarks/records/20261130T1856Z-p192-degree311-signed-extension-jet.json"
    since_day = since + "T00:00:00Z" if len(since) == 10 else since
    for date, commit, text in file_history(ref, path, since_day):
        record = json.loads(text)
        if record.get("schema") != "bench.record/v1" or record.get("status") != "measured":
            continue
        for metric in record.get("metrics", []):
            emit(f"p192.degree311.signed_extension_jet.{metric['name']}", metric["value"],
                 date=date, problem="p192-degree311-signed-extension-jet",
                 unit=metric["unit"], better="neutral",
                 label="Signed extension jets: native call counts; constants subset of M, toy regression retained; no timing or extraction admission",
                 source=f"{path}@{commit}")



def p192_round72_public_coverage(ref, since):
    """Copy native bounded-coverage counters; keep units and opaque costs separate."""
    path = "benchmarks/records/20261130T1939Z-p192-round72-public-coverage.json"
    since_day = since + "T00:00:00Z" if len(since) == 10 else since
    for date, commit, text in file_history(ref, path, since_day):
        record = json.loads(text)
        if record.get("schema") != "bench.record/v1" or record.get("status") != "measured":
            continue
        for metric in record.get("metrics", []):
            emit(f"p192.round72.public_coverage.{metric['name']}", metric["value"],
                 date=date, problem="p192-round72-public-coverage",
                 unit=metric["unit"], better="neutral",
                 label="Native fixed-prefix coordinate search and checker counters; no full-order extraction or timing admission",
                 source=f"{path}@{commit}")


def p192_degree311_fp5_poles(ref, since):
    """Copy exact native counters; retain pole regression and named boundaries."""
    path = "benchmarks/records/20261130T2007Z-p192-degree311-fp5-poles.json"
    since_day = since + "T00:00:00Z" if len(since) == 10 else since
    for date, commit, text in file_history(ref, path, since_day):
        record = json.loads(text)
        if record.get("schema") != "bench.record/v1" or record.get("status") != "measured":
            continue
        for metric in record.get("metrics", []):
            emit(f"p192.degree311.fp5_poles.{metric['name']}", metric["value"],
                 date=date, problem="p192-degree311-fp5-poles",
                 unit=metric["unit"], better="neutral",
                 label="Fixed Fp5 kernel/coset native counts; pole regression retained; separate opaque/source-derived costs, no timing or extraction admission",
                 source=f"{path}@{commit}")


def main():
    a = args()
    p192_degree311_fp5_poles(a.ref, a.since)
    p192_round72_public_coverage(a.ref, a.since)
    p192_degree311_signed_extension_jet(a.ref, a.since)
    p192_degree311_guarded_jet(a.ref, a.since)
    p192_degree311_basex_carrier(a.ref, a.since)
    p192_degree311_endpoint_requalified(a.ref, a.since)
    p192_degree311_endpoint_invalid_attempt(a.ref, a.since)
    p192_degree311_quadratic_bridge(a.ref, a.since)
    orbit_hash_support(a.ref, a.since)
    p192_round72_tail_multipoint(a.ref, a.since)
    p192_round72_extractor(a.ref, a.since)
    p192_degree311_pari_qualification(a.ref, a.since)
    p192_degree311_external_matrix(a.ref, a.since)
    p192_degree311_resultant_matrix(a.ref, a.since)
    p192_degree311_gmp_replay(a.ref, a.since)
    p192_degree311_basefield(a.ref, a.since)
    p192_degree311_local_timing(a.ref, a.since)
    p192_fixed_synthesis(a.ref, a.since)
    fixed_lucas_conductor(a.ref, a.since)
    evaluated_prime_end_conductor(a.ref, a.since)
    conductor_preinverse_controls(a.ref, a.since)
    conductor_measured_endpoints(a.ref, a.since)
    conductor_compact_point_qualification(a.ref, a.since)
    conductor_compact_parameter80_endpoints(a.ref, a.since)
    conductor_compact_global_binding(a.ref, a.since)
    conductor_fixed80_multifield_qualification(a.ref, a.since)
    conductor_fixed80_multifield_endpoints(a.ref, a.since)
    conductor_compact120_qualification(a.ref, a.since)
    conductor_source_candidate_sizes(a.ref, a.since)
    conductor_memory_frontier(a.ref, a.since)
    jacobian_catalog(a.ref, a.since)
    leaderboard(a.ref, a.since)
    timeline(a.ref)
    perf_history(a.since)
    benchmarks(a.ref, a.since)
    e2e_runs(a.ref)
    algebraic_stage(a.ref, a.since)
    algebraic_audits(a.ref, a.since)
    completed_guess(a.ref, a.since)
    publication_followup(a.ref, a.since)
    photo_volcano(a.ref)
    nist_factorization(a.ref, a.since)
    nist_selection_factor_census(a.ref, a.since)
    nist_selection_period_ecpp(a.ref, a.since)
    nist_selection_exact_embedding(a.ref, a.since)
    nist_selection_freelip(a.ref, a.since)
    nist_selection_period_work(a.ref, a.since)
    nist_selection_generator_traits(a.ref, a.since)
    nist_selection_strict_elkies(a.ref, a.since)
    nist_selection_expanded_cutoff(a.ref, a.since)
    nist_selection_broader_census(a.ref, a.since)
    nist_selection_exact_pair_audit(a.ref, a.since)


    ghs_ipsec_archive(a.ref, a.since)
    fall_degree(a.ref)
    curve_traits(a.ref)

    koblitz_modular_augmentation(a.ref, a.since)
    koblitz_modular_geometry(a.ref, a.since)
    pencil_gate_observations(a.ref, a.since)
    ic_aimed_gather(a.ref, a.since)
    ic_stride_renew(a.ref, a.since)
    ic_packed_filter(a.ref, a.since)
    explicit_gpu_frontier(a.ref, a.since)
    explicit_gpu_frontier(a.ref, a.since, "research/explicit_relations_affine_20261030",
                          "gpu.explicit_relations.affine")
    explicit_gpu_profile(a.ref, a.since)
    explicit_gpu_fullcache(a.ref, a.since)
    n83_d18_vsids_gate(a.ref, a.since)
    vieta_component(a.ref, a.since)
    vieta_native_speedup(a.ref, a.since)
    trace_local_runtime(a.ref, a.since)
    trace_complete_cost(a.ref, a.since)
    ecc2k_halftrace_setup(a.ref, a.since)
    ecc2k_cold50(a.ref, a.since)
    ecc2k_cold50x(a.ref, a.since)
    ecc2k_cold15m(a.ref, a.since)
    relation_native_symbolic_inventory(a.ref, a.since)
    relation_fusion_observations(a.ref, a.since)
    relation_fusion_repeated(a.ref, a.since)
    relation_fusion_root_dag(a.ref, a.since)

if __name__ == "__main__":
    main()
