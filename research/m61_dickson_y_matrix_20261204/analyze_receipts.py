#!/usr/bin/env python3
"""Validate y-chart panel custody and compare matched exact toy controls.

Usage: analyze_receipts.py PANEL_DIR [--format json|tsv]
The native F4 row-reduction counter is partial. This script never reports a
complete F4 field-operation total, a cold ECDLP solve or a rho speed ratio.
"""

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

from run_panel import (AS_LIMIT, CONTROLS, MANIFEST, ORDER, parse_case,
                       producer_source_digest)


HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / "m61_dickson_quartic_solver_20261203" / "evidence"


def require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError(message)


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path: Path, schema: str | None = None) -> dict:
    value = json.loads(path.read_text())
    require(isinstance(value, dict), f"{path}: JSON object required")
    if schema:
        require(value.get("schema") == schema, f"{path}: wrong schema")
    return value


def natural(value: object, label: str, allow_none: bool = False) -> int | None:
    if allow_none and value is None:
        return None
    if isinstance(value, str) and value.isdecimal():
        value = int(value)
    require(type(value) is int and value >= 0, f"{label}: nonnegative integer required")
    return value


def call_receipt(prefix: Path, summary_call: dict, cap: bool | None = None) -> dict:
    receipt = load(Path(str(prefix) + ".call.json"),
                   "m61-dickson-y-external-call/v1")
    require(receipt == summary_call, f"{prefix}: call receipt differs from summary")
    for suffix in (".stdout", ".stderr"):
        path = Path(str(prefix) + suffix)
        require(path.is_file(), f"{path}: raw output missing")
        require(receipt[f"{suffix[1:]}_sha256"] == digest(path),
                f"{path}: raw output hash mismatch")
    require(type(receipt.get("deadline_seconds")) is int
            and receipt["deadline_seconds"] > 0,
            f"{prefix}: invalid deadline")
    if cap is not None:
        require(receipt.get("rlimit_as_bytes") == (AS_LIMIT if cap else None),
                f"{prefix}: wrong address-space cap")
    require(receipt.get("thread_env") ==
            {"RAYON_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"},
            f"{prefix}: thread setting changed")
    for key in ("wall_ns", "user_cpu_ns", "system_cpu_ns", "peak_rss_kib"):
        natural(receipt.get(key), f"{prefix}.{key}", allow_none=True)
    require(type(receipt.get("timed_out")) is bool,
            f"{prefix}: missing timeout Boolean")
    return receipt


def verify_controls(panel: Path, summary: dict) -> None:
    require(summary.get("control_order") == list(CONTROLS),
            "fixed controls/order changed")
    controls = summary.get("controls")
    require(isinstance(controls, list)
            and [item.get("name") for item in controls] == list(CONTROLS),
            "missing or reordered producer controls")
    for item in controls:
        name = item["name"]
        prefix = panel / "controls" / name
        call = call_receipt(prefix, item.get("call"), cap=True)
        require(call.get("command") ==
                [summary["producer_binary"], "--control", name, str(prefix)],
                f"{name}: producer control command changed")
        require(call.get("deadline_seconds") == 120,
                f"{name}: control deadline changed")
        require(item.get("passed") is True and call.get("returncode") == 0
                and call.get("timed_out") is False,
                f"{name}: fixed producer control did not pass")
        for suffix in (".json", ".tsv"):
            path = Path(str(prefix) + suffix)
            require(path.is_file(), f"{name}: producer control output missing")
            require(item.get(f"producer_{suffix[1:]}_sha256") == digest(path),
                    f"{name}: control output hash mismatch")
        producer = load(prefix.with_suffix(".json"))
        require(producer.get("control_id") == name
                and producer.get("passed") is True
                and producer.get("source_sha256") ==
                summary["producer_source_sha256"],
                f"{name}: producer control identity/status mismatch")


def verify_checks(panel: Path, summary: dict) -> dict[str, dict]:
    expected = ["fixed_controls", "producer_control_files", "p8191_b8_pair",
                "p131071_b8_pair", "full_panel"]
    checks = summary.get("verifications")
    require(isinstance(checks, list)
            and [item.get("name") for item in checks] == expected,
            "independent control/pair/full replay missing or reordered")
    by_name = {}
    for item in checks:
        name = item["name"]
        call = call_receipt(panel / "checks" / name, item.get("call"), cap=False)
        passed = call.get("returncode") == 0 and call.get("timed_out") is False
        require(item.get("passed") is passed,
                f"{name}: verifier status differs from process exit")
        if name in {"fixed_controls", "producer_control_files", "full_panel"}:
            require(passed, f"{name}: independent replay did not pass")
        by_name[name] = item
    return by_name


def verify_case(panel: Path, item: dict, producer_hash: str) -> dict:
    fixture_id = item["fixture_id"]
    p, b, x, y, budget = MANIFEST[fixture_id]
    prefix = panel / fixture_id
    call = call_receipt(prefix, item.get("call"), cap=True)
    require(call.get("deadline_seconds") == budget,
            f"{fixture_id}: wall cap differs from protocol")
    command = call.get("command")
    require(isinstance(command, list) and command[0] == producer_hash
            and command[1:9] == ["--fixture", fixture_id, str(p), str(b),
                                  str(x), str(y), str(budget), "32"],
            f"{fixture_id}: producer command/inputs differ")
    construction = item.get("mode") == "construction_only"
    if construction:
        require(len(command) == 11 and command[-1] == "--construction-only",
                f"{fixture_id}: wrong construction mode")
    else:
        require(item.get("mode") == "search_or_geometry" and len(command) == 10,
                f"{fixture_id}: wrong search mode")
    external = item.get("external_status")
    require(external in {"completed_process", "external_censor"},
            f"{fixture_id}: external status missing")
    tsv = prefix.with_suffix(".tsv")
    cost_path = prefix.with_suffix(".json")
    if tsv.exists():
        require(item.get("producer_tsv_sha256") == digest(tsv),
                f"{fixture_id}: producer TSV hash mismatch")
    if cost_path.exists():
        require(item.get("producer_json_sha256") == digest(cost_path),
                f"{fixture_id}: producer JSON hash mismatch")
    if external == "completed_process":
        require(call.get("returncode") == 0 and not call.get("timed_out")
                and item.get("censor") is None,
                f"{fixture_id}: completed status despite external failure")
        selected = tsv
        require(tsv.is_file() and cost_path.is_file(),
                f"{fixture_id}: missing native outputs")
    else:
        selected = panel / "external_censors" / f"{fixture_id}.tsv"
        censor = item.get("censor")
        require(isinstance(censor, dict) and censor.get("kind") == "external_censor"
                and isinstance(censor.get("reason"), str) and censor["reason"],
                f"{fixture_id}: missing external censor reason")
    require(selected.is_file(), f"{fixture_id}: selected TSV absent")
    require(item.get("selected_tsv_path") == str(selected)
            and item.get("selected_tsv_sha256") == digest(selected),
            f"{fixture_id}: selected TSV identity/hash mismatch")
    row = parse_case(selected, fixture_id)
    require(row is not None and item.get("selected_case") == row,
            f"{fixture_id}: selected case malformed or differs from summary")
    if external == "external_censor":
        require(row == {"verdict": "undetermined", "candidate_count": 0,
                        "complete": False},
                f"{fixture_id}: external censor reinterpreted as decision")
    if construction:
        require(row["verdict"] in {"construction_only", "undetermined"}
                and row["complete"] is False,
                f"{fixture_id}: ungated B16 search was claimed complete")
    producer = load(cost_path) if cost_path.exists() else None
    if external == "completed_process":
        require(producer.get("fixture_id") == fixture_id
                and producer.get("p") == p and producer.get("b") == b
                and producer.get("target") == {"x": x, "y": y}
                and producer.get("verdict") == row["verdict"]
                and producer.get("complete") is row["complete"]
                and producer.get("candidate_count") == row["candidate_count"]
                and producer.get("source_sha256") == producer_source_digest(HERE),
                f"{fixture_id}: producer cost identity/status mismatch")
    return {"row": row, "item": item, "call": call, "producer": producer}


def verify_gates(summary: dict, cases: dict, checks: dict) -> None:
    gates = summary.get("gates")
    require(isinstance(gates, dict) and set(gates) == {"8191", "131071"},
            "B16 gate record missing")
    for prime in (8191, 131071):
        pos = cases[f"p{prime}_b8_pos"]
        miss = cases[f"p{prime}_b8_miss"]
        pair_complete = (
            pos["item"]["external_status"] == "completed_process"
            and miss["item"]["external_status"] == "completed_process"
            and pos["row"]["verdict"] == "solutions" and pos["row"]["complete"]
            and miss["row"]["verdict"] == "miss" and miss["row"]["complete"]
        )
        passed = checks[f"p{prime}_b8_pair"]["passed"]
        gate = gates[str(prime)]
        allow = pair_complete and passed
        require(gate.get("b8_pair_complete") is pair_complete
                and gate.get("partial_verifier_passed") is passed
                and gate.get("allow_b16_search") is allow,
                f"p{prime}: B16 decision disagrees with B8 evidence")
        for label in ("pos", "miss"):
            mode = cases[f"p{prime}_b16_{label}"]["item"]["mode"]
            require(mode == ("search_or_geometry" if allow else "construction_only"),
                    f"p{prime}: B16 mode contradicts gate")


def verify_verifier_inputs(panel: Path, summary: dict, cases: dict, checks: dict) -> None:
    verifier = summary["verifier_binary"]
    require(checks["fixed_controls"]["call"]["command"] ==
            [verifier, "--controls"], "fixed-control verifier command changed")
    expected_controls = [str(panel / "controls" / f"{name}.tsv")
                         for name in CONTROLS]
    control_paths = checks["producer_control_files"]["case_paths"]
    require(control_paths == expected_controls
            and checks["producer_control_files"]["call"]["command"] ==
            [verifier, "--control-file", *control_paths],
            "producer control files were not all independently replayed")
    for prime in (8191, 131071):
        name = f"p{prime}_b8_pair"
        expected = [verifier, "--partial"] + [
            cases[f"p{prime}_b8_{label}"]["item"]["selected_tsv_path"]
            for label in ("pos", "miss")
        ]
        require(checks[name]["call"]["command"] == expected,
                f"{name}: independent verifier did not read the chosen pair")
    expected_full = [verifier] + [
        cases[fixture_id]["item"]["selected_tsv_path"] for fixture_id in ORDER
    ]
    require(checks["full_panel"]["call"]["command"] == expected_full,
            "full independent verifier did not read all chosen cases")


def verify_mutations(panel: Path, summary: dict, verifier_path: str, cases: dict) -> None:
    mutations = summary.get("mutations")
    require(isinstance(mutations, list), "mutation receipts missing")
    expected = ["target_x", "verdict", "guard_discriminant", "witness_x"]
    require([item.get("name") for item in mutations] == expected,
            "required one-field mutation set missing")
    case_source = Path(cases["p367_b4_pos"]["item"]["selected_tsv_path"])
    control_source = panel / "controls" / "planted.tsv"
    for item in mutations:
        name = item["name"]
        control_file = name in {"guard_discriminant", "witness_x"}
        original = control_source if control_file else case_source
        require(item.get("source") == str(original),
                f"{name}: wrong mutation source")
        original_rows = [line.split("\t") for line in original.read_text().splitlines()]
        mutated = panel / "mutations" / f"{name}.tsv"
        require(item.get("mutated_path") == str(mutated) and mutated.is_file(),
                f"{name}: mutation path missing")
        rows = [line.split("\t") for line in mutated.read_text().splitlines()]
        require(len(rows) == len(original_rows)
                and all(len(a) == len(b) for a, b in zip(rows, original_rows)),
                f"{name}: mutation changed row shape")
        changes = [(i, j, a, b) for i, (source, edited) in
                   enumerate(zip(original_rows, rows))
                   for j, (a, b) in enumerate(zip(source, edited)) if a != b]
        require(changes == [(item.get("line"), item.get("field"),
                             item.get("old"), item.get("new"))],
                f"{name}: mutation changed other fields")
        verification = item.get("verification")
        require(isinstance(verification, dict)
                and verification.get("name") == f"mutation_{name}",
                f"{name}: verifier receipt missing")
        call = call_receipt(panel / "checks" / f"mutation_{name}",
                            verification.get("call"), cap=False)
        flag = "--control-file" if control_file else "--partial"
        require(call.get("command") == [verifier_path, flag, str(mutated)]
                and call.get("returncode") not in (None, 0)
                and call.get("timed_out") is False and call.get("error") is None
                and item.get("rejected") is True,
                f"{name}: independent verifier did not reject mutation")


def comparator(fixture_id: str) -> dict:
    parent_native = load(PARENT / "native_panel" / f"{fixture_id}.json",
                         "m61-dickson-quartic-producer/v1")
    baseline = load(PARENT / "baseline_panel" / f"{fixture_id}.json",
                    "m61-dickson-quartic-2plus2/v1")
    p, b, x, y, _ = MANIFEST[fixture_id]
    for record in (parent_native, baseline):
        require(record.get("fixture_id") == fixture_id
                and record.get("p") == p and record.get("b") == b
                and record.get("target") == {"x": x, "y": y},
                f"{fixture_id}: parent comparator target mismatch")
    phases = ("setup", "table", "query", "replay")
    return {
        "parent_expanded_input_terms": parent_native.get("symbolic", {}).get("input_terms"),
        "parent_expanded_symbolic_muls": parent_native.get("symbolic", {}).get("muls"),
        "parent_f4_row_reduction_muls_partial": parent_native.get("f4", {}).get("row_reduction_muls"),
        "baseline_2plus2_field_muls": sum(
            natural(baseline[phase]["field_muls"], f"{fixture_id}.{phase}.muls")
            for phase in phases
        ),
        "baseline_2plus2_table_query_muls": sum(
            natural(baseline[phase]["field_muls"], f"{fixture_id}.{phase}.muls")
            for phase in ("table", "query")
        ),
        "baseline_2plus2_field_inversions": sum(
            natural(baseline[phase]["field_inversions"],
                    f"{fixture_id}.{phase}.inversions") for phase in phases
        ),
        "baseline_2plus2_witnesses": baseline.get("distinct_witnesses"),
    }


def flatten(value: dict, prefix: str = "") -> dict:
    out = {}
    for key, child in value.items():
        label = f"{prefix}_{key}" if prefix else key
        if isinstance(child, dict):
            out.update(flatten(child, label))
        else:
            out[label] = child
    return out


def analyze(panel: Path) -> dict:
    summary = load(panel / "panel_summary.json", "m61-dickson-y-panel/v1")
    require(summary.get("complete") is True, "panel did not finish")
    require(summary.get("manifest_order") == list(ORDER),
            "panel coordinate manifest/order changed")
    require(summary.get("protocol_sha256") == digest(HERE / "PROTOCOL.md")
            and summary.get("runner_sha256") == digest(HERE / "run_panel.py")
            and summary.get("analyzer_sha256") == digest(HERE / "analyze_receipts.py")
            and summary.get("producer_source_sha256") == producer_source_digest(HERE)
            and summary.get("verifier_source_sha256") ==
            digest(HERE / "verifier" / "verify.rs"),
            "protocol/native source/runner/analyzer changed after frozen panel")
    require(summary.get("producer_source_hash_format") ==
            "SHA256(src/main.rs || NUL || Cargo.toml || NUL || Cargo.lock); only src/main.rs allowed",
            "producer source hash convention changed")
    verify_controls(panel, summary)
    checks = verify_checks(panel, summary)
    listed = summary.get("cases")
    require(isinstance(listed, list)
            and [item.get("fixture_id") for item in listed] == list(ORDER),
            "panel cases missing or reordered")
    by_id = {item["fixture_id"]:
             verify_case(panel, item, summary["producer_binary"]) for item in listed}
    verify_gates(summary, by_id, checks)
    verify_verifier_inputs(panel, summary, by_id, checks)
    require(checks["full_panel"]["passed"], "full independent verifier failed")
    verify_mutations(panel, summary, summary["verifier_binary"], by_id)
    censors = sum(not by_id[fixture_id]["row"]["complete"] for fixture_id in ORDER)
    external = sum(by_id[fixture_id]["item"]["external_status"] == "external_censor"
                   for fixture_id in ORDER)
    require(summary.get("censored_cases") == censors
            and summary.get("external_censors") == external,
            "censor totals differ from selected case records")
    expected_status = "verified_with_censors" if censors else "verified_complete"
    require(summary.get("status") == expected_status,
            "panel status does not match replay/censor evidence")
    rows = []
    for fixture_id in ORDER:
        item = by_id[fixture_id]
        producer = item["producer"] or {}
        row = {
            "id": fixture_id, "p": MANIFEST[fixture_id][0],
            "B": MANIFEST[fixture_id][1],
            "y_verdict": item["row"]["verdict"],
            "y_complete": item["row"]["complete"],
            "y_candidate_count": item["row"]["candidate_count"],
            "y_censor_reason": (item["item"].get("censor") or {}).get("reason")
                               or producer.get("censor_reason"),
            "y_external_wall_ns": item["call"]["wall_ns"],
            "y_external_user_cpu_ns": item["call"]["user_cpu_ns"],
            "y_external_system_cpu_ns": item["call"]["system_cpu_ns"],
            "y_external_peak_rss_kib": item["call"]["peak_rss_kib"],
            "y_construction": producer.get("construction"),
            "y_f4_partial": producer.get("f4"),
            "y_given_triple": producer.get("given_triple"),
            "y_setup": producer.get("setup"),
            "parent": comparator(fixture_id),
        }
        rows.append(row)
    return {
        "schema": "m61-dickson-y-receipt-analysis/v1",
        "source_head": summary.get("source_head"),
        "status": summary["status"], "censored_cases": censors,
        "external_censors": external,
        "cost_limit": "Y F4 counters are partial row-reduction equivalents. Complete "
                      "F4 preprocessing, root extraction, candidate filtering, "
                      "setup/rank/descent and matched rho are not derived here.",
        "cases": rows,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel_dir", type=Path)
    parser.add_argument("--format", choices=("json", "tsv"), default="tsv")
    args = parser.parse_args()
    result = analyze(args.panel_dir.resolve())
    if args.format == "json":
        print(json.dumps(result, sort_keys=True, separators=(",", ":")))
    else:
        rows = [flatten(row) for row in result["cases"]]
        fields = list(dict.fromkeys(field for row in rows for field in row))
        writer = csv.DictWriter(sys.stdout, fieldnames=fields, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: "" if value is None else value for key, value in row.items()})
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, UnicodeError, json.JSONDecodeError, ValueError) as error:
        print(f"RECEIPT_REJECT {error}", file=sys.stderr)
        sys.exit(1)
