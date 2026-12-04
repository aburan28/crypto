#!/usr/bin/env python3
"""Validate the frozen quartic and 2+2 receipts and print a cost table.

Usage: python3 analyze_receipts.py NATIVE_PANEL_DIR BASELINE_DIR [--format json]
This reader performs no solver work. It never adds partially metered F4 field
operations to other counts or derives a matched-rho ratio.
"""

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

from producer.run_one import MANIFEST


ORDER = (
    "p367_b4_pos", "p367_b4_miss", "p8191_b4_miss",
    "p8191_b8_pos", "p8191_b8_miss", "p8191_b8_legacy",
    "p8191_b16_pos", "p8191_b16_miss", "p131071_b4_miss",
    "p131071_b8_pos", "p131071_b8_miss",
    "p131071_b16_pos", "p131071_b16_miss",
)
PHASES = ("setup", "table", "query", "replay")
PHASE_FIELDS = (
    "wall_ns", "cpu_ns", "field_adds", "field_muls", "field_inversions",
    "point_add_calls", "affine_additions", "doublings", "infinity_results",
    "point_negations",
)
F4_FIELDS = (
    "row_reduction_muls", "f4_runs", "solving_degree", "degree_reached",
    "max_rows", "max_cols", "candidates_rejected", "root_selection_ns",
    "specialization_ns", "final_filter_ns",
)
GEOMETRY = {
    (367, 4): (4, 399),
    (8191, 4): (2, 8024), (8191, 8): (5, 8024),
    (8191, 16): (9, 8024),
    (131071, 4): (3, 131017), (131071, 8): (4, 131017),
    (131071, 16): (8, 131017),
}


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def load_json(path: Path, schema: str | None = None) -> dict:
    value = json.loads(path.read_text())
    require(isinstance(value, dict), f"{path}: JSON object required")
    if schema is not None:
        require(value.get("schema") == schema, f"{path}: wrong schema")
    return value


def natural(value: object, label: str, optional: bool = False) -> int | None:
    if value is None and optional:
        return None
    if isinstance(value, str) and value.isdecimal():
        value = int(value)
    require(type(value) is int and value >= 0, f"{label}: nonnegative integer required")
    return value


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def records_in_order(items: object, key: str, label: str) -> list[dict]:
    require(isinstance(items, list), f"{label}: list required")
    require([item.get(key) for item in items if isinstance(item, dict)] == list(ORDER)
            and len(items) == len(ORDER), f"{label}: expected exactly 13 ordered IDs")
    return items


def case_row(path: Path, fixture_id: str, baseline: bool) -> dict:
    lines = path.read_text().splitlines()
    require(bool(lines), f"{path}: empty TSV")
    fields = lines[0].split("\t")
    p, b, x, y, _ = MANIFEST[fixture_id]
    expected = ["case", fixture_id, str(p), str(b), str(x), str(y)]
    require(fields[:6] == expected, f"{path}: case identity differs from manifest")
    require(len(fields) == (8 if baseline else 9), f"{path}: wrong case width")
    verdict = fields[6]
    if baseline:
        require(verdict in {"geometric_refusal", "miss", "witnesses"},
                f"{path}: invalid baseline verdict")
        count = natural(fields[7], f"{path}: witness count")
        require(len(lines) - 1 == count, f"{path}: witness row count mismatch")
        for line in lines[1:]:
            terms = line.split("\t")
            require(len(terms) == 10 and terms[:2] == ["witness", fixture_id],
                    f"{path}: malformed witness row")
        return {"verdict": verdict, "witness_count": count}
    require(verdict in {"solutions", "inconsistent", "undetermined"},
            f"{path}: invalid producer verdict")
    require(fields[7] in {"0", "1"}, f"{path}: invalid timeout flag")
    count = natural(fields[8], f"{path}: solution count")
    require(len(lines) - 1 == count, f"{path}: solution row count mismatch")
    for line in lines[1:]:
        terms = line.split("\t")
        require(len(terms) == 18 and terms[:2] == ["solution", fixture_id],
                f"{path}: malformed solution row")
    return {"verdict": verdict, "timed_out": fields[7] == "1",
            "solution_count": count}


def check_call_receipt(log_dir: Path, stem: str, summary_call: dict) -> None:
    prefix = log_dir / stem
    recorded = load_json(Path(str(prefix) + ".json"))
    for key in ("command", "returncode", "outer_timed_out", "wall_ns"):
        require(recorded.get(key) == summary_call.get(key),
                f"{prefix}: call receipt disagrees on {key}")
    for suffix in (".stdout", ".stderr"):
        require(Path(str(prefix) + suffix).is_file(),
                f"{prefix}: raw output missing")


def native_panel(panel_dir: Path) -> tuple[dict, dict[str, dict]]:
    summary = load_json(panel_dir / "panel_summary.json", "m61-dickson-quartic-panel/v1")
    require(summary.get("complete") is True, "native panel is incomplete")
    require(summary.get("manifest_order") == list(ORDER), "native manifest order changed")
    cases = records_in_order(summary.get("cases"), "fixture_id", "native cases")
    verifications = summary.get("verifications")
    require(isinstance(verifications, list)
            and [entry.get("name") for entry in verifications] ==
            ["p8191_b8_pair", "p131071_b8_pair", "full_panel"],
            "native panel lacks the two partial checks and full verifier")
    for verification in verifications:
        call = verification.get("call")
        require(isinstance(call, dict), "verifier call receipt missing")
        check_call_receipt(panel_dir / "panel_logs",
                           verification["name"] + ".verifier_call", call)
        passed = call.get("returncode") == 0 and call.get("outer_timed_out") is False
        require(verification.get("verified") is passed,
                f"{verification['name']}: verifier status disagrees with exit")
    require(verifications[-1]["verified"] is True,
            "full independent verifier did not accept the panel")

    by_id = {}
    for case in cases:
        fixture_id = case["fixture_id"]
        p, b, x, y, budget = MANIFEST[fixture_id]
        call = case.get("runner_call")
        require(isinstance(call, dict), f"{fixture_id}: runner call missing")
        check_call_receipt(panel_dir / "panel_logs", fixture_id + ".runner_call", call)
        status = case.get("external_status")
        require(status in {"completed", "external_censor"},
                f"{fixture_id}: missing external status")
        native_tsv = panel_dir / f"{fixture_id}.tsv"
        native_json = panel_dir / f"{fixture_id}.json"
        runner_path = panel_dir / f"{fixture_id}.runner.json"
        runner = load_json(runner_path, "m61-dickson-quartic-external-runner/v1") \
            if runner_path.exists() else None
        if runner is not None:
            require(runner.get("fixture_id") == fixture_id,
                    f"{fixture_id}: runner receipt identity mismatch")
            require(runner == case.get("runner_receipt"),
                    f"{fixture_id}: panel copy of runner receipt differs")
            require(runner.get("binary_sha256") == summary.get("producer_binary_sha256"),
                    f"{fixture_id}: producer binary hash mismatch")
            require(runner.get("rlimit_as_bytes") == 2 * 1024 ** 3
                    and runner.get("deadline_seconds") == budget
                    and runner.get("preregistered_expansion_only") is
                    (case.get("mode") == "expansion_only"),
                    f"{fixture_id}: runner resource cap or mode mismatch")
            for suffix in (".stdout", ".stderr"):
                require((panel_dir / f"{fixture_id}{suffix}").is_file(),
                        f"{fixture_id}: raw producer output missing")

        if status == "completed":
            require(case.get("censor") is None, f"{fixture_id}: complete with censor")
            require(call.get("returncode") == 0 and call.get("outer_timed_out") is False,
                    f"{fixture_id}: complete despite runner failure")
            require(runner is not None and runner.get("returncode") == 0
                    and runner.get("timed_out") is False,
                    f"{fixture_id}: complete without successful external receipt")
            require(native_json.is_file(), f"{fixture_id}: producer JSON missing")
            selected_tsv = native_tsv
        else:
            censor = case.get("censor")
            require(isinstance(censor, dict)
                    and censor.get("kind") == "external_censor"
                    and isinstance(censor.get("reason"), str)
                    and censor["reason"],
                    f"{fixture_id}: external censor lacks a reason")
            selected_tsv = panel_dir / "external_censors" / f"{fixture_id}.tsv"
            require(selected_tsv.is_file(), f"{fixture_id}: synthetic censor TSV missing")
            require(case.get("selected_tsv_path", "").endswith(
                    f"external_censors/{fixture_id}.tsv"),
                    f"{fixture_id}: selected censor path mismatch")
            if case.get("producer_tsv_path") is not None:
                require(native_tsv.is_file(), f"{fixture_id}: original TSV not preserved")
        row = case_row(selected_tsv, fixture_id, False)
        require(row == case.get("selected_case"),
                f"{fixture_id}: panel case summary differs from selected TSV")
        if status == "external_censor":
            require(row["verdict"] == "undetermined" and row["solution_count"] == 0,
                    f"{fixture_id}: external censor claims a complete result")
            require(row["timed_out"] is case["censor"].get("synthetic_timed_out"),
                    f"{fixture_id}: synthetic timeout flag mismatch")

        producer = None
        if status == "completed":
            producer = load_json(native_json, "m61-dickson-quartic-producer/v1")
            require(producer.get("fixture_id") == fixture_id
                    and producer.get("p") == p and producer.get("b") == b
                    and producer.get("target") == {"x": x, "y": y},
                    f"{fixture_id}: native JSON identity mismatch")
            require(producer.get("verdict") == row["verdict"]
                    and producer.get("timed_out") is row["timed_out"]
                    and producer.get("solution_count") == row["solution_count"],
                    f"{fixture_id}: native JSON/TSV verdict mismatch")
            require(producer.get("preregistered_censor") is
                    (case.get("mode") == "expansion_only"),
                    f"{fixture_id}: expansion-only mode mismatch")
            require(producer.get("limits") ==
                    {"budget_seconds": MANIFEST[fixture_id][4], "max_pair_degree": 32},
                    f"{fixture_id}: native solver limits differ from protocol")
            setup = producer.get("setup")
            require(isinstance(setup, dict) and setup.get("dickson_roots") == b,
                    f"{fixture_id}: Dickson root count missing or wrong")
            columns, order = GEOMETRY[(p, b)]
            require(setup.get("rational_columns") == columns
                    and setup.get("curve_order") == (None if columns < 4 else order),
                    f"{fixture_id}: base geometry/order differs from manifest")
            geometric = columns < 4
            symbolic = producer.get("symbolic")
            require(isinstance(symbolic, dict),
                    f"{fixture_id}: symbolic receipt missing")
            if geometric:
                require(row["verdict"] == "inconsistent"
                        and producer.get("refusal_method") ==
                        "fewer_than_four_rational_columns"
                        and symbolic.get("input_terms") == 0,
                        f"{fixture_id}: geometric refusal receipt invalid")
            else:
                require(natural(symbolic.get("input_terms"),
                                f"{fixture_id}: input terms") > 0
                        and natural(symbolic.get("input_degree"),
                                    f"{fixture_id}: input degree") > 0,
                        f"{fixture_id}: non-geometric expansion missing")
                for field in ("adds", "muls"):
                    natural(symbolic.get(field), f"{fixture_id}: symbolic {field}")
            if case.get("mode") == "expansion_only":
                require(row["verdict"] == "undetermined"
                        and producer.get("f4", {}).get("f4_runs") is None,
                        f"{fixture_id}: expansion-only cell ran F4 or claimed completion")
        by_id[fixture_id] = {"case": case, "row": row, "runner": runner,
                             "producer": producer}

    for prime, verification in ((8191, verifications[0]), (131071, verifications[1])):
        pos = by_id[f"p{prime}_b8_pos"]
        miss = by_id[f"p{prime}_b8_miss"]
        complete_pair = (
            pos["case"]["external_status"] == "completed"
            and miss["case"]["external_status"] == "completed"
            and pos["row"]["verdict"] == "solutions"
            and miss["row"]["verdict"] == "inconsistent"
            and not pos["row"]["timed_out"] and not miss["row"]["timed_out"]
        )
        gate = summary.get("gates", {}).get(str(prime))
        require(isinstance(gate, dict), f"p{prime}: B8 gate missing")
        allowed = complete_pair and verification["verified"]
        require(gate.get("b8_pair_complete") is complete_pair
                and gate.get("partial_verifier_passed") is verification["verified"]
                and gate.get("allow_b16_solver") is allowed,
                f"p{prime}: B16 decision contradicts B8 evidence")
        for label in ("pos", "miss"):
            case = by_id[f"p{prime}_b16_{label}"]["case"]
            require(case.get("mode") ==
                    ("solver_or_geometric" if allowed else "expansion_only")
                    and case.get("b16_after_verified_gate") is allowed,
                    f"p{prime}: B16 execution mode contradicts gate")

    censors = sum(item["row"]["verdict"] == "undetermined" for item in by_id.values())
    external = sum(item["case"]["external_status"] == "external_censor"
                   for item in by_id.values())
    require(summary.get("censored_cases") == censors
            and summary.get("external_censors") == external,
            "native panel censor totals differ from case records")
    expected_status = "verified_with_censors" if censors else "verified_complete"
    require(summary.get("status") == expected_status, "native panel status mismatch")
    return summary, by_id


def baseline_panel(baseline_dir: Path) -> dict[str, dict]:
    summary = load_json(baseline_dir / "baseline_summary.json",
                        "m61-dickson-quartic-2plus2-runner/v1")
    require(summary.get("complete") is True, "baseline panel is incomplete")
    require(summary.get("fixture_order") == list(ORDER), "baseline order changed")
    cases = records_in_order(summary.get("cases"), "fixture_id", "baseline cases")
    by_id = {}
    for case in cases:
        fixture_id = case["fixture_id"]
        receipt = load_json(baseline_dir / f"{fixture_id}.runner.json",
                            "m61-dickson-quartic-2plus2-case/v1")
        require(receipt.get("fixture_id") == fixture_id
                and receipt.get("binary_sha256") == summary.get("binary_sha256")
                and receipt.get("runner_sha256") == summary.get("runner_sha256"),
                f"{fixture_id}: baseline receipt identity/hash mismatch")
        execution = receipt.get("execution")
        output = receipt.get("output")
        require(isinstance(execution, dict) and isinstance(output, dict),
                f"{fixture_id}: baseline external receipts missing")
        require(receipt.get("accepted") is True and case.get("accepted") is True
                and execution.get("returncode") == 0
                and execution.get("timed_out") is False
                and output.get("valid") is True,
                f"{fixture_id}: baseline case was not accepted")
        require(receipt.get("rlimit_as_bytes") == 2 * 1024 ** 3
                and execution.get("wall_limit_seconds") == MANIFEST[fixture_id][4],
                f"{fixture_id}: baseline resource cap mismatch")
        for suffix in (".stdout", ".stderr"):
            require((baseline_dir / f"{fixture_id}{suffix}").is_file(),
                    f"{fixture_id}: baseline raw output missing")
        json_path = baseline_dir / f"{fixture_id}.json"
        tsv_path = baseline_dir / f"{fixture_id}.tsv"
        require(output.get("json_sha256") == digest(json_path)
                and output.get("tsv_sha256") == digest(tsv_path),
                f"{fixture_id}: baseline output hash mismatch")
        record = load_json(json_path, "m61-dickson-quartic-2plus2/v1")
        p, b, x, y, _ = MANIFEST[fixture_id]
        require(record.get("fixture_id") == fixture_id
                and record.get("p") == p and record.get("b") == b
                and record.get("target") == {"x": x, "y": y},
                f"{fixture_id}: baseline JSON identity mismatch")
        row = case_row(tsv_path, fixture_id, True)
        require(row["witness_count"] == record.get("distinct_witnesses"),
                f"{fixture_id}: baseline witness count mismatch")
        for phase in PHASES:
            values = record.get(phase)
            require(isinstance(values, dict), f"{fixture_id}: {phase} phase missing")
            for field in PHASE_FIELDS:
                natural(values.get(field), f"{fixture_id}: {phase}.{field}")
        usage = execution.get("child_rusage")
        require(isinstance(usage, dict), f"{fixture_id}: baseline rusage missing")
        for field in ("user_cpu_ns", "system_cpu_ns", "max_rss_kib"):
            natural(usage.get(field), f"{fixture_id}: rusage.{field}")
        by_id[fixture_id] = {"record": record, "receipt": receipt, "row": row}
    require(summary.get("accepted") is True, "baseline panel not fully accepted")
    return by_id


def summarized_cases(native: dict[str, dict], baseline: dict[str, dict]) -> list[dict]:
    rows = []
    for fixture_id in ORDER:
        item = native[fixture_id]
        producer = item["producer"]
        runner = item["runner"]
        baseline_item = baseline[fixture_id]
        baseline_record = baseline_item["record"]
        execution = baseline_item["receipt"]["execution"]
        symbolic = producer.get("symbolic", {}) if producer else {}
        f4 = producer.get("f4", {}) if producer else {}
        timing = producer.get("timing", {}) if producer else {}
        row = {
            "id": fixture_id,
            "p": MANIFEST[fixture_id][0],
            "B": MANIFEST[fixture_id][1],
            "native_verdict": item["row"]["verdict"],
            "native_solution_count": item["row"]["solution_count"],
            "native_censor_reason": (item["case"].get("censor") or {}).get("reason")
                or (producer or {}).get("censor_reason"),
            "native_external_status": item["case"]["external_status"],
            "native_symbolic": {
                "adds": natural(symbolic.get("adds"), f"{fixture_id}: symbolic adds", True),
                "muls": natural(symbolic.get("muls"), f"{fixture_id}: symbolic muls", True),
                "input_terms": natural(symbolic.get("input_terms"),
                                       f"{fixture_id}: input terms", True),
                "input_degree": natural(symbolic.get("input_degree"),
                                        f"{fixture_id}: input degree", True),
            },
            "native_f4_partial": {field: natural(f4.get(field),
                f"{fixture_id}: f4.{field}", True) for field in F4_FIELDS},
            "native_process": {
                "wall_ns": natural(timing.get("wall_ns"),
                                   f"{fixture_id}: native wall", True),
                "cpu_ns": natural(timing.get("process_cpu_ns"),
                                  f"{fixture_id}: native cpu", True),
                "peak_rss_kib": natural(producer.get("peak_rss_kib") if producer else None,
                                        f"{fixture_id}: native rss", True),
            },
            "native_external": {
                "wall_ns": natural(runner.get("wall_ns") if runner else None,
                                   f"{fixture_id}: external wall", True),
                "user_cpu_ns": natural(runner.get("child_user_cpu_ns") if runner else None,
                                       f"{fixture_id}: external user cpu", True),
                "system_cpu_ns": natural(runner.get("child_system_cpu_ns") if runner else None,
                                         f"{fixture_id}: external system cpu", True),
                "peak_rss_kib": natural(runner.get("child_peak_rss_kib") if runner else None,
                                        f"{fixture_id}: external rss", True),
            },
            "baseline_verdict": baseline_item["row"]["verdict"],
            "baseline_witnesses": baseline_record["distinct_witnesses"],
            "baseline_table_entries": baseline_record.get("table_entries"),
            "baseline_hash_probes": baseline_record.get("hash_probes"),
            "baseline_phases": {phase: {field: baseline_record[phase][field]
                                       for field in PHASE_FIELDS} for phase in PHASES},
            "baseline_external": {
                "wall_ns": execution["wall_ns"],
                "user_cpu_ns": execution["child_rusage"]["user_cpu_ns"],
                "system_cpu_ns": execution["child_rusage"]["system_cpu_ns"],
                "peak_rss_kib": execution["child_rusage"]["max_rss_kib"],
            },
        }
        rows.append(row)
    return rows


def flatten(value: dict, prefix: str = "") -> dict:
    out = {}
    for key, child in value.items():
        name = f"{prefix}_{key}" if prefix else key
        if isinstance(child, dict):
            out.update(flatten(child, name))
        else:
            out[name] = child
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native_panel_dir", type=Path)
    parser.add_argument("baseline_dir", type=Path)
    parser.add_argument("--format", choices=("tsv", "json"), default="tsv")
    args = parser.parse_args()
    require(tuple(MANIFEST) == ORDER, "analyzer manifest differs from frozen order")
    _, native = native_panel(args.native_panel_dir)
    baseline = baseline_panel(args.baseline_dir)
    rows = summarized_cases(native, baseline)
    if args.format == "json":
        print(json.dumps({
            "schema": "m61-dickson-quartic-receipt-analysis/v1",
            "cases": rows,
            "operation_coverage": "Native F4 reports row-reduction multiplications only. "
                "F4 preprocessing, root extraction and substitution field operations "
                "are uncounted; process time includes them. No complete F4 field total "
                "or matched-rho ratio is derived.",
        }, sort_keys=True, separators=(",", ":")))
    else:
        flat = [flatten(row) for row in rows]
        fields = list(flat[0])
        fields.append("native_f4_unmetered_field_ops")
        writer = csv.DictWriter(sys.stdout, fieldnames=fields, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        for row in flat:
            row["native_f4_unmetered_field_ops"] = "preprocessing,root,substitution"
            writer.writerow({key: "" if value is None else value
                             for key, value in row.items()})
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, UnicodeError, json.JSONDecodeError, ValueError) as error:
        print(f"RECEIPT_REJECT {error}", file=sys.stderr)
        sys.exit(1)
