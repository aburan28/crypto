#!/usr/bin/env python3
"""Fail-closed checker for the frozen Q3 m=5 result package."""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import statistics
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent


def digest(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            value.update(block)
    return value.hexdigest()


def independent_raw_totals(path: Path):
    cells = {}
    relations = 0
    probes = 0
    replay_rejects = 0
    hist_sums = 0
    with path.open() as handle:
        if handle.readline().rstrip("\n") != "Q3_M5_RAW_V1":
            raise AssertionError("bad raw header")
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if fields[0] == "CELL":
                cells[(fields[1], int(fields[2]))] = {
                    "base": int(fields[3]),
                    "pairs": int(fields[4]),
                    "triples": int(fields[5]),
                    "bytes": int(fields[7]),
                }
            elif fields[0] == "QUERY":
                probes += int(fields[4])
                replay_rejects += int(fields[7])
            elif fields[0] == "HIST":
                counts = list(map(int, fields[6].split(",")))
                if len(counts) != int(fields[5]):
                    raise AssertionError("histogram width mismatch")
                hist_sums += sum(counts)
            elif fields[0] == "REL":
                relations += 1
    return cells, relations, probes, replay_rejects, hist_sums


def slope(xs, ys):
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys]
    mx, my = statistics.mean(lx), statistics.mean(ly)
    return sum((x - mx) * (y - my) for x, y in zip(lx, ly)) / sum((x - mx) ** 2 for x in lx)


def main() -> int:
    if len(sys.argv) != 2:
        print("usage: check.py RESULTDIR", file=sys.stderr)
        return 2
    result = Path(sys.argv[1]).resolve()
    meta = json.loads((result / "meta.json").read_text())
    report = json.loads((result / "report.json").read_text())
    expected_manifest = (HERE / "seed-manifest.sha256").read_text().split()[0]
    if digest(HERE / "seed-manifest.json") != expected_manifest:
        raise AssertionError("local manifest digest mismatch")
    if meta["manifest_sha256"] != expected_manifest:
        raise AssertionError("evidence manifest binding mismatch")
    if meta["produce_cpp_sha256"] != digest(HERE / "produce.cpp"):
        raise AssertionError("producer source binding mismatch")
    if meta["analyze_py_sha256"] != digest(HERE / "analyze.py"):
        raise AssertionError("analysis source binding mismatch")
    if meta["raw_gzip_sha256"] != digest(result / "raw.tsv.gz"):
        raise AssertionError("compressed raw digest mismatch")

    with tempfile.TemporaryDirectory(prefix="q3-m5-check-") as temp_name:
        temp = Path(temp_name)
        raw = temp / "raw.tsv"
        with gzip.open(result / "raw.tsv.gz", "rb") as source, raw.open("wb") as target:
            while block := source.read(1 << 20):
                target.write(block)
        if digest(raw) != meta["raw_uncompressed_sha256"]:
            raise AssertionError("raw digest mismatch")

        binary = temp / "check"
        compile_cmd = [
            "g++", "-std=c++20", "-O3", "-DNDEBUG", "-Wall", "-Wextra", "-Werror",
            str(HERE / "check.cpp"), "-o", str(binary),
        ]
        subprocess.run(compile_cmd, check=True)
        checked = subprocess.run([str(binary), str(raw)], text=True, capture_output=True, check=False)
        if checked.returncode:
            print(checked.stdout, end="")
            print(checked.stderr, end="", file=sys.stderr)
            raise AssertionError("independent native regeneration failed")

        replay_report = temp / "report.json"
        analyzed = subprocess.run(
            [sys.executable, str(HERE / "analyze.py"), str(raw), str(replay_report)],
            text=True, capture_output=True, check=False,
        )
        if analyzed.returncode:
            print(analyzed.stderr, end="", file=sys.stderr)
            raise AssertionError("analysis replay failed")
        if replay_report.read_bytes() != (result / "report.json").read_bytes():
            raise AssertionError("report replay mismatch")

        cells, relations, probes, rejects, hist_sums = independent_raw_totals(raw)
        if len(cells) != report["cell_count"]:
            raise AssertionError("independent cell total mismatch")
        if relations != report["total_relations"]:
            raise AssertionError("independent relation total mismatch")
        if probes != report["total_pair_probes"]:
            raise AssertionError("independent probe total mismatch")
        if rejects != report["replay_rejects"]:
            raise AssertionError("independent replay-reject total mismatch")
        if max(cell["bytes"] for cell in cells.values()) != report["max_triple_bytes"]:
            raise AssertionError("independent memory total mismatch")
        if sum(cell["triples"] for cell in cells.values()) != report["total_triple_records"]:
            raise AssertionError("independent triple total mismatch")
        for model in ("random", "minimal"):
            ordered = [cells[(model, bound)] for bound in (128, 192, 288, 432)]
            triple_slope = slope([cell["base"] for cell in ordered], [cell["triples"] for cell in ordered])
            pair_slope = slope([cell["base"] for cell in ordered], [cell["pairs"] for cell in ordered])
            if abs(triple_slope - report["slopes"][model]["triple_records"]) > 1e-12:
                raise AssertionError("independent triple slope mismatch")
            if abs(pair_slope - report["slopes"][model]["pair_probes"]) > 1e-12:
                raise AssertionError("independent pair slope mismatch")

        candidate_keys = {(row["label"], row["modulus"]) for row in report["primary_candidates"]}
        passing_keys = {(row["label"], row["modulus"]) for row in report["primary_evaluations"] if row["passes"]}
        if candidate_keys != passing_keys:
            raise AssertionError("primary candidate gate mismatch")
        expected_primary = bool(report["primary_candidates"] or report["height_candidates"])
        if report["primary_pass"] != expected_primary or meta["primary_pass"] != expected_primary:
            raise AssertionError("primary decision mismatch")
        if report["positive_controls_pass"] != meta["positive_controls_pass"]:
            raise AssertionError("positive-control decision mismatch")
        if not checked.stdout.startswith("CHECK_OK "):
            raise AssertionError("checker receipt missing")
        print(
            checked.stdout.strip(),
            f"raw_histogram_count_sum={hist_sums}",
            f"primary_pass={str(report['primary_pass']).lower()}",
            f"positive_controls_pass={str(report['positive_controls_pass']).lower()}",
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
