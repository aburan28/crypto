#!/usr/bin/env python3
"""Build and run the frozen Q3 m=5 producer, then analyze its retained raw data."""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import resource
import shutil
import subprocess
import sys
import time
from pathlib import Path

P = 100_000_007
A_RANDOM = 58_331_705
B_RANDOM = 12_739_402
A_MINIMAL = -500 % P
B_MINIMAL = -35_622 % P
U = 62_713_829
U2 = 72_529_561
MASK64 = (1 << 64) - 1
HERE = Path(__file__).resolve().parent


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def splitmix64(x: int) -> int:
    x = (x + 0x9E3779B97F4A7C15) & MASK64
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & MASK64
    return (x ^ (x >> 31)) & MASK64


def sqrtmod(value: int):
    value %= P
    root = pow(value, (P + 1) // 4, P)
    return root if root * root % P == value else None


def on_curve(point, a, b):
    x, y = point
    return y * y % P == (x * x * x + a * x + b) % P


def residual(index: int):
    key = f"fp_ic_p25:q3_m5:residual:v1:{index}".encode()
    state = int.from_bytes(hashlib.sha256(key).digest()[:8], "big")
    while True:
        state = splitmix64(state)
        x = state % P
        rhs = (x * x * x + A_RANDOM * x + B_RANDOM) % P
        y = sqrtmod(rhs)
        if y is not None:
            y = min(y, P - y)
            random_point = (x, y)
            minimal_point = (U2 * x % P, U * U2 % P * y % P)
            if not on_curve(random_point, A_RANDOM, B_RANDOM):
                raise AssertionError("random residual is off curve")
            if not on_curve(minimal_point, A_MINIMAL, B_MINIMAL):
                raise AssertionError("mapped residual is off curve")
            return random_point, minimal_point


def write_config(path: Path):
    lines = []
    for index in range(16):
        random_point, minimal_point = residual(index)
        lines.append(
            f"RES {index} {random_point[0]} {random_point[1]} "
            f"{minimal_point[0]} {minimal_point[1]}"
        )
    for stream in range(8):
        key = f"fp_ic_p25:q3_m5:random_label:v1:{stream}".encode()
        seed = int.from_bytes(hashlib.sha256(key).digest()[:8], "big")
        lines.append(f"SEED {stream} {seed}")
    path.write_text("\n".join(lines) + "\n")


def main() -> int:
    if len(sys.argv) != 2:
        print("usage: run.py OUTDIR", file=sys.stderr)
        return 2
    out = Path(sys.argv[1]).resolve()
    out.mkdir(parents=True, exist_ok=False)
    manifest = HERE / "seed-manifest.json"
    expected = (HERE / "seed-manifest.sha256").read_text().split()[0]
    if sha256(manifest) != expected:
        raise AssertionError("manifest digest mismatch")
    if U * U % P != U2:
        raise AssertionError("isomorphism square mismatch")
    if A_RANDOM * U2 * U2 % P != A_MINIMAL:
        raise AssertionError("isomorphism a mismatch")
    if B_RANDOM * U2 * U2 * U2 % P != B_MINIMAL:
        raise AssertionError("isomorphism b mismatch")

    config = out / "config.tsv"
    binary = out / "produce"
    raw = out / "raw.tsv"
    report = out / "report.json"
    write_config(config)
    compile_cmd = [
        "g++", "-std=c++20", "-O3", "-DNDEBUG", "-Wall", "-Wextra", "-Werror",
        str(HERE / "produce.cpp"), "-o", str(binary),
    ]
    compiled = subprocess.run(compile_cmd, text=True, capture_output=True, check=False)
    (out / "compile.stdout").write_text(compiled.stdout)
    (out / "compile.stderr").write_text(compiled.stderr)
    if compiled.returncode:
        return compiled.returncode

    started = time.perf_counter()
    produced = subprocess.run([str(binary), str(config), str(raw)], text=True, capture_output=True, check=False)
    wall = time.perf_counter() - started
    (out / "producer.stdout").write_text(produced.stdout)
    (out / "producer.stderr").write_text(produced.stderr)
    if produced.returncode:
        return produced.returncode

    analyzed = subprocess.run(
        [sys.executable, str(HERE / "analyze.py"), str(raw), str(report)],
        text=True, capture_output=True, check=False,
    )
    (out / "analyze.stdout").write_text(analyzed.stdout)
    (out / "analyze.stderr").write_text(analyzed.stderr)
    if analyzed.returncode:
        return analyzed.returncode

    report_data = json.loads(report.read_text())
    raw_digest = sha256(raw)
    with raw.open("rb") as source, gzip.GzipFile(filename="", mode="wb", fileobj=(out / "raw.tsv.gz").open("wb"), mtime=0) as target:
        shutil.copyfileobj(source, target)
    raw.unlink()
    binary_digest = sha256(binary)
    binary.unlink()
    try:
        source_commit = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=HERE, text=True
        ).strip()
    except (OSError, subprocess.CalledProcessError):
        source_commit = "unknown"
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    meta = {
        "schema": "fp_ic_p25.q3_m5.meta.v1",
        "source_commit": source_commit,
        "manifest_sha256": expected,
        "produce_cpp_sha256": sha256(HERE / "produce.cpp"),
        "analyze_py_sha256": sha256(HERE / "analyze.py"),
        "producer_binary_sha256": binary_digest,
        "raw_uncompressed_sha256": raw_digest,
        "raw_gzip_sha256": sha256(out / "raw.tsv.gz"),
        "producer_wall_seconds": wall,
        "children_max_rss_kib": usage.ru_maxrss,
        "compile_command": compile_cmd,
        "producer_exit": produced.returncode,
        "analysis_exit": analyzed.returncode,
        "primary_pass": report_data["primary_pass"],
        "positive_controls_pass": report_data["positive_controls_pass"],
    }
    (out / "meta.json").write_text(json.dumps(meta, indent=2, sort_keys=True) + "\n")
    summary = {
        "primary_pass": report_data["primary_pass"],
        "primary_candidates": report_data["primary_candidates"],
        "height_candidates": report_data["height_candidates"],
        "diagnostic_candidates": report_data["diagnostic_candidates"],
        "positive_controls_pass": report_data["positive_controls_pass"],
        "total_relations": report_data["total_relations"],
        "total_pair_probes": report_data["total_pair_probes"],
        "total_triple_records": report_data["total_triple_records"],
        "slopes": report_data["slopes"],
    }
    (out / "summary.txt").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    print(json.dumps(summary, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
