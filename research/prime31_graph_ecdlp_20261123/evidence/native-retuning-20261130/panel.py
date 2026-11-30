#!/usr/bin/env python3
"""Run or independently check the frozen native Prime31 development panel."""

import argparse
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import signal
from statistics import median
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
REFERENCE_PANEL = HERE.parent / "beat-rho-seed-panel-20261128"
sys.path.insert(0, str(REFERENCE_PANEL))
from run_panel import A, G, N, P, Q, add, mul, sha

B = 2_087_444_724
Y7 = ROOT / "research/prime31_f4_admission_20261121/RUN66_Y7_EXTRA168.csv"
MASK = (1 << 64) - 1
NORM = "{rows:.relation_rows, q:[.queries[]|del(.source_ms,.graph_and_replay_ms)], s:.recovered_scalar, rep:.recovered_scalar_replay, lp:.lp_rank, pr:.projected_rows, fb:.factor_base_target_rank, probes:.probe_additions, cls:.classes_by_base_terms}"


def words(seed):
    while True:
        seed = (seed + 0x9E3779B97F4A7C15) & MASK
        mixed = ((seed ^ (seed >> 30)) * 0xBF58476D1CE4E5B9) & MASK
        mixed = ((mixed ^ (mixed >> 27)) * 0x94D049BB133111EB) & MASK
        yield mixed ^ (mixed >> 31)


def sqrt(value):
    y = pow(value, (P + 1) // 4, P)
    return min(y, P - y) if y * y % P == value else None


def curve_y(x):
    return sqrt((x**3 + A * x + B) % P)


def fixture(max_support):
    for candidate in range(2, 10_000):
        terminal = candidate
        for _ in range(10):
            terminal = (terminal**2 - 2) % P
        if terminal in (2, P - 2):
            continue
        roots = {terminal}
        for _ in range(10):
            half = {sqrt((r + 2) % P) for r in roots} - {None}
            roots = half | {(-r) % P for r in half}
        if len(roots) == 1024:
            regular = [(x, y) for x in roots if (y := curve_y(x)) is not None and y != 0]
            if len(regular) >= 2:
                break
    assert len(regular) == 509
    extras = [tuple(map(int, line.split(","))) for line in Y7.read_text().splitlines() if line]
    assert len(extras) == 168
    assert sha(Y7) == "fc484615394ee423190747d05001cea526580fb0df0279fbcf789ab6cafc0c46"
    points = sorted(regular + [(x, min(y, P - y)) for x, y in extras])
    occupied = {x for x, _ in points}
    large = {x for x, _ in extras}
    assert len(occupied) == 677 and not (large & roots)
    assert all(curve_y(x) == y for x, y in points)
    x = 0
    while len(points) < max_support:
        if x not in occupied and (y := curve_y(x)) is not None and y != 0:
            points.append((x, y))
        x += 1
    return points, large


def manifest():
    path = HERE / "seeds.json"
    assert sha(path) == (HERE / "seeds.sha256").read_text().split()[0]
    frozen = json.loads(path.read_text())
    for tag, streams in frozen["streams"].items():
        for i, seed in enumerate(streams):
            key = f'prime31-native-retuning/v1/{frozen["master"]}/{tag}/{i}'
            assert hashlib.sha256(key.encode()).hexdigest()[:16] == seed
    return frozen


def cases(frozen):
    streams = frozen["streams"]
    arms = [*frozen["total_support"], "rho"]
    for replicate, (ts, rs, ws) in enumerate(zip(streams["target"], streams["residual"], streams["rho"])):
        target = mul(1 + next(words(int(ts, 16))) % (N - 1), G)
        start = replicate % len(arms)
        for arm in arms[start:] + arms[:start]:
            yield replicate, arm, False, target, ws if arm == "rho" else rs
        if replicate == 0:
            yield replicate, 677, True, target, rs
            yield replicate, "rho", True, target, ws


def expired(signum, frame):
    raise TimeoutError("native panel arm exceeded its wall limit")


def run(args, frozen):
    args.raw.mkdir(exist_ok=False, parents=True)
    hashes = {str(path): sha(path) for path in (args.graph, args.rho)}
    receipt = {"revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
               "binaries": hashes, "platform": platform.platform(), "python": platform.python_version(),
               "seed_sha256": sha(HERE / "seeds.json"), "timeout_s": 60}
    (args.raw / "manifest.json").write_text(json.dumps(receipt, indent=2) + "\n")

    signal.signal(signal.SIGALRM, expired)
    with (args.raw / "commands.jsonl").open("x") as log:
        for replicate, arm, repeat, target, seed in cases(frozen):
            prefix = f"{replicate:02}-{arm}" + ("-aa" if repeat else "")
            command = [str(args.graph), str(frozen["max_queries"]), frozen["levers"], str(frozen["threads"]),
                       "--panel", str(arm), seed] if arm != "rho" else [str(args.rho), seed]
            command += list(map(str, target))
            started = datetime.now(timezone.utc).isoformat()
            start = time.perf_counter_ns()
            with (args.raw / f"{prefix}.out").open("xb") as out, (args.raw / f"{prefix}.err").open("xb") as err:
                process = subprocess.Popen(command, stdout=out, stderr=err)
                signal.setitimer(signal.ITIMER_REAL, 60)
                try:
                    _, status, usage = os.wait4(process.pid, 0)
                    exit_code = os.waitstatus_to_exitcode(status)
                except TimeoutError:
                    process.kill()
                    _, status, usage = os.wait4(process.pid, 0)
                    exit_code = 124
                finally:
                    signal.setitimer(signal.ITIMER_REAL, 0)
                process.returncode = os.waitstatus_to_exitcode(status)
            elapsed = time.perf_counter_ns() - start
            record = {"id": prefix, "replicate": replicate, "arm": arm, "repeat": repeat, "target": target,
                      "seed": seed, "argv": command, "exit": exit_code, "started_utc": started, "wall_ns": elapsed,
                      "cpu_s": usage.ru_stime + usage.ru_utime,
                      "out_sha256": sha(args.raw / f"{prefix}.out"), "err_sha256": sha(args.raw / f"{prefix}.err")}
            log.write(json.dumps(record) + "\n")
            log.flush()


def verify_ic(result, size, target, seed, points, large):
    assert result["support_size"] == size
    assert result["base_size"] == size - 168 and result["lp_pool_size"] == 168
    assert tuple(result["public_target"]) == target and result["seed"] == "0x" + seed
    assert result["pair_entries"] == 2 * size * (size - 1)
    queries = result["queries"]
    assert result["probe_additions"] == result["pair_entries"] * len(queries)
    stream = words(int(seed, 16))
    for label, query in enumerate(queries):
        a, b = next(stream) % N, next(stream) % N
        assert (query["label"], query["a"], query["b"]) == (label, a, b)
        assert tuple(query["query"]) == add(mul(a, G), mul(b, target))
    classes = Counter()
    seen = set()
    for row in result["relation_rows"]:
        label, terms = row["label"], row["terms"]
        signature = (label, tuple(map(tuple, terms)))
        assert 0 <= label < len(queries) and signature not in seen
        seen.add(signature)
        assert len(terms) == 4 and len({i for i, _ in terms}) == 4
        assert all(0 <= i < size and sign in (-1, 1) for i, sign in terms)
        total = None
        regular = 0
        for i, sign in terms:
            x, y = points[i]
            total = add(total, (x, sign * y % P))
            regular += x not in large
        assert total == tuple(queries[label]["query"])
        classes[label, regular] += 1
    for label, query in enumerate(queries):
        assert query["classes_by_base_terms"] == [classes[label, n] for n in range(5)]
    assert result["classes_by_base_terms"] == [sum(classes[j, n] for j in range(len(queries))) for n in range(5)]
    scalar = result["recovered_scalar"]
    if scalar is not None:
        assert result["recovered_scalar_replay"] and 0 < scalar < N and mul(scalar, G) == target
    else:
        assert not result["recovered_scalar_replay"]


def load_ic(path):
    return json.loads(path.read_text())


def verify_rho(path, target, seed):
    reports = [json.loads(line) for line in path.read_text().splitlines()]
    assert sorted(row["policy"] for row in reports) == [5, 6]
    for row in reports:
        assert tuple(row["target"]) == target and row["seed"] == seed
        result = row["result"]
        assert result["gae"] == result["group_ops"]["adds"] + result["group_ops"]["doubles"]
        scalar = result["recovered"]
        if scalar is not None:
            assert row["replay"] and result["verified"] and 0 < scalar < N and mul(scalar, G) == target
        else:
            assert not row["replay"] and not result["verified"]
    return {row["policy"]: row["result"] for row in reports}


def verify(args, frozen):
    points, large = fixture(max(frozen["total_support"]))
    assert mul(N, G) is None
    rows = [json.loads(line) for line in (args.raw / "commands.jsonl").read_text().splitlines()]
    expected = list(cases(frozen))
    assert len(rows) == len(expected)
    timings, recovered, results = {}, {}, {}
    for record, (replicate, arm, repeat, target, seed) in zip(rows, expected):
        assert (record["replicate"], record["arm"], record["repeat"]) == (replicate, arm, repeat)
        assert (tuple(record["target"]), record["seed"]) == (target, seed)
        path = args.raw / (record["id"] + ".out")
        assert record["out_sha256"] == sha(path)
        assert record["err_sha256"] == sha(args.raw / (record["id"] + ".err"))
        key = replicate, arm, repeat
        if record["exit"] != 0:
            print(f"{record['id']} process failure {record['exit']}", file=sys.stderr)
            continue
        timings[key] = record
        if arm == "rho":
            result = verify_rho(path, target, seed)
            recovered[key] = all(row["verified"] for row in result.values())
        else:
            result = load_ic(path)
            verify_ic(result, arm, target, seed, points, large)
            recovered[key] = result["recovered_scalar"] is not None
        results[key] = result

    zero = (0, 677, False)
    assert normalized(args.raw / "00-677.out") == normalized(args.raw / "00-677-aa.out")
    assert results[zero]["charged_group_work"] == results[0, 677, True]["charged_group_work"]
    for policy in (5, 6):
        left, right = (results[0, "rho", repeat][policy] for repeat in (False, True))
        assert {k: v for k, v in left.items() if k != "wall_ns"} == {k: v for k, v in right.items() if k != "wall_ns"}
    for name in ("archived", "current", "panel-historical", "panel-legacy-cli"):
        result = load_ic(args.raw / f"{name}.json")
        assert tuple(result["public_target"]) == Q
        assert result["recovered_scalar"] == 987_654_321 and mul(result["recovered_scalar"], G) == Q
        assert result["total_group_additions"] == 10_987_751
        assert normalized(args.raw / f"{name}.json") == frozen["historical_replay"]["normalized_sha256"]

    summary = {"runs": len(rows), "verified_signed_rows": 0, "support": {}, "rho": {}}
    for arm in frozen["total_support"]:
        keys = [(i, arm, False) for i in range(10) if (i, arm, False) in results]
        reports = [results[key] for key in keys]
        summary["verified_signed_rows"] += sum(len(report["relation_rows"]) for report in reports)
        baseline = [results[key[0], 677, False] for key in keys if (key[0], 677, False) in results]
        matched = [results[key] for key in keys if (key[0], 677, False) in results]
        paired = [a["total_group_additions"] / b["total_group_additions"] for a, b in zip(baseline, matched)]
        stage_medians = {}
        for name in ("a_fixture", "b_setup_base_signed", "c1_table_pairs", "c2_table_xindex",
                     "e_query_scalar_setup", "f_collection", "g_sort_graph_replay", "i_recovery_check"):
            stage_medians[name] = median(row["stage_us"].get(name, 0) for row in reports)
        summary["support"][arm] = {
            "recovered": sum(recovered[key] for key in keys), "completed": len(keys),
            "queries": [len(row["queries"]) for row in reports],
            "group_adds": [row["total_group_additions"] for row in reports],
            "median_group_adds": median(row["total_group_additions"] for row in reports),
            "paired_baseline_over_group_adds": median(paired),
            "median_process_wall_ms": median(timings[key]["wall_ns"] for key in keys) / 1e6,
            "median_process_cpu_ms": median(timings[key]["cpu_s"] for key in keys) * 1000,
            "median_peak_rss_kb": median(row["vm_hwm_kb"] for row in reports),
            "median_stage_us": stage_medians,
            "median_fp_muls": median(row["charged_group_work"]["fp_multiplications"] + row["fixture_work"]["fp_multiplications"] for row in reports),
        }
    for policy in (5, 6):
        keys = [(i, "rho", False) for i in range(10) if (i, "rho", False) in results]
        reports = [results[key][policy] for key in keys]
        paired_ratios = {}
        for arm in frozen["total_support"]:
            paired_ratios[arm] = median(results[key[0], arm, False]["total_group_additions"] / results[key][policy]["gae"]
                                        for key in keys if (key[0], arm, False) in results)
        summary["rho"][policy] = {
            "recovered": sum(row["verified"] for row in reports), "completed": len(reports),
            "median_gae": median(row["gae"] for row in reports),
            "median_policy_wall_ms": median(row["wall_ns"] for row in reports) / 1e6,
            "median_combined_process_wall_ms": median(timings[key]["wall_ns"] for key in keys) / 1e6,
            "median_paired_graph_over_rho_gae": paired_ratios,
        }
    print(json.dumps(summary, indent=2))


def normalized(path):
    return hashlib.sha256(subprocess.check_output(["jq", "-S", NORM, path])).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["run", "verify"])
    parser.add_argument("raw", type=Path)
    parser.add_argument("--graph", type=Path)
    parser.add_argument("--rho", type=Path)
    args = parser.parse_args()
    frozen = manifest()
    if args.mode == "run":
        if not args.graph or not args.rho:
            parser.error("run requires --graph and --rho")
        run(args, frozen)
    else:
        verify(args, frozen)


if __name__ == "__main__":
    main()
