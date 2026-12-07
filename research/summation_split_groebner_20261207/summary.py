"""Summarize paired exact matches, failure counts, and per-case medians."""

import argparse
import json
from collections import Counter, defaultdict
from math import exp, log
from statistics import median


def main():
    opts = argparse.ArgumentParser(description=__doc__)
    opts.add_argument("log")
    opts.add_argument("--baseline", default="stdfglm")
    args = opts.parse_args()
    with open(args.log) as fp:
        header = json.loads(next(fp))
        methods = header["args"]["methods"]
        by_case = defaultdict(dict)
        failures = Counter()
        hashes = defaultdict(set)
        for line in fp:
            row = json.loads(line)
            case, method = row["seed"], row["method"]
            rows = by_case[case].setdefault(method, {})
            if row["status"] != "ok":
                failures[method, row["status"]] += 1
            else:
                hashes[case].add(row["basis"])
                if not row["warmup"]:
                    rows[row["trial"]] = row["wall_ns"]

    print(f"{'Case':>5} " + " ".join(f"{m:>14}" for m in methods))
    speeds = defaultdict(list)
    for case, stages in sorted(by_case.items()):
        def display(times):
            return f"{median(times.values()) / 1e6:13.3f}" if times else f"{'missing':>13}"
        print(f"{case:5d} " + " ".join(f"{display(stages.get(m, {})):>14}" for m in methods))
        if len(hashes[case]) != 1:
            raise ValueError(f"basis mismatch at {case}")
        base = stages.get(args.baseline, {})
        for method, times in stages.items():
            pairs = base.keys() & times.keys()
            if pairs:
                speeds[method].append(median(base[i] / times[i] for i in pairs))
    for method, values in speeds.items():
        geomean = exp(sum(map(log, values)) / len(values))
        print(f"{args.baseline} / {method}: {geomean:.2f}x geometric mean "
              f"({len(values)} paired cases, {min(values):.2f}–{max(values):.2f}x)")
    if failures:
        print("Failures, including warmups:", dict(failures))


if __name__ == "__main__":
    main()
