"""Cold, paired six-summand M31 resultant versus completed native F4."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import statistics
import subprocess
import time


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--seed", type=int, default=11781661)
    parser.add_argument("--repetitions", type=int, default=9)
    parser.add_argument("--cap-seconds", type=int, default=90)
    args = parser.parse_args()
    binary = args.binary.resolve()
    digest = hashlib.sha256(binary.read_bytes()).hexdigest()
    observations = []
    with args.output.open("w") as output:
        for rep in range(args.repetitions):
            for kind_index, kind in enumerate(("planted", "unplanted")):
                f4_first = (rep + kind_index) % 2 == 0
                env = os.environ.copy()
                env["RAYON_NUM_THREADS"] = "4"
                env["RUST_MIN_STACK"] = "134217728"
                if f4_first:
                    env["S3_F4_FIRST"] = "1"
                else:
                    env.pop("S3_F4_FIRST", None)
                command = [
                    str(binary),
                    "f4-single",
                    str(args.seed),
                    "6",
                    str(args.cap_seconds),
                    kind,
                    "sliced-six-batched",
                ]
                started = time.perf_counter()
                try:
                    completed = subprocess.run(
                        command,
                        env=env,
                        capture_output=True,
                        text=True,
                        timeout=args.cap_seconds + 60,
                        check=False,
                    )
                    wall = time.perf_counter() - started
                    row = {
                        "rep": rep,
                        "kind": kind,
                        "f4_first": f4_first,
                        "binary_sha256": digest,
                        "external_wall_seconds": wall,
                        "exit_code": completed.returncode,
                    }
                    if completed.returncode == 0:
                        report = json.loads(completed.stdout)
                        assert report["seed"] == args.seed
                        assert report["kind"] == kind
                        assert report["f4_first"] == f4_first
                        row.update(report)
                    else:
                        row["stderr_tail"] = completed.stderr[-2000:]
                except subprocess.TimeoutExpired as error:
                    stderr = error.stderr or ""
                    if isinstance(stderr, bytes):
                        stderr = stderr.decode(errors="replace")
                    row = {
                        "rep": rep,
                        "kind": kind,
                        "f4_first": f4_first,
                        "binary_sha256": digest,
                        "external_wall_seconds": time.perf_counter() - started,
                        "exit_code": None,
                        "timed_out": True,
                        "stderr_tail": stderr[-2000:],
                    }
                observations.append(row)
                output.write(json.dumps(row, separators=(",", ":")) + "\n")
                output.flush()
                if row.get("f4_complete"):
                    ratio = row["f4_total_seconds"] / row["candidate_total_seconds"]
                    print(f"{kind} rep {rep}: {ratio:.1f}x", flush=True)
                else:
                    print(f"{kind} rep {rep}: incomplete or failed", flush=True)
    for kind in ("planted", "unplanted"):
        sample = [row for row in observations if row["kind"] == kind]
        if all(row.get("f4_complete") and not row["timed_out"] for row in sample):
            ratios = [row["f4_total_seconds"] / row["candidate_total_seconds"] for row in sample]
            print(
                f"{kind}: median paired {statistics.median(ratios):.2f}x; "
                f"minimum {min(ratios):.2f}x"
            )
        else:
            print(f"{kind}: incomplete panel")


if __name__ == "__main__":
    main()
