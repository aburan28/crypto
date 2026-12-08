#!/usr/bin/env python3
"""Run bounded same-point upstream/optimized correctness pairs on a CUDA host."""

from __future__ import annotations

import argparse
import json
import platform
import random
import subprocess
from dataclasses import asdict
from pathlib import Path

from runner import rckangaroo_solve, secp256k1_public_key


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--upstream", required=True)
    parser.add_argument("--optimized", required=True)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--gpu", default="0")
    parser.add_argument("--timeout", type=float, default=300)
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    rng = random.Random(20261118)
    fixtures = [0x100000000 + rng.randrange(1 << 32) for _ in range(5)]
    panel = {
        "platform": platform.platform(),
        "range_bits": 32,
        "start_hex": "100000000",
        "gpu": args.gpu,
        "timeout_per_arm": args.timeout,
        "targets": [secp256k1_public_key(k) for k in fixtures],
        "fixture_scalars_hex": [f"{k:x}" for k in fixtures],
        "purpose": "same-point device correctness and process-level diagnostics",
        "online_speedup": None,
        "runs": [],
    }
    try:
        device = subprocess.run(
            ["nvidia-smi", "-q"], capture_output=True, text=True, timeout=15, check=False
        )
        (output / "nvidia-smi.txt").write_text(device.stdout + device.stderr)
    except (OSError, subprocess.TimeoutExpired) as error:
        (output / "nvidia-smi.txt").write_text(str(error))
    (output / "panel.json").write_text(json.dumps(panel, indent=2) + "\n")
    for index, (scalar, key) in enumerate(zip(fixtures, panel["targets"])):
        order = ["upstream", "optimized"] if index % 2 == 0 else ["optimized", "upstream"]
        for variant in order:
            try:
                result = rckangaroo_solve(
                    key,
                    0x100000000,
                    32,
                    executable=getattr(args, variant),
                    artifact_dir=str(output / f"pair-{index}-{variant}"),
                    gpu=args.gpu,
                    dp_bits=14,
                    max_multiplier=5.0,
                    timeout=args.timeout,
                )
                row = asdict(result)
                row["matches_fixture"] = result.scalar_hex == f"{scalar:064x}"
            except (ValueError, OSError) as error:
                row = {"status": "launch_error", "error": str(error), "matches_fixture": False}
            row.update(variant=variant, pair=index)
            panel["runs"].append(row)
            (output / "panel.json").write_text(json.dumps(panel, indent=2) + "\n")
    panel["status"] = (
        "passed"
        if all(r["status"] == "solved" and r["matches_fixture"] for r in panel["runs"])
        else "failed"
    )
    (output / "panel.json").write_text(json.dumps(panel, indent=2) + "\n")
    print(json.dumps({"status": panel["status"], "output": str(output)}))
    return 0 if panel["status"] == "passed" else 1


if __name__ == "__main__":
    raise SystemExit(main())
