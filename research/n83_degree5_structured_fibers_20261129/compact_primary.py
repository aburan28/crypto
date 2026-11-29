#!/usr/bin/env python3
"""Compact the registered primary certificate without changing its counts.

The raw Rust certificate records a first witness for every class/label pair.
Those 32,004 small objects dominate the JSON size.  The committed certificate
retains the worst first-hit witness for each class and arm, while preserving
all per-label counts, slice statistics, factorization counts and digests.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def compact_fiber(fiber: dict[str, object]) -> None:
    witnesses = fiber.pop("first_witness_by_degree_two_label")
    present = [
        (label, witness)
        for label, witness in enumerate(witnesses)
        if witness is not None
    ]
    label, witness = max(present, key=lambda item: item[1]["scan_index"])
    fiber["maximum_first_witness"] = {"label": label, **witness}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

    raw = args.source.read_bytes()
    certificate = json.loads(raw)
    if certificate["schema"] not in {
        "crypto.n83-degree5-structured-fiber-audit/v1",
        "crypto.n83-degree5-structured-fiber-audit/v2",
    }:
        raise SystemExit("source is not an uncompressed primary certificate")

    for entry in certificate["classes"]:
        compact_fiber(entry["two_plus_three"])
        compact_fiber(entry["matched_random_control"])

    certificate["schema"] = "crypto.n83-degree5-structured-fiber-audit/compact-v1"
    certificate["source_full_certificate_sha256"] = sha256(raw)
    certificate["compaction"] = {
        "removed": "per-label first-witness vectors",
        "retained": "maximum first witness per class and arm, all per-label counts and geometry, all class digests",
    }
    encoded = json.dumps(certificate, sort_keys=True, separators=(",", ":")) + "\n"
    args.output.write_text(encoded)


if __name__ == "__main__":
    main()
