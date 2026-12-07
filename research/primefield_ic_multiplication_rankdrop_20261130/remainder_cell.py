#!/usr/bin/env python3
"""Exact single-cell wrapper around the frozen Protocol 006 producer."""

import argparse
import importlib.util
import json
from pathlib import Path

PATH = (Path(__file__).resolve().parents[1]
        / "primefield_ic_elliptic_normal_remainder_ideal_20261130/remainder_solver.py")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--p", type=int, required=True)
    parser.add_argument("--n", type=int, required=True)
    parser.add_argument("--arm", choices=("fresh", "planted"), required=True)
    args = parser.parse_args()
    fixtures = {31: (5, 10), 61: (6, 29), 101: (8, 15)}
    if args.p not in fixtures or args.n not in (5, 10):
        parser.error("frozen cell required")
    spec = importlib.util.spec_from_file_location("frozen_protocol006", PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    a, b = fixtures[args.p]
    result = module.solve_cell(args.p, a, b, args.n, args.arm)
    print(json.dumps(result, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()

