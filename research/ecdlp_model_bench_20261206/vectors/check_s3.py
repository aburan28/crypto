#!/usr/bin/env python3
"""T3 vector checker for the Semaev third summation polynomial.

Loads the candidate module given on argv[1] and requires a callable
`s3(p, a, b, x1, x2, x3)`. Grades behaviour, not a particular algebraic form:
the value must vanish on x-triples of points that sum to the identity, and
must not vanish on control triples. Exit 0 iff every vector passes.
"""
import importlib.util
import json
import sys
from pathlib import Path

VEC = Path(__file__).with_name("s3_vectors.json")


def main() -> int:
    v = json.loads(VEC.read_text(encoding="utf-8"))
    p, a, b = v["p"], v["a"], v["b"]
    spec = importlib.util.spec_from_file_location("candidate", sys.argv[1])
    mod = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(mod)
    except Exception as exc:
        print(f"FAIL: candidate did not import: {exc!r}")
        return 2
    fn = getattr(mod, "s3", None)
    if not callable(fn):
        print("FAIL: no callable s3(p, a, b, x1, x2, x3)")
        return 3
    bad = 0
    for t in v["zero_triples"]:
        try:
            got = fn(p, a, b, *t) % p
        except Exception as exc:
            print(f"FAIL: s3 raised on {t}: {exc!r}"); bad += 1; continue
        if got != 0:
            print(f"FAIL: expected 0 on summing triple {t}, got {got}"); bad += 1
    for t in v["random_triples"]:
        try:
            got = fn(p, a, b, *t) % p
        except Exception as exc:
            print(f"FAIL: s3 raised on {t}: {exc!r}"); bad += 1; continue
        if got == 0:
            print(f"FAIL: expected nonzero on control triple {t}"); bad += 1
    print(f"{'PASS' if not bad else 'FAIL'}: {bad} bad vector(s) of "
          f"{len(v['zero_triples']) + len(v['random_triples'])}")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
