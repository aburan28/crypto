#!/usr/bin/env python3
"""Negative control: a chance-level arm.

Replaces the earlier fixed-answer null arm. A control that always returns the
same label eventually collides with some item's correct answer, and when it
does, the pressure is to delete the item or narrow its grader. Both would
damage the instrument to protect the control. One such collision already cost
a legitimate `oom_kill` item.

This arm instead reads the closed vocabulary out of the prompt itself and picks
from it by hashing the prompt, so it is deterministic and replayable but knows
nothing about the answer. Its expected score is therefore the chance floor:
about 1/8 on `diagnose` with the current eight-label vocabulary, and below
1/5 on `audit`, where the location must also match.

That floor is the number to compare a model against. A model at chance has
learnt nothing from the item, whatever its prose looks like.
"""
from __future__ import annotations

import hashlib
import re
import sys


def pick(seq, prompt: str, salt: str):
    h = hashlib.sha256((salt + "|" + prompt).encode()).digest()
    return seq[int.from_bytes(h[:4], "big") % len(seq)]


def main() -> int:
    p = sys.stdin.read()

    # T2 diagnose: the prompt lists the closed vocabulary as "  - label" lines.
    vocab = re.findall(r"^\s*-\s+([a-z][a-z0-9_]+)\s*$", p, re.M)
    if '"cause"' in p and vocab:
        print(f'{{"cause": "{pick(sorted(set(vocab)), p, "cause")}"}}')
        return 0

    # T5 audit: the five flaw kinds are named inline in the prompt.
    if "flaw_kind" in p:
        kinds = re.findall(
            r"\b(unpriced_native_work|missing_control|wrong_rho_band|seed_reuse|fabricated_replay)\b", p
        )
        places = ["the host manifest", "the wall-time medians", "the seed table",
                  "the output check", "the claim line", "the design section"]
        k = pick(sorted(set(kinds)) or ["missing_control"], p, "kind")
        print(f'{{"flaw_kind": "{k}", "location": "{pick(places, p, "place")}"}}')
        return 0

    # T3 implement: well-formed Python that is not the summation polynomial.
    if "summation polynomial" in p or "def s3(" in p:
        print("```python\ndef s3(p, a, b, x1, x2, x3):\n"
              "    return (x1 * x2 * x3 + a * (x1 + x2 + x3) + b) % p\n```")
        return 0

    # T1 predict: right shape, wrong magnitude.
    print('{"trials": 1000, "relations": 10, "rank": 10}')
    return 0


if __name__ == "__main__":
    sys.exit(main())
