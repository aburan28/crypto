#!/usr/bin/env python3
"""Positive control: an oracle arm that answers every item correctly.

Not a model. It matches the prompt on stdin against the item set and emits that
item's recorded correct answer. Reading the ground truth is the point: this arm
exists to show that the graders accept a correct answer, so if it ever scores
below full marks on the runnable items, a grader is rejecting correct work and
the instrument is broken.

It replaces a hand-written stub keyed on prompt greps, which silently stopped
covering items as the set grew: eight items were added and the stub scored them
`malformed` or `wrong`, leaving them unvalidated. This version covers every new
item with no edit.

`implement` is the one family whose ground truth is a vector set rather than an
answer, so a known-good solution is carried here.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ITEMS = Path(__file__).resolve().parent.parent / "items" / "v1"

GOOD_S3 = """```python
def s3(p, a, b, x1, x2, x3):
    e1 = x1 + x2 + x3
    e2 = x1 * x2 + x1 * x3 + x2 * x3
    e3 = x1 * x2 * x3
    return ((e2 - a) ** 2 - 4 * e1 * (e3 + b)) % p
```"""


def main() -> int:
    prompt = sys.stdin.read().strip()
    for path in sorted(ITEMS.glob("*.json")):
        item = json.loads(path.read_text(encoding="utf-8"))
        if item["prompt"]["text"].strip() != prompt:
            continue
        gt, fam = item["ground_truth"], item["family"]
        if fam == "diagnose":
            print(json.dumps({"cause": gt["cause"]}))
        elif fam == "audit":
            print(json.dumps({
                "flaw_kind": gt["flaw_kind"],
                # The first accepted phrase is a correct location by construction.
                "location": gt["location_accepts"][0],
            }))
        elif fam == "implement":
            print(GOOD_S3)
        elif fam == "predict":
            print(json.dumps({k: v["expected"] for k, v in gt["values"].items()}))
        elif fam == "prove":
            # No proof term is carried here; T4 is skipped until crypto-lean is
            # cloned, and a fabricated term would be worse than an honest gap.
            print("```lean\n-- no proof term carried by the oracle control\n```")
        else:
            print(json.dumps({"error": f"oracle has no answer shape for family {fam!r}"}))
        return 0
    print(json.dumps({"error": "oracle found no item matching this prompt"}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
