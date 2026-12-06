#!/usr/bin/env bash
# Positive control. Not a model: a script that answers each item correctly,
# keyed off the prompt text. If this arm does not score 4/4 on the runnable
# items, the graders reject correct answers and the instrument is broken.
set -euo pipefail
p="$(cat)"
if   grep -q "tau_enumerated_not_in_kernel" <<<"$p"; then
  echo '{"cause": "enumeration_cut_conflated_with_failure"}'
elif grep -q "HashMap of candidate fibres" <<<"$p"; then
  echo '{"cause": "nondeterministic_tie_break"}'
elif grep -q "third Semaev summation polynomial" <<<"$p"; then
  cat <<'EOF'
```python
def s3(p, a, b, x1, x2, x3):
    e1 = x1 + x2 + x3
    e2 = x1 * x2 + x1 * x3 + x2 * x3
    e3 = x1 * x2 * x3
    return ((e2 - a) ** 2 - 4 * e1 * (e3 + b)) % p
```
EOF
elif grep -q "injected flaw" <<<"$p"; then
  echo '{"flaw_kind": "unpriced_native_work", "location": "the factor-base build in Arm A, reported as setup, not charged"}'
elif grep -q "relation-collection row" <<<"$p"; then
  echo '{"trials": 1469901, "relations": 457, "rank": 457}'
else
  echo '{"error": "oracle has no answer for this item"}'
fi
