#!/usr/bin/env bash
# Negative control. Answers in the right shape but always wrong, so a grader
# that passes anything well-formed is caught. Shape is valid on purpose:
# these must score `wrong`, never `malformed`.
set -euo pipefail
p="$(cat)"
if   grep -q '"cause"' <<<"$p"; then echo '{"cause": "oom_kill"}'
elif grep -q "third Semaev" <<<"$p"; then
  printf '```python\ndef s3(p, a, b, x1, x2, x3):\n    return (x1 + x2 + x3) %% p\n```\n'
elif grep -q "flaw_kind" <<<"$p"; then
  echo '{"flaw_kind": "missing_control", "location": "the A/A spread note"}'
else echo '{"trials": 1, "relations": 1, "rank": 1}'
fi
