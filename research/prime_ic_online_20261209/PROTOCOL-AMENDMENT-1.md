# PROTOCOL amendment 1 — negative control redesign (frozen before its run)

**Date:** 2026-12-09. **Scope:** control design and verifier code only.
**Measurement rows A/B/C are untouched** (same runner binary path, same
seeds, same parameters; the runner gains an optional fifth argument whose
default is exactly the frozen `need_cols = A+1`).

## Why

The frozen negative control ("instance A with base 16 x 16 at seed 730099
must fail") did not fail: the 256-point base still yields a rank-17 basis
(`raw_online_neg.jsonl`, first run: `rank: 17, verified: true, exit 0`), so
the control could not detect a vacuously succeeding collector. A control that
cannot fail is not a control.

## New control (frozen here, before its run)

Instance A configuration (p = 2^31-1, base 24 x 24, seed 730099) with
`need_cols = 500`, unreachable at this base size (observed hits ~10^2): the
collector must return no basis and the runner must exit nonzero. Acceptance:
exit code != 0 and no `arm: "ic"` row with `verified: true`.

## Verifier defect fix (not a protocol change)

`verify_online.py` omitted the `+a` term in the doubling slope
(`l = 3x^2/a_coeff` instead of `(3x^2 + a)/2y`); with `a = p-3 != 0` every
coordinate replay mismatched. Fixed before re-running the verifier; the raw
rows were already verified in-engine by the runner's coordinate-only check.
