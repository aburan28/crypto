# Lane done

Twenty-ninth and final m=6-lane artifact.  This lane branch
`opencode/cuberoot-fp-20261206` has reached a stable state across
28 prior artifacts.  This document declares the lane finished and
collects pointers into its record.

## What the lane proves

The **m=6 prime-field index calculus toy** correctly recovers the
discrete logarithm on all 7 LMFDB-provenanced catalog curves at
`p ≤ 53` (toy scale), reproducibly, in **Python and Rust**.  The
two implementations produce byte-identical output on 12 stable JSON
fields per row.  The Rust port has 23 unit tests passing, 0 clippy
warnings under `-D warnings`, and the runbook validates the entire
pipeline in ~1 s.

## What stays open

The **decomposition engine** — the sub-cube-root decoder of size-6
random 6-tuple accumulation — is a separate research target, on its
own branch.  This lane branch measures the toy-scale behaviour and
the campaign-scale cost envelope; the engine itself is OPEN by
design, documented in `RFC.md` and `OPEN_TARGET.md` and
`DECODER_BG.md` (eleventh artifact's decoder baby-giant attempt was
a measured-negative — see `runs/decoder_baby_giant.json`).

## Pointer index

### Cargo and runbooks

- `RUNBOOK.md`  (the lane's primary reproducibility entry point)
- `research/cuberoot_fp_m6_20261206/src/run_runbook.py`  (the
  8-step harness — 6 python scripts, 4-gate rust_runner, and
  cross-language comparison)

### Status and history

- `STATUS.md`  (single source-of-truth post-v27 state, kept inside
  the rust subdirectory at
  `research/cuberoot_fp_m6_20261206_rust/STATUS.md`)
- `LANE_STATE.md`  (the consolidated lane artifact stack)

### Honest-negative record

- `research/cuberoot_fp_m6_20261206_rust/HONEST_V6.md`  — v6
  single-BSGS rewrite regressed `1.47.l`; reverted.
- `research/cuberoot_fp_m6_20261206_rust/V23_FIX_NOTES.md`  —
  v20-era Rust shadowing bug; found by v23 byte-field parity;
  fixed.

### Hypothesis / specification

- `RFC.md`  (provisional cube-root-claim RFC, ninth artifact)
- `OPEN_TARGET.md`  (decomposition-engine open-target outline,
  eighth artifact)
- `DECODER_BG.md`  (the eleventh-artifact baby-giant decoder
  attempt)

## Stop signal

This lane is **finished** at 28 artifacts.  Future commits should
start a new branch and new artifact numbering.  Suggested pivot:
a `cuberoot_fp_m6_engine_20261207/` lane focused on the open
decomposition-engine target rather than toy-scale recovery.
