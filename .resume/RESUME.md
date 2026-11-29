# Resume: crypto @ claude/optimistic-pascal-ah2680 (draft PR #5603) — open leads of the prime-field IC p^(2/5) study

## Goal

Owner request (2026-11-29): "Make pr but also keep trying to do the open leads" of
`research/fp_ic_p25_20261129/report/REPORT.md` (merged in #5593): prime-field ECDLP index
calculus toward an O(p^(2/5)) exponent, reported as distance remaining, never pass/fail.

## Lead / hypothesis

(a) The isogeny tower (non-degenerate at infinity) keeps the F4 solving degree flat as
N = m·t grows while the Kummer tower's rises; X2 measured equal degrees at N = 8, 12 and
was killed by memory at N = 16. (b) FLINT's fast root finding gives a constant factor
over the schoolbook routine. (c) The Prime31 graph crate's pinned ranges are unchanged.
(d) A non-generic decomposition engine faster than k-SUM by r^(1/5) per residual.

## Spec

- Protocol: `research/fp_ic_p25_20261129/leads/LEADS_PROTOCOL.md` (frozen before any lead run).
- (a) runner `research/fp_ic_p25_20261129/leads/a_f4_n16/run_a.sh`: binary
  `target/release/examples/pkm_tower_pilot` (sha256 prefix 3fd954f332c18670), seeds of the
  X2 N = 16 cells, cap 14.5 GiB, 3 h per cell, Kummer then isogeny, never concurrent.
- (b) `leads/b_flint/`, (c) `leads/c_prime31_pins/`, (d) `leads/d_engine/` (each its own RESULTS.md).

## Runs in flight

- (a) `leads/a_f4_n16/run_a.sh` (background, about 1 to 3 h per cell; log `leads/a_f4_n16/run.log`,
  per-cell `*.meta.json` with wall, peak RSS and exit status). Restart: rerun the script; it
  overwrites nothing outside `leads/a_f4_n16/`.
- (b) and (c) run as Sonnet subagents writing only into their lead directories.

## Stop and success conditions

- (a) stops when both cells exit or hit the 3 h or 14.5 GiB cap; success = both cells finish,
  giving D at N = 16 per tower; a killed cell is reported INCONCLUSIVE with the memory reached.
- (b) success = FLINT installs and both arms agree on every root set; otherwise blocked, stated.
- (c) success = an extracted-range diff for both pinned files and, only if identical, a
  scratch build reproducing 10,987,751 additions; pins are never moved without that diff.
- (d) stops after one round of three proposals and two refuters each.
- No exponent or speed claim from any lead; every number [pcc:unverified].

## State

Branch at `3862263f05` (ACTIVE line only), draft PR #5603. Lead protocol written; (a)
runner and wrapper written, not yet started; (b) and (c) subagents started.

## Next steps

1. Start (a) through the checkpoint gate; start (d) idea round (Sonnet only).
2. Collect (a)–(d) RESULTS.md; update `research/fp_ic_p25_20261129/report/REPORT.md` with a
   dated "open leads" section; session log; ACTIVE tick; PR ready.

## Failed approaches

- X2 at N = 16 with a 12 GiB cap on a shared host: both cells killed by memory.
- A parallel study (`research/m61_p25_ic_20261129/`, PR #5556) derives that any oracle generic
  in the group law costs at least about p^(1/5) per query; lead (d) must start from it.
