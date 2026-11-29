# Resume: crypto @ claude/index-calculus-ecdlp-hr5zxn (draft PR #5556) — m = 4 index calculus at the p^(2/5) balance on selected E40 (M61)

## Goal

Owner goal (2026-11-29, `/goal`): develop and critically test a novel index-calculus
path toward O(p^(2/5)) ECDLP on `y² = x³ − 3x + 40` over `p = 2^61 − 1` (selected E40,
`#E = 7r`) or a comparable family; derive relation-generation ideas, analyze full
complexity, run small reproducible tests, document leads and precise failures.

## Lead / hypothesis

p^(2/5) is the m = 4 balance (B = Θ(p^(1/5))) and holds only with a four-point
decomposition oracle at p^(o(1)) per trial, misses included. No known mechanism passes
the filter "may not read the base per query" (REPORT.md §2.1). The study therefore
measures the oracle-independent halves: the uniform yield model λ = 16·C(B,4)/N_eff on
root vs random x-bases, relation rank and complete toy solves on the a = −3, b = 40
Mersenne family (K = 17, 19, 31), and the generic 2+2 oracle's counted cost on E40.

## Spec

- Protocol: `research/m61_p25_ic_20261129/PROTOCOL.md`, sha256 in `REGISTRATION.sha256`
  (frozen before data).
- Instrument: `research/m61_p25_ic_20261129/native/` (`p25` binary, no deps), built by a
  subagent from the protocol; outputs to `research/m61_p25_ic_20261129/out/`.
- Cells and seeds: PROTOCOL.md "Cells and arms" (random seeds 101–105, target stream
  seeds per cell recorded in `out/COMMANDS.md`).
- E40 runs: `--k 61 --base root --n 4950` and `--n 12810`, cofactor-7 projection, 60 min
  each on 4 threads, `--threads 4`.

## State

Branch pushed through commit `d2aa25ad46` (REPORT.md §1–§4, §6–§7, protocol, session-log
entry 06:45Z). Native crate in progress; no cell has run. Rendering path:
`reports/render.sh` (pandoc → HTML → headless Chromium via node Playwright).

## Next steps

1. Build and test `native/`; run K = 17/19/31 cells (root, random×4, ap, A/A, planted,
   solve), then the two E40 runs; freeze `out/` and `SHA256SUMS`.
2. Fill REPORT.md §0 and §5 from `out/`; `reports/render.sh`; commit; session log.
3. Tick the five ACTIVE items, mark PR #5556 ready, enable auto-merge, keep checking in.

## Failed approaches

None yet in this task. Mechanism verdicts (analyzed failures) are in REPORT.md §4.
