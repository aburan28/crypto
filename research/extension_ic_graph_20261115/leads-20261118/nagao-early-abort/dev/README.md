# nagao-early-abort: where failing Nagao residuals spend their work (dev, not frozen)

Dev record, 2026-12-03 (round 10, lead 4). Everything here is [pcc:unverified].
There is no protocol, no nonce of its own and no frozen build. A forked agent
produced it in scratch only. Nothing was committed by that agent.

## Setup

- Source: the l1c1-cost counted build, copied from the descent-dev scratch tree.
  It has the size cap lifted, the counted linear stage behind `--features counted`,
  and lane file `l1c1_cost.rs` plus dev patches:
  - `patches/prof_cover.py`, `prof_la.py`, `prof_f4.py` and `prof_arm.py`: uncharged
    profiling snapshots. With `NAGAO_PROF=<file>` they write one JSONL row per residual.
  - `patches/kz.py` adds the KZ prototype behind `NAGAO_KZ=1`.
  - `dev-sources.sha256` holds the patched files' hashes.
- Targets: the first 12 targets of the frozen l1c1-cost run (`p1009`). They are
  read-only copies of its `prepare` outputs. The collect seed and public SHA-256 come
  from `target.primary.tsv`. Driver: `runarm.sh`.
- Identity [pcc:unverified]: `ident.py` compares `chain_at_end`, `rows`, `scalar`, `accepted_at`,
  `processed`, `tau`, `tau1`, `verified`, `full_rows`, `l1_rows` and `trace`. The
  unpatched frozen-run binary (`descent-dev/bin/counted`) reproduces the frozen run's
  recorded `arm-l1c1` det.json on t0000 and t0001, counted window included. The dev
  build with KZ off is identical to that binary on all 12 targets, and its counted
  window has R = 1.0 exactly.

## Profile (l1c1 arm, 12 targets, 7068 residuals; `profile.txt`) [pcc:unverified]

Per residual, about 7.2e8 bitops:

| Part | Share |
|---|---:|
| F4 trace replay | 0.61 |
| Linear stage | 0.38 |
| ↳ Krylov | 0.30 |
| ↳ Berlekamp–Massey | 0.016 |
| ↳ roots, gcd(f, x^p − x) | 0.052 |
| ↳ normal-form table | 0.005 |
| ↳ read-out | ≤ 0.003 |
| Post-processing (univariate, factor-base lookup, y, sign) | 0.005 |
| Weil forms | 0.005 |

The final interreduction inside the replay is 1% of the replay. In the replay's
trace (t0000: 6 steps, 125 pair rows, 36 new polynomials), 40 of the 42 polynomials
stay alive, so pruning dead rows from the trace has nothing to remove.

## How residuals fail [pcc:unverified]

- 36.4% of residuals have no F_p point on the Weil system. That is known only at
  the gcd in `roots_in_fp`, after about 95% of the residual's work. The read-out is
  already skipped then: this is the existing early stop.
- 63.4% have between 1 and 7 points, distributed like Poisson(1). On every point
  the degree-6 univariate has 0–5 roots in F_p: 2584, 2645, 1369, 411, 142 and 1 points.
- 12 points split completely, about 1/600, close to 1/6!. Every one of them gave
  a decomposition.
- No point failed the factor-base, y or sign checks.

## Why an exact early rejection cannot preserve identity

The chain is `chain_step(i, sorted sols)`, and L1 runs `l1_match` on every F_p
point of every residual, including the 99.9% whose Nagao decomposition fails.
Identity therefore needs the full F_p solution set of every residual. That set
is ready only at the end of the linear stage. Failure is first decidable in
post-processing, which is 0.5% of the work, so an abort there saves at most 0.5%.
The suggested gcd(f, x^p − x) early stop is already in place.

An early rejection that skips any real work therefore changes the chain or the L1
rows. It is possible only if the chain identity is relaxed, which is an owner
decision. Even then it is not available before F4.

## Cheaper exact processing: KZ prototype [pcc:unverified]

The 20 non-unit columns of M_{x_n} are stored dense at 96.5% fill: about 45 zeros
out of 1280 entries. Each of the 2δ − 1 = 127 Krylov products multiplies those zeros.

KZ stores every non-unit column compressed. The compression is one scan, charged
as words. The sums mod p are the same, so the sequences and everything downstream
are identical.

| Arm | Targets | Identical | R_nagao | R_window (descent) |
|---|---:|---|---:|---:|
| l1c1 | 12 | 12 | 0.98933 | 0.99165 (per target 0.9904–0.9961) |
| base | 4 | 4 | 0.99391 | 0.99392 |

End to end, that is about 0.25% of the p1009 mean, a negligible change. Indicative
CPU time rose (B/A = 1.019 and 1.028 on the non-isolated host): the scalar sparse
loop is slower than the SIMD dense dot product.

## Where the descent constant could still move (not done)

- **The F4 replay kernel (61%).** Row reduction in the replayed matrices is a
  separate lead, not an early abort.
- **Block Wiedemann in the Krylov stage.** All 6 read functionals are already
  computed, so about δ + δ/6 ≈ 75 products would suffice instead of 127, and the
  read-out needs only δ terms. This pays only with a fast matrix
  Berlekamp–Massey: a dense 64³/3 solve costs more than it saves.
