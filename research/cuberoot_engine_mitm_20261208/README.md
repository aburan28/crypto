# Balanced 3+3 meet-in-the-middle decomposition for the m=6 lane

**Verdict.** The balanced 3+3 meet-in-the-middle engine is the best *generic*
decomposition candidate measured in this lane so far, and it is still not the
cube-root oracle. At `p = 2^32` one residual costs **45,936** curve additions
on the query (**3.14x** the `B² = 9p^{1/3}` envelope) and **276,936** additions
with the table rebuilt (**18.9x** the envelope); the `p^{1/3}` goal therefore
stays blocked, with a `Θ(p^{1/6})` time gap and `Θ(p^{1/2})` table memory. The
engine does supersede the lane's earlier `O(|V|⁴)` baby-giant candidate: at
`p = 2^32` the baby-giant query needs **2,736,191** additions, **187x** the
envelope (**60x** the MITM query).

This is a measured toy/synthetic cost study. No PCC claim, no speedup or
breakthrough claim.

## The question

`OPEN_TARGET.md` asks for a decomposition oracle that writes a residual
`R ∈ E(F_p)` as a sum of six factor-base points in at most `B² = 9p^{1/3}`
curve operations per residual. `DECODER_BG.md` measured one candidate (2-sum
table plus 4-sum scan, `O(|V|⁴)` worst case) and found it fails. This artifact
measures the standard balanced alternative: a 3-sum table and a 3-sum scan
(the only meet-in-the-middle split of a six-sum that balances).

## What was measured

- **Frozen protocol:** `protocol.json` (seeds, instances, cost units and kill
  criteria fixed before execution; `isogeny-labs/experiment-seeds/v1` stream
  derivation, CPython 3.12.8 MT19937).
- **Instances:** self-generated curves at `k = 16, 20, 24, 28, 32` bits,
  `p` = largest prime below `2^k`, one curve per size, eight residuals per
  curve, factor base `V = {x < B}` with `B = 3·round(p^{1/6}) + 3` and both
  signs of `y` (the lane's convention).
- **Residuals:** each is a planted sum of six factor-base points drawn with
  replacement, so a decomposition provably exists; the planted indices are
  recorded but never given to the engine.
- **Cost unit:** one call to the lane's affine `add()` (one field inversion
  inside it). Table probes and entries are counted separately.
- **Engines:** `mitm` (3-sum table, 3-sum scan) and `baby_giant` (2-sum
  table, 4-sum scan, the `DECODER_BG.md` candidate) on the *same* curves and
  residuals (paired inputs).
- **Controls:** all 60 engine trials at the frozen sizes (40 MITM residuals
  and 20 baby-giant residuals over 40 distinct planted targets, the engines
  sharing the first four targets of each curve) were found **and verified**
  (`sum of the six returned points == R`); a truncated factor base of five
  points returned `None` after exactly `C(7,3) = 35` probes (full-scan path);
  a deterministic replay of `k = 24` reproduced every residual record
  bitwise.

## Results, frozen panel

`B² = 9p^{1/3}`; `transient` = table build + mean query; `amortised(8)` divides
the one shared table by the eight residuals it served.

| k | p | \|V\| | B² | table | build adds | query adds | transient adds | transient / B² | amortised(8) / B² | query / B² | BG query adds | BG query / B² |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 16 | 65521 | 20 | 363 | 1,349 | 1,650 | 70 | 1,720 | 4.74 | 0.76 | 0.19 | 832 | 2.3 |
| 20 | 1048573 | 32 | 914 | 5,503 | 6,256 | 943 | 7,199 | 7.87 | 1.89 | 1.03 | 5,217 | 5.7 |
| 24 | 16777213 | 38 | 2,304 | 9,175 | 10,260 | 661 | 10,921 | 4.74 | 0.84 | 0.29 | 20,212 | 8.8 |
| 28 | 268435399 | 68 | 5,806 | 52,495 | 55,930 | 7,219 | 63,149 | 10.88 | 2.45 | 1.24 | 405,072 | 69.8 |
| 32 | 4294967291 | 110 | 14,629 | 221,979 | 231,000 | 45,936 | 276,936 | 18.93 | 5.11 | 3.14 | 2,736,191 | 187.0 |

Raw records: `runs/mitm_ledger.json`; summary and controls:
`runs/mitm_summary.json`; console log: `runs/run.log`.

The `k = 24` row is the panel's noisiest: the realised factor base has 38
points where `B = 51` suggests about 50, and that single instance drags the
five-point fits.

## Fitted exponents (log–log slope against `p`)

| quantity | frozen panel (5 sizes) | exploratory panel (4 fresh sizes) |
|---|--:|--:|
| MITM table build | 0.435 | 0.420 |
| MITM query | 0.542 | 0.515 |
| MITM transient | 0.445 | 0.422 |
| MITM transient / B² | 0.112 | 0.089 |
| baby-giant query | 0.741 | 0.692 |
| baby-giant transient | 0.722 | 0.668 |

The exploratory panel (`k = 18, 22, 26, 30`, four residuals each, fresh
streams, reported separately in `runs/exploratory_summary.json`) was added
after the frozen run because the five-point fit scatters; it never replaces or
rerolls the frozen panel. Its `0.515` query exponent is the cleanest
confirmation that the measured query exponent is `1/2`, not `1/3`.

## Why the numbers look like this

Write `n = |V| ≈ B = 3p^{1/6}`.

- The 3-sum table holds `Θ(n³) = Θ(p^{1/2})` entries and costs `Θ(n³)` adds to
  build.
- A probe compares `R - s3` with the table of size `Θ(n³)`, so the expected
  number of probes per residual is `p / Θ(n³) = Θ(p^{1/2})` (each probe is one
  add after the `R - V_i` and `(R - V_i) - V_j` precomputations).
- Hence query and build are both `Θ(p^{1/2})`, the envelope is `Θ(p^{1/3})`,
  and the gap is `Θ(p^{1/6})` in time. The table alone is `Θ(p^{1/2})` memory.
- The baby-giant's table is `Θ(n²)` and its scan `Θ(n⁴)`, so its expected
  probes are `p/Θ(n²) = Θ(p^{2/3})`: the exponent `0.74` measured here, and
  the reason it loses to MITM by 60x already at `p = 2^32`.

Two empirical caveats belong in the record. First, early exit is real: with
`n⁶ ≈ 729p`, a planted residual has of order `n⁶/p ≈ 729` ordered
representations, so the scan stops long before enumerating the whole table.
That is why a *query* looks cheap next to the `O(|V|³)`/`O(|V|⁴)` worst-case
bound. Second, the probe counts scatter by roughly `0.3x–5x` around the
uniform model `p/|table|` (e.g. `k = 20`: 856 probes against 190 predicted;
`k = 24`: 594 against 1,828). Factor-base sums are not uniform over the curve,
which is the same non-uniformity the lane's D2/D4 Lean work measures; a
uniform-random model of the oracle is not reliable at any size.

## Projection to `p = 2^128` (projection, not a measurement)

Closed-form exponent anchored on the largest measured instance (`k = 32`):

| quantity | value | log₂ |
|---|--:|--:|
| MITM table build | 6.50e19 | 65.8 |
| MITM query | 1.29e19 | 63.5 |
| MITM transient | 7.80e19 | 66.1 |
| MITM table entries | 6.25e19 | 65.8 |
| baby-giant query | 5.05e25 | 85.4 |
| envelope `B²` | 6.28e13 | 45.8 |

So the honest distance at campaign scale is about **2²⁰** in time and **2²⁰**
in memory for the MITM engine (2³⁹ for the baby-giant query). No constant
factor closes that; the exponent has to move.

## What this means for the campaign

1. **The `p^{1/3}` goal stays blocked.** The best generic six-sum decomposition
   is `Θ(p^{1/2})` per residual; the lane needs a mechanism that is not generic
   k-sum.
2. **Small-`p` validation is a trap.** At `p = 2^16` the MITM *query* is
   `0.19x` the envelope — a toy run would "pass" the oracle budget — while at
   `p = 2^32` it is `3.14x` and the trend is `p^{1/6}`. Any future engine claim
   must be measured across size doublings, as here, not at one toy point.
3. **The open direction is structural.** The campaign's low-bit concentration
   results (D2/D3/D4 dispatches, the fibre excess `Θ(log b)`) are the only
   measured mechanisms that make factor-base sums non-uniform. An oracle that
   beats `p^{1/2}` has to exploit that structure (e.g. restricting the 3-sum
   table to a sub-cube where the pattern is forced), not a better generic
   meet-in-the-middle.
4. **Amortisation does not save it.** Sharing one table over eight residuals
   still leaves the transient cost at `5.1x` the envelope at `p = 2^32`, and
   the table is the memory bottleneck at campaign scale.

## Honest scope

- One instance per frozen size, single host, CPython affine arithmetic with a
  modular exponentiation per addition; the artifact compares **additions**, not
  wall time (seconds are recorded in the ledger only as diagnostics).
- The realised `|V|` deviates from `3p^{1/6}` at some sizes; fits are reported
  for both the frozen and the exploratory panel rather than one cherry-picked
  number.
- The projection is a power-law extrapolation of a measured trend, clearly
  labelled; it is not a campaign-scale run.
- No Lean formalisation, no PCC id, no benchmark or leaderboard record, no
  claim about any real curve.

## Replay

```
python3 research/cuberoot_engine_mitm_20261208/src/run_experiment.py
python3 -m pytest research/cuberoot_engine_mitm_20261208/tests -q
```

The run rebuilds `runs/mitm_ledger.json`, `runs/mitm_summary.json` and
`runs/exploratory_summary.json` deterministically from the frozen streams;
`summary.replay_check` records the `k = 24` bitwise replay. Provenance:
`src/lane_curve.py` is the lane's `curve.py` copied verbatim at commit
`62fd5bf3e7fb612f15685d363b75004b946ae204`, sha256
`3e92094e…0fe1c8e1`, pinned by a test.

## Files

- `protocol.json` — frozen seed manifest, instances, cost units, kill criteria.
- `src/engine_mitm.py` — factor base, curve generation, both engines.
- `src/run_experiment.py` — the protocol runner and summaries.
- `src/lane_curve.py` — vendored lane arithmetic (pinned).
- `tests/test_engine_mitm.py` — recovery, verification, negative control,
  cost identities, provenance pin.
- `runs/` — ledger, summaries and console log.
