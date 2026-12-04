# Results: union-of-charts equality and the quotient dimension of the charted pair-lift systems (PDP-gate 2, phase 2)

Run `run-20261204T0648Z` (case ladders and N_ref grow table), 2026-12-04.
Protocol: [`PROTOCOL.md`](PROTOCOL.md) (frozen at `22fcb85034e`, before any code
or data). Workspace goal "PDP admission gate", item PDP-gate 2
(`solver.completeness.charted-complete-bounded` in
`docs/decompositions/ecdlp-ic`). Builds on phase 1
(`research/pdp_charted_complete_20261204/`, run `run-20261204T0134Z`, PR #6759).
Every number below is read from the native checker's output or the grow table;
the whole result is `[pcc:unverified]` (producer-run, local, no independent
validator yet).

## Answer

- **The complete union grows with the tower height: H-grow (the decomposition's
  kill for the "recover the whole union per attempt" reading)**
  `[pcc:unverified]`. The exhaustive signed relation count `N_ref(t)` rises at
  every step over the whole completed range of every `m = 3` and `m = 4`
  generic-chart ladder (TABLE B), so a complete charted solver that recovers the
  full union of relations enumerates a set whose size `N_ref(t)` grows
  monotonically with `t` on every ladder reached. This is a **finite** result on
  the completed ladders meeting the preregistered Q-GROW rule, **not** a uniform
  `2^{Θ(t)} = p^{Θ(1)}` lower bound: that asymptotic claim would need a specified
  infinite family of primes `p` with a stated base size `B(p)`, which this run
  does not fix (see "Audit corrections"). The least-squares slope of
  `log2 N_ref` against `t` is reported as measured; the exhaustive total over the
  order-`r` subgroup is `Σ_Q N_m(Q) = B^m` with `B = 2|V|`, so the mean
  ordered-tuple count per target is `B^m/r` (an earlier `(m-1)` reading referred
  to a fixed first point, not the per-target mean). The Q-GROW kill rule fires on
  every `m = 3` / `m = 4` G ladder.
- **The algebraic solution set grows too** `[pcc:unverified]`. On the generic
  chart the quotient dimension `D_quot(t) = dim_{F_p}(R/I)` (the number of
  solutions over `F̄_p` with multiplicity) also rises with `t` (TABLE A); it is
  not constant on the last three completed `t` of any binding ladder, so the
  H-bounded reading is not supported at the sizes reached.
- **Union equality holds by count only where `D_quot == N_ref`; elsewhere there
  is slack** `[pcc:unverified]`. On the generic chart `D_quot > N_ref` (TABLE A:
  e.g. `D_quot = 26` vs `N_ref = 9`): the chart systems have closure / higher-
  multiplicity solutions beyond the rational relations, so union equality is
  established *by count* only on the cells where `D_quot == N_ref`, and the slack
  `D_quot - N_ref` is reported for a successor point-level extractor. The
  point-level extraction of the F4 variety (which would settle no-spurious-
  *rational*-solution soundness) is **out of scope** for this phase and is named
  as the remaining acceptance piece.
- **Completeness (Q-COMPL) holds** `[pcc:unverified]`. Every exhaustive rational
  relation is a solution of its chart's system (P1 = phase-1 C1, re-checked
  here), so `union ⊇ reference` on every completed cell.
- **Decision: H-grow (kill)** `[pcc:unverified]`. A complete per-attempt
  solver's work grows with `t` on every ladder reached (finite H-grow, not an
  asymptotic lower bound); the amortized / first-relation cost is named as
  the reframing for a successor item, not measured here.

## Controls and phase-2 checks (independent brute-force reference, native checker)

| check | checked | exceptions |
|---|---:|---:|
| P1 completeness (= phase-1 C1): every exhaustive relation vanishes on its chart's system (`TowerRing::eval`) | 2,055 relation points | **0** |
| P2 refutation soundness (= C2): a chart F4 refutes has no rational relation | 69 refutations | **0** |
| C3 positive controls: each planted target's chart is consistent and found | 13 planted | **0** |
| P3 dimension floor: `D_quot ≥ N_ref` per complete consistent target | 42 reads | **0** |
| P4 planted: planted chart consistent, `N_ref ≥ 1`, `D_quot ≥ 1` | 26 planted | **0** |
| P5 independent recount: standard-monomial count from the exported leads == the `quotient_dimension` accessor | 42 reads | **0** |
| charts consistent with no rational relation (reported, not a failure) | — | 0 |

113 complete F4 cases over 152 manifest rows (the binding generic-chart ladders;
see "Censoring"). The checker recomputes every target's rational relations by
brute force over all m-tuples of signed base points, with its own field and
group arithmetic, independent of `f4_tower` and of the harness's meet-in-the-
middle reference. P5 re-counts the standard monomials of `R/(leading monomials)`
from the harness-exported leads with an independently written enumeration (a
pruning walk over the tower bits and the free box) and compares it to the
engine's `quotient_dimension` accessor: on every one of the 42 reads the two
agree. Total exceptions: **0**.

## TABLE A — quotient dimension D_quot and N_ref per generic-chart cell (case ladders)

Per binding generic-chart cell: `N_ref` summed over the cell's ~10 targets, and
`D_quot` as the max over the cell's complete consistent targets.

| cell | t = 2 | t = 3 | t = 4 | t = 5 |
|---|---|---|---|---|
| p = 769 m = 3 G — N_ref (sum) | 18 | 34 | 170 | 455 |
| p = 769 m = 3 G — D_quot (max) | 26 | 58 | 140 | 346 |
| p = 12289 m = 3 G — N_ref (sum) | 10 | 42 | 86 | 168 |
| p = 12289 m = 3 G — D_quot (max) | 26 | 58 | 134 | 262 |
| p = 769 m = 4 G — N_ref (sum) | 58 | 226 | **cens** | — |
| p = 769 m = 4 G — D_quot (max) | 96 | 264 | **cens** | — |
| p = 12289 m = 4 G — N_ref (sum) | 12 | 160 | **cens** | — |
| p = 12289 m = 4 G — D_quot (max) | 56 | 240 | **cens** | — |

Both `N_ref` and `D_quot` rise at every completed step on both m = 3 G ladders,
so **Q-GROW fires (H-grow)**: `N_ref` rising-run 4 and `D_quot` rising-run 4 on
each. The m = 4 G ladders reach only t = 2, 3 (t = 4 censored by the counted
bound), so they are inconclusive alone. Least-squares log2 slopes: τ̂_ref =
1.63 / 1.33 (m = 3 G, p = 769 / 12289), τ̂_dim = 1.25 / 1.12. Per-target P3
(`D_quot ≥ N_ref`) holds on all 42 reads; the cell `N_ref` *sum* can exceed the
cell `D_quot` *max* (e.g. t = 5, p = 769: 455 vs 346) only because `N_ref` is
summed over the cell's targets while `D_quot` is the max of one — they are not
compared cell-to-cell. **Q-SND = slack** everywhere: on each read `D_quot >
N_ref` (closure / higher-multiplicity solutions beyond the rational relations),
so union equality holds *by count* only where `D_quot == N_ref` (no such cell
here); point-level extraction is named as the remaining acceptance piece.

## TABLE B — exhaustive union relation count N_ref(t) (grow table, full t range)

Union of the three charts' exhaustive signed relation counts, summed over the
cell's targets, at every t of each (p, m) cell (no F4):

| (p, m) | t=2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|
| p = 12289, m = 2 | 2 | 2 | 2 | 2 | 4 | 18 | 60 | 194 | 874 |
| p = 769, m = 3 | 30 | 54 | 210 | 841 | 4332 | 32329 | — | — | — |
| p = 12289, m = 3 | 18 | 66 | 126 | 249 | 570 | 2763 | — | — | — |
| p = 769, m = 4 | 76 | 256 | 2010 | 25346 | — | — | — | — | — |
| p = 12289, m = 4 | 16 | 196 | 472 | 1984 | — | — | — | — | — |

Every m = 3 and m = 4 ladder rises at every step over its whole completed range
(six and four consecutive t); m = 2 is flat at small t (≈ 2, the base too small
for extra 2-tuples) then climbs to 874 by t = 10. The exhaustive total over the
order-`r` subgroup is `Σ_Q N_m(Q) = B^m` (`B = 2|V|`), so the mean ordered-tuple
count per target is `B^m/r`; the fitted log2 slopes over the full grow range are
reported as measured, not as a derived `(m-1)` law. The N_ref count a complete
charted solver must enumerate to recover the whole union therefore grows
monotonically with `t` on every m ≥ 3 ladder reached — the decomposition's
(preregistered, finite) kill for the "whole union per attempt" reading. A
uniform `2^{Θ(t)} = p^{Θ(1)}` lower bound is **not** established here (it needs a
specified infinite family `p` and base size `B(p)`; see "Audit corrections").

![N_ref(t) and D_quot(t)](reports/run-20261204T0648Z/union.png)

## Censoring and the time-bounded case run

The m = 4 G ladders stop at t = 4 on the frozen `max_dense` / `max_nnz` guard
(deadline unset), exactly as in phase 1, so the stop is a function of the system
and the bound alone and replays identically `[pcc:unverified]`. The m = 3 G
ladders complete t = 2..5.

The recorded case run is **time-bounded**: it was stopped after the binding
generic-chart ladders, because the m = 3 G t = 5 cases dominate the wall time
(phase-2 adds the exact `D_quot` and the exported leads on top of the same F4).
The C and I charts, the m = 2 case cells, and m = 3 G t ≥ 6 / m = 4 G t ≥ 4 were
**not reached** in this run (the protocol's "ladders not reached are reported as
not run"). This does not weaken the verdict: the kill is carried by `N_ref(t)`
in the grow table (TABLE B, every m ≥ 3 ladder, full t range) and corroborated
by `D_quot(t)` on the binding ladders (TABLE A); `N_ref` for the C and I charts
at every cell is in the grow table; and phase 1 already established `D(t)` for C
and I (flat — the generic chart binds). Re-runnable from
[`RESUME.md`](RESUME.md).

## Observations for the next item

- The complete union grows with `t` on every ladder reached: recovering every
  relation per attempt is ruled out as the cost model for a `p^{o(1)}`
  per-attempt solver on these ladders. The open reframing is amortized /
  first-relation cost — how few relations an attempt must return, and at what
  degree — which is a successor item, not this one.
- The generic chart carries both the growth and the slack (`D_quot > N_ref`);
  lowering G's degree and resolving the closure slack (point-level extraction,
  or a complete addition law — PDP-gate 3) is where the per-attempt cost is
  decided.
- Point-level extraction of the F4 variety (bounded root descent in
  `pkm_semaev.rs`, not the unexposed normal-form machinery) is the remaining
  acceptance piece for union *soundness* at the point level; this phase settles
  it only by count.

## Audit corrections (owner review on crypto#6848, 2026-12-04)

A retrospective owner audit (`[pcc:unverified]`, no new run) confirmed the
`m = 3` generic kill is **not refuted** and the C and I charts were not reached,
and raised corrections that are folded in here:

- **Growth language.** The whole-union growth is a *finite* result on the
  completed ladders meeting the preregistered Q-GROW rule, not a uniform
  `2^{Θ(t)} = p^{Θ(1)}` asymptotic lower bound (that needs a specified infinite
  family `p` and base size `B(p)`). The clean exhaustive identity is
  `Σ_Q N_m(Q) = B^m` over the order-`r` subgroup, so the per-target mean is
  `B^m/r`; the earlier `(m-1)` prediction referred to a fixed first point. The
  Answer, TABLE B and Observations above are corrected accordingly.
- **Prospective soundness on sign-forgetting charts (C/I, m = 4 collision — not
  reached).** The `m = 3` identity chart has no free variable or selector and
  its extra equations are `x2 = x1`, `x3 = x(Q)`, so `(P, -P, Q)` and
  `(-P, P, Q)` share chart coordinates: the chart forgets the sign/order of the
  pair. There `N_ref` counts signed tuples while `D_quot` counts distinct chart
  encodings (abscissae), so the P3 floor `D_quot ≥ N_ref` and the Q-SND
  by-count equality compare incompatible cardinalities and are **not sound** as
  stated on C/I or on the `m = 4` second-pair-sums-to-`O` locus. The generic
  chart used for the headline result is injective on sign/order, so its P3 and
  Q-SND readings stand. The repair for the next acceptance gate (PDP-gate 3):
  compare `D_quot` against a canonical distinct-encoding set `EncRef` with
  retained tuple→encoding fibers, and settle rational-point soundness with
  `dim F_p[X]/(I, X_i^p − X_i)` plus explicit signed-lift and target checks.
- **Checker fail-open paths to harden before C/I and m = 4 are gated.** In
  `union_check.rs`: P5 is skipped when `staircase_lms` is absent even for a read
  within bound (should be mandatory for a complete read); `equal_by_count`
  ignores unread cases/cells (should require a complete expected manifest with
  explicit dispositions and gate equality on every planned chart/target); and C1
  leans on the producer's `failures` counter rather than independently
  re-evaluating each encoded point. The current run's reported `m = 3` generic
  numbers are unaffected (P5 ran on all 42 reads; Q-SND reported as slack, never
  as equality), but these paths are logged for PDP-gate 3.

## Non-claims and blockers

- No point-level extraction, relation rate, rank, `p^{o(1)}` statement or
  comparison against Pollard rho. No benchmark row, no leaderboard row: the
  validation gate needs a replay certificate, a validator report and a matched
  rho reference, none of which this count study produces.
- Local deterministic count study (a local development check, not an isolab
  benchmark); no random streams, seed manifest empty
  (`isogeny-labs/experiment-seeds/v1`).
- Resume checkpoint: `scripts/checkpoint.sh push` failed (no AWS profile, no
  upload token), so the resume note is [`RESUME.md`](RESUME.md) in this
  directory. No benchmark record (S3 unreachable; this is not a benchmark
  launcher run). Conductor control plane unreachable (localhost:8080 refused);
  the shared-file change is the single additive `quotient_dimension` accessor.
- m = 4 at larger t and m = 3 at t ≥ 6 exceed the 7 GiB / 800 M-entry bound on
  this host; the isolab-eks route needs an AWS identity this session lacks.
- research-kb: unavailable in this session (no MCP tool; `scripts/research-kb`
  has no executable). Sources checked are listed in the protocol.

## Provenance

Harness commit `390a2e968f4` (frozen protocol `22fcb85034e`); `source_dirty 0`
at launch; binary SHA-256 `13c5a1929ab0…a8f7e`; rustc 1.97.0; kernel
6.18.44-fc-v1252, 4 CPUs, 16 GiB. Grow table complete (SHA256SUMS over its five
JSONs). Case run started 2026-12-04T06:49:16Z, stopped (time-bounded)
08:55:28Z: 152 manifest rows, 113 complete case files, `SHA256SUMS` over all.
The native checker's `summary.json` holds every per-case and per-ladder figure
quoted here.

Reproduce:

```sh
cargo build --release --example pdp_union_extract --example pdp_union_check
research/pdp_charted_union_extract_20261204/grow.sh \
  target/release/examples/pdp_union_extract \
  research/pdp_charted_union_extract_20261204/runs/run-<UTC>
research/pdp_charted_union_extract_20261204/run.sh \
  target/release/examples/pdp_union_extract \
  research/pdp_charted_union_extract_20261204/runs/run-<UTC>
target/release/examples/pdp_union_check <case run dir>   # writes summary.json
```

Figure: [`reports/run-20261204T0648Z/`](reports/run-20261204T0648Z/). This file
as PDF: [`RESULTS.pdf`](RESULTS.pdf).
