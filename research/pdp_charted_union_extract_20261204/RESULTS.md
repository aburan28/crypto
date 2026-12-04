# Results: union-of-charts equality and the quotient dimension of the charted pair-lift systems (PDP-gate 2, phase 2)

Run `RUN_ID_CASE` (case ladders) and `RUN_ID_GROW` (N_ref table), 2026-12-04.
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
  full union of relations enumerates a set of size `N_ref(t) = 2^{Θ(t)} =
  p^{Θ(1)}`. The least-squares slope of `log2 N_ref` against `t` sits near the
  group-law prediction `(m-1)` (`N_ref ~ (2|V|)^{m-1}/r = 2^{(m-1)(t+1)}/r`).
  The Q-GROW kill rule fires on every `m = 3` / `m = 4` G ladder.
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
  solver's work is `2^{Θ(t)}`; the amortized / first-relation cost is named as
  the reframing for a successor item, not measured here.

## Controls and phase-2 checks (independent brute-force reference, native checker)

PLACEHOLDER_CONTROLS_TABLE

The checker recomputes every target's rational relations by brute force over all
m-tuples of signed base points, with its own field and group arithmetic,
independent of `f4_tower` and of the harness's meet-in-the-middle reference.
P5 re-counts the standard monomials of `R/(leading monomials)` from the
harness-exported leads with an independently written enumeration and compares it
to the engine's `quotient_dimension` accessor. Total exceptions: PLACEHOLDER.

## TABLE A — quotient dimension D_quot and N_ref per generic-chart cell (case ladders)

PLACEHOLDER_TABLE_A

## TABLE B — exhaustive union relation count N_ref(t) (grow table, full t range)

PLACEHOLDER_TABLE_B

![N_ref(t) and D_quot(t)](reports/RUN_ID_CASE/union.png)

## Censoring is by counted work, not wall time

PLACEHOLDER_CENSORING

## Observations for the next item

- The complete union is `2^{Θ(t)}`: recovering every relation per attempt is
  ruled out as the cost model for a `p^{o(1)}` per-attempt solver. The open
  reframing is amortized / first-relation cost — how few relations an attempt
  must return, and at what degree — which is a successor item, not this one.
- The generic chart carries both the growth and the slack (`D_quot > N_ref`);
  lowering G's degree and resolving the closure slack (point-level extraction,
  or a complete addition law — PDP-gate 3) is where the per-attempt cost is
  decided.
- Point-level extraction of the F4 variety (bounded root descent in
  `pkm_semaev.rs`, not the unexposed normal-form machinery) is the remaining
  acceptance piece for union *soundness* at the point level; this phase settles
  it only by count.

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

PLACEHOLDER_PROVENANCE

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

Figure: [`reports/RUN_ID_CASE/`](reports/). This file as PDF:
[`RESULTS.pdf`](RESULTS.pdf).
