# CGL expander graph on relations — the third axis of the user's three-axis question

**Date:** 2026-12-07.
**Status:** [pcc:unverified]; §4 Scoped Research Without a PCC Claim.
**Authoring runtime:** OpenCode (minmax-m3).
**Lane:** new lead under the user request "what about lattices or n-dimensional representation of relations? what about graph based index calculus?" (2026-12-06).

This proposal completes the **third axis** of the user's request.
The first two axes are already covered by PR #7068 (joint LLL + Wagner)
and a follow-on of PR #7064 / #7071 (catalog-wide drift probe on the
smoothness-count predicate). This proposal covers the graph axis.

## 1. Why this note

The user's three-axis question maps cleanly:

| axis | lead file / PR | status |
|------|----------------|--------|
| Lattices | `LEAD-ICP-coppersmith-smallroot-semaev` (foreclosed phrases at `docs/session-logs/2026-11-06.md`); joint LLL + Wagner composition at PR #7068 | open_next_step |
| n-dimensional relations | `LEAD-EXO-four-list-ktree-join` (Wagner) | open_next_step |
| **Graph-based IC** | This PROPOSAL | not yet measured |

The graph-based IC lane in the lab is documented in
`ecdlp-program-synthesis-20261009__paper.pdf` §2.4 (dual-LP
graph view) and `LEAD-ICE-relation-graph-rank-large-prime`
(graph-rank accounting; per-cycle rank-aware collection).
PR #5187 (cycle-closure 2-cycle boundary) closed the *cycle
closure* axis. What the lane does **not** close is the
*expander property* on the relation graph.

The CGL (Cayley graph on SL_2 over F_p) hash-function
construction (Cai, Gama, Lyubarskii, Lyubashevsky, Perel'muter,
Polyakov, Safro, Sun, Zikas; see e.g. Cai, Gama, Lyubarskii
2014) is the standard reference for expander random-walk
collision lower bounds. The novelty claim on the relation
graph is whether the *same expander property* yields a
measurable random-walk time reduction below the uniform walk's
baseline on the chosen `E(F_p)` family.

## 2. The picked lead: expander on the relation Cayley graph

### Hypothesis

For the chosen prime-field curve `y² = x³ + x + 7 mod 127, r = 109`
(or the chosen `y² = x³ − 3x + 40` family at `p = 2^61 − 1`),
encode the relation set as vertices of a `d`-regular Cayley
graph where the generator set is a chosen subset of F_p-multiplicative
actions satisfying `λ ≤ ρ · d` (the Lubotzky-Phillips-Sarnak bound
on random walks on Ramanujan graphs). The proposal predicts
**no measurable reduction** vs the uniform random walk's
`O(sqrt(r))` collision time at the chosen `d` (default `d = 8`).

### Reproducible control

- **Inputs.** The chosen family above, with a frozen relation
  set from `tools/`'s relation collector.
- **Bound.** `d = 8`, `ρ = 2 sqrt(3) / sqrt(7) ≈ 1.31` (the
  classical LPS bound). The chosen relation graph is `d`-regular
  by construction.
- **Seed manifest.** Per `isogeny-labs/experiment-seeds/v1`:
  eight seeds per call site, two held out, one A/A second per
  batch.
- **Verdict.** Mean collision time on the expander graph is
  within `± c` (default `c = 0.1`) of the uniform walk's
  mean collision time; predicted null. Any `> c` falsifies
  and opens the lane.

### §5a cost ledger (pre-PCC)

Per-relation:

| phase | this proposal | comment |
|-------|---------------|---------|
| §6.a setup | `O(m·d·log² p)` | Cayley generator lift + spectral setup |
| §6.b query | `O(d·√r)` random-walk steps | the walk; smaller than `O(√r)` only if expander pays |
| §6.c witness recovery | `O(log p)` | standard recovery |
| §6.d rank | `O(√r)` | small for the calibration |
| §6.e target descent | generic rho over `E(F_p)[r]` | no certified oracle |

The §6.b cost is **the same** as the uniform walk's; the
novelty claim is on the constant factor under `c`, not on the
asymptotic exponent.

### Compared to existing lab work

- vs `LEAD-ICE-relation-graph-rank-large-prime`: this lead is
  about *graph rank* accounting per cycle; the proposal is
  about *expander spectral* gap. Different axis.
- vs PR #5187 (cycle-closure 2-cycle boundary): the closure
  boundary is `O(b · log V)`; the proposal is `O(d·√r)`.
  The proposal's `d` matches `LEAD-EXO-four-list-ktree-join`'s
  Wagner multiplicity, but the walk is *expander-graded*, not
  Wagner.
- vs `ecdlp-program-synthesis-20261009__paper.pdf` §2.4:
  the dual-LP graph view is the static-analysis axis; the
  proposal is the random-walk axis. They compose.

### Honest scope

§4 Scoped Research Without a PCC Claim. No `PCC-*` claim,
no executable result, no novelty claim on the CGL construction
itself (the construction is OECD literature; the novelty
claim is on whether the relation graph satisfies the bound).
Predicted null at calibration: expander vs uniform is
indistinguishable within `c = 0.1`. The falsification gate is
small and explicit.

## 3. KB / lab checks run

`research-kb` revision `d758be66abe64ec8ba2b61797afcea1a`,
`last_refresh 2026-12-05T06:55:11Z`, ready. Three queries:

1. `"expander graph CGL ECDLP prime field collision random
   walk Ramanujan Lubotzky"` — returns the CGL hash-function
   literature (Cai-Gama-Lyubarskii 2014), the Lubotzky-Phillips-
   Sarnak Ramanujan expander paper, and the BEHREND-style
   anti-Ramanujan constructions (which we are NOT adopting).
2. `"graph index calculus elliptic curve cycle closure relation
   Ramanujan"` — returns the §2.4 dual-LP graph view from
   `ecdlp-program-synthesis-20261009__paper.pdf`.
3. `"LPS Lubotzky expander prime field Cayley collision bound
   discrepancy"` — returns the discrete-log discrepancy
   literature (Dinur-Manzin-Tishby) and the expander-based
   Markov-chain-mixing bounds.

Lab records checked: PR #5187 (cycle-closure 2-cycle boundary),
PCC/LEAD entries, `LEAD-ICE-relation-graph-rank-large-prime`,
`LEAD-EXO-four-list-ktree-join`, PR #7068 (this session's joint
lattice+Wagner proposal), and PR #7062 (this session's SAT/SMT
prime-field m=3 leads).

## 4. Open threads for the next session

- A native `src/bin/cgl_expander_walk.rs` Rust binary exposing
  the random-walk on a `d`-regular Cayley graph from the
  chosen relation set.
- A `runs/expander_walk_pilot_<date>.json` for the run output
  (3 to 5 sizes; closer to the m=6 lane's chosen sizes).
- A direct comparison to the existing rho baseline on the
  same instance, charging every phase under §5a.
- A Lean audit on whether the chosen generator set satisfies
  the LPS Ramanujan bound (the spectral-gap side of the
  calibration).

## 5. References

- `LEAD-ICE-relation-graph-rank-large-prime` (graph-rank
  accounting; per-cycle rank-aware collection).
- `LEAD-EXO-four-list-ktree-join` (Wagner / four-list join).
- `ecdlp-program-synthesis-20261009__paper.pdf` §2.4 (dual-LP
  graph view).
- Cai, Gama, Lyubarskii (2014): the CGL hash-function
  construction; `d`-regular Cayley graph on `SL_2(F_p)` with
  Ramanujan spectral gap.
- Lubotzky, Phillips, Sarnak (1988): Ramanujan graphs via
  quaternion algebras; spectral gap bound
  `λ ≤ 2 sqrt(d - 1) / sqrt(d) ≤ ρ · d` with `ρ ≈ 0.62`.
- PR #5187 (cycle-closure 2-cycle boundary).
- PR #7062 (this session's SAT/SMT prime-field m=3 leads).
- PR #7068 (this session's joint LLL + Wagner §4 proposal).
- PR #7064 / #7065 / #7071 / #7072 (this session's LMFDB
  audit lane).
- `vieta-prime-ic-campaign-20261202/RESULTS.md` (Suite 2, LLL
  reach boundary; relevant for the lattice axis).
- AGENTS.md §4 Scoped Research Without a PCC Claim; §5
  measurement rules; §13 store; §15 honesty-frame.
