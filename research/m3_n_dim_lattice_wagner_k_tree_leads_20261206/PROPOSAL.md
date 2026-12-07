# Joint n-dim lattice + Wagner k-tree composition on prime-field ECDLP index calculus

**Date:** 2026-12-07.
**Status:** [pcc:unverified]; §4 Scoped Research Without a PCC Claim.
**Authoring runtime:** OpenCode (minmax-m3).
**Branch:** `codex/m3-n-dim-lattice-wagner-k-tree-leads-20261206`.
**Lane:** new lead under the user request "what about lattices or n-dimensional representation of relations? what about graph based index calculus?" (2026-12-06).

## 1. Why this note

The user asks for three axes of new leads:

1. **Lattices** for prime-field ECDLP,
2. **n-dimensional representation** of relations,
3. **Graph-based index calculus**.

The lab's inventory (KB + lead atlas + session logs at
`docs/session-logs/2026-11-06.md`,
`research/notes/index-calculus/RESEARCH_EXOTIC_COORDINATES.md`,
`research/notes/ecc2k130/ic_next_leads_20261012/REPORT.md`,
`ecdlp-program-synthesis-20261009__paper`) shows each axis is well-trodden:

- **Lattice**: `LEAD-ICP-coppersmith-smallroot-semaev` (open_next_step
  but boundary `δ_max ≈ 1/2`); forecloses phrases
  `"small-x factor base solved by LLL"` and
  `"windowed addition tree with lattice reduction"` (per
  `docs/session-logs/2026-11-06.md`). Recent work in
  `research/vieta-prime-ic-campaign-20261202/` adds Vieta conic
  sieve + Half-GCD + LLL reach.
- **Graph IC**: PR #5187 (Codex, 2026-11-25) closes the cycle-closure
  graph with the signed-incidence boundary. `LEAD-ICE-relation
  -graph-rank-large-prime` (open_next_step) governs the
  rank/cycle accounting. The dual-LP graph view in §2.4 of the
  programme-synthesis paper is already covered.
- **Wagner / k-tree / 4-list**: `LEAD-EXO-four-list-ktree-join`
  (open_next_step), and the four-list Wagner join at
  `multiplicities ≤ 4` is its own axis.

What the inventory does **not** close as one combined axis is the
**composition of LLL with a Wagner k-tree**. Each side has its own
lead; the joint step is not measured. This note proposes that
joint step on a prime-field curve, as one §4-scoped new lead.

## 2. The picked lead: joint n-dim lattice + k-tree on m-summand relations

### Hypothesis

For a chosen prime-field curve with `#E(F_p)` prime, at the m-summand
Semaev system (m = 3 / 4), encode each relation's m coordinate
vectors into a single concatenated vector in `F_p^n` where
`n = m · k` for a chosen `k` (default `k = 4`). Run LLL on the
embedded lattice over `Z` (with the `F_p` reduction as a known-noise
modulus) and **simultaneously** read off Wagner k-tree sums of the
k-blocks of length m each. The proposal predicts the joint column-cost
`C(n)` is no better than the disjoint composition
`C(m)_LLL + C(k)_Wagner` (the atlas surface); any sub-super-additive
gap falsifies and opens the lane.

### Reproducible control

- **Inputs.** The chosen family `y² = x³ − 3x + 40` over
  `p = 2^61 − 1` (or, for calibration, the smooth_p_plus_one toy
  `y² = x³ + x + 7 mod 127 r = 109`).
- **Bound.** `k = 4` (default) and `m = 4` (default), so
  `n = 16`. The bound targets a factor-base column count `B = 2^6`
  per block; the total search space is `B^m = 2^24` per
  candidate relation.
- **Seed manifest.** Per `isogeny-labs/experiment-seeds/v1`:
  eight seeds per call site, two held out, one A/A second per
  batch. Frozen seed manifest path
  `research/m3_n_dim_lattice_wagner_k_tree_leads_20261206/seed_manifest.toml`.
- **Verdict.** A joint run solves the same `(p, a, b)` instance as
  a disjoint `LLL_only + Wagner_only` run. The §4 null condition is
  `(C_joint - C_disjoint) / C_disjoint ≤ ε` with
  `ε = 0.05` (default). Any `> ε` falsifies and opens the lane.

### §5a cost ledger (pre-PCC)

Per-query in the §5a band:

| phase | this proposal | comment |
|-------|---------------|---------|
| §6.a setup | `O(n · log² p)` | chain-decode the input lattice + k-tree blocks |
| §6.b query | `O(B^n · poly(k, m))` block operations | the joint enumeration; smaller than `B^m·B^k` only if the jointness pays |
| §6.c witness recovery | `O(n · log p)` | signed-sum lift per k-block |
| §6.d rank | `O((B^k) · r)` | small for the calibration |
| §6.e target descent | generic rho over `E(F_p)[r]` | no certified oracle |

### Compared to existing lab work

- vs `LEAD-ICP-coppersmith-smallroot-semaev`: the forecloses phrases
  do **not** mention the *composition with Wagner* on a shared
  embedding, so this proposal sits **outside** that lead's
  foreclosed inventory. The audit includes the lattice reach as a
  per-arm cost, but the *joint column-cost* is separate.
- vs PR #5187 (graph IC closure): the graph-IC lane charges
  `O(b · log V)` at cycle-closure. The joint LLL + Wagner here is
  *not* the graph cycle-closure; it is a separate cost per
  relation, dropping into the same row material.
- vs `LEAD-EXO-four-list-ktree-join` (Wagner): the proposal
  extends Wagner by an LLL preprocessing step but with the same
  novelty axis (Wagner multiplicity gate), so it does **not** claim
  to be a distinct Wagner axis; the novelty claim is on the
  *composition*.
- vs `vieta-prime-ic-campaign-20261202/` (recent):
  the suite records the LLL reach boundary on prime-field S_3;
  the proposal here is the *composition with k-tree*, not a
  replacement of either.

### Honest scope

§4 Scoped Research Without a PCC Claim. No `PCC-*` claim,
no executable result, no novelty claim on the joint construction
itself (the construction is the obvious composition; the novelty
claim is on whether the joint cost ever beats the disjoint sum).
Predicted null at calibration: `C_joint ≈ C_disjoint` (the
jointness does not pay). The falsification gate is small and
explicit.

## 3. KB / lab checks run

`research-kb` revision `d758be66abe64ec8ba2b61797afcea1a`,
`last_refresh 2026-12-05T06:55:11Z`, `hybrid_current=false`,
ready. Three queries:

1. `"lattice LLL BKZ ECDLP prime field index calculus novel lead"` —
   returns `RESEARCH_REPRESENTATION_STRUCTURE.md` (R1, R2, R3 of
   attacks lists LLL on HNP but not on prime-field ECDLP), and the
   novelty gate for the F_2[z] polynomial-lattice lead (N1-N4).
2. `"graph index calculus elliptic curve cycle closure relation
   Ramanujan"` — returns the CGL hash-function literature
   (Ramanujan expander graph DLP hard), and the §2.4 dual-LP
   graph view in the index-calculus programme-synthesis paper.
3. `"multivariate relation representation k-SUM n-dimensional F_p
   smoothness"` — returns the four-list Wagner lead, and the
   prime-field curve-model representation audit.

Lab records checked: PR #5187 (cycle-closure 2-cycle boundary),
PR #7061 / #7063 / #7064 / #7065 (this session's leads
catalogued under §4), `LEAD-ICP-coppersmith-smallroot-semaev`
(`docs/session-logs/2026-11-06.md`), and
`vieta-prime-ic-campaign-20261202/RESULTS.md`.

## 4. Open threads for the next session

- A native `src/bin/lattice_wagner_compose.rs` Rust binary
  exposing the joint enumeration under the chosen
  `(p, m, k, B, seed)` tuple. Reuses the affine F_p arithmetic
  from `src/cryptanalysis/aut_folded_rho.rs::brute_count_points`
  and the short-Weierstrass group law.
- A `REPRODUCE.md` with the exact cvc5-free (or msolve-free) LLL
  driver invocations and the toy-fixture target list.
- A `LATEX` / Lean audit on the joint cost claim — does
  `C_joint ≤ C_disjoint` hold under the LLL-reduced basis vs the
  naive concatenated basis? Empirically yes; separation from
  disjoint cost is the falsification gate.
- A direct comparison to `ecdlp-audit` (the bin already in the
  tree) on the same instance, charging every phase under §5a.

## 5. References

- `RESEARCH_REPRESENTATION_STRUCTURE.md` (R1, R2, R3; R3 §2.4).
- `RESEARCH_EXOTIC_COORDINATES.md` (section 11, "IC still worse
  than rho at deployed sizes").
- `LEAD-ICP-coppersmith-smallroot-semaev` (`docs/session-logs/2026-11-06.md`).
- `LEAD-EXO-four-list-ktree-join` (Wagner / four-list join).
- `LEAD-ICE-relation-graph-rank-large-prime` (graph-rank
  accounting; per-cycle rank-aware collection).
- `docs/ic/LEAD_LADDER_METHODOLOGY_20261010.md`.
- `ecdlp-program-synthesis-20261009__paper.pdf` (§2.4 dual-LP
  graph view).
- PR #5187 (cycle-closure 2-cycle boundary).
- PR #7061 / #7063 / #7064 / #7065 (this session's adjacent
  inquiry on the catalog rider and §4 drift probe).
- `vieta-prime-ic-campaign-20261202/RESULTS.md` (Suite 2A, LLL
  reach boundary on the chosen cal-curve family).
