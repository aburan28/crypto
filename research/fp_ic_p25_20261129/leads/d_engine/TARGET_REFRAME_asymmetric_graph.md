# d_engine target, reframed: a quantified `θ < 1/4` four-point oracle milestone

- **Date:** 2026-12-04 · **Session:** `session_01TCbLH8cYa9pzngoCPam4bd`
- **Lane:** `research/fp_ic_p25_20261129/leads/d_engine/` (the four-point
  decomposition-oracle search; see `RESULTS.md`).
- **Inputs:** the audited SqDH note (audit PR **#6776**,
  `research/sqdh_asymmetric_fb_audit_20261204/REVIEW.md`) and the salvage
  integration crate (PR **#6785**, `research/asym_graph_ic_20261204/`:
  `LEAD.md`, the Rust short-cycle lemma, the secp256k1 ledger).
- **Standing:** analysis only. **No oracle is supplied, no ECDLP result, no
  speedup, no matched-rho comparison, no leaderboard / `benchmarks/` row, no
  validation-gate claim.** This note only *restates the search target* more
  precisely. Every statement `[pcc:unverified]`.

---

## 1. Why reframe the target at all

`RESULTS.md` currently states the d_engine target as:

> a sublinear, **non-generic** decision for membership `y ∈ V + V + V + V`
> over a factor base `V` of size `B = r^{1/5}`, answered in polylog
> (`r^{o(1)}`) time per residual, misses charged.

Proposals P1 (structured base), P2 (amortized precomputation / approximate
homomorphism test), P3 (coordinate algebra) are all **refuted** there, and the
yield-invariance finding (`KN-FIND-007`) pins the number of attempts at
`~r^{2/5}`, so each attempt's per-query budget is what matters.

The salvaged SqDH analysis changes **what per-query budget we must hit, and on
what base**. It does not solve the search; it makes the finish line explicit
and strictly easier, which is worth recording before the next round. `[pcc:unverified]`

## 2. The asymmetric split and the dense regime (from #6785)

Instead of a single symmetric base of size `B = q^{1/(m+1)}`, the SqDH
construction uses, for `m = 4`:

- **two large slots** of mean size `B`, and
- **two small slots** of mean size `L`, with `B = L²`.

Collect `N = Θ(B)` candidate relations; the two large-slot points are the two
endpoints of each edge of a bipartite graph on `≤ 4B` large-prime vertices.
Then `E = N` on `V ≤ 4B`, and with `N = 16B` this is `E ≥ 4V` — the **dense
regime** of the deterministic short-cycle lemma. `[pcc:unverified]`

In that regime the lemma (implemented and checked in `#6785`,
`research/asym_graph_ic_20261204/src/graph.rs`, 11 tests + a 64-seed dense
battery) returns, in the worst case, **`≥ E/2` short fundamental cycles** of
length `O(log E)`. Those cycles cancel the two large columns deterministically,
leaving a sparse residual system on only the two small slots. This replaces the
*probabilistic* cycle yield that is the documented bottleneck of the existing
graph-IC line (`research/extension_ic_graph_20261115/`). `[pcc:unverified]`

**Important caveat already recorded in `#6785`:** the lemma delivers only in the
dense regime `E ≥ 4V`; the asymmetric `B = L²` split is precisely what
manufactures that regime, and it is admissible only while the oracle stays
cheap (next section). The lemma is not a free rescue. `[pcc:unverified]`

## 3. The milestone as one number: `θ < 1/4`

Let the per-query decomposition-oracle cost be `T = q^{θ + o(1)}` (misses
charged). Working the SqDH θ-generalization through the `m = 4` balance:

```
  admissibility (μ bounded, singleton bound alive):   θ < 1/m          = 1/4
  asymmetric total cost exponent:                     2(1 + 2θ)/(m+2)  = (1+2θ)/3
  beats matched rho (exponent 1/2) iff:               θ < (m−2)/8      = 1/4
```

Two consequences, both checked by hand against the balance arithmetic and
consistent with the integration note `LEAD.md` (Idea 3): `[pcc:unverified]`

1. At `m = 4` the admissibility window and the beat-rho threshold **coincide**
   at `θ = 1/4`. So *any* admissible four-point oracle for this split already
   sits below the matched-rho exponent via the graph structure. `[pcc:unverified]`
2. At `θ = 0` the asymmetric total exponent is `(1+0)/3 = 1/3` — the cube root —
   versus the symmetric `2/(m+1) = 2/5`. This is the exact target of the
   pinned "graph index calculus to the cube-root algorithm" goal, now tied to a
   concrete oracle budget. `[pcc:unverified]`

**Reframed d_engine target.** The search no longer has to hit polylog
(`r^{o(1)}`) membership over `B = r^{1/5}`. It has to hit

> **per-query cost `< q^{1/4}` over the asymmetric 2-large(`B`) + 2-small(`L =
> B^{1/2}`) split, misses charged.**

This is strictly *more generous* than the old target: any sub-`q^{1/4}`
decision — not only a polylog one — suffices, and the small slots it decides
over are smaller than the symmetric `r^{1/5}` base. `[pcc:unverified]`

## 4. Honest limits — nothing new is closed

- The lab's **recorded** oracle costs are far above `q^{1/4}`: the tuned generic
  `2 + 3` five-sum table runs at `p^{5/9} ≈ p^{0.556}` and dense `Θ(B⁴)`
  materialization at `p^{4/5}` (`docs/ACTIVE.md`, `fp_ic_p25_20261129`). Since
  `0.556 ≫ 0.25`, and `θ = 0.556` is **not even admissible** for `m = 4`
  (admissibility needs `θ < 0.25`), the reframing closes no gap. It re-expresses
  the open gap as a single number: `θ: 0.556 → < 0.25`. `[pcc:unverified]`
- A generic meet-in-the-middle over the split bases still costs far more than
  `q^{1/4}`; the yield-invariance obstruction `KN-FIND-007` is untouched. The
  SqDH construction supplies **no** such oracle — the audit (#6776) found its
  five cited Lean files do not exist and its headline is conditional on an
  uncharged `q^{o(1)}` contractor. `[pcc:unverified]`
- The short-cycle lemma (Idea 1 of #6785) is the only unconditional artifact and
  it is a cycle-extraction *component property*, not a pipeline speedup; an
  in-situ A/B against the current extractor is a preregistered next step, not
  done here. `[pcc:unverified]`

## 5. What the next d_engine round should do with this

1. **Re-aim, do not re-solve.** Carry the `< q^{1/4}` per-query budget on the
   asymmetric split (not polylog over `r^{1/5}`) as the acceptance threshold for
   any new decomposition primitive. A primitive at any `θ < 1/4` is a result;
   one at `θ = 0` reaches the pinned cube-root goal. `[pcc:unverified]`
2. **Target the smaller object.** The decision now runs over the two small slots
   of mean `L = B^{1/2}`, so a candidate only needs to beat generic over `L`,
   not over the full `r^{1/5}` base — a lower bar to clear. `[pcc:unverified]`
3. **Pair with the deterministic extractor.** Any admissible oracle should be
   benchmarked together with the `#6785` short-cycle extractor in the dense
   regime, under the benchmark-record + validation-gate rules, before any
   claim. `[pcc:unverified]`

## Sources checked

- `research/fp_ic_p25_20261129/leads/d_engine/RESULTS.md` (current target,
  P1–P3 refutations, `KN-FIND-007` yield invariance).
- `research/asym_graph_ic_20261204/LEAD.md`, `.../src/graph.rs`,
  `.../src/ledger.rs`, `.../LEAN_INSTANCE_GATE.md` (salvage integration, PR
  #6785).
- `research/sqdh_asymmetric_fb_audit_20261204/REVIEW.md` (audit, PR #6776).
- `docs/ACTIVE.md` (recorded `p^{5/9}`, `p^{4/5}` oracle costs; pinned
  cube-root and `r^{1/5}`-decomposition goals).
- `research-kb` / `ecdb` MCP: not queried this session (offline in the prior
  integration session; recorded there as a blocker). On-disk corroboration used
  instead, as above.
