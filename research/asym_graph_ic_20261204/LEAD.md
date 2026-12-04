# Salvaged from the SqDH note: deterministic short cycles + the asymmetric balance

- **Date:** 2026-12-04 · **Session:** `session_01TCbLH8cYa9pzngoCPam4bd`
- **Follows:** the SqDH Lean-obligation audit, PR **#6776** (merged) —
  `research/sqdh_asymmetric_fb_audit_20261204/REVIEW.md`. That audit found the
  five cited Lean files do not exist and the headline `1/2 → 2/5` is conditional
  on an **uncharged** `q^{o(1)}` weighted-contraction oracle.
- **Standing:** component + analysis only. **No speedup, no ECDLP, no
  leaderboard row, no validation-gate claim.** The oracle is still unsolved;
  nothing here charges it. All statements `[pcc:unverified]`.

This note extracts the parts of the note that are **correct and
oracle-independent**, verifies them, and folds them into the lab's graph-IC
line (`research/extension_ic_graph_20261115/`) and prime-field line
(`research/fp_ic_p25_20261129/`).

---

## Idea 1 — Deterministic short-cycle (low-diameter) partition lemma  *(the keeper)*

**Claim (oracle-free, now verified).** Let `G` be a multigraph with `E` edges on
`V` vertices. The sequential BFS-ball decomposition on the residual graph (grow a
ball until boundary `∂A ≤ vol(A)/8`, keep its BFS tree and internal edges,
discard its boundary, delete, repeat) produces:

- **cut (discarded) edges `≤ E/4`** — *always*, for any `G`;
- when **`V ≤ E/4`**: **`≥ E/2` kept non-tree edges**, each closing a
  fundamental cycle of length **`O(log E)`** (tree depth `≤ log_{9/8}(2E)`).

**Why it is true.** Each stopped ball has `∂A ≤ vol(A)/8`; residual volumes sum
to `≤ 2E` (internal edges count twice, cut edges once), so `Σ cut ≤ 2E/8 = E/4`.
Kept-non-tree `= E − cut − tree ≥ E − E/4 − V = 3E/4 − V ≥ E/2` iff `V ≤ E/4`.
Volume grows by `> 9/8` per failing BFS layer and is capped at `2E`, giving
`O(log E)` radius, hence `O(log E)` cycles.

**Verification (this crate, `src/graph.rs`; run `evidence/run.txt`).**
A Rust implementation + invariant checker, 11 unit tests, strict clippy clean:

| shape | regime | cut ≤ E/4 | cycles ≥ E/2 | radius |
|---|---|---|---|---|
| path / cycle / star (1000) | sparse | ✓ (≤ E/4) | n/a (no false promise) | ≤ 4 |
| random bipartite V=128,E=512 (64 seeds) | dense | worst cut 111 ≤ 128 | min cycles 289 ≥ 256 | ≤ 4 |
| V=256,E=2048 (64 seeds) | dense | worst 442 ≤ 512 | min 1384 ≥ 1024 | ≤ 4 |
| V=512,E=8192 (64 seeds) | dense | worst 809 ≤ 2048 | min 6900 ≥ 4096 | ≤ 3 |

**Why it matters to the existing line.** `research/extension_ic_graph_20261115`
gets cycles *probabilistically* and the yield is the documented bottleneck —
"Birthday collisions ... ≈ 0.007 per target", "< 0.1", "live components are
small trees", "the chance that two partials share one is negligible"
(`leads-20261118/scout-graph-ic/LEADS.md`). The lemma gives, **deterministically
and in the worst case, `≥ E/2` cycles that are also *short*** — short cycles are
exactly what makes the residual relation rows sparse (`O((m−2)·log E)` nonzeros),
which is what keeps the sparse linear-algebra stage cheap. This is a candidate
**drop-in cycle-extraction component** for the two-large-prime graph filter
(`jv_sieve::two_large_prime`, `ADAPTED_TWO_LARGE_PRIME_REVIEW.md`), replacing a
probabilistic/MST step with a deterministic low-diameter one.

**Honest limit.** The lemma delivers **only in the dense regime `E ≥ 4V`**. The
existing line runs *sparse* (few partials vs. `U ≈ 2.6e5` large-prime classes),
where it promises nothing — and the Rust battery confirms the sparse shapes
yield `0` cycles. So the lemma is not a free rescue; it is useful precisely when
the graph is made dense, which is Idea 2.

## Idea 2 — The asymmetric `B = L²` balance *manufactures* the dense regime

The note's genuinely new parameterization vs. the lab's symmetric factor base:
**two large slots of mean `B` + `(m−2)` small slots of mean `L`, with `B = L²`.**
Collect `N = 16B` relations; their first two (large-slot) points are the edge
endpoints of a bipartite graph on `≤ 4B` large-prime vertices. Then

> `E = N = 16B`  on  `V ≤ 4B`  ⇒  `E/V ≥ 4`  — the dense regime of Idea 1.

So the asymmetric balance is not cosmetic: it is **what puts the two-large-prime
graph into the exact regime where deterministic short cycles exist**, eliminating
the probabilistic yield problem. The large columns are then cancelled by the
`≥ N/2` short cycles, and the expensive recovery runs only on the `(m−2)` small
slots (`< n = 2(m−2)L` unknowns), giving the `Õ(m³L²)` sparse solve.

With `μ = B²L^{m−2}/q = O(1)` the per-stage exponents balance at `2/(m+2)` vs. the
symmetric `2/(m+1)` (at `m=3`: `2/5` vs `1/2`). **This is still conditional on the
oracle** — each of the `≈N` relations needs one weighted contraction, cost `T`.

## Idea 3 — A sharper, quantified oracle-cost target for `fp_ic_p25`

The biggest practical payoff. The note's θ-generalization, worked through, turns
the vague "need a `q^{o(1)}` oracle" into a **precise milestone**. Let the oracle
cost `T = q^{θ+o(1)}`. The asymmetric balance is admissible (keeps `μ` bounded,
the singleton bound alive) only for `0 ≤ θ < 1/m`, and then total cost exponent is

```
  asymmetric:  2(1+2θ)/(m+2)        symmetric:  2(1+θ)/(m+1)        rho: 1/2
```

Two clean, checked consequences:

1. **Asymmetric < symmetric for every admissible θ.**
   `2(1+2θ)/(m+2) < 2(1+θ)/(m+1) ⇔ θ·m < 1 ⇔ θ < 1/m`.
   So throughout its admissibility range the asymmetric structure strictly beats
   the symmetric balance — the graph elimination is never a loss there.

2. **Beats rho iff `m > 2 + 8θ`, i.e. `θ < (m−2)/8`.**
   `2(1+2θ)/(m+2) < 1/2 ⇔ 4(1+2θ) < m+2 ⇔ θ < (m−2)/8`.

**What this tells the `fp_ic_p25` oracle search.** For the four-point case `m=4`
(the lab's `p^{2/5}` target line): admissibility `θ < 1/4` and the beat-rho
threshold `(m−2)/8 = 1/4` **coincide** — so *any* admissible four-point oracle
already beats rho. The milestone is therefore crisp and quantified:

> get the four-point decomposition oracle below **`q^{1/4}` per query**
> (failed queries charged) — not merely "fast" or "`q^{o(1)}`".

The lab's recorded best is far above this (`p^{5/9} ≈ p^{0.556}` tuned five-sum,
`p^{4/5}` dense materialization — `docs/ACTIVE.md`, `fp_ic_p25_20261129`). So **no
improvement follows**: `0.556 ≫ 0.25`, and `θ = 0.556` is not even admissible for
`m=4` (the asymmetric balance requires `θ < 0.25`). The integration does not close
the gap — it **re-expresses the gap as a single number** (`θ: 0.556 → < 0.25`)
and explains why the graph structure is the right lever once the oracle is there.

## Idea 4 — Exact secp256k1 sampling ledger

The [upstream Lean ledger](../sqdh_asymmetric_fb_audit_20261204/REVIEW.md#scope-of-the-upstream-lean-sources)
records these sampling bounds. The lab implementation in `src/ledger.rs`
recomputes them with exact integers. The recorded test run is in
[`evidence/run.txt`](evidence/run.txt).

```
L0 = floor((q/64)^{1/5})          50 bits   (~2^50)
B0 = L0^2                        100 bits
N  = 16·B0  (accepted rows)      104 bits   (note ~2^104)   [exact]
n  = 2·L0+1 (cycle rows)          51 bits   (note ~2^51)    [exact]
attempts = ceil(8N/μ_lo)         114 bits   (note ~2^113)   [value in [2^113,2^114))
1/μ_lo = floor(q/((B0-1)^2(L0-1)))  = 64    (note ~64)      [exact]
collision: 32(B0+1)^2(L0+1) ≤ q   : true                    [exact]
```

This is a genuine re-derivable certificate of the sampling budget's internal
consistency. It is **not** a cost or security statement about secp256k1: every
one of the `≈2^113` target attempts still charges one uncharged contraction.

## What is NOT claimed

- No speedup, no ECDLP result, no matched-rho comparison, no leaderboard /
  `benchmarks/` row. The validation gate does not apply because there is no
  measured ECDLP improvement to gate.
- The weighted-contraction oracle remains unsolved; Ideas 2–4 are conditional on
  it and are recorded as analysis, not results.
- The deterministic lemma (Idea 1) is the only unconditional artifact, and it is
  a *component property*, not a pipeline speedup — an in-situ measurement against
  the existing extraction step is a preregistered next step, not done here.

## How this feeds the program

1. **`fp_ic_p25` target, sharpened:** the four-point oracle milestone is now a
   number — `θ < 1/4` (per-query `< q^{1/4}`, misses included) — and meeting it
   beats rho via the asymmetric graph structure. Record alongside the existing
   `p^{2/5}` balance note.
2. **Graph-IC component candidate:** the deterministic short-cycle extractor
   (this crate) is a drop-in for the probabilistic/MST cycle step in
   `jv_sieve::two_large_prime`, *in the dense regime*. Preregister an A/B of
   cycle yield and residual-row sparsity against the current extractor before any
   claim.
3. **Lean:** Idea 1 is formalizable as an extension of the real
   `crypto-lean:CryptoLean/Combinatorics/LargePrimeGraph.lean` (cycle space,
   tree-edge independence already there). See `LEAN_INSTANCE_GATE.md`.

## Verification / next steps

- [ ] Formalize the short-cycle lemma in `crypto-lean` via the instance gate
  (`LEAN_INSTANCE_GATE.md`) — the cut `≤ E/4` and `≥ E/2` counting on top of the
  existing incidence/cycle-space lemmas.
- [ ] Preregistered in-situ A/B: deterministic extractor vs. current extractor on
  the `p1009`/`p1511` graph fixtures — cycle yield, residual-row nnz, wall — under
  the benchmark-record + validation-gate rules. (Not a solve; a component.)
- [ ] Hand the quantified `θ < 1/4` milestone to the `fp_ic_p25` d_engine search.

## Sources checked (KB offline — on-disk corroboration)

- `research-kb` / `ecdb` MCP **offline** this session (`TUNNEL_DOMAIN`/tokens
  unset); recorded as a blocker. Prior art corroborated on disk:
- `research/extension_ic_graph_20261115/`: `ADAPTED_TWO_LARGE_PRIME_REVIEW.md`
  (Joux–Vitse two-large-prime), `leads-20261118/scout-graph-ic/LEADS.md`
  (probabilistic cycle-yield bottleneck).
- `research/fp_ic_p25_20261129/` + `docs/ACTIVE.md`: the `p^{2/5}` balance and the
  recorded oracle costs (`p^{5/9}`, `p^{4/5}`).
- `crypto-lean:CryptoLean/Combinatorics/LargePrimeGraph.lean`: existing cycle-space
  / incidence linear algebra.
- Note's own citations: Gaudry–Thomé–Thériault–Diem; Diem (double-large-prime /
  summation-polynomial index calculus).
