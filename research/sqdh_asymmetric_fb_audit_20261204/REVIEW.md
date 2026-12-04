# Lean-obligation audit — "Asymmetric factor bases with graph elimination" (SqDH)

- **Date:** 2026-12-04
- **Reviewer:** Claude Code session `session_01TCbLH8cYa9pzngoCPam4bd`
- **Object:** the pasted note in [`note.md`](note.md) (preserved verbatim as
  untrusted data; carries no `[pcc:ID]`).
- **Task (owner-selected):** clone and check the five Lean files the note cites
  as verification artifacts; confirm whether they exist and what each certifies,
  **vs.** the uncharged `q^{o(1)}` weighted-contraction oracle on which the whole
  claim rests.
- **Standing:** review record only. **No** improvement claim, **no** leaderboard
  row, **no** validation-gate submission, **no** new Lean code. Everything below
  the top-line verdict is `[pcc:unverified]` with respect to the note's own
  assertions — this audit does not promote them; it classifies them.

---

## Verdict

**The five cited Lean files do not exist in any reachable repository, and even
if they did they could not discharge the load-bearing assumption.** The note's
headline — "improves the symmetric singleton exponent from 1/2 to 2/5" — is
entirely conditional on the weighted-contraction (point-decomposition) oracle
costing `T = q^{o(1)}`, which the note never establishes and twice disclaims
("no curve-size estimate for the contraction has been established"). That
assumption is precisely the open problem this repository's
`research/fp_ic_p25_20261129/` line has already recorded as unsolved. Under the
repository's success criterion ("every **verified, measured** improvement …
Relabelling and accounting changes are not improvements") this is **not** an
improvement over the index-calculus baseline.

The citations `SparseHashMoments.lean`, `SingletonReadout.lean`,
`SqDHCycleLabelTransfer.lean`, `SqDHSecp256k1Ledger.lean`,
`SqDHAsymmetricCost.lean` create the appearance of machine-checked verification
that **no artifact backs**. Per "Sabotage is assumed," they are an unverified
assertion dressed as verified.

---

## 1. Existence check (evidence: [`evidence/scan.md`](evidence/scan.md))

| Source searched | Result |
|---|---|
| On-disk `crypto` / `cryptanalysis` / `workspace` / `crypto-lean` (4480 `.lean` files) | **0** files named `SparseHashMoments`, `SingletonReadout`, `SqDHCycleLabelTransfer`, `SqDHSecp256k1Ledger`, `SqDHAsymmetricCost`; **0** `.lean` files containing the token `SqDH`. |
| `crypto-lean` **every** remote branch (51 branches), live tree scan via GitHub trees API | **0** files matching `sqdh` / `sparsehashmoments` / `singletonreadout`. |
| GitHub code search, `org:isogeny-labs` and `user:aburan28` (default branches) | **0** for each of the five identifiers. |

The branch-tree scan is live (not index-dependent), so it closes the
code-search indexing-lag gap for the shared Lean library. The conclusion is
robust: these files are not present anywhere this session can reach, on any
branch, nor referenced by any other Lean source.

## 2. What the lab *has* actually formalized nearby

The one genuinely adjacent artifact is
`crypto-lean:CryptoLean/Combinatorics/LargePrimeGraph.lean` (298 lines, no
`sorry`/`admit`). It formalizes the **generic linear algebra** of the
double-large-prime graph:

- `apply_eq_zero_of_singleton_column`, `vecMul_eq_zero_iff_peel` — singleton
  (degree-1) column peeling;
- `bridgeIncidence` / `bridge_dependency` / `bridge_essential`,
  `triangle_dependency_char_two` — signed incidence dependencies and the
  characteristic-two caveat;
- `edgeDiff` / `sumZero` / `span_edgeDiff_eq_sumZero` /
  `IsTree.linearIndependent_edgeDiff` — fundamental-cycle space and tree-edge
  independence.

These are exactly the generic graph/incidence facts the note's reduction would
*build on*. They are theorems about **ranks, determinants, and spans over a
field** — not about any curve-point decomposition, not SqDH-specific, and (the
point that matters) **not about the running time of any oracle.**

## 3. Per-file mapping: claimed obligation → reality → bearing on the cost claim

| Cited file | Note's stated obligation | Exists? | Nearest real artifact | Bears on `T=q^{o(1)}`? |
|---|---|---|---|---|
| `SparseHashMoments.lean` | `Var|F_i| ≤ L_i` and the slot-size means | **No** | — | No — supports the good-seed probability, not oracle cost |
| `SingletonReadout.lean` | count = 1 ⇒ unique curve-point tuple with slot memberships and sum | **No** | `LargePrimeGraph` singleton-column peel (generic, not a curve readout) | No — readout *correctness*, not its time |
| `SqDHCycleLabelTransfer.lean` | the shear bijection, exact fiber cardinality, residual system after large-block cancellation | **No** | `LargePrimeGraph` `edgeDiff`/`sumZero`/tree independence (generic cycle algebra) | No — success-probability/recovery correctness |
| `SqDHSecp256k1Ledger.lean` | the integer budget `32(B₀+1)²(L₀+1) ≤ q`, `N`, `n`, `μ_lo`, and the 2¹⁰⁴/2⁵¹/2¹¹³ table | **No** | — | No — only internal consistency of the budget; the note itself says the contraction is *not* costed |
| `SqDHAsymmetricCost.lean` | the `q^{2/(m+2)+o(1)}` accounting | **No** | — | This is the one that would matter — but it does not exist, **and** see §4 |

## 4. Even a complete, green Lean suite would not establish the improvement

Two independent reasons:

1. **Wrong object for this Lean library.** `T = q^{o(1)}` is an asymptotic
   running-time claim about an *unspecified* decomposition algorithm. Nothing in
   crypto-lean's style (exact `Matrix.rank`/`det`/`Submodule` facts, finite
   `decide`/`norm_num` inequalities) expresses, or could express, the asymptotic
   cost of an oracle. In this lab cost is charged **empirically** — benchmark
   records (`tools/benchrec.py`), replay certificates and the validation gate —
   never in Lean. So the five files, as described, verify the *combinatorics and
   the integer bookkeeping*; the speedup lives entirely in the one quantity none
   of them touch. Verifying the ledger ≠ verifying the speedup.

2. **The assumption is the repository's known-open problem.** The note's
   `m=3 → 2/5` is the m=4-balance / `p^{2/5}` point this repo has pursued and
   documented. `docs/ACTIVE.md` (prior pinned goals) and
   `research/fp_ic_p25_20261129/` record that O(p^{2/5}) "holds only with a
   four-point decomposition oracle costing `p^{o(1)}` per query," that rounds 1–2
   of the decomposition-engine search "found no mechanism," that dense Θ(B⁴)
   materialization costs `p^{4/5}` cold (PR #4924), and that the tuned generic
   2+3 five-sum table runs at `p^{5/9}` (2026-11-29). The note supplies **no new
   contractor** — it is a reduction that relocates the cost into the same oracle,
   plus double-large-prime graph dressing. On a prime field there is no known
   index-calculus method with such an oracle, and no known IC beating Pollard
   rho at all; Diem-style subexponential results need extension fields with
   growing degree.

## 5. Fairness to the note (what is actually sound)

The combinatorics and the cost **arithmetic** are internally consistent — this
is a competent conditional reduction, not sloppy. With `L ~ q^{1/(m+2)}`,
`B ~ L²`: `μ = B²L^{m-2}/q = q^0 = O(1)`; collection `qT/(BL^{m-2}) =
q^{2/(m+2)}·T`; graph `Õ(mB)` and sparse readout `Õ(m³L²)` both `q^{2/(m+2)}`.
Every stage lands on the same exponent, and the whole speedup collapses into the
single factor `T`. The problem is the condition on `T`, not the algebra. The
note is also honest about this ("The contractor's growth with m still governs
the growing-arity subexponential rate"; "A concrete curve-size comparison still
requires a justified finite-size contractor estimate").

The secp256k1 section is in-scope (public standard benchmark curve, theoretical
sampling budget; SEC 2 §2.4.1) — no authorized-target concern. Its 2¹⁰²·⁴ figure
is the *asymptotic* `q^{2/5}` and is conditional on the same unestablished
oracle; the note says so.

## 6. Recommendation

- Treat the note as a **lead-level reduction**, not a result. The only part that
  is testable here is the reduction's combinatorics (singleton fraction
  `≥ V₀/4`, `≥ N/2` non-tree kept edges, residual-system rank) — it cannot test
  the exponent, because no contractor is supplied and `lead-sweep` needs a
  concrete oracle to run.
- If anyone wants the claimed Lean obligations to mean anything, the honest,
  cheapest first step is `SqDHSecp256k1Ledger.lean`: pure integer inequalities
  that `decide`/`norm_num` can settle. Its absence — the most mechanically
  checkable of the five — is the most telling.
- Do not create any leaderboard or `benchmarks/README.md` row from this note;
  it would render "unvalidated (pre-gate)" and, more fundamentally, measures no
  improvement.

## 7. Blockers recorded

- **`research-kb` and `ecdb` MCP servers are offline this session**
  (`TUNNEL_DOMAIN` / `RESEARCH_KB_TOKEN` / `ECDB_TOKEN` unset → endpoints resolve
  to `tunnel.invalid`). The "Knowledge base first" rule could not be satisfied
  via the KB. In lieu, the negative/prior-art claims above are corroborated by
  **on-disk repository records** (the `fp_ic_p25_20261129` line, `docs/ACTIVE.md`
  prior goals) rather than KB `source_id`s.
- No experiment was run: no benchmark launcher, no run launcher, no randomized
  trial. Accordingly the resume-checkpoint, benchmark-record and
  experiment-seed launchers do not apply to this static audit; this is recorded
  here so the absence is not read as a skipped standing rule.

## Sources checked (on-disk, in lieu of KB)

- `research/fp_ic_p25_20261129/` — `report/REPORT.md`, `leads/d_engine/`,
  `goal_engine/` (the O(p^{2/5}) + missing-oracle record).
- `docs/ACTIVE.md` — prior pinned goals on p^{2/5} / decomposition oracle.
- `crypto-lean:CryptoLean/Combinatorics/LargePrimeGraph.lean` — the real
  double-large-prime graph linear algebra.
- Note's own citations: Gaudry–Thomé–Thériault–Diem; Diem (correct prior art for
  double-large-prime / summation-polynomial index calculus).
