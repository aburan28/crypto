# Lean-obligation audit — "Asymmetric factor bases with graph elimination" (SqDH)

- **Date:** 2026-12-04
- **Original reviewer:** Claude Code session `session_01TCbLH8cYa9pzngoCPam4bd`
- **Source and cost-accounting follow-up:** Codex, PR #6803.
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

All five cited Lean files are present in the public upstream repository at
commit `4e0e67edfa5bbde02595de08f22147974a392b50`. The original scan established
absence within its searched lab sources. The upstream files cover specific
proof obligations listed below. The runtime remains conditional on the cost of
the weighted contractor and any separately charged setup. The available
evidence establishes no measured improvement over the lab's index-calculus
baseline. [Pinned upstream tree][upstream]

---

## 1. Existence check (evidence: [`evidence/scan.md`](evidence/scan.md))

| Source searched | Result |
|---|---|
| On-disk `crypto` / `cryptanalysis` / `workspace` / `crypto-lean` (4480 `.lean` files) | **0** files named `SparseHashMoments`, `SingletonReadout`, `SqDHCycleLabelTransfer`, `SqDHSecp256k1Ledger`, `SqDHAsymmetricCost`; **0** `.lean` files containing the token `SqDH`. |
| `crypto-lean` **every** remote branch (51 branches), live tree scan via GitHub trees API | **0** files matching `sqdh` / `sparsehashmoments` / `singletonreadout`. |
| GitHub code search, `org:isogeny-labs` and `user:aburan28` (default branches) | **0** for each of the five identifiers. |

The live branch-tree scan covered the shared Lean library. The original scopes
did not include the external upstream repository. The follow-up found the
public source through a filename search and compared all five source SHA-256
digests with the committed validation records. All five digests match and
each record reports exit code zero. This follow-up did not rerun Lean.
[Bochum port][port-validation] · [cycle transfer][cycle-validation] ·
[integer ledger][ledger-validation] · [cost model][cost-validation]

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

## 3. Scope of the upstream Lean sources

| Source | Declarations and scope |
|---|---|
| [SparseHashMoments.lean][sparse-hash] | `affine_factorBase_mean` and `slot_factorBase_variance` give the slot means and size variance bounds for the affine hash. |
| [SingletonReadout.lean][singleton] | `ECDLog.EC.SlotSingletonReadout.singleton_readout_spec` gives the unique decoded curve-point tuple, its slot memberships and its sum when the readout count is one. |
| [SqDHCycleLabelTransfer.lean][cycle] | `splitLabelShear`, `residual_label_fiber_card` and `eliminate_large_columns` cover the label bijection, exact fibers and the residual equations under cancellation. |
| [SqDHSecp256k1Ledger.lean][ledger] | `smallSize_root`, `rare_upper_bound`, `size_and_recovery_bounds`, `cap_ceiling` and `budget_magnitude` give the exact integer sampling budget and its bounds. |
| [SqDHAsymmetricCost.lean][cost] | `exponent_le_of_feasible`, `exponent_achieved` and `strict_gain` establish the optimum within the stated exponent model and the comparison with the symmetric balance. |

## 4. Remaining contractor assumption

1. **Scope of the cost model.** The exponent model takes the per-target
   contractor exponent as an input. An end-to-end runtime estimate requires
   an implementation or a complexity argument for the charged contractor,
   including precision, local entries, point arithmetic and bit operations.
   The lab's empirical comparison also requires matched measurements and
   replay evidence.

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

## 5. Clarifications to the submitted note

Let `S` be all setup charged to a bounded trial outside the target attempts.
Any setup repeated per attempt belongs in `T`. The charged time is

    S + O(qT/(B L^(m-2))) + soft-O(mB + mn + m³L²).

For fixed `m`, the `T=q^{o(1)}` balance gives the stated exponent if
`S=q^{2/(m+2)+o(1)}` or smaller. In the `T=q^{θ+o(1)}` balance, the
corresponding ceiling on setup is `q^{2(1+2θ)/(m+2)+o(1)}`. Setup shared across
trials can be charged once when computing total time.

The sparse readout term is `O(n · nnz(C′) + n²)` field operations. The first
term accounts for sparse matrix–vector products over the moment sequence.
The archived plain-text note already uses multiplication here.

For the secp256k1 budget, set `L₀ = ⌊(q/64)^(1/5)⌋` and `B₀ = L₀²`. With
actual means `B,B,L`, the collision condition uses
`μH = (B+1)²(L+1)/q`. Rounding down gives `B ≤ B₀` and `L ≤ L₀`, so
`32(B₀+1)²(L₀+1) ≤ q` implies `μH ≤ 1/32`. The lower means give
`μ ≥ μ_lo = (B₀−1)²(L₀−1)/q` for the attempt cap. The exact integer budget
was recomputed in this follow-up. Each of the roughly `2^113` attempts
carries its full target cost. [Upstream ledger][ledger] ·
[Lab integer ledger](../asym_graph_ic_20261204/src/ledger.rs)

## 6. Recommendation

- Treat the note as a **lead-level reduction**, not a result. The only part that
  is testable here is the reduction's combinatorics (singleton fraction
  `≥ V₀/4`, `≥ N/2` non-tree kept edges, residual-system rank) — it cannot test
  the exponent, because no contractor is supplied and `lead-sweep` needs a
  concrete oracle to run.
- Use the pinned upstream Lean ledger for the integer inequalities and the
  lab's Rust ledger for an independent implementation of the arithmetic.
- Do not create any leaderboard or `benchmarks/README.md` row from this note;
  it would render "unvalidated (pre-gate)" and, more fundamentally, measures no
  improvement.

## 7. Original audit limitations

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

[upstream]: https://github.com/tuxxy/sqdh-list-research/tree/4e0e67edfa5bbde02595de08f22147974a392b50
[sparse-hash]: https://github.com/tuxxy/sqdh-list-research/blob/4e0e67edfa5bbde02595de08f22147974a392b50/upstream/bochum-port/ECDLog/Master/SparseHashMoments.lean
[singleton]: https://github.com/tuxxy/sqdh-list-research/blob/4e0e67edfa5bbde02595de08f22147974a392b50/upstream/bochum-port/ECDLog/EC/SingletonReadout.lean
[cycle]: https://github.com/tuxxy/sqdh-list-research/blob/4e0e67edfa5bbde02595de08f22147974a392b50/lean/SqDHCycleLabelTransfer.lean
[ledger]: https://github.com/tuxxy/sqdh-list-research/blob/4e0e67edfa5bbde02595de08f22147974a392b50/lean/SqDHSecp256k1Ledger.lean
[cost]: https://github.com/tuxxy/sqdh-list-research/blob/4e0e67edfa5bbde02595de08f22147974a392b50/lean/SqDHAsymmetricCost.lean
[port-validation]: https://github.com/tuxxy/sqdh-list-research/blob/4e0e67edfa5bbde02595de08f22147974a392b50/validation/bochum-port-results.json
[cycle-validation]: https://github.com/tuxxy/sqdh-list-research/blob/4e0e67edfa5bbde02595de08f22147974a392b50/validation/cycle-label-transfer-results.json
[ledger-validation]: https://github.com/tuxxy/sqdh-list-research/blob/4e0e67edfa5bbde02595de08f22147974a392b50/validation/secp256k1-ledger-results.json
[cost-validation]: https://github.com/tuxxy/sqdh-list-research/blob/4e0e67edfa5bbde02595de08f22147974a392b50/validation/asymmetric-cost-results.json
