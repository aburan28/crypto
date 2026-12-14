# Decomposition engine at the 2/5 balance: the m=4 membership oracle is 3SUM-Indexing's open adaptive region

- **Status:** `open`
- **Kind:** proof gap (conditional closure only) + empirical bottleneck (no known construction)
- **Affected work:** owner-pinned goal "decompose each target point faster than generic k-SUM by r^(1/5)" (docs/ACTIVE.md, restored line); `research/fp_ic_p25_20261129/` rounds 1-2 (leads/d_engine, goal_engine); `research/fast_decomposition_engine_round3_20261213/REPORT.md` (this record's source); PR #7867 Lead D (closed by that round); `research/fp_ic_p25_20261129/LEDGER.md` :119/:133/:150-154 (S·T² bound scope, corrected there)
- **Next action owner:** unassigned (any fast-decomposition-engine round; the conditional fine-grained statement should ride the next atlas review)
- **Last updated:** 2026-12-13

## Problem

We cannot supply the pinned goal's m = 4 primitive — a decision of `R ∈ Σ2(V)+Σ2(V)` in polylog time per residual (refusals charged) with the build charged at the phase budget r^(2/5) — because that primitive is, verbatim, the 3SUM-Indexing problem at n = |Σ2(V)| ≈ r^(2/5), |G| = r = n^(5/2), space cap n; and in the verified literature no data structure reaches (S ≈ n, T = polylog): the best unconditional lower bound is only logarithmic (adaptive, Chung–Larsen SODA 2023), the binding conditional is the surviving GKLP Conjecture 1.2 (ST = Ω̃(n²), which at S = n forces T = Ω̃(n), the generic scan, and forces S ≥ n² for polylog T — over the charged build budget), and the best known constructions (pair table S³T = Õ(n⁶) Fiat–Naor curve) do not reach the point. Structured factor bases that make the oracle cheap collapse |Σ4(V)| and destroy the yield (toy-verified AP corner: |Σ4| = 4B−3 exactly), while bases that keep the yield (toy-verified GP corner on prime-order curves) have no known sublinear oracle (membership needs the discrete log).

## Evidence and uncertainty

- **Observed:** rounds 1-2 refuted the structured-base and amortization proposals (`research/fp_ic_p25_20261129/leads/d_engine/RESULTS.md`, `goal_engine/RESULTS.md`); X34 measured the per-query cost exactly linear in the pair spectrum (θ = 1.00); round 3 (`research/fast_decomposition_engine_round3_20261213/`, 8/8 toy tests, `native/runs/raw-result.json`) measured the AP corner (|Σ4| = 4B−3 exactly, oracle 1 probe, yield r^(−4/5)), the GP corner (|Σ4| at/above birthday expectation on prime-order toy curves; oracle needs dlog), and the S3-quadratic splitting lemma (χ(discriminant) ∈ {0,+1} always — 0 non-residues in 200-sample tests per fixture), which kills PR #7867's open Lead D character-sum branch. All toy numbers [SCRATCH-UNCERTIFIED].
- **Derived or proved:** the problem identity (3SUM-Indexing definition, GGH+20 arXiv:1907.08355 §1.1) and the literature state (adaptive logarithmic lower bound, Chung–Larsen arXiv:2203.09334 Theorem 2; ST²-family conjectures refuted by Kopelowitz–Porat arXiv:1907.11206 and GGH+20; Conjecture 1.2 ST = Ω̃(n²) surviving; best construction S³T = Õ(n⁶)) are verified from the primary sources. The ledger's `S·T² ≳ r/|Aut|` is the Corrigan-Gibbs–Kogan (EUROCRYPT 2018) DLP-preprocessing bound and applies to the pipeline (which outputs DLPs), not to the membership oracle alone; the pair table (S = n², T = Õ(1)) has S·T² = r^(4/5) < r and is a counterexample to the bound as relayed at LEDGER :119. The ledger's conclusion (non-table query needed at m = 4; table class stops at e = 1/2) stands.
- **Suspected explanation:** none needed — the gap is a mapped open region of a studied fine-grained problem, not an unexplained failure.
- **Missing capability:** a membership test that is either (a) a refutation of ST = Ω̃(n²) for sumset-defined inputs (A = B = Σ2(V)) in the cell-probe model, or (b) a curve-structured test outside the general 3SUM-Indexing family that keeps |Σ4(V)| ≈ B⁴. Neither is known.
- **What this evidence does not establish:** impossibility. The point is open unconditionally (the adaptive lower bound is logarithmic); the toy corners are toy-scale facts; the conditional closure holds only under the cited conjecture; and the m = 5, 6 budgets (one decomposition in time B, B²) are not formalized here as unbalanced 3SUM-Indexing instances (recorded as follow-up, REPORT §10).

## What would unblock it

- [ ] A data structure or algorithm deciding sumset membership for A = B = Σ2(V) (|A| = r^(2/5), |G| = r) with charged build ≤ r^(2/5) operations and per-query cost r^(o(1)) including refusals, verified against the pair-spectrum oracle on every input of a full run (correctness, no false YES, witness verification) — this would refute Conjecture 1.2's family on sumset inputs and is exactly the goal's primitive.
- [ ] Alternatively, a proved lower bound strengthening the logarithmic adaptive bound to T ≥ n^c (c > 0) at S = O(n) for sumset inputs, which would close the m = 4 target for the table class and redirect the goal to the algebraic-solver route (bounded F4 working degree, the tower lane).

Meeting the first condition establishes the m = 4 engine and, with the ledger's balance arithmetic, the 2/5 pipeline exponent; the LA phase and the generic-group pipeline bound (Corrigan-Gibbs–Kogan, pipeline scope) would remain separate obligations. Meeting the second closes the table class unconditionally and does not establish any engine.

## Next discriminating step

- **Action or proof obligation:** either attempt the unbalanced-batch formulation of the m = 5/m = 6 budgets as 3SUM-Indexing instances (their lists are Σ2/Σ3/Σ3 — unequal sizes; the CGKV random-input structure of Remark 5 is the natural first reading), or test the always-splits lemma's consequence at larger m (whether every quadratic in the Semaev chain splits, making every character-sum compression vacuous).
- **Inputs and controls:** the toy fixtures and the deterministic search in `native/src/lib.rs` (fixed seeds); the pair-spectrum oracle as the correctness reference.
- **Execution limits and stop condition:** toy primes only; no unbounded searches; stop at the first cell where the measured |Σ4| departs from the birthday expectation by more than the documented spread allowance (that would be a real signal worth escalating).
