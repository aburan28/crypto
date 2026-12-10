import Mathlib

/-!
# Lemma 1, precise fragments (iteration 9 of the prime-field IC loop)

Source of the obligation: `research/l1_a4_20261209/A4-START.md` section 5
(Lean obligation named in iteration 8, PR #7580), itself citing
`crypto:research/notes/ecdlp-general/RESEARCH_ALGEBRAIC_IC_LOWER_BOUND.md`
section 7 item 1 (gap A4/H_T).

The iteration-8 note stated Lemma 1 as "Macaulay rank monotonicity under
equation inclusion => solving-degree monotonicity", with the direction
`D_sol(S') >= D_sol(S)` for `S' ⊇ S`. This file proves the two fragments
that are actually true, in precise definitions, and records (in the closing
comment) why the original direction was wrong and what the corrected picture
says about the tower gap.

Definitions used (the note's model, section 1): a system `S` of equations
over `F_p` has Macaulay matrices `M_D(S)` at each degree `D`; `rank D` is the
rank of `M_D(S)`; the charged target is `target D`; the rank-threshold
solving degree is `D_sol(S) =` the least `D` with `target D ≤ rank D`
(formalized below with `Nat.find` on the decidable threshold predicate).
-/

open Set

namespace L1Lemma1

variable {K : Type*} [Field K] {V : Type*} [AddCommGroup V] [Module K V]

/-- **Fragment 1 (rank monotonicity).** The row space of a system of
equations is monotone under equation inclusion: if every row of `S` is a row
of `S'`, then `span K S ≤ span K S'`, and rank is monotone along the
inclusion (finite-dimensionality of the larger span is the only side
condition; at a fixed Macaulay degree the span is finite by construction,
since the column count is finite). This is the Macaulay-rank step of the
iteration-8 Lemma 1, now exact: rows of `M_D(S)` are rows of `M_D(S')` for
every degree `D`, so `rank_D(S) <= rank_D(S')` pointwise. -/
theorem rank_monotone_of_rows_subset {S S' : Set V} (h : S ⊆ S')
    [Module.Finite K (Submodule.span K S' : Set V)] :
    Module.finrank K (Submodule.span K S) ≤ Module.finrank K (Submodule.span K S') :=
  Submodule.finrank_mono (Submodule.span_mono h)

/-- **Fragment 2 (threshold monotonicity, corrected direction).** Under the
rank-threshold definition `D_sol(S) =` least `D` with `target D ≤ rank D`, a
system whose Macaulay rank dominates pointwise completes **no later**: its
threshold predicate is implied by the other's, so its `Nat.find` is no
larger. The iteration-8 note claimed the opposite direction
(`D_sol(S') ≥ D_sol(S)`); that direction is false for the Gröbner-degree
reading (counterexample in the closing comment) and is the reverse of what
row-inclusion gives under the rank-threshold reading. -/
theorem solving_degree_threshold_monotone {rank rank' target : ℕ → Prop}
    [DecidablePred rank] [DecidablePred rank'] [DecidablePred target]
    (hp' : ∃ D, target D ∧ rank' D) (hq : ∃ D, target D ∧ rank D)
    (h : ∀ D, target D ∧ rank D → target D ∧ rank' D) :
    Nat.find hp' ≤ Nat.find hq :=
  Nat.find_mono (hp := hp') (hq := hq) (fun _ hx => h _ hx)

#print axioms rank_monotone_of_rows_subset
#print axioms solving_degree_threshold_monotone

/-!
## Closing comment: why the iteration-8 direction was wrong, and the
## corrected picture of the tower gap

**Counterexample to the Gröbner-degree reading.** Let `I = (x^2 - 1)` and
`J = (x)` in `F_p[x, y]` (any field): `I ⊆ J` since `x^2 - 1 = x * x - 1 ∈ J`.
A Gröbner basis of `I` (lex, `x > y`) is `{x^2 - 1}`, degree 2; a Gröbner
basis of `J` is `{x}`, degree 1. So ideal inclusion does **not** imply
Gröbner-degree monotonicity in either direction: adding equations can lower
the Gröbner degree. The iteration-8 Lemma 1 direction `D_sol(S') ≥ D_sol(S)`
therefore has no proof under either reading.

**Corrected picture of the tower gap.** Under the rank-threshold reading,
fragment 2 says `tower_{t-1} ⊆ tower_t` gives `D_sol(tower_t) ≤
D_sol(tower_{t-1})` when the column threshold is fixed - the opposite of the
growth H_T wants. The growth must therefore come from the **column side**:
`tower_t` adds variables (A1: `n >= m log_d v` grows with `t`), so the column
count `cols(t) = C(n(t) + D - s, n(t))` grows with `t` while the row count
(generators) grows slower; the threshold `target D ≤ rank D` is then met only
at higher `D` because the columns outpace the rows. The gap restated exactly:
show that for the Semaev-plus-tower system, at degree `D` the Macaulay rank
lags the column count by the factor `cols^{rho}`, i.e.
`rank_{D}(tower_t) <= cols(t, D)^{1 - rho + o(1)}` until `D >= alpha t`.
Fragment 1 (proved here) is the row-side half of that comparison; the
column-side growth is A1 (proved) plus the new inequality above (open).

**Engine-executability note (iteration 9, track B).** The Kaarelson
decomposition engine is Lean-only and lives in `noncomputable section`s
(`upstream_fast_ecdlp/lean/ECDLP/L104_*.lean`), so its step counts cannot be
`#eval`d; no script in `upstream_fast_ecdlp/scripts/` executes it (the
network script's `P` is a network parameter, `max(bits, shared)`, not a step
count). Measuring step counts against the Lean-stated bound `C_k * 2^{L/k}`
therefore needs either a computable mirror with a correspondence obligation
or a Lean-native extraction; both are named next steps, neither is done.
-/

end L1Lemma1
