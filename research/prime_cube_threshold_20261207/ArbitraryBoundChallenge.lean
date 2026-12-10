import Mathlib.Computability.TuringMachine.Computable
import Mathlib.AlgebraicGeometry.EllipticCurve.Affine.Point
import Mathlib.FieldTheory.Finite.Basic
import Mathlib.Data.Set.Finite.List

/-!
# Arbitrary-bound ECDLP decomposition: Lean audit specification

This file generalizes the fixed-bound audit statements in `ECDLP.L35_Challenge`
and `ECDLP109.L109_CountChallenge`.  The existing statements use

    B = sInf {B | p ≤ B ^ m} = ⌈p^(1/m)⌉.

Here `B` is an explicit input.  This is the interface needed for the smaller-box
balance `B ≈ p^(1/(m+1))`.

The two theorems at the end are intentional proof targets, marked `sorry`.
They are not proved by this file.  Proof bodies for the preceding semantic lemmas
are included, but this standalone file has not been compiled or kernel-checked
locally; it is an audit specification, not a verified proof artifact.

Proof roadmap for the existing development:

1. Replace the fixed root computation in L76 by parsing `B` and checking
   `BoundOK p B`.  The internal field-level instance `ECDLP.L44.Inst` already
   carries an arbitrary `X`; instantiate it with `X := B`.
2. `BoundOK` supplies the square-range condition needed by the integer/group-law
   bridge: every `0 ≤ x < B` has `x^2 ≤ p`.
3. Instantiate the same edge network with the tighter range predicate `x < B`.
   The group-law witnesses, integer quotients, and chord-chain identities are
   unchanged.  The coordinate width is `Nat.size B`; retaining the old width is
   also permitted and makes the monotonicity argument immediate.
4. After the arbitrary-bound adapter is implemented, re-establish the network
   bounds `U = O(mL)` and `gP = O(mL)`.  Prefix search in L31 is unchanged.
   Reusing the counting engine and its cost accounting should then yield the two
   rate statements below, with constants depending on fixed `m` but not on `p`
   or `B`; supplying that adapter and accounting is the remaining proof work.

A prefix-only wrapper around the old fixed-bound counting machine is NOT a valid
proof: early-prefix counts include completions that violate the smaller bound in
later coordinates.  The range predicate must be changed in the counted network.
-/

namespace ECDLP.ArbitraryBound

open Turing Computability WeierstrassCurve.Affine

/-- Input `(p, B, a, b, xR, yR, prefix)`. -/
abbrev InstB := ℕ × ℕ × ℕ × ℕ × ℕ × ℕ × List Bool

/-- The range condition used by the integer/group-law bridge.  If `0 ≤ x < B`,
then `x^2 ≤ p`.  Natural subtraction is safe because of `0 < B`. -/
def BoundOK (p B : ℕ) : Prop :=
  0 < B ∧ (B - 1) * (B - 1) ≤ p

/-- Binary input encoding: six natural numbers, each followed by `none`, then
the prefix bits. -/
def encB : InstB → List (Option Bool)
  | (p, B, a, b, x, y, π) =>
      [p, B, a, b, x, y].flatMap
        (fun n => (encodeNat n).map some ++ [none]) ++ π.map some

/-- Strings of generic `m`-summand decompositions whose coordinates satisfy
`x(P_i) < B`.  The encoding retains the original fixed-width, big-endian format
and one sign bit per point.  Invalid primes, bounds, and singular curves have no
strings. -/
def stringsB (m : ℕ) : InstB → Set (List Bool)
  | (p, B, a, b, xR, yR, π) =>
      if h : p.Prime ∧ BoundOK p B then
        haveI := Fact.mk h.1
        let W : WeierstrassCurve (ZMod p) := ⟨0, 0, 0, a, b⟩
        let xy : W.toAffine.Point → ZMod p × ZMod p := fun P =>
          match P with | .zero => (0, 0) | .some x y _ => (x, y)
        let str (P : Fin m → W.toAffine.Point) : List Bool :=
          (List.ofFn fun i =>
            (List.range (Nat.size B)).reverse.map
              (fun j => (xy (P i)).1.val.testBit j) ++
            [decide ((p - 1) / 2 < (xy (P i)).2.val)]).flatten
        {s | W.Δ ≠ 0 ∧ ∃ P : Fin m → W.toAffine.Point,
          str P = s ∧ π <+: s ∧
          (∀ i, P i ≠ 0 ∧ (xy (P i)).1.val < B) ∧
          (∀ k : Fin m, 0 < k.val →
            let S := ((List.ofFn P).take k).sum
            S ≠ 0 ∧ (xy S).1 ≠ (xy (P k)).1) ∧
          (List.ofFn P).sum ≠ 0 ∧
          xy (List.ofFn P).sum = ((xR : ZMod p), (yR : ZMod p))}
      else ∅

/-- Every string has length `m * (Nat.size B + 1)`. -/
theorem stringsB_finite (m : ℕ) (x : InstB) : (stringsB m x).Finite := by
  classical
  obtain ⟨p, B, a, b, xR, yR, π⟩ := x
  refine (List.finite_length_eq Bool (m * (Nat.size B + 1))).subset ?_
  intro s hs
  simp only [stringsB] at hs
  split_ifs at hs with h
  · obtain ⟨_, P, hP, -⟩ := hs
    subst hP
    simp [List.length_flatten, List.sum_ofFn]
  · exact absurd hs (by simp)

open Classical in
/-- Lexicographically least arbitrary-bound decomposition string, with
`false < true`; `none` means that no such string exists. -/
noncomputable def lexLeastB (m : ℕ) (x : InstB) : Option (List Bool) :=
  if h : ∃ s ∈ stringsB m x, ∀ t ∈ stringsB m x, s ≤ t then
    some h.choose
  else none

/-- Existence of a least string whenever the decomposition set is nonempty. -/
theorem lexLeastB_isSome (m : ℕ) (x : InstB)
    (h : (stringsB m x).Nonempty) : (lexLeastB m x).isSome := by
  classical
  have hfin := stringsB_finite m x
  obtain ⟨s, hs, hmin⟩ := Set.exists_min_image _ id hfin h
  have hex : ∃ s ∈ stringsB m x, ∀ t ∈ stringsB m x, s ≤ t :=
    ⟨s, hs, hmin⟩
  simp [lexLeastB, hex]

/-- The exact number of arbitrary-bound decomposition strings extending the
input prefix. -/
noncomputable def countB (m : ℕ) (x : InstB) : ℕ :=
  (stringsB m x).ncard

/-- Natural-number output encoding used by the existing counting statement. -/
def encCount (n : ℕ) : List Bool := encodeNat n

/-- Zero count exactly means no decomposition with the requested prefix. -/
theorem countB_eq_zero_iff (m : ℕ) (x : InstB) :
    countB m x = 0 ↔ stringsB m x = ∅ := by
  unfold countB
  rw [Set.ncard_eq_zero (stringsB_finite m x)]

/-- Output encoding for optional decomposition strings. -/
def encOut : Option (List Bool) → List Bool
  | none => [false]
  | some s => true :: s

/-- Audit proposition: deterministic search with an arbitrary bound in
`C_k · 2^(L/k)` steps for every `k ≥ 1`. -/
abbrev BoundedSearchRateStmt (m : ℕ) : Prop :=
  ∃ M : TM2ComputableInTime encB encOut (lexLeastB m),
    (∀ k, Finite (M.tm.Γ k)) ∧
    ∀ k : ℕ, 1 ≤ k → ∃ C : ℕ, ∀ L, M.time L ≤ C * 2 ^ (L / k)

/-- Audit proposition: exact counting with an arbitrary bound in
`C_k · 2^(L/k)` steps for every `k ≥ 1`. -/
abbrev BoundedCountingRateStmt (m : ℕ) : Prop :=
  ∃ M : TM2ComputableInTime encB encCount (countB m),
    (∀ k, Finite (M.tm.Γ k)) ∧
    ∀ k : ℕ, 1 ≤ k → ∃ C : ℕ, ∀ L, M.time L ≤ C * 2 ^ (L / k)

/-- PROOF TARGET 1: arbitrary-bound counting.  Replace `sorry` by the edge
network adapter described in the header. -/
theorem countingRate_bounded (m : ℕ) : BoundedCountingRateStmt m := by
  sorry

/-- PROOF TARGET 2: arbitrary-bound search.  The mathematical search is L31
prefix descent on `countB`; the remaining work is its TM2 implementation and
cost accounting. -/
theorem subexponentialRate_bounded (m : ℕ) : BoundedSearchRateStmt m := by
  sorry

end ECDLP.ArbitraryBound

#print axioms ECDLP.ArbitraryBound.stringsB_finite
#print axioms ECDLP.ArbitraryBound.lexLeastB_isSome
#print axioms ECDLP.ArbitraryBound.countB_eq_zero_iff
#print axioms ECDLP.ArbitraryBound.countingRate_bounded
#print axioms ECDLP.ArbitraryBound.subexponentialRate_bounded
