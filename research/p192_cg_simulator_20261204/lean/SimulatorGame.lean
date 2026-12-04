/-
# Lemma A for a concretely encoded curve-aware game

PROOF.md's Lemma A: every handle created by the curve-aware oracle game
carries a `D`-free label `(a, b)` with
`true(h) = [a + b·D]·G_{curve(h)}` — group operations add labels, class
moves scale them by the public per-edge scalars `mu_e`.

This file encodes the game concretely and proves Lemma A for ANY spec
satisfying the homomorphism laws — grounding the model side of
`SimulatorBound.lean`'s hypotheses. Handles are well-formed expressions
over the two base handles, point addition, and class moves; the
challenge `D` enters only the point semantics (`pt`), never the labels
(`labA`, `labB`) or the curve index (`curv`) — exactly the `D`-freeness
that the corrected simulator's master process needs.

The spec's propositional fields are exactly the laws verified
empirically on real isogeny classes by `toy_simulator.sage` (the
`mu_e` scalars and the homomorphism property of isogenies).
-/
namespace SimulatorGame

/-- Abstract structure spec: the model's public data plus the
homomorphism laws. The point type is shared across curves (the
well-formedness predicates enforce the curve discipline). -/
structure Spec where
  Point : Type
  addc : Nat → Point → Point → Point
  zeroc : Nat → Point
  scalec : Nat → Nat → Point → Point
  Genc : Nat → Point
  src : Nat → Nat
  endc : Nat → Nat
  mue : Nat → Nat
  scale_zero : ∀ c (P : Point), scalec c 0 P = zeroc c
  scale_one : ∀ c (P : Point), scalec c 1 P = P
  scale_add : ∀ c m n (P : Point),
      scalec c (m + n) P = addc c (scalec c m P) (scalec c n P)
  apc : Nat → Point → Point
  apc_zero : ∀ e, apc e (zeroc (src e)) = zeroc (endc e)
  apc_add : ∀ e (P Q : Point),
      apc e (addc (src e) P Q) = addc (endc e) (apc e P) (apc e Q)
  apc_gen : ∀ e, apc e (Genc (src e)) = scalec (endc e) (mue e) (Genc (endc e))

namespace Spec

/-! ## Derived laws (elementary induction) -/

/-- Scalar multiplication composes multiplicatively. -/
theorem scale_mul (S : Spec) (c m n : Nat) (P : S.Point) :
    S.scalec c m (S.scalec c n P) = S.scalec c (m * n) P := by
  induction m with
  | zero => simp [Nat.zero_mul, S.scale_zero]
  | succ k ih =>
    rw [Nat.add_mul, Nat.one_mul, S.scale_add, S.scale_one, ih,
        S.scale_add]

/-- Isogenies commute with scalar multiplication (on their curve pair). -/
theorem apc_scale (S : Spec) (e n : Nat) (P : S.Point) :
    S.apc e (S.scalec (S.src e) n P)
      = S.scalec (S.endc e) n (S.apc e P) := by
  induction n with
  | zero => simp [S.scale_zero, S.apc_zero]
  | succ k ih =>
    rw [S.scale_add, S.apc_add, S.scale_one, ih, S.scale_add,
        S.scale_one]

/-! ## The game encoding: handle expressions -/

/-- Handles as expressions: the two initial handles, point addition,
and a class move along an edge. -/
inductive Hnd
  | baseG
  | baseQ
  | hadd : Hnd → Hnd → Hnd
  | hmove : Hnd → Nat → Hnd

open Hnd

/-- The curve index of a handle — `D`-free. -/
def curv (S : Spec) : Hnd → Nat
  | baseG => 0
  | baseQ => 0
  | hadd h1 _ => curv S h1
  | hmove _ e => S.endc e

/-- The label components — `D`-free by construction. -/
def labA (S : Spec) : Hnd → Nat
  | baseG => 1
  | baseQ => 0
  | hadd h1 h2 => labA S h1 + labA S h2
  | hmove h e => S.mue e * labA S h

def labB (S : Spec) : Hnd → Nat
  | baseG => 0
  | baseQ => 1
  | hadd h1 h2 => labB S h1 + labB S h2
  | hmove h e => S.mue e * labB S h

/-- The true-point semantics — the only place `D` enters. -/
def pt (S : Spec) (D : Nat) : Hnd → S.Point
  | baseG => S.Genc 0
  | baseQ => S.scalec 0 D (S.Genc 0)
  | hadd h1 h2 => S.addc (curv S h1) (pt S D h1) (pt S D h2)
  | hmove h e => S.apc e (pt S D h)

/-- Well-formedness: additions are same-curve, moves are along edges
whose domain matches the handle's curve. -/
def WF (S : Spec) : Hnd → Prop
  | baseG => True
  | baseQ => True
  | hadd h1 h2 => WF S h1 ∧ WF S h2 ∧ curv S h1 = curv S h2
  | hmove h e => WF S h ∧ curv S h = S.src e

/-! ## Lemma A (label invariant) -/

/-- **Lemma A**: for every well-formed handle expression, the true point
equals `[labA + labB·D]·G_curv`. -/
theorem lemmaA (S : Spec) (D : Nat) : ∀ h : Hnd, WF S h →
    pt S D h = S.scalec (curv S h) (labA S h + labB S h * D)
      (S.Genc (curv S h)) := by
  intro h
  induction h with
  | baseG =>
      intro _
      simp [pt, curv, labA, labB, S.scale_one]
  | baseQ =>
      intro _
      simp [pt, curv, labA, labB]
  | hadd h1 h2 ih1 ih2 =>
      intro ⟨hw1, hw2, hc⟩
      have e1 := ih1 hw1
      have e2 := ih2 hw2
      rw [← hc] at e2
      -- the paired-split form of the target scalar
      have hsc : labA S h1 + labA S h2 + (labB S h1 + labB S h2) * D
          = (labA S h1 + labB S h1 * D) + (labA S h2 + labB S h2 * D) := by
        rw [Nat.add_mul]
        omega
      show S.addc (curv S h1) (pt S D h1) (pt S D h2)
        = S.scalec (curv S h1) (labA S h1 + labA S h2
            + (labB S h1 + labB S h2) * D) (S.Genc (curv S h1))
      rw [hsc, S.scale_add, e1, e2]
  | hmove h e ih =>
      intro ⟨hw, hc⟩
      have e1 := ih hw
      rw [hc] at e1
      show S.apc e (pt S D h)
        = S.scalec (S.endc e) (S.mue e * labA S h
            + S.mue e * labB S h * D) (S.Genc (S.endc e))
      rw [e1, S.apc_scale, S.apc_gen, S.scale_mul]
      congr 1
      rw [Nat.add_mul, Nat.mul_assoc, Nat.mul_comm D (S.mue e),
          ← Nat.mul_assoc, Nat.mul_comm (S.labA h) (S.mue e),
          Nat.mul_comm (S.labB h) (S.mue e)]

end Spec

end SimulatorGame
