/-
# Lemma B for a spec with exact-order generators

PROOF.md's Lemma B (token structure): token equality ⟺ same curve ∧
equal formal value; the identity token ⟺ vanishing formal value. In the
model, tokens are consistent per (curve, point), so the content is the
group-theoretic statement: for two handles on the same curve, the true
points are equal exactly when the formal labels
`labA + labB·D` agree mod `N`, and a handle's point is the identity
exactly when its formal label vanishes mod `N`.

This file proves that statement in core Lean 4 for any `GroupSpec N` —
a `SimulatorGame.Spec` (the homomorphism laws of Lemma A) extended with
the point-group laws: a right neutral element, right cancellation, and
generators of order exactly `N` (the model's prime group order). The
chain: period (`scale (n + N) G = scale n G`), reduction
(`scale val G = scale (val % N) G`), injectivity of `n ↦ [n]·G` on
residues below `N`, then Lemma B in both forms.

With Lemma A (`SimulatorGame.lean`), Lemma D
(`SimulatorLemmaD.lean`), and the counting core (`SimulatorBound.lean`),
this completes the algebraic side of the corrected simulation lemma; the
only unformalized piece is the probabilistic coupling (Lemma C's
`hsucc`).
-/
import SimulatorGame

namespace SimulatorLemmaB

open SimulatorGame.Spec

/-- A spec with the point-group laws: `zeroc c` is a right neutral,
addition is right-cancellative, and each generator `Genc c` has order
exactly `N` (`0 < N`; `k = 0` and `k = N` both kill it, no `0 < k < N`
does). -/
structure GroupSpec (N : Nat) extends SimulatorGame.Spec where
  hN : 0 < N
  add_zero_right : ∀ c (P : Point), addc c P (zeroc c) = P
  add_cancel_right : ∀ c (P Q R : Point),
      addc c P Q = addc c P R → Q = R
  gen_order : ∀ c, scalec c N (Genc c) = zeroc c
  gen_exact : ∀ c k, 0 < k → k < N → scalec c k (Genc c) ≠ zeroc c

namespace GroupSpec

variable {N : Nat} (S : GroupSpec N)

/-! ## Periodicity and reduction -/

/-- Adding `N` to the scalar does not move a generator multiple. -/
theorem scale_period_add (c n : Nat) :
    S.scalec c (n + N) (S.Genc c) = S.scalec c n (S.Genc c) := by
  rw [S.scale_add, S.gen_order, S.add_zero_right]

/-- `N·q` vanishes on the generator... -/
theorem scale_N_mul_add (c q r : Nat) :
    S.scalec c (N * q + r) (S.Genc c) = S.scalec c r (S.Genc c) := by
  induction q with
  | zero => simp [Nat.zero_mul]
  | succ k ih =>
    have harith : N * (k + 1) + r = (N * k + r) + N := by
      rw [Nat.mul_succ]
      omega
    rw [harith, S.scale_period_add]
    exact ih

/-- ... so every scalar reduces to its residue. -/
theorem scale_val_mod (c val : Nat) :
    S.scalec c val (S.Genc c) = S.scalec c (val % N) (S.Genc c) := by
  have hsd := S.scale_N_mul_add c (val / N) (val % N)
  rw [show N * (val / N) + val % N = val from Nat.div_add_mod val N] at hsd
  exact hsd

/-! ## Injectivity on residues -/

private theorem gen_inj_aux (c n1 n2 : Nat) (h1 : n1 < n2) (h2 : n2 < N)
    (h : S.scalec c n1 (S.Genc c) = S.scalec c n2 (S.Genc c)) : False := by
  have hk : n2 = n1 + (n2 - n1) := by omega
  have hlt : n2 - n1 < N := by omega
  have hpos : 0 < n2 - n1 := by omega
  have hsplit : S.scalec c n2 (S.Genc c)
      = S.addc c (S.scalec c n1 (S.Genc c)) (S.scalec c (n2 - n1) (S.Genc c)) := by
    have hsd := S.scale_add c n1 (n2 - n1) (S.Genc c)
    rw [show n1 + (n2 - n1) = n2 from by omega] at hsd
    exact hsd
  have hkey : S.addc c (S.scalec c n1 (S.Genc c)) (S.scalec c (n2 - n1) (S.Genc c))
      = S.addc c (S.scalec c n1 (S.Genc c)) (S.zeroc c) := by
    rw [S.add_zero_right c (S.scalec c n1 (S.Genc c)), ← hsplit]
    exact h.symm
  have hkilled : S.scalec c (n2 - n1) (S.Genc c) = S.zeroc c :=
    S.add_cancel_right c _ _ _ hkey
  exact S.gen_exact c (n2 - n1) hpos hlt hkilled

/-- Generator multiples with equal scalars below `N` have equal scalars. -/
theorem scale_gen_injective (c n1 n2 : Nat) (h1 : n1 < N) (h2 : n2 < N)
    (h : S.scalec c n1 (S.Genc c) = S.scalec c n2 (S.Genc c)) : n1 = n2 := by
  rcases Nat.lt_trichotomy n1 n2 with hl | he | hg
  · exact absurd (S.gen_inj_aux c n1 n2 hl h2 h) (fun v => v.elim)
  · exact he
  · exact absurd (S.gen_inj_aux c n2 n1 hg h1 h.symm) (fun v => v.elim)

/-! ## Lemma B (token structure) -/

/-- **Lemma B, equality form**: for two well-formed handles on the same
curve, the true points are equal exactly when the formal labels agree
mod `N`. -/
theorem lemmaB_value_eq (D : Nat) (h1 h2 : Hnd)
    (hw1 : S.toSpec.WF h1) (hw2 : S.toSpec.WF h2)
    (hc : S.toSpec.curv h1 = S.toSpec.curv h2) :
    S.toSpec.pt D h1 = S.toSpec.pt D h2 ↔
      (S.toSpec.labA h1 + S.toSpec.labB h1 * D) % N
        = (S.toSpec.labA h2 + S.toSpec.labB h2 * D) % N := by
  have e1 := S.toSpec.lemmaA D h1 hw1
  have e2 := S.toSpec.lemmaA D h2 hw2
  rw [← hc] at e2
  constructor
  · intro hpt
    rw [e1, e2] at hpt
    rw [S.scale_val_mod _ (S.toSpec.labA h1 + S.toSpec.labB h1 * D),
        S.scale_val_mod _ (S.toSpec.labA h2 + S.toSpec.labB h2 * D)] at hpt
    exact S.scale_gen_injective _ _ _
      (Nat.mod_lt _ S.hN) (Nat.mod_lt _ S.hN) hpt
  · intro hval
    rw [e1, e2, S.scale_val_mod _ (S.toSpec.labA h1 + S.toSpec.labB h1 * D),
        S.scale_val_mod _ (S.toSpec.labA h2 + S.toSpec.labB h2 * D), hval]

/-- **Lemma B, identity form**: a handle's point is the group identity
exactly when its formal label vanishes mod `N`. -/
theorem lemmaB_zero (D : Nat) (h : Hnd) (hw : S.toSpec.WF h) :
    S.toSpec.pt D h = S.zeroc (S.toSpec.curv h) ↔
      (S.toSpec.labA h + S.toSpec.labB h * D) % N = 0 := by
  have e1 := S.toSpec.lemmaA D h hw
  have hzero : S.zeroc (S.toSpec.curv h)
      = S.scalec (S.toSpec.curv h) 0 (S.Genc (S.toSpec.curv h)) :=
    (S.scale_zero (S.toSpec.curv h) (S.Genc (S.toSpec.curv h))).symm
  constructor
  · intro hpt
    rw [e1, hzero] at hpt
    rw [S.scale_val_mod] at hpt
    exact S.scale_gen_injective _ _ _
      (Nat.mod_lt _ S.hN) S.hN hpt
  · intro hval
    rw [e1, S.scale_val_mod, hval]
    exact hzero.symm

end GroupSpec

end SimulatorLemmaB
