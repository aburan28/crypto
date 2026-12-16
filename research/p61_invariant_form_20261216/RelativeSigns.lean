import Positions

namespace InvariantForm
open LastCoordinate WordEnergy.Family IntervalTarget LiftMean LabelRadicals

/-- Compare the seven left positions and the first six signed right positions. -/
def compareBits (b0 b : (Fin 7 ⊕ Fin 7) → Bool) : Fin 13 → Bool :=
  Fin.append (fun k : Fin 7 => decide (b (.inl k) = b0 (.inl k)))
    (fun k : Fin 6 => decide (b (.inr k.castSucc) = b0 (.inr k.castSucc)))

private theorem globalFlip (u v : Fin 13 → Bool) (matchCode : (code u).1 = (code v).1) :
    ∃ flip : Bool, ∀ k, u k = if flip then !(v k) else v k := by
  by_cases eq : (code u).2 = (code v).2
  · have same := code_injective (Prod.ext matchCode eq)
    exact ⟨false, fun k => congrFun same k⟩
  · have diff : (code u).2 = !((code v).2) := by
      revert eq
      generalize (code u).2 = x
      generalize (code v).2 = y
      cases x <;> cases y <;> decide
    have reversed : u = fun k => !(v k) := by
      apply code_injective
      rw [code_neg]
      exact Prod.ext matchCode diff
    exact ⟨true, fun k => congrFun reversed k⟩

private theorem relative {F : Type} [Field F] [DecidableEq F] (x x0 v : F)
    (b b0 flip : Bool) (same : x^2 = x0^2) (base : x0 = if b0 then v else -v)
    (cmp : decide (b = b0) = if flip then !(decide (x = x0)) else decide (x = x0)) :
    x = if b then (if flip then -v else v) else -(if flip then -v else v) := by
  have pick : x = if decide (x = x0) then x0 else -x0 := by
    by_cases hx : x = x0
    · rw [decide_eq_true hx]
      exact hx
    · rw [decide_eq_false hx]
      exact (sq_eq_sq_iff_eq_or_eq_neg.mp same).resolve_left hx
  generalize decide (x = x0) = s at pick cmp
  rw [pick, base]
  cases b <;> cases b0 <;> cases flip <;> cases s <;> simp_all

variable {p h : ℕ} [Fact p.Prime] {A B : ZMod p} [(primary A B).IsElliptic]
    (c : Inputs h A B) (i : Labels (interval p h)) (a : ZMod p)
    (e0 : Event (interval p h)) (he0 : e0 ∈ sample c.family i a)
    (r : (interval p h) → ZMod p) (b0 : (Fin 7 ⊕ Fin 7) → Bool)
    (orient : ∀ j, (entries e0 j).2 = if b0 j then r (loc e0 j) else -r (loc e0 j))
    (e : Event (interval p h)) (he : e ∈ sample c.family i a)
    (b : (Fin 7 ⊕ Fin 7) → Bool)
    (matchCode : (code (compareBits b0 b)).1 = (tag head13 (head13 e0) e).1)

include he0 orient he matchCode in
/-- Matching the relative prefix code determines all thirteen signed positions
after a possible common reversal of the reference ordinates. The last position
is constrained only by its square. -/
theorem align :
    ∃ R : (interval p h) → ZMod p,
      (∀ j, j ≠ Sum.inr (Fin.last 6) →
        (entries e j).2 = if b j then R (loc e j) else -R (loc e j)) ∧
      (entries e (Sum.inr (Fin.last 6))).2^2 = R (loc e (Sum.inr (Fin.last 6)))^2 := by
  obtain ⟨flip, cmp⟩ := globalFlip (compareBits b0 b)
    (fun k => decide (head13 e k = head13 e0 k)) matchCode
  have l0 := LastCoordinate.labels c.family i a e0 he0
  have l := LastCoordinate.labels c.family i a e he
  have sameLoc (j) : loc e j = loc e0 j := by
    cases j with
    | inl k => exact congrFun (l.1.trans l0.1.symm) k
    | inr k => exact congrFun (l.2.trans l0.2.symm) k
  have same (j) : (entries e j).2^2 = (entries e0 j).2^2 := by
    rw [ordinateSq c i a e he, ordinateSq c i a e0 he0, sameLoc]
  refine ⟨fun t => if flip then -r t else r t, ?_, ?_⟩
  · intro j hj
    rw [sameLoc]
    apply relative _ _ _ _ _ _ (same j) (orient j)
    cases j with
    | inl k =>
      have hk := cmp (Fin.castAdd 6 k)
      simp only [compareBits, head13, Fin.append_left] at hk
      exact hk
    | inr k =>
      cases k using Fin.lastCases with
      | last => exact (hj rfl).elim
      | cast k =>
        have hk := cmp (Fin.natAdd 7 k)
        simp only [compareBits, head13, Fin.append_right] at hk
        exact hk
  · rw [same, orient, sameLoc]
    split <;> split <;> simp

end InvariantForm

#print axioms InvariantForm.align
