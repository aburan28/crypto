import ScaleLaw
import Normalized

noncomputable section
namespace CommonCurve
open WordEnergy WordEnergy.Family IntervalTarget LastCoordinate LiftMean

section
variable {F : Type} [Field F] [DecidableEq F] {A B u : F} {s : Finset F}
    [(primary A B).IsElliptic] [(primary (u^4*A) (u^6*B)).IsElliptic]

theorem one (hu : u ≠ 0) (b : Letter A B s u) :
    back A B u hu (point b) = normalized A B ((u^2)⁻¹) (signed u b) := by
  have ok := WordEnergy.Family.onCurve u hu b
  apply IntervalTarget.xyInj (backNe A B u hu _ (pointNe b)) (normalNe A B _ _ ok)
  rw [backXY, coord, normalXY _ _ _ _ ok]
  simp [signed, div_eq_mul_inv, mul_comm]

end

section
variable {p : ℕ} [Fact p.Prime] {A B u : ZMod p} {s : Finset (ZMod p)}
    [(primary A B).IsElliptic] [(primary (u^4*A) (u^6*B)).IsElliptic]

theorem totalBack (hu : u ≠ 0) (w : Word (Letter A B s u) 7) :
    back A B u hu (total w) = ∑ j, normalized A B ((u^2)⁻¹) (signed u (w j)) := by
  rw [IntervalTarget.total, List.sum_ofFn, map_sum]
  exact Finset.sum_congr rfl fun j _ => one hu (w j)

end

variable {p h : ℕ} [Fact p.Prime] {A B : ZMod p} [(primary A B).IsElliptic]
    (c : Inputs h A B)

/-- Lift a projected event back to any selected representative, decode both
words in its table and move the equality to the original curve. -/
theorem commonSums (i : Labels (interval p h)) (a : ZMod p) :
    ∀ e ∈ sample c.family i a,
      (∑ j, normalized A B a (e.2.1 j)) = ∑ j, normalized A B a (e.2.2 j) := by
  classical
  intro e he
  obtain ⟨⟨u,pair⟩,hp,rfl⟩ := Finset.mem_image.mp (Finset.mem_filter.mp he).1
  have hu : u ≠ 0 := (Finset.mem_erase.mp (Finset.mem_sigma.mp hp).1).1
  have ha : (u^2)⁻¹ = a := fixed c.family i a _ he
  subst a
  have evt : pair ∈ c.family.events u := (Finset.mem_filter.mp (Finset.mem_sigma.mp hp).2).1
  have coll := (Finset.mem_filter.mp evt).1
  obtain ⟨hwv, eq⟩ := Finset.mem_filter.mp coll
  obtain ⟨hw,hv⟩ := Finset.mem_product.mp hwv
  have := scaledElliptic A B u hu
  have sums := (c.outputIff hu hw hv).mp eq
  exact (totalBack hu pair.1).symm.trans
    ((congrArg (back A B u hu) sums).trans (totalBack hu pair.2))

/-- The sign on a projected letter only flips its ordinate. -/
def flipY {F : Type} [Field F] {s : Finset F} (t : s × F) : s × F :=
  (t.1, -t.2)

section
variable {F : Type} [Field F] {A B u : F} {s : Finset F}

theorem signMap (x : Letter A B s u) : signed u (opposite x) = flipY (signed u x) := by
  simp [signed, opposite, flipY, neg_div]

theorem reflect {n : ℕ} (hu : u ≠ 0) (w v : Word (Letter A B s u) n)
    (matchUp : paired flipY (signed u ∘ w) (signed u ∘ v)) : paired opposite w v := by
  obtain ⟨τ, hi, free, eq⟩ := matchUp
  have transport (i : Fin n ⊕ Fin n) :
      signed u (signs opposite w v i) = signs flipY (signed u ∘ w) (signed u ∘ v) i := by
    cases i with
    | inl j => rfl
    | inr j => exact signMap (v j)
  refine ⟨τ, hi, free, fun i => signedInj u hu ?_⟩
  rw [transport, signMap, transport]
  exact eq i

end

/-- Even if two scales share the same parameter, one representative
suffices to rule out a full sign pairing of the projected event. -/
theorem noMatching (i : Labels (interval p h)) (a : ZMod p) :
    ∀ e ∈ sample c.family i a, ¬paired flipY e.2.1 e.2.2 := by
  classical
  intro e he
  obtain ⟨⟨u,pair⟩,hp,rfl⟩ := Finset.mem_image.mp (Finset.mem_filter.mp he).1
  have hu : u ≠ 0 := (Finset.mem_erase.mp (Finset.mem_sigma.mp hp).1).1
  have evt : pair ∈ c.family.events u := (Finset.mem_filter.mp (Finset.mem_sigma.mp hp).2).1
  exact fun h => (Finset.mem_filter.mp evt).2 (reflect hu pair.1 pair.2 h)

end CommonCurve
#print axioms CommonCurve.one
#print axioms CommonCurve.totalBack
#print axioms CommonCurve.commonSums
#print axioms CommonCurve.signMap
#print axioms CommonCurve.reflect
#print axioms CommonCurve.noMatching
