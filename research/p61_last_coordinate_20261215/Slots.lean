import Bound
import Prefix
import Signs
import Compare
import Jets

noncomputable section
namespace LastCoordinate
open WordEnergy WordEnergy.Family LiftMean Polynomial
variable {F β G : Type*} [Field F] [Fintype F] [DecidableEq F] [DecidableEq β]
    {A B : F} {s : Finset F} {z : ℚ} (d : Family A B s z β)
    (i : Labels s) (a : F)

/-- Every prefix coordinate is one of the two signed reference values. -/
theorem sameSquares (e₀ : Event s) (h₀ : e₀ ∈ sample d i a) :
    ∀ e ∈ sample d i a, ∀ j, head13 e j = head13 e₀ j ∨ head13 e j = -head13 e₀ j := by
  intro e he
  have q := squares d i a e he
  have r := squares d i a e₀ h₀
  refine Fin.addCases (m := 7) (n := 6) ?_ ?_
  · intro j
    simp only [head13, Fin.append_left]
    exact sq_eq_sq_iff_eq_or_eq_neg.mp ((q.1 j).trans (r.1 j).symm)
  · intro j
    simp only [head13, Fin.append_right]
    apply sq_eq_sq_iff_eq_or_eq_neg.mp
    rw [neg_sq, neg_sq]
    exact (q.2 _).trans (r.2 _).symm

omit [Fintype F] [DecidableEq F] in
/-- At an actual sample the leaf square root extends to arbitrary precision. -/
theorem leaf (t y : F) (root : y^2 = cubic A B (a*t)) (n : ℕ)
    (odd : ringChar F ≠ 2) (noRoot : ∀ x, cubic A B x ≠ 0) :
    ∃ r : F[X], r.eval a = y ∧ (X - C a)^n ∣
      ((X*C t)^3 + C A*(X*C t) + C B) - r^2 := by
  have hy : y ≠ 0 := by
    intro h
    apply noRoot (a*t)
    rw [← root, h, zero_pow (by decide : (2 : ℕ) ≠ 0)]
  apply liftRoot
  · simpa [cubic, mul_comm t a] using root.symm
  · intro eq
    have hn : -y = y := (neg_eq_iff_add_eq_zero.mpr (by rw [← two_mul, eq]))
    exact hy ((Ring.eq_self_iff_eq_zero_of_char_ne_two odd).mp hn)

variable [AddCommGroup G]

def expansionAt (m : ℕ) (a : F) (P : Polynomial (F[X])) (u v : Fin m → F[X]) : Prop :=
  ∀ j, (X - C a)^m ∣ P.coeff j - (∏ j, line (u j) (v j)).coeff j

/-- The remaining input concerns an actual prefix form, the group interpretation
and its local factors. A reference event fixes signs separately in each fiber. -/
structure Splitting (f : Prefix F) (g : s × F → G) where
  reference : Event s
  present : reference ∈ sample d i a
  faithful : ∀ e ∈ sample d i a, ∀ e' ∈ sample d i a,
    g (e.2.2 (Fin.last 6)) = g (e'.2.2 (Fin.last 6)) → e.2.2 (Fin.last 6) = e'.2.2 (Fin.last 6)
  sums : ∀ e ∈ sample d i a, (∑ j, g (e.2.1 j)) = ∑ j, g (e.2.2 j)
  u : Fin 4096 → F[X]
  v : Fin 4096 → F[X]
  expansion : expansionAt 4096 a (shift (i.2 (Fin.last 6) : F) f.entries) u v
  permanent : Finset (Fin 4096)
  count : permanent.card = f.k (i.2 (Fin.last 6) : F)
  zero : ∀ j ∈ permanent, u j = 0
  hits : ∀ e ∈ sample d i a, (u (tag head13 (head13 reference) e).1).eval a = 0
  fresh : ∀ e ∈ sample d i a, (tag head13 (head13 reference) e).1 ∉ permanent

def chart (f : Prefix F) (g : s × F → G) (c : Splitting d i a f g) :
    Chart 4096 (shift (i.2 (Fin.last 6) : F) f.entries) a (sample d i a) where
  u := c.u
  v := c.v
  splitAt := c.expansion
  fixed := c.permanent
  count := c.count
  stays := c.zero
  tag := tag head13 (head13 c.reference)
  hits := c.hits
  fresh := c.fresh
  unique := tag_injOn _ _ _ (sameSquares d i a c.reference c.present)
    (head_inj _ i a g c.faithful (fixed d i a) (labels d i a) c.sums)

end LastCoordinate

#print axioms LastCoordinate.leaf
#print axioms LastCoordinate.chart
