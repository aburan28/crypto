import Lottery
import Families

noncomputable section
namespace SetupBits
open WordEnergy WordEnergy.Family LiftMean SetupCost
open Population (weight)

def weights {h : ℚ} (es : List (IntervalEnergy.Model h)) (i : Fin es.length) : ℚ :=
  (es.get i).w

theorem total {h : ℚ} (es : List (IntervalEnergy.Model h)) :
    (∑ i, weights es i) = weight es := by
  rw [← List.sum_ofFn]
  have he := congrArg (List.map IntervalEnergy.Model.w) (List.ofFn_get es)
  rw [List.map_ofFn] at he
  exact congrArg List.sum he

theorem sharp : 12 * allowance (2^61 - 2) =
    756 + 1464/((2:ℚ)^61-2) ∧ 12 * allowance (2^61 - 2) < 757 := by
  unfold allowance span
  rw [width61]
  decide +kernel

theorem budget {N : ℕ} {α : ℚ} (pos : 0 < N) (factor : 1 / α ≤ 12) :
    allowance N / α ≤ 12 * (2 * (width N : ℚ) + 2) ∧
    (N = 2^61 - 2 → allowance N / α < 757) := by
  obtain ⟨nn,b⟩ := allowanceBound pos
  have first : allowance N / α ≤ 12 * allowance N := by
    simpa only [div_mul_eq_mul_div, one_mul] using mul_le_mul_of_nonneg_right factor nn
  exact ⟨first.trans (by linarith),fun h => first.trans_lt (h ▸ sharp.2)⟩

/-- Sampling requires only the mass bound and caps. The extra splitting
condition for subsequent online work does not enter this statement. -/
theorem sample {F : Type*} [Field F] [Fintype F] [DecidableEq F]
    {A B : F} [(primary A B).IsElliptic] {s : Finset F} {z : ℚ}
    (d : Family A B s z (Target A B)) (p : Rates (s.card : ℚ))
    (hz : z = 0 ∨ z = 1) (h₁ : hasse (primary A B)) (h₂ : hasse (secondary A B)) :
    ∃ a : Flow.Setup, Prepared p (groupSize A B) z d.es a ∧
      Law (weights d.es) (IntervalClip.W s.card z) (weight d.es) a.accept.val ∧
      1 / a.accept.val ≤ 12 ∧
      allowance d.es.length / a.accept.val ≤ 12*(2*(width d.es.length : ℚ)+2) ∧
      (Fintype.card F = 2^61-1 → allowance d.es.length / a.accept.val < 757) := by
  obtain ⟨a,data⟩ := construct d h₁ h₂ p hz
  have hw := (FirstMoment.weightFloor d.wide d.zero.1 d.zero.2).1
  have hn : 0 < d.es.length := by
    rw [d.len]
    have hh := d.large
    omega
  have conn := data.accept
  unfold capacityWeight at conn
  have cap (i : Fin d.es.length) :
      0 ≤ weights d.es i ∧ weights d.es i ≤ IntervalClip.W s.card z :=
    ⟨(d.es.get i).hw, d.cap _ (List.get_mem _ _)⟩
  have law := lottery hn hw (total d.es) cap a.accept.pos a.accept.le conn
  have tests : 1 / a.accept.val ≤ 12 := by
    have lower := d.mass h₁ h₂
    change _ ≤ 12 * weight d.es at lower
    rw [← conn] at lower
    have hpos := mul_pos (show (0:ℚ) < d.es.length by exact_mod_cast hn) hw
    apply (div_le_iff₀ a.accept.pos).mpr
    apply le_of_mul_le_mul_right _ hpos
    linarith
  obtain ⟨bound,fixture⟩ := budget hn tests
  refine ⟨a,data,law,tests,bound,fun q => fixture ?_⟩
  rw [d.len,q]
  rfl

end SetupBits
#print axioms SetupBits.sharp
#print axioms SetupBits.sample
