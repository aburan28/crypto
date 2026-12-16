import ECDLP.L80_Poly

namespace CounterFloor

/-- For each positive denominator the multiplicative constant is uniform
over input lengths. Different denominators may use different constants. -/
def Subexp (T : ℕ → ℕ) : Prop :=
  ∀ k : ℕ, 1 ≤ k → ∃ C : ℕ, ∀ n : ℕ, T n ≤ C * 2^(n/k)

namespace Subexp

variable {f g : ℕ → ℕ}

theorem add (hf : Subexp f) (hg : Subexp g) : Subexp (fun n => f n + g n) := by
  intro k hk
  obtain ⟨a,ha⟩ := hf k hk
  obtain ⟨b,hb⟩ := hg k hk
  refine ⟨a+b, fun n => ?_⟩
  rw [add_mul]
  exact Nat.add_le_add (ha n) (hb n)

/-- Doubling the denominator in each bound leaves room for both exponents. -/
theorem mul (hf : Subexp f) (hg : Subexp g) : Subexp (fun n => f n * g n) := by
  intro k hk
  obtain ⟨a,ha⟩ := hf (k*2) (by omega)
  obtain ⟨b,hb⟩ := hg (k*2) (by omega)
  refine ⟨a*b, fun n => ?_⟩
  refine (Nat.mul_le_mul (ha n) (hb n)).trans ?_
  rw [mul_mul_mul_comm, ← pow_add, ← two_mul, ← Nat.div_div_eq_div_mul]
  exact Nat.mul_le_mul_left _ (Nat.pow_le_pow_right Nat.zero_lt_two (Nat.mul_div_le _ _))

theorem fixed (c : ℕ) : Subexp (fun _ => c) := by
  intro k _
  exact ⟨c, fun _ => Nat.le_mul_of_pos_right c Nat.one_le_two_pow⟩

theorem pow (hf : Subexp f) (j : ℕ) : Subexp (fun n => (f n)^j) := by
  induction j with
  | zero => simpa only [pow_zero] using (fixed 1)
  | succ j ih => simpa only [pow_succ] using ih.mul hf

theorem ident : Subexp (fun n => n) := by
  intro k hk
  obtain ⟨c,hc⟩ := ECDLP.L80.poly_subexp 1 k hk
  refine ⟨c, fun n => ?_⟩
  have bound := hc n
  rw [pow_one] at bound
  exact (Nat.le_succ n).trans bound

end Subexp
end CounterFloor
#print axioms CounterFloor.Subexp.add
#print axioms CounterFloor.Subexp.mul
#print axioms CounterFloor.Subexp.fixed
#print axioms CounterFloor.Subexp.pow
#print axioms CounterFloor.Subexp.ident
