import Initial

namespace EllipticRank.Discrepancy
open Border Depth Growing Initial
noncomputable section

theorem largeStart (d : ℕ) : ∃ m, d+1 ≤ m ∧ 0 < law m := by
  by_contra! h
  have z : (fun j => law j * tail kernel (d+1) 0 j) = fun _ => 0 := by
    funext j
    rw [tail]
    split
    · rename_i hj
      rw [le_antisymm (h j hj) (lawPos j),zero_mul]
    · rw [mul_zero]
  have t := mixture (Nat.succ_pos d) 0
  rw [z] at t
  have e := t.unique hasSum_zero
  have a := (twoSided (Nat.succ_pos d) 0).1
  rw [e] at a
  exact (not_lt_of_ge a) (by unfold stay; positivity)

theorem upper (m j : ℕ) : kernel.P m j ≤ 1 := by
  have b : ∀ n (f : ℕ → ℝ), (∀ s, f s ≤ 1) → avg n f ≤ 1 := by
    intro n
    induction n with
    | zero => exact fun _ h => h 0
    | succ n ih =>
      intro f hf
      apply ih (step f)
      intro s
      unfold step
      apply (div_le_iff₀ (by positivity : (0:ℝ) < 2^s)).mpr
      have p : (1:ℝ) ≤ 2^s := one_le_pow₀ (by norm_num)
      linarith [hf (s+1),mul_le_mul_of_nonneg_left (hf (s-1)) (sub_nonneg.mpr p)]
  apply b (2*m) (hit j)
  intro s
  unfold hit
  split <;> norm_num

theorem down (j : ℕ) : 0 < kernel.P (j+1) j := by
  have a : ∀ n (f : ℕ → ℝ), (∀ k, 0 ≤ f k) → 0 < f n → 0 < avg n f := by
    intro n
    induction n with
    | zero => exact fun _ _ h => h
    | succ n ih =>
      intro f hf hn
      apply ih (step f)
      · intro k
        exact div_nonneg (add_nonneg (hf _) (mul_nonneg
          (sub_nonneg.mpr (one_le_pow₀ (by norm_num))) (hf _))) (by positivity)
      · exact div_pos (add_pos_of_pos_of_nonneg hn (mul_nonneg
          (sub_nonneg.mpr (one_le_pow₀ (by norm_num))) (hf _))) (by positivity)
  change 0 < avg (2*(j+1)) (hit j)
  rw [show 2*(j+1) = 2*j+1+1 by omega,avg]
  apply a
  · intro k
    have h (s) : 0 ≤ hit j s := by unfold hit; split <;> norm_num
    exact div_nonneg (add_nonneg (h _) (mul_nonneg
      (sub_nonneg.mpr (one_le_pow₀ (by norm_num))) (h _))) (by positivity)
  · have h : (1:ℝ) < 2^(2*j+1) := one_lt_pow₀ (by norm_num) (by omega)
    simp only [step,hit,Nat.add_sub_cancel,ite_true,show 2*j+1+1 ≠ 2*j by omega,ite_false]
    exact div_pos (by linarith) (by positivity)

def base (m : ℕ) := law m * ∏ j ∈ Finset.range m, kernel.P (j+1) j

theorem start (d : ℕ) : ∃ m, d+1 ≤ m ∧ 0 < base m ∧ base m ≤ 1 := by
  obtain ⟨m,hm,h⟩ := largeStart d
  refine ⟨m,hm,mul_pos h (Finset.prod_pos fun j _ => down j),?_⟩
  have p : law m ≤ 1 := le_of_tendsto (atomLimit m)
    (Filter.Eventually.of_forall fun i => upper i m)
  exact (mul_le_of_le_one_right h.le (Finset.prod_le_one₀
    (fun j _ => (down j).le) (fun j _ => upper _ _))).trans p

def weight (j : ℕ) := 2*j*(2*j-1)/2
abbrev Box (d L : ℕ) := Fin d → Fin (L+1)
def scale (d : ℕ) := ∑ j : Fin d, weight (j.val+2)
def cost {d L : ℕ} (x : Box d L) := ∑ j : Fin d, weight (j.val+2) * (x j).val

theorem fits {d L n : ℕ} (x : Box d L) (h : scale d * L ≤ n) : cost x ≤ n := by
  apply le_trans _ h
  unfold cost scale
  rw [Finset.sum_mul]
  exact Finset.sum_le_sum fun j _ => Nat.mul_le_mul_left _ (Nat.le_of_lt_succ (x j).isLt)

def path {d L : ℕ} (m n : ℕ) (x : Box d L) : ℝ :=
  base m * kernel.P 1 1 ^ (n+1-cost x) *
    ∏ j : Fin d, kernel.P (j.val+2) (j.val+2) ^ (x j).val

theorem delay (j : ℕ) : kernel.P j j = (1/2:ℝ)^weight j := diagonal (2*j)

theorem equalMass {d L n : ℕ} (m : ℕ) (x : Box d L) (h : scale d * L ≤ n) :
    path m n x = base m * (1/2:ℝ)^(n+1) := by
  have e : kernel.P 1 1 = 1/2 := by rw [delay]; norm_num [weight]
  unfold path
  simp only [e,delay,← pow_mul,Finset.prod_pow_eq_pow_sum]
  rw [mul_assoc,← pow_add]
  congr 2
  have b := fits x h
  unfold cost at *
  omega

-- Extra self-transitions at each positive half-rank.
def repeats {d L : ℕ} (n : ℕ) (x : Box d L) : ℕ → ℕ
  | 0 => 0
  | 1 => n+1-cost x
  | j+2 => if h : j < d then (x ⟨j,h⟩).val else 0

theorem distinct {d L : ℕ} (n : ℕ) :
    Function.Injective (repeats (d:=d) (L:=L) n) := by
  intro x y h
  funext j
  apply Fin.ext
  simpa only [repeats,dite_eq_left j.isLt] using congrFun h (j.val+2)

theorem rounding (c : ℕ) {p : ℝ} (h : p ≤ 1/2) : p ≤ |(c:ℝ)-p| := by
  cases c with
  | zero => simpa using neg_le_abs (-p)
  | succ c =>
    apply le_trans _ (le_abs_self _)
    push_cast
    linarith [Nat.cast_nonneg (α:=ℝ) c]

theorem obstruction (d : ℕ) :
    ∃ m, d+1 ≤ m ∧ 0 < base m ∧
    ∀ (n L N : ℕ), scale d * L ≤ n → 2^n ≤ 2*N → N ≤ 2^n →
    ∀ count : (ℕ → ℕ) → ℕ,
    ((L+1:ℝ)^d * base m / 4) ≤
      ∑ x : Box d L, |(count (repeats n x) : ℝ) - N * path m n x| := by
  obtain ⟨m,hm,p,q⟩ := start d
  refine ⟨m,hm,p,?_⟩
  intro n L N fitsN lo hi count
  have l : (2:ℝ)^n ≤ 2*N := by exact_mod_cast lo
  have u : (N:ℝ) ≤ 2^n := by exact_mod_cast hi
  have point (x : Box d L) :
      base m / 4 ≤ |(count (repeats n x) : ℝ) - N * path m n x| := by
    rw [equalMass m x fitsN,div_pow,one_pow,pow_succ]
    apply le_trans _ (rounding _ ?_)
    · field_simp
      nlinarith [mul_le_mul_of_nonneg_left l p.le]
    · field_simp
      nlinarith [mul_le_of_le_one_right (Nat.cast_nonneg N : (0:ℝ) ≤ N) q]
  have a := Finset.sum_le_sum (s:=Finset.univ) (fun x _ => point x)
  simpa [Box, Fintype.card_fun, div_eq_mul_inv, mul_assoc] using a

end
end EllipticRank.Discrepancy
