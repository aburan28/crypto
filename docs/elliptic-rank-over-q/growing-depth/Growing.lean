import MixedDepth

namespace EllipticRank.Growing
open EllipticRank.Depth EllipticRank.MixedDepth Filter Topology
noncomputable section

/-- Ordered independent k-tuples, normalized by 2^(r*k). -/
def weight (r s k : ℕ) : ℝ :=
  ∏ i ∈ Finset.range k, max 0 ((2:ℝ)^s - 2^i) / 2^r

theorem nonneg (r s k : ℕ) : 0 ≤ weight r s k :=
  Finset.prod_nonneg fun _ _ => div_nonneg (le_max_left _ _) (by positivity)

theorem small {s k : ℕ} (r : ℕ) (h : s < k) : weight r s k = 0 := by
  apply Finset.prod_eq_zero (Finset.mem_range.mpr h)
  simp

theorem unitBound (s k : ℕ) : weight s s k ≤ 1 := by
  unfold weight
  apply Finset.prod_le_one₀
  · intro i _
    exact div_nonneg (le_max_left _ _) (by positivity)
  · intro i _
    rw [div_le_iff₀ (by positivity : 0 < (2:ℝ)^s),one_mul]
    exact max_le (by positivity) (sub_le_self _ (by positivity))

theorem compare {r s k : ℕ} (h : r ≤ s) : weight s s k ≤ weight r s k := by
  apply Finset.prod_le_prod₀
  · intro i _
    exact div_nonneg (le_max_left _ _) (by positivity)
  · intro i _
    exact div_le_div_of_nonneg_left (le_max_left _ _) (by positivity)
      (pow_le_pow_right₀ (by norm_num) h)

theorem lowerAux (r s k : ℕ) (h : r ≤ s) :
    1 - ((2:ℝ)^k - 1) / 2^r ≤ weight r s k := by
  induction k with
  | zero => simp [weight]
  | succ k ih =>
    have lo := nonneg r s k
    have hi := pow_le_pow_right₀ (by norm_num : (1:ℝ) ≤ 2) h
    have step : 1 - (2:ℝ)^k / 2^r ≤ max 0 ((2:ℝ)^s - 2^k) / 2^r := by
      rw [le_div_iff₀ (by positivity : 0 < (2:ℝ)^r),sub_mul,one_mul,
        div_mul_cancel₀ _ (by positivity)]
      exact le_trans (sub_le_sub hi (le_refl _)) (le_max_right _ _)
    have ep : 0 ≤ (2:ℝ)^k / 2^r := by positivity
    have eg : 0 ≤ ((2:ℝ)^k - 1) / 2^r :=
      div_nonneg (sub_nonneg.mpr (one_le_pow₀ (by norm_num))) (by positivity)
    rw [weight, Finset.prod_range_succ, ← weight, pow_succ]
    by_cases big : (2:ℝ)^k / 2^r ≤ 1
    · refine le_trans ?_ (mul_le_mul_of_nonneg_left step lo)
      refine le_trans ?_ (mul_le_mul_of_nonneg_right ih (sub_nonneg.mpr big))
      rw [show ((2:ℝ)^k * 2 - 1) / 2^r = ((2:ℝ)^k - 1) / 2^r + 2^k / 2^r by ring]
      nlinarith [mul_nonneg eg ep]
    · refine le_trans ?_ (mul_nonneg lo (div_nonneg (le_max_left _ _) (by positivity)))
      rw [show ((2:ℝ)^k * 2 - 1) / 2^r = ((2:ℝ)^k - 1) / 2^r + 2^k / 2^r by ring]
      linarith

theorem lower {r s : ℕ} (hr : 0 < r) (h : r ≤ s) :
    (1:ℝ)/2 ≤ weight r s (r-1) := by
  refine le_trans ?_ (lowerAux r s (r-1) h)
  obtain ⟨i,rfl⟩ := Nat.exists_eq_succ_of_ne_zero hr.ne'
  simp only [Nat.succ_sub_one,pow_succ]
  rw [le_sub_comm,div_le_iff₀ (by positivity : 0 < (2:ℝ)^i * 2)]
  linarith

/-- State i stands for dimension 2i. -/
structure Kernel where
  P : ℕ → ℕ → ℝ
  pos : ∀ i j, 0 ≤ P i j
  moment : ∀ i m : ℕ, 0 < m →
    ∑ j ∈ Finset.range (i+1), P i j * weight (2*m) (2*j) (2*m-1) =
      stay (2*m) * weight (2*i) (2*i) (2*m-1)

def tail (K : Kernel) (m : ℕ) : ℕ → ℕ → ℝ
  | 0, i => if m ≤ i then 1 else 0
  | n+1, i => ∑ j ∈ Finset.range (i+1), K.P i j * tail K m n j

theorem decay (K : Kernel) {m : ℕ} (hm : 0 < m) (n i : ℕ) :
    tail K m n i ≤ 2 * stay (2*m)^n * weight (2*m) (2*i) (2*m-1) := by
  induction n generalizing i with
  | zero =>
    simp only [tail,pow_zero,mul_one]
    split
    · have := lower (r:=2*m) (s:=2*i) (by omega) (by omega)
      linarith
    · exact mul_nonneg (by norm_num) (nonneg _ _ _)
  | succ n ih =>
    rw [tail]
    have e : 0 < stay (2*m) := by unfold stay; positivity
    calc
      _ ≤ ∑ j ∈ Finset.range (i+1), K.P i j *
          (2 * stay (2*m)^n * weight (2*m) (2*j) (2*m-1)) :=
        Finset.sum_le_sum (fun j _ => mul_le_mul_of_nonneg_left (ih j) (K.pos i j))
      _ = 2 * stay (2*m)^(n+1) * weight (2*i) (2*i) (2*m-1) := by
        simp_rw [mul_left_comm (K.P i _) (2 * stay (2*m)^n)]
        rw [← Finset.mul_sum,K.moment i m hm,pow_succ]
        ring
      _ ≤ _ := by
        apply mul_le_mul_of_nonneg_left _ (by positivity)
        by_cases h : m ≤ i
        · exact compare (by omega)
        · rw [small (2*i) (by omega : 2*i < 2*m-1)]
          exact nonneg _ _ _

theorem uniform (K : Kernel) {m : ℕ} (hm : 0 < m) (n i : ℕ) :
    tail K m (n+1) i ≤ 2 * stay (2*m)^(n+1) := by
  rw [tail]
  have e : 0 < stay (2*m) := by unfold stay; positivity
  calc
    _ ≤ ∑ j ∈ Finset.range (i+1), K.P i j *
        (2 * stay (2*m)^n * weight (2*m) (2*j) (2*m-1)) :=
      Finset.sum_le_sum (fun j _ => mul_le_mul_of_nonneg_left (decay K hm n j) (K.pos i j))
    _ = 2 * stay (2*m)^(n+1) * weight (2*i) (2*i) (2*m-1) := by
      simp_rw [mul_left_comm (K.P i _) (2 * stay (2*m)^n)]
      rw [← Finset.mul_sum,K.moment i m hm,pow_succ]
      ring
    _ ≤ _ := mul_le_of_le_one_right (by positivity) (unitBound _ _)

theorem limitTail (K : Kernel) {m : ℕ} (hm : 0 < m) (D : ℕ) {p : ℝ}
    (lim : Tendsto (tail K m (D+1)) atTop (𝓝 p)) :
    p ≤ 2 * stay (2*m)^(D+1) :=
  le_of_tendsto lim (Eventually.of_forall (uniform K hm D))

/-- Absolute error in counts, normalized by the population size. -/
def Accurate (δ p N x : ℝ) := |x - N*p| ≤ δ*N

theorem shellError {δ p A B x y : ℝ} (ha : Accurate δ p A x)
    (hb : Accurate δ p B y) (h : 3*A ≤ 2*B) (hd : 0 ≤ δ) :
    |(y-x) - (B-A)*p| ≤ 5*δ*(B-A) := by
  obtain ⟨al,au⟩ := abs_le.mp ha
  obtain ⟨bl,bu⟩ := abs_le.mp hb
  have e := mul_le_mul_of_nonneg_left h hd
  rw [abs_le]
  constructor <;> linarith

/-- x,y count a prescribed rank-zero profile. u,v count every
twist still at or above the threshold, regardless of rank. -/
theorem shell (K : Kernel) {m : ℕ} (hm : 0 < m) (D : ℕ)
    {p δ A B x y u v : ℝ}
    (lim : Tendsto (tail K m (D+1)) atTop (𝓝 p))
    (sizes : 3*A ≤ 2*B) (inc : A ≤ B)
    (hd : 0 ≤ δ) (budget : 100*δ ≤ stay (2*m)^(D+1))
    (xa : Accurate δ (2 * mass constant m D) A x)
    (yb : Accurate δ (2 * mass constant m D) B y)
    (ua : Accurate δ p A u) (vb : Accurate δ p B v) :
    (B-A) * (stay (2*m)^(D+1) / 18) ≤ y-x ∧
    v-u ≤ (B-A) * (3 * stay (2*m)^(D+1)) := by
  have hz := sub_nonneg.mpr inc
  have hl := mul_le_mul_of_nonneg_left (mass_lower drop_limit m D) hz
  have hu := mul_le_mul_of_nonneg_left (limitTail K hm D lim) hz
  have hc := mul_le_mul_of_nonneg_left budget hz
  have he := mul_nonneg hd hz
  have hlo := (abs_le.mp (shellError xa yb sizes hd)).1
  have hhi := (abs_le.mp (shellError ua vb sizes hd)).2
  constructor <;> linarith

theorem adaptive {k : ℕ} (I : Inputs k) {m D H : ℕ} {d : ℤ}
    (hd : d ∈ sample I m D H) (depth : ℤ → ℕ) (cap : depth d ≤ D) :
    I.rank d = 0 ∧ k ≤ I.sha3 d ∧ ∀ i ≤ depth d, I.R d i = 2*m := by
  obtain ⟨hr,hs,hp,_⟩ := joint I hd
  exact ⟨hr,hs,fun i hi => hp i (hi.trans cap)⟩

/-- Capped exponential moment written in terms of survival probabilities.
P i is the probability of surviving at least i+1 levels. -/
def capped (q : ℝ) (P : ℕ → ℝ) (N : ℕ) :=
  1 + ∑ i ∈ Finset.range N, (1-q) * (P i / q^(i+1))

theorem indicatorCap {q : ℝ} (hq : 0 < q) (t N : ℕ) :
    capped q (fun i => if i < t then 1 else 0) N = 1 / q^(min N t) := by
  induction N with
  | zero => simp [capped]
  | succ i ih =>
    unfold capped at *
    rw [Finset.sum_range_succ,← add_assoc,ih]
    dsimp only
    by_cases h : i < t
    · rw [ite_eq_left h,min_eq_left h.le,min_eq_left (by omega : i+1 ≤ t),pow_succ]
      field_simp
      ring
    · rw [ite_eq_right h,min_eq_right (by omega : t ≤ i),min_eq_right (by omega : t ≤ i+1)]
      simp

theorem critical {q : ℝ} (hq : 0 < q) (hq' : q ≤ 1)
    (P : ℕ → ℝ) (N : ℕ)
    (bounds : ∀ i < N, q^(i+1)/18 ≤ P i ∧ P i ≤ 3*q^(i+1)) :
    1 + N*((1-q)/18) ≤ capped q P N ∧ capped q P N ≤ 1 + N*(3*(1-q)) := by
  have step (i : ℕ) (hi : i ∈ Finset.range N) :
      (1-q)/18 ≤ (1-q)*(P i/q^(i+1)) ∧ (1-q)*(P i/q^(i+1)) ≤ 3*(1-q) := by
    obtain ⟨hl,hu⟩ := bounds i (Finset.mem_range.mp hi)
    have a : (1:ℝ)/18 ≤ P i / q^(i+1) := by
      rw [le_div_iff₀ (by positivity : 0 < q^(i+1))]
      linarith
    have b := (div_le_iff₀ (by positivity : 0 < q^(i+1))).mpr hu
    constructor
    · rw [show (1-q)/18 = (1-q)*(1/18) by ring]
      exact mul_le_mul_of_nonneg_left a (sub_nonneg.mpr hq')
    · rw [mul_comm 3]
      exact mul_le_mul_of_nonneg_left b (sub_nonneg.mpr hq')
  unfold capped
  constructor
  · apply add_le_add_right
    simpa using Finset.sum_le_sum (s:=Finset.range N) (fun i hi => (step i hi).1)
  · apply add_le_add_right
    simpa using Finset.sum_le_sum (s:=Finset.range N) (fun i hi => (step i hi).2)

end
end EllipticRank.Growing
