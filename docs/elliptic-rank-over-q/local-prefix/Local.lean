import Border

namespace EllipticRank.Local
open EllipticRank.Border
noncomputable section

def q (b : ℕ) : ℝ := if b = 0 then 1/2 else 1/8
def weight (b j : ℕ) : ℝ := 2^j - 2^b
def tail (b : ℕ) : ℕ → ℕ → ℝ
  | 0, j => if b < j then 1 else 0
  | t+1, j => avg j (tail b t)

theorem mono (n : ℕ) (f g : ℕ → ℝ)
    (h : ∀ j ≤ n, j%2 = n%2 → f j ≤ g j) : avg n f ≤ avg n g := by
  induction n generalizing f g with
  | zero => exact h 0 le_rfl rfl
  | succ n ih =>
    apply ih
    intro j hj e
    unfold step
    apply div_le_div_of_nonneg_right _ (by positivity)
    apply add_le_add (h _ (by omega) (by omega))
    by_cases z : j = 0
    · simp [z]
    exact mul_le_mul_of_nonneg_left (h _ (by omega) (by omega))
      (sub_nonneg.mpr (one_le_pow₀ (by norm_num)))

theorem scale (n : ℕ) (a : ℝ) (f : ℕ → ℝ) :
    avg n (fun j => a * f j) = a * avg n f := by
  simpa using linear n (tuples 0) f 0 a

theorem first (b n : ℕ) : avg n (weight b) = 3 - 2 / 2^n - 2^b := by
  have h : weight b = fun j => tuples 1 j / 1 + (1 - 2^b) * tuples 0 j := by
    funext j
    simp [weight,tuples,poly]
  rw [h,linear,ones,moment]
  norm_num [tri,poly]
  field_simp
  ring

theorem contract (b n : ℕ) (e : n%2 = b) :
    avg n (weight b) ≤ q b * weight b n := by
  rw [first]
  have bound : ∀ k ≤ n, (2:ℝ)^k ≤ 2^n :=
    fun _ h => pow_le_pow_right₀ (by norm_num) h
  unfold q weight
  by_cases z : b = 0
  · rw [z]
    by_cases small : n ≤ 2
    · rcases show n = 0 ∨ n = 2 by omega with rfl | rfl <;> norm_num
    have h := bound 3 (by omega)
    norm_num at h ⊢
    linarith [show 0 ≤ 2/(2:ℝ)^n by positivity]
  · have hb : b = 1 := by omega
    rw [hb]
    by_cases small : n ≤ 3
    · rcases show n = 1 ∨ n = 3 by omega with rfl | rfl <;> norm_num
    have h := bound 4 (by omega)
    norm_num at h ⊢
    linarith [show 0 ≤ 2/(2:ℝ)^n by positivity]

theorem weighted (b t n : ℕ) (e : n%2 = b) :
    3 * 2^b * tail b t n ≤ q b ^ t * weight b n := by
  induction t generalizing n with
  | zero =>
    rw [tail,pow_zero,one_mul,weight]
    split
    · have h := pow_le_pow_right₀ (show (1:ℝ) ≤ 2 by norm_num)
        (show b+2 ≤ n by omega)
      rw [pow_add] at h
      linarith
    · rw [show n=b by omega]
      simp
  | succ t ih =>
    rw [tail,← scale]
    apply le_trans (mono n _ (fun j => q b ^ t * weight b j)
      (fun j _ hj => ih j (hj.trans e)))
    rw [scale,pow_succ,mul_assoc]
    exact mul_le_mul_of_nonneg_left (contract b n e)
      (pow_nonneg (by unfold q; split <;> norm_num) _)

theorem uniform (b t n : ℕ) (e : n%2 = b) :
    tail b (t+1) n ≤ 4/3 * q b ^ (t+1) := by
  have h := mono n (fun j => 3 * 2^b * tail b t j) (fun j => q b ^ t * weight b j)
    (fun j _ hj => weighted b t j (hj.trans e))
  rw [scale,scale,first] at h
  have aux : q b ^ t * (3 - 2 / 2^n - 2^b) ≤ q b ^ t * (3 - 2^b) :=
    mul_le_mul_of_nonneg_left (by linarith [show 0 ≤ 2/(2:ℝ)^n by positivity])
      (pow_nonneg (by unfold q; split <;> norm_num) _)
  have hh := h.trans aux
  rw [tail,pow_succ]
  rcases show b = 0 ∨ b = 1 by omega with rfl | rfl <;> norm_num [q] at hh ⊢ <;> linarith

theorem sharp (t : ℕ) :
    tail 0 t 0 = 0 ∧ tail 1 t 1 = 0 ∧
    tail 0 t 2 = q 0 ^ t ∧ tail 1 t 3 = q 1 ^ t := by
  induction t with
  | zero => norm_num [tail]
  | succ t ih =>
    obtain ⟨a,b,c,d⟩ := ih
    norm_num [tail,avg,step,a,b,c,d,pow_succ,q] at *
    constructor <;> ring

theorem conditional (b t n : ℕ) (e : n%2 = b) {A C P δ : ℝ}
    (ha : 0 < A) (hp : 0 ≤ P) (hd : 0 ≤ δ)
    (den : P ≤ A + δ) (num : C ≤ P * tail b (t+1) n + δ) :
    C / A ≤ 4/3 * q b ^ (t+1) + 2*δ/A := by
  let u := 4/3 * q b ^ (t+1)
  have hu : 0 ≤ u := by unfold u q; split <;> positivity
  have small : u ≤ 1 := by
    have hq : q b ≤ 1/2 := by unfold q; split <;> norm_num
    have h := pow_le_pow_of_le_one (show 0 ≤ q b by unfold q; split <;> norm_num)
      (show q b ≤ 1 by linarith) (show 1 ≤ t+1 by omega)
    rw [pow_one] at h
    unfold u
    linarith
  apply (div_le_iff₀ ha).mpr
  rw [add_mul,div_mul_cancel₀ _ ha.ne']
  have h1 : C ≤ P * u + δ :=
    num.trans (add_le_add (mul_le_mul_of_nonneg_left (uniform b t n e) hp) le_rfl)
  change C ≤ u * A + 2*δ
  nlinarith [mul_le_mul_of_nonneg_right den hu,mul_le_mul_of_nonneg_left small hd]

end
end EllipticRank.Local
