import Growing
import Mathlib.Analysis.SpecificLimits.Basic

namespace EllipticRank.Border
open EllipticRank.Growing EllipticRank.Depth
noncomputable section

def step (f : ℕ → ℝ) (j : ℕ) : ℝ :=
  (f (j+1) + (2^j-1) * f (j-1)) / 2^j

def avg : ℕ → (ℕ → ℝ) → ℝ
  | 0, f => f 0
  | n+1, f => avg n (step f)

def poly (k : ℕ) (x : ℝ) := ∏ i ∈ Finset.range k, (x - 2^i)

def tuples (k j : ℕ) := poly k (2^j)

theorem next (k : ℕ) (x : ℝ) : poly (k+1) x = poly k x * (x-2^k) := by
  simp only [poly,Finset.prod_range_succ]

theorem shift (k : ℕ) (x : ℝ) : poly (k+1) (2*x) = (2*x-1) * 2^k * poly k x := by
  induction k with
  | zero => simp [poly]
  | succ k ih =>
    rw [next (k+1),ih,next k x,pow_succ]
    ring

theorem stepTuple (k j : ℕ) :
    step (tuples (k+1)) j =
      tuples (k+1) j / 2^(k+1) + (2^(k+1)-1)*tuples k j := by
  have down : ((2:ℝ)^j-1)*tuples (k+1) (j-1) = tuples (k+2) j / 2^(k+1) := by
    cases j with
    | zero => simp [tuples,show poly (k+2) 1 = 0 by
        unfold poly
        exact Finset.prod_eq_zero (Finset.mem_range.mpr (show 0 < k+2 by omega)) (by simp)]
    | succ j =>
      unfold tuples
      rw [Nat.add_sub_cancel,pow_succ' (2:ℝ) j,shift (k+1)]
      field_simp
  have up : tuples (k+1) (j+1) = (2*2^j-1) * 2^k * tuples k j := by
    unfold tuples
    rw [pow_succ' (2:ℝ) j,shift]
  rw [step,up,down]
  unfold tuples
  rw [next (k+1),next k,pow_succ]
  field_simp
  ring

theorem linear (n : ℕ) (f g : ℕ → ℝ) (a b : ℝ) :
    avg n (fun j => f j / a + b * g j) = avg n f / a + b * avg n g := by
  induction n generalizing f g with
  | zero => rfl
  | succ n ih =>
    simp only [avg]
    have e : step (fun j => f j / a + b * g j) =
        fun j => step f j / a + b * step g j := by
      funext j
      unfold step
      ring
    rw [e,ih]

theorem ones (n : ℕ) : avg n (tuples 0) = 1 := by
  have e : step (tuples 0) = tuples 0 := by
    funext j
    simp [step,tuples,poly]
  induction n with
  | zero => simp [avg,tuples,poly]
  | succ n ih => rw [avg,e,ih]

def tri (k : ℕ) := k*(k+1)/2

theorem triNext (k : ℕ) : tri (k+1) = tri k + (k+1) := by
  unfold tri
  rw [show (k+1)*(k+1+1) = k*(k+1)+2*(k+1) by ring]
  omega

theorem moment (n k : ℕ) :
    avg n (tuples k) = 2^tri k * poly k (2^n) / (2^n)^k := by
  induction n generalizing k with
  | zero =>
    cases k with
    | zero => simp [avg,tuples,poly,tri]
    | succ k =>
      have e : poly (k+1) 1 = 0 := by
        unfold poly
        exact Finset.prod_eq_zero (Finset.mem_range.mpr (Nat.succ_pos k)) (by simp)
      simp [avg,tuples,e]
  | succ n ih =>
    cases k with
    | zero => simp [ones,poly,tri]
    | succ k =>
      have e := funext (stepTuple k)
      rw [avg,e,linear,ih,ih,pow_succ' (2:ℝ) n,shift k,next k,triNext,
        pow_add (2:ℝ) (tri k),mul_pow,pow_succ (2^n:ℝ),pow_succ (2:ℝ) k]
      field_simp
      ring

theorem positive (n : ℕ) (f : ℕ → ℝ) (h : ∀ j, 0 ≤ f j) : 0 ≤ avg n f := by
  induction n generalizing f with
  | zero => exact h 0
  | succ n ih =>
    apply ih
    intro j
    exact div_nonneg (add_nonneg (h _) (mul_nonneg
      (sub_nonneg.mpr (one_le_pow₀ (by norm_num))) (h _))) (by positivity)

theorem agree (n : ℕ) (f g : ℕ → ℝ)
    (h : ∀ j ≤ n, j%2 = n%2 → f j = g j) : avg n f = avg n g := by
  induction n generalizing f g with
  | zero => exact h 0 le_rfl rfl
  | succ n ih =>
    apply ih
    intro j le par
    unfold step
    rw [h (j+1) (by omega) (by omega)]
    by_cases z : j=0
    · simp [z]
    · rw [h (j-1) (by omega) (by omega)]

theorem weighted (n : ℕ) (S : Finset ℕ) (f : ℕ → ℕ → ℝ) (w : ℕ → ℝ) :
    avg n (fun j => ∑ i ∈ S, f i j * w i) = ∑ i ∈ S, avg n (f i) * w i := by
  induction n generalizing f with
  | zero => rfl
  | succ n ih =>
    have e : step (fun j => ∑ i ∈ S, f i j * w i) =
        fun j => ∑ i ∈ S, step (f i) j * w i := by
      funext j
      simp only [step,Finset.mul_sum,← Finset.sum_add_distrib]
      rw [div_eq_mul_inv,Finset.sum_mul]
      apply Finset.sum_congr rfl
      intro i _
      ring
    simp only [avg]
    rw [e,ih (fun i => step (f i))]

def hit (j s : ℕ) : ℝ := if s=2*j then 1 else 0
def P (i j : ℕ) := avg (2*i) (hit j)

theorem spectrum (i : ℕ) (f : ℕ → ℝ) :
    ∑ j ∈ Finset.range (i+1), P i j * f (2*j) = avg (2*i) f := by
  unfold P
  rw [← weighted (2*i) _ hit (fun j => f (2*j))]
  apply agree
  intro s hs par
  rw [Finset.sum_eq_single_of_mem (s/2) (Finset.mem_range.mpr (by omega))]
  · simp only [hit,show 2*(s/2)=s by omega,ite_true,one_mul]
  · intro j _ hj
    simp [hit,show s ≠ 2*j by omega]

theorem weightPoly (r j k : ℕ) :
    weight r j k = tuples k j / (2^r)^k := by
  by_cases h : j < k
  · rw [small r h]
    have e : tuples k j = 0 := by
      unfold tuples poly
      exact Finset.prod_eq_zero (Finset.mem_range.mpr h) (by simp)
    rw [e,zero_div]
  · unfold weight tuples poly
    rw [Finset.prod_div_distrib,Finset.prod_const,Finset.card_range]
    congr 1
    apply Finset.prod_congr rfl
    intro i hi
    have le : i ≤ j := by have := Finset.mem_range.mp hi; omega
    exact max_eq_right (sub_nonneg.mpr (pow_le_pow_right₀ (by norm_num) le))

theorem normalized (s k : ℕ) :
    avg s (fun j => weight (k+1) j k) =
    stay (k+1) * weight s s k := by
  simp only [weightPoly]
  have e := linear s (tuples k) (tuples 0) (((2:ℝ)^(k+1))^k) 0
  simp only [zero_mul,add_zero] at e
  rw [e,moment]
  unfold tuples stay
  rw [Nat.add_sub_cancel, Nat.mul_comm (k+1) k, ← pow_mul (2:ℝ) (k+1) k]
  have ht : (k+1)*k = tri k + tri k := by
    have he : 2 ∣ k*(k+1) := by
      rcases Nat.even_or_odd k with h|h
      · exact dvd_mul_of_dvd_left (even_iff_two_dvd.mp h) _
      · exact dvd_mul_of_dvd_right (even_iff_two_dvd.mp (Odd.add_one h)) _
    unfold tri
    rw [Nat.mul_comm (k+1) k]
    omega
  rw [ht,pow_add]
  change _ = (1/2:ℝ)^tri k * _
  rw [div_pow,one_pow]
  field_simp

theorem fullMoment (i m : ℕ) (hm : 0 < m) :
    ∑ j ∈ Finset.range (i+1), P i j * weight (2*m) (2*j) (2*m-1) =
      stay (2*m) * weight (2*i) (2*i) (2*m-1) := by
  rw [spectrum i (fun j => weight (2*m) j (2*m-1))]
  simpa only [Nat.sub_add_cancel (show 1 ≤ 2*m by omega)] using normalized (2*i) (2*m-1)

def kernel : Kernel where
  P := P
  pos i j := positive (2*i) (hit j) (by intro s; unfold hit; split <;> norm_num)
  moment := fullMoment

theorem bound {m : ℕ} (hm : 0 < m) (n i : ℕ) :
    tail kernel m (n+1) i ≤ 2 * stay (2*m)^(n+1) :=
  uniform kernel hm n i

open Filter Topology

theorem stepOrder (f : ℕ → ℝ) (h : ∀ j, f j ≤ f (j+2)) (j : ℕ) :
    step f j ≤ step f (j+2) := by
  apply le_trans (b := f (j+1))
  · by_cases z : j=0
    · simp [z,step]
    have a : f (j-1) ≤ f (j+1) := by
      simpa only [show j-1+2=j+1 by omega] using h (j-1)
    unfold step
    rw [div_le_iff₀ (by positivity : 0 < (2:ℝ)^j)]
    have b := mul_le_mul_of_nonneg_left a (sub_nonneg.mpr
      (one_le_pow₀ (by norm_num : (1:ℝ) ≤ 2) (n:=j)))
    linarith
  · unfold step
    rw [le_div_iff₀ (by positivity : 0 < (2:ℝ)^(j+2)),show j+2-1=j+1 by omega]
    linarith [h (j+1)]

theorem avgOrder (n : ℕ) (f : ℕ → ℝ) (h : ∀ j, f j ≤ f (j+2)) :
    avg n f ≤ avg (n+2) f := by
  induction n generalizing f with
  | zero =>
    norm_num [avg,step]
    linarith [h 0]
  | succ n ih => exact ih (step f) (stepOrder f h)

theorem tails (m n i : ℕ) :
    tail kernel m (n+1) i = avg (2*i) (fun j => tail kernel m n (j/2)) := by
  rw [← spectrum i]
  simp only [tail,kernel,Nat.mul_div_cancel_left _ (by decide : 0 < 2)]

theorem monotone (m n : ℕ) : Monotone (tail kernel m n) := by
  induction n with
  | zero =>
    intro i j hij
    simp only [tail]
    split_ifs <;> first | omega | norm_num
  | succ n ih =>
    apply monotone_nat_of_le_succ
    intro i
    rw [tails,tails,Nat.mul_succ]
    exact avgOrder _ _ (fun j => ih (by omega))

def probability (m n : ℕ) : ℝ := ⨆ i, tail kernel m (n+1) i

theorem convergence {m : ℕ} (hm : 0 < m) (n : ℕ) :
    Tendsto (tail kernel m (n+1)) atTop (𝓝 (probability m n)) := by
  apply tendsto_atTop_ciSup (monotone m (n+1))
  refine ⟨2 * stay (2*m)^(n+1), ?_⟩
  rintro _ ⟨i,rfl⟩
  exact bound hm n i

theorem limitingBound {m : ℕ} (hm : 0 < m) (n : ℕ) :
    probability m n ≤ 2 * stay (2*m)^(n+1) :=
  limitTail kernel hm n (convergence hm n)

def top (n j : ℕ) : ℝ := if j=n then 1 else 0

theorem diagonal (n : ℕ) : avg n (top n) = stay n := by
  induction n with
  | zero => norm_num [avg,top,stay]
  | succ n ih =>
    rw [avg]
    have e : avg n (step (top (n+1))) = avg n (fun j => top n j / 2^n) := by
      apply agree
      intro j hj _
      by_cases eq : j=n
      · subst j
        simp [step,top,show n-1 ≠ n+1 by omega]
      · simp [step,top,eq,show j-1 ≠ n+1 by omega]
    have lin := linear n (top n) (tuples 0) (2^n) 0
    simp only [zero_mul,add_zero] at lin
    rw [e,lin,ih]
    have exp : (n+1)*(n+1-1)/2 = n*(n-1)/2+n := by
      cases n with
      | zero => rfl
      | succ n =>
        simp only [Nat.add_sub_cancel]
        rw [show (n+1+1)*(n+1) = (n+1)*n + 2*(n+1) by ring]
        omega
    unfold stay
    rw [exp,pow_add,div_pow (1:ℝ) 2 n,one_pow,div_eq_mul_one_div]

theorem tailPos (m n i : ℕ) : 0 ≤ tail kernel m n i := by
  induction n generalizing i with
  | zero => simp only [tail]; split <;> norm_num
  | succ n ih =>
    rw [tail]
    exact Finset.sum_nonneg (fun j _ => mul_nonneg (kernel.pos i j) (ih j))

theorem survive (m n : ℕ) : stay (2*m)^n ≤ tail kernel m n m := by
  induction n with
  | zero => simp [tail]
  | succ n ih =>
    have diag : kernel.P m m = stay (2*m) := diagonal (2*m)
    have part := Finset.single_le_sum
      (f:=fun j => kernel.P m j * tail kernel m n j)
      (fun j _ => mul_nonneg (kernel.pos m j) (tailPos m n j))
      (Finset.mem_range.mpr (Nat.lt_succ_self m))
    rw [tail,pow_succ']
    refine le_trans ?_ part
    rw [diag]
    exact mul_le_mul_of_nonneg_left ih (by unfold stay; positivity)

theorem twoSided {m : ℕ} (hm : 0 < m) (n : ℕ) :
    stay (2*m)^(n+1) ≤ probability m n ∧ probability m n ≤ 2 * stay (2*m)^(n+1) := by
  refine ⟨ge_of_tendsto (convergence hm n) ?_,limitingBound hm n⟩
  filter_upwards [eventually_ge_atTop m] with i hi
  exact (survive m (n+1)).trans (monotone m (n+1) hi)

theorem permanent {p : ℝ} (hp : 0 ≤ p) (h : ∀ n, p ≤ probability 1 n) : p = 0 := by
  have lim : Tendsto (fun n : ℕ => (1/2:ℝ)^n) atTop (𝓝 0) :=
    tendsto_pow_atTop_nhds_zero_of_lt_one (by norm_num) (by norm_num)
  refine le_antisymm (ge_of_tendsto lim (Eventually.of_forall fun n => ?_)) hp
  have e := (h n).trans (limitingBound (m:=1) (by decide) n)
  rw [show stay (2*1) = (1/2:ℝ) by norm_num [stay],pow_succ] at e
  linarith

theorem shellRank {m : ℕ} (hm : 0 < m) (D : ℕ)
    {δ A B x y : ℝ} (sizes : 3*A ≤ 2*B) (inc : A ≤ B)
    (hd : 0 ≤ δ) (budget : 100*δ ≤ stay (2*m)^(D+1))
    (xa : Accurate δ (probability m D) A x)
    (yb : Accurate δ (probability m D) B y) :
    19/20 * (B-A) * stay (2*m)^(D+1) ≤ y-x ∧
    y-x ≤ 41/20 * (B-A) * stay (2*m)^(D+1) := by
  obtain ⟨hl,hu⟩ := twoSided hm D
  have hz := sub_nonneg.mpr inc
  have lo := mul_le_mul_of_nonneg_left hl hz
  have hi := mul_le_mul_of_nonneg_left hu hz
  have hc := mul_le_mul_of_nonneg_left budget hz
  obtain ⟨el,eu⟩ := abs_le.mp (shellError xa yb sizes hd)
  constructor <;> linarith

theorem share {A B δ q good bad : ℝ} (sizes : 3*A ≤ 2*B)
    (inc : A ≤ B) (hd : 0 ≤ δ) (budget : 100*δ ≤ q)
    (lowerGood : 19/20 * (B-A) * q ≤ good) (rare : bad ≤ B*δ) :
    95*(good+bad) ≤ 98*good := by
  have a := mul_le_mul_of_nonneg_right sizes hd
  have b := mul_le_mul_of_nonneg_left budget (sub_nonneg.mpr inc)
  linarith

end
end EllipticRank.Border
