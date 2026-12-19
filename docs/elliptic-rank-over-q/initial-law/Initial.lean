import Forms
import Mathlib.Topology.Algebra.InfiniteSum.ENNReal

namespace EllipticRank.Initial
open Border Growing Filter Topology
noncomputable section

def Test (f : ℕ → ℝ) := ∀ j, 0 ≤ f j ∧ f j ≤ 1
def mean (f : ℕ → ℝ) (i : ℕ) := avg (2*i) (fun s => f (s/2))
def rate (i : ℕ) := (2/3:ℝ) * (1/4:ℝ)^i

theorem rows (f : ℕ → ℝ) (i : ℕ) :
    mean f i = ∑ j ∈ Finset.range (i+1), kernel.P i j * f j := by
  unfold mean
  rw [← spectrum]
  simp only [kernel,Nat.mul_div_cancel_left _ (by decide : 0 < 2)]

theorem first (i : ℕ) : avg (2*i) (tuples 1) = 2 - 3*rate i := by
  rw [moment]
  simp only [poly,Finset.prod_range_one,pow_zero,pow_one,tri]
  norm_num [rate,pow_mul,div_pow]
  field_simp

theorem tilted {f : ℕ → ℝ} (hf : Test f) (a : ℝ) (ha : -3 ≤ a) (hb : a ≤ 3) :
    Monotone (fun i => 2 - 3*rate i + a*mean f i) := by
  apply monotone_nat_of_le_succ
  intro i
  have h (s : ℕ) :
      tuples 1 s / 1 + a*f (s/2) ≤ tuples 1 (s+2) / 1 + a*f ((s+2)/2) := by
    simp only [tuples,poly,Finset.prod_range_one,pow_zero,div_one,pow_add]
    obtain ⟨x,y⟩ := hf (s/2)
    obtain ⟨u,v⟩ := hf ((s+2)/2)
    have b : (1:ℝ) ≤ 2^s := one_le_pow₀ (by norm_num)
    rcases le_total 0 a with p|p
    · nlinarith [mul_nonneg p u,mul_le_of_le_one_right p y]
    · nlinarith [mul_nonpos_of_nonpos_of_nonneg p x,mul_nonpos_of_nonpos_of_nonneg p (sub_nonneg.mpr v)]
  have t := avgOrder (2*i) (fun s => tuples 1 s / 1 + a*f (s/2)) h
  rw [← Nat.mul_succ] at t
  simp only [linear _ (tuples 1) (fun s => f (s/2)) 1 a,first] at t
  simp only [div_one] at t
  exact t

theorem budget {f : ℕ → ℝ} (hf : Test f) {i j : ℕ} (h : i ≤ j) :
    dist (mean f i) (mean f j) ≤ rate i - rate j := by
  rw [Real.dist_eq,abs_le]
  have plus := tilted hf 3 (by norm_num) le_rfl h
  have minus := tilted hf (-3) le_rfl (by norm_num) h
  constructor <;> linarith

theorem vanishes : Tendsto rate atTop (𝓝 0) := by
  have h := tendsto_pow_atTop_nhds_zero_of_lt_one (by norm_num : (0:ℝ) ≤ 1/4)
    (by norm_num : (1:ℝ)/4 < 1)
  unfold rate
  simpa only [mul_zero] using h.const_mul (2/3:ℝ)

def limit (f : ℕ → ℝ) := limUnder atTop (mean f)

theorem converges {f : ℕ → ℝ} (hf : Test f) :
    Tendsto (mean f) atTop (𝓝 (limit f)) := by
  have c : CauchySeq (mean f) := cauchySeq_of_le_tendsto_0' rate (fun i j h =>
    (budget hf h).trans (sub_le_self _ (by unfold rate; positivity))) vanishes
  obtain ⟨x,hx⟩ := cauchySeq_tendsto_of_complete c
  unfold limit
  rw [hx.limUnder_eq]
  exact hx

theorem error {f : ℕ → ℝ} (hf : Test f) (i : ℕ) :
    dist (mean f i) (limit f) ≤ rate i := by
  apply le_of_tendsto (tendsto_const_nhds.dist (converges hf))
  filter_upwards [eventually_ge_atTop i] with j hj
  exact (budget hf hj).trans (sub_le_self _ (by unfold rate; positivity))

def atom (j k : ℕ) : ℝ := if k=j then 1 else 0
def law (j : ℕ) := limit (atom j)

theorem atomLimit (j : ℕ) : Tendsto (fun i => kernel.P i j) atTop (𝓝 (law j)) := by
  have e : (fun i => kernel.P i j) = mean (atom j) := by
    funext i
    change avg (2*i) (hit j) = _
    apply agree
    intro s _ par
    unfold hit atom
    simp only [show s/2=j ↔ s=2*j by omega]
  rw [e]
  apply converges
  intro k
  unfold atom
  split <;> norm_num

theorem lawPos (j : ℕ) : 0 ≤ law j :=
  ge_of_tendsto (atomLimit j) (Eventually.of_forall fun i => kernel.pos i j)

def cut (f : ℕ → ℝ) (N j : ℕ) := if j<N then f j else 0

theorem cutTest {f : ℕ → ℝ} (hf : Test f) (N : ℕ) : Test (cut f N) := by
  intro j
  unfold cut
  split
  · exact hf j
  · norm_num

theorem partialSum {f : ℕ → ℝ} (hf : Test f) (N : ℕ) :
    limit (cut f N) = ∑ j ∈ Finset.range N, law j * f j := by
  apply tendsto_nhds_unique (converges (cutTest hf N))
  have e : mean (cut f N) = fun i => ∑ j ∈ Finset.range N, kernel.P i j * f j := by
    funext i
    change _ = ∑ j ∈ Finset.range N, avg (2*i) (hit j) * f j
    rw [← weighted]
    apply agree
    intro s _ par
    have eq (j : ℕ) : hit j s * f j = if s/2=j then f j else 0 := by
      unfold hit
      simp only [show s/2=j ↔ s=2*j by omega]
      split <;> simp
    simp only [eq,Finset.sum_ite_eq,Finset.mem_range,cut]
  rw [e]
  exact tendsto_finsetSum _ (fun j _ => (atomLimit j).mul_const (f j))

theorem integrate {f : ℕ → ℝ} (hf : Test f) :
    HasSum (fun j => law j * f j) (limit f) := by
  apply (hasSum_iff_tendsto_nat_of_nonneg (fun j => mul_nonneg (lawPos j) (hf j).1) _).mpr
  apply (tendsto_add_atTop_iff_nat 1).mp
  apply tendsto_iff_dist_tendsto_zero.mpr
  refine squeeze_zero (fun _ => dist_nonneg) ?_ (show Tendsto (fun i => rate i + rate i)
    atTop (𝓝 0) by simpa only [zero_add] using vanishes.add vanishes)
  intro i
  have e : mean (cut f (i+1)) i = mean f i := by
    rw [rows,rows]
    apply Finset.sum_congr rfl
    intro j hj
    rw [cut,ite_eq_left (Finset.mem_range.mp hj)]
  change dist (∑ j ∈ Finset.range (i+1), law j * f j) (limit f) ≤ _
  rw [← partialSum hf]
  have h := error (cutTest hf (i+1)) i
  rw [e,dist_comm] at h
  exact (dist_triangle _ (mean f i) _).trans (add_le_add h (error hf i))

theorem mass : HasSum law 1 := by
  have h : Test (fun _ => 1) := by intro j; norm_num
  have e : mean (fun _ => 1) = fun _ => 1 := by
    funext i
    simp only [rows,mul_one,Forms.rowSum]
  have t := converges h
  rw [e] at t
  simpa only [mul_one,tendsto_nhds_unique t tendsto_const_nhds] using integrate h

theorem tailTest (m n : ℕ) : Test (tail kernel m n) := by
  intro i
  refine ⟨tailPos m n i, ?_⟩
  induction n generalizing i with
  | zero => simp only [tail]; split <;> norm_num
  | succ n ih =>
    rw [tail,← Forms.rowSum i]
    exact Finset.sum_le_sum fun j _ => mul_le_of_le_one_right (kernel.pos i j) (ih j)

theorem later (m n : ℕ) : mean (tail kernel m n) = tail kernel m (n+1) :=
  funext fun i => (tails m n i).symm

theorem identify {m : ℕ} (hm : 0 < m) (n : ℕ) :
    limit (tail kernel m n) = probability m n := by
  have t := converges (tailTest m n)
  rw [later] at t
  exact tendsto_nhds_unique t (convergence hm n)

theorem mixture {m : ℕ} (hm : 0 < m) (n : ℕ) :
    HasSum (fun j => law j * tail kernel m n j) (probability m n) := by
  rw [← identify hm]
  exact integrate (tailTest m n)

theorem shell {m : ℕ} (hm : 0 < m) (n i : ℕ)
    {δ A B x y : ℝ} (sizes : 3*A ≤ 2*B) (inc : A ≤ B) (hd : 0 ≤ δ)
    (xa : Accurate δ (probability m n) A x) (yb : Accurate δ (probability m n) B y) :
    |(y-x) - (B-A)*tail kernel m (n+1) i| ≤ (5*δ + rate i)*(B-A) := by
  have h := error (tailTest m n) i
  rw [later,identify hm,Real.dist_eq] at h
  obtain ⟨hl,hu⟩ := abs_le.mp h
  have a := mul_le_mul_of_nonneg_left hl (sub_nonneg.mpr inc)
  have b := mul_le_mul_of_nonneg_left hu (sub_nonneg.mpr inc)
  obtain ⟨lo,hi⟩ := abs_le.mp (shellError xa yb sizes hd)
  apply abs_le.mpr
  constructor <;> linarith

end
end EllipticRank.Initial
