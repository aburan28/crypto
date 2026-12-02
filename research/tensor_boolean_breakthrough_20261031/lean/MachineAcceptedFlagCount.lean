import MachineWitnessParserCost
import ECDLPv2.L116_Alg
namespace Factoring.Aux
theorem iterF_count_positive (f : ℕ → ℕ) (n : ℕ) :
    iterF (fun j s => if 0 < f j then s+1 else s) 0 n = Nat.count (fun j => 0 < f j) n := by
  induction n with
  | zero => simp [iterF]
  | succ n ih =>
    simp only [iterF, ih, Nat.count_succ]
    split_ifs <;> omega
namespace Ex
open Factoring.Aux.Copied.PLib
def positiveFlagCount (a x y : ℕ) : Ex :=
  .iter x y (.rd a (.lit 0)) (.lit 0)
    (.ifLt (.lit 0) (.rd a (.add (.var x) (.lit 1))) (.add (.var y) (.lit 1)) (.var y))

theorem eval_positiveFlagCount (a x y : ℕ) (hxy : x ≠ y)
    (σ : ℕ → ℕ) (A : ℕ → ℕ → ℕ) :
    eval σ A (positiveFlagCount a x y) = Nat.count (fun j => 0 < A a (j+1)) (A a 0) := by
  have body (j s : ℕ) :
      eval (Function.update (Function.update σ x j) y s) A
        (.ifLt (.lit 0) (.rd a (.add (.var x) (.lit 1))) (.add (.var y) (.lit 1)) (.var y)) =
      if 0 < A a (j+1) then s+1 else s := by
    simp [eval, Function.update, hxy]
  change iterF _ 0 (A a 0) = _
  simp_rw [body]
  exact iterF_count_positive _ _

theorem cost_positiveFlagCount (a x y : ℕ) (σ : ℕ → ℕ) (A : ℕ → ℕ → ℕ) :
    cost σ A (positiveFlagCount a x y) ≤ 18+46*A a 0 := by
  simp only [positiveFlagCount, cost, eval]
  norm_num only
  calc
    _ ≤ 18 + ∑ j ∈ Finset.range (A a 0), 46 := by
      apply Nat.add_le_add_left
      apply Finset.sum_le_sum
      intro j hj
      split_ifs <;> omega
    _ = _ := by simp [Nat.mul_comm]

theorem compiled_positiveFlagCount (a x y d tmp : ℕ) (hxy : x ≠ y)
    (hx : x < tmp) (hy : y < tmp) (hd : d < tmp) (st : St) :
    Wr (comp (positiveFlagCount a x y) d tmp) st d tmp
      (Nat.count (fun j => 0 < st.ar a (j+1)) (st.ar a 0)) (18+46*st.ar a 0) := by
  have hv : VB tmp (positiveFlagCount a x y) := by simp [positiveFlagCount, VB, hx, hy]
  have h := comp_spec (positiveFlagCount a x y) d tmp st hv hd
  rw [eval_positiveFlagCount a x y hxy] at h
  exact ⟨h.1,h.2.1,h.2.2.1,h.2.2.2.trans (cost_positiveFlagCount a x y st.sc st.ar)⟩
end Ex
end Factoring.Aux

namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib ECDLP.L116
/-- A represented prefix has exactly the collector's accepted-history count. -/
theorem count_flags_eq_nColl_take {O : Type*} {m f : ℕ}
    (dec : O → Option (Fin m → Fin f)) (w : List O)
    (A : ℕ → ℕ → ℕ) (a d : ℕ) (hd : d ≤ w.length)
    (hm : ∀ j < w.length, (0 < A a (j+1)) ↔ accD dec w j) :
    Nat.count (fun j => 0 < A a (j+1)) d = nColl dec (w.take d) := by
  rw [nColl_take dec w d hd]
  rw [Nat.count_eq_card_filter_range, Nat.count_eq_card_filter_range]
  congr 1
  apply Finset.filter_congr
  intro j hj
  exact hm j (lt_of_lt_of_le (Finset.mem_range.mp hj) hd)

theorem eval_positiveFlagCount_nColl {O : Type*} {m f : ℕ}
    (dec : O → Option (Fin m → Fin f)) (w : List O)
    (a x y : ℕ) (hxy : x ≠ y) (σ : ℕ → ℕ) (A : ℕ → ℕ → ℕ)
    (hlen : A a 0 = w.length)
    (hm : ∀ j < w.length, (0 < A a (j+1)) ↔ accD dec w j) :
    eval σ A (positiveFlagCount a x y) = nColl dec w := by
  rw [eval_positiveFlagCount a x y hxy, hlen]
  simpa only [List.take_length] using
    count_flags_eq_nColl_take dec w A a w.length (le_refl _) hm

theorem compiled_positiveFlagCount_nColl {O : Type*} {m f : ℕ}
    (dec : O → Option (Fin m → Fin f)) (w : List O)
    (a x y d tmp : ℕ) (hxy : x ≠ y) (hx : x < tmp) (hy : y < tmp) (hd : d < tmp)
    (st : St) (hlen : st.ar a 0 = w.length)
    (hm : ∀ j < w.length, (0 < st.ar a (j+1)) ↔ accD dec w j) :
    Wr (comp (positiveFlagCount a x y) d tmp) st d tmp (nColl dec w) (18+46*w.length) := by
  have h := compiled_positiveFlagCount a x y d tmp hxy hx hy hd st
  have he := (eval_positiveFlagCount a x y hxy st.sc st.ar).symm.trans
    (eval_positiveFlagCount_nColl dec w a x y hxy st.sc st.ar hlen hm)
  rw [he,hlen] at h
  exact h
end TensorBoundaryBounds
