import Depth
import Mathlib.Algebra.Field.ZMod

namespace EllipticRank.MixedDepth
open EllipticRank.Depth Filter Topology
noncomputable section

def discr (a u v : ℤ) : ℤ :=
  -(a^2)^2 * (a^2*v-a*u-u^2) - 8*(a+2*u)^3 -
  27*(1+4*v)^2 + 9*a^2*(a+2*u)*(1+4*v)

theorem models (a : ℤ) :
    discr a 0 0 = a^3-27 ∧
    discr a (-5*a) (-a^3-7) = (a^3-27)^3 ∧
    a^4-24*(a+2*(-5*a)) = a*(a^3+216) ∧
    -( -a^6+36*a^3-216) = (a^3-27)*(a^3-9)-27 := by
  unfold discr
  constructor
  · ring
  constructor
  · ring
  constructor <;> ring

theorem factor (m : ℤ) :
    let a := 3-17*m
    a^3-27 = -17*m*(a^2+3*a+9) ∧ a^2+3*a+9 = 27-17*m*(a+6) := by
  dsimp
  constructor <;> ring

theorem negative (m : ℤ) (hm : 1 ≤ m) : (3-17*m)^3-27 < 0 := by
  have h : 3-17*m < 0 := by omega
  have h' : (3-17*m)^2 * (3-17*m) ≤ 0 :=
    mul_nonpos_of_nonneg_of_nonpos (sq_nonneg _) h.le
  rw [show (3-17*m)^3 = (3-17*m)^2 * (3-17*m) by ring]
  omega

theorem noRoot : ∀ x : ZMod 5, 4*x^3 + (x+1)^2 ≠ 0 := by decide

structure Inputs (k : ℕ) where
  pool : ℕ → Finset ℤ
  R : ℤ → ℕ → ℕ
  rank : ℤ → ℕ
  sha3 : ℤ → ℕ
  phi : ℤ → ℕ
  dual : ℤ → ℕ
  atThree : ℤ → ℤ
  atReal : ℤ → ℤ
  C : ℝ
  positive : 0 < C
  growth : ∀ᶠ H : ℕ in atTop, (H : ℝ) ≤ C * (pool H).card
  kummer : ∀ H d, d ∈ pool H → ∀ i, rank d ≤ R d i
  local3 : ∀ H d, d ∈ pool H → 0 ≤ atThree d
  realPlace : ∀ H d, d ∈ pool H → -1 ≤ atReal d
  cassels : ∀ H d, d ∈ pool H →
    (phi d : ℤ) - dual d = (k : ℤ) + 1 + atThree d + atReal d
  injection : ∀ H d, d ∈ pool H → rank d = 0 → phi d ≤ sha3 d

variable {k : ℕ} (I : Inputs k)

open scoped Classical in
def sample (m D H : ℕ) := (I.pool H).filter fun d => I.R d = profile m D

def Law : Prop := ∀ m D,
  Tendsto (fun H => ((sample I m D H).card : ℝ) / (I.pool H).card)
    atTop (𝓝 (2 * mass constant m D))

def Outcome (m D : ℕ) (d : ℤ) : Prop :=
  I.rank d = 0 ∧ k ≤ I.sha3 d ∧
  (∀ i ≤ D, I.R d i = 2*m) ∧ (∀ i > D, I.R d i = 0)

theorem joint {m D H : ℕ} {d : ℤ} (hd : d ∈ sample I m D H) :
    Outcome I m D d := by
  classical
  obtain ⟨hp,hr⟩ := Finset.mem_filter.mp hd
  have rank0 : I.rank d = 0 := by
    have h := I.kummer H d hp (D+1)
    rw [hr,profile,ite_eq_right (by omega)] at h
    omega
  have low := I.local3 H d hp
  have arch := I.realPlace H d hp
  have ratio := I.cassels H d hp
  have inj := I.injection H d hp rank0
  exact ⟨rank0,by omega,fun i hi => by rw [hr,profile,ite_eq_left hi],
    fun i hi => by rw [hr,profile,ite_eq_right (by omega)]⟩

open scoped Classical in
def winners (m D H : ℕ) := (I.pool H).filter (Outcome I m D)

theorem density (law : Law I) (m D : ℕ) :
    ∀ᶠ H : ℕ in atTop, (H : ℝ) * (stay (2*m) ^ (D+1) / 18) ≤
      I.C * (winners I m D H).card := by
  classical
  let t := stay (2*m) ^ (D+1) / 18
  have ht : 0 < t := by unfold t stay; positivity
  have gap : t < 2 * mass constant m D := by
    have hl : t ≤ mass constant m D := mass_lower drop_limit m D
    linarith
  filter_upwards [I.growth, (law m D).eventually (lt_mem_nhds gap),
    eventually_gt_atTop (0 : ℕ)] with H hg hf hH
  have hp : 0 < ((I.pool H).card : ℝ) := by
    by_contra! bad
    have := mul_nonpos_of_nonneg_of_nonpos I.positive.le bad
    have : (0 : ℝ) < H := by exact_mod_cast hH
    linarith
  have hfrac : t < ((sample I m D H).card : ℝ) / (I.pool H).card := hf
  have sub : sample I m D H ⊆ winners I m D H := by
    intro d hd
    exact Finset.mem_filter.mpr ⟨(Finset.mem_filter.mp hd).1,joint I hd⟩
  calc
    _ ≤ I.C * (I.pool H).card * t := mul_le_mul_of_nonneg_right hg ht.le
    _ = I.C * (t * (I.pool H).card) := by ring
    _ ≤ I.C * (sample I m D H).card :=
      mul_le_mul_of_nonneg_left ((lt_div_iff₀ hp).mp hfrac).le I.positive.le
    _ ≤ _ := mul_le_mul_of_nonneg_left (by exact_mod_cast Finset.card_le_card sub) I.positive.le

theorem obstruction (law : Law I) (D : ℕ) :
    ∃ H d, d ∈ I.pool H ∧ I.rank d = 0 ∧ k ≤ I.sha3 d ∧
      (∀ i ≤ D, k ≤ I.R d i) ∧ I.R d (D+1) = 0 := by
  classical
  obtain ⟨H,hw,hH⟩ := ((density I law (k+1) D).and
    (eventually_gt_atTop (0 : ℕ))).exists
  have pos : 0 < (H : ℝ) * (stay (2*(k+1)) ^ (D+1) / 18) := by
    unfold stay
    positivity
  have hn : (winners I (k+1) D H).Nonempty := by
    by_contra he
    rw [Finset.not_nonempty_iff_eq_empty.mp he,Finset.card_empty,Nat.cast_zero,mul_zero] at hw
    exact (not_lt.mpr hw) pos
  obtain ⟨d,hd⟩ := hn
  obtain ⟨hp,hr,hs,hb,hz⟩ := Finset.mem_filter.mp hd
  refine ⟨H,d,hp,hr,hs,?_,hz _ (by omega)⟩
  intro i hi
  rw [hb i hi]
  omega

end
end EllipticRank.MixedDepth
