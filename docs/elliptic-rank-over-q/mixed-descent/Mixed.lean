import Mathlib.NumberTheory.PrimesCongruentOne
import Mathlib.Data.Finset.Prod
import Mathlib.Data.Finset.Max
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace EllipticRank.Mixed

theorem parameters (n : ℕ) :
    ∃ S : Finset ℕ, S.card = n ∧ (∀ p ∈ S, Nat.Prime p ∧ p % 9 = 1) ∧
      ∃ t : ℕ, (∏ p ∈ S, p) = 9 * t + 1 ∧ n ≤ t := by
  induction n with
  | zero => exact ⟨∅, rfl, by simp, 0, by simp⟩
  | succ n ih =>
    obtain ⟨S, hc, hs, t, ht, hn⟩ := ih
    obtain ⟨p, hp, hgt, hm⟩ :=
      Nat.exists_prime_gt_modEq_one (S.sup id + 1) (k := 9) (by decide)
    have hnot : p ∉ S := by
      intro h
      have hle : p ≤ S.sup id := Finset.le_sup (f := id) h
      omega
    change p % 9 = 1 % 9 at hm
    have hval : 9 * (p / 9) + 1 = p := by omega
    refine ⟨insert p S, by simp [hc, hnot], ?_, p * t + p / 9, ?_, ?_⟩
    · intro q hq
      rcases Finset.mem_insert.mp hq with rfl | h
      · exact ⟨hp, hm⟩
      · exact hs q h
    · rw [Finset.prod_insert hnot, ht]
      nlinarith
    · have hp2 := hp.two_le
      nlinarith [Nat.div_add_mod p 9, show 1 ≤ p / 9 by omega]

theorem completeSquare (t x y : ℚ) :
    let h := t * (t + 1)
    let a := (1 + 6*t - 3*t^2)/4
    (y + ((1-t)*x-h)/2)^2 - (x-t)*((x-t)^2+a*(x-t)-t^3) =
      y^2 + (1-t)*x*y - h*y - (x^3-h*x^2) := by
  dsimp
  ring

theorem chord (t x : ℚ) :
    let h := t * (t+1)
    (t*x)^2 + (1-t)*x*(t*x) - h*(t*x) - (x^3-h*x^2) =
      -x*(x-t)*(x-h) := by
  dsimp
  ring

theorem discriminants (t : ℚ) :
    let a := (1 + 6*t - 3*t^2)/4
    a^2 + 4*t^3 = (t+1)^3*(9*t+1)/16 ∧
    (-2*a)^2 - 4*(a^2 + 4*t^3) = -16*t^3 ∧
    16*t^6*(a^2+4*t^3) = t^6*(t+1)^3*(9*t+1) := by
  dsimp
  constructor
  · ring
  constructor <;> ring

theorem gap (t : ℤ) (ht : 0 < t) :
    (3*t+1)^2 < (t+1)*(9*t+1) ∧ (t+1)*(9*t+1) < (3*t+2)^2 := by
  constructor <;> nlinarith

theorem halfTest {R : Type*} [CommRing R] (u a b c : R) :
    ((u-a)^2 - (a-b)*(a-c))^2 =
      ((u-b)*(u-c)+(u-a)*(u-c)+(u-a)*(u-b))^2 -
        4*(u-a)*(u-b)*(u-c)*(2*u-b-c) := by
  ring



/-- Translate 2P and make the tangent horizontal. -/
theorem translate (t x y : ℤ) :
    let h := t*(t+1)
    let X := x + h
    let Y := y + 2*t*x + t*h
    Y^2 + (1-t)*X*Y - h*Y - X^3 + h*X^2 =
      y^2 + (3*t+1)*x*y + t^2*(t+1)*y - x^3 := by
  dsimp
  ring

def delta (a b c e : ℤ) : ℤ :=
  let b₂ := a^2
  let b₄ := 2*c+a*b
  let b₆ := b^2+4*e
  let b₈ := a^2*e-a*b*c-c^2
  (-b₂^2)*b₈ - 8*b₄^3 - 27*b₆^2 + 9*b₂*b₄*b₆

theorem veluDiscriminants (a b : ℤ) :
    delta a b 0 0 = b^3*(a^3-27*b) ∧
    delta a b (-5*a*b) (-b*(a^3+7*b)) = b*(a^3-27*b)^3 := by
  unfold delta
  constructor <;> ring

theorem localFactors (t : ℤ) :
    let a := 3*t+1
    let b := t^2*(t+1)
    a^3-27*b = 9*t+1 ∧
    a^4-24*a*b = a*(3*t^3+3*t^2+9*t+1) ∧
    a^4-24*(2*(-5*a*b)+a*b) = a*(a^3+216*b) := by
  dsimp
  constructor
  · ring
  constructor <;> ring

theorem conjugateNorm {R : Type*} [CommRing R] (b c : R) :
    (b*(b-c))*(c*(c-b)) = -(b*c)*(b-c)^2 := by ring

theorem nonsquare (t : ℤ) (ht : 0 < t) :
    ¬ IsSquare ((t+1)*(9*t+1)) := by
  rintro ⟨s, hs⟩
  obtain ⟨hl, hu⟩ := gap t ht
  rw [hs] at hl hu
  by_cases h : 0 ≤ s
  · rcases le_or_gt s (3*t+1) with h₁ | h₁
    · nlinarith
    · nlinarith [show 3*t+2 ≤ s by omega]
  · rcases le_or_gt (-s) (3*t+1) with h₁ | h₁
    · nlinarith
    · nlinarith [show 3*t+2 ≤ -s by omega]

/-- Each extra odd prime contributes at most one to the change
in the additive part of the 2-isogeny valuation. -/
theorem changeSupport (U V C : Finset ℕ) (f : ℕ → ℤ)
    (hf : ∀ p, -1 ≤ f p ∧ f p ≤ 1)
    (hu : U \ V ⊆ C) (hv : V \ U ⊆ C) :
    ∑ p ∈ U, f p ≤ ∑ p ∈ V, f p + (C.card : ℤ) := by
  have hdis : Disjoint (U \ V) (V \ U) := by
    simp only [Finset.disjoint_left, Finset.mem_sdiff]
    tauto
  have hcard := Finset.card_le_card (Finset.union_subset hu hv)
  rw [Finset.card_union_of_disjoint hdis] at hcard
  have h₁ := Finset.sum_le_sum (s := U \ V) (fun p _ => (hf p).2)
  have h₂ := Finset.sum_le_sum (s := V \ U) (fun p _ => (hf p).1)
  simp at h₁ h₂
  have h₃ := Finset.sum_sdiff (f := f) (Finset.inter_subset_left : U ∩ V ⊆ U)
  have h₄ := Finset.sum_sdiff (f := f) (Finset.inter_subset_right : U ∩ V ⊆ V)
  rw [show U \ (U ∩ V) = U \ V by ext; simp only [Finset.mem_sdiff, Finset.mem_inter]; tauto] at h₃
  rw [show V \ (U ∩ V) = V \ U by ext; simp only [Finset.mem_sdiff, Finset.mem_inter]; tauto] at h₄
  omega

/-- One multiplier label makes the correction invertible. -/
theorem countCorrected {K : ℕ} (U V W : Finset ℤ)
    (label : ℤ → Fin K) (fixD : ℤ → ℤ) (undo : Fin K → ℤ → ℤ)
    (inverse : ∀ u ∈ U, undo (label u) (fixD u) = u)
    (hit : ∀ u ∈ U, fixD u ∈ V ∨ fixD u ∈ W) :
    U.card ≤ K * (V.card + W.card) := by
  classical
  have h : U.card ≤ ((Finset.univ : Finset (Fin K)) ×ˢ (V ∪ W)).card := by
    apply Finset.card_le_card_of_injOn (fun u => (label u, fixD u))
    · intro u hu
      exact Finset.mem_product.mpr ⟨Finset.mem_univ _, Finset.mem_union.mpr (hit u hu)⟩
    · intro u hu v hv huv
      have he := congrArg (fun z : Fin K × ℤ => undo z.1 z.2) huv
      exact (inverse u hu).symm.trans (he.trans (inverse v hv))
  rw [Finset.card_product, Finset.card_univ, Fintype.card_fin] at h
  exact h.trans (Nat.mul_le_mul_left _ (Finset.card_union_le V W))

theorem rescale (X A C K u v w : ℕ) (ha : 0 < A) (hx : A ≤ X)
    (many : X / A ≤ C * u) (fiber : u ≤ K * (v + w))
    (rare : 4*A*C*K*w ≤ X) : X ≤ 4*A*C*K*v := by
  have hdiv : X ≤ 2*A*(X/A) := by
    have h₁ := Nat.mod_lt X ha
    have h₂ := Nat.div_add_mod X A
    have h₃ : A ≤ A * (X / A) := Nat.le_mul_of_pos_right _ (Nat.div_pos hx ha)
    nlinarith
  have h : 2*X ≤ 4*A*C*K*v + 4*A*C*K*w := calc
    2*X ≤ 2*(2*A*(X/A)) := Nat.mul_le_mul_left _ hdiv
    _ ≤ 2*(2*A*(C*(K*(v+w)))) :=
      Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ (many.trans (Nat.mul_le_mul_left _ fiber)))
    _ = _ := by ring
  omega

/-- Arithmetic data for a fixed base curve. The 3-isogeny is oriented
from that curve to its quotient, before and after twisting. -/
structure DataQ where
  rank : ℤ → ℕ
  corank : ℤ → ℕ
  sha2 : ℤ → ℕ
  sha3 : ℤ → ℕ
  ratio2 : ℤ → ℤ
  local2 : ℤ → ℤ
  local3 : ℤ → ℤ
  real3 : ℤ → ℤ
  ratio3 : ℤ → ℤ
  selPhi : ℤ → ℕ
  dualSel : ℤ → ℕ
  target : ℤ → Prop

def success (D : DataQ) (a b : ℕ) (d : ℤ) : Prop :=
  d ≠ 0 ∧ Squarefree d ∧ D.target d ∧ D.rank d = 0 ∧ a ≤ D.sha2 d ∧ b ≤ D.sha3 d

/-- For d away from the exceptional characters 1 and -3. -/
structure Inputs (D : DataQ) (k : ℕ) (d : ℤ) : Prop where
  parity : Even (D.corank d)
  smith : D.corank d ≤ 1
  kumm : D.rank d ≤ D.corank d
  klo : D.ratio2 d ≤ D.rank d + (D.sha2 d : ℤ) + 2
  places : D.ratio3 d = k + D.local2 d + D.local3 d + D.real3 d
  two : -1 ≤ D.local2 d
  three : -1 ≤ D.local3 d
  real : -1 ≤ D.real3 d
  cassels : D.ratio3 d = (D.selPhi d : ℤ) - D.dualSel d
  isogeny : D.rank d = 0 → D.selPhi d ≤ D.sha3 d

theorem simultaneous {D : DataQ} {a b : ℕ} {d : ℤ}
    (h : Inputs D (b+3) d) (nz : d ≠ 0) (sq : Squarefree d)
    (ht : D.target d) (big : (a : ℤ) + 2 ≤ D.ratio2 d) : success D a b d := by
  obtain ⟨⟨m, hm⟩, cs, kr, kl, pl, t, th, r, c, i⟩ := h
  have hz : D.rank d = 0 := by omega
  specialize i hz
  exact ⟨nz, sq, ht, hz, by omega, by omega⟩

/-- Raw twists, bounded local correction and a sparse exceptional set.
No hypothesis gives a simultaneous density or independence. -/
structure Transfer (D : DataQ) (k : ℕ) where
  A : ℕ
  K : ℕ
  M : ℕ
  pos : 0 < A
  U : ℕ → ℕ → Finset ℤ
  W : ℕ → Finset ℤ
  mass : ∀ L, ∃ C H₀ : ℕ, ∀ H ≥ H₀, H ≤ C * (U L H).card
  large : ∀ L H, ∀ u ∈ U L H, (L : ℤ) ≤ D.ratio2 u
  sparse : ∀ R : ℕ, ∃ X₀ : ℕ, ∀ X ≥ X₀, R * (W X).card ≤ X
  label : ℤ → Fin K
  fixD : ℤ → ℤ
  undo : Fin K → ℤ → ℤ
  inv : ∀ L H, ∀ u ∈ U L H, undo (label u) (fixD u) = u
  height : ∀ L H, ∀ u ∈ U L H, (fixD u).natAbs ≤ A * H
  keep : ∀ L H, ∀ u ∈ U L H, D.ratio2 u ≤ D.ratio2 (fixD u) + M
  impose : ∀ L H, ∀ u ∈ U L H, fixD u ≠ 0 ∧ Squarefree (fixD u) ∧ D.target (fixD u)
  arithmetic : ∀ X d, d ≠ 0 → Squarefree d → D.target d →
    d.natAbs ≤ X → d ∉ W X → Inputs D k d

theorem density {D : DataQ} {b : ℕ} (T : Transfer D (b+3)) (a : ℕ) :
    ∃ R X₀ : ℕ, ∀ X ≥ X₀, ∃ V : Finset ℤ,
      (∀ d ∈ V, d.natAbs ≤ X ∧ success D a b d) ∧ X ≤ R * V.card := by
  classical
  let L := a + 2 + T.M
  obtain ⟨C, H₀, hm⟩ := T.mass L
  obtain ⟨X₀, hw⟩ := T.sparse (4*T.A*C*T.K)
  refine ⟨4*T.A*C*T.K, max X₀ (max T.A (T.A * H₀)), ?_⟩
  intro X hx
  obtain ⟨hxw, hxa, hxh⟩ := (show X₀ ≤ X ∧ T.A ≤ X ∧ T.A*H₀ ≤ X by simpa using hx)
  let H := X / T.A
  have hn : H₀ ≤ H := (Nat.le_div_iff_mul_le T.pos).mpr (by rwa [mul_comm])
  let U := T.U L H
  let V := (U.image T.fixD).filter (fun d => d ∉ T.W X)
  refine ⟨V, ?_, rescale X T.A C T.K U.card V.card (T.W X).card T.pos hxa
    (hm H hn) ?_ (hw X hxw)⟩
  · intro d hd
    obtain ⟨hi, he⟩ := Finset.mem_filter.mp hd
    obtain ⟨u, hu, rfl⟩ := Finset.mem_image.mp hi
    have hbound : (T.fixD u).natAbs ≤ X :=
      (T.height L H u hu).trans (Nat.mul_div_le X T.A)
    obtain ⟨nz, sq, ht⟩ := T.impose L H u hu
    refine ⟨hbound, simultaneous (T.arithmetic X _ nz sq ht hbound he) nz sq ht ?_⟩
    have h := (T.large L H u hu).trans (T.keep L H u hu)
    unfold L at h
    omega
  · apply countCorrected U V (T.W X) T.label T.fixD T.undo (T.inv L H)
    intro u hu
    by_cases h : T.fixD u ∈ T.W X
    · exact Or.inr h
    · exact Or.inl (Finset.mem_filter.mpr ⟨Finset.mem_image_of_mem _ hu, h⟩)

end EllipticRank.Mixed
