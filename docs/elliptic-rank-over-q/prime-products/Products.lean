import Mathlib.NumberTheory.LegendreSymbol.JacobiSymbol
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Finset.Lattice.Fold
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination

/-! Transport of the conic columns in Wang §3.3. -/
namespace EllipticRank.Products

/-- In the application σ reverses √2 and τ fixes √2 but moves i.
Commutativity rules out a square root of √2 in the same field. -/
theorem abelian_obstruction {K : Type*} [Field K] (σ τ : K ≃+* K)
    (comm : ∀ z, τ (σ z) = σ (τ z)) (u i : K) (hu : u ≠ 0)
    (hi : i^2 = -1) (hs : σ u = -u) (ht : τ u = u) (hm : τ i ≠ i) :
    ¬ IsSquare u := by
  rintro ⟨a, ha⟩
  have ha' : a^2 = u := by rw [sq, ← ha]
  have hr : (σ a / a)^2 = i^2 := by
    rw [div_pow, ← map_pow, ha', hs, hi, neg_div, div_self hu]
  have he : (τ a)^2 = a^2 := by rw [← map_pow, ha', ht]
  have hf : τ (σ a / a) = σ a / a := by
    rw [map_div₀, comm]
    rcases sq_eq_sq_iff_eq_or_eq_neg.mp he with h | h
    · rw [h]
    · rw [h, map_neg, neg_div_neg_eq]
  apply hm
  rcases sq_eq_sq_iff_eq_or_eq_neg.mp hr with h | h
  · rwa [h] at hf
  · rwa [h, map_neg, neg_inj] at hf

abbrev Primes := Finset ℕ

structure Triple where
  a : ℕ
  b : ℕ
  c : ℕ

def mult (t : Triple) (p x y : ℕ) : Triple :=
  ⟨t.a*x + t.c*y, t.b, t.c*x + p*t.a*y⟩

def residue (l c : ℕ) := (c : ZMod l) ≠ 0 ∧ IsSquare (c : ZMod l)

structure Column (s : Primes) (p : ℕ) (t : Triple) : Prop where
  pos : 0 < t.a ∧ 0 < t.b ∧ 0 < t.c
  eqn : t.c^2 = p*t.a^2 + (∏ r ∈ s.erase p, r)*t.b^2
  prim : ∀ l : ℕ, l.Prime → (t.b : ZMod l) = 0 →
    (t.a : ZMod l) = 0 → (t.c : ZMod l) ≠ 0
  sq : ∀ l ∈ s, residue l t.c

structure Lift (s : Primes) (p q : ℕ) (t : Triple) (x y : ℕ) : Prop where
  xpos : 0 < x
  norm : x^2 = p*y^2 + q
  ray : ∀ l ∈ s, (x : ZMod l) = 1 ∧ (y : ZMod l) = 0
  fresh : (t.b : ZMod q) ≠ 0
  unitY : (y : ZMod q) ≠ 0
  squareX : IsSquare (x : ZMod q)
  split : ∀ z : ZMod q, z^2 = p → IsSquare (t.c + t.a*z)

variable {p q x y : ℕ} {s : Primes} {t : Triple}

theorem norm_identity (h : Lift s p q t x y) (e : Column s p t) :
    (mult t p x y).c^2 = p*(mult t p x y).a^2 +
      (q*(∏ r ∈ s.erase p, r))*(mult t p x y).b^2 := by
  simp only [mult]
  linarith [congrArg (· * x^2) e.eqn, congrArg (· * (p*y^2)) e.eqn,
    congrArg (· * ((∏ r ∈ s.erase p, r)*t.b^2)) h.norm]

theorem primitive (hq : q.Prime) (h : Lift s p q t x y) (e : Column s p t)
    (l : ℕ) (hl : l.Prime) (hb : (t.b : ZMod l) = 0)
    (ha : ((mult t p x y).a : ZMod l) = 0) :
    ((mult t p x y).c : ZMod l) ≠ 0 := by
  intro hc
  let _ : Fact l.Prime := ⟨hl⟩
  have hq' : (q : ZMod l) ≠ 0 := by
    rw [Ne, ZMod.natCast_eq_zero_iff]
    intro hd
    have := (Nat.dvd_prime hq).mp hd
    rcases this with h1 | h2
    · exact hl.ne_one h1
    · subst l
      exact h.fresh hb
  have he := congrArg (Nat.cast : ℕ → ZMod l) h.norm
  simp only [mult, Nat.cast_add, Nat.cast_mul, Nat.cast_pow] at ha hc he
  apply e.prim l hl hb
  · apply (mul_eq_zero.mp (show (q : ZMod l)*t.a = 0 by
      linear_combination (x : ZMod l)*ha - (y : ZMod l)*hc - (t.a : ZMod l)*he)).resolve_left hq'
  · apply (mul_eq_zero.mp (show (q : ZMod l)*t.c = 0 by
      linear_combination (x : ZMod l)*hc - (p : ZMod l)*y*ha - (t.c : ZMod l)*he)).resolve_left hq'

theorem new_residue (hp : p ∈ s) (hq : q.Prime) (hne : q ∉ s) (h : Lift s p q t x y)
    (e : Column s p t) (hs : ∀ l ∈ s, l.Prime) :
    residue q (mult t p x y).c := by
  let _ : Fact q.Prime := ⟨hq⟩
  have he := congrArg (Nat.cast : ℕ → ZMod q) h.norm
  simp only [Nat.cast_add, Nat.cast_mul, Nat.cast_pow, ZMod.natCast_self, add_zero] at he
  have hy := h.unitY
  have hx : (x : ZMod q) ≠ 0 := by
    intro hx
    have hp0 : (p : ZMod q) ≠ 0 := by
      rw [Ne, ZMod.natCast_eq_zero_iff]
      intro hd
      rcases (Nat.dvd_prime (hs p hp)).mp hd with h1 | h2
      · exact hq.ne_one h1
      · exact hne (h2.symm ▸ hp)
    exact mul_ne_zero hp0 (pow_ne_zero 2 hy) (by rw [← he, hx]; simp)
  let z : ZMod q := x / (y : ZMod q)
  have hz : z^2 = p := by unfold z; rw [div_pow, he]; field_simp
  have hform : ((mult t p x y).c : ZMod q) = x * (t.c + t.a*z) := by
    simp only [mult, Nat.cast_add, Nat.cast_mul, z]
    field_simp
    linear_combination -(t.a : ZMod q) * he
  unfold residue
  rw [hform]
  refine ⟨mul_ne_zero hx ?_, h.squareX.mul (h.split z hz)⟩
  have hn : (∏ r ∈ s.erase p, (r : ZMod q)) ≠ 0 := by
    apply Finset.prod_ne_zero_iff.mpr
    intro r hr
    have hr' := (Finset.mem_erase.mp hr).2
    rw [Ne, ZMod.natCast_eq_zero_iff]
    intro hd
    rcases (Nat.dvd_prime (hs r hr')).mp hd with h1 | h2
    · exact hq.ne_one h1
    · exact hne (h2.symm ▸ hr')
  have eq := congrArg (Nat.cast : ℕ → ZMod q) e.eqn
  simp only [Nat.cast_add, Nat.cast_mul, Nat.cast_pow, Nat.cast_prod] at eq
  intro hh
  apply mul_ne_zero hn (pow_ne_zero 2 h.fresh)
  linear_combination (t.c - t.a*z)*hh - eq + (t.a : ZMod q)^2*hz

theorem transport (hp : p ∈ s) (hq : q.Prime) (hne : q ∉ s) (h : Lift s p q t x y)
    (e : Column s p t) (hs : ∀ l ∈ s, l.Prime) :
    Column (insert q s) p (mult t p x y) := by
  have hpq : p ≠ q := by rintro rfl; contradiction
  refine ⟨?_, ?_, primitive hq h e, ?_⟩
  · obtain ⟨ha, hb, hc⟩ := e.pos
    have hx := h.xpos
    simp only [mult]
    exact ⟨by positivity, hb, by positivity⟩
  · rw [Finset.erase_insert_of_ne hpq.symm,
        Finset.prod_insert (fun hh => hne (Finset.mem_erase.mp hh).2)]
    exact norm_identity h e
  · intro l hl
    rcases Finset.mem_insert.mp hl with rfl | hl
    · exact new_residue hp hq hne h e hs
    · obtain ⟨hx, hy⟩ := h.ray l hl
      simpa [residue, mult, hx, hy] using e.sq l hl

structure Base (s : Primes) : Prop where
  prime : ∀ p ∈ s, Nat.Prime p
  type : ∀ p ∈ s, p % 16 = 1 ∧ (2 : ZMod p)^((p-1)/4) = -1
  pair : ∀ p ∈ s, ∀ q ∈ s, p ≠ q → residue p q

theorem Base.subset {u : Primes} (b : Base s) (hu : u ⊆ s) : Base u :=
  ⟨fun l h => b.prime l (hu h), fun l h => b.type l (hu h),
    fun i hi j hj => b.pair i (hu hi) j (hu hj)⟩

def Certified (s : Primes) : Prop :=
  Base s ∧ ∀ p ∈ s, ∃ t, Column s p t

def Hereditary (s : Primes) : Prop := ∀ u ⊆ s, Certified u

/-- Wang §3.3 supplies the omitted column by composing the others.
The singleton case is included. -/
def LastColumn : Prop :=
  ∀ (s : Primes) q, q ∉ s → Base (insert q s) →
    (∀ p ∈ s, ∃ t, Column (insert q s) p t) → ∃ t, Column (insert q s) q t

/-- Simultaneous ray and square-root conditions, on a finite list of conics. -/
def Selection : Prop :=
  ∀ (s : Primes) (f : Primes → ℕ → Triple), Base s →
    (∀ u ⊆ s, ∀ p ∈ u, Column u p (f u p)) →
    ∃ q, (∀ p ∈ s, p < q) ∧ Base (insert q s) ∧
      ∀ u ⊆ s, ∀ p ∈ u, ∃ x y, Lift u p q (f u p) x y

theorem extend (sel : Selection) (last : LastColumn) (h : Hereditary s) :
    ∃ q, (∀ p ∈ s, p < q) ∧ Hereditary (insert q s) := by
  classical
  let f (u : Primes) (p : ℕ) : Triple :=
    if ht : ∃ t, Column u p t then ht.choose else ⟨0,0,0⟩
  have hf : ∀ u ⊆ s, ∀ p ∈ u, Column u p (f u p) := by
    intro u hu p hp
    have ex := (h u hu).2 p hp
    simpa only [f, dite_eq_left ex] using ex.choose_spec
  obtain ⟨q, hq, base, lift⟩ := sel s f (h s (Finset.Subset.refl s)).1 hf
  refine ⟨q, hq, ?_⟩
  intro v hv
  by_cases hvq : q ∈ v
  · let u := v.erase q
    have hu : u ⊆ s := by
      intro l hl
      obtain ⟨hne, hlv⟩ := Finset.mem_erase.mp hl
      exact (Finset.mem_insert.mp (hv hlv)).resolve_left hne
    have eq : insert q u = v := Finset.insert_erase hvq
    have hb : Base (insert q u) := eq.symm ▸ base.subset hv
    have hold : ∀ p ∈ u, ∃ t, Column (insert q u) p t := by
      intro p hp
      obtain ⟨x,y,hy⟩ := lift u hu p hp
      exact ⟨_, transport hp (base.prime q (by simp)) (Finset.notMem_erase _ _) hy
        (hf u hu p hp) (h u hu).1.prime⟩
    suffices Certified (insert q u) by rwa [eq] at this
    refine ⟨hb, ?_⟩
    intro p hp
    rcases Finset.mem_insert.mp hp with rfl | hp
    · exact last u _ (Finset.notMem_erase _ _) hb hold
    · exact hold p hp
  · apply h
    intro p hp
    exact (Finset.mem_insert.mp (hv hp)).resolve_left (by rintro rfl; contradiction)

/-- Arithmetic interface for Wang's rank criterion and the Monsky dimension.
Both functions are evaluated on the product itself. -/
def Arithmetic (rank pureDim : ℕ → ℕ) : Prop :=
  ∀ s : Primes, s.Nonempty → Certified s →
    rank (∏ p ∈ s, p) = 0 ∧ pureDim (∏ p ∈ s, p) = 2 * s.card

theorem infinite_family (sel : Selection) (last : LastColumn) :
    ∃ P : ℕ → ℕ, StrictMono P ∧ ∀ u : Primes, Certified (u.image P) := by
  classical
  let State := {s : Primes // Hereditary s}
  have empty : Hereditary ∅ := by
    intro u hu
    have : u = ∅ := Finset.subset_empty.mp hu
    subst u
    exact ⟨⟨by simp, by simp, by simp⟩, by simp⟩
  let pick (s : State) := (extend sel last s.property).choose
  have step (s : State) : (∀ p ∈ s.val, p < pick s) ∧ Hereditary (insert (pick s) s.val) :=
    (extend sel last s.property).choose_spec
  let chain : ℕ → State := Nat.rec ⟨∅,empty⟩ fun _ s => ⟨_, (step s).2⟩
  let P (n : ℕ) := pick (chain n)
  have eq (n : ℕ) : (chain (n+1)).val = insert (P n) (chain n).val := rfl
  have mem (i j : ℕ) (lt : i < j) : P i ∈ (chain j).val := by
    induction j with
    | zero => omega
    | succ j ih =>
      rw [eq, Finset.mem_insert]
      by_cases h : i = j
      · exact Or.inl (congrArg P h)
      · exact Or.inr (ih (by omega))
  refine ⟨P, fun i j hij => (step (chain j)).1 _ (mem i j hij), ?_⟩
  intro u
  apply (chain (u.sup id + 1)).property
  intro p hp
  obtain ⟨i, hi, rfl⟩ := Finset.mem_image.mp hp
  have hi' : i ≤ u.sup id := Finset.le_sup (f := id) hi
  exact mem i (u.sup id + 1) (Nat.lt_succ_of_le hi')

theorem all_products (sel : Selection) (last : LastColumn)
    {rank pureDim : ℕ → ℕ} (arith : Arithmetic rank pureDim) :
    ∃ P : ℕ → ℕ, StrictMono P ∧ (∀ i, (P i).Prime) ∧
      ∀ u : Primes, u.Nonempty →
        rank (∏ i ∈ u, P i) = 0 ∧ pureDim (∏ i ∈ u, P i) = 2 * u.card := by
  obtain ⟨P, mono, good⟩ := infinite_family sel last
  refine ⟨P, mono, fun i => (good {i}).1.prime _ (by simp), ?_⟩
  intro u hu
  have h := arith _ (hu.image P) (good u)
  rw [Finset.card_image_of_injective _ mono.injective,
      Finset.prod_image mono.injective.injOn] at h
  exact h

end EllipticRank.Products
