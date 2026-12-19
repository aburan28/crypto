import Products
import Mathlib.Data.Finset.Max
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.LinearAlgebra.Dimension.Constructions

/-! Simultaneous upper bounds above squarefree seeds. -/
namespace EllipticRank.Seeds
open EllipticRank.Products
open scoped NumberTheorySymbols

/-- Over the unramified base with i adjoined, conjugation fixes all
rational radicands. A product of these times a fourth power cannot equal i. -/
theorem kummer_obstruction {K : Type*} [Field K] (τ : K ≃+* K)
    {i a z : K} (hi : i^2 = -1) (hn : ¬ IsSquare i)
    (ht : τ i = -i) (ha : τ a = a) : i ≠ a*z^4 := by
  intro he
  have he' := congrArg τ he
  rw [ht, map_mul, ha, map_pow] at he'
  have h : (a*(z*τ z)^2)^2 = 1^2 := by
    calc
      _ = (a*z^4)*(a*(τ z)^4) := by ring
      _ = 1^2 := by rw [← he, ← he', mul_neg, ← sq, hi]; ring
  have hz : z ≠ 0 := by
    intro h0
    apply hn
    rw [he, h0]
    simp
  have hr : (z*τ z)^2 ≠ 0 := pow_ne_zero 2 (mul_ne_zero hz ((map_ne_zero τ).mpr hz))
  have hs : IsSquare (a*(z*τ z)^2) := by
    rcases sq_eq_sq_iff_eq_or_eq_neg.mp h with h1 | h1
    · rw [h1]; exact ⟨1, (one_mul _).symm⟩
    · rw [h1, ← hi]; exact ⟨i, sq i⟩
  have hs' := hs.div (show IsSquare ((z*τ z)^2) from ⟨_, sq _⟩)
  rw [mul_div_cancel_right₀ _ hr] at hs'
  apply hn
  rw [he]
  exact hs'.mul ⟨z^2, by ring⟩

/-- Norm data for M, now including even M. -/
structure Ray (M q x y : ℕ) : Prop where
  norm : x^2 = M*y^2 + q
  pos : 0 < x ∧ 0 < y
  one : x ≡ 1 [MOD M]
  cop : Nat.Coprime x y
  fourth : ∃ a : ZMod q, (M : ZMod q) = a^4
  unit : (x : ZMod q) ≠ 0

variable {M q x y : ℕ} {s t : Primes}

theorem odd_part (r : Ray M q x y) (hq : q % 4 = 1) (d : ℕ) (hd : Odd d)
    (hy : d ∣ y) : J(d | q) = 1 := by
  have hg : (x : ℤ).gcd d = 1 := by
    simpa [Int.gcd] using (r.cop.of_dvd_right hy).gcd_eq_one
  have he : (q : ℤ) % d = ((x : ℤ)^2) % d := by
    rw [← ZMod.intCast_eq_intCast_iff']
    have h := congrArg (Nat.cast : ℕ → ZMod d) r.norm
    have h0 := (ZMod.natCast_eq_zero_iff y d).mpr hy
    simpa [h0] using h.symm
  rw [jacobiSym.quadratic_reciprocity_one_mod_four' hd hq,
    jacobiSym.mod_left' he, jacobiSym.sq_one' hg]

theorem ray_square (r : Ray M q x y) (qprime : q.Prime) (hq : q % 4 = 1)
    (two : IsSquare (2 : ZMod q)) : IsSquare (x : ZMod q) := by
  let _ : Fact q.Prime := ⟨qprime⟩
  have hneg : IsSquare (-1 : ZMod q) := by
    have hn : J(-1 | q) = 1 := by
      rw [jacobiSym.at_neg_one (Nat.odd_iff.mpr (by omega)), ZMod.χ₄_nat_one_mod_four hq]
    simpa using ZMod.isSquare_of_jacobiSym_eq_one hn
  obtain ⟨k,d,hd,he⟩ := Nat.exists_eq_two_pow_mul_odd r.pos.2.ne'
  have hdv : d ∣ y := he ▸ dvd_mul_left _ _
  have hsq : IsSquare (d : ZMod q) := by
    simpa using ZMod.isSquare_of_jacobiSym_eq_one (odd_part r hq d hd hdv)
  have hy : IsSquare (y : ZMod q) := by
    rw [he, Nat.cast_mul, Nat.cast_pow, Nat.cast_ofNat]
    exact (two.pow k).mul hsq
  obtain ⟨a,ha⟩ := r.fourth
  have h1 := congrArg (Nat.cast : ℕ → ZMod q) r.norm
  have eq : (x : ZMod q)^2 = (a^2*y)^2 := by
    simp only [Nat.cast_pow, Nat.cast_add, Nat.cast_mul, ZMod.natCast_self, add_zero, ha] at h1
    rw [h1]; ring
  have hw : IsSquare (a^2*y) := (show IsSquare (a^2) from ⟨a, sq a⟩).mul hy
  rcases sq_eq_sq_iff_eq_or_eq_neg.mp eq with h | h
  · rwa [h]
  · rw [h, neg_eq_neg_one_mul]; exact hneg.mul hw

def value (s : Primes) := ∏ p ∈ s, p
def Seed (s : Primes) := ∀ p ∈ s, p.Prime

/-- The conic for the newly added prime comes from the seed norm itself. -/
theorem new_column (qprime : q.Prime) (hq : q % 4 = 1) (two : IsSquare (2 : ZMod q)) (fresh : q ∉ s)
    (hs : Seed s) (r : Ray (value s) q x y) : Column (insert q s) q ⟨1,y,x⟩ := by
  let _ : Fact q.Prime := ⟨qprime⟩
  refine ⟨⟨Nat.zero_lt_one, r.pos.2, r.pos.1⟩, ?_, ?_, ?_⟩
  · simpa [fresh, value, add_comm] using r.norm
  · intro l hl _ ha
    let _ : Fact l.Prime := ⟨hl⟩
    simp at ha
  · intro l hl
    rcases Finset.mem_insert.mp hl with rfl | hl
    · exact ⟨r.unit, ray_square r qprime hq two⟩
    · let _ : Fact l.Prime := ⟨hs l hl⟩
      have hh : l ∣ value s := Finset.dvd_prod_of_mem (fun a => a) hl
      have hx := (ZMod.natCast_eq_natCast_iff _ _ _).mpr (r.one.of_dvd hh)
      simp [residue, hx]

abbrev F := ZMod 2
abbrev V (k : ℕ) := Fin k → F

/-- A block on the selected classes, with an arbitrary upper left block.
The coordinates of T are pairing against these classes. -/
def Block (r d k : ℕ) : Prop :=
  ∃ (K : V r →ₗ[F] V d) (T : V d →ₗ[F] (V k × V k)) (W : V k →ₗ[F] V k)
    (j : (V k × V k) →ₗ[F] V d), Function.Injective K ∧
    (∀ x, T (K x) = 0) ∧ ∀ x y, T (j (x,y)) = (W x + y, x)

theorem cancel_block {r b k : ℕ} (h : Block r (b+2*k) k) : r ≤ b := by
  obtain ⟨K,T,W,j,hi,h0,hj⟩ := h
  have surj : Function.Surjective T := by
    rintro ⟨a,c⟩
    exact ⟨j (c, a - W c), by rw [hj, add_sub_cancel]⟩
  let U := K.codRestrict (LinearMap.ker T) fun x => LinearMap.mem_ker.mpr (h0 x)
  have hu : Function.Injective U := fun _ _ he => hi (congrArg Subtype.val he)
  have ub := LinearMap.finrank_le_finrank_of_injective hu
  have eq := T.finrank_range_add_finrank_ker
  rw [LinearMap.range_eq_top.mpr surj, finrank_top, Module.finrank_prod] at eq
  simp only [V, Module.finrank_pi, Fintype.card_fin] at ub eq
  omega

/-- Data for the Nagell–Lutz counterexample at 3 times 97. -/
theorem changed_symbol :
    (504:ℤ)^2 = (-3)^3 - 291^2*(-3) ∧
    ¬ ∃ z : ℤ, (z:ℚ) = ((3*(-3:ℚ)^2-291^2)/(2*504))^2-2*(-3) := by
  norm_num
  intro z hz
  have hz' : 3136 * z = 4703^2 + 6*3136 := by
    exact_mod_cast (show 3136 * (z:ℚ) = 4703^2 + 6*3136 by rw [hz]; norm_num)
  omega

theorem changed_symbol_73 :
    (1980:ℤ)^2 = (-144)^3 - 219^2*(-144) ∧
    ¬ ∃ z : ℤ, (z:ℚ) = ((3*(-144:ℚ)^2-219^2)/(2*1980))^2-2*(-144) := by
  norm_num
  intro z hz
  have hz' : 193600 * z = 58262689 := by
    exact_mod_cast (show 193600 * (z:ℚ) = 58262689 by rw [hz]; norm_num)
  omega

def Special (p : ℕ) := p % 16 = 9 ∧ (2 : ZMod p)^((p-1)/4) = 1

def HasColumn (s : Primes) (p : ℕ) := ∃ t, Column s p t

/-- Only selected primes require columns. The old seed is unrestricted. -/
structure Ready (s t : Primes) : Prop where
  seed : Seed s
  sub : t ⊆ s
  type : ∀ p ∈ t, Special p
  pair : ∀ p ∈ t, ∀ l ∈ s, l ≠ p → residue l p ∧ residue p l
  col : ∀ p ∈ t, HasColumn s p

def Below (s : Primes) (B : ℕ) := ∀ l ∈ s, l ≤ B

/-- Arithmetic prime-selection input. At most one old witness per (u,p)
must lift, even if many witnesses exist. -/
structure Step (B q : ℕ) : Prop where
  bigger : B < q
  prime : q.Prime
  type : Special q
  two : IsSquare (2 : ZMod q)
  pair : ∀ l ≤ B, l.Prime → residue l q ∧ residue q l
  norm : ∀ u, Seed u → Below u B → ∃ x y, Ray (value u) q x y
  lift : ∀ u, Seed u → Below u B → ∀ p ∈ u, Special p → HasColumn u p →
    ∃ t x y, Column u p t ∧ Lift u p q t x y

theorem adjoin {B : ℕ} (step : Step B q) (r : Ready s t) (hb : Below s B) :
    Ready (insert q s) (insert q t) := by
  have hq := step.bigger
  have hmod := step.type.1
  have hne : q ∉ s := fun h => hq.not_ge (hb q h)
  have pair (l : ℕ) (hl : l ∈ s) :=
    step.pair l (hb l hl) (r.seed l hl)
  refine ⟨?_, Finset.insert_subset_insert q r.sub, ?_, ?_, ?_⟩
  · intro p hp
    rcases Finset.mem_insert.mp hp with rfl | hp
    · exact step.prime
    · exact r.seed p hp
  · intro p hp
    rcases Finset.mem_insert.mp hp with rfl | hp
    · exact step.type
    · exact r.type p hp
  · intro p hp l hl h
    rcases Finset.mem_insert.mp hp with he | old
    · subst p
      exact pair l ((Finset.mem_insert.mp hl).resolve_left h)
    rcases Finset.mem_insert.mp hl with he | old'
    · subst l
      exact (pair p (r.sub old)).symm
    · exact r.pair p old l old' h
  · intro p hp
    rcases Finset.mem_insert.mp hp with rfl | hp
    · obtain ⟨x,y,h⟩ := step.norm s r.seed hb
      exact ⟨_, new_column step.prime (by omega) step.two hne r.seed h⟩
    · obtain ⟨w,x,y,hw,hl⟩ := step.lift s r.seed hb p (r.sub hp) (r.type p hp) (r.col p hp)
      exact ⟨_, transport (r.sub hp) step.prime hne hl hw r.seed⟩

def Selection : Prop := ∀ B : ℕ, ∃ q, Step B q

/-- A single sequence. Every old prime may be arbitrary up to the index of
the first selected prime. The selected indices may have gaps. -/
theorem simultaneous (sel : Selection) :
    ∃ P : ℕ → ℕ, StrictMono P ∧ (∀ i, (P i).Prime) ∧
      ∀ s u : Primes, Seed s → (∀ i ∈ u, Below s i) →
        Ready (s ∪ u.image P) (u.image P) ∧ Disjoint s (u.image P) := by
  classical
  let b : ℕ → ℕ := Nat.rec 0 fun _ v => (sel v).choose
  let P (i : ℕ) := b (i+1)
  have step (i : ℕ) : Step (b i) (P i) := (sel (b i)).choose_spec
  have mono : StrictMono b := strictMono_nat_of_lt_succ fun i => (step i).bigger
  refine ⟨P, fun _ _ h => mono (Nat.succ_lt_succ h), fun i => (step i).prime, ?_⟩
  intro s u hs below
  constructor
  · induction u using Finset.induction_on_max with
    | empty =>
      simp only [Finset.image_empty, Finset.union_empty]
      exact ⟨hs, by simp, by simp, by simp, by simp⟩
    | insert i u hi ih =>
      have hu : Below (s ∪ u.image P) (b i) := by
        intro l hl
        rcases Finset.mem_union.mp hl with h | h
        · exact (below i (by simp) l h).trans (mono.id_le i)
        · obtain ⟨j,hj,rfl⟩ := Finset.mem_image.mp h
          exact mono.monotone (Nat.succ_le_of_lt (hi j hj))
      rw [Finset.image_insert, Finset.union_insert]
      exact adjoin (step i) (ih (fun j hj => below j (Finset.mem_insert_of_mem hj))) hu
  · rw [Finset.disjoint_left]
    intro p hp ht
    obtain ⟨i,hi,rfl⟩ := Finset.mem_image.mp ht
    exact (step i).bigger.not_ge ((below i hi _ hp).trans (mono.id_le i))

/-- The arithmetic input is the dimension formula and pairing entries,
including vanishing on Kummer classes. -/
def PairingLaw (rank pureDim : ℕ → ℕ) : Prop :=
  ∀ s t : Primes, Ready (s ∪ t) t → Disjoint s t →
    pureDim (value (s ∪ t)) = pureDim (value s) + 2 * t.card ∧
    Block (rank (value (s ∪ t))) (pureDim (value (s ∪ t))) t.card

theorem seed_bound (sel : Selection) {rank pureDim : ℕ → ℕ} (law : PairingLaw rank pureDim) :
    ∃ P : ℕ → ℕ, StrictMono P ∧ (∀ i, (P i).Prime) ∧
      ∀ s u : Primes, Seed s → (∀ i ∈ u, Below s i) →
        let n := value s * ∏ i ∈ u, P i
        rank n ≤ pureDim (value s) ∧ pureDim n = pureDim (value s) + 2 * u.card := by
  obtain ⟨P,mono,hp,good⟩ := simultaneous sel
  refine ⟨P,mono,hp,?_⟩
  intro s u hs hu
  obtain ⟨hr,hd⟩ := good s u hs hu
  obtain ⟨dim,block⟩ := law s (u.image P) hr hd
  rw [dim] at block
  have ub := cancel_block block
  have eq : value (s ∪ u.image P) = value s * ∏ i ∈ u, P i := by
    unfold value
    rw [Finset.prod_union hd, Finset.prod_image mono.injective.injOn]
  rw [eq, Finset.card_image_of_injective _ mono.injective] at dim
  rw [eq] at ub
  exact ⟨ub, dim⟩

end EllipticRank.Seeds
