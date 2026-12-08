/-
  BitInstance.lean — the bit split as a concrete `BitProduct`.

  `BitSplit.lean` gave the bit-level split and proved that a row's
  completing set has the cardinality of its pair fibre; `ModelLink.lean`
  (section 33) proved the abstract link under the read-off hypothesis
  `zApart (mkZ a b) = a`.  This file closes the circle: the bit split is
  itself a `BitProduct`, with finite types and every structural hypothesis
  discharged, and on that instance `completes` is *definitionally* the bit
  relation — the pair fibre of `BitSplit`.

  The point of care is the `z`-glue.  Bit concatenation read position by
  position is the pointwise OR, which is *not* injective in either argument
  on full vectors (two vectors agreeing on a support can OR to the same
  value).  So the instance carries the full vectors and uses pointwise XOR
  for the `z`-glue: `zA s` and `zB t` have disjoint supports, their XOR is
  their OR, and XOR is cancellative — so `hzLeft`/`hzRight` hold on a finite
  `Z` (`Fin b → Bool`).  The `x`, `y` glues stay OR (only `z` needs the
  injectivity hypotheses).

  Proved here:

    * `vecXor_cancel_right`, `vecXor_cancel_left` — XOR cancellation.
    * `bitProduct` — the instance: A/B parts are padded full bit-vectors,
      `x`/`y` glue by OR, `z` glue by XOR, `f` is `x·y mod p` bit by bit.
    * `inM_iff_rel` — membership in the instance's relation is exactly the
      bit relation `rel` of `BitSplit`.
    * `completes_bitProduct_eq_pairFibre` — the chain's completing set on
      this instance has the cardinality of the pair fibre; with
      `BitSplit.completes_card_eq_pairFibre` this is the link, made
      concrete on a genuine `BitProduct`.
    * Toys: `b = 2`, `p = 3`, `Z_A = {1}`, `X_A = Y_A = {0}`.

  What this gives.  `BitProduct`'s hypotheses are satisfiable by the bit
  split with finite `Z`, so the abstract model of sections 33/38 is faithful:
  `completes` on the instance is the cube fibre that `D2Model`/`D4General`
  bound.  What it does not do: bound that fibre for arbitrary free-bit sets
  — that is the open `hScale`/wrap case, untouched here.

  Imports `BitSplit`, `Door4Chain`, `RectangleFibre`.  Audit: see
  bit_instance_audit.log (standard axioms, no sorryAx).
-/

import BitSplit
import Door4Chain
import RectangleFibre

open Classical

namespace BitInstance

open BitSplit Door4Chain RectangleFibre

variable {b p : ℕ}

/-- A full bit-vector of width `b`. -/
abbrev Vec (b : ℕ) := Fin b → Bool

/-- Pointwise XOR of full vectors. -/
def vecXor (u v : Vec b) : Vec b := fun i => u i != v i

/-- XOR is cancellative on the right. -/
theorem vecXor_cancel_right {u u' w : Vec b} (h : vecXor u w = vecXor u' w) : u = u' := by
  funext i
  have hi : (u i != w i) = (u' i != w i) := congrFun h i
  by_cases h1 : u i <;> by_cases h2 : u' i <;> by_cases h3 : w i <;> simp_all

/-- XOR is cancellative on the left. -/
theorem vecXor_cancel_left {w u u' : Vec b} (h : vecXor w u = vecXor w u') : u = u' := by
  funext i
  have hi : (w i != u i) = (w i != u' i) := congrFun h i
  by_cases h1 : u i <;> by_cases h2 : u' i <;> by_cases h3 : w i <;> simp_all

/-- The bit split as a `BitProduct`: the A and B parts are the padded
bit-vectors, the `x`/`y` glues are pointwise OR (bit concatenation read
position by position), the `z` glue is pointwise XOR so that it is
injective in each argument, and `f` is `x·y mod p` read bit by bit. -/
noncomputable def bitProduct (XA YA ZA : Finset (Fin b)) (p : ℕ) :
    BitProduct (ASide XA YA ZA) (BSide XA YA ZA) (Vec b) (Vec b) (Vec b) where
  xA s := s.1.val
  yA s := s.2.1.val
  zA s := s.2.2.val
  xB t := t.1.val
  yB t := t.2.1.val
  zB t := t.2.2.val
  mkX u v := fun i => u i || v i
  mkY u v := fun i => u i || v i
  mkZ u v := vecXor u v
  f u v := fun i => (Nat.ofBits u * Nat.ofBits v % p).testBit i
  hdet := by
    intro s₁ s₂ hx hy hz
    have hx' : s₁.1 = s₂.1 := Subtype.ext hx
    have hy' : s₁.2.1 = s₂.2.1 := Subtype.ext hy
    have hz' : s₁.2.2 = s₂.2.2 := Subtype.ext hz
    exact Prod.ext hx' (Prod.ext hy' hz')
  hdetB := by
    intro t₁ t₂ hx hy hz
    have hx' : t₁.1 = t₂.1 := Subtype.ext hx
    have hy' : t₁.2.1 = t₂.2.1 := Subtype.ext hy
    have hz' : t₁.2.2 = t₂.2.2 := Subtype.ext hz
    exact Prod.ext hx' (Prod.ext hy' hz')
  hzLeft := fun z z' w h => vecXor_cancel_right h
  hzRight := fun w z z' h => vecXor_cancel_left h

/-- On disjoint supports OR and XOR agree. -/
private theorem or_eq_bne {a c : Bool} (h : a = false ∨ c = false) : (a || c) = (a != c) := by
  rcases h with h | h <;> simp [h]

/-- **The instance's relation is the bit relation.** -/
theorem inM_iff_rel (XA YA ZA : Finset (Fin b)) (s : ASide XA YA ZA) (t : BSide XA YA ZA) :
    InM (bitProduct XA YA ZA p) s t ↔ rel (p := p) XA YA ZA s t := by
  constructor
  · intro h i
    have hi := congrFun h i
    simp only [bitProduct, vecXor] at hi
    have hx : Nat.ofBits (glue s.1 t.1) = Nat.ofBits (fun i => s.1.val i || t.1.val i) :=
      rfl
    have hy : Nat.ofBits (glue s.2.1 t.2.1) = Nat.ofBits (fun i => s.2.1.val i || t.2.1.val i) :=
      rfl
    simp only [glue]
    rw [hx, hy, ← hi]
    exact or_eq_bne (by
      by_cases hm : i ∈ ZA
      · exact Or.inr (t.2.2.property i (by simpa using hm))
      · exact Or.inl (s.2.2.property i hm))
  · intro h
    funext i
    have hi := h i
    have hx : Nat.ofBits (glue s.1 t.1) = Nat.ofBits (fun i => s.1.val i || t.1.val i) :=
      rfl
    have hy : Nat.ofBits (glue s.2.1 t.2.1) = Nat.ofBits (fun i => s.2.1.val i || t.2.1.val i) :=
      rfl
    simp only [bitProduct, vecXor]
    rw [hx, hy] at hi
    rw [← hi]
    simp only [glue]
    exact (or_eq_bne (by
      by_cases hm : i ∈ ZA
      · exact Or.inr (t.2.2.property i (by simpa using hm))
      · exact Or.inl (s.2.2.property i hm))).symm

/-- **The link on the instance.**  The chain's completing set on the bit
`BitProduct` has the cardinality of the pair fibre. -/
theorem completes_bitProduct_eq_pairFibre (XA YA ZA : Finset (Fin b)) (s : ASide XA YA ZA) :
    (completes (InM (bitProduct XA YA ZA p)) s).card
      = (pairFibre (p := p) XA YA ZA s).card := by
  classical
  have hset : (Finset.univ.filter (fun t : BSide XA YA ZA =>
        InM (bitProduct XA YA ZA p) s t))
      = (Finset.univ.filter (fun t : BSide XA YA ZA =>
        rel (p := p) XA YA ZA s t)) := by
    apply Finset.filter_congr
    intro t _
    exact inM_iff_rel XA YA ZA s t
  rw [completes, hset]
  exact completes_card_eq_pairFibre XA YA ZA s

/-- The one-sided form: the completing set is at most the pair fibre. -/
theorem completes_bitProduct_le_pairFibre (XA YA ZA : Finset (Fin b)) (s : ASide XA YA ZA) :
    (completes (InM (bitProduct XA YA ZA p)) s).card
      ≤ (pairFibre (p := p) XA YA ZA s).card :=
  (completes_bitProduct_eq_pairFibre XA YA ZA s).le

/-! ## Toys -/

/-- `b = 2`, `p = 3`, `X_A = Y_A = {0}`, `Z_A = {1}`: the link holds on the
instance for every row. -/
theorem toy_two_bits
    (s : ASide ({0} : Finset (Fin 2)) ({0} : Finset (Fin 2)) ({1} : Finset (Fin 2))) :
    (completes (InM (bitProduct ({0} : Finset (Fin 2)) ({0} : Finset (Fin 2))
        ({1} : Finset (Fin 2)) 3)) s).card
      = (pairFibre (p := 3) ({0} : Finset (Fin 2)) ({0} : Finset (Fin 2))
          ({1} : Finset (Fin 2)) s).card :=
  completes_bitProduct_eq_pairFibre _ _ _ s

end BitInstance
