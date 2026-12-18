import Init.Grind.Module.Basic
import Init.Grind.Ring.Basic

/-!
# Mechanism of the AP-chain relation-matrix effect at m = 2: the three formal facts behind `PROTOCOL.md`

Zero dependencies: core Lean 4 only (toolchain `leanprover/lean4:v4.35.0`), through the `Lean.Grind`
algebraic structures (`AddCommGroup`, `Field`) that core ships for the `grind` tactic. No Mathlib, so
there is no `Finset`, no `Module`, no dimension: every statement is phrased with explicit objects
(points of an abelian group; rows as functions `Fin n → K`; spans as finite lists of coefficients).

Scope (`research/prime_correlated_la_ap_mechanism_20261215`, draft PR isogeny-labs/crypto#8538):

1. **The 4-term derived relation** (`derived_four_term`). If `T = P₁ − P₂` with `P₁, P₂` in the factor
   base and `R_{j+1} = R_j + T`, then every 2-term relation `R_j = P_a + P_b` yields the 4-term relation
   `R_{j+1} = P_a + P_b + P₁ − P₂`.
2. **Same-sign sharing needs the difference set** (`consecutive_same_sign_needs_diff`,
   `not_in_diffset_forbids_same_sign_sharing`). If consecutive targets `R_j`, `R_{j+1} = R_j + T` have
   weight-2 rows sharing a factor-base point *with the same sign*, then `T = τ'P_{b'} − τP_b` is a signed
   pair sum of two factor-base points, i.e. `T` lies in the difference set `D`. Hence `T ∉ D` forbids
   lag-1 linkage — the hypothesis `H1` of the brief, which the experiment falsifies as a mechanism.
3. **Rank preservation under derived rows** (`row_space_unchanged_by_derived_row`). With `T` adjoined as a
   column, the 2-term row of `R_{j+1}` with the `T` entry (`r' = e_a + e_b + e_t`) and the step's own
   relation row (`τ = e_t − e_{P₁} + e_{P₂}`) imply the 4-term row `d = e_a + e_b + e_{P₁} − e_{P₂}`
   (`d = r' − τ`), and adjoining an implied row leaves the row space unchanged.
4. **Affine carrier** (`ap_carrier_affine_image`, `ap_carrier_in_span_of_two`,
   `ap_carrier_homogenized_in_span_of_two`). The walk coefficients `(a_j, b_j) = (a_0 + j·a_T, b_0 + j·b_T)`
   are the image of an affine map `j ↦ c + j·d`, so the `G`/`Q` block of an AP relation matrix lies in the
   (linear) span of the two vectors `(a_0, b_0)`, `(a_T, b_T)`: its rank is at most 2. The brief's bound
   "2 + 1" follows a fortiori; the tight bound is 2.
5. **Valid carriers add at most one rank** (`null_vector_point_identity`). If every row `row r` of a
   matrix is a true relation, `Σ_i row r i · κ_i = ε_r · k_r` (the point identity in `⟨G⟩`, with `κ` the
   scalars of the factor base and `k_r` the scalar of the row's target), then every left-null vector `y`
   satisfies `Σ_r y_r ε_r k_r = 0`. For a valid carrier `g = k − x·q` this makes the two carrier
   conditions on a null vector dependent (`y·g = −x·(y·q)`): `rank_gain ≤ 1` for every valid carrier.

**Recorded gaps, not proved here.** (a) "Rank" itself needs dimension theory (Mathlib); statements are
phrased as row-space (span) inclusions. (b) The claim that *every* left-null vector of an AP factor-base
block is orthogonal to `1` and to the index vector `ι` (which would give `rank_gain = 0` for the affine
carrier in every cell) needs the cycle structure of the signed-graph null space; the measurement shows
`rank_gain = 0` in most cells and `1` in some, and item 5 is what is proved. (c) `F_r` for prime `r` is
not constructed here; the lemmas hold over any `Lean.Grind.Field`. (d) The instance `A = E(F_p)` is not
constructed; the point lemmas hold over any `AddCommGroup`.
-/
set_option autoImplicit false
set_option linter.unusedSectionVars false

namespace ApMechanism

open Lean.Grind

/-! ### 1. Points: the 4-term derived relation and the difference set -/

section Points

variable {A : Type} [AddCommGroup A]

/-- Local `Std` instances so that `ac_rfl` re-associates and commutes `+`. -/
instance : Std.Associative (α := A) (· + ·) := ⟨AddCommMonoid.add_assoc⟩
instance : Std.Commutative (α := A) (· + ·) := ⟨AddCommMonoid.add_comm⟩

theorem sub_eq (a b : A) : a - b = a + -b := AddCommGroup.sub_eq_add_neg a b

/-- `a + b = c` gives `a = c − b`. -/
theorem add_eq_sub_left (a b c : A) (h : a + b = c) : a = c - b := by
  rw [sub_eq]
  calc
    a = a + (b + -b) := by rw [AddCommGroup.add_neg_cancel, AddCommMonoid.add_zero]
    _ = (a + b) + -b := (AddCommMonoid.add_assoc a b (-b)).symm
    _ = c + -b := by rw [h]

/-- **The 4-term derived relation** (the brief's first Lean item): `T = P₁ − P₂`, `R_{j+1} = R_j + T` and
`R_j = P_a + P_b` imply `R_{j+1} = P_a + P_b + P₁ − P₂`. -/
theorem derived_four_term (T P₁ P₂ R R' Pa Pb : A) (hT : T = P₁ - P₂) (hR' : R' = R + T)
    (hR : R = Pa + Pb) : R' = Pa + Pb + P₁ - P₂ := by
  rw [hR', hT, hR]
  simp only [sub_eq]
  ac_rfl

/-- Signs, acting on points. -/
inductive Sign where
  | pos : Sign
  | neg : Sign

/-- `σ.act P` is `P` or `−P`. -/
def Sign.act : Sign → A → A
  | .pos, P => P
  | .neg, P => -P

/-- `T` is a signed pair sum of two elements of `V`: the difference set `D = {±P ± P' : P, P' ∈ V}`
-- (`P = P'` allowed, as in `PROTOCOL.md`). -/
def InDiffSet (V : A → Prop) (T : A) : Prop :=
  ∃ P Q, V P ∧ V Q ∧ (T = P + Q ∨ T = P - Q ∨ T = -P + Q ∨ T = -P - Q)

/-- **Same-sign sharing needs the difference set.** Consecutive targets `R_j = R`, `R_{j+1} = R'` with
weight-2 rows that share the point `P_c` *with the same sign* `σ` force `T = τ'.act P_{b'} − τ.act P_b`,
a signed pair sum of two factor-base points. -/
theorem consecutive_same_sign_needs_diff (V : A → Prop) (T R R' Pc Pb Pb' : A) (σ τ τ' : Sign)
    (hR' : R' = R + T) (hR : R = σ.act Pc + τ.act Pb) (hR'2 : R' = σ.act Pc + τ'.act Pb')
    (hVb : V Pb) (hVb' : V Pb') : InDiffSet V T := by
  have key : T + (σ.act Pc + τ.act Pb) = σ.act Pc + τ'.act Pb' :=
    calc
      T + (σ.act Pc + τ.act Pb) = (σ.act Pc + τ.act Pb) + T := AddCommMonoid.add_comm _ _
      _ = R + T := by rw [hR]
      _ = R' := hR'.symm
      _ = σ.act Pc + τ'.act Pb' := hR'2
  have ht2 : T + τ.act Pb = τ'.act Pb' := by
    apply (AddCommGroup.add_left_inj (σ.act Pc)).mp
    rw [show T + τ.act Pb + σ.act Pc = T + (σ.act Pc + τ.act Pb) from by ac_rfl, key]
    ac_rfl
  have ht : T = τ'.act Pb' - τ.act Pb := add_eq_sub_left _ _ _ ht2
  refine ⟨Pb', Pb, hVb', hVb, ?_⟩
  simp only [sub_eq]
  cases τ <;> cases τ' <;> simp only [Sign.act, sub_eq] at ht
  · exact Or.inr (Or.inl ht)
  · exact Or.inr (Or.inr (Or.inr ht))
  · rw [AddCommGroup.neg_neg] at ht; exact Or.inl ht
  · rw [AddCommGroup.neg_neg] at ht; exact Or.inr (Or.inr (Or.inl ht))

/-- Contrapositive, in the form the protocol uses: `T ∉ D` forbids same-sign sharing at lag 1. -/
theorem not_in_diffset_forbids_same_sign_sharing (V : A → Prop) (T R R' Pc Pb Pb' : A) (σ τ τ' : Sign)
    (hR' : R' = R + T) (hR : R = σ.act Pc + τ.act Pb) (hR'2 : R' = σ.act Pc + τ'.act Pb')
    (hVb : V Pb) (hVb' : V Pb') (hT : ¬ InDiffSet V T) : False :=
  hT (consecutive_same_sign_needs_diff V T R R' Pc Pb Pb' σ τ τ' hR' hR hR'2 hVb hVb')

end Points

/-! ### 2. Rows over a field: spans as finite coefficient lists -/

section Rows

variable {K : Type} [Field K] {n : Nat}

/-- A row of the relation matrix: one coefficient per column. -/
abbrev Row (K : Type) (n : Nat) := Fin n → K

/-- Rows form an abelian group, pointwise (core Lean 4 has no `Pi` algebra instances). -/
instance : Zero (Row K n) := ⟨fun _ => 0⟩
instance : Add (Row K n) := ⟨fun f g j => f j + g j⟩
instance : Neg (Row K n) := ⟨fun f j => -(f j)⟩
instance : Sub (Row K n) := ⟨fun f g j => f j - g j⟩

instance : AddCommMonoid (Row K n) where
  add_zero := by intro a; funext j; exact AddCommMonoid.add_zero (a j)
  add_comm := by intro a b; funext j; exact AddCommMonoid.add_comm (a j) (b j)
  add_assoc := by intro a b c; funext j; exact AddCommMonoid.add_assoc (a j) (b j) (c j)

instance : AddCommGroup (Row K n) where
  neg_add_cancel := by intro a; funext j; exact AddCommGroup.neg_add_cancel (a j)
  sub_eq_add_neg := by intro a b; funext j; exact AddCommGroup.sub_eq_add_neg (a j) (b j)

/-- Local `Std` instances so that `ac_rfl` re-associates and commutes `+` on rows. -/
instance : Std.Associative (α := Row K n) (· + ·) := ⟨AddCommMonoid.add_assoc⟩
instance : Std.Commutative (α := Row K n) (· + ·) := ⟨AddCommMonoid.add_comm⟩

/-- The unit row at column `i`. -/
def e (i : Fin n) : Row K n := fun j => if j = i then 1 else 0

/-- `lcomb c k S`: the linear combination `Σ_{i < k} c i • S[i]` of the first `k` rows of `S`, with the
coefficient stream `c : Nat → K`. -/
def lcomb (c : Nat → K) : (k : Nat) → List (Row K n) → Row K n
  | 0, _ => 0
  | _ + 1, [] => 0
  | k + 1, r :: S => (fun j => c 0 * r j) + lcomb (fun i => c (i + 1)) k S

/-- `y` lies in the row space of the list `S`. -/
def InSpan (S : List (Row K n)) (y : Row K n) : Prop := ∃ c, lcomb c S.length S = y

theorem lcomb_cons (c : Nat → K) (k : Nat) (r : Row K n) (S : List (Row K n)) :
    lcomb c (k + 1) (r :: S) = (fun j => c 0 * r j) + lcomb (fun i => c (i + 1)) k S := rfl

theorem lcomb_add (c d : Nat → K) (k : Nat) (S : List (Row K n)) :
    lcomb (fun i => c i + d i) k S = lcomb c k S + lcomb d k S := by
  induction k generalizing S c d with
  | zero => funext j; show (0:K) = 0 + 0; grind
  | succ k ih =>
    cases S with
    | nil => funext j; show (0:K) = 0 + 0; grind
    | cons r S =>
      rw [lcomb_cons, lcomb_cons, lcomb_cons,
        ih (S := S) (c := fun i => c (i + 1)) (d := fun i => d (i + 1))]
      funext j
      show (c 0 + d 0) * r j + (lcomb (fun i => c (i + 1)) k S j + lcomb (fun i => d (i + 1)) k S j)
        = c 0 * r j + lcomb (fun i => c (i + 1)) k S j + (d 0 * r j + lcomb (fun i => d (i + 1)) k S j)
      grind

theorem lcomb_smul (a : K) (c : Nat → K) (k : Nat) (S : List (Row K n)) :
    lcomb (fun i => a * c i) k S = (fun j => a * lcomb c k S j) := by
  induction k generalizing S c with
  | zero => funext j; show (0:K) = a * 0; grind
  | succ k ih =>
    cases S with
    | nil => funext j; show (0:K) = a * 0; grind
    | cons r S =>
      rw [lcomb_cons, lcomb_cons, ih (S := S) (c := fun i => c (i + 1))]
      funext j
      show a * c 0 * r j + a * lcomb (fun i => c (i + 1)) k S j
        = a * (c 0 * r j + lcomb (fun i => c (i + 1)) k S j)
      grind

theorem lcomb_congr {c d : Nat → K} (k : Nat) (S : List (Row K n)) (h : ∀ i, c i = d i) :
    lcomb c k S = lcomb d k S := by
  induction k generalizing S c d with
  | zero => rfl
  | succ k ih =>
    cases S with
    | nil => rfl
    | cons r S =>
      rw [lcomb_cons, lcomb_cons, h 0,
        ih (S := S) (c := fun i => c (i + 1)) (d := fun i => d (i + 1)) (fun i => h (i + 1))]

theorem lcomb_zero (k : Nat) (S : List (Row K n)) : lcomb (fun _ => (0:K)) k S = 0 :=
  calc
    lcomb (fun _ => 0) k S = lcomb (fun i => 0 * 1) k S := lcomb_congr k S (fun i => by
      show (0:K) = 0 * 1; grind)
    _ = (fun j => (0:K) * lcomb (fun _ => 1) k S j) := lcomb_smul 0 (fun _ => 1) k S
    _ = 0 := by funext j; show (0:K) * lcomb (fun _ => 1) k S j = 0; grind

/-- Rows of a list lie in its row space. -/
theorem mem_span_of_mem {S : List (Row K n)} {r : Row K n} (hr : r ∈ S) : InSpan S r := by
  induction S with
  | nil => cases hr
  | cons s S ih =>
    rcases List.mem_cons.mp hr with h | h
    · subst h
      refine ⟨fun i => if i = 0 then 1 else 0, ?_⟩
      rw [List.length_cons, lcomb_cons,
        lcomb_congr _ S (fun i => (by simp : (fun i => if i + 1 = 0 then (1:K) else 0) i = (fun _ => 0) i)),
        lcomb_zero]
      funext j
      show (1:K) * r j + (0:K) = r j
      grind
    · rcases ih h with ⟨c, hc⟩
      refine ⟨fun i => if i = 0 then 0 else c (i - 1), ?_⟩
      rw [List.length_cons, lcomb_cons,
        lcomb_congr _ S (fun i => (by simp : (fun i => if i + 1 = 0 then (0:K) else c (i + 1 - 1)) i = c i))]
      funext j
      show (0:K) * s j + lcomb c S.length S j = r j
      rw [Lean.Grind.Semiring.zero_mul, AddCommMonoid.zero_add]
      exact congrFun hc j

/-- Adjoining a row already in the row space leaves the row space unchanged (rank preservation). -/
theorem span_insert_of_mem {S : List (Row K n)} {d : Row K n} (hd : InSpan S d) (y : Row K n) :
    InSpan (d :: S) y ↔ InSpan S y := by
  constructor
  · rintro ⟨c, hc⟩
    rcases hd with ⟨e, he⟩
    rw [List.length_cons, lcomb_cons] at hc
    refine ⟨fun i => c 0 * e i + c (i + 1), ?_⟩
    rw [← hc, lcomb_add, lcomb_smul, he]
  · rintro ⟨c, hc⟩
    refine ⟨fun i => if i = 0 then 0 else c (i - 1), ?_⟩
    rw [List.length_cons, lcomb_cons,
      lcomb_congr _ S (fun i => (by simp : (fun i => if i + 1 = 0 then (0:K) else c (i + 1 - 1)) i = c i))]
    funext j
    show (0:K) * d j + lcomb c S.length S j = y j
    rw [Lean.Grind.Semiring.zero_mul, AddCommMonoid.zero_add]
    exact congrFun hc j

end Rows

/-! ### 3. Rank preservation under derived rows -/

section Derived

variable {K : Type} [Field K] {n : Nat}

/-- The 2-term row of `R_j` with the `T` column set to 1: `R_{j+1} = P_a + P_b + T`. -/
def rowWithT (a b t : Fin n) : Row K n := e a + e b + e t

/-- The step's own relation row: `T − P₁ + P₂ = 0`. -/
def stepRow (t p₁ p₂ : Fin n) : Row K n := e t - e p₁ + e p₂

/-- The 4-term derived row: `R_{j+1} = P_a + P_b + P₁ − P₂`. -/
def derivedRow (a b p₁ p₂ : Fin n) : Row K n := e a + e b + e p₁ - e p₂

/-- The derived row is `r' − τ`: implied by the 2-term row (with the `T` entry) and the step's relation. -/
theorem derivedRow_eq (a b t p₁ p₂ : Fin n) :
    (derivedRow a b p₁ p₂ : Row K n) = rowWithT a b t - stepRow t p₁ p₂ := by
  have hneg : (-(stepRow t p₁ p₂) : Row K n) = (-(e t)) + e p₁ + -(e p₂) := by
    rw [stepRow, AddCommGroup.sub_eq_add_neg, AddCommGroup.neg_add, AddCommGroup.neg_add,
      AddCommGroup.neg_neg]
  rw [derivedRow, rowWithT, AddCommGroup.sub_eq_add_neg (e a + e b + e t) (stepRow t p₁ p₂), hneg]
  have step1 : ∀ x y z u v : Row K n,
      (x + y + z) + (-(z) + u + -(v)) = ((x + y) + (z + -(z))) + (u + -(v)) := by
    intro x y z u v; ac_rfl
  calc
    (e a + e b + e p₁) - e p₂ = (e a + e b) + (e p₁ + -(e p₂)) := by
      rw [@AddCommGroup.sub_eq_add_neg (Row K n) _ (e a + e b + e p₁) (e p₂),
        @AddCommMonoid.add_assoc (Row K n) _ (e a + e b) (e p₁) (-(e p₂))]
    _ = ((e a + e b) + (e t + -(e t))) + (e p₁ + -(e p₂)) := by
      rw [@AddCommGroup.add_neg_cancel (Row K n) _ (e t), @AddCommMonoid.add_zero (Row K n) _ (e a + e b)]
    _ = (e a + e b + e t) + (-(e t) + e p₁ + -(e p₂)) := (step1 _ _ _ _ _).symm

/-- Rank preservation: adjoining the derived 4-term row to a row list that already contains the 2-term row
with the `T` column and the step's relation row leaves the row space unchanged. -/
theorem row_space_unchanged_by_derived_row (S : List (Row K n)) (a b t p₁ p₂ : Fin n) (y : Row K n) :
    InSpan (derivedRow a b p₁ p₂ :: rowWithT a b t :: stepRow t p₁ p₂ :: S) y ↔
      InSpan (rowWithT a b t :: stepRow t p₁ p₂ :: S) y := by
  have hmem : InSpan (rowWithT a b t :: stepRow t p₁ p₂ :: S) (derivedRow a b p₁ p₂) := by
    refine ⟨fun i => if i = 0 then 1 else if i = 1 then -1 else 0, ?_⟩
    rw [List.length_cons, List.length_cons, lcomb_cons, lcomb_cons,
      lcomb_congr _ S (fun i => (by simp :
        (fun i => if i + 1 + 1 = 0 then (1:K) else if i + 1 + 1 = 1 then -1 else 0) i = (fun _ => 0) i)),
      lcomb_zero]
    rw [derivedRow_eq]
    funext j
    show (1:K) * rowWithT a b t j + (-1 * stepRow t p₁ p₂ j + 0) = rowWithT a b t j - stepRow t p₁ p₂ j
    grind
  rw [span_insert_of_mem hmem]

end Derived

/-! ### 4. Affine carrier -/

section Carrier

variable {K : Type} [Field K]

/-- The walk coefficients of an AP chain are the image of an affine map `j ↦ c + j • d`. -/
theorem ap_carrier_affine_image (a₀ aT b₀ bT j : K) :
    ∃ c d : K × K, (a₀ + j * aT, b₀ + j * bT) = (c.1 + j * d.1, c.2 + j * d.2) :=
  ⟨(a₀, b₀), (aT, bT), by grind⟩

/-- ... and hence lie in the (linear) span of the two vectors `(a₀, b₀)`, `(aT, bT)`: rank at most 2. -/
theorem ap_carrier_in_span_of_two (a₀ aT b₀ bT j : K) :
    ∃ α β : K, (a₀ + j * aT, b₀ + j * bT) = (α * a₀ + β * aT, α * b₀ + β * bT) :=
  ⟨1, j, by grind⟩

/-- Homogenized by the constant column: `(1, a_j, b_j)` lies in the span of `(1, a₀, b₀)` and `(0, aT, bT)`,
so the `G`/`Q` block augmented by the constant column still has rank at most 2 (the brief's "2 + 1" is a
fortiori). -/
theorem ap_carrier_homogenized_in_span_of_two (a₀ aT b₀ bT j : K) :
    ∃ α β : K, (1:K) = α * 1 + β * 0 ∧ a₀ + j * aT = α * a₀ + β * aT ∧
      b₀ + j * bT = α * b₀ + β * bT :=
  ⟨1, j, by grind⟩

end Carrier

/-! ### 5. Valid carriers: the point identity makes the carrier conditions dependent -/

section PointIdentity

variable {K : Type} [Field K]

/-- Sum of `f` over a list of indices (there is no `Finset` in core Lean 4). -/
def lsum {α : Type} (l : List α) (f : α → K) : K := l.foldr (fun i acc => f i + acc) 0

theorem lsum_nil {α : Type} (f : α → K) : lsum [] f = 0 := rfl

theorem lsum_cons {α : Type} (i : α) (l : List α) (f : α → K) : lsum (i :: l) f = f i + lsum l f := rfl

theorem lsum_mul {α : Type} (a : K) (l : List α) (f : α → K) :
    lsum l (fun i => a * f i) = a * lsum l f := by
  induction l with
  | nil => show (0:K) = a * 0; grind
  | cons i l ih => rw [lsum_cons, lsum_cons, ih]; grind

theorem lsum_add {α : Type} (l : List α) (f g : α → K) :
    lsum l (fun i => f i + g i) = lsum l f + lsum l g := by
  induction l with
  | nil => show (0:K) = 0 + 0; grind
  | cons i l ih => rw [lsum_cons, lsum_cons, lsum_cons, ih]; grind

theorem lsum_congr {α : Type} {l : List α} {f g : α → K} (h : ∀ i ∈ l, f i = g i) : lsum l f = lsum l g := by
  induction l with
  | nil => rfl
  | cons i l ih =>
    rw [lsum_cons, lsum_cons, ih (fun j hj => h j (List.mem_cons_of_mem _ hj)), h i (List.mem_cons_self ..)]

theorem lsum_const_zero {α : Type} (l : List α) : lsum l (fun _ => (0:K)) = 0 := by
  induction l with
  | nil => rfl
  | cons i l ih => rw [lsum_cons, ih]; grind

theorem lsum_swap {α β : Type} (l : List α) (l' : List β) (f : α → β → K) :
    lsum l (fun i => lsum l' (fun r => f i r)) = lsum l' (fun r => lsum l (fun i => f i r)) := by
  induction l with
  | nil => show (0:K) = lsum l' (fun _ => (0:K)); rw [lsum_const_zero]
  | cons i l ih =>
    rw [lsum_cons, ih]
    simp only [lsum_cons, ← lsum_add]

/-- Pointwise weighted sum of a family of rows over the index list `l`. -/
def wsum {m n : Nat} (l : List (Fin m)) (y : Fin m → K) (row : Fin m → Row K n) : Row K n :=
  fun j => lsum l (fun r => y r * row r j)

/-- Evaluation of a row on the scalars `κ` of the columns. -/
def eval {n : Nat} (l : List (Fin n)) (κ : Fin n → K) (r : Row K n) : K :=
  lsum l (fun i => r i * κ i)

/-- **Point identity.** If every row is a true relation, `eval κ (row r) = ε r * k r` (the row's signed
sum is the `ε r`-multiple of its target, whose scalar in `⟨G⟩` is `k r`), and `y` is a left-null vector
(`Σ_r y r • row r = 0`), then `Σ_r y r * ε r * k r = 0`. -/
theorem null_vector_point_identity {m n : Nat} (row : Fin m → Row K n) (eps k : Fin m → K) (κ : Fin n → K)
    (y : Fin m → K)
    (hrel : ∀ r, eval (List.finRange n) κ (row r) = eps r * k r)
    (hnull : wsum (List.finRange m) y row = 0) :
    lsum (List.finRange m) (fun r => y r * eps r * k r) = 0 := by
  have h0 : eval (List.finRange n) κ (wsum (List.finRange m) y row) = 0 := by
    rw [hnull]
    show lsum (List.finRange n) (fun i => (0:K) * κ i) = 0
    rw [lsum_mul]
    grind
  simp only [eval, wsum] at h0
  -- push the factor κ i under the inner sum
  have h1 : ∀ i : Fin n, lsum (List.finRange m) (fun r => y r * row r i) * κ i
      = lsum (List.finRange m) (fun r => y r * (row r i * κ i)) := by
    intro i
    have h := lsum_mul (κ i) (List.finRange m) (fun r => y r * row r i)
    have h' : ∀ r ∈ List.finRange m, κ i * (y r * row r i) = y r * (row r i * κ i) := by
      intro r _; grind
    rw [lsum_congr h'] at h
    have h2 : (lsum (List.finRange m) (fun r => y r * row r i)) * κ i
        = κ i * lsum (List.finRange m) (fun r => y r * row r i) := by grind
    rw [h2, h]
  rw [lsum_congr (fun i _ => h1 i), lsum_swap] at h0
  rw [← h0]
  apply lsum_congr
  intro r _
  have hr := hrel r
  rw [eval] at hr
  rw [lsum_mul, hr]
  grind

end PointIdentity

end ApMechanism

#print axioms ApMechanism.derived_four_term
#print axioms ApMechanism.consecutive_same_sign_needs_diff
#print axioms ApMechanism.not_in_diffset_forbids_same_sign_sharing
#print axioms ApMechanism.row_space_unchanged_by_derived_row
#print axioms ApMechanism.ap_carrier_affine_image
#print axioms ApMechanism.ap_carrier_in_span_of_two
#print axioms ApMechanism.ap_carrier_homogenized_in_span_of_two
#print axioms ApMechanism.null_vector_point_identity
