/-
  MpModel.lean — the multiplication relation as a constraint system, and its
  solution count.

  The model. The terminals of M_p are the b bits of x, the b bits of y and
  the b bits of z: `Var b = Fin b ⊕ Fin b ⊕ Fin b`. An assignment is a point
  of M_p when its z-bits are the bits of `x · y mod p`, with x and y read
  from their bits (`IsMp`). No assumption on p: the count below holds for
  every modulus.

  Proved here:
    * `card_mp` — M_p has exactly `2 ^ (2 * b)` points: one per pair (x, y).
    * `mpConstraint`, `sat_mpConstraint` — a single constraint on all the
      terminals whose solutions are exactly the points of M_p.
    * `card_sat_of_model` — every constraint system whose solutions are
      exactly the points of M_p has `2 ^ (2 * b)` solutions. This is the
      `hsol` hypothesis of Door4Classes.door1_closed_of_tree_decomposition.
    * `door1_closed_of_mp` — the door-4 chain for the model: for every
      constraint system with the solutions of M_p and every tree
      decomposition of its scope cliques, `hfib` and `hdisp` give
      `¬ (w ≤ b / 3)`. The count is discharged; the two hypotheses that
      remain are the open ones.
    * `check_b3_mp` — at b = 3, p = 7: 64 points, by kernel reduction.

  What is shown and what is not. The split of the terminals into sides and
  a bag is left to the tree decomposition (BridgeSep), and so is the
  coverage of the variables; `hfib` is hScale through the assembly and the
  dispatches, and `hdisp` the rectangle bound on the non-`Good`
  rectangles. Neither is discharged here, and neither is a consequence of
  the count.

  Checked like Door4Classes.lean, with Door4Classes.olean compiled after
  Door4Network.olean. Audit: mp_model_audit.log (standard axioms, no
  sorryAx).
-/

import Door4Classes

open Classical Bridge0 BagSeparator BridgeSep Door4FromFibres RectangleFibre Door4Network
  Door4Classes

namespace MpModel

/-- The terminals of the multiplication relation: the bits of `x`, the bits
of `y` and the bits of `z`. An ordinary definition, not an abbreviation:
instance search does not unfold it, so the instances below are the ones
Door4Classes's statement carries for an abstract type of terminals. -/
def Var (b : ℕ) : Type := Fin b ⊕ Fin b ⊕ Fin b

instance {b : ℕ} : Fintype (Var b) := inferInstanceAs (Fintype (Fin b ⊕ Fin b ⊕ Fin b))

/-- The x-bits of an assignment. -/
def xpart {b : ℕ} (z : Var b → Bool) : Fin b → Bool := fun i => z (Sum.inl i)

/-- The y-bits of an assignment. -/
def ypart {b : ℕ} (z : Var b → Bool) : Fin b → Bool := fun i => z (Sum.inr (Sum.inl i))

/-- The z-bits of an assignment. -/
def zpart {b : ℕ} (z : Var b → Bool) : Fin b → Bool := fun i => z (Sum.inr (Sum.inr i))

/-- The point of `M_p` with inputs `X` and `Y`: its z-register holds the
bits of `x · y mod p`. -/
def mk {b : ℕ} (p : ℕ) (X Y : Fin b → Bool) : Fin b ⊕ Fin b ⊕ Fin b → Bool
  | Sum.inl i => X i
  | Sum.inr (Sum.inl i) => Y i
  | Sum.inr (Sum.inr i) => (Nat.ofBits X * Nat.ofBits Y % p).testBit i

/-- An assignment is a point of `M_p` when its z-bits are the bits of
`x · y mod p`. (Stated with a `∀` so that it is decidable.) -/
def IsMp {b : ℕ} (p : ℕ) (z : Var b → Bool) : Prop :=
  ∀ i : Fin b, zpart z i = (Nat.ofBits (xpart z) * Nat.ofBits (ypart z) % p).testBit i

/-- `Fintype.card` does not depend on the instance. -/
lemma card_inst {α : Type*} (I I' : Fintype α) : @Fintype.card α I = @Fintype.card α I' :=
  congrArg (fun J : Fintype α => @Fintype.card α J) (Subsingleton.elim I I')

/-- The model predicate is decidable. -/
instance decIsMp {b : ℕ} (p : ℕ) (z : Var b → Bool) : Decidable (IsMp p z) := by
  unfold IsMp
  infer_instance

lemma xpart_mk {b : ℕ} (p : ℕ) (X Y : Fin b → Bool) : xpart (mk p X Y) = X := rfl

lemma ypart_mk {b : ℕ} (p : ℕ) (X Y : Fin b → Bool) : ypart (mk p X Y) = Y := rfl

lemma mk_isMp {b : ℕ} (p : ℕ) (X Y : Fin b → Bool) : IsMp p (mk p X Y) := fun _ => rfl

/-- A point of `M_p` is the point assembled from its own x- and y-bits. -/
lemma isMp_eq {b : ℕ} (p : ℕ) {z : Var b → Bool} (h : IsMp p z) :
    z = mk p (xpart z) (ypart z) := by
  funext v
  cases v with
  | inl i => rfl
  | inr w =>
    cases w with
    | inl i => rfl
    | inr i => exact h i

/-- **`M_p` has `2 ^ (2 * b)` points**: one per pair `(x, y)`. -/
theorem card_mp (b p : ℕ) : Fintype.card {z : Var b → Bool // IsMp p z} = 2 ^ (2 * b) := by
  have e : {z : Var b → Bool // IsMp p z} ≃ (Fin b → Bool) × (Fin b → Bool) :=
    { toFun := fun z => (xpart z.1, ypart z.1)
      invFun := fun q => ⟨mk p q.1 q.2, mk_isMp p q.1 q.2⟩
      left_inv := fun z => Subtype.ext (isMp_eq p z.2).symm
      right_inv := fun q => rfl }
  rw [Fintype.card_congr e, Fintype.card_prod, Fintype.card_fun, Fintype.card_fin,
    Fintype.card_bool, ← Nat.pow_add]
  congr 1
  omega

/-- **A check at `b = 3`**, `p = 7`: 64 points, by kernel reduction. -/
theorem check_b3_mp :
    ((Finset.univ : Finset (Fin 3 ⊕ Fin 3 ⊕ Fin 3 → Bool)).filter (IsMp 7)).card = 64 := by
  decide

/-- The multiplication relation as one constraint on all the terminals. -/
def mpConstraint (b p : ℕ) : Constraint (Var b) where
  scope := Set.univ
  pred := IsMp p
  dep := fun v v' h => by
    have hvv' : v = v' := funext (fun x => h (Set.mem_univ x))
    rw [hvv']

/-- The solutions of that one constraint are exactly the points of `M_p`. -/
theorem sat_mpConstraint (b p : ℕ) (z : Var b → Bool) :
    Sat {mpConstraint b p} z ↔ IsMp p z := by
  simp [Sat, mpConstraint]

/-- **Every constraint system whose solutions are the points of `M_p` has
`2 ^ (2 * b)` solutions**: the `hsol` hypothesis of
Door4Classes.door1_closed_of_tree_decomposition, for the model. -/
theorem card_sat_of_model (b p : ℕ) (cs : Set (Constraint (Var b)))
    (hmodel : ∀ z, Sat cs z ↔ IsMp p z) :
    Fintype.card {z // Sat cs z} = 2 ^ (2 * b) := by
  have h1 : Fintype.card {z // Sat cs z}
      = Fintype.card {z : Var b → Bool // IsMp p z} :=
    Fintype.card_congr (Equiv.subtypeEquivRight hmodel)
  rw [h1, card_mp b p]

/-- **Door 1 is closed for the model.** For every constraint system on the
terminals whose solutions are the points of `M_p`, and every tree
decomposition of its scope cliques, fibre bounds on the `Good` rectangles
and the rectangle bound on the others give `¬ (w ≤ b / 3)`. The count is
discharged (`card_sat_of_model`); `hfib` and `hdisp` are the open inputs. -/
theorem door1_closed_of_mp (b p : ℕ) (cs : Set (Constraint (Var b)))
    (hmodel : ∀ z, Sat cs z ↔ IsMp p z)
    {Edge : Var b → Var b → Prop} {N : Type*} [Fintype N] [Nonempty N]
    {T : SimpleGraph N} {bag : N → Set (Var b)}
    (D : TreeDecomposition T bag Edge)
    (hclique : ∀ c ∈ cs, ∀ x ∈ c.scope, ∀ y ∈ c.scope, Edge x y)
    (Good : (A B S : Set (Var b)) → Finset ({x // x ∈ A} → Bool) →
      Finset ({x // x ∈ B} → Bool) → Prop)
    (d l eps w : ℕ) (hl : d - l = b / 2) (heps : 4 * eps ≤ b) (hb : 8 ≤ b)
    (hfib : ∀ (A B S : Set (Var b)) [Fintype {x // x ∈ A}] [Fintype {x // x ∈ B}]
        [Fintype {x // x ∈ S}] (U V), Good A B S U V →
        (∀ u ∈ U, ∀ v ∈ V, RelOf cs A B u v) →
        ((∀ u ∈ U, (completes (RelOf cs A B) u).card ≤ 2 ^ (d - l + eps)) ∧
          (∀ v ∈ V, (completesLeft (RelOf cs A B) v).card ≤ 2 ^ (d - l + eps))))
    (hdisp : ∀ (A B S : Set (Var b)) [Fintype {x // x ∈ A}] [Fintype {x // x ∈ B}]
        [Fintype {x // x ∈ S}] (U V), ¬ Good A B S U V →
        (∀ u ∈ U, ∀ v ∈ V, RelOf cs A B u v) → U.card * V.card ≤ 2 ^ (b + 2 * eps))
    (hwidth : ∀ c, Fintype.card {x // x ∈ bag c} ≤ w + 1) :
    ¬ (w ≤ b / 3) := by
  refine Door4Classes.door1_closed_of_tree_decomposition cs D hclique Good b d l eps w hl heps hb
    ?_ hfib hdisp hwidth
  rw [card_sat_of_model b p cs hmodel]

end MpModel
