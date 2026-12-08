/-
  MpRect.lean — in a network, per separator assignment the input pairs whose
  solution has that restriction form a rectangle.

  MpNets.card_rect_eq says that, per separator assignment σ, the rectangle
  `AsideF σ ×ˢ BsideF σ` of a covering, separated split has as many points
  as there are input pairs whose solution has restriction σ. This file says
  what those input pairs are: a rectangle for the partition of the input
  bits into the A side and the rest.

  Proved here:

    * `input_pairs_rect` — **if the solutions of two input pairs `qA` and
      `qB` both have restriction σ, then so does the solution of the input
      pair whose A-side input bits come from `qA` and whose other input
      bits come from `qB`.** (And by exchanging `qA` and `qB`, the pair
      with the A-side bits of `qB` and the others of `qA`.) The bridge
      completes the A-side of the first solution and the B-side of the
      second to a solution agreeing with σ on the separator, and the
      network being determined, that solution is the solution of its own
      input pair, which is the mixed pair.
    * Toy, on the copy network of MpSplit.lean (`b = 1`, `p = 3`): the
      hypotheses hold, and with `σ = 0` the input pairs with restriction
      `σ` are `(0, 0)` and `(0, 1)`: a `1 × 2` rectangle.

  Why this is the next brick. By `card_rect_eq`, the per-assignment
  rectangle of the chain has as many points as this set of input pairs. So
  the chain's count hypothesis (README sections 14 and 17) is a statement
  about `M_p` alone: for every separator assignment, the input pairs with
  that restriction are at most `2 ^ (b + 2ε)`. They form a rectangle for
  the input-bit split `I_A | I_B` with the input bits of the separator
  fixed, which is the rectangle of README section 2, steps 2–5. The rows
  of that rectangle are the A-side input bits: a row fixes `x` when the
  x-bits lie on the A side or in the separator, and the rows with
  `x ∈ {0} ∪ {±2^j}` are the exceptional ones of section 16.

  Same environment as MpSplit.lean, with MpSplit.olean compiled first
  (after MpNets.olean). Audit: mp_rect_audit.log (standard axioms, no
  sorryAx).
-/

import MpSplit

open Classical Bridge0 BagSeparator BridgeSep Door4FromFibres RectangleFibre Door4Network
  Door4Classes MpModel Door4Except MpNets MpSplit

namespace MpRect

/-- The input pair whose input bits in `C` come from `q₁` and whose other
input bits come from `q₂`. -/
noncomputable def mixPairs (b g : ℕ) (C : Set (NetVar b g))
    (q₁ q₂ : (Fin b → Bool) × (Fin b → Bool)) :
    (Fin b → Bool) × (Fin b → Bool) :=
  ((fun i => if (Sum.inl (Sum.inl i) : NetVar b g) ∈ C then q₁.1 i else q₂.1 i),
   (fun i => if (Sum.inl (Sum.inr (Sum.inl i)) : NetVar b g) ∈ C then q₁.2 i else q₂.2 i))

/-- **Per separator assignment, the input pairs whose solution has that
restriction form a rectangle**, for the partition of the input bits into
the A side and the rest: with `qA` and `qB` two such pairs, the pair with
the A-side input bits of `qA` and the other input bits of `qB` is one too. -/
theorem input_pairs_rect (b p g : ℕ) (ns : Set (Constraint (NetVar b g)))
    (hproj : Projects b p g ns) (hdet : Determined b g ns) {A B S : Set (NetVar b g)}
    [Fintype {x // x ∈ A}] [Fintype {x // x ∈ B}] [Fintype {x // x ∈ S}]
    (hsep : Separated ns A B S) (hAB : ∀ x, x ∈ A → x ∉ B)
    (hAS : ∀ x, x ∈ A → x ∉ S) (hBS : ∀ x, x ∈ B → x ∉ S)
    (hcover : ∀ x : NetVar b g, x ∈ A ∨ x ∈ B ∨ x ∈ S)
    (σ : {x // x ∈ S} → Bool) (qA qB : (Fin b → Bool) × (Fin b → Bool))
    (hA : ∀ x ∈ S, sol b p g ns hproj qA x = Door4Network.Ext S σ x)
    (hB : ∀ x ∈ S, sol b p g ns hproj qB x = Door4Network.Ext S σ x) :
    ∀ x ∈ S, sol b p g ns hproj (mixPairs b g A qA qB) x = Door4Network.Ext S σ x := by
  have hu : Aside ns A S (Door4Network.Ext S σ)
      (Door4Network.Ext A (Restr A (sol b p g ns hproj qA))) :=
    ⟨sol b p g ns hproj qA, sol_sat b p g ns hproj qA, hA, ext_restrict A _⟩
  have hw : Bside ns B S (Door4Network.Ext S σ)
      (Door4Network.Ext B (Restr B (sol b p g ns hproj qB))) :=
    ⟨sol b p g ns hproj qB, sol_sat b p g ns hproj qB, hB, ext_restrict B _⟩
  have hcomb := combine_sat ns hsep hAB hAS hBS _ _ _ hu hw
  have hxA : ∀ i : Fin b, sol b p g ns hproj qA (Sum.inl (Sum.inl i)) = qA.1 i :=
    fun i => congrFun (xpart_sol b p g ns hproj qA) i
  have hyA : ∀ i : Fin b, sol b p g ns hproj qA (Sum.inl (Sum.inr (Sum.inl i))) = qA.2 i :=
    fun i => congrFun (ypart_sol b p g ns hproj qA) i
  have hxB : ∀ i : Fin b, sol b p g ns hproj qB (Sum.inl (Sum.inl i)) = qB.1 i :=
    fun i => congrFun (xpart_sol b p g ns hproj qB) i
  have hyB : ∀ i : Fin b, sol b p g ns hproj qB (Sum.inl (Sum.inr (Sum.inl i))) = qB.2 i :=
    fun i => congrFun (ypart_sol b p g ns hproj qB) i
  -- the input bits of the combined assignment
  have hx : xpartN (combine A B (Door4Network.Ext A (Restr A (sol b p g ns hproj qA)))
        (Door4Network.Ext B (Restr B (sol b p g ns hproj qB))) (Door4Network.Ext S σ))
      = (mixPairs b g A qA qB).1 := by
    funext i
    show combine A B _ _ _ (Sum.inl (Sum.inl i)) = _
    show (if (Sum.inl (Sum.inl i) : NetVar b g) ∈ A
          then Door4Network.Ext A (Restr A (sol b p g ns hproj qA)) (Sum.inl (Sum.inl i))
          else if (Sum.inl (Sum.inl i) : NetVar b g) ∈ B
          then Door4Network.Ext B (Restr B (sol b p g ns hproj qB)) (Sum.inl (Sum.inl i))
          else Door4Network.Ext S σ (Sum.inl (Sum.inl i)))
        = if (Sum.inl (Sum.inl i) : NetVar b g) ∈ A then qA.1 i else qB.1 i
    split
    · next h => rw [(ext_restrict A _ h).symm, hxA i]
    · next h =>
      split
      · next h' => rw [(ext_restrict B _ h').symm, hxB i]
      · next h' =>
        have hS : (Sum.inl (Sum.inl i) : NetVar b g) ∈ S := by
          rcases hcover _ with h2 | h2 | h2
          · exact absurd h2 h
          · exact absurd h2 h'
          · exact h2
        rw [← hxB i, hB _ hS]
  have hy : ypartN (combine A B (Door4Network.Ext A (Restr A (sol b p g ns hproj qA)))
        (Door4Network.Ext B (Restr B (sol b p g ns hproj qB))) (Door4Network.Ext S σ))
      = (mixPairs b g A qA qB).2 := by
    funext i
    show combine A B _ _ _ (Sum.inl (Sum.inr (Sum.inl i))) = _
    show (if (Sum.inl (Sum.inr (Sum.inl i)) : NetVar b g) ∈ A
          then Door4Network.Ext A (Restr A (sol b p g ns hproj qA))
              (Sum.inl (Sum.inr (Sum.inl i)))
          else if (Sum.inl (Sum.inr (Sum.inl i)) : NetVar b g) ∈ B
          then Door4Network.Ext B (Restr B (sol b p g ns hproj qB))
              (Sum.inl (Sum.inr (Sum.inl i)))
          else Door4Network.Ext S σ (Sum.inl (Sum.inr (Sum.inl i))))
        = if (Sum.inl (Sum.inr (Sum.inl i)) : NetVar b g) ∈ A then qA.2 i else qB.2 i
    split
    · next h => rw [(ext_restrict A _ h).symm, hyA i]
    · next h =>
      split
      · next h' => rw [(ext_restrict B _ h').symm, hyB i]
      · next h' =>
        have hS : (Sum.inl (Sum.inr (Sum.inl i)) : NetVar b g) ∈ S := by
          rcases hcover _ with h2 | h2 | h2
          · exact absurd h2 h
          · exact absurd h2 h'
          · exact h2
        rw [← hyB i, hB _ hS]
  have hzsol := sol_eq b p g ns hproj hdet hcomb
  rw [hx, hy] at hzsol
  have hzsol' : combine A B (Door4Network.Ext A (Restr A (sol b p g ns hproj qA)))
      (Door4Network.Ext B (Restr B (sol b p g ns hproj qB))) (Door4Network.Ext S σ)
      = sol b p g ns hproj (mixPairs b g A qA qB) := hzsol
  intro x hxS
  rw [← hzsol']
  exact combine_eqOn_S A B S _ _ _ hAS hBS hxS

/-! ## Toy: the copy network of MpSplit.lean -/

open scoped MpNets.ToyFacts in
theorem copy_hab : ∀ x : NetVar 1 2, x ∈ copyA → x ∉ copyB := by
  intro x hx
  simp only [copyA, Set.mem_singleton_iff] at hx
  rcases hx with rfl
  simp only [copyB, Set.mem_insert_iff, Set.mem_singleton_iff]
  decide

open scoped MpNets.ToyFacts in
theorem copy_has : ∀ x : NetVar 1 2, x ∈ copyA → x ∉ copyS := by
  intro x hx
  simp only [copyA, Set.mem_singleton_iff] at hx
  rcases hx with rfl
  simp only [copyS, Set.mem_singleton_iff]
  decide

open scoped MpNets.ToyFacts in
theorem copy_hbs : ∀ x : NetVar 1 2, x ∈ copyB → x ∉ copyS := by
  intro x hx
  simp only [copyB, Set.mem_insert_iff, Set.mem_singleton_iff] at hx
  rcases hx with rfl | rfl | rfl
  · simp only [copyS, Set.mem_singleton_iff]
    decide
  · simp only [copyS, Set.mem_singleton_iff]
    decide
  · simp only [copyS, Set.mem_singleton_iff]
    decide

open scoped MpNets.ToyFacts in
theorem copy_hcover : ∀ x : NetVar 1 2, x ∈ copyA ∨ x ∈ copyB ∨ x ∈ copyS := by
  simp only [copyA, copyB, copyS, Set.mem_insert_iff, Set.mem_singleton_iff]
  decide

/-- The solution with input pair `q`, written out: `s` is `x`, `g` is `x ∧ y`. -/
def copySol (q : (Fin 1 → Bool) × (Fin 1 → Bool)) : NetVar 1 2 → Bool :=
  Sum.elim (mk 3 q.1 q.2) (fun k => if k = 0 then q.1 0 else q.1 0 && q.2 0)

lemma copySol_s (q : (Fin 1 → Bool) × (Fin 1 → Bool)) : copySol q cpS = q.1 0 := by
  simp [copySol, cpS]

lemma copySol_g (q : (Fin 1 → Bool) × (Fin 1 → Bool)) :
    copySol q cpG = (q.1 0 && q.2 0) := by
  simp [copySol, cpG]

lemma copySol_z (q : (Fin 1 → Bool) × (Fin 1 → Bool)) :
    copySol q cpZ = (q.1 0 && q.2 0) := by
  show (Nat.ofBits q.1 * Nat.ofBits q.2 % 3).testBit 0 = (q.1 0 && q.2 0)
  have h0 : ∀ i : Fin 1, i = 0 := fun i => Subsingleton.elim i 0
  have e1 : q.1 = fun _ : Fin 1 => q.1 0 := funext fun i => by rw [h0 i]
  have e2 : q.2 = fun _ : Fin 1 => q.2 0 := funext fun i => by rw [h0 i]
  rw [e1, e2, MpNets.toy_arith]

theorem sat_copySol (q : (Fin 1 → Bool) × (Fin 1 → Bool)) : Sat copyNs (copySol q) := by
  rw [sat_copyNs]
  exact ⟨(copySol_s q).trans rfl, (copySol_g q).trans (by rw [copySol_s q]; rfl),
    (copySol_z q).trans (copySol_g q).symm⟩

theorem copy_sol_eq (q : (Fin 1 → Bool) × (Fin 1 → Bool)) :
    sol 1 3 2 copyNs copyProjects q = copySol q :=
  copyDetermined _ _ (sol_sat 1 3 2 copyNs copyProjects q) (sat_copySol q) rfl rfl

lemma copyExt0 : Door4Network.Ext copyS (fun _ => false) cpS = false := by
  show (if h : cpS ∈ copyS then (fun _ : {y // y ∈ copyS} => (false : Bool)) ⟨cpS, h⟩
      else false) = false
  rw [dif_pos (by simp [copyS])]

/-- **On the copy network with `σ = 0` the input pairs with restriction
`σ` are `(0, 0)` and `(0, 1)`**: a `1 × 2` rectangle, as `input_pairs_rect`
says. -/
theorem copy_fibre :
    (Finset.univ.filter fun q : (Fin 1 → Bool) × (Fin 1 → Bool) =>
      ∀ v : NetVar 1 2, v ∈ copyS →
        sol 1 3 2 copyNs copyProjects q v = Door4Network.Ext copyS (fun _ => false) v).card
        = 2 := by
  have hmem : ∀ q : (Fin 1 → Bool) × (Fin 1 → Bool),
      (∀ v : NetVar 1 2, v ∈ copyS →
        sol 1 3 2 copyNs copyProjects q v = Door4Network.Ext copyS (fun _ => false) v)
        ↔ (q.1 0) = false := by
    intro q
    constructor
    · intro h
      have h1 := h cpS (by simp [copyS])
      rw [copy_sol_eq q, copySol_s, copyExt0] at h1
      exact h1
    · intro h v hv
      have hvS : v = cpS := by simpa [copyS] using hv
      rw [hvS, copy_sol_eq q, copySol_s, copyExt0]
      exact h
  have hset : (Finset.univ.filter fun q : (Fin 1 → Bool) × (Fin 1 → Bool) =>
      ∀ v : NetVar 1 2, v ∈ copyS →
        sol 1 3 2 copyNs copyProjects q v = Door4Network.Ext copyS (fun _ => false) v)
      = Finset.univ.filter (fun q : (Fin 1 → Bool) × (Fin 1 → Bool) => (q.1 0) = false) := by
    ext q
    simp only [Finset.mem_filter, Finset.mem_univ, true_and]
    exact hmem q
  rw [hset]
  decide

end MpRect
