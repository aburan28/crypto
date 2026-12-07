/-
# Lemma D for linear conditions over a prime-order scalar set

PROOF.md's Lemma D (the collision budget): the bad event is a union of
linear conditions on the scalar `D`, each holding for at most one scalar
— so the OR of `k` conditions has fiber at most `k`, which is exactly
the `hbad` hypothesis of `SimulatorBound.simulator_bound` with
`K := k` (in the model, `k = B^2/2 + B + 4`, the number of handle pairs
plus vanishing checks).

This file grounds that arithmetic in core Lean 4 with zero dependencies:

- `LinCond N`: a linear condition `B·d ≡ A (mod N)` together with a
  witness `inv` that `B` is invertible mod `N` (for the model's prime
  `N` and nonzero coefficient difference `B ≢ 0`, such a witness exists
  by Bezout; carrying it as a field keeps the Lean layer free of
  number-theoretic infrastructure);
- `fiber_mod_eq` / `fiber_unique`: a condition holds for two scalars
  only if they agree mod `N` — the entire arithmetic content of Lemma D;
- `countP_le_one_of_unique` and `countP_any_le_of_fiber`: the counting
  layer (a predicate with at most one solution on a duplicate-free list
  counts at most 1; the OR of `k` such predicates counts at most `k`);
- `lemmaD`: the composition — over a duplicate-free residue list, the
  OR of the conditions holds for at most `length conds` scalars, i.e.
  `Us.countP bad ≤ K` with `K := length conds`.
-/
namespace SimulatorLemmaD

/-- A linear condition `B·d ≡ A (mod N)` with an invertibility witness
for `B` mod `N`. -/
structure LinCond (N : Nat) where
  A : Nat
  B : Nat
  inv : Nat
  hinv : B * inv % N = 1

namespace LinCond

variable {N : Nat} (c : LinCond N)

/-- The condition as a Boolean predicate on scalars. -/
def holds (d : Nat) : Bool := decide ((c.B * d) % N = c.A % N)

/-- **Arithmetic core**: if the condition holds at `u`, then `u mod N`
is determined — every solution has the same residue. -/
theorem fiber_mod_eq (u : Nat) (hu : c.holds u = true) :
    u % N = ((c.A % N) * (c.inv % N)) % N := by
  have hA : (c.B * u) % N = c.A % N := of_decide_eq_true hu
  calc u % N = (u * (c.B * c.inv)) % N := by
        rw [Nat.mul_mod, c.hinv, Nat.mul_one, Nat.mod_mod]
    _ = ((u * c.B) * c.inv) % N := by rw [Nat.mul_assoc]
    _ = (((u * c.B) % N) * (c.inv % N)) % N := (Nat.mul_mod _ _ _)
    _ = (((c.B * u) % N) * (c.inv % N)) % N := by rw [Nat.mul_comm u c.B]
    _ = ((c.A % N) * (c.inv % N)) % N := by rw [hA]

/-- **Uniqueness on residues**: two solutions below `N` are equal. -/
theorem fiber_unique (u1 u2 : Nat) (h1 : c.holds u1 = true)
    (h2 : c.holds u2 = true) (hr1 : u1 < N) (hr2 : u2 < N) :
    u1 = u2 := by
  have e1 := c.fiber_mod_eq u1 h1
  have e2 := c.fiber_mod_eq u2 h2
  rw [Nat.mod_eq_of_lt hr1] at e1
  rw [Nat.mod_eq_of_lt hr2] at e2
  exact e1.trans e2.symm

end LinCond

/-! ## The counting layer -/

private theorem countP_eq_zero {α : Type} (p : α → Bool) (l : List α)
    (h : ∀ a ∈ l, p a = false) : l.countP p = 0 := by
  induction l with
  | nil => simp
  | cons a as ih =>
    have h' : ∀ b ∈ as, p b = false := fun b hb => h b (List.mem_cons_of_mem _ hb)
    have ha := h a List.mem_cons_self
    have h0 := ih h'
    simp [List.countP_cons, ha, h0]

private theorem countP_cons_false {α : Type} (p : α → Bool) (a : α)
    (l : List α) (h : p a = false) :
    List.countP p (a :: l) = List.countP p l := by
  rw [List.countP_cons, h]; simp

private theorem countP_cons_true {α : Type} (p : α → Bool) (a : α)
    (l : List α) (h : p a = true) :
    List.countP p (a :: l) = List.countP p l + 1 := by
  rw [List.countP_cons, h]; simp

private theorem countP_or_le {α : Type} (p q : α → Bool) (l : List α) :
    l.countP (fun a => p a || q a) ≤ l.countP p + l.countP q := by
  induction l with
  | nil => simp
  | cons a as ih =>
    rcases hp : p a with _ | _ <;> rcases hq : q a with _ | _
    · simp only [List.countP_cons, hp, hq]
      simp only [Bool.or_false, if_true, if_false]
      simp
      omega
    · simp only [List.countP_cons, hp, hq]
      simp only [Bool.or_true, if_true, if_false]
      simp
      omega
    · simp only [List.countP_cons, hp, hq]
      simp only [Bool.true_or, if_true, if_false]
      simp
      omega
    · simp only [List.countP_cons, hp, hq]
      simp
      omega

/-- A predicate with at most one solution on a duplicate-free list
counts at most once. -/
theorem countP_le_one_of_unique {α : Type} (p : α → Bool) (l : List α)
    (hl : l.Nodup)
    (h : ∀ u1 ∈ l, ∀ u2 ∈ l, p u1 = true → p u2 = true → u1 = u2) :
    l.countP p ≤ 1 := by
  induction l with
  | nil => simp
  | cons a as ih =>
    have hpair := List.nodup_cons.mp hl
    have ih' := ih hpair.2
    have hcon := h a List.mem_cons_self
    have ih'' : as.countP p ≤ 1 := ih' (fun u1 hu1 u2 hu2 c1 c2 =>
      h u1 (List.mem_cons_of_mem _ hu1) u2 (List.mem_cons_of_mem _ hu2) c1 c2)
    by_cases hpa : p a = true
    · have hzero : as.countP p = 0 := countP_eq_zero p as (by
        intro x hx
        by_cases hpx : p x = true
        · have hax : a = x := hcon x (List.mem_cons_of_mem _ hx) hpa hpx
          exact absurd (hax ▸ hx) hpair.1
        · cases h : p x with
          | false => rfl
          | true => exact absurd h hpx)
      rw [List.countP_cons, hpa]
      show as.countP p + 1 ≤ 1
      omega
    · have hfalse : p a = false := by
        cases h : p a with
        | false => rfl
        | true => exact absurd h hpa
      rw [List.countP_cons, hfalse]
      show as.countP p + 0 ≤ 1
      omega

/-- The OR over a family of predicates, each with at most one solution
on a duplicate-free list, counts at most the family's length. -/
theorem countP_any_le_of_fiber {α β : Type} (cs : List β)
    (f : β → α → Bool) (l : List α) (hl : l.Nodup)
    (hf : ∀ c ∈ cs, ∀ u1 ∈ l, ∀ u2 ∈ l,
      f c u1 = true → f c u2 = true → u1 = u2) :
    l.countP (fun u => cs.any (fun c => f c u)) ≤ cs.length := by
  induction cs with
  | nil => simp
  | cons c₀ rest ih =>
    have ih' := ih (fun q hq => hf q (List.mem_cons_of_mem _ hq))
    have hfc := hf c₀ List.mem_cons_self
    have h1 : l.countP (f c₀) ≤ 1 :=
      countP_le_one_of_unique (f c₀) l hl hfc
    have hor := countP_or_le (f c₀)
      (fun u => rest.any (fun c => f c u)) l
    have hlen : (c₀ :: rest).length = rest.length + 1 := rfl
    have heq : (fun u => (c₀ :: rest).any (fun c => f c u))
        = (fun u => f c₀ u || rest.any (fun c => f c u)) := by
      funext u
      simp [List.any_cons]
    rw [heq]
    omega

/-! ## Lemma D (the hbad grounding) -/

/-- **Lemma D**: over a duplicate-free list of residues below `N`, the
OR of the linear conditions holds for at most `length conds` scalars —
exactly the `hbad` hypothesis of `SimulatorBound.simulator_bound` with
`K := length conds`. -/
theorem lemmaD {N : Nat} (conds : List (LinCond N)) (Us : List Nat)
    (hU : Us.Nodup) (hres : ∀ u ∈ Us, u < N) :
    Us.countP (fun d => conds.any (fun c => c.holds d)) ≤ conds.length := by
  apply countP_any_le_of_fiber conds (fun c d => c.holds d) Us hU
  intro c hc u1 hu1 u2 hu2 c1 c2
  exact c.fiber_unique u1 u2 c1 c2 (hres u1 hu1) (hres u2 hu2)

end SimulatorLemmaD
