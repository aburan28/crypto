import Mathlib

/-!
# Lemma H (Vandermonde row-vanishing), formal core (iteration 23)

Lemma H (A4-START.md iteration 22): a polynomial q of degree d in two
variables over F_p vanishing identically (as a function on the Kummer grid
mu_K) on >= d+1 distinct rows is identically 0.

Proof: write q = sum_a h_a(z2) z1^a (h_a = sum_b c_{ab} z2^b, degree <= d <
K); q(zeta, .) = 0 for a row zeta gives sum_a h_a zeta^a = 0 in F_p[z2] (a
polynomial of degree < K with K roots is 0). The system sum_a h_a zeta_i^a = 0
over the >= d+1 distinct row nodes forces all h_a = 0 — the Vandermonde
step, formalized below via the polynomial route: P = sum_j x_j Z^j vanishes
at n distinct nodes but has degree <= n-1, so P = 0 (n distinct roots exceed
natDegree via `Polynomial.card_roots'`), hence all coefficients x_j = 0.

Toy tier: [pcc:unverified]; the Lean core is checked (receipt below).
-/

open Finset

variable {p : ℕ} [Fact p.Prime]

/-- **Lemma H core (Vandermonde):** distinct nodes `nodes : Fin n → ZMod p`
make the Vandermonde system injective: `sum_j nodes i ^ j * x j = 0` for all
`i` forces `x = 0`. -/
theorem lemma_H_core {n : ℕ} (nodes : Fin n → ZMod p)
    (hnodes : Function.Injective nodes) (x : Fin n → ZMod p)
    (h : ∀ i : Fin n, ∑ j : Fin n, nodes i ^ (j : ℕ) * x j = 0) :
    x = 0 := by
  by_contra hx
  let P : Polynomial (ZMod p) :=
    ∑ j ∈ (Finset.univ : Finset (Fin n)), Polynomial.monomial (j : ℕ) (x j)
  -- P != 0, else x = 0 coefficientwise
  have hP0 : P ≠ 0 := by
    intro hP
    apply hx
    ext j
    have hc : Polynomial.coeff P (j : ℕ) = 0 := by rw [hP]; rfl
    have hexpand : Polynomial.coeff P (j : ℕ)
        = ∑ j' ∈ (Finset.univ : Finset (Fin n)),
            Polynomial.coeff (Polynomial.monomial (j' : ℕ) (x j')) (j : ℕ) :=
      Polynomial.finsetSum_coeff _ _ _
    rw [hexpand] at hc
    have hcollapse : (∑ j' ∈ (Finset.univ : Finset (Fin n)),
        Polynomial.coeff (Polynomial.monomial (j' : ℕ) (x j')) (j : ℕ)) = x j := by
      rw [Finset.sum_eq_single j]
      · exact Polynomial.coeff_monomial_same _ _
      · intro b _ hne
        rw [Polynomial.coeff_monomial]
        split
        · rename_i hcond
          exfalso
          exact hne (Fin.val_injective hcond)
        · rfl
      · intro hnotin
        exfalso
        exact hnotin (Finset.mem_univ j)
    rw [hcollapse] at hc
    exact hc
  -- P vanishes at every node
  have hroots : ∀ i : Fin n, Polynomial.IsRoot P (nodes i) := by
    intro i
    simp only [P, Polynomial.IsRoot, Polynomial.eval_finsetSum,
      Polynomial.eval_monomial]
    have hcomm : (∑ j : Fin n, x j * nodes i ^ (j : ℕ))
        = ∑ j : Fin n, nodes i ^ (j : ℕ) * x j := by
      apply Finset.sum_congr rfl
      intro j _
      ring
    rw [hcomm, h i]
  -- card chain: n = card(univ.image nodes) <= card P.roots <= natDegree P
  have hcard : n ≤ P.natDegree := by
    calc n = (Finset.univ.image nodes).card := by
            rw [Finset.card_image_of_injective _ hnodes]
            simp
      _ ≤ P.roots.toFinset.card := by
            apply Finset.card_le_card
            intro z hz
            simp only [Multiset.mem_toFinset, Finset.mem_image] at hz ⊢
            obtain ⟨i, _, rfl⟩ := hz
            exact (Polynomial.mem_roots hP0).mpr (hroots i)
      _ ≤ P.roots.card := Multiset.toFinset_card_le _
      _ ≤ P.natDegree := Polynomial.card_roots' P
  -- natDegree P <= n - 1 < n
  have hdeg : P.natDegree < n := by
    have h1 : P.natDegree ≤ n - 1 :=
      (Polynomial.natDegree_sum_le (s := (Finset.univ : Finset (Fin n)))
        (f := fun j => Polynomial.monomial (j : ℕ) (x j))).trans
        (Finset.sup_le (fun j _ =>
          (Polynomial.natDegree_monomial_le (x j)).trans
            (by have := j.isLt; omega)))
    cases n with
    | zero =>
        -- x : Fin 0 -> ZMod p is 0, contradicting hx
        exfalso
        apply hx
        ext j
        exact Fin.elim0 j
    | succ m => omega
  have hlt : n < n := Nat.lt_of_le_of_lt hcard hdeg
  exact Nat.lt_irrefl n hlt

#print axioms lemma_H_core
