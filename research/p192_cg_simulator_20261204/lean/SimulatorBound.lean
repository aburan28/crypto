/-
# Abstract counting core of the corrected simulation lemma

Formalizes the probabilistic core of PROOF.md (the corrected simulation
lemma of `research/p192_cg_simulator_20261204/`) in core Lean 4, with no
dependencies beyond the standard library.

Interpretation (the model-specific content is stated as hypotheses; see
PROOF.md for their proofs and the toy for their empirical verification):

- `Ωs` enumerates the master-process coins (Lemma C: the master run is
  `D`-free; Lemma A: all labels are coin-measurable), `Us` enumerates the
  scalar set `F_N^x` without duplicates, `out` is the adversary's output
  as a function of the coins alone, `bad` marks, for each coin and
  scalar, whether a non-duplicate coincidence or vanishing formal value
  occurred (Lemma D's union of linear conditions), and `succ` marks
  success.

- `hbad` (Lemma D): conditioned on the coins, the bad predicate holds
  for at most `K` scalars — in the model, `K = B^2/2 + B + 4` (each
  potential coincidence is a linear condition on `D` with at most one
  solution, and the conditions' coefficients are `D`-free).

- `hsucc` (Lemma C): on the no-coincidence event the true process equals
  the `D`-free master process, so success implies a coincidence or a
  blind match of the coin-measurable output.

Main results:

- `simulator_bound`: the success count over the full grid obeys
  `#succ ≤ (K + 1) * |Ωs|`; `probability_corollary` turns this into the
  probability bound `#succ / (|Ωs| * |Us|) ≤ (K + 1) / |Us|`.

With `K = B^2/2 + B + 4` this is `P_succ ≤ (B^2/2 + B + 4)/(N-1) +
1/(N-1)` of PROOF.md: constant success needs Ω(√N) total oracle calls
(group operations and class moves counted together).
-/
namespace SimulatorBound

/-! ## List-counting helpers (elementary induction) -/

private theorem countP_eq_zero {α : Type} (p : α → Bool) (l : List α)
    (h : ∀ a ∈ l, p a = false) : l.countP p = 0 := by
  induction l with
  | nil => simp
  | cons a as ih =>
    have h' : ∀ b ∈ as, p b = false := fun b hb => h b (List.mem_cons_of_mem _ hb)
    have ha := h a List.mem_cons_self
    have h0 := ih h'
    simp [List.countP_cons, ha, h0]

private theorem countP_cons_true {α : Type} (p : α → Bool) (a : α)
    (l : List α) (h : p a = true) :
    List.countP p (a :: l) = List.countP p l + 1 := by
  rw [List.countP_cons, h]; simp

private theorem countP_cons_false {α : Type} (p : α → Bool) (a : α)
    (l : List α) (h : p a = false) :
    List.countP p (a :: l) = List.countP p l := by
  rw [List.countP_cons, h]; simp

private theorem countP_map_eq {α β : Type} (f : α → β) (p : β → Bool)
    (l : List α) :
    (l.map f).countP p = l.countP (fun a => p (f a)) := by
  simp [List.countP_map, Function.comp_def]

private theorem countP_le_of_imp {α : Type} (p q : α → Bool) (l : List α)
    (h : ∀ a ∈ l, p a = true → q a = true) : l.countP p ≤ l.countP q := by
  induction l with
  | nil => simp
  | cons a as ih =>
    have ih' := ih (fun b hb => h b (List.mem_cons_of_mem _ hb))
    rcases hp : p a with _ | _
    · rcases hq : q a with _ | _
      · rw [countP_cons_false _ _ _ hp, countP_cons_false _ _ _ hq]; omega
      · rw [countP_cons_false _ _ _ hp, countP_cons_true _ _ _ hq]; omega
    · rcases hq : q a with _ | _
      · rw [countP_cons_true _ _ _ hp, countP_cons_false _ _ _ hq]
        exact absurd (h a List.mem_cons_self hp) (by simp [hq])
      · rw [countP_cons_true _ _ _ hp, countP_cons_true _ _ _ hq]; omega

private theorem countP_or_le {α : Type} (p q : α → Bool) (l : List α) :
    l.countP (fun a => p a || q a) ≤ l.countP p + l.countP q := by
  induction l with
  | nil => simp
  | cons a as ih =>
    rcases hp : p a with _ | _ <;> rcases hq : q a with _ | _
    · rw [List.countP_cons, List.countP_cons, List.countP_cons]
      simp only [hp, hq]; simp; omega
    · rw [List.countP_cons, List.countP_cons, List.countP_cons]
      simp only [hp, hq]; simp; omega
    · rw [List.countP_cons, List.countP_cons, List.countP_cons]
      simp only [hp, hq]; simp; omega
    · rw [List.countP_cons, List.countP_cons, List.countP_cons]
      simp only [hp, hq]; simp; omega

private theorem countP_le_one_of_nodup {α : Type} [DecidableEq α]
    (l : List α) (h : l.Nodup) (x : α) :
    l.countP (fun b => decide (b = x)) ≤ 1 := by
  induction l with
  | nil => simp
  | cons a as ih =>
    have hpair := List.nodup_cons.mp h
    by_cases hax : a = x
    · have hxe : ∀ b ∈ as, decide (b = x) = false := by
        intro b hb
        by_cases hbx : b = x
        · have hba : b = a := hbx.trans hax.symm
          have hmem : a ∈ as := hba ▸ hb
          exact absurd hmem hpair.1
        · simp [hbx]
      have h0 := countP_eq_zero (fun b => decide (b = x)) as hxe
      have heq := countP_cons_true (fun b => decide (b = x)) a as
        (show decide (a = x) = true by simp [hax])
      omega
    · have heq := countP_cons_false (fun b => decide (b = x)) a as
        (show decide (a = x) = false by simp [hax])
      have ihr := ih hpair.2
      omega

/-! ## The grid -/

/-- The full (coins x scalars) grid as a list of pairs. -/
def grid {Ω U : Type} (Ωs : List Ω) (Us : List U) : List (Ω × U) :=
  Ωs.flatMap fun ω => Us.map fun u => (ω, u)

private theorem grid_cons {Ω U : Type} (ω : Ω) (Ωs : List Ω) (Us : List U) :
    grid (ω :: Ωs) Us = (Us.map fun u => (ω, u)) ++ grid Ωs Us := by
  simp [grid, List.flatMap_cons]

private theorem mem_of_grid {Ω U : Type} (Ωs : List Ω) (Us : List U)
    (p : Ω × U) (hp : p ∈ grid Ωs Us) : p.1 ∈ Ωs ∧ p.2 ∈ Us := by
  induction Ωs with
  | nil => simp [grid] at hp
  | cons ω rest ih =>
    rw [grid_cons, List.mem_append] at hp
    rcases hp with hm | hm
    · obtain ⟨u, hu, heq⟩ := List.mem_map.mp hm
      subst heq
      exact ⟨List.mem_cons_self, hu⟩
    · have h := ih hm
      exact ⟨List.mem_cons_of_mem _ h.1, h.2⟩

/-! ## Column bounds -/

/-- Bad-pair bound (Lemma D's fiber bound): each coin column contributes
at most `K` bad pairs. -/
theorem countP_bad_grid_le {Ω U : Type} (bad : Ω → U → Bool) (Ωs : List Ω)
    (Us : List U) (K : Nat) (hbad : ∀ ω ∈ Ωs, Us.countP (bad ω) ≤ K) :
    (grid Ωs Us).countP (fun p => bad p.1 p.2) ≤ K * Ωs.length := by
  induction Ωs with
  | nil => simp [grid]
  | cons ω rest ih =>
    have hbad' : ∀ w ∈ rest, Us.countP (bad w) ≤ K :=
      fun w hw => hbad w (List.mem_cons_of_mem _ hw)
    have ihr := ih hbad'
    have hcol : (Us.map fun u => (ω, u)).countP (fun p => bad p.1 p.2)
        = Us.countP (bad ω) := countP_map_eq _ _ _
    have hbadω := hbad ω List.mem_cons_self
    have hexp : K * (ω :: rest).length = K * rest.length + K := by
      rw [show (ω :: rest).length = rest.length + 1 from rfl, Nat.mul_add,
        Nat.mul_one]
    rw [grid_cons, List.countP_append, hexp]
    simp only [hcol]
    omega

/-- Output-match bound: with `Us` duplicate-free, each coin column
contributes at most one blind-guess match. -/
theorem countP_out_grid_le {Ω U : Type} [DecidableEq U] (out : Ω → U)
    (Ωs : List Ω) (Us : List U) (hU : Us.Nodup) :
    (grid Ωs Us).countP (fun p => decide (p.2 = out p.1)) ≤ Ωs.length := by
  induction Ωs with
  | nil => simp [grid]
  | cons ω rest ih =>
    have hcol : (Us.map fun u => (ω, u)).countP
        (fun p => decide (p.2 = out p.1))
        = Us.countP (fun u => decide (u = out ω)) := countP_map_eq _ _ _
    have h1 : Us.countP (fun u => decide (u = out ω)) ≤ 1 :=
      countP_le_one_of_nodup Us hU (out ω)
    have hlen : (ω :: rest).length = rest.length + 1 := rfl
    rw [grid_cons, List.countP_append, hlen]
    simp only [hcol]
    omega

/-! ## Main theorems -/

/-- The corrected simulation lemma, counting core: any game satisfying
the fiber bound (`hbad`, Lemma D) and the success-implies-coincidence-or-
blind-match property (`hsucc`, Lemma C) obeys `#succ ≤ (K+1) * |Ωs|`. -/
theorem simulator_bound {Ω U : Type} [DecidableEq U] (out : Ω → U)
    (bad succ : Ω → U → Bool) (Ωs : List Ω) (Us : List U) (K : Nat)
    (hU : Us.Nodup)
    (hbad : ∀ ω ∈ Ωs, Us.countP (bad ω) ≤ K)
    (hsucc : ∀ ω ∈ Ωs, ∀ u ∈ Us, succ ω u = true →
      bad ω u = true ∨ out ω = u) :
    (grid Ωs Us).countP (fun p => succ p.1 p.2) ≤ (K + 1) * Ωs.length := by
  have hmono : (grid Ωs Us).countP (fun p => succ p.1 p.2) ≤
      (grid Ωs Us).countP
        (fun p => bad p.1 p.2 || decide (p.2 = out p.1)) :=
    countP_le_of_imp _ _ _ (fun p hp hsp => by
      obtain ⟨h1, h2⟩ := mem_of_grid Ωs Us p hp
      rcases hsucc p.1 h1 p.2 h2 hsp with hb | ho
      · simp [hb]
      · simp [ho])
  have h1 := countP_bad_grid_le bad Ωs Us K hbad
  have h2 := countP_out_grid_le out Ωs Us hU
  have h3 := countP_or_le (fun p => bad p.1 p.2)
    (fun p => decide (p.2 = out p.1)) (grid Ωs Us)
  have hexp : (K + 1) * Ωs.length = K * Ωs.length + Ωs.length := by
    rw [Nat.add_mul, Nat.one_mul]
  omega

/-- Probability form: with nonempty coin and scalar lists, the success
probability over the uniform grid is at most `(K + 1) / |Us|` in
natural-division form. -/
theorem probability_corollary {Ω U : Type} [DecidableEq U] (out : Ω → U)
    (bad succ : Ω → U → Bool) (Ωs : List Ω) (Us : List U) (K : Nat)
    (hU : Us.Nodup) (hΩs : Ωs ≠ []) (_hUs : Us ≠ [])
    (hbad : ∀ ω ∈ Ωs, Us.countP (bad ω) ≤ K)
    (hsucc : ∀ ω ∈ Ωs, ∀ u ∈ Us, succ ω u = true →
      bad ω u = true ∨ out ω = u) :
    (grid Ωs Us).countP (fun p => succ p.1 p.2)
      / (Ωs.length * Us.length) ≤ (K + 1) / Us.length := by
  have main := simulator_bound out bad succ Ωs Us K hU hbad hsucc
  have hposΩ : 0 < Ωs.length := by
    cases Ωs with
    | nil => exact absurd rfl hΩs
    | cons _ _ => simp
  calc (grid Ωs Us).countP (fun p => succ p.1 p.2)
        / (Ωs.length * Us.length)
      ≤ ((K + 1) * Ωs.length) / (Ωs.length * Us.length) :=
        Nat.div_le_div_right main
    _ = (K + 1) / Us.length := by
        rw [Nat.mul_comm (K + 1) Ωs.length]
        exact Nat.mul_div_mul_left (K + 1) Us.length hposΩ

end SimulatorBound
