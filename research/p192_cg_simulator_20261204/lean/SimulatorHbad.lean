/-
# `hbad` grounded: the coincidence count decomposed into linear conditions

This closes the last hypothesis of the corrected simulation lemma.
`SimulatorModel.simulator_bound_model` (merged) left a single
hypothesis: per coin sequence, at most `K` scalars suffer a
coincidence. This file proves it for the model in core Lean 4:

- modular helpers: `mod_add_mul_N` (adding `N·u` is inert),
  `mod_add_compat` (congruences add), `mod_add_cancel` (congruences
  cancel — the additive group of Z/N), and counting helpers;
- the descriptor set: `Desc` (a same-curve label pair, or a single
  label), `condF` (the raw coincidence predicate per descriptor),
  `descs` (all pairs ++ all labels of `L`);
- `badB_desc`: a coincidence at `u` implies some descriptor fires;
- the degenerate descriptors never fire: equal `b`-coefficients force
  duplicates (range labels), a zero `b`-coefficient never vanishes
  (range labels);
- the two conversions: a pair collision at `u` is the linear
  condition `(x.b + (N - y.b)) % N · u ≡ (y.a + (N - x.a)) % N`, a
  vanishing is `x.b · u ≡ (N - x.a) % N` — each an instance of
  `SimulatorLemmaD.LinCond` carrying its modular-inverse witness;
- `desc_fiber`: per descriptor, at most one scalar below `N` fires
  (`LinCond.fiber_unique`, merged);
- **`hbad_model`**: `Us.countP (badB N L) ≤ (descs L).length` —
  `K := |L|² + |L|` (ordered pairs; the prose model's `B²/2 + B + 4`
  halves unordered pairs, so the Lean `K` overcounts and the bound is
  correspondingly weaker but valid);
- **`simulator_bound_full` / `probability_full`**: the assembled
  simulation lemma — grid bound `(K + 1) · |coins|` and its division
  form — under the label-side hypotheses: labels are residues
  (`range`), and the two condition families carry modular-inverse
  witnesses (`hinvPair`/`hinvVan` — the primality content of the
  model, stated once as data).
-/
import SimulatorLemmaD
import SimulatorModel

namespace SimulatorHbad

open SimulatorLemmaC
open SimulatorModel

/-! ## Modular and counting helpers -/

private theorem mod_add_mul_N (N a u : Nat) : (a + N * u) % N = a % N := by
  rw [Nat.add_mod, Nat.mul_mod, Nat.mod_self, Nat.zero_mul, Nat.zero_mod,
    Nat.add_zero, Nat.mod_mod]

private theorem mod_add_compat (N a b c : Nat) (h : a % N = b % N) :
    (a + c) % N = (b + c) % N := by
  simp only [Nat.add_mod, h, Nat.mod_mod]

private theorem mod_res_cancel (N r r' t : Nat) (hN : 0 < N) (hr : r < N)
    (hr' : r' < N) (ht : t < N) (h : (r + t) % N = (r' + t) % N) :
    r = r' := by
  have hmod : ∀ x : Nat, N ≤ x → x < N + N → x % N = x - N := by
    intro x h1 h2
    have hx : N + (x - N) = x := by omega
    have h0 : (N + (x - N)) % N = (x - N) % N := by
      rw [Nat.add_mod, Nat.mod_self, Nat.zero_add, Nat.mod_mod]
    calc x % N = (N + (x - N)) % N := by rw [hx]
      _ = (x - N) % N := h0
      _ = x - N := Nat.mod_eq_of_lt (by omega)
  rcases Nat.lt_or_ge (r + t) N with h1 | h1
  · rw [Nat.mod_eq_of_lt h1] at h
    rcases Nat.lt_or_ge (r' + t) N with h2 | h2
    · rw [Nat.mod_eq_of_lt h2] at h; omega
    · rw [hmod _ h2 (by omega)] at h; omega
  · rw [hmod _ h1 (by omega)] at h
    rcases Nat.lt_or_ge (r' + t) N with h2 | h2
    · rw [Nat.mod_eq_of_lt h2] at h; omega
    · rw [hmod _ h2 (by omega)] at h; omega

/-- Cancellation: addition mod `N` is a group operation. -/
private theorem mod_add_cancel (N s s' t : Nat) (hN : 0 < N)
    (h : (s + t) % N = (s' + t) % N) : s % N = s' % N := by
  have e1 := Nat.add_mod s t N
  have e2 := Nat.add_mod s' t N
  rw [e1, e2] at h
  exact mod_res_cancel N (s % N) (s' % N) (t % N) hN (Nat.mod_lt _ hN)
    (Nat.mod_lt _ hN) (Nat.mod_lt _ hN) h

private theorem countP_le_of_imp {α : Type} (p q : α → Bool) (l : List α)
    (h : ∀ a ∈ l, p a = true → q a = true) : l.countP p ≤ l.countP q := by
  induction l with
  | nil => simp
  | cons a as ih =>
    have h' := ih (fun x hx => h x (List.mem_cons_of_mem _ hx))
    by_cases hpa : p a = true
    · have hqa : q a = true := h a List.mem_cons_self hpa
      simp only [List.countP_cons, hpa, hqa]
      simp
      omega
    · have hfa : p a = false := by
        cases hp : p a with
        | false => rfl
        | true => exact absurd hp hpa
      simp only [List.countP_cons, hfa]
      simp
      omega

private theorem any_of_mem {α : Type} (l : List α) (p : α → Bool) (a : α)
    (h : a ∈ l) (hp : p a = true) : l.any p = true := by
  induction l with
  | nil => exact absurd h (by simp)
  | cons x xs ih =>
    rcases List.mem_cons.mp h with rfl | hm
    · simp [hp]
    · simp [ih hm]

/-! ## The descriptor set -/

/-- A coincidence descriptor: a same-curve label pair (collision), or
a single label (vanishing). -/
inductive Desc where
  | pair : Tri → Tri → Desc
  | van : Tri → Desc

/-- The raw coincidence predicate per descriptor. -/
def condF (N : Nat) : Desc → Nat → Bool
  | Desc.pair x y, u =>
      decide (x.c = y.c ∧ val N u x = val N u y ∧ ¬(x.a = y.a ∧ x.b = y.b))
  | Desc.van x, u =>
      decide (val N u x = 0 ∧ ¬(x.a % N = 0 ∧ x.b % N = 0))

/-- All pair- and vanishing-descriptors of a label list. -/
def descs (L : List Tri) : List Desc :=
  L.flatMap (fun x => L.map (fun y => Desc.pair x y)) ++ L.map Desc.van

theorem mem_descs_pair {L : List Tri} {x y : Tri}
    (h : Desc.pair x y ∈ descs L) : x ∈ L ∧ y ∈ L := by
  rcases List.mem_append.mp h with hm | hm
  · obtain ⟨x', hx', hm2⟩ := List.mem_flatMap.mp hm
    obtain ⟨y', hy', heq⟩ := List.mem_map.mp hm2
    injection heq with h1 h2
    exact ⟨h1 ▸ hx', h2 ▸ hy'⟩
  · obtain ⟨x', _, heq⟩ := List.mem_map.mp hm
    exact Desc.noConfusion heq

theorem mem_descs_van {L : List Tri} {x : Tri}
    (h : Desc.van x ∈ descs L) : x ∈ L := by
  rcases List.mem_append.mp h with hm | hm
  · obtain ⟨x', hx', hm2⟩ := List.mem_flatMap.mp hm
    obtain ⟨y', _, heq⟩ := List.mem_map.mp hm2
    exact Desc.noConfusion heq
  · obtain ⟨x', hx', heq⟩ := List.mem_map.mp hm
    injection heq with h1
    exact h1 ▸ hx'

/-! ## Degenerate descriptors never fire -/

/-- Same `b`-coefficient (range labels): a value collision forces an
exact duplicate — the descriptor's non-duplicate premise fails. -/
private theorem pair_eqb_never (N : Nat) (hN : 0 < N) (x y : Tri)
    (hrx : x.a < N) (hry : y.a < N) (hbb : x.b = y.b) (u : Nat)
    (hcond : x.c = y.c ∧ val N u x = val N u y ∧ ¬(x.a = y.a ∧ x.b = y.b)) :
    False := by
  obtain ⟨-, hv, hnd⟩ := hcond
  unfold val at hv
  rw [← hbb] at hv
  have hmod : x.a % N = y.a % N :=
    mod_add_cancel N x.a y.a (x.b * u) hN hv
  rw [Nat.mod_eq_of_lt hrx, Nat.mod_eq_of_lt hry] at hmod
  exact hnd ⟨hmod, hbb⟩

/-- Zero `b`-coefficient (range labels): the value never vanishes when
the label is non-zero mod `N`. -/
private theorem van_zero_never (N : Nat) (x : Tri) (u : Nat) (hb : x.b = 0)
    (hcond : val N u x = 0 ∧ ¬(x.a % N = 0 ∧ x.b % N = 0)) : False := by
  obtain ⟨hv, hnd⟩ := hcond
  unfold val at hv
  rw [hb, Nat.zero_mul, Nat.add_zero] at hv
  exact hnd ⟨hv, by rw [hb, Nat.zero_mod]⟩

/-! ## The conversions to linear conditions -/

/-- A pair collision at `u` is the linear condition
`(x.b + (N - y.b)) % N · u ≡ (y.a + (N - x.a)) % N (mod N)`. -/
private theorem pair_holds (N : Nat) (hN : 0 < N) (x y : Tri) (u : Nat)
    (hrx : x.a < N) (hry : y.a < N) (hrbx : x.b < N) (hrby : y.b < N)
    (inv : Nat) (hinv : ((x.b + (N - y.b)) % N) * inv % N = 1)
    (hv : val N u x = val N u y) :
    (SimulatorLemmaD.LinCond.mk ((y.a + (N - x.a)) % N)
        ((x.b + (N - y.b)) % N) inv hinv).holds u = true := by
  unfold val at hv
  -- Step A: move `N·u` across and fold the `b`-difference
  have hA : (x.a + (x.b + (N - y.b)) * u + y.b * u) % N
      = (y.a + y.b * u) % N := by
    have e1 : x.a + (x.b + (N - y.b)) * u + y.b * u
        = x.a + x.b * u + N * u := by
      calc x.a + (x.b + (N - y.b)) * u + y.b * u
          = x.a + ((x.b + (N - y.b)) * u + y.b * u) := Nat.add_assoc x.a _ _
        _ = x.a + ((x.b + (N - y.b)) + y.b) * u := by
            rw [show ((x.b + (N - y.b)) + y.b) * u
                = (x.b + (N - y.b)) * u + y.b * u from Nat.add_mul _ _ _]
        _ = x.a + (x.b + N) * u := by
            rw [show (x.b + (N - y.b)) + y.b = x.b + N from by omega]
        _ = x.a + (x.b * u + N * u) := by
            rw [show (x.b + N) * u = x.b * u + N * u from Nat.add_mul _ _ _]
        _ = x.a + x.b * u + N * u := (Nat.add_assoc x.a (x.b * u) (N * u)).symm
    rw [e1, mod_add_mul_N]
    exact hv
  -- Step B: cancel `y.b·u`
  have hB : (x.a + (x.b + (N - y.b)) * u) % N = y.a % N :=
    mod_add_cancel N (x.a + (x.b + (N - y.b)) * u) y.a (y.b * u) hN hA
  -- Step C: strip `x.a`, reduce the coefficient
  have hC : (x.b + (N - y.b)) % N * u % N
      = ((y.a + (N - x.a)) % N) % N := by
    have hc := mod_add_compat N (x.a + (x.b + (N - y.b)) * u) y.a (N - x.a) hB
    have eL : x.a + (x.b + (N - y.b)) * u + (N - x.a)
        = (x.b + (N - y.b)) * u + N := by
      calc x.a + (x.b + (N - y.b)) * u + (N - x.a)
          = x.a + ((x.b + (N - y.b)) * u + (N - x.a)) := Nat.add_assoc x.a _ _
        _ = (x.b + (N - y.b)) * u + (x.a + (N - x.a)) :=
              Nat.add_left_comm x.a _ _
        _ = (x.b + (N - y.b)) * u + N := by
            rw [show x.a + (N - x.a) = N from by omega]
    rw [eL] at hc
    have eN : ((x.b + (N - y.b)) * u + N) % N
        = (x.b + (N - y.b)) * u % N := by
      rw [Nat.add_mod, Nat.mod_self, Nat.add_zero, Nat.mod_mod]
    rw [eN] at hc
    rw [Nat.mul_mod] at hc
    rw [Nat.mul_mod, Nat.mod_mod, Nat.mod_mod]
    exact hc
  show decide ((x.b + (N - y.b)) % N * u % N
      = (y.a + (N - x.a)) % N % N) = true
  exact decide_eq_true hC

/-- A vanishing at `u` is the linear condition
`x.b · u ≡ (N - x.a) % N (mod N)`. -/
private theorem van_holds (N : Nat) (x : Tri) (u : Nat) (hrx : x.a < N)
    (inv : Nat) (hinv : x.b * inv % N = 1) (hv : val N u x = 0) :
    (SimulatorLemmaD.LinCond.mk ((N - x.a) % N) x.b inv hinv).holds u = true := by
  unfold val at hv
  have hv' : (x.a + x.b * u) % N = (0 : Nat) % N := by rw [hv, Nat.zero_mod]
  have hc := mod_add_compat N (x.a + x.b * u) 0 (N - x.a) hv'
  have eL : x.a + x.b * u + (N - x.a) = x.b * u + N := by
    calc x.a + x.b * u + (N - x.a)
        = x.a + (x.b * u + (N - x.a)) := Nat.add_assoc x.a _ _
      _ = x.b * u + (x.a + (N - x.a)) := Nat.add_left_comm x.a _ _
      _ = x.b * u + N := by rw [show x.a + (N - x.a) = N from by omega]
  rw [eL] at hc
  have eN : (x.b * u + N) % N = x.b * u % N := by
    rw [Nat.add_mod, Nat.mod_self, Nat.add_zero, Nat.mod_mod]
  rw [eN, Nat.zero_add] at hc
  show decide (x.b * u % N = (N - x.a) % N % N) = true
  rw [Nat.mod_mod]
  exact decide_eq_true hc

/-! ## The label-side setup -/

/-- The label-side hypotheses of the model: labels are residues, and
the two condition families carry modular-inverse witnesses (the
primality content, stated once as data). -/
structure Setup (N : Nat) where
  L : List Tri
  hN : 0 < N
  range : ∀ x ∈ L, x.a < N ∧ x.b < N
  invPair : Tri → Tri → Nat
  invVan : Tri → Nat
  hinvPair : ∀ x ∈ L, ∀ y ∈ L, x.b ≠ y.b →
      ((x.b + (N - y.b)) % N) * (invPair x y) % N = 1
  hinvVan : ∀ x ∈ L, x.b ≠ 0 → x.b * (invVan x) % N = 1

/-! ## Fiber uniqueness per descriptor -/

/-- Each descriptor fires for at most one scalar below `N`. -/
theorem desc_fiber (N : Nat) (S : Setup N) (u1 u2 : Nat)
    (hu1 : u1 < N) (hu2 : u2 < N) :
    ∀ c ∈ descs S.L, condF N c u1 = true → condF N c u2 = true → u1 = u2 := by
  intro c hc h1 h2
  cases c with
  | pair x y =>
    obtain ⟨hx, hy⟩ := mem_descs_pair hc
    obtain ⟨hrx, hrbx⟩ := S.range x hx
    obtain ⟨hry, hrby⟩ := S.range y hy
    by_cases hbb : x.b = y.b
    · exact (pair_eqb_never N S.hN x y hrx hry hbb u1
        (of_decide_eq_true h1)).elim
    · obtain ⟨-, hv1, -⟩ := of_decide_eq_true h1
      obtain ⟨-, hv2, -⟩ := of_decide_eq_true h2
      have hw := S.hinvPair x hx y hy hbb
      exact (SimulatorLemmaD.LinCond.mk ((y.a + (N - x.a)) % N)
        ((x.b + (N - y.b)) % N) (S.invPair x y) hw).fiber_unique u1 u2
        (pair_holds N S.hN x y u1 hrx hry hrbx hrby (S.invPair x y) hw hv1)
        (pair_holds N S.hN x y u2 hrx hry hrbx hrby (S.invPair x y) hw hv2)
        hu1 hu2
  | van x =>
    obtain hx := mem_descs_van hc
    obtain ⟨hrx, -⟩ := S.range x hx
    by_cases hb : x.b = 0
    · exact (van_zero_never N x u1 hb (of_decide_eq_true h1)).elim
    · obtain ⟨hv1, -⟩ := of_decide_eq_true h1
      obtain ⟨hv2, -⟩ := of_decide_eq_true h2
      have hw := S.hinvVan x hx hb
      exact (SimulatorLemmaD.LinCond.mk ((N - x.a) % N) x.b (S.invVan x) hw).fiber_unique u1 u2
        (van_holds N x u1 hrx (S.invVan x) hw hv1)
        (van_holds N x u2 hrx (S.invVan x) hw hv2)
        hu1 hu2

/-! ## The decomposition -/

/-- A coincidence at `u` implies some descriptor fires. -/
theorem badB_desc (N u : Nat) (L : List Tri) (h : badB N L u = true) :
    (descs L).any (fun c => condF N c u) = true := by
  rw [badB_true_iff] at h
  unfold CoincidenceFree at h
  by_cases h1 : ∀ x ∈ L, ∀ y ∈ L,
      x.c = y.c ∧ val N u x = val N u y → x.a = y.a ∧ x.b = y.b
  · by_cases h2 : ∀ x ∈ L, val N u x = 0 → x.a % N = 0 ∧ x.b % N = 0
    · exact absurd ⟨h1, h2⟩ h
    · have hex : ∃ x ∈ L, val N u x = 0 ∧ ¬(x.a % N = 0 ∧ x.b % N = 0) := by
        apply Classical.byContradiction
        intro hc
        apply h2
        intro x hx hv
        exact Classical.byContradiction (fun hxab => hc ⟨x, hx, hv, hxab⟩)
      obtain ⟨x, hx, hv, hnd⟩ := hex
      refine any_of_mem _ _ (Desc.van x)
        (List.mem_append.mpr (Or.inr (List.mem_map.mpr ⟨x, hx, rfl⟩))) ?_
      exact decide_eq_true ⟨hv, hnd⟩
  · have hex : ∃ x ∈ L, ∃ y ∈ L,
        (x.c = y.c ∧ val N u x = val N u y) ∧ ¬(x.a = y.a ∧ x.b = y.b) := by
      apply Classical.byContradiction
      intro hc
      apply h1
      intro x hx y hy hp
      exact Classical.byContradiction (fun hnd => hc ⟨x, hx, y, hy, hp, hnd⟩)
    obtain ⟨x, hx, y, hy, hp, hnd⟩ := hex
    obtain ⟨hc, hv⟩ := hp
    refine any_of_mem _ _ (Desc.pair x y)
      (List.mem_append.mpr (Or.inl (List.mem_flatMap.mpr
        ⟨x, hx, List.mem_map.mpr ⟨y, hy, rfl⟩⟩))) ?_
    exact decide_eq_true ⟨hc, hv, hnd⟩

/-! ## `hbad` and the assembled lemma -/

/-- **`hbad` for the model**: per coin sequence (the predicate is
coin-independent), at most `(descs L).length = |L|² + |L|` scalars
suffer a coincidence. -/
theorem hbad_model (N : Nat) (S : Setup N) (Us : List Nat)
    (hU : Us.Nodup) (hres : ∀ u ∈ Us, u < N) :
    Us.countP (fun u => badB N S.L u) ≤ (descs S.L).length := by
  have hmono : Us.countP (fun u => badB N S.L u) ≤
      Us.countP (fun u => (descs S.L).any (fun c => condF N c u)) :=
    countP_le_of_imp _ _ _ (fun u _ hbu => badB_desc N u S.L hbu)
  exact Nat.le_trans hmono (SimulatorLemmaD.countP_any_le_of_fiber (descs S.L)
    (fun c u => condF N c u) Us hU
    (fun c hc u1 hu1 u2 hu2 hf1 hf2 =>
      desc_fiber N S u1 u2 (hres u1 hu1) (hres u2 hu2) c hc hf1 hf2))

/-- **The full simulation lemma for the model**: over the
(coins x scalars) grid, successes number at most
`(K + 1) · |coins|` with `K = |L|² + |L|` — every hypothesis of the
corrected simulation lemma is now discharged in core Lean 4. -/
theorem simulator_bound_full {Ω Token : Type}
    (N : Nat) (S : Setup N) (coinsOf : Ω → Nat → Token)
    (adv : List Token → Tri) (guess : List Token → Nat) (fuel : Nat)
    (hadv : ∀ ts, adv ts ∈ S.L)
    (Ωs : List Ω) (Us : List Nat) (hU : Us.Nodup) (hres : ∀ u ∈ Us, u < N) :
    (SimulatorBound.grid Ωs Us).countP
        (fun p => succB N coinsOf adv guess fuel p.1 p.2)
      ≤ ((descs S.L).length + 1) * Ωs.length :=
  SimulatorModel.simulator_bound_model N coinsOf adv guess fuel S.L hadv Ωs Us
    (descs S.L).length hU (fun ω _ => hbad_model N S Us hU hres)

/-- **The division form**: the success probability over the grid is at
most `(K + 1) / |Us|`. -/
theorem probability_full {Ω Token : Type}
    (N : Nat) (S : Setup N) (coinsOf : Ω → Nat → Token)
    (adv : List Token → Tri) (guess : List Token → Nat) (fuel : Nat)
    (hadv : ∀ ts, adv ts ∈ S.L)
    (Ωs : List Ω) (Us : List Nat) (hU : Us.Nodup)
    (hΩ : Ωs ≠ []) (hUs : Us ≠ []) (hres : ∀ u ∈ Us, u < N) :
    (SimulatorBound.grid Ωs Us).countP
        (fun p => succB N coinsOf adv guess fuel p.1 p.2)
      / (Ωs.length * Us.length)
      ≤ ((descs S.L).length + 1) / Us.length :=
  SimulatorBound.probability_corollary (outVal coinsOf adv guess fuel)
    (fun _ u => badB N S.L u) (fun ω u => succB N coinsOf adv guess fuel ω u)
    Ωs Us (descs S.L).length hU hΩ hUs
    (fun ω _ => hbad_model N S Us hU hres)
    (fun ω _ u _ hs => hsucc_model N coinsOf adv guess fuel S.L hadv ω u hs)

end SimulatorHbad
