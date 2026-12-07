/-
  MpSplit.lean — a system on the terminals alone does not split the operands;
  with gate variables it can.

  The header of MpNets.lean and README section 18 record a reading: in a
  separated system no split puts an x-bit on the A side and a y-bit on the
  B side. That is true for systems on the terminals alone and false for
  networks. This file proves both.

  Proved here:

    * Arithmetic: `Nat.ofBits` of a single bit is a power of `2`
      (`ofBits_indicator`); a number below `2 ^ b` whose first `b` bits are
      `0` is `0` (`eq_zero_of_testBit_false`); an odd number at least `2`
      divides no power of `2` (`not_dvd_two_pow`).
    * `inputs_not_split` — **for a system on the terminals whose solutions
      are the points of `M_p`, with `2 ≤ p ≤ 2 ^ b` and `p` odd, no
      separated split has an x-bit on the A side and a y-bit on the B
      side.** The two points with one input bit set have product `0`, so
      they agree on every z-bit, and they agree on the separator (an x-bit
      in A is not in S, nor is a y-bit in B). The bridge completes their two
      sides to a solution with inputs `(2 ^ i, 2 ^ j)` and every z-bit `0`.
    * `y_bits_not_in_B` — for a covering split of such a system that puts
      an x-bit on the A side, every y-bit is on the A side or in the
      separator.
    * `toy_not_separated` — the monolithic constraint `z = x · y mod 3` at
      `b = 2` is not separated by `{x₀} | {y₀}`.
    * `network_splits` — **with gate variables the statement fails.** A
      network at `b = 1`, `p = 3` with a gate that copies `x` into the
      separator (`s := x` in S, `g := s ∧ y` in B) is a network for `M_3`,
      and its split `A = {x}`, `B = {y, g, z}`, `S = {s}` is separated.

  What this corrects. The reading of MpNets.lean was stated without the
  qualifier "on the terminals alone". With gates in the separator the two
  points need not agree there. So the consequence drawn there is to be
  read for systems on the terminals only: such a system has no network,
  and for networks the rows that fix an operand face a side that may well
  carry input bits.

  Same environment as MpNets.lean, with MpNets.olean compiled first.
  Audit: mp_split_audit.log (standard axioms, no sorryAx).
-/

import MpNets

open Classical Bridge0 BagSeparator BridgeSep Door4FromFibres RectangleFibre Door4Network
  Door4Classes MpModel Door4Except MpNets

namespace MpSplit

/-! ## 1. Arithmetic -/

/-- **`Nat.ofBits` of a single bit is a power of `2`.** -/
theorem ofBits_indicator (b i : ℕ) (h : i < b) :
    Nat.ofBits (fun k : Fin b => decide (k = (⟨i, h⟩ : Fin b))) = 2 ^ i := by
  refine Nat.eq_of_testBit_eq (fun k => ?_)
  rw [Nat.testBit_ofBits, Nat.testBit_two_pow]
  by_cases hk : k < b
  · rw [dif_pos hk]
    simp [eq_comm]
  · rw [dif_neg hk]
    have hbk : b ≤ k := by omega
    have hik : i < k := Nat.lt_of_lt_of_le h hbk
    simp [ne_of_lt hik]

/-- **`Nat.ofBits` of the constant `false` is `0`.** -/
theorem ofBits_false (b : ℕ) : Nat.ofBits (fun _ : Fin b => false) = 0 := by
  refine Nat.eq_of_testBit_eq (fun k => ?_)
  rw [Nat.testBit_ofBits]
  by_cases hk : k < b
  · rw [dif_pos hk, Nat.zero_testBit]
  · rw [dif_neg hk, Nat.zero_testBit]

/-- **A number below `2 ^ b` whose first `b` bits are `0` is `0`.** -/
theorem eq_zero_of_testBit_false {c b : ℕ} (hb : c < 2 ^ b)
    (h : ∀ k : ℕ, k < b → c.testBit k = false) : c = 0 := by
  have h0 : c % 2 ^ b = 0 := by
    refine Nat.eq_of_testBit_eq (fun k => ?_)
    rw [Nat.testBit_mod_two_pow, Nat.zero_testBit]
    by_cases hk : k < b
    · simp [hk, h k hk]
    · simp [hk]
  rwa [Nat.mod_eq_of_lt hb] at h0

/-- **An odd number at least `2` divides no power of `2`.** -/
theorem not_dvd_two_pow {p : ℕ} (hp : 2 ≤ p) (hodd : ¬ Even p) (n : ℕ) :
    ¬ (p ∣ 2 ^ n) := by
  have h2 : ¬ 2 ∣ p := fun h => hodd (even_iff_two_dvd.mpr h)
  have hcop : p.Coprime 2 := Nat.Coprime.symm ((Nat.prime_two.coprime_iff_not_dvd).mpr h2)
  induction n with
  | zero =>
    intro h
    have := Nat.le_of_dvd (Nat.zero_lt_one) h
    omega
  | succ n ih =>
    intro h
    rw [Nat.pow_succ] at h
    exact ih (hcop.dvd_mul_right.mp h)

/-! ## 2. Two points of `M_p` -/

/-- The point of `M_p` with the x-bit `i` set and every other input bit `0`. -/
def ptX (b p : ℕ) (i : Fin b) : MpModel.Var b → Bool :=
  mk p (fun k => decide (k = i)) (fun _ => false)

/-- The point of `M_p` with the y-bit `j` set and every other input bit `0`. -/
def ptY (b p : ℕ) (j : Fin b) : MpModel.Var b → Bool :=
  mk p (fun _ => false) (fun k => decide (k = j))

lemma ptX_isMp (b p : ℕ) (i : Fin b) : IsMp p (ptX b p i) := mk_isMp p _ _

lemma ptY_isMp (b p : ℕ) (j : Fin b) : IsMp p (ptY b p j) := mk_isMp p _ _

/-- Both products are `0`: every z-bit of either point is `0`. -/
lemma ptX_z (b p : ℕ) (i : Fin b) (k : Fin b) :
    ptX b p i (Sum.inr (Sum.inr k)) = false := by
  show (Nat.ofBits (fun k => decide (k = i)) * Nat.ofBits (fun _ : Fin b => false) % p).testBit k
    = false
  rw [ofBits_false]
  simp

lemma ptY_z (b p : ℕ) (j : Fin b) (k : Fin b) :
    ptY b p j (Sum.inr (Sum.inr k)) = false := by
  show (Nat.ofBits (fun _ : Fin b => false) * Nat.ofBits (fun k => decide (k = j)) % p).testBit k
    = false
  rw [ofBits_false]
  simp

/-! ## 3. The theorem for systems on the terminals -/

/-- **A system on the terminals alone does not split the operands.** If the
solutions of `cs` are exactly the points of `M_p`, with `2 ≤ p ≤ 2 ^ b` and
`p` odd, then no separated split has an x-bit on the A side and a y-bit on
the B side. -/
theorem inputs_not_split (b p : ℕ) (cs : Set (Constraint (MpModel.Var b)))
    (hmodel : ∀ z, Sat cs z ↔ IsMp p z) (hp : 2 ≤ p) (hpb : p ≤ 2 ^ b) (hodd : ¬ Even p)
    {A B S : Set (MpModel.Var b)} (hsep : Separated cs A B S) (hAB : ∀ x, x ∈ A → x ∉ B)
    (hAS : ∀ x, x ∈ A → x ∉ S) (hBS : ∀ x, x ∈ B → x ∉ S)
    (i j : Fin b) (hx : (Sum.inl i : MpModel.Var b) ∈ A)
    (hy : (Sum.inr (Sum.inl j) : MpModel.Var b) ∈ B) : False := by
  -- the two points agree on the separator
  have hS : Set.EqOn (ptY b p j) (ptX b p i) S := by
    show ∀ v : Fin b ⊕ Fin b ⊕ Fin b, v ∈ S → ptY b p j v = ptX b p i v
    intro v hv
    rcases v with k | k | k
    · by_cases hki : k = i
      · subst hki
        exact absurd hv (hAS _ hx)
      · simp [ptY, ptX, mk, hki]
    · by_cases hkj : k = j
      · subst hkj
        exact absurd hv (hBS _ hy)
      · simp [ptY, ptX, mk, hkj]
    · rw [ptY_z, ptX_z]
  have hu : Aside cs A S (ptX b p i) (ptX b p i) :=
    ⟨ptX b p i, (hmodel _).mpr (ptX_isMp b p i), fun _ _ => rfl, fun _ _ => rfl⟩
  have hw : Bside cs B S (ptX b p i) (ptY b p j) :=
    ⟨ptY b p j, (hmodel _).mpr (ptY_isMp b p j), hS, fun _ _ => rfl⟩
  have hcomb := combine_sat cs hsep hAB hAS hBS (ptX b p i) (ptX b p i) (ptY b p j) hu hw
  -- the inputs of the combined assignment
  have hX : xpart (combine A B (ptX b p i) (ptY b p j) (ptX b p i))
      = fun k => decide (k = i) := by
    funext k
    show combine A B (ptX b p i) (ptY b p j) (ptX b p i) (Sum.inl k) = decide (k = i)
    show (if (Sum.inl k : MpModel.Var b) ∈ A then ptX b p i (Sum.inl k)
        else if (Sum.inl k : MpModel.Var b) ∈ B then ptY b p j (Sum.inl k)
        else ptX b p i (Sum.inl k)) = decide (k = i)
    split
    · next hA => simp only [ptX, mk]
    · next hA =>
      split
      · next hB =>
        have hki : k ≠ i := fun h => hAB _ hx (h ▸ hB)
        simp [ptY, mk, hki]
      · next hB => simp only [ptX, mk]
  have hY : ypart (combine A B (ptX b p i) (ptY b p j) (ptX b p i))
      = fun k => decide (k = j) := by
    funext k
    show combine A B (ptX b p i) (ptY b p j) (ptX b p i) (Sum.inr (Sum.inl k)) = decide (k = j)
    show (if (Sum.inr (Sum.inl k) : MpModel.Var b) ∈ A then ptX b p i (Sum.inr (Sum.inl k))
        else if (Sum.inr (Sum.inl k) : MpModel.Var b) ∈ B then ptY b p j (Sum.inr (Sum.inl k))
        else ptX b p i (Sum.inr (Sum.inl k))) = decide (k = j)
    split
    · next hA =>
      have hkj : k ≠ j := fun h => hAB _ (h ▸ hA) hy
      simp [ptX, mk, hkj]
    · next hA =>
      split
      · next hB => simp only [ptY, mk]
      · next hB =>
        have hkj : k ≠ j := fun h => hB (h ▸ hy)
        simp [ptX, mk, hkj]
  -- every z-bit of the combined assignment is `0`
  have hZ : ∀ k : Fin b,
      combine A B (ptX b p i) (ptY b p j) (ptX b p i) (Sum.inr (Sum.inr k)) = false := by
    intro k
    show (if (Sum.inr (Sum.inr k) : MpModel.Var b) ∈ A then ptX b p i (Sum.inr (Sum.inr k))
        else if (Sum.inr (Sum.inr k) : MpModel.Var b) ∈ B then ptY b p j (Sum.inr (Sum.inr k))
        else ptX b p i (Sum.inr (Sum.inr k))) = false
    split
    · next hA => rw [ptX_z]
    · next hA =>
      split
      · next hB => rw [ptY_z]
      · next hB => rw [ptX_z]
  -- it is a point of `M_p` with inputs `(2 ^ i, 2 ^ j)`
  have hmp : IsMp p (combine A B (ptX b p i) (ptY b p j) (ptX b p i)) := (hmodel _).mp hcomb
  have heq := isMp_eq p hmp
  rw [hX, hY] at heq
  have hoX : Nat.ofBits (fun k : Fin b => decide (k = i)) = 2 ^ (i : ℕ) :=
    ofBits_indicator b _ i.isLt
  have hoY : Nat.ofBits (fun k : Fin b => decide (k = j)) = 2 ^ (j : ℕ) :=
    ofBits_indicator b _ j.isLt
  have hbits : ∀ k : ℕ, (2 ^ ((i : ℕ) + (j : ℕ)) % p).testBit k = false := by
    intro k
    by_cases hk : k < b
    · have h1 := congrFun heq (Sum.inr (Sum.inr ⟨k, hk⟩))
      rw [hZ ⟨k, hk⟩, mk, show ((⟨k, hk⟩ : Fin b) : ℕ) = k from rfl, hoX, hoY,
        ← Nat.pow_add] at h1
      exact h1.symm
    · have hl : 2 ^ ((i : ℕ) + (j : ℕ)) % p < 2 ^ b :=
        Nat.lt_of_lt_of_le (Nat.mod_lt _ (by omega)) hpb
      rw [← Nat.mod_eq_of_lt hl, Nat.testBit_mod_two_pow]
      simp [hk]
  have hc0 : 2 ^ ((i : ℕ) + (j : ℕ)) % p = 0 :=
    eq_zero_of_testBit_false (Nat.lt_of_lt_of_le (Nat.mod_lt _ (by omega)) hpb)
      (fun k _ => hbits k)
  exact not_dvd_two_pow hp hodd _ ((Nat.dvd_iff_mod_eq_zero).mpr hc0)

/-- **For a covering split of a system on the terminals that puts an x-bit
on the A side, every y-bit is on the A side or in the separator.** -/
theorem y_bits_not_in_B (b p : ℕ) (cs : Set (Constraint (MpModel.Var b)))
    (hmodel : ∀ z, Sat cs z ↔ IsMp p z) (hp : 2 ≤ p) (hpb : p ≤ 2 ^ b) (hodd : ¬ Even p)
    {A B S : Set (MpModel.Var b)} (hsep : Separated cs A B S) (hAB : ∀ x, x ∈ A → x ∉ B)
    (hAS : ∀ x, x ∈ A → x ∉ S) (hBS : ∀ x, x ∈ B → x ∉ S)
    (hcover : ∀ x, x ∈ A ∨ x ∈ B ∨ x ∈ S) (i : Fin b)
    (hx : (Sum.inl i : MpModel.Var b) ∈ A)
    (j : Fin b) :
    (Sum.inr (Sum.inl j) : MpModel.Var b) ∈ A ∨
      (Sum.inr (Sum.inl j) : MpModel.Var b) ∈ S := by
  rcases hcover _ with h | h | h
  · exact Or.inl h
  · exact absurd h (fun h =>
      inputs_not_split b p cs hmodel hp hpb hodd hsep hAB hAS hBS i j hx h)
  · exact Or.inr h

/-! ## 4. An instance on the monolithic constraint -/

/-- **The monolithic constraint is not separated by `x₀ | y₀`.** The
hypotheses of `inputs_not_split` hold for `{mpConstraint 2 3}`; the split
`{x₀} | {y₀} | ∅` satisfies the three disjointness conditions; so it is not
separated. -/
theorem toy_not_separated :
    ¬ Separated ({mpConstraint 2 3} : Set (Constraint (MpModel.Var 2)))
      ({Sum.inl (0 : Fin 2)} : Set (MpModel.Var 2)) ({Sum.inr (Sum.inl (0 : Fin 2))})
      (∅ : Set (MpModel.Var 2)) := by
  intro hsep
  refine inputs_not_split 2 3 _ (sat_mpConstraint 2 3) (by norm_num) (by norm_num) (by decide)
    hsep (by simp) (by simp) (by simp) 0 0 (by simp) (by simp)

/-! ## 5. With gate variables the statement fails -/

/-- The variables of the copy network: the three terminals, the gate `s`
that copies `x`, and the gate `g = s ∧ y`. -/
def cpX : NetVar 1 2 := Sum.inl (Sum.inl 0)
def cpY : NetVar 1 2 := Sum.inl (Sum.inr (Sum.inl 0))
def cpZ : NetVar 1 2 := Sum.inl (Sum.inr (Sum.inr 0))
def cpS : NetVar 1 2 := Sum.inr 0
def cpG : NetVar 1 2 := Sum.inr 1

/-- `s = x`. -/
def copyC1 : Constraint (NetVar 1 2) where
  scope := {cpX, cpS}
  pred a := a cpS = a cpX
  dep v v' h := by
    have h1 : v cpS = v' cpS := h (by simp)
    have h2 : v cpX = v' cpX := h (by simp)
    simp only [h1, h2]

/-- `g = s ∧ y`. -/
def copyC2 : Constraint (NetVar 1 2) where
  scope := {cpS, cpY, cpG}
  pred a := a cpG = (a cpS && a cpY)
  dep v v' h := by
    have h1 : v cpG = v' cpG := h (by simp)
    have h2 : v cpS = v' cpS := h (by simp)
    have h3 : v cpY = v' cpY := h (by simp)
    simp only [h1, h2, h3]

/-- `z = g`. -/
def copyC3 : Constraint (NetVar 1 2) where
  scope := {cpG, cpZ}
  pred a := a cpZ = a cpG
  dep v v' h := by
    have h1 : v cpZ = v' cpZ := h (by simp)
    have h2 : v cpG = v' cpG := h (by simp)
    simp only [h1, h2]

/-- The copy network. -/
def copyNs : Set (Constraint (NetVar 1 2)) := {copyC1, copyC2, copyC3}

theorem sat_copyNs (a : NetVar 1 2 → Bool) :
    Sat copyNs a ↔ a cpS = a cpX ∧ a cpG = (a cpS && a cpY) ∧ a cpZ = a cpG := by
  constructor
  · intro h
    exact ⟨h copyC1 (by simp [copyNs]), h copyC2 (by simp [copyNs]),
      h copyC3 (by simp [copyNs])⟩
  · rintro ⟨h1, h2, h3⟩ c hc
    have h : c = copyC1 ∨ c = copyC2 ∨ c = copyC3 := by simpa [copyNs] using hc
    rcases h with rfl | rfl | rfl
    · exact h1
    · exact h2
    · exact h3

/-- The gate values of the solution with terminal part `z`. -/
def copyGates (z : MpModel.Var 1 → Bool) : Fin 2 → Bool := fun k =>
  if k = 0 then z (Sum.inl 0) else z (Sum.inl 0) && z (Sum.inr (Sum.inl 0))

lemma copyGates_zero (z : MpModel.Var 1 → Bool) : copyGates z 0 = z (Sum.inl 0) := if_pos rfl

lemma copyGates_one (z : MpModel.Var 1 → Bool) :
    copyGates z 1 = (z (Sum.inl 0) && z (Sum.inr (Sum.inl 0))) := by
  show (if (1 : Fin 2) = 0 then z (Sum.inl 0)
      else z (Sum.inl 0) && z (Sum.inr (Sum.inl 0))) = _
  rw [if_neg (by decide)]

/-- The copy network computes `M_3`. -/
theorem copyProjects : Projects 1 3 2 copyNs := by
  intro z
  have h0 : ∀ i : Fin 1, i = 0 := fun i => Subsingleton.elim i 0
  have hx : xpart z = fun _ => z (Sum.inl 0) := by
    funext i
    rw [h0 i]
    rfl
  have hy : ypart z = fun _ => z (Sum.inr (Sum.inl 0)) := by
    funext i
    rw [h0 i]
    rfl
  have hzp : ∀ i : Fin 1, zpart z i = z (Sum.inr (Sum.inr 0)) := by
    intro i
    rw [h0 i]
    rfl
  constructor
  · intro h
    have hi : zpart z 0 = (Nat.ofBits (xpart z) * Nat.ofBits (ypart z) % 3).testBit 0 := h 0
    rw [hx, hy, MpNets.toy_arith, hzp 0] at hi
    refine ⟨copyGates z, ?_⟩
    rw [sat_copyNs]
    simp only [cpX, cpY, cpZ, cpS, cpG, Sum.elim_inl, Sum.elim_inr, copyGates_zero,
      copyGates_one]
    exact ⟨trivial, trivial, hi⟩
  · rintro ⟨u, hu⟩
    rw [sat_copyNs] at hu
    simp only [cpX, cpY, cpZ, cpS, cpG, Sum.elim_inl, Sum.elim_inr] at hu
    intro i
    rw [hzp i, hu.2.2, hu.2.1, hu.1, hx, hy, h0 i, Fin.val_zero, MpNets.toy_arith]

/-- The copy network is determined by its inputs. -/
theorem copyDetermined : Determined 1 2 copyNs := by
  intro a a' ha ha' hxxy hyyy
  rw [sat_copyNs] at ha ha'
  have hxy : a cpX = a' cpX ∧ a cpY = a' cpY := ⟨congrFun hxxy 0, congrFun hyyy 0⟩
  have hs : a cpS = a' cpS := by rw [ha.1, ha'.1, hxy.1]
  have hg : a cpG = a' cpG := by rw [ha.2.1, ha'.2.1, hs, hxy.2]
  have hzz : a cpZ = a' cpZ := by rw [ha.2.2, ha'.2.2, hg]
  funext v
  have h0 : ∀ i : Fin 1, i = 0 := fun i => Subsingleton.elim i 0
  rcases v with (⟨i | i⟩ | i)
  · rw [h0 i]
    show a cpX = a' cpX
    exact hxy.1
  · rcases i with i | i
    · rw [h0 i]
      show a cpY = a' cpY
      exact hxy.2
    · rw [h0 i]
      show a cpZ = a' cpZ
      exact hzz
  · have hi : i = 0 ∨ i = 1 := by omega
    rcases hi with rfl | rfl
    · show a cpS = a' cpS
      exact hs
    · show a cpG = a' cpG
      exact hg

/-- The split of the copy network: `A = {x}`, `B = {y, g, z}`, `S = {s}`. -/
def copyA : Set (NetVar 1 2) := {cpX}
def copyB : Set (NetVar 1 2) := {cpY, cpG, cpZ}
def copyS : Set (NetVar 1 2) := {cpS}

theorem copySeparated : Separated copyNs copyA copyB copyS := by
  intro c hc
  have h : c = copyC1 ∨ c = copyC2 ∨ c = copyC3 := by simpa [copyNs] using hc
  rcases h with rfl | rfl | rfl
  · left
    intro x hx
    simp only [copyC1, Set.mem_insert_iff, Set.mem_singleton_iff] at hx
    rcases hx with rfl | rfl <;> simp [copyA, copyS]
  · right
    intro x hx
    simp only [copyC2, Set.mem_insert_iff, Set.mem_singleton_iff] at hx
    rcases hx with rfl | rfl | rfl <;> simp [copyB, copyS]
  · right
    intro x hx
    simp only [copyC3, Set.mem_insert_iff, Set.mem_singleton_iff] at hx
    rcases hx with rfl | rfl <;> simp [copyB, copyS]

/-- **With gate variables the statement of `inputs_not_split` fails.** The
copy network is a network for `M_3`, determined by its inputs; its split
has the x-bit on the A side and the y-bit on the B side, and is separated.
The gate `s` carries the value of `x` across the separator, which is what
the two points of `inputs_not_split` cannot do when S holds terminals only. -/
theorem network_splits :
    Separated copyNs copyA copyB copyS ∧ Projects 1 3 2 copyNs ∧ Determined 1 2 copyNs ∧
      (Sum.inl (Sum.inl 0) : NetVar 1 2) ∈ copyA ∧
      (Sum.inl (Sum.inr (Sum.inl 0)) : NetVar 1 2) ∈ copyB :=
  ⟨copySeparated, copyProjects, copyDetermined, by simp [copyA, cpX], by simp [copyB, cpY]⟩

end MpSplit
