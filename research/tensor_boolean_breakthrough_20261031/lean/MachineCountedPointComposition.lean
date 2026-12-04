import MachineBooleanNetlist

/-! Counted query components over materialized input words and bits.
Input acquisition, table construction, uniform program construction, physical allocation
and complete collector execution remain outside these contracts. -/

namespace TensorBoundaryBounds.BooleanNetlist

open WeierstrassCurve WeierstrassCurve.Affine
open scoped BigOperators

def countedBinaryScalar {α : Type} (add : α → α → Counted (Option α)) (zero base : α) :
    List Bool → Counted (Option α)
  | [] => ⟨some zero,1⟩
  | bit :: bits =>
    let tail := countedBinaryScalar add zero base bits
    match tail.value with
    | none => ⟨none,tail.steps+1⟩
    | some q =>
      let doubled := add q q
      match doubled.value with
      | none => ⟨none,tail.steps+doubled.steps+2⟩
      | some d =>
        if bit then
          let final := add d base
          ⟨final.value,tail.steps+doubled.steps+final.steps+3⟩
        else ⟨some d,tail.steps+doubled.steps+3⟩

theorem countedBinaryScalar_spec {α G : Type} [AddMonoid G]
    (R : α → G → Prop) (add : α → α → Counted (Option α)) (zero base : α) (P : G)
    (D : ℕ) (hz : R zero 0) (hb : R base P)
    (ha : ∀ x y X Y, R x X → R y Y →
      ∃ z, (add x y).value = some z ∧ R z (X+Y) ∧ (add x y).steps ≤ D)
    (bits : List Bool) :
    ∃ q, (countedBinaryScalar add zero base bits).value = some q ∧
      R q (PrimeModularGates.decode bits • P) ∧
      (countedBinaryScalar add zero base bits).steps ≤ bits.length*(2*D+3)+1 := by
  induction bits with
  | nil => exact ⟨zero,rfl,by simpa only [PrimeModularGates.decode,zero_nsmul] using hz,by simp [countedBinaryScalar]⟩
  | cons bit bits ih =>
    obtain ⟨q,hq,hRq,hT⟩ := ih
    obtain ⟨d,hd,hRd,hD⟩ := ha q q _ _ hRq hRq
    cases bit with
    | false =>
      refine ⟨d,?_,?_,?_⟩
      · simp only [countedBinaryScalar,hq,hd,Bool.false_eq_true,ite_false]
      · simpa only [PrimeModularGates.decode,Bool.toNat_false,zero_add,mul_nsmul',two_nsmul] using hRd
      · simp only [countedBinaryScalar,hq,hd,Bool.false_eq_true,ite_false,List.length_cons]
        nlinarith
    | true =>
      obtain ⟨e,he,hRe,hE⟩ := ha d base _ _ hRd hb
      refine ⟨e,?_,?_,?_⟩
      · simp only [countedBinaryScalar,hq,hd,ite_true,he]
      · have hcomm : (1 + 2*PrimeModularGates.decode bits) • P =
            (PrimeModularGates.decode bits • P + PrimeModularGates.decode bits • P) + P := by
          rw [Nat.add_comm,add_nsmul,mul_nsmul',two_nsmul,one_nsmul]
        simpa only [PrimeModularGates.decode,Bool.toNat_true,hcomm] using hRe
      · simp only [countedBinaryScalar,hq,hd,ite_true,List.length_cons]
        nlinarith

def countedLinearCombination {α : Type} (add : α → α → Counted (Option α)) (zero : α) :
    {n : ℕ} → (Fin n → α) → (Fin n → List Bool) → Counted (Option α)
  | 0, _, _ => ⟨some zero,1⟩
  | _+1, bases, bits =>
    let head := countedBinaryScalar add zero (bases 0) (bits 0)
    match head.value with
    | none => ⟨none,head.steps+1⟩
    | some p =>
      let tail := countedLinearCombination add zero (fun i => bases i.succ) (fun i => bits i.succ)
      match tail.value with
      | none => ⟨none,head.steps+tail.steps+2⟩
      | some q =>
        let joined := add p q
        ⟨joined.value,head.steps+tail.steps+joined.steps+3⟩

theorem countedLinearCombination_spec {α G : Type} [AddCommMonoid G]
    (R : α → G → Prop) (add : α → α → Counted (Option α)) (zero : α)
    (D : ℕ) (hz : R zero 0)
    (ha : ∀ x y X Y, R x X → R y Y →
      ∃ z, (add x y).value = some z ∧ R z (X+Y) ∧ (add x y).steps ≤ D)
    {n : ℕ} (bases : Fin n → α) (P : Fin n → G) (bits : Fin n → List Bool)
    (hb : ∀ i, R (bases i) (P i)) :
    ∃ q, (countedLinearCombination add zero bases bits).value = some q ∧
      R q (∑ i, PrimeModularGates.decode (bits i) • P i) ∧
      (countedLinearCombination add zero bases bits).steps ≤
        (∑ i, (bits i).length)*(2*D+3)+n*(D+4)+1 := by
  induction n with
  | zero => exact ⟨zero,rfl,by simpa using hz,by simp [countedLinearCombination]⟩
  | succ n ih =>
    obtain ⟨p,hp,hRp,hS⟩ := countedBinaryScalar_spec R add zero (bases 0) (P 0) D hz (hb 0) ha (bits 0)
    obtain ⟨q,hq,hRq,hT⟩ := ih (fun i => bases i.succ) (fun i => P i.succ) (fun i => bits i.succ) (fun i => hb i.succ)
    obtain ⟨z,hz,hRz,hA⟩ := ha p q _ _ hRp hRq
    refine ⟨z,?_,?_,?_⟩
    · simp only [countedLinearCombination,hp,hq,hz]
    · simpa only [Fin.sum_univ_succ] using hRz
    · simp only [countedLinearCombination,hp,hq,Fin.sum_univ_succ]
      nlinarith

def selectBinaryRecord {α : Type} : List α → List Bool → Counted (Option α)
  | [], _ => ⟨none,1⟩
  | x :: xs, address =>
    let zero := zeroAddress address
    if zero.value then ⟨some x,zero.steps+1⟩
    else
      let next := predAddress address
      let tail := selectBinaryRecord xs next.value
      ⟨tail.value,zero.steps+next.steps+tail.steps+1⟩

theorem selectBinaryRecord_value {α : Type} (xs : List α) (address : List Bool) :
    (selectBinaryRecord xs address).value = xs[PrimeModularGates.decode address]? := by
  induction xs generalizing address with
  | nil => rfl
  | cons x xs ih =>
    by_cases hd : PrimeModularGates.decode address = 0
    · have hz := (zeroAddress_iff address).mpr hd
      simp only [selectBinaryRecord,hz,ite_true,hd,List.getElem?_cons_zero]
    · have hz : (zeroAddress address).value = false := by
        apply Bool.eq_false_iff.mpr
        intro h
        exact hd ((zeroAddress_iff address).mp h)
      have hdec := predAddress_decode address (Nat.pos_of_ne_zero hd)
      have hs : PrimeModularGates.decode address = (PrimeModularGates.decode address-1)+1 := by omega
      simp only [selectBinaryRecord,hz,Bool.false_eq_true,ite_false,ih,hdec]
      conv_rhs => rw [hs]
      rfl

theorem selectBinaryRecord_steps_le {α : Type} (xs : List α) (address : List Bool) :
    (selectBinaryRecord xs address).steps ≤ (5*address.length+3)*(xs.length+1) := by
  induction xs generalizing address with
  | nil => simp only [selectBinaryRecord,List.length_nil]; omega
  | cons x xs ih =>
    have hz := zeroAddress_steps address
    have hp := predAddress_steps_le address
    have ht := ih (predAddress address).value
    rw [predAddress_length] at ht
    simp only [selectBinaryRecord,List.length_cons]
    split <;> dsimp only <;> nlinarith

def countedPlantedScalar {α : Type} (add : α → α → Counted (Option α)) (zero : α)
    (table : List α) (address bits : List Bool) : Counted (Option α) :=
  let selected := selectBinaryRecord table address
  match selected.value with
  | none => ⟨some zero,selected.steps+1⟩
  | some base =>
    let scalar := countedBinaryScalar add zero base bits
    ⟨scalar.value,selected.steps+scalar.steps+1⟩

theorem countedPlantedScalar_spec {α G : Type} [AddMonoid G]
    (R : α → G → Prop) (add : α → α → Counted (Option α)) (zero : α)
    (D : ℕ) (hz : R zero 0)
    (ha : ∀ x y X Y, R x X → R y Y →
      ∃ z, (add x y).value = some z ∧ R z (X+Y) ∧ (add x y).steps ≤ D)
    {f : ℕ} (table : Fin f → α) (FB : Fin f → G) (address bits : List Bool)
    (ht : ∀ i, R (table i) (FB i)) :
    ∃ q, (countedPlantedScalar add zero (List.ofFn table) address bits).value = some q ∧
      R q (if h : PrimeModularGates.decode address < f then
        PrimeModularGates.decode bits • FB ⟨PrimeModularGates.decode address,h⟩ else 0) ∧
      (countedPlantedScalar add zero (List.ofFn table) address bits).steps ≤
        (5*address.length+3)*(f+1)+bits.length*(2*D+3)+2 := by
  have hlook := selectBinaryRecord_value (List.ofFn table) address
  have hcost := selectBinaryRecord_steps_le (List.ofFn table) address
  simp only [List.length_ofFn] at hcost
  by_cases hi : PrimeModularGates.decode address < f
  · have hlen : PrimeModularGates.decode address < (List.ofFn table).length := by simpa using hi
    rw [List.getElem?_eq_getElem hlen,List.getElem_ofFn] at hlook
    obtain ⟨q,hq,hRq,hT⟩ := countedBinaryScalar_spec R add zero
      (table ⟨PrimeModularGates.decode address,hi⟩) _ D hz (ht _) ha bits
    refine ⟨q,?_,?_,?_⟩
    · simp only [countedPlantedScalar,hlook,hq]
    · simpa only [dite_eq_left hi] using hRq
    · simp only [countedPlantedScalar,hlook]
      omega
  · have hlen : (List.ofFn table).length ≤ PrimeModularGates.decode address := by simpa using Nat.le_of_not_gt hi
    rw [List.getElem?_eq_none hlen] at hlook
    refine ⟨zero,?_,?_,?_⟩
    · simp only [countedPlantedScalar,hlook]
    · simpa only [dite_eq_right hi] using hz
    · simp only [countedPlantedScalar,hlook]
      omega

end TensorBoundaryBounds.BooleanNetlist
