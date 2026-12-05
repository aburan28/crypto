import MachinePointRecordParser
import MachineCountedPointComposition

/-! Counted query components over materialized input words and bits.
Input acquisition, table construction, uniform program construction, physical allocation
and complete collector execution remain outside these contracts. -/

namespace TensorBoundaryBounds.BooleanNetlist

open WeierstrassCurve WeierstrassCurve.Affine
open scoped BigOperators

def PointRecordRep {width N : ℕ} [NeZero N] (W : WeierstrassCurve.Affine (ZMod N))
    (r : Bool × PrimeModularGates.Word width × PrimeModularGates.Word width) (P : W.Point) : Prop :=
  PrimeModularGates.wordNat r.2.1 < N ∧ PrimeModularGates.wordNat r.2.2 < N ∧
    if r.1 = true then ∃ h : W.Nonsingular (PrimeModularGates.wordValueMod N r.2.1)
      (PrimeModularGates.wordValueMod N r.2.2), Point.some _ _ h = P else P = 0

theorem PointRecordRep_point {width N : ℕ} [NeZero N] (W : WeierstrassCurve.Affine (ZMod N))
    (r : Bool × PrimeModularGates.Word width × PrimeModularGates.Word width) (P : W.Point)
    (hr : PointRecordRep W r P) :
    ∃ h : r.1 = true → W.Nonsingular (PrimeModularGates.wordValueMod N r.2.1)
      (PrimeModularGates.wordValueMod N r.2.2),
      (if hf : r.1 = true then Point.some _ _ (h hf) else 0) = P := by
  have hs := hr.2.2
  by_cases hf : r.1 = true
  · rw [ite_eq_left hf] at hs
    obtain ⟨h,e⟩ := hs
    exact ⟨fun _ => h, by simpa only [dite_eq_left hf] using e⟩
  · rw [ite_eq_right hf] at hs
    exact ⟨fun h => (hf h).elim, by simpa only [dite_eq_right hf] using hs.symm⟩

def addPointRecords (shape : List Unit) (N : ℕ)
    (a4 one modulus : PrimeModularGates.Word shape.length)
    (p q : Bool × PrimeModularGates.Word shape.length × PrimeModularGates.Word shape.length) :=
  runPointBinaryParsed shape N p.1 q.1 ![p.2.1,q.2.1,p.2.2,q.2.2,a4,one,modulus]

theorem addPointRecords_rep (shape : List Unit) {N : ℕ} [Fact N.Prime] [NeZero N]
    (W : WeierstrassCurve.Affine (ZMod N)) (hW : W.a₁ = 0 ∧ W.a₂ = 0 ∧ W.a₃ = 0)
    (a4 one modulus : PrimeModularGates.Word shape.length)
    (hone : one = PrimeModularGates.ofNatWord shape.length 1)
    (hmod : modulus = PrimeModularGates.ofNatWord shape.length N)
    (hc : 2*N ≤ 2^shape.length) (ha4 : PrimeModularGates.wordNat a4 < N)
    (hcoeff : PrimeModularGates.wordValueMod N a4 = W.a₄)
    (p q : Bool × PrimeModularGates.Word shape.length × PrimeModularGates.Word shape.length)
    (P Q : W.Point) (hp : PointRecordRep W p P) (hq : PointRecordRep W q Q) :
    ∃ r, (addPointRecords shape N a4 one modulus p q).value = some r ∧ PointRecordRep W r (P+Q) := by
  obtain ⟨hA,hP⟩ := PointRecordRep_point W p P hp
  obtain ⟨hB,hQ⟩ := PointRecordRep_point W q Q hq
  have hr : ∀ i : Fin 7, i.val < 5 →
      PrimeModularGates.wordNat (![p.2.1,q.2.1,p.2.2,q.2.2,a4,one,modulus] i) < N := by
    intro i hi
    fin_cases i
    all_goals dsimp only at hi
    all_goals first | exact hp.1 | exact hp.2.1 | exact hq.1 | exact hq.2.1 | exact ha4 | omega
  have h := runPointBinaryParsed_point_add shape W hW p.1 q.1
    ![p.2.1,q.2.1,p.2.2,q.2.2,a4,one,modulus] hone hmod hc hr hcoeff hA hB
  simp only [Matrix.cons_val_zero,Matrix.cons_val_one,Matrix.cons_val_two,Matrix.cons_val_three,Matrix.head_cons,Matrix.tail_cons] at h
  rw [hP,hQ] at h
  obtain ⟨finite,X,Y,hout,hx,hy,hs⟩ := h
  exact ⟨(finite,X,Y),hout,hx,hy,hs⟩

theorem addPointRecords_uniform_cost (shape : List Unit) (N : ℕ)
    (a4 one modulus : PrimeModularGates.Word shape.length) :
    ∃ D, ∀ p q, (addPointRecords shape N a4 one modulus p q).steps ≤ D := by
  let w := shape.length
  let g := 2*(58*w*w+3*w)*Nat.size (N-2)+203*w*w+360*w+23
  let k := Nat.size (7*w+4+g)
  let D := 7*(w+2)+7+(3+g*(4*k+10+2*(5*k+3)*(7*w+4+g+1))+
    (1+2*w)*(2*k+5+(5*k+3)*(7*w+4+g+1)))+4*w+6
  refine ⟨D,fun p q => ?_⟩
  have hs := runPointBinaryWords_steps_le N p.1 q.1 ![p.2.1,q.2.1,p.2.2,q.2.2,a4,one,modulus]
  have hp := runPointBinaryParsed_steps_le shape N p.1 q.1 ![p.2.1,q.2.1,p.2.2,q.2.2,a4,one,modulus]
  exact hp.trans (Nat.add_le_add_right (Nat.add_le_add_right hs (4*w)) 6)

theorem point_binary_scalar (shape : List Unit) {N : ℕ} [Fact N.Prime] [NeZero N]
    (W : WeierstrassCurve.Affine (ZMod N)) (hW : W.a₁ = 0 ∧ W.a₂ = 0 ∧ W.a₃ = 0)
    (a4 one modulus : PrimeModularGates.Word shape.length)
    (hone : one = PrimeModularGates.ofNatWord shape.length 1)
    (hmod : modulus = PrimeModularGates.ofNatWord shape.length N)
    (hc : 2*N ≤ 2^shape.length) (ha4 : PrimeModularGates.wordNat a4 < N)
    (hcoeff : PrimeModularGates.wordValueMod N a4 = W.a₄) :
    ∃ D, ∀ zero base P, PointRecordRep W zero 0 → PointRecordRep W base P →
      ∀ bits : List Bool, ∃ q,
        (countedBinaryScalar (addPointRecords shape N a4 one modulus) zero base bits).value = some q ∧
        PointRecordRep W q (PrimeModularGates.decode bits • P) ∧
        (countedBinaryScalar (addPointRecords shape N a4 one modulus) zero base bits).steps ≤
          bits.length*(2*D+3)+1 := by
  obtain ⟨D,hD⟩ := addPointRecords_uniform_cost shape N a4 one modulus
  refine ⟨D,fun zero base P hz hb bits => ?_⟩
  apply countedBinaryScalar_spec (PointRecordRep W) (addPointRecords shape N a4 one modulus)
    zero base P D hz hb _ bits
  intro p q P Q hp hq
  obtain ⟨r,hout,hr⟩ := addPointRecords_rep shape W hW a4 one modulus hone hmod hc ha4 hcoeff p q P Q hp hq
  exact ⟨r,hout,hr,hD p q⟩

theorem PointRecordRep_finite_iff {width N : ℕ} [NeZero N]
    (W : WeierstrassCurve.Affine (ZMod N))
    (r : Bool × PrimeModularGates.Word width × PrimeModularGates.Word width)
    (P : W.Point) (hr : PointRecordRep W r P) : r.1 = true ↔ P ≠ 0 := by
  constructor
  · intro hf
    have hs := hr.2.2
    rw [ite_eq_left hf] at hs
    obtain ⟨h,e⟩ := hs
    rw [← e]
    exact Point.some_ne_zero h
  · intro hn
    by_contra hf
    have hs := hr.2.2
    rw [ite_eq_right hf] at hs
    exact hn hs

end TensorBoundaryBounds.BooleanNetlist
