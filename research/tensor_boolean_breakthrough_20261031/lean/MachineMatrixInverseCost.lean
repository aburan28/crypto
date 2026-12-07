import Mathlib.LinearAlgebra.Matrix.Determinant.Bird.Correctness
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import MachineMatrixCertificate

/-!
Materialized Bird determinant and adjugate inverse, with explicit counters.
The unit-work ledger charges field operations, matrix reads and specified
materialization work. It excludes index/control arithmetic, allocation costs
and scalar bit pricing. A returned inverse is connected to inverseCheck.
Generic BirdDet laws are upstream candidates; no new determinant mathematics.
-/


namespace BirdDet
variable {R : Type*} [CommRing R] {n : Nat}

theorem sumFrom_congr_below (f g : Nat → R) (h : ∀ k < n, f k = g k) (lo : Nat) :
    BirdDet.sumFrom n lo f = BirdDet.sumFrom n lo g := by
  induction lo using BirdDet.sumFrom_induct n with
  | step lo hlo ih => rw [sumFrom_step n lo f hlo, sumFrom_step n lo g hlo, h lo hlo, ih]
  | stop lo hlo => rw [sumFrom_stop n lo f hlo, sumFrom_stop n lo g hlo]

theorem stepEntry_congr_below (A : Array R) (F G : Nat → Nat → R)
    (h : ∀ i < n, ∀ j < n, F i j = G i j) (i j : Fin n) :
    stepEntry n A F i.val j.val = stepEntry n A G i.val j.val := by
  have hd := sumFrom_congr_below (n := n) (fun k => F k k) (fun k => G k k)
    (fun k hk => h k hk k hk) (i.val+1)
  have hr := sumFrom_congr_below (n := n)
    (fun k => F i.val k * BirdDet.get n A k j.val)
    (fun k => G i.val k * BirdDet.get n A k j.val)
    (fun k hk => by rw [h i i.isLt k hk]) (i.val+1)
  rw [stepEntry_eq, stepEntry_eq, hd, hr]

/-- Store the complete next Bird matrix before the next iteration. -/
def materializedStep (A F : Vector R (n*n)) : Vector R (n*n) :=
  Vector.ofFn fun k => stepEntry n A.toArray (BirdDet.get n F.toArray)
    k.divNat.val k.modNat.val

theorem materializedStep_get (A F : Vector R (n*n)) (i j : Fin n) :
    BirdDet.get n (materializedStep A F).toArray i.val j.val =
      stepEntry n A.toArray (BirdDet.get n F.toArray) i.val j.val := by
  have h := congrFun (congrFun (Matrix.ofArray_ofFn
    (Matrix.of fun i j : Fin n => stepEntry n A.toArray
      (BirdDet.get n F.toArray) i.val j.val)) i) j
  simpa only [materializedStep, Vector.toArray_ofFn, Matrix.ofArray_eq_of_getD,
    Matrix.of_apply, BirdDet.get_eq] using h

theorem materialized_iter_get (A : Vector R (n*n)) (t : Nat) (i j : Fin n) :
    BirdDet.get n (((materializedStep A)^[t]) A).toArray i.val j.val =
      ((stepEntry n A.toArray)^[t] (BirdDet.get n A.toArray)) i.val j.val := by
  induction t generalizing i j with
  | zero => rfl
  | succ t ih =>
      rw [Function.iterate_succ_apply', materializedStep_get,
        Function.iterate_succ_apply']
      exact stepEntry_congr_below _ _ _ (fun a ha b hb => ih ⟨a,ha⟩ ⟨b,hb⟩) i j

def materializedDet : {n : Nat} → Vector R (n*n) → R
  | 0, _ => 1
  | k+1, A => (-1:R)^k * BirdDet.get (k+1)
      (((materializedStep A)^[k]) A).toArray 0 0

theorem materializedDet_eq_det (A : Vector R (n*n)) :
    materializedDet A = Matrix.det (Matrix.ofArray A.toArray A.size_toArray) := by
  rw [det_eq_birdDet A.toArray A.size_toArray]
  cases n with
  | zero => rfl
  | succ k =>
      change (-1:R)^k * BirdDet.get (k+1) _ 0 0 = _
      rw [birdDet_succ]
      exact congrArg (fun z : R => (-1:R)^k*z) (by
        simpa using materialized_iter_get A k (0 : Fin (k+1)) (0 : Fin (k+1)))

def materializedAdjugate (A : Vector R (n*n)) : Vector R (n*n) :=
  let M := Matrix.ofArray A.toArray A.size_toArray
  Vector.ofFn fun k => materializedDet (Vector.ofFn fun l =>
    (M.updateRow k.modNat (Pi.single k.divNat 1)) l.divNat l.modNat)

theorem materializedAdjugate_spec (A : Vector R (n*n)) :
    Matrix.ofArray (materializedAdjugate A).toArray (materializedAdjugate A).size_toArray =
      (Matrix.ofArray A.toArray A.size_toArray).adjugate := by
  let M := Matrix.ofArray A.toArray A.size_toArray
  let C : Matrix (Fin n) (Fin n) R := fun i j =>
    materializedDet (Vector.ofFn fun l : Fin (n*n) =>
      (M.updateRow j (Pi.single i 1)) l.divNat l.modNat)
  have hc : C = M.adjugate := by
    ext i j
    change materializedDet _ = M.adjugate i j
    rw [materializedDet_eq_det, Matrix.adjugate_apply]
    exact congrArg Matrix.det (Matrix.ofArray_ofFn _)
  exact (Matrix.ofArray_ofFn C).trans hc

section Field
variable {K : Type*} [Field K] [DecidableEq K]

def materializedInverse (A : Vector K (n*n)) : Option (Vector K (n*n)) :=
  let d := materializedDet A
  if d = 0 then none else
    let di := d⁻¹
    let adj := materializedAdjugate A
    some (Vector.ofFn fun k =>
      (di • Matrix.ofArray adj.toArray adj.size_toArray) k.divNat k.modNat)

theorem materializedInverse_value (A : Vector K (n*n)) :
    (materializedInverse A).map (fun I => Matrix.ofArray I.toArray I.size_toArray) =
      if (Matrix.ofArray A.toArray A.size_toArray).det = 0 then none
      else some (Matrix.ofArray A.toArray A.size_toArray)⁻¹ := by
  simp only [materializedInverse, materializedDet_eq_det]
  split_ifs with hd
  · rfl
  · simp only [Option.map_some]
    congr 1
    change Matrix.ofArray (Array.ofFn _) _ = _
    rw [Matrix.ofArray_ofFn, materializedAdjugate_spec, Matrix.inv_def, Ring.inverse_eq_inv]

theorem materializedInverse_sound (A I : Vector K (n*n))
    (h : materializedInverse A = some I) :
    Matrix.ofArray A.toArray A.size_toArray * Matrix.ofArray I.toArray I.size_toArray = 1 := by
  have hv := materializedInverse_value A
  rw [h] at hv
  by_cases hd : (Matrix.ofArray A.toArray A.size_toArray).det = 0
  · simp [hd] at hv
  · have hi : Matrix.ofArray I.toArray I.size_toArray =
        (Matrix.ofArray A.toArray A.size_toArray)⁻¹ := by simpa [hd] using hv
    rw [hi]
    exact Matrix.mul_nonsing_inv _ (isUnit_iff_ne_zero.mpr hd)
end Field

/-- Count callback work and one field addition per summand. -/
def countedSumFrom (n lo : Nat) (f : Nat → R × Nat) : R × Nat :=
  if h : lo < n then
    let x := f lo
    let tail := countedSumFrom n (lo+1) f
    (x.1+tail.1, x.2+tail.2+1)
  else (0,0)
termination_by n-lo

theorem countedSumFrom_value (f : Nat → R × Nat) (lo : Nat) :
    (countedSumFrom n lo f).1 = BirdDet.sumFrom n lo (fun k => (f k).1) := by
  induction lo using BirdDet.sumFrom_induct n with
  | step lo hlo ih =>
      rw [countedSumFrom, sumFrom_step n lo _ hlo]
      simp only [hlo, ↓reduceDIte, ih]
  | stop lo hlo =>
      rw [countedSumFrom, sumFrom_stop n lo _ hlo]
      simp only [hlo, ↓reduceDIte]

theorem countedSumFrom_cost (f : Nat → R × Nat) (c : Nat)
    (h : ∀ k < n, (f k).2 ≤ c) (lo : Nat) :
    (countedSumFrom n lo f).2 ≤ (n-lo)*(c+1) := by
  induction lo using BirdDet.sumFrom_induct n with
  | step lo hlo ih =>
      rw [countedSumFrom]
      simp only [hlo, ↓reduceDIte]
      have hc := h lo hlo
      have hs : n-lo = n-(lo+1)+1 := by omega
      nlinarith
  | stop lo hlo =>
      rw [countedSumFrom]
      simp only [hlo, ↓reduceDIte]
      exact Nat.zero_le _

/-- Unit field operations and matrix reads; control/index arithmetic excluded. -/
def countedStepEntry (A F : Vector R (n*n)) (i j : Fin n) : R × Nat :=
  let diagonal := countedSumFrom n (i.val+1) (fun k =>
    (BirdDet.get n F.toArray k k,1))
  let row := countedSumFrom n (i.val+1) (fun k =>
    (BirdDet.get n F.toArray i.val k * BirdDet.get n A.toArray k j.val,3))
  (-diagonal.1 * BirdDet.get n A.toArray i.val j.val + row.1,
    diagonal.2+row.2+4)

theorem countedStepEntry_value (A F : Vector R (n*n)) (i j : Fin n) :
    (countedStepEntry A F i j).1 =
      stepEntry n A.toArray (BirdDet.get n F.toArray) i.val j.val := by
  simp only [countedStepEntry, countedSumFrom_value, stepEntry_eq]

theorem countedStepEntry_cost (A F : Vector R (n*n)) (i j : Fin n) :
    (countedStepEntry A F i j).2 ≤ 6*n+4 := by
  have hd := countedSumFrom_cost (n := n)
    (fun k => (BirdDet.get n F.toArray k k,1)) 1 (by intros; rfl) (i.val+1)
  have hr := countedSumFrom_cost (n := n)
    (fun k => (BirdDet.get n F.toArray i.val k * BirdDet.get n A.toArray k j.val,3))
    3 (by intros; rfl) (i.val+1)
  simp only [countedStepEntry]
  have hs := Nat.sub_le n (i.val+1)
  nlinarith

def countedMaterializedStep (A F : Vector R (n*n)) : Vector R (n*n) × Nat :=
  let entries := Vector.ofFn fun k : Fin (n*n) => countedStepEntry A F k.divNat k.modNat
  (entries.map Prod.fst, (∑ k : Fin (n*n), (entries.get k).2) + 4*(n*n))

theorem countedMaterializedStep_value (A F : Vector R (n*n)) :
    (countedMaterializedStep A F).1 = materializedStep A F := by
  simp only [countedMaterializedStep, Vector.map_ofFn, materializedStep]
  congr 1
  funext k
  exact countedStepEntry_value A F k.divNat k.modNat

theorem countedMaterializedStep_cost (A F : Vector R (n*n)) :
    (countedMaterializedStep A F).2 ≤ n*n*(6*n+8) := by
  have hs : (∑ k : Fin (n*n), (countedStepEntry A F k.divNat k.modNat).2) ≤
      n*n*(6*n+4) := calc
    _ ≤ ∑ _k : Fin (n*n), (6*n+4) :=
      Finset.sum_le_sum (fun k _ => countedStepEntry_cost A F k.divNat k.modNat)
    _ = _ := by simp
  simpa [countedMaterializedStep, Vector.get, Fin.cast] using
    (show (∑ k : Fin (n*n), (countedStepEntry A F k.divNat k.modNat).2)+4*(n*n)
      ≤ n*n*(6*n+8) by nlinarith)

def countedMaterializedIter (A : Vector R (n*n)) : Nat → Vector R (n*n) × Nat
  | 0 => (A,0)
  | t+1 =>
      let old := countedMaterializedIter A t
      let next := countedMaterializedStep A old.1
      (next.1, old.2+next.2)

theorem countedMaterializedIter_value (A : Vector R (n*n)) (t : Nat) :
    (countedMaterializedIter A t).1 = (materializedStep A)^[t] A := by
  induction t with
  | zero => rfl
  | succ t ih =>
      simp only [countedMaterializedIter, countedMaterializedStep_value, ih,
        Function.iterate_succ_apply']

theorem countedMaterializedIter_cost (A : Vector R (n*n)) (t : Nat) :
    (countedMaterializedIter A t).2 ≤ t*(n*n)*(6*n+8) := by
  induction t with
  | zero => simp [countedMaterializedIter]
  | succ t ih =>
      have hs := countedMaterializedStep_cost A (countedMaterializedIter A t).1
      simp only [countedMaterializedIter]
      nlinarith

def countedPow (a : R) : Nat → R × Nat
  | 0 => (1,0)
  | k+1 => let old := countedPow a k; (old.1*a,old.2+1)

theorem countedPow_value (a : R) (k : Nat) : (countedPow a k).1 = a^k := by
  induction k with
  | zero => simp [countedPow]
  | succ k ih => simp only [countedPow, ih, pow_succ]

theorem countedPow_cost (a : R) (k : Nat) : (countedPow a k).2 = k := by
  induction k with
  | zero => rfl
  | succ k ih => simp only [countedPow, ih]

def countedMaterializedDet : {n : Nat} → Vector R (n*n) → R × Nat
  | 0, _ => (1,1)
  | k+1, A =>
      let F := countedMaterializedIter A k
      let sign := countedPow (-1:R) k
      (sign.1 * BirdDet.get (k+1) F.1.toArray 0 0, F.2+sign.2+3)

theorem countedMaterializedDet_value (A : Vector R (n*n)) :
    (countedMaterializedDet A).1 = materializedDet A := by
  cases n with
  | zero => rfl
  | succ k => simp only [countedMaterializedDet, countedMaterializedIter_value,
      countedPow_value, materializedDet]

theorem countedMaterializedDet_cost (A : Vector R (n*n)) :
    (countedMaterializedDet A).2 ≤ n^3*(6*n+8)+n+3 := by
  cases n with
  | zero => simp [countedMaterializedDet]
  | succ k =>
      have hi := countedMaterializedIter_cost A k
      simp only [countedMaterializedDet, countedPow_cost]
      nlinarith [Nat.zero_le ((k+1)^2*(6*(k+1)+8))]

def countedMaterializedAdjugate (A : Vector R (n*n)) : Vector R (n*n) × Nat :=
  let M := Matrix.ofArray A.toArray A.size_toArray
  let entries := Vector.ofFn fun k : Fin (n*n) =>
    let minor := Vector.ofFn fun l : Fin (n*n) =>
      (M.updateRow k.modNat (Pi.single k.divNat 1)) l.divNat l.modNat
    let d := countedMaterializedDet minor
    (d.1,d.2+2*(n*n))
  (entries.map Prod.fst, (∑ k : Fin (n*n), (entries.get k).2)+4*(n*n))

theorem countedMaterializedAdjugate_value (A : Vector R (n*n)) :
    (countedMaterializedAdjugate A).1 = materializedAdjugate A := by
  simp only [countedMaterializedAdjugate, Vector.map_ofFn, materializedAdjugate]
  congr 1
  funext k
  exact countedMaterializedDet_value _

theorem countedMaterializedAdjugate_cost (A : Vector R (n*n)) :
    (countedMaterializedAdjugate A).2 ≤ n*n*(n^3*(6*n+8)+n+3+2*(n*n)+4) := by
  let M := Matrix.ofArray A.toArray A.size_toArray
  let minor := fun k : Fin (n*n) => Vector.ofFn fun l : Fin (n*n) =>
    (M.updateRow k.modNat (Pi.single k.divNat 1)) l.divNat l.modNat
  have hs : (∑ k : Fin (n*n), ((countedMaterializedDet (minor k)).2+2*(n*n))) ≤
      n*n*(n^3*(6*n+8)+n+3+2*(n*n)) := calc
    _ ≤ ∑ _k : Fin (n*n), (n^3*(6*n+8)+n+3+2*(n*n)) :=
      Finset.sum_le_sum (fun k _ => Nat.add_le_add_right (countedMaterializedDet_cost (minor k)) _)
    _ = _ := by simp
  simpa [countedMaterializedAdjugate, Vector.get, Fin.cast, minor, M] using
    (show (∑ k : Fin (n*n), ((countedMaterializedDet (minor k)).2+2*(n*n)))+4*(n*n)
      ≤ n*n*(n^3*(6*n+8)+n+3+2*(n*n)+4) by nlinarith)

section CountedField
variable {K : Type*} [Field K] [DecidableEq K]

def countedMaterializedInverse (A : Vector K (n*n)) : Option (Vector K (n*n)) × Nat :=
  let d := countedMaterializedDet A
  if d.1 = 0 then (none,d.2+1) else
    let di := d.1⁻¹
    let adj := countedMaterializedAdjugate A
    (some (Vector.ofFn fun k =>
      (di • Matrix.ofArray adj.1.toArray adj.1.size_toArray) k.divNat k.modNat),
      d.2+adj.2+3*(n*n)+2)

theorem countedMaterializedInverse_value (A : Vector K (n*n)) :
    (countedMaterializedInverse A).1 = materializedInverse A := by
  have hview := congrArg
    (fun v : Vector K (n*n) => Matrix.ofArray v.toArray v.size_toArray)
    (countedMaterializedAdjugate_value A)
  dsimp only [countedMaterializedInverse, materializedInverse]
  rw [countedMaterializedDet_value]
  split_ifs
  · rfl
  · dsimp only
    rw [hview]

theorem countedMaterializedInverse_cost (A : Vector K (n*n)) :
    (countedMaterializedInverse A).2 ≤
      (n^3*(6*n+8)+n+3)+n*n*(n^3*(6*n+8)+n+3+2*(n*n)+4)+3*(n*n)+2 := by
  have hd := countedMaterializedDet_cost A
  have ha := countedMaterializedAdjugate_cost A
  dsimp only [countedMaterializedInverse]
  split_ifs <;> dsimp only <;> omega
end CountedField
end BirdDet

namespace TensorBoundaryBounds.MatrixCertificate
variable {K : Type*} [Field K] [DecidableEq K] {n : Nat}

theorem countedMaterializedInverse_certificate (A I : Vector K (n*n))
    (h : (BirdDet.countedMaterializedInverse A).1 = some I) :
    inverseCheck (Matrix.ofArray A.toArray A.size_toArray)
      (Matrix.ofArray I.toArray I.size_toArray) = true ∧
    (BirdDet.countedMaterializedInverse A).2 ≤
      (n^3*(6*n+8)+n+3)+n*n*(n^3*(6*n+8)+n+3+2*(n*n)+4)+3*(n*n)+2 := by
  refine ⟨?_, BirdDet.countedMaterializedInverse_cost A⟩
  change decide (Matrix.ofArray A.toArray A.size_toArray *
    Matrix.ofArray I.toArray I.size_toArray = 1) = true
  exact decide_eq_true_eq.mpr (BirdDet.materializedInverse_sound A I
    ((BirdDet.countedMaterializedInverse_value A).symm.trans h))
end TensorBoundaryBounds.MatrixCertificate
