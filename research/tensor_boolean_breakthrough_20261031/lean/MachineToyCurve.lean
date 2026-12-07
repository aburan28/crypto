import MachineCollectorBridge

/-!
Typed elliptic-curve operations for the finite coordinate-input control.
Every constructed affine point carries Mathlib's nonsingularity proof. The
exhaustive two-point oracle has a kernel-checked genericity/sum certificate.
This is deliberately the fixed public F17 control, not a general fast oracle.
-/
namespace TensorBoundaryBounds.ToyCurve

instance : Fact (Nat.Prime 17) := ⟨by decide⟩
def curve : WeierstrassCurve (ZMod 17) := ⟨0,0,0,2,2⟩
abbrev Point := curve.toAffine.Point

def ofCoords? (x y : Nat) : Option Point :=
  if x < 17 ∧ y < 17 then
    if h : (y : ZMod 17)^2 = (x : ZMod 17)^3+2*x+2 ∧
        ((0 : ZMod 17) ≠ 3*(x : ZMod 17)^2+2 ∨ (y : ZMod 17) ≠ -y) then
      some (.some (x : ZMod 17) (y : ZMod 17) (by
        rw [WeierstrassCurve.Affine.nonsingular_iff, WeierstrassCurve.Affine.equation_iff]
        simpa [curve] using h))
    else none
  else none

/-- Every typed affine point is accepted by the coordinate decoder. -/
theorem ofCoords_complete (x y : ZMod 17) (h : curve.toAffine.Nonsingular x y) :
    ofCoords? x.val y.val = some (.some x y h) := by
  have hh : y^2 = x^3+2*x+2 ∧ (0 ≠ 3*x^2+2 ∨ y ≠ -y) := by
    simpa [WeierstrassCurve.Affine.nonsingular_iff,
      WeierstrassCurve.Affine.equation_iff, curve] using h
  simp [ofCoords?, ZMod.val_lt, hh]

/-- Exhaustive coordinate control, reduced by the Lean kernel rather than
trusted native evaluation. Invalid coordinate pairs contribute zero. -/
theorem coordinate_torsion : ∀ x y : Fin 17,
    ((ofCoords? x.val y.val).map (fun p => (19 : Nat) • p)).getD 0 = 0 := by
  decide +kernel

/-- The ambient torsion hypothesis for the concrete certificate theorem. -/
theorem group_torsion (p : Point) : (19 : Nat) • p = 0 := by
  cases p with
  | zero => exact nsmul_zero (19 : Nat)
  | some x y h =>
    have checked := coordinate_torsion ⟨x.val, ZMod.val_lt x⟩ ⟨y.val, ZMod.val_lt y⟩
    simpa only [ofCoords_complete x y h, Option.map_some, Option.getD_some] using checked

def coordinates : Point → Option (Nat × Nat)
  | .zero => none
  | .some x y _ => some (x.val,y.val)

def generator : Point := (ofCoords? 5 1).getD 0
def auxiliary1 : Point := (ofCoords? 6 3).getD 0
def auxiliary2 : Point := (ofCoords? 10 6).getD 0

theorem constants_valid : coordinates generator = some (5,1) ∧
    coordinates auxiliary1 = some (6,3) ∧ coordinates auxiliary2 = some (10,6) := by decide

/-- Materialize the canonical x/sign labels; spare invalid labels map to zero. -/
def baseTable : List.Vector Point 10 := List.Vector.ofFn fun label : Fin 10 =>
  ((List.range 17).findSome? fun y =>
    if label.val % 2 == (if 8 < y then 1 else 0) then ofCoords? (label.val/2) y
    else none).getD 0

def basePoint (label : Fin 10) : Point := baseTable.get label

theorem base_coordinates : List.ofFn (fun label => coordinates (basePoint label)) =
    [some (0,6),some (0,11),none,none,none,none,some (3,1),some (3,16),none,none] := by decide

abbrev Pair := Fin 10 × Fin 10

def GenericSum (target : Point) (pair : Pair) : Prop :=
  target ≠ 0 ∧ basePoint pair.1 ≠ 0 ∧ basePoint pair.2 ≠ 0 ∧
    (coordinates (basePoint pair.1)).map Prod.fst ≠
      (coordinates (basePoint pair.2)).map Prod.fst ∧
    basePoint pair.1 + basePoint pair.2 = target

instance (target : Point) (pair : Pair) : Decidable (GenericSum target pair) := by
  unfold GenericSum
  infer_instance

def firstDecomposition (target : Point) : List Pair → Option Pair
  | [] => none
  | pair :: rest => if GenericSum target pair then some pair else firstDecomposition target rest

theorem firstDecomposition_sound (target : Point) (candidates : List Pair) (pair : Pair) :
    firstDecomposition target candidates = some pair → GenericSum target pair := by
  induction candidates with
  | nil => simp [firstDecomposition]
  | cons candidate rest ih =>
    intro h
    simp only [firstDecomposition] at h
    split at h
    · rename_i good
      cases Option.some.inj h
      exact good
    · exact ih h

def oracle (target : Point) : Option Pair := firstDecomposition target
  ((List.finRange 10).flatMap fun i => (List.finRange 10).map fun j => (i,j))

theorem oracle_sound (target : Point) (pair : Pair) (h : oracle target = some pair) :
    GenericSum target pair := firstDecomposition_sound target _ pair h

theorem firstDecomposition_none (target : Point) (candidates : List Pair) :
    firstDecomposition target candidates = none ↔
      ∀ pair ∈ candidates, ¬ GenericSum target pair := by
  induction candidates with
  | nil => simp [firstDecomposition]
  | cons candidate rest ih =>
    by_cases good : GenericSum target candidate
    · simp [firstDecomposition, good]
    · simp [firstDecomposition, good, ih]

theorem oracle_none (target : Point) (h : oracle target = none) (pair : Pair) :
    ¬ GenericSum target pair := by
  have member : pair ∈ ((List.finRange 10).flatMap fun i =>
      (List.finRange 10).map fun j => (i,j)) := by simp
  exact (firstDecomposition_none target _).mp h pair member

def evaluateTags (target : Point) (tags : Fin 4 → Nat) : Point :=
  tags 0 • auxiliary1 + tags 1 • auxiliary2 + tags 2 • generator + tags 3 • target

def presentedPoint (target : Point) (tags : Fin 4 → Nat) (nu accepted : Nat) : Point :=
  evaluateTags target tags + if h : accepted < 10 then nu • basePoint ⟨accepted,h⟩ else 0

/-- Explicit identity tag avoids confusing infinity with affine coordinates. -/
def fromWire? : List Nat → Option Point
  | [0,0,0] => some 0
  | [1,x,y] => ofCoords? x y
  | _ => none

end TensorBoundaryBounds.ToyCurve
