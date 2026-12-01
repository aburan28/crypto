import MachinePrimeHowell

/-!
Executable inverse and singularity certificates, with kernel-checked links to
Mathlib matrix inversion and the pinned ECDLP kernel construction. Checking a
supplied certificate does not establish a runtime bound for finding one.
-/
namespace TensorBoundaryBounds.MatrixCertificate

instance : Fact (Nat.Prime 19) := ⟨by decide⟩

variable {n : Type*} [Fintype n] [DecidableEq n]
variable {K : Type*} [Field K] [DecidableEq K]

def inverseCheck (B I : Matrix n n K) : Bool := decide (B * I = 1)

theorem inverseCheck_sound (B I : Matrix n n K) (h : inverseCheck B I = true) :
    B⁻¹ = I := Matrix.inv_eq_right_inv (of_decide_eq_true h)

def singularCheck (B : Matrix n n K) (v : n → K) : Bool :=
  decide (v ≠ 0 ∧ B.mulVec v = 0)

theorem singularCheck_sound (B : Matrix n n K) (v : n → K)
    (h : singularCheck B v = true) : ¬ IsUnit B.det := by
  obtain ⟨nonzero, zero⟩ := of_decide_eq_true h
  intro unit
  have equal := congrArg (fun w => B⁻¹.mulVec w) zero
  rw [Matrix.mulVec_mulVec, Matrix.nonsing_inv_mul B unit,
    Matrix.one_mulVec, Matrix.mulVec_zero] at equal
  exact nonzero equal

variable {s : Type*} [Fintype s] [DecidableEq s]

def kernelCheck (R : Matrix s n K) (I : Matrix n n K)
    (kernel : Matrix s (n ⊕ s) K) : Bool :=
  decide (kernel = Matrix.fromCols (-(R * I)) 1)

/-- A checked native inverse/kernel equals the pinned mathematical kernel. -/
theorem kernelCheck_eq_kerMat {f rows q : Nat} [NeZero q] [Fact q.Prime]
    (T : Matrix (Fin f) (Fin f) Int) (R : Matrix (Fin rows) (Fin f) Int) (nu : Int)
    (I : Matrix (Fin f) (Fin f) (ZMod q))
    (kernel : Matrix (Fin rows) (Fin f ⊕ Fin rows) (ZMod q))
    (hi : inverseCheck ((T - Matrix.scalar (Fin f) nu).map (Int.castRingHom (ZMod q))) I = true)
    (hk : kernelCheck (R.map (Int.castRingHom (ZMod q))) I kernel = true) :
    kernel = ECDLP.L114.kerMat q T R nu := by
  have inv := inverseCheck_sound _ I hi
  have eq := of_decide_eq_true hk
  simpa only [ECDLP.L114.kerMat, inv] using eq

end TensorBoundaryBounds.MatrixCertificate
