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

/-- Successful executable recovery from certified relation rows. No final point
check, known target scalar, full-rank hypothesis or successful-sampling bound is
assumed. The row semantics and ambient torsion are explicit preconditions. -/
theorem certifiedRecovery_sound {G : Type*} [AddCommGroup G]
    {N q M f rows : Nat} [NeZero N] [NeZero q] [Fact q.Prime]
    (H1 H2 P Q : G) (hN : ∀ g : G, N • g = 0) (hqM : q * M = N)
    (FB : Fin f → G)
    (T : Matrix (Fin f) (Fin f) Int) (R : Matrix (Fin rows) (Fin f) Int) (nu : Int)
    (a : (Fin f ⊕ Fin rows) → Fin 4 → ZMod N)
    (hrow : ∀ i, ∑ F, ECDLP.L114.relMat T R nu i F • FB F =
      ECDLP.L114.evG ![H1, H2, P, Q] hN (a i))
    (I : Matrix (Fin f) (Fin f) (ZMod q))
    (kernel : Matrix (Fin rows) (Fin f ⊕ Fin rows) (ZMod q))
    (hi : inverseCheck ((T - Matrix.scalar (Fin f) nu).map (Int.castRingHom (ZMod q))) I = true)
    (hk : kernelCheck (R.map (Int.castRingHom (ZMod q))) I kernel = true)
    (projected : Matrix (Fin rows) (Fin 4) (ZMod q))
    (hp : projected = fun j => ∑ i, kernel j i • ECDLP.L114.rho (Dvd.intro _ hqM) (a i))
    (z : Int) (hz : PrimeHowell.primeHowell projected = some z) :
    M • (z • P - Q) = 0 := by
  have hB := Matrix.isUnit_det_of_right_inverse (of_decide_eq_true hi)
  have heq := kernelCheck_eq_kerMat T R nu I kernel hi hk
  have hLam : ∀ j F, ∑ i, kernel j i *
      ((ECDLP.L114.relMat T R nu i F : Int) : ZMod q) = 0 := by
    rw [heq]
    exact ECDLP.L114.kerMat_mul T R nu hB
  have hmem := (PrimeHowell.primeHowell_spec projected).1 z hz
  rw [hp] at hmem
  exact ECDLP.L114.recover_from_span H1 H2 P Q hN hqM FB
    (ECDLP.L114.relMat T R nu) a hrow kernel hLam z hmem

/-- Prime-order endpoint matching the replay's identity `combHom` projection
and field-valued executable solver. The conclusion is the scalar point equation. -/
theorem certifiedPrimeRecovery_sound {G : Type*} [AddCommGroup G]
    {N f rows : Nat} [NeZero N] [Fact N.Prime]
    (H1 H2 P Q : G) (hN : ∀ g : G, N • g = 0)
    (FB : Fin f → G)
    (T : Matrix (Fin f) (Fin f) Int) (R : Matrix (Fin rows) (Fin f) Int) (nu : Int)
    (a : (Fin f ⊕ Fin rows) → Fin 4 → ZMod N)
    (hrow : ∀ i, ∑ F, ECDLP.L114.relMat T R nu i F • FB F =
      ECDLP.L114.evG ![H1, H2, P, Q] hN (a i))
    (I : Matrix (Fin f) (Fin f) (ZMod N))
    (kernel : Matrix (Fin rows) (Fin f ⊕ Fin rows) (ZMod N))
    (hi : inverseCheck ((T - Matrix.scalar (Fin f) nu).map (Int.castRingHom (ZMod N))) I = true)
    (hk : kernelCheck (R.map (Int.castRingHom (ZMod N))) I kernel = true)
    (projected : Matrix (Fin rows) (Fin 4) (ZMod N))
    (hp : projected = ECDLP.L114.combHom (AddMonoidHom.id _) kernel a)
    (z : ZMod N) (hz : PrimeHowell.fieldHowell projected = some z) :
    z.val • P = Q := by
  have hprojection : projected = fun j => ∑ i, kernel j i •
      ECDLP.L114.rho (Dvd.intro 1 (Nat.mul_one N)) (a i) := by
    simpa [ECDLP.L114.combHom, ECDLP.L114.rho, ZMod.castHom_self, AddMonoidHom.compLeft] using hp
  have hscalar : PrimeHowell.primeHowell projected = some (z.val : Int) := by
    simp [PrimeHowell.primeHowell, hz]
  have h := certifiedRecovery_sound H1 H2 P Q hN (Nat.mul_one N)
    FB T R nu a hrow I kernel hi hk projected hprojection (z.val : Int) hscalar
  simpa only [one_smul, natCast_zsmul, sub_eq_zero] using h

/-- Computable certificate acceptance. In particular this checks the *input*
relations, and does not include the desired output point equation as a check. -/
def recoveryCheck {G : Type*} [AddCommGroup G] [DecidableEq G]
    {N f rows : Nat} [NeZero N] [Fact N.Prime]
    (V : Fin 4 → G) (FB : Fin f → G)
    (T : Matrix (Fin f) (Fin f) Int) (R : Matrix (Fin rows) (Fin f) Int) (nu : Int)
    (a : (Fin f ⊕ Fin rows) → Fin 4 → ZMod N)
    (I : Matrix (Fin f) (Fin f) (ZMod N))
    (kernel : Matrix (Fin rows) (Fin f ⊕ Fin rows) (ZMod N))
    (projected : Matrix (Fin rows) (Fin 4) (ZMod N)) (z : ZMod N) : Bool :=
  let expected : Matrix (Fin rows) (Fin 4) (ZMod N) :=
    ECDLP.L114.combHom (AddMonoidHom.id _) kernel a
  decide (∀ i, ∑ F, ECDLP.L114.relMat T R nu i F • FB F =
      ∑ j, (a i j).val • V j) &&
  inverseCheck ((T - Matrix.scalar (Fin f) nu).map (Int.castRingHom (ZMod N))) I &&
  kernelCheck (R.map (Int.castRingHom (ZMod N))) I kernel &&
  decide (projected = expected) &&
  decide (PrimeHowell.fieldHowell projected = some z)

/-- Accepted certificates imply the scalar equation. Ambient torsion remains
explicit; successful decoding alone does not certify a curve's group order. -/
theorem recoveryCheck_sound {G : Type*} [AddCommGroup G] [DecidableEq G]
    {N f rows : Nat} [NeZero N] [Fact N.Prime]
    (H1 H2 P Q : G) (hN : ∀ g : G, N • g = 0) (FB : Fin f → G)
    (T : Matrix (Fin f) (Fin f) Int) (R : Matrix (Fin rows) (Fin f) Int) (nu : Int)
    (a : (Fin f ⊕ Fin rows) → Fin 4 → ZMod N)
    (I : Matrix (Fin f) (Fin f) (ZMod N))
    (kernel : Matrix (Fin rows) (Fin f ⊕ Fin rows) (ZMod N))
    (projected : Matrix (Fin rows) (Fin 4) (ZMod N)) (z : ZMod N)
    (h : recoveryCheck ![H1,H2,P,Q] FB T R nu a I kernel projected z = true) :
    z.val • P = Q := by
  simp only [recoveryCheck, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨hr, hi⟩, hk⟩, hp⟩, hz⟩ := h
  have hrow : ∀ i, ∑ F, ECDLP.L114.relMat T R nu i F • FB F =
      ECDLP.L114.evG ![H1,H2,P,Q] hN (a i) := by
    intro i
    have heval := ECDLP.L114.evHom_intCast N (![H1,H2,P,Q])
      (fun _ => hN _) (fun j => ((a i j).val : Int))
    simp only [Int.cast_natCast, ZMod.natCast_zmod_val, natCast_zsmul] at heval
    rw [ECDLP.L114.evG, heval]
    exact hr i
  exact certifiedPrimeRecovery_sound H1 H2 P Q hN FB T R nu a hrow
    I kernel hi hk projected hp z hz

end TensorBoundaryBounds.MatrixCertificate
