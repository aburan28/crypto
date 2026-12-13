import GraphKernel
import FractionFreeSchur

/-!
Matrix endpoints for Protocol 019. The reusable graph/kernel theorem is owned
by `GraphKernel`; this file only instantiates it through Mathlib's matrix/linear
map equivalence and reuses Protocol 018 for preconditioning and Schur rank.
It does not certify the empirical pencil, msolve, runtime or ECDLP complexity.
-/

namespace KernelIncidence

open Matrix Module

variable {K : Type*} [Field K]
variable {ι κ Ω : Type*} [Fintype ι] [Fintype κ] [Fintype Ω]
variable [DecidableEq ι] [DecidableEq κ] [DecidableEq Ω]

/-- The matrix `[Z; I]`, defined as the matrix of `x ↦ (Zx, x)`. -/
noncomputable def graphMatrix (Z : Matrix ι κ K) : Matrix (ι ⊕ κ) κ K :=
  LinearMap.toMatrix' (GraphKernel.graphMap (Matrix.toLin' Z))

omit [Fintype ι] [DecidableEq ι] in
@[simp]
theorem toLin'_graphMatrix (Z : Matrix ι κ K) :
    Matrix.toLin' (graphMatrix Z) = GraphKernel.graphMap (Matrix.toLin' Z) := by
  simp [graphMatrix]

omit [Fintype ι] [DecidableEq ι] in
@[simp]
theorem graphMatrix_apply_inl (Z : Matrix ι κ K) (i : ι) (j : κ) :
    graphMatrix Z (Sum.inl i) j = Z i j := by
  simp [graphMatrix]

omit [Fintype ι] [DecidableEq ι] in
@[simp]
theorem graphMatrix_apply_inr (Z : Matrix ι κ K) (i j : κ) :
    graphMatrix Z (Sum.inr i) j = if j = i then 1 else 0 := by
  simp [graphMatrix, Pi.single_apply, eq_comm]

omit [Fintype ι] [DecidableEq ι] in
/-- The graph matrix has full column rank. -/
theorem graphMatrix_rank (Z : Matrix ι κ K) :
    (graphMatrix Z).rank = Fintype.card κ := by
  rw [Matrix.rank, ← Matrix.toLin'_apply', toLin'_graphMatrix]
  rw [LinearMap.finrank_range_of_inj (GraphKernel.graphMap_injective _),
      Module.finrank_fintype_fun_eq_card]

omit [Fintype ι] [DecidableEq ι] in
/-- Obligation 1: the columns of `[Z;I]` are linearly independent. -/
theorem graphMatrix_columns_linearIndependent (Z : Matrix ι κ K) :
    LinearIndependent K (graphMatrix Z).col := by
  apply LinearIndependent.of_comp GraphKernel.lastProjection
  convert Pi.linearIndependent_single_one κ K using 1
  funext j i
  simp [GraphKernel.lastProjection, Pi.single_apply, eq_comm]

omit [DecidableEq ι] [DecidableEq Ω] in
/-- Obligation 2: if `N * [Z;I] = 0`, then `rank N` is at most the number of
first coordinates. -/
theorem rank_le_left_card_of_mul_graph_eq_zero
    (N : Matrix Ω (ι ⊕ κ) K) (Z : Matrix ι κ K)
    (h : N * graphMatrix Z = 0) : N.rank ≤ Fintype.card ι := by
  have hsum := Matrix.rank_add_rank_le_card_of_mul_eq_zero h
  rw [graphMatrix_rank, Fintype.card_sum] at hsum
  omega

omit [Fintype Ω] [DecidableEq Ω] in
/-- Exact rank gives the expected nullity. -/
theorem finrank_ker_eq_right_card_of_rank
    (N : Matrix Ω (ι ⊕ κ) K) (h : N.rank = Fintype.card ι) :
    finrank K (LinearMap.ker (Matrix.toLin' N)) = Fintype.card κ := by
  have hrankNullity := LinearMap.finrank_range_add_finrank_ker (Matrix.toLin' N)
  change N.rank + finrank K (LinearMap.ker (Matrix.toLin' N)) =
    finrank K ((ι ⊕ κ) → K) at hrankNullity
  rw [h, Module.finrank_fintype_fun_eq_card, Fintype.card_sum] at hrankNullity
  omega

/-- Matrix form of the graph-solution predicate. -/
def MatrixGraphSolution (N : Matrix Ω (ι ⊕ κ) K) (Z : Matrix ι κ K) : Prop :=
  N * graphMatrix Z = 0

omit [Fintype Ω] [DecidableEq Ω] in
theorem matrixGraphSolution_iff_linear
    (N : Matrix Ω (ι ⊕ κ) K) (Z : Matrix ι κ K) :
    MatrixGraphSolution N Z ↔
      GraphKernel.GraphSolution (Matrix.toLin' N) (Matrix.toLin' Z) := by
  constructor
  · intro h
    have hlin := congrArg Matrix.toLin' h
    simpa [MatrixGraphSolution, GraphKernel.GraphSolution] using hlin
  · intro h
    apply Matrix.toLin'.injective
    simpa [MatrixGraphSolution, GraphKernel.GraphSolution] using h

omit [Fintype Ω] [DecidableEq Ω] in
/-- Obligation 3: at exact rank, existence of a graph matrix is equivalent to
last-coordinate projection on the kernel being an isomorphism. -/
theorem matrixGraphSolution_iff_kernelLast_bijective
    (N : Matrix Ω (ι ⊕ κ) K) (hrank : N.rank = Fintype.card ι) :
    (∃ Z : Matrix ι κ K, MatrixGraphSolution N Z) ↔
      Function.Bijective (GraphKernel.kernelLast (Matrix.toLin' N)) := by
  have hker := finrank_ker_eq_right_card_of_rank N hrank
  rw [← GraphKernel.graphSolution_iff_kernelLast_bijective (Matrix.toLin' N) hker]
  constructor
  · rintro ⟨Z, hZ⟩
    exact ⟨Matrix.toLin' Z, (matrixGraphSolution_iff_linear N Z).mp hZ⟩
  · rintro ⟨T, hT⟩
    refine ⟨LinearMap.toMatrix' T, ?_⟩
    apply (matrixGraphSolution_iff_linear N (LinearMap.toMatrix' T)).mpr
    simpa using hT

omit [Fintype Ω] [DecidableEq Ω] in
/-- Obligation 3, uniqueness clause. -/
theorem matrixGraphSolution_unique
    (N : Matrix Ω (ι ⊕ κ) K) (hrank : N.rank = Fintype.card ι)
    {Z W : Matrix ι κ K}
    (hZ : MatrixGraphSolution N Z) (hW : MatrixGraphSolution N W) : Z = W := by
  apply Matrix.toLin'.injective
  apply GraphKernel.graphSolution_unique (Matrix.toLin' N)
    (finrank_ker_eq_right_card_of_rank N hrank)
  · exact (matrixGraphSolution_iff_linear N Z).mp hZ
  · exact (matrixGraphSolution_iff_linear N W).mp hW

section Preconditioning

variable {I : Type*} [Fintype I] [DecidableEq I]

/-- Obligation 4, pointwise form: invertible left/right preconditioning
transports the kernel by the right preconditioner. -/
theorem mem_ker_preconditioned_iff
    (P N Q : Matrix I I K) (hP : IsUnit P.det) (x : I → K) :
    x ∈ LinearMap.ker (Matrix.toLin' (P * N * Q)) ↔
      Matrix.toLin' Q x ∈ LinearMap.ker (Matrix.toLin' N) := by
  simp only [LinearMap.mem_ker, Matrix.toLin'_mul, LinearMap.comp_apply]
  constructor
  · intro h
    apply (Matrix.mulVec_injective_of_det_ne_zero hP.ne_zero)
    simpa using h
  · intro h
    change Matrix.toLin' P (Matrix.toLin' N (Matrix.toLin' Q x)) = 0
    rw [h, map_zero]

/-- The linear kernel map induced by the right preconditioner. -/
noncomputable def preconditionedKernelMap
    (P N Q : Matrix I I K) (hP : IsUnit P.det) :
    LinearMap.ker (Matrix.toLin' (P * N * Q)) →ₗ[K]
      LinearMap.ker (Matrix.toLin' N) :=
  LinearMap.codRestrict (LinearMap.ker (Matrix.toLin' N))
    ((Matrix.toLin' Q).comp
      (LinearMap.ker (Matrix.toLin' (P * N * Q))).subtype)
    (fun x ↦ (mem_ker_preconditioned_iff P N Q hP x).mp x.property)

@[simp]
theorem preconditionedKernelMap_apply
    (P N Q : Matrix I I K) (hP : IsUnit P.det)
    (x : LinearMap.ker (Matrix.toLin' (P * N * Q))) :
    (preconditionedKernelMap P N Q hP x : I → K) = Matrix.toLin' Q x := rfl

/-- Obligation 4, structural form: invertible preconditioning gives an
explicit linear equivalence of kernels. -/
noncomputable def preconditionedKernelEquiv
    (P N Q : Matrix I I K) (hP : IsUnit P.det) (hQ : IsUnit Q.det) :
    LinearMap.ker (Matrix.toLin' (P * N * Q)) ≃ₗ[K]
      LinearMap.ker (Matrix.toLin' N) := by
  apply LinearEquiv.ofBijective (preconditionedKernelMap P N Q hP)
  constructor
  · intro x y hxy
    apply Subtype.ext
    apply (Matrix.mulVec_injective_of_det_ne_zero hQ.ne_zero)
    exact congrArg Subtype.val hxy
  · intro y
    let x : I → K := Matrix.toLin' Q⁻¹ y
    have hQx : Matrix.toLin' Q x = y := by
      simp only [x, ← LinearMap.comp_apply, ← Matrix.toLin'_mul,
        Matrix.mul_nonsing_inv Q hQ, Matrix.toLin'_one, LinearMap.id_apply]
    have hx : x ∈ LinearMap.ker (Matrix.toLin' (P * N * Q)) :=
      (mem_ker_preconditioned_iff P N Q hP x).mpr (by
        rw [hQx]
        exact y.property)
    refine ⟨⟨x, hx⟩, ?_⟩
    apply Subtype.ext
    exact hQx

/-- The rank half of Obligation 4 is inherited from Protocol 018. -/
theorem rank_preconditioned
    (P N Q : Matrix I I K) (hP : IsUnit P.det) (hQ : IsUnit Q.det) :
    (P * N * Q).rank = N.rank :=
  FractionFreeSchur.rank_preconditioned P N Q hP hQ

end Preconditioning

section SchurGraph

variable {m n : Type*} [Fintype m] [Fintype n]
variable [DecidableEq m] [DecidableEq n]

omit [DecidableEq m] in
/-- Multiplication by a graph matrix is exactly the pair of block equations. -/
theorem fromBlocks_matrixGraphSolution_iff
    (A : Matrix m m K) (B : Matrix m n K)
    (C : Matrix n m K) (D : Matrix n n K) (Z : Matrix m n K) :
    MatrixGraphSolution (fromBlocks A B C D) Z ↔
      A * Z + B = 0 ∧ C * Z + D = 0 := by
  constructor
  · intro h
    constructor
    · ext i j
      have hij := congrFun (congrFun h (Sum.inl i)) j
      simpa [MatrixGraphSolution, Matrix.mul_apply, Fintype.sum_sum_type] using hij
    · ext i j
      have hij := congrFun (congrFun h (Sum.inr i)) j
      simpa [MatrixGraphSolution, Matrix.mul_apply, Fintype.sum_sum_type] using hij
  · rintro ⟨htop, hbot⟩
    ext (i | i) j
    · have hij := congrFun (congrFun htop i) j
      simpa [MatrixGraphSolution, Matrix.mul_apply, Fintype.sum_sum_type] using hij
    · have hij := congrFun (congrFun hbot i) j
      simpa [MatrixGraphSolution, Matrix.mul_apply, Fintype.sum_sum_type] using hij

/-- The graph candidate selected by an invertible upper-left block satisfies
the block system exactly when the Schur complement vanishes. -/
theorem schurCandidate_matrixGraphSolution_iff
    (A : Matrix m m K) (B : Matrix m n K)
    (C : Matrix n m K) (D : Matrix n n K) (hA : IsUnit A.det) :
    MatrixGraphSolution (fromBlocks A B C D) (-(A⁻¹ * B)) ↔
      D - C * A⁻¹ * B = 0 := by
  rw [fromBlocks_matrixGraphSolution_iff]
  constructor
  · exact fun h ↦ by
      simpa [Matrix.mul_neg, Matrix.mul_assoc, sub_eq_add_neg, add_comm] using h.2
  · intro hS
    constructor
    · rw [Matrix.mul_neg, ← Matrix.mul_assoc, Matrix.mul_nonsing_inv A hA]
      simp
    · simpa [Matrix.mul_neg, Matrix.mul_assoc, sub_eq_add_neg, add_comm] using hS

/-- Any graph solution on the open Schur chart is the explicit candidate. -/
theorem matrixGraphSolution_eq_schurCandidate
    (A : Matrix m m K) (B : Matrix m n K)
    (C : Matrix n m K) (D : Matrix n n K) (hA : IsUnit A.det)
    {Z : Matrix m n K}
    (hZ : MatrixGraphSolution (fromBlocks A B C D) Z) :
    Z = -(A⁻¹ * B) := by
  have htop := (fromBlocks_matrixGraphSolution_iff A B C D Z).mp hZ |>.1
  rw [eq_neg_iff_add_eq_zero]
  calc
    Z + A⁻¹ * B = A⁻¹ * (A * Z + B) := by
      rw [Matrix.mul_add, ← Matrix.mul_assoc, Matrix.nonsing_inv_mul A hA, Matrix.one_mul]
    _ = 0 := by rw [htop, Matrix.mul_zero]

/-- Obligation 5: on the open pivot chart, a graph matrix exists exactly
when the Schur complement vanishes. -/
theorem exists_matrixGraphSolution_iff_schur_zero
    (A : Matrix m m K) (B : Matrix m n K)
    (C : Matrix n m K) (D : Matrix n n K) (hA : IsUnit A.det) :
    (∃ Z : Matrix m n K, MatrixGraphSolution (fromBlocks A B C D) Z) ↔
      D - C * A⁻¹ * B = 0 := by
  constructor
  · rintro ⟨Z, hZ⟩
    have hz := matrixGraphSolution_eq_schurCandidate A B C D hA hZ
    rw [hz] at hZ
    exact (schurCandidate_matrixGraphSolution_iff A B C D hA).mp hZ
  · intro hS
    exact ⟨-(A⁻¹ * B),
      (schurCandidate_matrixGraphSolution_iff A B C D hA).mpr hS⟩

/-- Obligation 5 with the uniqueness quantifier exposed. -/
theorem existsUnique_matrixGraphSolution_iff_schur_zero
    (A : Matrix m m K) (B : Matrix m n K)
    (C : Matrix n m K) (D : Matrix n n K) (hA : IsUnit A.det) :
    (∃! Z : Matrix m n K, MatrixGraphSolution (fromBlocks A B C D) Z) ↔
      D - C * A⁻¹ * B = 0 := by
  constructor
  · rintro ⟨Z, hZ, -⟩
    exact (exists_matrixGraphSolution_iff_schur_zero A B C D hA).mp ⟨Z, hZ⟩
  · intro hS
    refine ⟨-(A⁻¹ * B),
      (schurCandidate_matrixGraphSolution_iff A B C D hA).mpr hS, ?_⟩
    intro Z hZ
    exact matrixGraphSolution_eq_schurCandidate A B C D hA hZ

end SchurGraph

section FiniteParameters

/-- The three field equations used by Protocol 019, with the exponent exposed
so this algebraic endpoint is independent of the frozen empirical prime. -/
def ThreeFieldEquations (q : ℕ) (t : K × K × K) : Prop :=
  t.1 ^ q - t.1 = 0 ∧
    t.2.1 ^ q - t.2.1 = 0 ∧
      t.2.2 ^ q - t.2.2 = 0

/-- Parameter/graph pairs satisfying the three field equations and the graph
incidence equations. Exact rank is intentionally supplied as a premise to the
finiteness endpoint, rather than hidden inside this definition. -/
def graphParameterSolutionSet
    (q : ℕ) (N : K × K × K → Matrix Ω (ι ⊕ κ) K) :
    Set ((K × K × K) × Matrix ι κ K) :=
  {s | ThreeFieldEquations q s.1 ∧ MatrixGraphSolution (N s.1) s.2}

omit [Fintype Ω] [DecidableEq ι] [DecidableEq Ω] in
/-- Obligation 6: over a finite base field, the three-equation parameter
locus together with exact rank and graph incidence is finite. The intermediate
`exactSet` exposes the rank predicate instead of using finiteness as a black
box that discards the protocol hypothesis. -/
theorem graphParameterSolutionSet_finite [Finite K]
    (q : ℕ) (N : K × K × K → Matrix Ω (ι ⊕ κ) K)
    (hExact : ∀ t, ThreeFieldEquations q t → (N t).rank = Fintype.card ι) :
    Set.Finite (graphParameterSolutionSet q N) := by
  let exactSet : Set ((K × K × K) × Matrix ι κ K) :=
    {s | ThreeFieldEquations q s.1 ∧
      (N s.1).rank = Fintype.card ι ∧ MatrixGraphSolution (N s.1) s.2}
  have hsubset : graphParameterSolutionSet q N ⊆ exactSet := by
    rintro ⟨t, Z⟩ h
    exact ⟨h.1, hExact t h.1, h.2⟩
  exact (Set.toFinite exactSet).subset hsubset

omit [Fintype Ω] [DecidableEq Ω] in
/-- Exact rank makes projection from parameter/graph solutions to parameters
injective: an admitted parameter has at most one graph witness. This is the
formal bridge used when comparing a solver's projected parameter set with the
independent exhaustive census. -/
theorem graphParameterSolutionSet_fst_injOn
    (q : ℕ) (N : K × K × K → Matrix Ω (ι ⊕ κ) K)
    (hExact : ∀ t, ThreeFieldEquations q t → (N t).rank = Fintype.card ι) :
    Set.InjOn Prod.fst (graphParameterSolutionSet q N) := by
  rintro ⟨t, Z⟩ hZ ⟨u, W⟩ hW htu
  dsimp only at htu
  subst u
  have hGraph : Z = W := matrixGraphSolution_unique (N t)
    (hExact t hZ.1) hZ.2 hW.2
  simp [hGraph]

omit [Fintype Ω] [DecidableEq Ω] in
/-- Consequently, counting full parameter/graph solutions is exactly the same
as counting their projected admitted parameters: graph coordinates introduce
no multiplicity under the exact-rank hypothesis. -/
theorem graphParameterSolutionSet_ncard_image_fst
    (q : ℕ) (N : K × K × K → Matrix Ω (ι ⊕ κ) K)
    (hExact : ∀ t, ThreeFieldEquations q t → (N t).rank = Fintype.card ι) :
    (Prod.fst '' graphParameterSolutionSet q N).ncard =
      (graphParameterSolutionSet q N).ncard :=
  (graphParameterSolutionSet_fst_injOn q N hExact).ncard_image

omit [Fintype Ω] [DecidableEq Ω] in
/-- Under exact rank, the projected incidence solution set is exactly the
field-equation parameter locus whose kernel lies in the frozen graph chart,
expressed intrinsically by bijectivity of the last-coordinate projection. -/
theorem graphParameterSolutionSet_image_fst_eq_kernelLast
    (q : ℕ) (N : K × K × K → Matrix Ω (ι ⊕ κ) K)
    (hExact : ∀ t, ThreeFieldEquations q t → (N t).rank = Fintype.card ι) :
    Prod.fst '' graphParameterSolutionSet q N =
      {t | ThreeFieldEquations q t ∧
        Function.Bijective (GraphKernel.kernelLast (Matrix.toLin' (N t)))} := by
  ext t
  constructor
  · rintro ⟨⟨u, Z⟩, hSolution, hProjection⟩
    dsimp only at hProjection
    subst u
    refine ⟨hSolution.1, ?_⟩
    exact (matrixGraphSolution_iff_kernelLast_bijective (N t)
      (hExact t hSolution.1)).mp ⟨Z, hSolution.2⟩
  · rintro ⟨hField, hChart⟩
    obtain ⟨Z, hZ⟩ := (matrixGraphSolution_iff_kernelLast_bijective (N t)
      (hExact t hField)).mpr hChart
    exact ⟨(t, Z), ⟨hField, hZ⟩, rfl⟩

end FiniteParameters

end KernelIncidence
