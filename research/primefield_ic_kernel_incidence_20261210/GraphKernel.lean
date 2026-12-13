import Mathlib

/-!
Generic graph-chart linear algebra used by Protocol 019. The graph of a
linear map has an identity last projection. At the expected nullity, lying in
the kernel is therefore equivalent to the last-coordinate projection on the
kernel being an isomorphism. This file is independent of the empirical pencil,
the solver and elliptic curves.
-/

namespace GraphKernel

open Module

variable {K : Type*} [Field K]
variable {ι κ Ω : Type*}

/-- Projection to the first coordinates of a sum-indexed coordinate module. -/
def firstProjection : ((ι ⊕ κ) → K) →ₗ[K] (ι → K) where
  toFun x i := x (Sum.inl i)
  map_add' _ _ := rfl
  map_smul' _ _ := rfl

/-- Projection to the last coordinates of a sum-indexed coordinate module. -/
def lastProjection : ((ι ⊕ κ) → K) →ₗ[K] (κ → K) where
  toFun x j := x (Sum.inr j)
  map_add' _ _ := rfl
  map_smul' _ _ := rfl

/-- The graph map `x ↦ (T x, x)`. -/
def graphMap (T : (κ → K) →ₗ[K] (ι → K)) :
    (κ → K) →ₗ[K] ((ι ⊕ κ) → K) where
  toFun x := Sum.elim (T x) x
  map_add' x y := by
    funext q
    cases q <;> simp
  map_smul' c x := by
    funext q
    cases q <;> simp

@[simp]
theorem graphMap_apply_inl (T : (κ → K) →ₗ[K] (ι → K)) (x : κ → K) (i : ι) :
    graphMap T x (Sum.inl i) = T x i := rfl

@[simp]
theorem graphMap_apply_inr (T : (κ → K) →ₗ[K] (ι → K)) (x : κ → K) (j : κ) :
    graphMap T x (Sum.inr j) = x j := rfl

/-- The identity last component makes every graph map injective. -/
theorem graphMap_injective (T : (κ → K) →ₗ[K] (ι → K)) :
    Function.Injective (graphMap T) := by
  intro x y hxy
  funext j
  simpa using congrFun hxy (Sum.inr j)

/-- A graph solution says that the graph lies in the kernel of `A`. -/
def GraphSolution (A : ((ι ⊕ κ) → K) →ₗ[K] (Ω → K))
    (T : (κ → K) →ₗ[K] (ι → K)) : Prop :=
  A.comp (graphMap T) = 0

/-- Last-coordinate projection restricted to the kernel. -/
def kernelLast (A : ((ι ⊕ κ) → K) →ₗ[K] (Ω → K)) :
    LinearMap.ker A →ₗ[K] (κ → K) :=
  lastProjection.comp (LinearMap.ker A).subtype

/-- A graph solution, regarded as a map into the kernel. -/
def graphToKernel (A : ((ι ⊕ κ) → K) →ₗ[K] (Ω → K))
    (T : (κ → K) →ₗ[K] (ι → K)) (h : GraphSolution A T) :
    (κ → K) →ₗ[K] LinearMap.ker A :=
  LinearMap.codRestrict (LinearMap.ker A) (graphMap T) fun x => by
    rw [LinearMap.mem_ker]
    have hx := LinearMap.congr_fun h x
    simpa [GraphSolution] using hx

@[simp]
theorem kernelLast_graphToKernel
    (A : ((ι ⊕ κ) → K) →ₗ[K] (Ω → K))
    (T : (κ → K) →ₗ[K] (ι → K)) (h : GraphSolution A T) (x : κ → K) :
    kernelLast A (graphToKernel A T h x) = x := by
  rfl

theorem graphToKernel_injective
    (A : ((ι ⊕ κ) → K) →ₗ[K] (Ω → K))
    (T : (κ → K) →ₗ[K] (ι → K)) (h : GraphSolution A T) :
    Function.Injective (graphToKernel A T h) := by
  have hleft : Function.LeftInverse (kernelLast A) (graphToKernel A T h) :=
    fun x => kernelLast_graphToKernel A T h x
  exact hleft.injective

variable [Fintype ι] [Fintype κ]

theorem graphToKernel_surjective_of_finrank
    (A : ((ι ⊕ κ) → K) →ₗ[K] (Ω → K))
    (T : (κ → K) →ₗ[K] (ι → K)) (h : GraphSolution A T)
    (hker : finrank K (LinearMap.ker A) = Fintype.card κ) :
    Function.Surjective (graphToKernel A T h) := by
  apply (LinearMap.injective_iff_surjective_of_finrank_eq_finrank
    (f := graphToKernel A T h) ?_).mp
  · exact graphToKernel_injective A T h
  · simpa [Module.finrank_fintype_fun_eq_card] using hker.symm

/-- At the expected nullity, a graph solution makes last projection on the
kernel an isomorphism. -/
theorem kernelLast_bijective_of_graphSolution
    (A : ((ι ⊕ κ) → K) →ₗ[K] (Ω → K))
    (T : (κ → K) →ₗ[K] (ι → K)) (h : GraphSolution A T)
    (hker : finrank K (LinearMap.ker A) = Fintype.card κ) :
    Function.Bijective (kernelLast A) := by
  have hleft : Function.LeftInverse (kernelLast A) (graphToKernel A T h) :=
    fun x => kernelLast_graphToKernel A T h x
  have hsurj := graphToKernel_surjective_of_finrank A T h hker
  have hright : Function.RightInverse (kernelLast A) (graphToKernel A T h) := fun x => by
    obtain ⟨y, rfl⟩ := hsurj x
    rw [hleft y]
  exact ⟨hright.injective, hleft.surjective⟩

omit [Fintype ι] [Fintype κ] in
/-- A bijective last projection constructs the unique graph whose image is the
kernel. -/
theorem exists_graphSolution_of_kernelLast_bijective
    (A : ((ι ⊕ κ) → K) →ₗ[K] (Ω → K))
    (h : Function.Bijective (kernelLast A)) :
    ∃ T : (κ → K) →ₗ[K] (ι → K), GraphSolution A T := by
  let e : LinearMap.ker A ≃ₗ[K] (κ → K) := LinearEquiv.ofBijective (kernelLast A) h
  let T : (κ → K) →ₗ[K] (ι → K) :=
    firstProjection.comp ((LinearMap.ker A).subtype.comp e.symm.toLinearMap)
  refine ⟨T, ?_⟩
  apply LinearMap.ext
  intro x
  have he : kernelLast A (e.symm x) = x := e.apply_symm_apply x
  have hgraph : graphMap T x = (e.symm x : (ι ⊕ κ) → K) := by
    funext q
    cases q with
    | inl i => rfl
    | inr j =>
        simpa [kernelLast, lastProjection] using (congrFun he j).symm
  change A (graphMap T x) = 0
  rw [hgraph]
  exact (e.symm x).property

/-- At the expected nullity, graph existence is equivalent to last projection
on the kernel being an isomorphism. -/
theorem graphSolution_iff_kernelLast_bijective
    (A : ((ι ⊕ κ) → K) →ₗ[K] (Ω → K))
    (hker : finrank K (LinearMap.ker A) = Fintype.card κ) :
    (∃ T : (κ → K) →ₗ[K] (ι → K), GraphSolution A T) ↔
      Function.Bijective (kernelLast A) := by
  constructor
  · rintro ⟨T, hT⟩
    exact kernelLast_bijective_of_graphSolution A T hT hker
  · exact exists_graphSolution_of_kernelLast_bijective A

/-- Exact nullity also makes the graph solution unique. -/
theorem graphSolution_unique
    (A : ((ι ⊕ κ) → K) →ₗ[K] (Ω → K))
    (hker : finrank K (LinearMap.ker A) = Fintype.card κ)
    {T U : (κ → K) →ₗ[K] (ι → K)}
    (hT : GraphSolution A T) (hU : GraphSolution A U) : T = U := by
  have hinj := (kernelLast_bijective_of_graphSolution A T hT hker).1
  apply LinearMap.ext
  intro x
  funext i
  have hgraphs : graphToKernel A T hT x = graphToKernel A U hU x :=
    hinj (by simp)
  simpa [graphToKernel] using congrArg
    (fun y : LinearMap.ker A => (y : (ι ⊕ κ) → K) (Sum.inl i)) hgraphs

end GraphKernel
