module
public import Mathlib.Algebra.BigOperators.Ring.Finset
public import Mathlib.Algebra.Module.BigOperators
public import Mathlib.Algebra.Ring.Int.Units
public import Mathlib.Algebra.Group.Equiv.Basic
public import Mathlib.Tactic.NormNum
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.Linarith
public section
namespace IntegralSignProjector
open Finset
variable {G : Type*} [Group G] [Fintype G]

theorem integer_sign_square (u : ℤˣ) : (u:ℤ)*(u:ℤ)=1 := by
  rcases Int.units_eq_one_or u with rfl | rfl <;> norm_num

noncomputable def correlation (χ ψ : G →* ℤˣ) : ℤ := ∑ g:G,(χ g:ℤ)*(ψ g:ℤ)

theorem correlation_self (χ : G →* ℤˣ) : correlation χ χ=(Fintype.card G:ℤ) := by
  simp [correlation,integer_sign_square]

theorem correlation_ne (χ ψ : G →* ℤˣ) (hne : χ≠ψ) : correlation χ ψ=0 := by
  classical
  have hex : ∃ h:G,χ h≠ψ h := by
    by_contra h
    push Not at h
    exact hne (MonoidHom.ext h)
  obtain ⟨h,hh⟩ := hex
  have hv : (χ h:ℤ)=-(ψ h:ℤ) := by
    exact congrArg (fun u:ℤˣ=>(u:ℤ)) (Int.units_ne_iff_eq_neg.mp hh)
  have hprod : (χ h:ℤ)*(ψ h:ℤ)=-1 := by
    rw [hv,neg_mul,integer_sign_square]
  have hmul : (∑ g:G,(χ (h*g):ℤ)*(ψ (h*g):ℤ))=
      ((χ h:ℤ)*(ψ h:ℤ))*correlation χ ψ := by
    simp only [map_mul,Units.val_mul,correlation]
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro g hg
    ring
  have he := Equiv.sum_comp (Equiv.mulLeft h) (fun g:G=>(χ g:ℤ)*(ψ g:ℤ))
  change (∑ g:G,(χ (h*g):ℤ)*(ψ (h*g):ℤ))=correlation χ ψ at he
  rw [hmul,hprod,neg_one_mul] at he
  linarith

variable {M : Type*} [AddCommGroup M]
noncomputable def projector (χ : G →* ℤˣ) (ρ : G → M →+ M) (x:M) : M :=
  ∑ g:G,(χ g:ℤ) • ρ g x

theorem projector_sum {I : Type*} [Fintype I] (χ : G →* ℤˣ)
    (ψ : I → G →* ℤˣ) (ρ : G → M →+ M) (P:I→M) (n:I→ℤ)
    (heigen : ∀ g i,ρ g (P i)=(ψ i g:ℤ) • P i) :
    projector χ ρ (∑ i:I,n i • P i)=
      ∑ i:I,correlation χ (ψ i) • (n i • P i) := by
  classical
  have hterm : ∀ g i,(χ g:ℤ) • ρ g (n i • P i)=
      ((χ g:ℤ)*(ψ i g:ℤ)) • (n i • P i) := by
    intro g i
    rw [map_zsmul,heigen]
    simp only [smul_smul]
    congr 1
    ring
  simp only [projector,map_sum,Finset.smul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i hi
  simp_rw [hterm]
  exact Finset.sum_smul.symm

theorem projected_relation {I : Type*} [Fintype I]
    (ψ : I → G →* ℤˣ) (ρ : G → M →+ M) (P:I→M) (n:I→ℤ)
    (heigen : ∀ g i,ρ g (P i)=(ψ i g:ℤ) • P i)
    (hrel : ∑ i:I,n i • P i=0) (j:I)
    (hsep : ∀ i,i≠j → ψ i≠ψ j) :
    (Fintype.card G:ℤ) • (n j • P j)=0 := by
  classical
  have hcoeff : ∀ i,correlation (ψ j) (ψ i)=if i=j then (Fintype.card G:ℤ) else 0 := by
    intro i
    split_ifs with hij
    · subst i
      exact correlation_self _
    · exact correlation_ne _ _ (Ne.symm (hsep i hij))
  have H : (∑ i:I,correlation (ψ j) (ψ i) • (n i • P i))=0 := by
    rw [←projector_sum (ψ j) ψ ρ P n heigen,hrel]
    simp [projector]
  simpa [hcoeff] using H

theorem relation_nonzero_annihilator {I : Type*} [Fintype I]
    (ψ : I → G →* ℤˣ) (ρ : G → M →+ M) (P:I→M) (n:I→ℤ)
    (heigen : ∀ g i,ρ g (P i)=(ψ i g:ℤ) • P i)
    (hrel : ∑ i:I,n i • P i=0) (j:I)
    (hsep : ∀ i,i≠j → ψ i≠ψ j) (hn : n j≠0) :
    ∃ k:ℤ,k≠0 ∧ k • P j=0 := by
  refine ⟨(Fintype.card G:ℤ)*n j,?_,?_⟩
  · apply mul_ne_zero _ hn
    exact_mod_cast (Fintype.card_ne_zero : Fintype.card G≠0)
  · rw [mul_smul]
    exact projected_relation ψ ρ P n heigen hrel j hsep
end IntegralSignProjector
#print axioms IntegralSignProjector.integer_sign_square
#print axioms IntegralSignProjector.correlation_self
#print axioms IntegralSignProjector.correlation_ne
#print axioms IntegralSignProjector.projector_sum
#print axioms IntegralSignProjector.projected_relation
#print axioms IntegralSignProjector.relation_nonzero_annihilator
