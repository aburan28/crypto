-- Only Lean core is used. Pairings below are written as exponents.
import Init
namespace SelfDual
set_option maxHeartbeats 1500000
set_option synthInstance.maxSize 1024
set_option maxRecDepth 5000

abbrev M := Fin 4 × Fin 4 × Fin 4 × Fin 2 × Fin 2
def F4 (x : M) : M :=
  let (a,b,c,d,e) := x
  (a,b,⟨(c.val + 2*a.val)%4,by omega⟩,d,e)

-- Hypotheses are isotropy on the subgroup and the scalar identity
-- B(x,F^4 x)=B(x,x)+2a, derived for the seven quartic representatives.
theorem shearCriterion (L : M → Prop) (B : M → M → Nat)
    (iso : ∀ x y, L x → L y → B x y = 0)
    (shear : ∀ x, B x (F4 x) = (B x x + 2*x.1.val)%4) :
    (∀ x, L x → L (F4 x)) ↔ (∀ x, L x → x.1.val%2 = 0) := by
  constructor
  · intro fixed x hx
    have h := shear x
    rw [iso x x hx hx, iso x (F4 x) hx (fixed x hx)] at h
    omega
  · intro parity x hx
    have h := parity x hx
    have step : F4 x = x := by
      rcases x with ⟨a,b,c,d,e⟩
      simp only [F4,Prod.mk.injEq,Fin.ext_iff,and_true,true_and] at *
      omega
    rwa [step]

def swap (x y : M) : Nat :=
  let (a,b,c,d,e) := x
  let (p,q,r,s,t) := y
  (a.val*r.val + b.val*q.val + c.val*p.val + 2*(d.val*s.val + e.val*t.val))%4

def exampleL (x : M) : Prop :=
  let (a,b,_,d,e) := x
  a.val=0 ∧ b.val%2=0 ∧ d=e

def Z : M := (0,0,1,0,0)
def Y2 : M := (0,2,0,0,0)
def RS : M := (0,0,0,1,1)

theorem swapGenerators (x : M) :
    (swap x Z = 0 ∧ swap x Y2 = 0 ∧ swap x RS = 0) ↔ exampleL x := by
  rcases x with ⟨a,b,c,d,e⟩
  simp [swap,Z,Y2,RS,exampleL]
  omega

private theorem orth : ∀ (b q : Fin 4) (d s : Fin 2),
    b.val%2=0 → q.val%2=0 →
    (b.val*q.val + 2*(d.val*s.val + d.val*s.val))%4=0 := by
  decide +kernel

theorem swapSelfDual (x : M) :
    (∀ y, exampleL y → swap x y = 0) ↔ exampleL x := by
  constructor
  · intro h
    exact (swapGenerators x).mp ⟨h Z ⟨rfl,rfl,rfl⟩,h Y2 ⟨rfl,rfl,rfl⟩,h RS ⟨rfl,rfl,rfl⟩⟩
  · rcases x with ⟨a,b,c,d,e⟩
    intro hx y hy
    rcases y with ⟨p,q,r,s,t⟩
    simp only [exampleL] at hx hy
    rcases hx with ⟨ha,hb,rfl⟩
    rcases hy with ⟨hp,hq,rfl⟩
    simpa [swap,ha,hp] using orth b q d s hb hq

theorem swapFixed (x : M) (h : exampleL x) : F4 x = x := by
  rcases x with ⟨a,b,c,d,e⟩
  simp only [exampleL] at h
  simp only [F4,Prod.mk.injEq,Fin.ext_iff,and_true,true_and]
  omega

-- In orthonormal binary coordinates two distinct nonzero vectors
-- cannot span a totally isotropic plane.
abbrev V := Fin 2 × Fin 2 × Fin 2
def dot (x y : V) := x.1*y.1+x.2.1*y.2.1+x.2.2*y.2.2

theorem binaryLine : ∀ a b c d e f : Fin 2,
    let x : V := (a,b,c)
    let y : V := (d,e,f)
    dot x x=0 → dot x y=0 → dot y y=0 →
    x=(0,0,0) ∨ y=(0,0,0) ∨ x=y := by
  decide +kernel

theorem elementaryLines : ∀ a b : Fin 2,
    (a*a+b*b=0 ↔ a=b) ∧ a*b+b*a=0 := by
  decide +kernel

theorem counts :
    1+2 + 6*3 + 2*12 = 45 ∧ 1+6 + 4*3 + 2*24 = 67 ∧
    7+3 = 10 ∧ 5+3 = 8 ∧ 12*2048 = 24576 ∧ 24*2048 = 49152 := by
  decide +kernel

end SelfDual

#print axioms SelfDual.shearCriterion
#print axioms SelfDual.swapGenerators
#print axioms SelfDual.swapSelfDual
#print axioms SelfDual.swapFixed
#print axioms SelfDual.binaryLine
#print axioms SelfDual.elementaryLines
#print axioms SelfDual.counts
