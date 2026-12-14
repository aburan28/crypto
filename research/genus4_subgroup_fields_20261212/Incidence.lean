-- Binary matrix checks and two actual mixed-coordinate examples, Lean core only.
import Init
namespace Incidence
set_option maxHeartbeats 4000000
set_option maxRecDepth 5000
set_option synthInstance.maxSize 1024

def bit (n i : Nat) := n / (2^i) % 2
def H (n : Nat) := (bit n 0,bit n 1,bit n 2,bit n 3,bit n 4,bit n 5)
def good (n : Nat) : Bool :=
  let (a,b,c,u,e,f) := H n
  (a*u*f+a*e+u*c+f*b)%2 == 1
def applyH (n v : Nat) : Nat :=
  let (a,b,c,u,e,f) := H n
  let x := bit v 0
  let y := bit v 1
  let z := bit v 2
  (a*x+b*y+c*z)%2 + 2*((b*x+u*y+e*z)%2) + 4*((c*x+e*y+f*z)%2)
def ortho (v w : Nat) :=
  (bit v 0*bit w 0 + bit v 1*bit w 1 + bit v 2*bit w 2)%2
def countH (limit v w : Nat) :=
  ((List.range limit).filter (fun n => good n && applyH n v == w)).length
def four (v w : Nat) :=
  if v=4 ∧ w=1 then 4 else if bit v 0=1 ∧ bit w 2=1 then 1 else 0

-- n < 16 imposes H23 = H33 = 0 on the 6-bit upper triangle.
theorem blockCounts :
    ((List.range 64).filter good).length = 28 ∧
    ((List.range 16).filter good).length = 4 := by
  decide +kernel

theorem lineCounts : ∀ v w : Fin 8, v.val ≠ 0 → w.val ≠ 0 →
    ortho v.val w.val = 0 →
    countH 64 v.val w.val = 4 ∧ countH 16 v.val w.val = four v.val w.val := by
  decide +kernel

abbrev M := Fin 4 × Fin 4 × Fin 4 × Fin 2 × Fin 2
def F (x : M) : M :=
  let (a,b,c,d,e) := x
  (⟨(a.val+2*d.val)%4,by omega⟩,b+a,c+b,d,⟨(e.val+c.val)%2,by omega⟩)

-- The symmetric exponent with matrix code 080110.
def B (x y : M) : Nat :=
  let (a,b,c,d,e) := x
  let (p,q,r,s,t) := y
  (a.val*r.val+b.val*q.val+c.val*p.val+2*(d.val*t.val+e.val*s.val))%4

def X : M := (1,0,0,0,0)
def Y2 : M := (0,2,0,0,0)
def Z : M := (0,0,1,0,0)
def R : M := (0,0,0,1,0)
def S : M := (0,0,0,0,1)

def L1 (x : M) : Prop :=
  let (_,b,c,_,e) := x
  b.val%2=0 ∧ c.val=0 ∧ e.val=0
def L267 (x : M) : Prop :=
  let (a,b,_,d,_) := x
  a.val=0 ∧ b.val%2=0 ∧ d.val=0

theorem M001Test (x : M) :
    (B x X=0 ∧ B x Y2=0 ∧ B x R=0) ↔ L1 x := by
  rcases x with ⟨a,b,c,d,e⟩
  simp [B,X,Y2,R,L1]
  omega
theorem M267Test (x : M) :
    (B x Z=0 ∧ B x Y2=0 ∧ B x S=0) ↔ L267 x := by
  rcases x with ⟨a,b,c,d,e⟩
  simp [B,Z,Y2,S,L267]
  omega

theorem baseStable (x : M) (hx : L267 x) : L267 (F x) := by
  rcases x with ⟨a,b,c,d,e⟩
  simp only [F,L267,Fin.val_add] at *
  omega

theorem quadraticSplit (x : M) (hx : L267 x) : F (F x) = x := by
  rcases x with ⟨a,b,c,d,e⟩
  simp only [F,L267,Fin.val_add,Prod.mk.injEq,Fin.ext_iff,true_and] at *
  omega

theorem moves : L267 Z ∧ F Z ≠ Z := by
  unfold L267
  decide +kernel

theorem notQuartic : L1 X ∧ ¬ L1 (F (F (F (F X)))) := by
  unfold L1
  decide +kernel

theorem incidence :
    7*3*3*2*4 = 504 ∧
    3*32768 + 24*8192 = 294912 ∧
    3*32768 + 24*8192 + 192*2048 = 688128 ∧
    3*229376 + 504*8192 = 4816896 ∧
    4816896-294912 = 4521984 := by
  decide +kernel

end Incidence

#print axioms Incidence.blockCounts
#print axioms Incidence.lineCounts
#print axioms Incidence.M001Test
#print axioms Incidence.M267Test
#print axioms Incidence.baseStable
#print axioms Incidence.quadraticSplit
#print axioms Incidence.moves
#print axioms Incidence.notQuartic
#print axioms Incidence.incidence
