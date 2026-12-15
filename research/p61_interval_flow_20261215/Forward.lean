/- Forward live masses at setup, two waiting states on A, its matrix and verification,
   then the corresponding three states on B. Accumulators follow the live masses. -/
namespace Forward

structure Pop where
  s : Rat
  a : Rat
  a1 : Rat
  m : Rat
  v : Rat
  b : Rat
  n : Rat
  w : Rat
  setup : Rat
  online : Rat
  calls : Rat
  events : Rat
  deriving Repr

def Pop.live (p : Pop) := p.s+p.a+p.a1+p.m+p.v+p.b+p.n+p.w

def step (redraw : Bool) (p : Pop) : Pop :=
 let x := p.a+p.a1
 let aa := if redraw then (p.v/4+p.w/2)*2/3 else p.v/4
 let bb := if redraw then (p.v/4+p.w/2)/3 else p.w/2
 let c := x*(1/2+8/3)+p.b*(1/4+4)
 ⟨p.s/2,p.s/3+p.a*2/3+aa,p.a/3+p.a1*2/3,
 p.a1/3+p.m/2,p.m/2,p.s/6+p.b/2+bb,p.b/2,p.n,
 p.setup+p.s*3,p.online+2*(x+p.b)+c+5*(p.m+p.n)+4*(p.v+p.w),
 p.calls+c,p.events+p.live⟩

def row (p : Pop) := [1-p.live,p.events,p.setup,p.online,p.online+p.setup,p.calls]
def rows (mode : Bool) : List (List Rat) := Id.run do
 let mut p : Pop := ⟨1,0,0,0,0,0,0,0,0,0,0,0⟩
 let mut rs := []
 for _ in [:10] do
   rs := rs ++ [row p]
   p := step mode p
 return rs

def initial : Pop := ⟨1,0,0,0,0,0,0,0,0,0,0,0⟩

def advance (redraw : Bool) : Nat → Pop
  | 0 => initial
  | n+1 => step redraw (advance redraw n)

theorem reversal :
    (advance false 5).online - (advance true 5).online = 13/432 ∧
    (advance false 5).calls - (advance true 5).calls = 13/432 ∧
    (advance false 5).live = (advance true 5).live ∧
    (advance false 5).events = (advance true 5).events := by decide +kernel

end Forward
#print axioms Forward.reversal
