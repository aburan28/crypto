import Init

namespace DegreeTwoCensus

-- Only the six witness inputs are supplied; no output classification is input.
-- Triple fields are x, y, and the x^3 coefficient of the witness polynomial.
def witnesses : List (Fin 5 × Fin 5 × Fin 5) :=
  [(0,1,0), (0,4,0), (1,2,3), (1,3,2), (3,2,4), (3,3,1)]

def residues : List (Fin 5) := List.finRange 5

def jet (m u : Fin 5) : Fin 5 := 0 - 7*m - u

-- Divide x^3 + 2x + 1 - (m*x+b)^2 by x-x0, evaluating its
-- monic quadratic quotient at z. The line has b=y0-m*x0.
def quotientValue (x0 y0 m z : Fin 5) : Fin 5 :=
  let b := y0 - m*x0
  let c1 := 0 - m*m + x0
  let c0 := 2 - 2*m*b + x0*c1
  z*z + c1*z + c0

def rootCount (w : Fin 5 × Fin 5 × Fin 5) (m : Fin 5) : Nat :=
  (residues.filter fun z => quotientValue w.1 w.2.1 m z == 0).length

def samples (j : Fin 5) : List ((Fin 5 × Fin 5 × Fin 5) × Fin 5) :=
  witnesses.flatMap fun w =>
    (residues.filter fun m => jet m w.2.2 == j).map fun m => (w, m)

def categoryCount (j : Fin 5) (roots : Nat) : Nat :=
  ((samples j).filter fun wm => rootCount wm.1 wm.2 == roots).length

def counts (j : Fin 5) : Nat × Nat × Nat :=
  (categoryCount j 1, categoryCount j 2, categoryCount j 0)

def quotientCheck : Bool :=
  witnesses.all fun w => residues.all fun m => residues.all fun z =>
    let b := w.2.1 - m*w.1
    (z-w.1) * quotientValue w.1 w.2.1 m z ==
      z*z*z + 2*z + 1 - (m*z+b)*(m*z+b)

theorem quotient_identity : quotientCheck = true := by decide

theorem zero_jet_census : counts 0 = (2, 0, 4) := by decide
theorem all_jet_census : (List.finRange 5).map counts =
    [(2, 0, 4), (1, 3, 2), (1, 3, 2), (1, 3, 2), (1, 3, 2)] := by decide

#print axioms quotient_identity
#print axioms zero_jet_census
#print axioms all_jet_census

end DegreeTwoCensus
