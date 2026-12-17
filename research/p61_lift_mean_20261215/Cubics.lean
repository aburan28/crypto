import Mathlib.NumberTheory.LegendreSymbol.QuadraticChar.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

noncomputable section
namespace LiftMean
variable {F : Type*} [Field F] [Fintype F] [DecidableEq F]

def nz (K : Type*) [Field K] [Fintype K] [DecidableEq K] : Finset K :=
  Finset.univ.erase 0

def cubic (A B x : F) := x^3 + A*x + B
def dual (A B x : F) := x^3 + A*x^2 + B^2

/-- Both signs count, and a double root counts just once. -/
def lifts (A B t u : F) : ℤ :=
  ({y : F | y^2 = t^3 + u^4*A*t + u^6*B}.toFinset.card : ℤ)

def trace (f : F → F) : ℤ := -(∑ x : F, quadraticChar F (f x))

end LiftMean
