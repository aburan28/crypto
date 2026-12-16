import Result
import Mathlib.Data.Nat.Size

namespace CostBridge
open Turing Function Computability ECDLP.L77 Factoring.Aux.Copied.PLib

def input (p a b x y : ℕ) (π : List Bool) : Input :=
  ⟨encodeNat p, encodeNat a, encodeNat b, encodeNat x, encodeNat y, π⟩

theorem encoding (p a b x y : ℕ) (π : List Bool) :
    (input p a b x y π).raw = ECDLP.enc (p,a,b,x,y,π) ∧
    (input p a b x y π).inner = ECDLP.L61.encB (p,a,b,x,y,π) := by
  constructor
  · simp [input, Input.raw, wire, ECDLP.enc]
  · simp [input, Input.inner, Input.bits, Input.values, codeB, ECDLP.L61.encB, ECDLP.L61.block]

def modulus : ℕ := 2^61-1

/-- The four internal inputs are reduced even if the original wire
was not canonical. This theorem puts no upper bound on the wire size. -/
def lengthAt (a b x y : ℕ) (π : List Bool) :=
  Nat.size modulus + Nat.size (a % modulus) + Nat.size (b % modulus) +
    Nat.size (x % modulus) + Nat.size (y % modulus) + π.length + 1

theorem short (a b x y : ℕ) (π : List Bool) (valid : π.length ≤ 70) :
    lengthAt a b x y π ≤ 376 := by
  have h : modulus < 2^61 := by decide
  have size (z : ℕ) : Nat.size (z % modulus) ≤ 61 :=
    Nat.size_le.mpr (lt_trans (Nat.mod_lt _ (by decide : 0 < modulus)) h)
  have := Nat.size_le.mpr h
  have := size a
  have := size b
  have := size x
  have := size y
  unfold lengthAt
  omega

/-- Apply the result at the published encodings. The front end must
pass the two gates and supply the specified reduced frame length. -/
theorem onWire (f : Front) (leaf : ℕ → Cmd) (after long : Cmd)
    (a b x y : ℕ) (π : List Bool) (valid : π.length ≤ 70)
    (first : (next f.check (St.init (ECDLP.L61.encB (modulus,a,b,x,y,π)))).sc 10 ≠ 0)
    (second : (f.passed (St.init (ECDLP.L61.encB (modulus,a,b,x,y,π)))).sc 3 ≠ 0)
    (frame : (f.ready (St.init (ECDLP.L61.encB (modulus,a,b,x,y,π)))).sc 1400 =
      lengthAt a b x y π) :
    let m := machine (program f leaf after long)
    let raw := ECDLP.enc (modulus,a,b,x,y,π)
    let halts := fun (u : ℕ) (out : List Bool) =>
      (flip Option.bind m.step)^[u] (some (initList m raw)) = some (haltList m out)
    (∃ u out, halts u out) ∧
      ∀ u out, halts u out → minimum + (5*raw.length - 5) ≤ u := by
  obtain ⟨raw, inner⟩ := encoding modulus a b x y π
  rw [← inner] at first second frame
  rw [← raw]
  exact result f leaf after long _ first second (frame.le.trans (short a b x y π valid))

end CostBridge
#print axioms CostBridge.encoding
#print axioms CostBridge.short
#print axioms CostBridge.onWire
