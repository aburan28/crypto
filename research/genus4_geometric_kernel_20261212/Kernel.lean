-- Lean 4.35.0, core only. A check of the specified binary matrices
-- and structural implications. The curve-to-matrix bridge is in Rust.
import Init

namespace Carrier

def pull : List Nat := [0x79, 0x01, 0xca, 0x01, 0x78, 0x01, 0xcb, 0x01]
def push : List Nat := [0, 0x5f, 0xd7, 0x7d, 0xf5, 0xf5, 0x7d, 0x5f]
def fa : List Nat := [4, 8, 16, 32, 64, 128, 1, 2]
def fb : List Nat := [1, 64, 2, 32, 4, 255, 16, 8]

def act : List Nat → Nat → Nat
  | [], _ => 0
  | c :: cs, x => (if x % 2 = 1 then c else 0) ^^^ act cs (x / 2)

def bits (m : Nat) := (List.range 8).filter fun i => m.testBit i
def parity (x : Nat) := (bits x).length % 2
def ea (x y : Nat) :=
  parity (x &&& (((y &&& 0x55) <<< 1) ||| ((y &&& 0xaa) >>> 1)))
def eb (x y : Nat) := (parity (x &&& y) + parity x * parity y) % 2

def adjoint : Bool :=
  (List.range 8).all fun i => (List.range 8).all fun j =>
    eb (act pull (2^i)) (2^j) == ea (2^i) (act push (2^j))

def compatible : Bool :=
  (List.range 8).all fun i =>
    let x := 2^i
    act pull (act fa x) == act fb (act pull x) &&
    act push (act fb x) == act fa (act push x) &&
    act push (act pull x) == 0 && act pull (act push x) == 0

theorem onBases : adjoint = true ∧ compatible = true := by decide +kernel

def nulls (m : List Nat) := (List.range 256).filter fun i => act m i == 0
def fixed (m f : List Nat) := (nulls m).filter fun i => act f i == i

set_option maxRecDepth 4096 in
set_option maxHeartbeats 2000000 in
theorem counts :
    (nulls pull).length = 32 ∧ (nulls push).length = 32 ∧
    fixed pull fa = [0, 85, 170, 255] ∧ fixed push fb = [0, 1, 86, 87] := by
  decide +kernel

-- a,b count factors of order four and two respectively.
theorem elementary (a b : Nat) (size : 2*a+b = 8) (killedByTwo : a+b = 5) :
    a = 3 ∧ b = 2 := by omega

def twice (i : Fin 8) : Fin 8 := i+i

theorem alternatives : ∀ i : Fin 8, twice (twice i) = 0 →
    twice i = 0 ∨ ∃ k, twice k = i := by decide

-- Apply in both directions on the rational 2-primary subgroups.
-- hdrop follows from additivity and T killing the second C2.
-- hU says U kills the two-torsion in the receiving group.
theorem noOrderFour {B : Type} (z : B) (double : B → B)
    (T : Fin 8 × Bool → B) (U : B → Fin 8 × Bool)
    (hdrop : ∀ i j, T (i,j) = T (i,false))
    (hT : ∀ i, T (twice i, false) = double (T (i,false)))
    (hU : ∀ y, double y = z → U y = (0,false))
    (hcomp : ∀ i j, U (T (i,j)) = (twice (twice i), false))
    (hz : U z = (0,false)) (i : Fin 8) (j : Bool) (hk : T (i,j) = z) :
    twice i = 0 := by
  have h4 := hcomp i j
  rw [hk, hz] at h4
  have e : twice (twice i) = 0 := (congrArg Prod.fst h4).symm
  rcases alternatives i e with h | ⟨k, h⟩
  · exact h
  · rw [hdrop, ← h, hT] at hk
    have hu := hU _ hk
    rw [hcomp, h] at hu
    exact congrArg Prod.fst hu

-- Over the algebraic closure, one may take halves in A and
-- preimages under T. Only the displayed identities are needed.
theorem doubles {A B : Type} (z : B) (d : A → A) (e : B → B)
    (T : A → B) (U : B → A)
    (halves : ∀ a, ∃ x, d x = a) (onto : ∀ b, ∃ x, T x = b)
    (linear : ∀ x, T (d x) = e (T x))
    (composite : ∀ x, U (T x) = d (d x)) (y : A) :
    (∃ a, T a = z ∧ d a = y) ↔ (∃ b, e b = z ∧ U b = y) := by
  constructor
  · rintro ⟨a, ha, rfl⟩
    obtain ⟨x, rfl⟩ := halves a
    exact ⟨T x, (linear x).symm.trans ha, composite x⟩
  · rintro ⟨b, hb, rfl⟩
    obtain ⟨x, rfl⟩ := onto b
    exact ⟨d x, (linear x).trans hb, (composite x).symm⟩

#print axioms doubles
#print axioms onBases
#print axioms counts
#print axioms elementary
#print axioms alternatives
#print axioms noOrderFour

end Carrier
