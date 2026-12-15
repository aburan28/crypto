import Init
namespace Obstruction
set_option maxHeartbeats 4000000

-- In both quotient types the symmetrization image is elementary
-- abelian. Use binary coordinates in a basis of this image.
abbrev V (I : Type) := I → Bool
variable {I : Type}

def add (x y : V I) : V I := fun i => xor (x i) (y i)
def boundary (a : V I → V I) (x : V I) := add x (a x)
def removable (a : V I → V I) (d : V I) := ∃ x, d = boundary a x

theorem cancels (x y : V I) :
    add x y = (fun _ => false) ↔ x = y := by
  constructor
  · intro h
    funext i
    have e := congrFun h i
    simp only [add] at e
    cases hx : x i <;> cases hy : y i <;> simp_all
  · rintro rfl
    funext i
    simp [add]

-- r parametrizes a change in the orbit. A fixed lift exists
-- exactly when its defect can be removed by a boundary.
theorem representative (a : V I → V I) (d : V I) :
    (∃ r, add d (boundary a r) = (fun _ => false)) ↔ removable a d := by
  simp only [removable, cancels]

theorem boundaryLinear (a : V I → V I)
    (linear : ∀ x y, a (add x y) = add (a x) (a y)) (x y : V I) :
    boundary a (add x y) = add (boundary a x) (boundary a y) := by
  unfold boundary
  rw [linear]
  funext i
  simp only [add]
  cases x i <;> cases y i <;> cases a x i <;> cases a y i <;> rfl

theorem independent (a : V I → V I)
    (linear : ∀ x y, a (add x y) = add (a x) (a y)) (d r : V I) :
    removable a (add d (boundary a r)) ↔ removable a d := by
  constructor
  · rintro ⟨x,h⟩
    refine ⟨add x r, ?_⟩
    rw [boundaryLinear a linear, ← h]
    funext i
    simp only [add]
    cases d i <;> cases boundary a r i <;> rfl
  · rintro ⟨x,rfl⟩
    exact ⟨add x r, (boundaryLinear a linear x r).symm⟩

-- Compatibility of symmetrization with the actions and its
-- surjectivity onto R suffice for the full-shear conjugacy test.
theorem conjugateCorrection {H : Type} (a : V I → V I)
    (sym : H → V I) (change : H → H)
    (onto : ∀ r, ∃ k, sym k = r)
    (commute : ∀ k, sym (change k) = boundary a (sym k)) (d : V I) :
    (∃ k, sym (change k) = d) ↔ removable a d := by
  constructor
  · rintro ⟨k,rfl⟩
    exact ⟨sym k, commute k⟩
  · rintro ⟨r,hr⟩
    obtain ⟨k,hk⟩ := onto r
    exact ⟨k, by rw [commute,hk,hr]⟩

-- A mixed long entry and its Frobenius image have equal parity.
theorem normFour (x y : Nat) (par : x%2=y%2) :
    (x+y+x+y)%4=0 := by omega
theorem normTwo (x : Nat) : (x+x)%4=0 ↔ x%2=0 := by omega
theorem multiplier : 11^2%4=1 ∧ 11^4%4=1 := by decide +kernel

theorem counts :
    128+128+1024+1536=2816 ∧
    256*1024+2560*64=425984 ∧
    128*128+128*64+1024*64+1536*16=114688 ∧
    10752*1024+61440*64=14942208 ∧
    1536+12288=13824 ∧ 9216+49152=58368 ∧
    14942208-13824=14928384 := by decide +kernel
end Obstruction
#print axioms Obstruction.cancels
#print axioms Obstruction.representative
#print axioms Obstruction.boundaryLinear
#print axioms Obstruction.independent
#print axioms Obstruction.conjugateCorrection
#print axioms Obstruction.normFour
#print axioms Obstruction.normTwo
#print axioms Obstruction.multiplier
#print axioms Obstruction.counts
