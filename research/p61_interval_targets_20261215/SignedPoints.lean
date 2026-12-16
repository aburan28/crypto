import TargetScale
import ChordWords

noncomputable section
namespace IntervalTarget
open WordEnergy LiftMean SetupCost
variable {F : Type} [Field F] {A B u : F} {s : Finset F}

/-- Two signed letters above the same label coincide up to sign. -/
theorem twoSigns (a b : Letter A B s u) (e : (a.1 : F) = (b.1 : F)) :
    a = b ∨ a = opposite b := by
  rcases a with ⟨t,y,hy⟩
  rcases b with ⟨v,z,hz⟩
  obtain rfl : t = v := Subtype.ext e
  rcases sq_eq_sq_iff_eq_or_eq_neg.mp (hy.trans hz.symm) with h|h
  · left; subst y; rfl
  · right; subst y; rfl

variable [(primary (u^4*A) (u^6*B)).IsElliptic]

def point (a : Letter A B s u) : (primary (u^4*A) (u^6*B)).Point :=
  .some a.1.val a.2.val (by
    rw [← WeierstrassCurve.Affine.equation_iff_nonsingular]
    simpa [WeierstrassCurve.Affine.equation_iff, primary] using a.2.property)

@[simp] theorem coord (a : Letter A B s u) :
    xy (point a) = (a.1.val,a.2.val) := rfl

theorem pointNe (a : Letter A B s u) : point a ≠ 0 :=
  WeierstrassCurve.Affine.Point.some_ne_zero _

theorem pointInj : Function.Injective (point (A := A) (B := B) (s := s) (u := u)) := by
  rintro ⟨t,y⟩ ⟨v,z⟩ h
  have he := congrArg xy h
  have ht : t = v := Subtype.ext (congrArg Prod.fst he)
  subst v
  have e : y = z := Subtype.ext (congrArg Prod.snd he)
  subst z
  rfl


variable [Fintype F] [DecidableEq F]

def denied (k : ℕ) (w : Word (Letter A B s u) k) :=
  block point (fun P => (xy P).1) k w

theorem deniedSmall (k : ℕ) (w : Word (Letter A B s u) k) : (denied k w).card ≤ 2 :=
  block_card point (fun P => (xy P).1) opposite twoSigns k w

theorem signedChords (w : Word (Letter A B s u) 7)
    (hw : w ∈ language (rule opposite denied) 7) :
    let P := point ∘ w
    (∀ k : Fin 7, 0 < k.val → let S := ((List.ofFn P).take k.val).sum
      S ≠ 0 ∧ (xy S).1 ≠ (xy (P k)).1) ∧ (List.ofFn P).sum ≠ 0 :=
  chordWords point (fun P => (xy P).1) opposite twoSigns pointNe negX w hw

end IntervalTarget
#print axioms IntervalTarget.pointInj
#print axioms IntervalTarget.deniedSmall
#print axioms IntervalTarget.signedChords
