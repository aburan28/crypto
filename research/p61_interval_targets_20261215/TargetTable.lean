import SignedPoints
import RootPredicate

noncomputable section
namespace IntervalTarget
open LiftMean SetupCost WordEnergy

variable {p : ℕ} [Fact p.Prime] {A B u : ZMod p} {s : Finset (ZMod p)}

/-- Express the scaled query using the original curve's target type. -/
def query (h : ℕ) (u : ZMod p) (hu : u ≠ 0) (t : Target A B) : ClockLink.Query p h :=
  root h (u^4*A) (u^6*B) (scale A B u hu t)

/-- The full predicate does not impose the extra word exclusions. -/
def hits (h : ℕ) (A B u : ZMod p) (hu : u ≠ 0) : Finset (Target A B) :=
  Finset.univ.filter fun t => 0 < ECDLP109.count 7 (query h u hu t).input

theorem mem_hits (h : ℕ) (hu : u ≠ 0) (t : Target A B) :
    t ∈ hits h A B u hu ↔ 0 < ECDLP109.count 7 (query h u hu t).input := by
  simp [hits]

variable [(primary (u^4*A) (u^6*B)).IsElliptic]

def total (w : Word (Letter A B s u) 7) :=
  (List.ofFn (point ∘ w)).sum

/-- The arbitrary default makes this map total on *all* words. -/
def output (hu : u ≠ 0) (t₀ : Target A B) (w : Word (Letter A B s u) 7) : Target A B :=
  if h : total w = 0 then t₀ else (scale A B u hu).symm ⟨xy (total w),onCurve _ h⟩

theorem actual (hu : u ≠ 0) (t₀ : Target A B) (w : Word (Letter A B s u) 7)
    (hw : w ∈ language (rule opposite denied) 7) :
    total w ≠ 0 ∧ (scale A B u hu (output hu t₀ w)).val = xy (total w) := by
  have nz : total w ≠ 0 := (signedChords w hw).2
  refine ⟨nz,?_⟩
  rw [output, dite_eq_right nz, Equiv.apply_symm_apply]

variable (small : ∀ t ∈ s, ZMod.val t < s.card+1)
    (lo : s.card^7 ≤ p-1) (hi : p < (s.card+1)^7)

include small lo hi in
theorem covered (hu : u ≠ 0) (t₀ : Target A B) (w : Word (Letter A B s u) 7)
    (hw : w ∈ language (rule opposite denied) 7) :
    output hu t₀ w ∈ hits s.card A B u hu := by
  rw [mem_hits, query, rootIff _ _ _ _ lo hi]
  obtain ⟨ok,nz⟩ := signedChords w hw
  refine ⟨point ∘ w,fun i => ⟨pointNe _,?_⟩,ok,nz,(actual hu t₀ w hw).2.symm⟩
  exact small _ (w i).1.property

def table (small : ∀ t ∈ s, ZMod.val t < s.card+1)
    (lo : s.card^7 ≤ p-1) (hi : p < (s.card+1)^7)
    (hu : u ≠ 0) (t₀ : Target A B) :
    Table (Letter A B s u) (Target A B) opposite where
  block := denied
  small := deniedSmall
  out := output hu t₀
  targets := hits s.card A B u hu
  covers := covered small lo hi hu t₀

end IntervalTarget
#print axioms IntervalTarget.mem_hits
#print axioms IntervalTarget.actual
#print axioms IntervalTarget.covered
#print axioms IntervalTarget.table
