import Certificate
import Joint
import Two

noncomputable section
namespace WordEnergy.Family
open LiftMean
variable {F β : Type*} [Field F] [Fintype F] [DecidableEq F] [DecidableEq β]
  {A B : F} {s : Finset F} {z : ℚ} (d : Family A B s z β)

def selected (i : Labels s) :=
  (nz F).sigma fun u => (d.events u).filter fun e => labelsOf u e = i

def signed (u : F) (a : Letter A B s u) : s × F := (a.1, a.2.1 / u^3)

omit [Fintype F] [DecidableEq F] in
theorem onCurve (u : F) (hu : u ≠ 0) (a : Letter A B s u) :
    (signed u a).2^2 = cubic A B ((u^2)⁻¹ * (a.1 : F)) := by
  rw [signed, div_pow, a.2.2, cubic]
  field_simp

omit [Fintype F] [DecidableEq F] in
theorem signedInj (u : F) (hu : u ≠ 0) :
    Function.Injective (signed (A := A) (B := B) (s := s) u) := by
  rintro ⟨x,y⟩ ⟨x',y'⟩ h
  have hx : x = x' := congrArg Prod.fst h
  subst x'
  have hy : y = y' := Subtype.ext ((div_left_inj' (pow_ne_zero 3 hu)).mp (congrArg Prod.snd h))
  rw [hy]

/-- Preserve both ordered lists with their signs. Projecting only to the
parameter could merge unrelated signed occurrences at the same scale. -/
def project (e : Σ u, Pair A B s u) :=
  ((e.1^2)⁻¹, signed e.1 ∘ e.2.1, signed e.1 ∘ e.2.2)

def projected (i : Labels s) : ℕ := ((d.selected i).image project).card

theorem two (i : Labels s) : d.occurrences i ≤ 2*d.projected i := by
  have eq : d.occurrences i = (d.selected i).card := by
    rw [selected, Finset.card_sigma]
    rfl
  rw [eq]
  apply twice (d.selected i) project Sigma.fst Neg.neg
  · intro x _ y _ h
    have he : (y.1^2)⁻¹ = (x.1^2)⁻¹ := congrArg Prod.fst h
    exact sq_eq_sq_iff_eq_or_eq_neg.mp (inv_injective he)
  · rintro ⟨u,e⟩ hu ⟨v,f⟩ _ h (rfl : v = u)
    have hn : v ≠ 0 := (Finset.mem_erase.mp (Finset.mem_sigma.mp hu).1).1
    have g : f = e := by
      apply Prod.ext
      · funext k
        exact signedInj v hn (congrFun (congrArg (fun a => a.2.1) h) k)
      · funext k
        exact signedInj v hn (congrFun (congrArg (fun a => a.2.2) h) k)
    rw [g]

/-- The local geometric input now refers to the actual projected count.
No global residual estimate or parameter multiplicity is supplied. -/
theorem fromBound [(primary A B).IsElliptic]
    (h₁ : hasse (primary A B)) (h₂ : hasse (secondary A B))
    (gap : s.card^7 ≤ Fintype.card F - 1)
    (bound : ∀ i, d.projected i ≤ 114688)
    (a : Flow.Setup) (r : ℚ) (hr : 0 < r) (ord : r ≤ 256*(s.card : ℚ)^7)
    (accept : a.accept.val * ((d.es.length : ℚ)*IntervalClip.W s.card z) =
      Population.weight d.es)
    (support : Population.Correspond s.card r (Population.weight d.es) d.es a.models) :
    Population.Population a s.card r z (14*4^7*(s.card : ℚ)^7) d.es :=
  d.population h₁ h₂ gap (fun _ => 16384) (fun _ => 16384) (fun _ => 16384)
    d.projected (fun i => witness (bound i)) d.two a r hr ord accept support

end WordEnergy.Family

#print axioms WordEnergy.Family.onCurve
#print axioms WordEnergy.Family.two
#print axioms WordEnergy.Family.fromBound
