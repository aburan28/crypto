import Assemble

noncomputable section
namespace WordEnergy.Family
open LiftMean
variable {F β : Type*} [Field F] [Fintype F] [DecidableEq F] [DecidableEq β]
  {A B : F} {s : Finset F} {z : ℚ} (d : Family A B s z β)

abbrev Labels (s : Finset F) := Word s 7 × Word s 7
abbrev Pair (A B : F) (s : Finset F) (u : F) :=
  Word (Letter A B s u) 7 × Word (Letter A B s u) 7

def events (u : F) := residual opposite (d.tab u).words (d.tab u).out

def labelsOf (u : F) (e : Pair A B s u) : Labels s :=
  (fun i => (e.1 i).1, fun i => (e.2 i).1)

/-- One bound for each actual tuple of labels. No global average is assumed. -/
def occurrences (i : Labels s) : ℕ :=
  ∑ u ∈ nz F, ((d.events u).filter fun e => labelsOf u e = i).card

omit [Field F] [Fintype F] [DecidableEq F] in
theorem size (s : Finset F) :
    (Finset.univ : Finset (Labels s)).toList.length = s.card^14 := by
  simp only [Finset.length_toList, Finset.card_univ, Labels, Word, Fintype.card_prod,
    Fintype.card_fun, Fintype.card_fin, Fintype.card_coe]
  rw [← pow_add]

variable [(primary A B).IsElliptic] (h₁ : hasse (primary A B)) (h₂ : hasse (secondary A B))

include h₁ h₂ in
theorem population (gap : s.card^7 ≤ Fintype.card F - 1)
    (b e c X : Labels s → ℕ)
    (data : ∀ i, Nonempty (Projective.Data 16384 (b i) (e i) (c i) (X i) 229376))
    (per : ∀ i, d.occurrences i ≤ 2*X i)
    (a : Flow.Setup) (r : ℚ) (hr : 0 < r) (ord : r ≤ 256*(s.card : ℚ)^7)
    (accept : a.accept.val * ((d.es.length : ℚ)*IntervalClip.W s.card z) =
      Population.weight d.es)
    (support : Population.Correspond s.card r (Population.weight d.es) d.es a.models) :
    Population.Population a s.card r z (14*4^7*(s.card : ℚ)^7) d.es := by
  have pre : d.counts.sum ≤ 2*(Finset.univ.toList.map X).sum :=
    reindex (nz F) d.events (labelsOf (A := A) (B := B)) X per
  have havg := average Finset.univ.toList b e c X (fun i _ => data i) s.card
    (Fintype.card F) (size s) gap d.es d.len d.counts d.bind pre
  refine ⟨d.wide, hr, d.zero, by positivity, ord, ?_, ?_, d.fit, d.cap,
    d.mean h₁ h₂, havg, accept, support⟩
  · exact mul_le_mul_of_nonneg_right (by norm_num) (by positivity)
  · have one : (1 : F) ∈ nz F := by simp [nz]
    have mem : d.model 1 ∈ d.es := List.mem_map.mpr ⟨1, Finset.mem_toList.mpr one, rfl⟩
    exact List.ne_nil_of_mem mem

end WordEnergy.Family

#print axioms WordEnergy.Family.population
