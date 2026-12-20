import Mathlib.LinearAlgebra.Dual.Lemmas
import Mathlib.FieldTheory.Finiteness
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.LinearAlgebra.Dimension.Finrank
import Mathlib.Tactic.Linarith

namespace EllipticRank.Halves
open Module Submodule

variable {k V M : Type*} [Field k] [AddCommGroup V] [Module k V]
  [AddCommGroup M] [Module k M] [FiniteDimensional k V] [FiniteDimensional k M]

abbrev Test (k V M : Type*) [Field k] [AddCommGroup V] [Module k V]
    [AddCommGroup M] [Module k M] := V →ₗ[k] M

variable (H : Submodule k (Test k V M)) (W : Submodule k V)

def slice (L : Submodule k M) : Submodule k V :=
  W ⊓ ⨅ f : H, L.comap f.val

def Separates : Prop := ∀ x : V, (∀ f ∈ H, f x = 0) → x = 0

def Fits (m : ℕ) : Prop :=
  finrank k W ≤ 2*m ∧ ∀ L : Submodule k M, finrank k L = 1 → finrank k (slice H W L) ≤ m

omit [FiniteDimensional k V] [FiniteDimensional k M] in
theorem mem_slice {x : V} {L : Submodule k M} :
    x ∈ slice H W L ↔ x ∈ W ∧ ∀ f ∈ H, f x ∈ L := by
  simp only [slice, mem_inf, mem_iInf, mem_comap, Subtype.forall]

omit [FiniteDimensional k M] in
theorem nullity (f : Test k V M) :
    finrank k (W.map f) + finrank k (W ⊓ LinearMap.ker f : Submodule k V) = finrank k W := by
  have he := (f.comp W.subtype).finrank_range_add_finrank_ker
  let K := (f.comp W.subtype).ker
  have hk : K.map W.subtype = W ⊓ f.ker := by
    ext x
    constructor
    · rintro ⟨y, hy, rfl⟩
      exact ⟨y.property, hy⟩
    · rintro ⟨hw, hf⟩
      exact ⟨⟨x, hw⟩, hf, rfl⟩
  have h := (K.equivMapOfInjective W.subtype W.subtype_injective).finrank_eq
  rw [hk] at h
  rw [LinearMap.range_comp, W.range_subtype] at he
  rw [← h]
  exact he

omit [FiniteDimensional k V] in
theorem lineIn {z : M} (hz : z ≠ 0) {L : Submodule k M}
    (hL : finrank k L ≤ 1) (hm : z ∈ L) : k ∙ z = L :=
  Submodule.eq_of_le_of_finrank_le ((span_singleton_le_iff_mem _ _).mpr hm)
    (by rw [finrank_span_singleton hz]; exact hL)

omit [FiniteDimensional k V] in
theorem rankTwo (f : Test k V M) {L : Submodule k M} (hl : finrank k L = 1)
    {x y : V} (hx : x ∈ W) (hy : y ∈ W) (hn : f x ≠ 0)
    (hi : f x ∈ L) (ho : f y ∉ L) : 2 ≤ finrank k (W.map f) := by
  by_contra! h
  have e := (lineIn hn (by omega : finrank k (W.map f) ≤ 1)
    (show f x ∈ W.map f from ⟨x,hx,rfl⟩)).symm.trans (lineIn hn hl.le hi)
  exact ho (e ▸ (show f y ∈ W.map f from ⟨y,hy,rfl⟩) : f y ∈ L)

omit [FiniteDimensional k V] [FiniteDimensional k M] in
theorem pickPair {x y : V} {L : Submodule k M} (sep : Separates H)
    (hx : x ≠ 0) {g : Test k V M} (hg : g ∈ H) (hy : g y ∉ L) :
    ∃ f ∈ H, f x ≠ 0 ∧ f y ∉ L := by
  by_cases h : g x = 0
  · obtain ⟨f, hf, hf'⟩ : ∃ f ∈ H, f x ≠ 0 := by
      by_contra! hh
      exact hx (sep x hh)
    by_cases hh : f y ∈ L
    · refine ⟨f+g, H.add_mem hf hg, by simpa [h] using hf', ?_⟩
      simpa only [LinearMap.add_apply, L.add_mem_iff_right hh] using hy
    · exact ⟨f,hf,hf',hh⟩
  · exact ⟨g,hg,h,hy⟩

theorem hitLine {m : ℕ} (sep : Separates H) (fit : Fits H W m)
    (hw : m < finrank k W) (L : Submodule k M) (hl : finrank k L = 1)
    (hp : 0 < finrank k (slice H W L)) :
    ∃ f ∈ H, 2 ≤ finrank k (W.map f) ∧ ¬ slice H W L ≤ f.ker := by
  obtain ⟨x,hx,hx'⟩ := Submodule.exists_mem_ne_zero_of_ne_bot
    (mt Submodule.finrank_eq_zero.mpr hp.ne')
  have he : ∃ g ∈ H, ∃ y ∈ W, g y ∉ L := by
    by_contra! h
    have hs : W ≤ slice H W L := fun y hy =>
      (mem_slice H W).mpr ⟨hy, fun g hg => h g hg y hy⟩
    exact hw.not_ge ((Submodule.finrank_mono hs).trans (fit.2 L hl))
  obtain ⟨g,hg,y,hy,hgy⟩ := he
  obtain ⟨f,hf,hn,ho⟩ := pickPair H sep hx' hg hgy
  obtain ⟨hwx,hi⟩ := (mem_slice H W).mp hx
  exact ⟨f,hf,rankTwo W f hl hwx hy hn (hi f hf) ho, fun h => hn (h hx)⟩


omit [FiniteDimensional k M] in
theorem nonzeroTest (sep : Separates H) (hw : 0 < finrank k W) :
    ∃ f ∈ H, ∃ y ∈ W, f y ≠ 0 := by
  obtain ⟨y,hy,hn⟩ := Submodule.exists_mem_ne_zero_of_ne_bot
    (mt Submodule.finrank_eq_zero.mpr hw.ne')
  by_contra! hh
  exact hn (sep y (fun f hf => hh f hf y hy))

theorem freeStep (sep : Separates H) (hw : 2 ≤ finrank k W)
    (empty : ∀ L : Submodule k M, finrank k L = 1 → finrank k (slice H W L) = 0) :
    ∃ f ∈ H, 2 ≤ finrank k (W.map f) := by
  by_contra! h
  obtain ⟨f,hf,y,hy,hny⟩ := nonzeroTest H W sep (by omega)
  have one : ∀ g ∈ H, ∀ x ∈ W, g x ≠ 0 → k ∙ g x = W.map g :=
    fun g hg x hx hn => lineIn hn (Nat.le_of_lt_succ (h g hg)) ⟨x,hx,rfl⟩
  have hpos : 0 < finrank k (W ⊓ f.ker : Submodule k V) := by
    have := nullity W f
    have := h f hf
    omega
  obtain ⟨x,hx,hnx⟩ := Submodule.exists_mem_ne_zero_of_ne_bot
    (mt Submodule.finrank_eq_zero.mpr hpos.ne')
  have hx0 : f x = 0 := hx.2
  have hem := Submodule.finrank_eq_zero.mp (empty (W.map f)
    (by rw [← one f hf y hy hny, finrank_span_singleton hny]))
  apply hnx
  change x ∈ (⊥ : Submodule k V)
  rw [← hem, mem_slice]
  refine ⟨hx.1, ?_⟩
  intro g hg
  by_cases h0 : g x = 0
  · rw [h0]
    exact zero_mem _
  have he : W.map (f+g) = W.map g := by
    rw [← one (f+g) (H.add_mem hf hg) x hx.1 (by simp [hx0, h0]),
        ← one g hg x hx.1 h0, LinearMap.add_apply, hx0, zero_add]
  have hfy : f y + g y ∈ W.map g := he ▸
    (show f y + g y ∈ W.map (f+g) from ⟨y,hy,rfl⟩)
  have hfyg := ((W.map g).add_mem_iff_left (show g y ∈ W.map g from ⟨y,hy,rfl⟩)).mp hfy
  rw [← one f hf y hy hny, lineIn hny (Nat.le_of_lt_succ (h g hg)) hfyg]
  exact ⟨x,hx.1,rfl⟩

theorem fullSlices {m : ℕ} (sep : Separates H) (fit : Fits H W m)
    {L N : Submodule k M} (hl : finrank k L = 1) (hn : finrank k N = 1)
    (hne : L ≠ N) (a : finrank k (slice H W L) = m) (b : finrank k (slice H W N) = m) :
    slice H W L ⊔ slice H W N = W := by
  have hd : slice H W L ⊓ slice H W N = ⊥ := by
    apply eq_bot_iff.mpr
    intro x hx
    apply sep x
    intro f hf
    by_contra h0
    have hlx := ((mem_slice H W).mp hx.1).2 f hf
    have hnx := ((mem_slice H W).mp hx.2).2 f hf
    exact hne ((lineIn h0 hl.le hlx).symm.trans (lineIn h0 hn.le hnx))
  have h := Submodule.finrank_sup_add_finrank_inf_eq (slice H W L) (slice H W N)
  rw [hd, finrank_bot, a, b] at h
  apply Submodule.eq_of_le_of_finrank_le (sup_le inf_le_left inf_le_left)
  have := fit.1
  omega

theorem chooseStep {m : ℕ} (sep : Separates H) (fit : Fits H W (m+1))
    (hw : m+1 < finrank k W) :
    ∃ f ∈ H, 2 ≤ finrank k (W.map f) ∧
      ∀ L : Submodule k M, finrank k L = 1 → finrank k (slice H W L) = m+1 →
        ¬ slice H W L ≤ f.ker := by
  by_cases h : ∃ L : Submodule k M, finrank k L = 1 ∧ finrank k (slice H W L) = m+1
  · obtain ⟨L,hl,ha⟩ := h
    obtain ⟨f,hf,hr,ht⟩ := hitLine H W sep fit hw L hl (by omega)
    refine ⟨f,hf,hr,?_⟩
    intro N hn hb hk
    by_cases e : L = N
    · exact ht (e.symm ▸ hk)
    have hle : W.map f ≤ L := by
      rintro _ ⟨x,hx,rfl⟩
      rw [← fullSlices H W sep fit hl hn e ha hb] at hx
      obtain ⟨u,hu,v,hv,rfl⟩ := Submodule.mem_sup.mp hx
      rw [map_add, show f v = 0 from hk hv, add_zero]
      exact ((mem_slice H W).mp hu).2 f hf
    have := Submodule.finrank_mono hle
    omega
  · push Not at h
    suffices ∃ f ∈ H, 2 ≤ finrank k (W.map f) by
      obtain ⟨f,hf,hr⟩ := this
      exact ⟨f,hf,hr,fun L hl e => (h L hl e).elim⟩
    by_cases hh : ∃ L : Submodule k M, finrank k L = 1 ∧ 0 < finrank k (slice H W L)
    · obtain ⟨L,hl,hp⟩ := hh
      obtain ⟨f,hf,hr,_⟩ := hitLine H W sep fit hw L hl hp
      exact ⟨f,hf,hr⟩
    · push Not at hh
      exact freeStep H W sep (by omega) (fun L hl => Nat.eq_zero_of_le_zero (hh L hl))


omit [FiniteDimensional k V] [FiniteDimensional k M] in
theorem slice_cut (f : Test k V M) (L : Submodule k M) :
    slice H (W ⊓ f.ker) L = slice H W L ⊓ f.ker := by
  rw [slice, slice, inf_right_comm]

omit [FiniteDimensional k M] in
theorem strictCut (f : Test k V M) (hn : ¬ W ≤ f.ker) :
    finrank k (W ⊓ f.ker : Submodule k V) < finrank k W := by
  by_contra! h
  have he := Submodule.eq_of_le_of_finrank_le inf_le_left h
  exact hn (he ▸ (show W ⊓ f.ker ≤ f.ker from inf_le_right))

theorem advance {m : ℕ} (sep : Separates H) (fit : Fits H W (m+1)) :
    ∃ f ∈ H, Fits H (W ⊓ f.ker) m := by
  by_cases hw : m+1 < finrank k W
  · obtain ⟨f,hf,hr,ht⟩ := chooseStep H W sep fit hw
    refine ⟨f,hf,?_,?_⟩
    · have := nullity W f
      have := fit.1
      omega
    · intro L hl
      rw [slice_cut]
      have hc := fit.2 L hl
      by_cases he : finrank k (slice H W L) = m+1
      · have := strictCut (slice H W L) f (ht L hl he)
        omega
      · exact (Submodule.finrank_mono inf_le_left).trans (by omega)
  · suffices ∃ f ∈ H, finrank k (W ⊓ f.ker : Submodule k V) ≤ m by
      obtain ⟨f,hf,h⟩ := this
      exact ⟨f,hf,by omega,fun _ _ => (Submodule.finrank_mono inf_le_left).trans h⟩
    by_cases hz : 0 < finrank k W
    · obtain ⟨f,hf,y,hy,hn⟩ := nonzeroTest H W sep hz
      have h := strictCut W f (fun he => hn (he hy))
      exact ⟨f,hf,by omega⟩
    · exact ⟨0,H.zero_mem,(Submodule.finrank_mono inf_le_left).trans (by omega)⟩

def Detect (fs : List (Test k V M)) : Prop :=
  ∀ x ∈ W, (∀ f ∈ fs, f x = 0) → x = 0

theorem sufficient (sep : Separates H) (m : ℕ) (fit : Fits H W m) :
    ∃ fs : List (Test k V M), fs.length = m ∧ (∀ f ∈ fs, f ∈ H) ∧ Detect W fs := by
  induction m generalizing W with
  | zero =>
    have hz := Submodule.finrank_eq_zero.mp (Nat.eq_zero_of_le_zero fit.1)
    refine ⟨[], rfl, by simp, ?_⟩
    intro x hx _
    simpa [hz] using hx
  | succ m ih =>
    obtain ⟨f,hf,h⟩ := advance H W sep fit
    obtain ⟨fs,hc,hs,hd⟩ := ih (W ⊓ f.ker) h
    refine ⟨f::fs, by simp [hc], by simpa [hf] using hs, ?_⟩
    intro x hx he
    exact hd x ⟨hx, he f (by simp)⟩ (fun g hg => he g (List.mem_cons_of_mem _ hg))

omit [FiniteDimensional k M] in
/-- The lower bound also applies to maps outside H, for example at nonsplit primes. -/
theorem capacity (fs : List (Test k V M)) (d : ℕ) (det : Detect W fs)
    (cap : ∀ f ∈ fs, finrank k (W.map f) ≤ d) : finrank k W ≤ d * fs.length := by
  induction fs generalizing W with
  | nil =>
    have hz : W = ⊥ := eq_bot_iff.mpr (fun x hx => det x hx (by simp))
    simp [hz]
  | cons f fs ih =>
    have h₁ := cap f (by simp)
    have h₂ : Detect (W ⊓ f.ker) fs := by
      intro x hx ht
      apply det x hx.1
      intro g hg
      rcases List.mem_cons.mp hg with rfl | hm
      · exact hx.2
      · exact ht g hm
    have h₃ := ih (W ⊓ f.ker) h₂ (fun g hg =>
      (Submodule.finrank_mono (Submodule.map_mono inf_le_left)).trans
        (cap g (List.mem_cons_of_mem _ hg)))
    rw [List.length_cons, Nat.mul_succ]
    have := nullity W f
    omega

theorem sharp (sep : Separates H) (two : finrank k M = 2) (m : ℕ) :
    (∃ fs : List (Test k V M), fs.length = m ∧ (∀ f ∈ fs, f ∈ H) ∧ Detect W fs) ↔
      Fits H W m := by
  refine ⟨?_, sufficient H W sep m⟩
  rintro ⟨fs,rfl,hs,hd⟩
  constructor
  · exact capacity W fs 2 hd (fun f _ => (W.map f).finrank_le.trans two.le)
  · intro L hl
    have hdet : Detect (slice H W L) fs := fun x hx => hd x hx.1
    have hcap : ∀ f ∈ fs, finrank k ((slice H W L).map f) ≤ 1 := by
      intro f hf
      apply le_trans _ hl.le
      apply Submodule.finrank_mono
      rintro _ ⟨x,hx,rfl⟩
      exact ((mem_slice H W).mp hx).2 f (hs f hf)
    simpa using capacity (slice H W L) fs 1 hdet hcap


/-- Arithmetic input in the irreducible case. For a nonzero class the
space of all restricted Kummer values is the whole torsion module. -/
def AllValues : Prop := ∀ x : V, x ≠ 0 → ∀ z : M, ∃ f ∈ H, f x = z

theorem splitCount (full : AllValues H) (two : finrank k M = 2) (m : ℕ) :
    (∃ fs : List (Test k V M), fs.length = m ∧ (∀ f ∈ fs, f ∈ H) ∧ Detect W fs) ↔
      finrank k W ≤ 2*m := by
  have hne : (⊤ : Submodule k M) ≠ ⊥ := by
    intro h
    have he := Submodule.finrank_eq_zero.mpr h
    rw [finrank_top] at he
    omega
  obtain ⟨z,_,hz⟩ := Submodule.exists_mem_ne_zero_of_ne_bot hne
  have sep : Separates H := by
    intro x hx
    by_contra hn
    obtain ⟨f,hf,rfl⟩ := full x hn z
    exact hz (hx f hf)
  rw [sharp H W sep two m]
  refine ⟨fun h => h.1, fun h => ⟨h, ?_⟩⟩
  intro L hl
  have he : slice H W L = ⊥ := by
    apply eq_bot_iff.mpr
    intro x hx
    change x = 0
    by_contra hn
    have hle : (⊤ : Submodule k M) ≤ L := by
      intro y _
      obtain ⟨f,hf,rfl⟩ := full x hn y
      exact ((mem_slice H W).mp hx).2 f hf
    have := Submodule.finrank_mono hle
    rw [finrank_top] at this
    omega
  exact (Submodule.finrank_eq_zero.mpr he).le.trans (Nat.zero_le _)

variable (q : M →ₗ[k] k)

def project : H →ₗ[k] Module.Dual k V where
  toFun f := q.comp f.val
  map_add' := by intros; ext; simp
  map_smul' := by intros; ext; simp

omit [FiniteDimensional k M] in
theorem projectedRank (full : AllValues H) (hq : ∃ z, q z ≠ 0) :
    finrank k (project H q).range = finrank k V := by
  have he : (project H q).range.dualCoannihilator = ⊥ := by
    apply eq_bot_iff.mpr
    intro x hx
    change x = 0
    by_contra hn
    obtain ⟨z,hz⟩ := hq
    obtain ⟨f,hf,rfl⟩ := full x hn z
    exact hz ((Submodule.mem_dualCoannihilator x).mp hx _ ⟨⟨f,hf⟩,rfl⟩)
  have e := Subspace.finrank_add_finrank_dualCoannihilator_eq (project H q).range
  rw [Submodule.finrank_eq_zero.mpr he, add_zero] at e
  exact e

omit [FiniteDimensional k M] in
theorem oneRow (full : AllValues H) (hq : ∃ z, q z ≠ 0) (m : ℕ) :
    (∃ fs : List (Test k V k), fs.length = m ∧
      (∀ f ∈ fs, f ∈ (project H q).range) ∧ Detect W fs) ↔ finrank k W ≤ m := by
  constructor
  · rintro ⟨fs,rfl,_,hd⟩
    have h := capacity W fs 1 hd (fun f _ =>
      (W.map f).finrank_le.trans (by simp))
    simpa using h
  · intro h
    have hsep : Separates (project H q).range := by
      intro x hx
      by_contra hn
      obtain ⟨z,hz⟩ := hq
      obtain ⟨f,hf,rfl⟩ := full x hn z
      exact hz (hx _ ⟨⟨f,hf⟩,rfl⟩)
    exact sufficient _ W hsep m ⟨by omega,fun _ _ => (Submodule.finrank_mono inf_le_left).trans h⟩

theorem zeroCount (full : AllValues H) (hq : ∃ z, q z ≠ 0) :
    Nat.card H = (Nat.card k) ^ finrank k V * Nat.card (project H q).ker := by
  have he := (project H q).finrank_range_add_finrank_ker
  rw [projectedRank H q full hq] at he
  rw [Module.natCard_eq_pow_finrank (K := k) (V := H),
    Module.natCard_eq_pow_finrank (K := k) (V := ↥(project H q).ker), ← pow_add, he]

theorem rankThreshold {r b : ℕ} (hcard : Nat.card k = 23)
    (full : AllValues H) (hq : ∃ z, q z ≠ 0)
    (hr : finrank k V = r) (pos : 0 < Nat.card (project H q).ker) :
    Nat.card H ≤ 23^b * Nat.card (project H q).ker ↔ r ≤ b := by
  rw [zeroCount H q full hq, hcard, hr, Nat.mul_le_mul_right_iff pos,
    Nat.pow_le_pow_iff_right (by decide : 1 < 23)]


omit [FiniteDimensional k M] in
theorem onto (full : AllValues H) (hq : ∃ z, q z ≠ 0) :
    Function.Surjective (project H q) := by
  apply LinearMap.range_eq_top.mp
  apply Submodule.eq_of_le_of_finrank_le le_top
  rw [finrank_top, Subspace.dual_finrank_eq, projectedRank H q full hq]

/-- Fix an arbitrary lift of the Frobenius on torsion. Its contribution
is an offset in the dual space, possibly nonzero. -/
theorem fiberCount (full : AllValues H) (hq : ∃ z, q z ≠ 0)
    (offset value : Module.Dual k V) :
    Nat.card H = (Nat.card k) ^ finrank k V *
      Nat.card {f : H // project H q f + offset = value} := by
  obtain ⟨u,hu⟩ := onto H q full hq (value - offset)
  let e : {f : H // project H q f + offset = value} ≃ ↥(project H q).ker :=
    { toFun := fun f => ⟨f.val - u, by
        rw [LinearMap.mem_ker, map_sub, hu, eq_sub_iff_add_eq.mpr f.property, sub_self]⟩
      invFun := fun g => ⟨g.val + u, by
        rw [map_add, show project H q g.val = 0 from g.property,
          zero_add, hu, sub_add_cancel]⟩
      left_inv := by intro f; ext1; exact sub_add_cancel _ _
      right_inv := by intro g; ext1; exact add_sub_cancel_right _ _ }
  rw [Nat.card_congr e]
  exact zeroCount H q full hq

omit [FiniteDimensional k V] [FiniteDimensional k M] in
/-- A separating stable family has all values when each nonzero vector
generates the output module under the algebra of permitted postcompositions. -/
theorem fromStable (sep : Separates H)
    (move : ∀ z : M, z ≠ 0 → ∀ y : M, ∃ g : M →ₗ[k] M,
      g z = y ∧ ∀ f ∈ H, g.comp f ∈ H) : AllValues H := by
  intro x hn y
  obtain ⟨f,hf,hx⟩ : ∃ f ∈ H, f x ≠ 0 := by
    by_contra! h
    exact hn (sep x h)
  obtain ⟨g,hg,h⟩ := move _ hx y
  exact ⟨g.comp f,h f hf,hg⟩

end EllipticRank.Halves
