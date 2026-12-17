module

public import Mathlib.Data.Finset.Max
public import Mathlib.Data.Finset.Powerset
public import Mathlib.Data.Finset.Prod
public import Mathlib.Algebra.BigOperators.Group.Finset.Basic

/-! Attainable first zero degrees of the squarefree monomial model.
Every edge is stored with one ordering of its two endpoints. We need
neither a global vertex ordering nor a nonempty graph. -/
@[expose] public section
namespace GraphInterval
open Finset
noncomputable section
open scoped Classical

variable {V : Type} [DecidableEq V]
abbrev Slot (V : Type) := (V × V) × Bool

def owner (i : Slot V) : V := if i.2 then i.1.2 else i.1.1
def slots (G : Finset (V × V)) : Finset (Slot V) := G ×ˢ {false, true}
def active (G : Finset (V × V)) := (slots G).image owner

omit [DecidableEq V] in
theorem slots_card (G : Finset (V × V)) : (slots G).card = 2 * G.card := by
  simp [slots, Nat.mul_comm]

def Indep (G : Finset (V × V)) (S : Finset V) : Prop :=
  ∀ e ∈ G, e.1 ∈ S → e.2 ∉ S

variable {G : Finset (V × V)} {I S : Finset V}

omit [DecidableEq V] in
theorem Indep.sub (h : Indep G I) (hs : S ⊆ I) : Indep G S :=
  fun e he hi hj => h e he (hs hi) (hs hj)

omit [DecidableEq V] in
theorem has_best (G : Finset (V × V)) (S : Finset V) :
    ∃ I : Finset V, I ⊆ S ∧ Indep G I ∧
      ∀ J ⊆ S, Indep G J → J.card ≤ I.card := by
  let F := S.powerset.filter (Indep G)
  have ne : F.Nonempty := ⟨∅, by simp [F, Indep]⟩
  obtain ⟨I, hi, hm⟩ := exists_max_image F Finset.card ne
  obtain ⟨hs, hp⟩ := mem_filter.mp hi
  exact ⟨I, mem_powerset.mp hs, hp,
    fun J hj h => hm J (mem_filter.mpr ⟨mem_powerset.mpr hj,h⟩)⟩

def best (G : Finset (V × V)) (S : Finset V) := (has_best G S).choose
def alpha (G : Finset (V × V)) (S : Finset V) := (best G S).card

omit [DecidableEq V] in
theorem best_spec (G : Finset (V × V)) (S : Finset V) :
    best G S ⊆ S ∧ Indep G (best G S) ∧
      ∀ J ⊆ S, Indep G J → J.card ≤ alpha G S :=
  (has_best G S).choose_spec

omit [DecidableEq V] in
theorem alpha_mono (G : Finset (V × V)) (hs : I ⊆ S) : alpha G I ≤ alpha G S :=
  (best_spec G S).2.2 _ (Subset.trans (best_spec G I).1 hs) (best_spec G I).2.1

-- R contains the retained incidences. Vertices outside the active set
-- are counted separately, even when there are no edges.
def uncovered (G : Finset (V × V)) (R : Finset (Slot V)) :=
  active G \ R.image owner
def score (G : Finset (V × V)) (R : Finset (Slot V)) :=
  alpha G (uncovered G R)
def base (vertices : Finset V) (G : Finset (V × V)) :=
  1 + G.card + (vertices \ active G).card

-- A surviving squarefree monomial chooses vertex variables I and
-- edge variables J. The remaining forbidden pairs are exactly these.
def Survives (vertices : Finset V) (G : Finset (V × V))
    (R : Finset (Slot V)) (I : Finset V) (J : Finset (V × V)) : Prop :=
  I ⊆ vertices ∪ active G ∧ J ⊆ G ∧ Indep G I ∧
    ∀ i ∈ R, owner i ∈ I → i.1 ∉ J

def Threshold (vertices : Finset V) (G : Finset (V × V))
    (R : Finset (Slot V)) (d : ℕ) : Prop :=
  (∃ I J, Survives vertices G R I J ∧ 1 + I.card + J.card = d) ∧
    ∀ I J, Survives vertices G R I J → 1 + I.card + J.card ≤ d

theorem owners_mem {e : V × V} (he : e ∈ G) : e.1 ∈ active G ∧ e.2 ∈ active G := by
  exact ⟨mem_image.mpr ⟨(e,false),by simp [slots, he],rfl⟩,
    mem_image.mpr ⟨(e,true),by simp [slots, he],rfl⟩⟩

variable {R Q : Finset (Slot V)} {vertices : Finset V} {J : Finset (V × V)}

theorem degree_le (hr : R ⊆ slots G) (h : Survives vertices G R I J) :
    1 + I.card + J.card ≤ base vertices G + score G R := by
  obtain ⟨hv, hj, hi, avoid⟩ := h
  let M := R.filter (fun i => owner i ∈ I)
  have mem : ∀ i ∈ M, i.1 ∈ G := fun i hh =>
    (mem_product.mp (hr (mem_filter.mp hh).1)).1
  have missing : M.card ≤ (G \ J).card := by
    apply card_le_card_of_injOn Prod.fst
    · intro i hh
      exact mem_sdiff.mpr ⟨mem i hh, avoid i (mem_filter.mp hh).1 (mem_filter.mp hh).2⟩
    · rintro ⟨e,b⟩ hb ⟨e',c⟩ hc hEq
      change e = e' at hEq
      subst e'
      have he := mem (e,b) hb
      have hu := (mem_filter.mp hb).2
      have hw := (mem_filter.mp hc).2
      cases b <;> cases c
      · rfl
      · exact (hi e he hu hw).elim
      · exact (hi e he hw hu).elim
      · rfl
  let A := vertices \ active G
  let B := I ∩ uncovered G R
  have cover : I ⊆ (A ∪ B) ∪ M.image owner := by
    intro x hx
    by_cases ha : x ∈ active G
    · by_cases ho : x ∈ R.image owner
      · obtain ⟨i,hir,rfl⟩ := mem_image.mp ho
        exact mem_union_right _ (mem_image.mpr ⟨i,mem_filter.mpr ⟨hir,hx⟩,rfl⟩)
      · exact mem_union_left _ (mem_union_right _ (mem_inter.mpr ⟨hx,mem_sdiff.mpr ⟨ha,ho⟩⟩))
    · exact mem_union_left _ (mem_union_left _
        (mem_sdiff.mpr ⟨(mem_union.mp (hv hx)).resolve_right ha, ha⟩))
  have a := (card_le_card cover).trans (card_union_le (A ∪ B) (M.image owner))
  have b := card_union_le A B
  have c : (M.image owner).card ≤ M.card := card_image_le
  have d : B.card ≤ score G R := (best_spec G (uncovered G R)).2.2 B
    (inter_subset_right) (hi.sub inter_subset_left)
  have e := card_sdiff_add_card_eq_card hj
  change 1 + I.card + J.card ≤ 1 + G.card + A.card + score G R
  omega

theorem threshold_iff (hr : R ⊆ slots G) (d : ℕ) :
    Threshold vertices G R d ↔ d = base vertices G + score G R := by
  let A := vertices \ active G
  let B := best G (uncovered G R)
  have hb : B ⊆ uncovered G R := (best_spec G _).1
  have ha : B ⊆ active G := Subset.trans hb sdiff_subset
  have dis : Disjoint A B := disjoint_left.mpr (fun _ h h' => (mem_sdiff.mp h).2 (ha h'))
  have chosen : Survives vertices G R (A ∪ B) G := by
    refine ⟨union_subset_union sdiff_subset ha, Subset.rfl, ?_, ?_⟩
    · intro e he x y
      have o := owners_mem he
      have x' := (mem_union.mp x).resolve_left (fun h => (mem_sdiff.mp h).2 o.1)
      have y' := (mem_union.mp y).resolve_left (fun h => (mem_sdiff.mp h).2 o.2)
      exact (best_spec G _).2.1 e he x' y'
    · intro i hi h _
      rcases mem_union.mp h with h|h
      · exact (mem_sdiff.mp h).2 (mem_image_of_mem owner (hr hi))
      · exact (mem_sdiff.mp (hb h)).2 (mem_image_of_mem owner hi)
  have eq : 1 + (A ∪ B).card + G.card = base vertices G + score G R := by
    rw [card_union_of_disjoint dis]
    change 1 + (A.card+B.card) + G.card = 1 + G.card + A.card + B.card
    omega
  constructor
  · rintro ⟨⟨I,J,h,rfl⟩,ub⟩
    exact le_antisymm (degree_le hr h) (eq.symm.trans_le (ub _ _ chosen))
  · rintro rfl
    exact ⟨⟨_,_,chosen,eq⟩,fun _ _ h => degree_le hr h⟩

-- Retain one incidence per requested vertex. Extensions to a quota
-- may cover more vertices, which can only decrease the score.
theorem cover (hs : S ⊆ active G) :
    ∃ R ⊆ slots G, R.card ≤ S.card ∧ S ⊆ R.image owner := by
  induction S using Finset.induction_on with
  | empty => exact ⟨∅,empty_subset _,by simp,empty_subset _⟩
  | @insert x S hx ih =>
    obtain ⟨i,hi,rfl⟩ := mem_image.mp (hs (mem_insert_self x S))
    obtain ⟨R,hr,hc,ho⟩ := ih (fun _ hm => hs (mem_insert_of_mem hm))
    refine ⟨insert i R, insert_subset hi hr, ?_, ?_⟩
    · rw [card_insert_of_notMem hx]
      exact (card_insert_le i R).trans (Nat.add_le_add_right hc 1)
    · rw [image_insert]
      exact insert_subset_insert _ ho

def forced (G : Finset (V × V)) (k : ℕ) :=
  (active G).card - (2*G.card - k)
def degree (G : Finset (V × V)) (x : V) :=
  ((slots G).filter (fun i => owner i = x)).card

def IsLow (G : Finset (V × V)) (k : ℕ) (S : Finset V) : Prop :=
  S ⊆ active G ∧ S.card = forced G k ∧
    ∀ T ⊆ active G, T.card = forced G k → alpha G S ≤ alpha G T

def Feasible (G : Finset (V × V)) (k : ℕ) (I : Finset V) : Prop :=
  I ⊆ active G ∧ Indep G I ∧ (∑ x ∈ I, degree G x) ≤ k

def IsHigh (G : Finset (V × V)) (k : ℕ) (I : Finset V) : Prop :=
  Feasible G k I ∧ ∀ J, Feasible G k J → J.card ≤ I.card

variable {k : ℕ}

theorem extrema (G : Finset (V × V)) (k : ℕ) :
    (∃ S, IsLow G k S) ∧ (∃ I, IsHigh G k I) := by
  constructor
  · let F := (active G).powersetCard (forced G k)
    obtain ⟨T,ht,ct⟩ := exists_subset_card_eq (show forced G k ≤ (active G).card from Nat.sub_le _ _)
    obtain ⟨S,hs,hm⟩ := exists_min_image F (alpha G) ⟨T, mem_powersetCard.mpr ⟨ht,ct⟩⟩
    exact ⟨S,(mem_powersetCard.mp hs).1,(mem_powersetCard.mp hs).2,
      fun _ sub eq => hm _ (mem_powersetCard.mpr ⟨sub,eq⟩)⟩
  · let F := (active G).powerset.filter (Feasible G k)
    have ne : F.Nonempty := ⟨∅, by simp [F, Feasible, Indep]⟩
    obtain ⟨I,hi,hm⟩ := exists_max_image F Finset.card ne
    exact ⟨I,(mem_filter.mp hi).2,fun J hj => hm J (mem_filter.mpr ⟨mem_powerset.mpr hj.1,hj⟩)⟩

def Retained (G : Finset (V × V)) (k : ℕ) (R : Finset (Slot V)) : Prop :=
  R ⊆ slots G ∧ R.card = 2*G.card - k

theorem lower (lo : IsLow G k S) (r : Retained G k R) :
    alpha G S ≤ score G R := by
  have h : R.image owner ⊆ active G := image_subset_image r.1
  have u : forced G k ≤ (uncovered G R).card := by
    unfold uncovered forced
    rw [card_sdiff_of_subset h, ← r.2]
    exact Nat.sub_le_sub_left card_image_le _
  obtain ⟨T,sub,ct⟩ := exists_subset_card_eq u
  exact (lo.2.2 T (Subset.trans sub sdiff_subset) ct).trans (alpha_mono G sub)

theorem minimize (lo : IsLow G k S) :
    ∃ R, Retained G k R ∧ score G R ≤ alpha G S := by
  obtain ⟨R,hr,cr,cov⟩ := cover (show active G \ S ⊆ active G from sdiff_subset)
  have bound : (active G \ S).card ≤ 2*G.card - k := by
    rw [card_sdiff_of_subset lo.1, lo.2.1]
    unfold forced
    omega
  obtain ⟨T,rt,ht,ct⟩ := exists_subsuperset_card_eq hr (cr.trans bound)
    (by rw [slots_card]; exact Nat.sub_le _ _)
  refine ⟨T,⟨ht,ct⟩,alpha_mono G ?_⟩
  intro x hx
  by_contra hn
  have covered := cov (mem_sdiff.mpr ⟨(mem_sdiff.mp hx).1,hn⟩)
  exact (mem_sdiff.mp hx).2 (image_subset_image rt covered)

theorem degree_sum (G : Finset (V × V)) (I : Finset V) :
    (∑ x ∈ I, degree G x) = ((slots G).filter fun i => owner i ∈ I).card :=
  sum_card_fiberwise_eq_card_filter (slots G) I owner

theorem upper (hi : IsHigh G k I) (r : Retained G k R) : score G R ≤ I.card := by
  let B := best G (uncovered G R)
  have hb : B ⊆ uncovered G R := (best_spec G _).1
  apply hi.2 B
  refine ⟨Subset.trans hb sdiff_subset, (best_spec G _).2.1, ?_⟩
  rw [degree_sum]
  have sub : ((slots G).filter fun i => owner i ∈ B) ⊆ slots G \ R := by
    intro i h
    obtain ⟨hslot,hb'⟩ := mem_filter.mp h
    exact mem_sdiff.mpr ⟨hslot, fun hir =>
      (mem_sdiff.mp (hb hb')).2 (mem_image_of_mem owner hir)⟩
  apply (card_le_card sub).trans
  rw [card_sdiff_of_subset r.1, slots_card, r.2]
  omega

theorem maximize (hi : IsHigh G k I) :
    ∃ R, Retained G k R ∧ I.card ≤ score G R := by
  let T := (slots G).filter (fun i => owner i ∈ I)
  have hT : T ⊆ slots G := filter_subset _ _
  have ht : T.card ≤ k := (degree_sum G I).symm.trans_le hi.1.2.2
  have bound : 2*G.card - k ≤ (slots G \ T).card := by
    rw [card_sdiff_of_subset hT, slots_card]
    omega
  obtain ⟨R,hr,cr⟩ := exists_subset_card_eq bound
  refine ⟨R,⟨Subset.trans hr sdiff_subset,cr⟩,
    (best_spec G (uncovered G R)).2.2 I ?_ hi.1.2.1⟩
  intro x hx
  refine mem_sdiff.mpr ⟨hi.1.1 hx, ?_⟩
  intro h
  obtain ⟨i,hir,rfl⟩ := mem_image.mp h
  obtain ⟨hi',hn⟩ := mem_sdiff.mp (hr hir)
  exact hn (mem_filter.mpr ⟨hi',hx⟩)

-- Restoring one retained slot and deleting another can increase
-- the score by at most one. Remove the lost owner from an optimal set.
theorem step_bound (G : Finset (V × V)) (R : Finset (Slot V)) (x y : Slot V) :
    score G (insert y (R.erase x)) ≤ score G R + 1 := by
  let T := insert y (R.erase x)
  let B := best G (uncovered G T)
  have h : B ⊆ uncovered G T := (best_spec G _).1
  have sub : B.erase (owner x) ⊆ uncovered G R := by
    intro v hv
    obtain ⟨hn,hb⟩ := mem_erase.mp hv
    obtain ⟨ha,ho⟩ := mem_sdiff.mp (h hb)
    refine mem_sdiff.mpr ⟨ha, ?_⟩
    intro hr
    obtain ⟨i,hir,rfl⟩ := mem_image.mp hr
    have ne : i ≠ x := fun eq => hn (congrArg owner eq)
    exact ho (mem_image_of_mem owner (mem_insert_of_mem (mem_erase.mpr ⟨ne,hir⟩)))
  have le := (best_spec G (uncovered G R)).2.2 _ sub
    ((best_spec G (uncovered G T)).2.1.sub (erase_subset _ _))
  have hsize : B.card ≤ (B.erase (owner x)).card + 1 := by
    by_cases hx : owner x ∈ B
    · rw [card_erase_of_mem hx]; omega
    · rw [erase_eq_of_notMem hx]; omega
  exact hsize.trans (Nat.add_le_add_right le 1)

-- Each swap strictly reduces the number of retained slots outside Q.
theorem no_gaps {R : Finset (Slot V)} (r : Retained G k R) (q : Retained G k Q) (d : ℕ)
    (left : score G R ≤ d) (right : d ≤ score G Q) :
    ∃ T, Retained G k T ∧ score G T = d := by
  by_cases hit : score G R = d
  · exact ⟨R,r,hit⟩
  have ne : R ≠ Q := by
    intro eq
    rw [← eq] at right
    exact hit (le_antisymm left right)
  have ce : R.card = Q.card := r.2.trans q.2.symm
  obtain ⟨x,hx,nx⟩ := Finset.not_subset.mp
    (show ¬ R ⊆ Q from fun h => ne (eq_of_subset_of_card_le h ce.ge))
  obtain ⟨y,hy,ny⟩ := Finset.not_subset.mp
    (show ¬ Q ⊆ R from fun h => ne (eq_of_subset_of_card_le h ce.le).symm)
  let T := insert y (R.erase x)
  have tr : Retained G k T := by
    refine ⟨insert_subset (q.1 hy) (Subset.trans (erase_subset _ _) r.1), ?_⟩
    have ny' : y ∉ R.erase x := fun h => ny (mem_erase.mp h).2
    have pos := card_pos.mpr (show R.Nonempty from ⟨x,hx⟩)
    unfold T
    rw [card_insert_of_notMem ny', card_erase_of_mem hx, ← r.2]
    omega
  have smaller : (T \ Q).card < (R \ Q).card := by
    apply card_lt_card
    constructor
    · intro z hz
      obtain ⟨hzt,hzq⟩ := mem_sdiff.mp hz
      have hz' := (mem_insert.mp hzt).resolve_left (fun h => hzq (h.symm ▸ hy))
      exact mem_sdiff.mpr ⟨(mem_erase.mp hz').2,hzq⟩
    · intro sub
      have h := (mem_sdiff.mp (sub (mem_sdiff.mpr ⟨hx,nx⟩))).1
      rcases mem_insert.mp h with e|h'
      · exact ny (e ▸ hx)
      · exact (mem_erase.mp h').1 rfl
  have small : score G T ≤ d := (step_bound G R x y).trans (by omega)
  exact no_gaps tr q d small right
termination_by (R \ Q).card
decreasing_by exact smaller

/-- A graph with vertices given by the union of the supplied vertex set
and all edge endpoints. R records the complementary (retained) slots. -/
theorem attainable (vertices : Finset V) (hk : k ≤ 2*G.card)
    (lo : IsLow G k S) (hi : IsHigh G k I) (d : ℕ) :
    (∃ R, R ⊆ slots G ∧ (slots G \ R).card = k ∧ Threshold vertices G R d) ↔
      base vertices G + alpha G S ≤ d ∧ d ≤ base vertices G + I.card := by
  constructor
  · rintro ⟨R,hr,omitted,h⟩
    rw [card_sdiff_of_subset hr,slots_card] at omitted
    have le := card_le_card hr
    rw [slots_card] at le
    have r : Retained G k R := ⟨hr,by omega⟩
    rw [(threshold_iff hr d).mp h]
    exact ⟨Nat.add_le_add_left (lower lo r) _,Nat.add_le_add_left (upper hi r) _⟩
  · rintro ⟨hlo,hhi⟩
    obtain ⟨R,hr,lb⟩ := minimize lo
    obtain ⟨Q,hq,ub⟩ := maximize hi
    obtain ⟨T,ht,eq⟩ := no_gaps hr hq (d - base vertices G) (by omega) (by omega)
    refine ⟨T,ht.1,?_,(threshold_iff ht.1 d).mpr (by omega)⟩
    rw [card_sdiff_of_subset ht.1,slots_card,ht.2]
    omega

/-- The endpoints exist, and the full interval statement requires no
hypothesis on endpoint witnesses or the presence of any edges. -/
theorem interval (vertices : Finset V) (G : Finset (V × V))
    (k : ℕ) (hk : k ≤ 2*G.card) :
    ∃ S I, IsLow G k S ∧ IsHigh G k I ∧ alpha G S ≤ I.card ∧
      ∀ d, (∃ R, R ⊆ slots G ∧ (slots G \ R).card = k ∧ Threshold vertices G R d) ↔
        base vertices G + alpha G S ≤ d ∧ d ≤ base vertices G + I.card := by
  obtain ⟨⟨S,lo⟩,⟨I,hi⟩⟩ := extrema G k
  obtain ⟨R,hr,_⟩ := minimize lo
  exact ⟨S,I,lo,hi,(lower lo hr).trans (upper hi hr),attainable vertices hk lo hi⟩

#print axioms threshold_iff
#print axioms extrema
#print axioms no_gaps
#print axioms attainable
#print axioms interval
end
end GraphInterval
