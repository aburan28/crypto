module

public import GraphInterval

/-! The largest possible difference at fixed edge and omission counts. -/
@[expose] public section
namespace GraphInterval
open Finset
noncomputable section
open scoped Classical
variable {V : Type} [DecidableEq V]
variable {G : Finset (V × V)} {k : ℕ} {S I : Finset V}

def spreadCap (m k : ℕ) := min k (min (2*m - k) (m - 1))

theorem size_le_cost (hi : Feasible G k I) : I.card ≤ k := by
  let F := (slots G).filter (fun i => owner i ∈ I)
  have incl : I ⊆ F.image owner := by
    intro x hx
    obtain ⟨i,hir,rfl⟩ := mem_image.mp (hi.1 hx)
    exact mem_image.mpr ⟨i,mem_filter.mpr ⟨hir,hx⟩,rfl⟩
  have hF : F.card ≤ k := (degree_sum G I).symm.trans_le hi.2.2
  exact (card_le_card incl).trans (card_image_le.trans hF)

theorem spread_le (simple : ∀ e ∈ G, e.1 ≠ e.2)
    (lo : IsLow G k S) (hi : IsHigh G k I) :
    I.card - alpha G S ≤ spreadCap G.card k := by
  have cost := size_le_cost hi.1
  have part : (I ∩ S).card ≤ alpha G S :=
    (best_spec G S).2.2 _ inter_subset_right (hi.1.2.1.sub inter_subset_left)
  have out : (I \ S).card ≤ 2*G.card-k := by
    have incl : I \ S ⊆ active G \ S := by
      intro v hv
      exact mem_sdiff.mpr ⟨hi.1.1 (mem_sdiff.mp hv).1,(mem_sdiff.mp hv).2⟩
    apply (card_le_card incl).trans
    rw [card_sdiff_of_subset lo.1,lo.2.1]
    unfold forced
    omega
  have pieces := card_sdiff_add_card_inter I S
  unfold spreadCap
  by_cases he : G.card = 0
  · omega
  obtain ⟨e,heG⟩ := card_pos.mp (Nat.pos_of_ne_zero he)
  have strict : I.card < (active G).card := by
    apply card_lt_card
    refine ⟨hi.1.1,?_⟩
    intro h
    exact hi.1.2.1 e heG (h (owners_mem heG).1) (h (owners_mem heG).2)
  by_cases hs : S.card = 0
  · have f := lo.2.1
    unfold forced at f
    omega
  obtain ⟨x,hx⟩ := card_pos.mp (Nat.pos_of_ne_zero hs)
  have single : Indep G {x} := by
    intro a ha ha₁ ha₂
    exact simple a ha ((mem_singleton.mp ha₁).trans (mem_singleton.mp ha₂).symm)
  have good := (best_spec G S).2.2 {x} (singleton_subset_iff.mpr hx) single
  rw [card_singleton] at good
  omega

-- Give every edge the orientation from the center out to its leaf.
def star (c : V) (L : Finset V) := L.image (fun v => (c,v))

theorem star_card (c : V) (L : Finset V) : (star c L).card = L.card :=
  card_image_of_injective _ (fun _ _ he => congrArg Prod.snd he)

theorem star_simple (c : V) (L : Finset V) (hc : c ∉ L) :
    ∀ e ∈ star c L, e.1 ≠ e.2 := by
  intro e he
  obtain ⟨x,hx,rfl⟩ := mem_image.mp he
  exact fun h => hc ((show c = x from h).symm ▸ hx)

theorem leaf_mem {c : V} {L : Finset V} {x : V} (hx : x ∈ L) :
    x ∈ active (star c L) :=
  (owners_mem (show (c,x) ∈ star c L from mem_image_of_mem (fun v => (c,v)) hx)).2

theorem star_active (c : V) {L : Finset V} (ne : L.Nonempty) :
    active (star c L) = insert c L := by
  apply Subset.antisymm
  · intro x hx
    obtain ⟨⟨e,b⟩,hm,rfl⟩ := mem_image.mp hx
    obtain ⟨y,hy,he⟩ := mem_image.mp (mem_product.mp hm).1
    change (c,y) = e at he
    subst e
    cases b
    · exact mem_insert_self _ _
    · exact mem_insert_of_mem hy
  · obtain ⟨x,hx⟩ := ne
    refine insert_subset (owners_mem (show (c,x) ∈ star c L from
      mem_image_of_mem (fun v => (c,v)) hx)).1 ?_
    exact fun _ hv => leaf_mem hv

theorem star_high (c : V) {L : Finset V} (hc : c ∉ L)
    (hi : IsHigh (star c L) k I) : min k L.card ≤ I.card := by
  obtain ⟨B,hB,card⟩ := exists_subset_card_eq (min_le_right k L.card)
  rw [← card]
  apply hi.2 B
  refine ⟨fun _ h => leaf_mem (hB h),?_,?_⟩
  · intro e he
    obtain ⟨x,hx,rfl⟩ := mem_image.mp he
    exact fun h => (hc (hB h)).elim
  · rw [degree_sum]
    let f := fun x : V => ((c,x),true)
    have sub : ((slots (star c L)).filter fun i => owner i ∈ B) ⊆ B.image f := by
      rintro ⟨e,b⟩ h
      obtain ⟨hs,ho⟩ := mem_filter.mp h
      obtain ⟨x,hx,he⟩ := mem_image.mp (mem_product.mp hs).1
      change (c,x) = e at he
      subst e
      cases b
      · exact (hc (hB ho)).elim
      · exact mem_image_of_mem f ho
    exact (card_le_card sub).trans (card_image_le.trans (card.trans_le (min_le_left _ _)))

theorem star_low (c : V) {L : Finset V} (hc : c ∉ L) (ne : L.Nonempty)
    (lo : IsLow (star c L) k S) :
    alpha (star c L) S ≤ max (min 1 S.card) (S.card - 1) := by
  have hs : S.card ≤ L.card + 1 := by
    have h := card_le_card lo.1
    rwa [star_active c ne,card_insert_of_notMem hc] at h
  by_cases hz : S.card = 0
  · have le := card_le_card (best_spec (star c L) S).1
    unfold alpha
    omega
  obtain ⟨T,ht,ct⟩ := exists_subset_card_eq (show S.card - 1 ≤ L.card by omega)
  have hn : c ∉ T := fun h => hc (ht h)
  have sub : insert c T ⊆ active (star c L) := by
    rw [star_active c ne]
    exact insert_subset_insert _ ht
  have num : (insert c T).card = forced (star c L) k := by
    rw [card_insert_of_notMem hn,ct,← lo.2.1]
    omega
  apply (lo.2.2 _ sub num).trans
  let B := best (star c L) (insert c T)
  have bs : B ⊆ insert c T := (best_spec _ _).1
  have bi : Indep (star c L) B := (best_spec _ _).2.1
  change B.card ≤ _
  by_cases h : c ∈ B
  · have sb : B ⊆ {c} := by
      intro x hx
      rcases mem_insert.mp (bs hx) with he|he
      · exact mem_singleton.mpr he
      · exact (bi (c,x) (mem_image_of_mem (fun v => (c,v)) (ht he)) h hx).elim
    have le := card_le_card sb
    rw [card_singleton] at le
    omega
  · have sb : B ⊆ T := by
      intro x hx
      exact (mem_insert.mp (bs hx)).resolve_left (fun he => h (he ▸ hx))
    have le := card_le_card sb
    omega

theorem star_sharp (c : V) {L : Finset V} (hc : c ∉ L)
    (lo : IsLow (star c L) k S) (hi : IsHigh (star c L) k I) :
    I.card - alpha (star c L) S = spreadCap L.card k := by
  have up := spread_le (star_simple c L hc) lo hi
  rw [star_card] at up
  apply le_antisymm up
  unfold spreadCap
  by_cases ne : L.Nonempty
  · have a := star_high c hc hi
    have b := star_low c hc ne lo
    have h := lo.2.1
    unfold forced at h
    rw [star_active c ne,card_insert_of_notMem hc,star_card] at h
    have pos := card_pos.mpr ne
    omega
  · have h : L.card = 0 := by simp [not_nonempty_iff_eq_empty.mp ne]
    omega

/-- The numerical bound applies to any two lists of the same length. -/
theorem difference_le (vertices : Finset V) (simple : ∀ e ∈ G, e.1 ≠ e.2)
    (hk : k ≤ 2*G.card) (R Q : Finset (Slot V)) (d e : ℕ)
    (hr : R ⊆ slots G) (hq : Q ⊆ slots G)
    (kr : (slots G \ R).card = k) (kq : (slots G \ Q).card = k)
    (dr : Threshold vertices G R d) (eq : Threshold vertices G Q e) :
    d - e ≤ spreadCap G.card k := by
  obtain ⟨A,B,lo,hi,_,h⟩ := interval vertices G k hk
  have a := (h d).mp ⟨R,hr,kr,dr⟩
  have b := (h e).mp ⟨Q,hq,kq,eq⟩
  have c := spread_le simple lo hi
  omega

/-- Two actual retained sets on a single star attain the bound. -/
theorem star_attains (vertices : Finset V) (c : V) (L : Finset V)
    (hc : c ∉ L) (hk : k ≤ 2*L.card) :
    ∃ R Q d e, R ⊆ slots (star c L) ∧ Q ⊆ slots (star c L) ∧
      (slots (star c L) \ R).card = k ∧ (slots (star c L) \ Q).card = k ∧
      Threshold vertices (star c L) R d ∧ Threshold vertices (star c L) Q e ∧
      d - e = spreadCap L.card k := by
  obtain ⟨A,B,lo,hi,ordered,h⟩ := interval vertices (star c L) k (by rwa [star_card])
  let b := base vertices (star c L)
  obtain ⟨R,hr,kr,dr⟩ := (h (b + B.card)).mpr
    ⟨Nat.add_le_add_left ordered _,le_rfl⟩
  obtain ⟨Q,hq,kq,eq⟩ := (h (b + alpha (star c L) A)).mpr
    ⟨le_rfl,Nat.add_le_add_left ordered _⟩
  refine ⟨R,Q,_,_,hr,hq,kr,kq,dr,eq,?_⟩
  have exactWidth := star_sharp c hc lo hi
  omega

#print axioms spread_le
#print axioms star_sharp
#print axioms difference_le
#print axioms star_attains
end
end GraphInterval
