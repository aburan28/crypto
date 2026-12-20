import Twist

namespace EllipticRank.Completion
open Twist
variable {I : Type}
abbrev Space (I : Type) := I → V
abbrev Pair (I : Type) := Space I → Space I → F

def inside (s : Finset I) (x : Space I) := ∀ i, i ∉ s → x i = 0

def regular (s : Finset I) (B : Pair I) :=
  ∀ x, inside s x → (∀ y, inside s y → B x y = 0) → x = 0

def shift (B : Pair I) (t : Finset I) : Pair I :=
  fun x y => B x y + ∑ i ∈ t, symp (x i) (y i)

theorem flip (x y : V) : symp x y = symp y x := by
  have h : ∀ a b c d : F, a*d-b*c = c*b-d*a := by decide
  exact h _ _ _ _

theorem parallel (x y : V) (hx : x ≠ 0) (hy : y ≠ 0) (h : symp x y = 0) : x = y := by
  have a : ∀ u v : V, u ≠ 0 → v ≠ 0 → symp u v = 0 → u = v := by decide
  exact a x y hx hy h

theorem extend [DecidableEq I] (s : Finset I) (i : I) (B : Pair I)
    (add : ∀ x y z, B (x+y) z = B x z + B y z)
    (sym : ∀ x y, B x y = B y x) (reg : regular s B) :
    regular (insert i s) B ∨
    regular (insert i s) (fun x y => B x y + symp (x i) (y i)) := by
  by_contra! h
  unfold regular at h
  push Not at h
  obtain ⟨⟨x,hx,rx,nx⟩,y,hy,ry,ny⟩ := h
  have lift (z : Space I) (hz : inside s z) : inside (insert i s) z :=
    fun j hj => hz j (fun p => hj (Finset.mem_insert_of_mem p))
  have shrink (z : Space I) (hz : inside (insert i s) z) (e : z i = 0) :
      inside s z := by
    intro j hj
    by_cases a : j = i
    · exact a.symm ▸ e
    · exact hz j (by simp [a,hj])
  have xi : x i ≠ 0 := fun e => nx (reg x (shrink x hx e) (fun z hz => rx z (lift z hz)))
  have yi : y i ≠ 0 := by
    intro e
    apply ny
    apply reg y (shrink y hy e)
    intro z hz
    simpa [e,symp] using ry z (lift z hz)
  have eq : y i = x i := by
    apply parallel _ _ yi xi
    simpa [sym y x,rx y hy] using ry x hx
  have old : inside s (x+y) := by
    apply shrink
    · intro j hj
      simp [hx j hj,hy j hj]
    · have a : ∀ u : V, u+u=0 := by decide
      rw [Pi.add_apply,eq,a]
  have zero : x+y = 0 := by
    apply reg _ old
    intro z hz
    have e : z i = 0 ∨ i ∈ s := or_iff_not_imp_right.mpr (hz i)
    rcases e with e|e
    · rw [add,rx _ (lift _ hz),zero_add]
      simpa [e,symp] using ry z (lift z hz)
    · exact (nx (reg x (by simpa [Finset.insert_eq_of_mem e] using hx)
        (fun w hw => rx _ (lift _ hw)))).elim
  have same : y = x := add_left_cancel (zero.trans (show x+x=0 by
    funext j
    exact (show ∀ u : V, u+u=0 by decide) (x j)).symm)
  apply xi
  apply nondegenerate
  intro v
  let z : Space I := fun j => if j=i then v else 0
  have hz : inside (insert i s) z := by
    intro j hj
    simp only [Finset.mem_insert,not_or] at hj
    simp [z,hj.1]
  have a := ry z hz
  rw [same,rx z hz,zero_add] at a
  simpa [z] using a

theorem choose [DecidableEq I] (B : Pair I)
    (add : ∀ x y z, B (x+y) z = B x z + B y z)
    (sym : ∀ x y, B x y = B y x) (s : Finset I) :
    ∃ t ⊆ s, regular s (shift B t) := by
  induction s using Finset.induction_on with
  | empty =>
    refine ⟨∅,Finset.Subset.refl _,?_⟩
    intro x hx _
    funext i
    exact hx i (by simp)
  | @insert i s hi ih =>
    obtain ⟨t,ht,reg⟩ := ih
    have a (x y z : Space I) : shift B t (x+y) z = shift B t x z + shift B t y z := by
      simp only [shift,add,Pi.add_apply,symp,Prod.fst_add,Prod.snd_add,add_mul,
        add_sub_add_comm,Finset.sum_add_distrib]
      abel
    have b (x y : Space I) : shift B t x y = shift B t y x := by
      unfold shift
      rw [sym x y]
      exact congrArg _ (Finset.sum_congr rfl fun j _ => flip _ _)
    rcases extend s i _ a b reg with r|r
    · exact ⟨t,ht.trans (Finset.subset_insert _ _),r⟩
    · refine ⟨insert i t,Finset.insert_subset_insert i ht,?_⟩
      have e : shift B (insert i t) = fun x y => shift B t x y + symp (x i) (y i) := by
        funext x y
        rw [shift,shift,Finset.sum_insert (fun h => hi (ht h))]
        abel
      rw [e]
      exact r

variable {G : Type} [Group G]

theorem word [DecidableEq I] (ev : Space I → G → V) (g : I → G)
    (γ : Space I → Space I → G → F)
    (mul : ∀ x a b, ev x (a*b) = ev x a + ev x b)
    (coord : ∀ x i, ev x (g i) = x i)
    (cup : ∀ x y a b, γ x y (a*b) = γ x y a + γ x y b + symp (ev x a) (ev y b))
    (t : Finset I) :
    ∃ z : G, (∀ χ : G → F, (∀ a b, χ (a*b) = χ a + χ b) → χ z = 0) ∧
      (∀ x, ev x z = 0) ∧ ∀ x y, γ x y z = ∑ i ∈ t, symp (x i) (y i) := by
  induction t using Finset.induction_on with
  | empty =>
    refine ⟨1,?_,?_,?_⟩
    · intro χ h
      have e := h 1 1
      simpa using e
    · intro x
      have e := mul x 1 1
      simpa using e
    · intro x y
      have e := mul x 1 1
      have a : ev x 1 = 0 := by simpa using e
      simpa [a,symp] using cup x y 1 1
  | @insert i t hi ih =>
    obtain ⟨z,hz,hv,hγ⟩ := ih
    refine ⟨g i ^ 2 * z,?_,?_,?_⟩
    · intro χ h
      rw [h,hz χ h,add_zero,sq,h]
      exact (show ∀ a : F, a+a=0 by decide) _
    · intro x
      rw [mul,hv,add_zero,sq,mul]
      exact (show ∀ a : V, a+a=0 by decide) _
    · intro x y
      rw [cup,square_value _ _ _ (cup x y),hγ,hv,coord,coord,Finset.sum_insert hi]
      simp [symp]

variable [Fintype I]

theorem complete [DecidableEq I] (B : Pair I)
    (add : ∀ x y z, B (x+y) z = B x z + B y z)
    (sym : ∀ x y, B x y = B y x)
    (ev : Space I → G → V) (g : I → G) (γ : Space I → Space I → G → F)
    (mul : ∀ x a b, ev x (a*b) = ev x a + ev x b)
    (coord : ∀ x i, ev x (g i) = x i)
    (cup : ∀ x y a b, γ x y (a*b) = γ x y a + γ x y b + symp (ev x a) (ev y b))
    (rank sel : ℕ → ℕ)
    (supply : ∀ z : G, (∀ χ : G → F, (∀ a b, χ (a*b) = χ a + χ b) → χ z = 0) →
      (∀ x, ev x z = 0) → ∀ N : ℕ, ∃ q > N, Nat.Prime q ∧ q % 8 = 1 ∧
      sel q = 2 * Fintype.card I ∧ ∃ C : Form (Space I),
        (∀ x y, C x y = B x y + γ x y z) ∧ rank q ≤ Module.finrank F (LinearMap.ker C))
    (N : ℕ) : ∃ q > N, Nat.Prime q ∧ q % 8 = 1 ∧
      sel q = 2 * Fintype.card I ∧ rank q = 0 := by
  obtain ⟨t,_,reg⟩ := choose B add sym Finset.univ
  obtain ⟨z,hz,hv,hγ⟩ := word ev g γ mul coord cup t
  obtain ⟨q,hq,prime,mod8,dim,C,res,bound⟩ := supply z hz hv N
  refine ⟨q,hq,prime,mod8,dim,?_⟩
  have ker : LinearMap.ker C = ⊥ := by
    apply eq_bot_iff.mpr
    intro x hx
    have h : C x = 0 := hx
    apply reg x (by intro i hi; simp at hi)
    intro y _
    rw [shift,← hγ,← res,h]
    rfl
  rw [ker,finrank_bot] at bound
  exact Nat.eq_zero_of_le_zero bound

-- Each of the possible shifts translates the same set of good elements.
theorem density [DecidableEq I] [Fintype G] (D : G → Pair I)
    (add : ∀ h x y z, D h (x+y) z = D h x z + D h y z)
    (sym : ∀ h x y, D h x y = D h y x)
    (trans : ∀ t : Finset I, ∃ z : G, ∀ h, D (z*h) = shift (D h) t) :
    Fintype.card G ≤ 2^Fintype.card I * Nat.card {h : G // regular Finset.univ (D h)} := by
  classical
  choose z hz using trans
  have ok (h : G) : ∃ t : Finset I, regular Finset.univ (D (z t*h)) := by
    obtain ⟨t,_,ht⟩ := choose (D h) (add h) (sym h) Finset.univ
    exact ⟨t,by rw [hz]; exact ht⟩
  choose t ht using ok
  let f : G → Finset I × {h : G // regular Finset.univ (D h)} :=
    fun h => (t h,⟨z (t h)*h,ht h⟩)
  have inj : Function.Injective f := by
    intro a b e
    have h : t a = t b := congrArg Prod.fst e
    have eq : z (t a)*a = z (t b)*b := congrArg (fun u => u.2.val) e
    rw [h] at eq
    exact mul_left_cancel eq
  simpa [Nat.card_eq_fintype_card,Fintype.card_prod,Fintype.card_finset] using
    Fintype.card_le_of_injective f inj

end EllipticRank.Completion
