import Mathlib.Data.Finset.Card
import Mathlib.Tactic.Push

namespace EllipticRank.Recurrence

abbrev Pool := Finset ℕ
abbrev Test := Pool → Prop
abbrev Code := Pool → ℕ → Bool
abbrev Family := ℕ → ℕ → Pool → Test → Prop

def clear (I : Pool) (f : Code) (x : Pool) : Prop :=
  ∀ i ∈ I, f x i = false

def cost (c : ℕ → ℕ) : ℕ → ℕ → ℕ
  | 0, w => c w
  | r+1, w => c w + cost c r (4*w)

def bits (w : ℕ) := w*(w-1)/2

def bound : ℕ → ℕ → ℕ
  | 0, _ => 1
  | m+1, w => cost (bound m) (bits w) w

def moves (G : Family) (m w : ℕ) (S : Pool) (Q : Test) (f : Code) : Prop :=
  ∀ x ⊆ S, Q x → ∃ R, G m (4*w) (S \ x) R ∧
    ∀ y ⊆ S \ x, R y → Q y ∧ Q (x ∪ y) ∧
      ∀ i, f (x ∪ y) i = xor (f x i) (f y i)

structure Rules (G : Family) : Prop where
  emptyLevel : ∀ {w S Q}, G 0 w S Q → ∀ x ⊆ S, Q x
  restrict : ∀ {m w S Q T}, G m w S Q → T ⊆ S → G m w T Q
  refine : ∀ {m w S T Q R x}, G m w S Q → x ⊆ S → Q x →
    G m w T R → S \ x ⊆ T →
    ∃ U, G m (4*w) (S \ x) U ∧
      ∀ y ⊆ S \ x, U y → Q y ∧ Q (x ∪ y) ∧ R y
  step : ∀ {m w S P}, G (m+1) w S P →
    ∃ Q f, G m w S Q ∧ moves G m w S Q f ∧
      ∀ x ⊆ S, Q x → clear (Finset.range (bits w)) f x → P x

def project (f : Code) (x : Pool) (p : ℕ) : Code :=
  fun y i => xor (f y i) (f y p && f x i)

theorem projection (a b c d t : Bool) :
    xor (xor a b) (xor c d && t) =
      xor (xor a (c && t)) (xor b (d && t)) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases t <;> decide

theorem projectedMoves {G : Family} (rules : Rules G)
    {m w S Q f x p R} (mv : moves G m w S Q f)
    (gr : G m (4*w) (S \ x) R)
    (lift : ∀ y ⊆ S \ x, R y → Q y) :
    moves G m (4*w) (S \ x) R (project f x p) := by
  intro a ha ra
  have sub : S \ x ⊆ S := Finset.sdiff_subset
  obtain ⟨D,gd,hd⟩ := mv a (ha.trans sub) (lift a ha ra)
  have hsub : (S \ x) \ a ⊆ S \ a := by
    intro i hi
    obtain ⟨hi,hn⟩ := Finset.mem_sdiff.mp hi
    exact Finset.mem_sdiff.mpr ⟨sub hi,hn⟩
  obtain ⟨U,gu,hu⟩ := rules.refine gr ha ra gd hsub
  refine ⟨U,gu,?_⟩
  intro b hb ub
  obtain ⟨rb,rab,db⟩ := hu b hb ub
  have add := (hd b (hb.trans hsub) db).2.2
  refine ⟨rb,rab,?_⟩
  intro i
  unfold project
  rw [add,add p,projection]

theorem recover {I : Pool} {f : Code} {x y : Pool} {p : ℕ}
    (hx : f x p = true) (hy : clear (I.erase p) (project f x p) y)
    (add : ∀ i, f (x ∪ y) i = xor (f x i) (f y i)) :
    clear I f y ∨ clear I f (x ∪ y) := by
  cases h : f y p with
  | false =>
    left
    intro i hi
    by_cases he : i=p
    · exact he.symm ▸ h
    simpa [project,h] using hy i (Finset.mem_erase.mpr ⟨he,hi⟩)
  | true =>
    right
    intro i hi
    rw [add]
    by_cases he : i=p
    · rw [he,hx,h]; rfl
    have hz := hy i (Finset.mem_erase.mpr ⟨he,hi⟩)
    unfold project at hz
    rw [h] at hz
    cases h1 : f x i <;> cases h2 : f y i <;> simp_all

def reaches (G : Family) (m : ℕ) : Prop :=
  ∀ {w S P}, G m w S P → bound m w ≤ S.card →
    ∃ x ⊆ S, x.Nonempty ∧ P x

theorem eliminate {G : Family} (rules : Rules G) {m : ℕ} (prev : reaches G m)
    (r : ℕ) {w S Q f} {I : Pool} (size : I.card=r)
    (gq : G m w S Q) (mv : moves G m w S Q f)
    (large : cost (bound m) r w ≤ S.card) :
    ∃ x ⊆ S, x.Nonempty ∧ Q x ∧ clear I f x := by
  induction r generalizing w S Q f I with
  | zero =>
    obtain ⟨x,hx,nx,qx⟩ := prev gq large
    rw [Finset.card_eq_zero.mp size]
    exact ⟨x,hx,nx,qx,by simp [clear]⟩
  | succ r ih =>
    rw [cost] at large
    obtain ⟨T,ht,tc⟩ := Finset.exists_subset_card_eq
      (show bound m w ≤ S.card by omega)
    obtain ⟨x,hx,nx,qx⟩ := prev (rules.restrict gq ht) tc.ge
    have xs := hx.trans ht
    by_cases done : clear I f x
    · exact ⟨x,xs,nx,qx,done⟩
    unfold clear at done
    push Not at done
    obtain ⟨p,hp,htrue⟩ := done
    obtain ⟨R,gr,hr⟩ := mv x xs qx
    have small : cost (bound m) r (4*w) ≤ (S \ x).card := by
      rw [Finset.card_sdiff_of_subset xs]
      have := Finset.card_le_card hx
      omega
    have sz : (I.erase p).card=r := by
      rw [Finset.card_erase_of_mem hp,size]; omega
    obtain ⟨y,hy,ny,ry,cy⟩ := ih sz gr
      (projectedMoves (p:=p) rules mv gr (fun z hz rz => (hr z hz rz).1)) small
    obtain ⟨qy,qxy,add⟩ := hr y hy ry
    have ys : y ⊆ S := hy.trans Finset.sdiff_subset
    rcases recover (I:=I) (by simpa using htrue) cy add with ok|ok
    · exact ⟨y,ys,ny,qy,ok⟩
    · exact ⟨x ∪ y,Finset.union_subset xs ys,nx.mono Finset.subset_union_left,qxy,ok⟩

theorem recurrence {G : Family} (rules : Rules G) (m : ℕ) : reaches G m := by
  induction m with
  | zero =>
    intro w S Q gq h
    obtain ⟨i,hi⟩ := Finset.card_pos.mp h
    have sub := Finset.singleton_subset_iff.mpr hi
    exact ⟨{i},sub,Finset.singleton_nonempty _,rules.emptyLevel gq _ sub⟩
  | succ m ih =>
    intro w S P gp large
    obtain ⟨Q,f,gq,mv,finish⟩ := rules.step gp
    obtain ⟨x,hx,nx,qx,cx⟩ := eliminate rules ih _ (Finset.card_range (bits w)) gq mv large
    exact ⟨x,hx,nx,finish x hx qx cx⟩

theorem plane : bound 1 2 = 2 ∧ bound 2 2 = 31 := by decide


def parity (a b c d : Bool) := xor (xor a b) (xor c d)

theorem cube (o a b c d e f g : Bool)
    (h : parity (xor o a) (xor b c) (xor d e) (xor f g) = false) :
    a=o ∨ b=o ∨ c=o ∨ d=o ∨ e=o ∨ f=o ∨ g=o := by
  by_contra bad
  push Not at bad
  obtain ⟨ha,hb,hc,hd,he,hf,hg⟩ := bad
  have opp (o x : Bool) (hx : x ≠ o) : x = !o := by
    cases x <;> cases o <;> first | rfl | exact (hx rfl).elim
  rw [opp o a ha, opp o b hb, opp o c hc, opp o d hd, opp o e he, opp o f hf, opp o g hg] at h
  cases o <;> contradiction

theorem sharpModel (a b c : Bool) :
    (a=false ∧ xor (xor b c) (b && c) = false) ↔
    (a=false ∧ b=false ∧ c=false) := by
  cases a <;> cases b <;> cases c <;> decide

end EllipticRank.Recurrence
