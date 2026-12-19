import Mathlib.Algebra.Field.ZMod
import Mathlib.Data.Finset.Card
import Mathlib.Data.Fintype.Card
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Push
import Mathlib.Tactic.Positivity

namespace EllipticRank.TwoLevel

abbrev Bit := ZMod 2
variable {V : Type} [AddCommGroup V]

def diff (h : V) (f : V → Bit) (x : V) := f (x+h) - f x

def low : ℕ → (V → Bit) → Prop
  | 0, f => ∀ x, f x = 0
  | n+1, f => ∀ h, low n (diff h f)

theorem plus {n : ℕ} {f g : V → Bit} (a : low n f) (b : low n g) :
    low n (fun x => f x + g x) := by
  induction n generalizing f g with
  | zero => intro x; simp [a x, b x]
  | succ n ih =>
    intro h
    have e : diff h (fun x => f x + g x) = fun x => diff h f x + diff h g x := by
      funext x; simp only [diff]; ring
    rw [e]
    exact ih (a h) (b h)

theorem shift {n : ℕ} {f : V → Bit} (a : low n f) (h : V) :
    low n (fun x => f (x+h)) := by
  induction n generalizing f with
  | zero => exact fun x => a _
  | succ n ih =>
    intro u
    have e : diff u (fun x => f (x+h)) = fun x => diff u f (x+h) := by
      funext x; simp only [diff, add_right_comm x u h]
    rw [e]
    exact ih (a u)

theorem zeroLow (k : ℕ) : low k (fun _ : V => 0) := by
  induction k with
  | zero => exact fun _ => rfl
  | succ k ih => intro h; rw [show diff h (fun _ : V => 0) = fun _ => 0 by funext x; simp [diff]]; exact ih

theorem times {m n : ℕ} {f g : V → Bit} (a : low m f) (b : low n g) :
    low (m+n-1) (fun x => f x * g x) := by
  induction m generalizing f n g with
  | zero =>
    simpa [show f = fun _ => 0 from funext a] using (zeroLow (V:=V) (0+n-1))
  | succ m left =>
    induction n generalizing g with
    | zero =>
      simpa [show g = fun _ => 0 from funext b] using (zeroLow (V:=V) m)
    | succ n right =>
      rw [show m+1+(n+1)-1 = (m+n)+1 by omega]
      intro h
      have e : diff h (fun x => f x * g x) =
          fun x => diff h f x * g (x+h) + f x * diff h g x := by
        funext x; simp only [diff]; ring
      rw [e]
      apply plus
      · simpa only [show m+(n+1)-1=m+n by omega] using left (a h) (shift b h)
      · simpa only [show m+1+n-1=m+n by omega] using right (b h)

theorem supportBound [Fintype V] {n : ℕ} {f : V → Bit}
    (a : low (n+1) f) (nz : f 0 ≠ 0) (S : Finset V)
    (cover : ∀ x, f x ≠ 0 → x ∈ S) :
    Fintype.card V ≤ 2^n * S.card := by
  classical
  induction n generalizing f S with
  | zero =>
    simp only [pow_zero, one_mul]
    apply le_trans (Finset.card_univ (α:=V)).ge
    apply Finset.card_le_card
    intro x _
    apply cover
    have e := a x 0
    simp only [diff, zero_add, sub_eq_zero] at e
    exact e.symm ▸ nz
  | succ n ih =>
    by_cases all : ∀ x, f x ≠ 0
    · have h : (Finset.univ : Finset V) ⊆ S := fun x _ => cover x (all x)
      rw [← Finset.card_univ]
      exact le_trans (Finset.card_le_card h) (Nat.le_mul_of_pos_left _ (by positivity))
    push Not at all
    obtain ⟨h,hh⟩ := all
    have d : diff h f 0 ≠ 0 := by simp [diff, hh, nz]
    let T := S.image (fun x => x-h)
    have c : ∀ x, diff h f x ≠ 0 → x ∈ S ∪ T := by
      intro x dx
      by_cases hx : f x ≠ 0
      · exact Finset.mem_union_left _ (cover x hx)
      have hy : f (x+h) ≠ 0 := by
        intro eq
        exact dx (by simp [diff, eq, not_not.mp hx])
      exact Finset.mem_union_right _ (Finset.mem_image.mpr ⟨x+h,cover _ hy,add_sub_cancel_right _ _⟩)
    refine le_trans (ih (a h) d _ c) ?_
    rw [pow_succ, mul_assoc, two_mul S.card]
    exact Nat.mul_le_mul_left _ (le_trans (Finset.card_union_le _ _)
      (Nat.add_le_add_left Finset.card_image_le _))


def matched (q : V → Bit) : Prop :=
  ∀ h : V, ∃ (B : Type) (X Y : B → Prop) (p : V → B → B → Bit),
    (∀ x y, X x → Y y → low 2 (fun v => p v x y)) ∧
    (∀ v x x' y y', X x → X x' → Y y → Y y' → p v x y = p v x' y') ∧
    (∀ v, ∃ x y, X x ∧ Y y ∧ diff h q v = p v x y)

theorem fixedLift {q : V → Bit} (a : matched q) : low 3 q := by
  intro h
  obtain ⟨B,X,Y,p,aff,ind,lift⟩ := a h
  obtain ⟨x,y,hx,hy,_⟩ := lift 0
  have e : diff h q = fun v => p v x y := by
    funext v
    obtain ⟨u,w,hu,hw,eq⟩ := lift v
    exact eq.trans (ind v u x w y hu hx hw hy)
  rw [e]
  exact aff x y hx hy

def hit (q : V → Bit) (v : V) := q v + (1 - q 0)

theorem hitLow {q : V → Bit} (a : matched q) : low 3 (hit q) := by
  unfold hit
  apply plus (fixedLift a)
  intro h k l x
  simp [diff]

def score : List (V → Bit) → V → Bit
  | [], _ => 1
  | q :: qs, x => hit q x * score qs x

theorem scoreLow (qs : List (V → Bit)) (ok : ∀ q ∈ qs, matched q) :
    low (2*qs.length+1) (score qs) := by
  induction qs with
  | nil => intro h x; simp [diff,score]
  | cons q qs ih =>
    rw [List.length_cons, show 2*(qs.length+1)+1=3+(2*qs.length+1)-1 by omega]
    exact times (m:=3) (n:=2*qs.length+1) (hitLow (ok q (by simp))) (ih (fun u hu => ok u (by simp [hu])))

theorem scoreIff (qs : List (V → Bit)) (v : V) :
    score qs v ≠ 0 ↔ ∀ q ∈ qs, q v = q 0 := by
  have bit : ∀ a b : Bit, a + (1 - b) ≠ 0 ↔ a = b := by decide
  induction qs with
  | nil => simp [score]
  | cons q qs ih =>
    simp only [score, mul_ne_zero_iff, hit, bit, ih, List.forall_mem_cons]

theorem returns [Fintype V] (qs : List (V → Bit)) (ok : ∀ q ∈ qs, matched q)
    (S : Finset V) (cover : ∀ v, (∀ q ∈ qs, q v = q 0) → v ∈ S) :
    Fintype.card V ≤ 2^(2*qs.length) * S.card :=
  supportBound (scoreLow qs ok) ((scoreIff qs 0).mpr (by simp)) S
    (fun v hv => cover v ((scoreIff qs v).mp hv))


structure Comparison (q : V → Bit) (h : V) where
  A : Type
  B : Type
  [ga : AddCommGroup A]
  [gb : AddCommGroup B]
  norm : B →+ A
  diag : A → B
  ker : ∀ b, norm b = 0 → ∃ a, b = diag a
  x : A
  y : A
  base : A → A → Bit
  radicalX : ∀ a, base a x = 0
  radicalY : ∀ a, base a y = 0
  p : V → B → B → Bit
  symmetric : ∀ v b c, p v b c = p v c b
  sub : ∀ v b c d, p v (b-c) d = p v b d - p v c d
  adjoint : ∀ v a b, p v (diag a) b = base a (norm b)
  affine : ∀ b c, low 2 (fun v => p v b c)
  lifts : ∀ v, ∃ b c, norm b = x ∧ norm c = y ∧ diff h q v = p v b c

attribute [instance] Comparison.ga Comparison.gb

theorem normMatched {q : V → Bit} (data : ∀ h, Nonempty (Comparison q h)) :
    matched q := by
  intro h
  obtain ⟨D⟩ := data h
  refine ⟨D.B,fun b => D.norm b = D.x,fun c => D.norm c = D.y,D.p,
    fun b c _ _ => D.affine b c,?_,D.lifts⟩
  intro v b b' c c' hb hb' hc hc'
  have same (r s t : D.B) (eq : D.norm r = D.norm s)
      (rad : ∀ a, D.base a (D.norm t) = 0) : D.p v r t = D.p v s t := by
    obtain ⟨a,ha⟩ := D.ker (r-s) (by rw [map_sub,eq,sub_self])
    apply sub_eq_zero.mp
    rw [← D.sub, ha, D.adjoint, rad]
  calc
    D.p v b c = D.p v b' c := same _ _ _ (hb.trans hb'.symm) (by rw [hc]; exact D.radicalY)
    _ = D.p v c b' := D.symmetric _ _ _
    _ = D.p v c' b' := same _ _ _ (hc.trans hc'.symm) (by rw [hb']; exact D.radicalX)
    _ = D.p v b' c' := D.symmetric _ _ _

theorem normReturns [Fintype V] (qs : List (V → Bit))
    (data : ∀ q ∈ qs, ∀ h, Nonempty (Comparison q h))
    (S : Finset V) (cover : ∀ v, (∀ q ∈ qs, q v = q 0) → v ∈ S) :
    Fintype.card V ≤ 2^(2*qs.length) * S.card :=
  returns qs (fun q hq => normMatched (data q hq)) S cover

end EllipticRank.TwoLevel
