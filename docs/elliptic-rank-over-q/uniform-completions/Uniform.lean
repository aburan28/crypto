import Completion
import Mean

namespace EllipticRank.Uniform
open Twist Completion
variable {A X W : Type}

def bit (p : Prop) [Decidable p] : ℤ := if p then 1 else 0

theorem cover [AddCommGroup A] (f g : A → V)
    (hf : ∀ a b, f (a+b) = f a + f b) (hg : ∀ a b, g (a+b) = g a + g b)
    (u : A) (hu : symp (f u) (g u) = 1) :
    ∃ v : A, ∀ a : A, let p := fun b => symp (f b) (g b) = 1; p a ∨ p (a+u) ∨ p (a+v) ∨ p (a+v+u) := by
  let L := fun a => symp (f a) (g u) + symp (f u) (g a)
  have sum (a b : A) : L (a+b) = L a + L b := by
    simp only [L,hf,hg,symp,Prod.fst_add,Prod.snd_add]
    ring
  have step (a : A) (h : L a = 0) :
      symp (f a) (g a) = 1 ∨ symp (f (a+u)) (g (a+u)) = 1 := by
    have e : symp (f (a+u)) (g (a+u)) = symp (f a) (g a) + L a + symp (f u) (g u) := by
      simp only [L,hf,hg,symp,Prod.fst_add,Prod.snd_add]
      ring
    rw [e,h,hu,add_zero]
    exact (show ∀ b : F, b = 1 ∨ b+1 = 1 by decide) _
  by_cases h : ∃ v, L v = 1
  · obtain ⟨v,hv⟩ := h
    refine ⟨v, fun a => ?_⟩
    rcases binary (L a) with ha|ha
    · exact (step a ha).imp_right Or.inl
    · exact Or.inr (Or.inr (step (a+v) (by rw [sum,ha,hv]; decide)))
  · exact ⟨0, fun a => (step a ((binary _).resolve_right fun e => h ⟨a,e⟩)).imp_right Or.inl⟩

def rad (B : W → W → F) (x : W) := ∀ y, B x y = 0
def good [Zero W] (B : W → W → F) := ∀ x, rad B x → x = 0

def visible [AddCommGroup W] (E : A → W → V) (B : W → W → F) :=
  ∃ x y, rad B x ∧ rad B y ∧ (∀ z, rad B z → z = 0 ∨ z = x ∨ z = y ∨ z = x+y) ∧
    ∃ u, symp (E u x) (E u y) = 1

theorem removePair [AddCommGroup W] (B C : W → W → F) (e : W → V)
    (he : ∀ x y, e (x+y) = e x + e y) (sym : ∀ x y, B x y = B y x)
    (change : ∀ x y, C x y = B x y + symp (e x) (e y))
    (x y : W) (hx : rad B x) (hy : rad B y)
    (all : ∀ z, rad B z → z = 0 ∨ z = x ∨ z = y ∨ z = x+y)
    (hit : symp (e x) (e y) = 1) : good C := by
  intro z hz
  have left : symp (e z) (e x) = 0 := by simpa [change,sym z x,hx z] using hz x
  have right : symp (e z) (e y) = 0 := by simpa [change,sym z y,hy z] using hz y
  have a : e z = 0 := by
    by_contra ne
    have nx : e x ≠ 0 := by intro h; simp [h,symp] at hit
    have ny : e y ≠ 0 := by intro h; simp [h,symp] at hit
    rw [← parallel _ _ ne nx left,← parallel _ _ ne ny right] at hit
    simp [symp,mul_comm] at hit
  have b : rad B z := by intro w; simpa [change,a,symp] using hz w
  rcases all z b with h|rfl|rfl|rfl
  · exact h
  · simp [a,symp] at hit
  · simp [a,symp] at hit
  · rw [he] at a
    have eq : e x = e y := add_right_cancel (a.trans
      ((show ∀ v : V, v+v=0 by decide) (e y)).symm)
    simp [eq,symp,mul_comm] at hit

open scoped Classical in
theorem count [Fintype A] [Nonempty A] [AddCommGroup A] [Fintype X] [AddCommGroup W]
    (D : X → W → W → F) (E : A → W → V) (T : A → X ≃ X)
    (sym : ∀ h x y, D h x y = D h y x)
    (ea : ∀ a b x, E (a+b) x = E a x + E b x)
    (ew : ∀ a x y, E a (x+y) = E a x + E a y)
    (change : ∀ a h x y, D (T a h) x y = D h x y + symp (E a x) (E a y)) :
    (∑ h, bit (visible E (D h))) ≤ 4 * ∑ h, bit (good (D h)) := by
  let ok := fun h => bit (good (D h))
  have pos (h : X) : 0 ≤ ok h := by unfold ok bit; split <;> decide
  have row (h : X) : (Fintype.card A : ℤ) * bit (visible E (D h)) ≤
      4 * ∑ a, ok (T a h) := by
    by_cases b : visible E (D h)
    · simp only [bit,b,ite_true,mul_one]
      obtain ⟨x,y,hx,hy,all,u,hu⟩ := b
      obtain ⟨v,hv⟩ := cover (fun a => E a x) (fun a => E a y)
        (fun a b => ea a b x) (fun a b => ea a b y) u hu
      let f := fun a => ok (T a h)
      have one (a) (hit : symp (E a x) (E a y) = 1) : f a = 1 := by
        have r := removePair _ _ _ (ew a) (sym h) (change a h) x y hx hy all hit
        simp [f,ok,bit,r]
      have each (a : A) : (1:ℤ) ≤ f a + f (a+u) + f (a+v) + f (a+v+u) := by
        have p (w) : 0 ≤ f w := pos _
        have p0 := p a
        have p1 := p (a+u)
        have p2 := p (a+v)
        have p3 := p (a+v+u)
        rcases hv a with t|t|t|t <;> have := one _ t <;> omega
      have s := Finset.sum_le_sum (s:=Finset.univ) fun a _ => each a
      have tr (w : A) : ∑ a, f (a+w) = ∑ a, f a := Equiv.sum_comp (Equiv.addRight w) f
      simp only [Finset.sum_const,Finset.card_univ,nsmul_eq_mul,mul_one,
        Finset.sum_add_distrib,add_assoc,tr] at s
      change _ ≤ 4 * ∑ a, f a
      linarith
    · simp only [bit,b,ite_false,mul_zero]
      exact mul_nonneg (by decide) (Finset.sum_nonneg fun a _ => pos _)
  have total := Finset.sum_le_sum (s:=Finset.univ) fun h _ => row h
  rw [← Finset.mul_sum,← Finset.mul_sum,Finset.sum_comm (f:=fun h a => ok (T a h))] at total
  simp_rw [fun a => (T a).sum_comp ok] at total
  rw [Finset.sum_const,Finset.card_univ,nsmul_eq_mul,mul_left_comm] at total
  exact le_of_mul_le_mul_left total (by positivity)

open scoped Classical in
theorem incidence [Fintype W] [AddCommGroup W] [Fintype X]
    (D : X → W → W → F) (E : A → W → V) (T : A → X ≃ X)
    (add : ∀ h x y z, D h x (y+z) = D h x y + D h x z)
    (change : ∀ a h x y, D (T a h) x y = D h x y + symp (E a x) (E a y))
    (x : W) :
    (∑ h, bit (rad (D h) x)) * Fintype.card W ≤
      (∑ y, bit (∀ a, symp (E a x) (E a y) = 0)) * Fintype.card X := by
  have step (y : W) : (∑ h, Mean.sign (D h x y)) ≤
      bit (∀ a, symp (E a x) (E a y) = 0) * Fintype.card X := by
    unfold bit
    split
    · rw [one_mul]
      apply le_trans (b:=∑ _h : X, (1:ℤ))
      · exact Finset.sum_le_sum fun h _ => by unfold Mean.sign; split <;> decide
      · simp
    · rename_i e
      push Not at e
      obtain ⟨a,ne⟩ := e
      have h := (binary _).resolve_left ne
      rw [zero_mul]
      exact le_of_eq (Mean.cancel (fun s => D s x y) (T a) (fun s => by rw [change,h]))
  have r (h : X) : bit (rad (D h) x) * Fintype.card W =
      ∑ y, Mean.sign (D h x y) := by
    rw [Mean.rowSum D h x (add h x)]
    by_cases a : ∀ y, D h x y = 0 <;> simp [bit,rad,a]
  rw [Finset.sum_mul,Finset.sum_mul]
  simp_rw [r]
  rw [Finset.sum_comm]
  exact Finset.sum_le_sum fun y _ => step y

open scoped Classical in
noncomputable def weightSum [Fintype W] (w : W → ℤ) (B : W → W → F) :=
  ∑ x, w x * bit (rad B x)

open scoped Classical in
noncomputable def capacity [Fintype W] (w : W → ℤ) (E : A → W → V) :=
  ∑ x, w x * ∑ y, bit (∀ a, symp (E a x) (E a y) = 0)

open scoped Classical in
theorem uniform [Fintype A] [AddCommGroup A] [Fintype X] [AddCommGroup W] [Fintype W]
    (D : X → W → W → F) (E : A → W → V) (T : A → X ≃ X)
    (sym : ∀ h x y, D h x y = D h y x)
    (add : ∀ h x y z, D h x (y+z) = D h x y + D h x z)
    (ea : ∀ a b x, E (a+b) x = E a x + E b x)
    (ew : ∀ a x y, E a (x+y) = E a x + E a y)
    (change : ∀ a h x y, D (T a h) x y = D h x y + symp (E a x) (E a y))
    (w : W → ℤ) (pos : ∀ x, 0 ≤ w x)
    (budget : 2 * capacity w E ≤ 21 * Fintype.card W)
    (cost : ∀ h, 16 ≤ weightSum w (D h) + 15 * bit (good (D h)) +
        12 * bit (visible E (D h))) :
    11 * (Fintype.card X : ℤ) ≤ 126 * ∑ h, bit (good (D h)) := by
  have bound : (∑ h, weightSum w (D h)) * Fintype.card W ≤
      capacity w E * Fintype.card X := by
    unfold weightSum capacity
    rw [Finset.sum_comm,Finset.sum_mul,Finset.sum_mul]
    apply Finset.sum_le_sum
    intro x _
    rw [← Finset.mul_sum,mul_assoc,mul_assoc]
    exact mul_le_mul_of_nonneg_left (incidence D E T add change x) (pos x)
  have mean : 2 * (∑ h, weightSum w (D h)) ≤ 21 * Fintype.card X := by
    apply le_of_mul_le_mul_right _ (by positivity : (0:ℤ) < Fintype.card W)
    linarith [mul_le_mul_of_nonneg_right budget (Int.natCast_nonneg (Fintype.card X))]
  have total := Finset.sum_le_sum (s:=Finset.univ) fun h _ => cost h
  simp only [Finset.sum_const,Finset.card_univ,nsmul_eq_mul,Finset.sum_add_distrib,
    ← Finset.mul_sum] at total
  linarith [count D E T sym ea ew change]

-- b counts nonzero restrictions among the three binary lines.
def lineWeight (b : ℤ) := if b < 2 then 4*(3-b) + 5*b else 20*(3-b) + 5*b

theorem lineBudget (q b p : ℤ) (hq : 0 ≤ q) (hb : 0 ≤ b) (top : b ≤ 3)
    (bound : 4*p ≤ lineWeight b * q) :
    2 * (q*q + 2*q*q + q*p) ≤ 21 * (q*q) := by
  have h : lineWeight b ≤ 30 := by unfold lineWeight; split <;> omega
  have r := mul_le_mul_of_nonneg_right h hq
  nlinarith [mul_le_mul_of_nonneg_left (bound.trans r) hq]

theorem shared [AddCommGroup A] (f g : A → V)
    (hf : ∀ a b, f (a+b) = f a + f b) (hg : ∀ a b, g (a+b) = g a + g b)
    (silent : ∀ a, symp (f a) (g a) = 0)
    (u : A) (hu : f u ≠ 0) (gu : g u = 0) (ng : g ≠ 0) :
    ∀ a, (f a = 0 ∨ f a = f u) ∧ (g a = 0 ∨ g a = f u) := by
  have first (a : A) (ha : g a ≠ 0) : (f a = 0 ∨ f a = f u) ∧ g a = f u := by
    have k := silent (a+u)
    rw [hf,hg,gu,add_zero] at k
    by_cases e : f a = 0
    · rw [e,zero_add] at k
      exact ⟨Or.inl e,(parallel _ _ hu ha k).symm⟩
    have p := parallel _ _ e ha (silent a)
    have z : f a + f u = 0 := by
      by_contra h
      have eq := (parallel _ _ h ha k).trans p.symm
      exact hu (add_left_cancel (eq.trans (add_zero _).symm))
    have b := add_right_cancel (z.trans ((show ∀ v : V, v+v=0 by decide) (f u)).symm)
    exact ⟨Or.inr b,p.symm.trans b⟩
  obtain ⟨v,hv⟩ := Function.ne_iff.mp ng
  change g v ≠ 0 at hv
  intro a
  by_cases h : g a = 0
  · refine ⟨?_,Or.inl h⟩
    have w := (first (a+v) (by rwa [hg,h,zero_add])).1
    rw [hf] at w
    rcases (first v hv).1 with e|e
    · simpa [e] using w
    · rw [e] at w
      rcases w with t|t
      · exact Or.inr (add_right_cancel (t.trans
          ((show ∀ b : V, b+b=0 by decide) (f u)).symm))
      · exact Or.inl (add_right_cancel (t.trans (zero_add _).symm))
  exact ⟨(first a h).1,Or.inr (first a h).2⟩

theorem line [AddCommGroup A] (f g : A → V)
    (hf : ∀ a b, f (a+b) = f a + f b) (hg : ∀ a b, g (a+b) = g a + g b)
    (nf : f ≠ 0) (ng : g ≠ 0) (ne : f ≠ g)
    (silent : ∀ a, symp (f a) (g a) = 0) :
    ∃ v : V, v ≠ 0 ∧ ∀ a, (f a = 0 ∨ f a = v) ∧ (g a = 0 ∨ g a = v) := by
  obtain ⟨u,e⟩ := Function.ne_iff.mp ne
  by_cases h : g u = 0
  · have n : f u ≠ 0 := by rwa [h] at e
    exact ⟨f u,n,shared f g hf hg silent u n h ng⟩
  have b : f u = 0 := by
    by_contra p
    exact e (parallel _ _ p h (silent u))
  exact ⟨g u,h,fun a => (shared g f hg hf (fun i => (Completion.flip (g i) (f i)).trans (silent i)) u h b nf a).symm⟩

end EllipticRank.Uniform
