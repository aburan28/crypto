import Mathlib.NumberTheory.LegendreSymbol.JacobiSymbol
import Mathlib.Data.Finset.Max
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.LinearAlgebra.Dimension.Constructions

/-! Squared Frobenius in a twist family with full rational two-torsion. -/
namespace EllipticRank.Twist

abbrev F := ZMod 2
abbrev V := F × F
abbrev Mat := (F × F) × (F × F)

def act (A : Mat) (b : F) (x : V) : V :=
  ((A.1.1+b)*x.1 + A.1.2*x.2, A.2.1*x.1 + (A.2.2+b)*x.2)

def symp (x y : V) : F := x.1*y.2 - x.2*y.1

theorem nondegenerate (x : V) (h : ∀ y, symp x y = 0) : x = 0 := by
  apply Prod.ext
  · simpa [symp] using h (0,1)
  · simpa [symp] using h (1,0)

variable {G : Type} [Group G]

/-- A is (ρ₄−1)/2 in a basis diagonalizing complex conjugation. -/
structure Action (A : G → Mat) : Prop where
  mul : ∀ g h, A (g*h) = A g + A h
  conj : ∃ c, A c = ((1,0),(0,0))
  upper : ∃ g, (A g).1.2 = 1
  lower : ∃ g, (A g).2.1 = 1

theorem binary (a : F) : a = 0 ∨ a = 1 := by
  revert a
  decide

theorem simultaneous_units {A : G → Mat} (h : Action A) :
    ∃ g, ∀ b, Function.Surjective (act (A g) b) := by
  obtain ⟨c,hc⟩ := h.conj
  obtain ⟨i,hi⟩ := h.upper
  obtain ⟨j,hj⟩ := h.lower
  have off : ∃ g, (A g).1.2 = 1 ∧ (A g).2.1 = 1 := by
    rcases binary (A i).2.1 with h1 | h1
    · rcases binary (A j).1.2 with h2 | h2
      · exact ⟨i*j, by simp [h.mul, hi, hj, h1, h2]⟩
      · exact ⟨j,h2,hj⟩
    · exact ⟨i,hi,h1⟩
  obtain ⟨g,hu,hl⟩ := off
  have tr : ∃ k, (A k).1.2 = 1 ∧ (A k).2.1 = 1 ∧ (A k).1.1 + (A k).2.2 = 1 := by
    rcases binary ((A g).1.1 + (A g).2.2) with hz | hz
    · refine ⟨c*g, ?_⟩
      simp [h.mul, hc, hu, hl, add_assoc, hz]
    · exact ⟨g,hu,hl,hz⟩
  obtain ⟨k,ha,hb,ht⟩ := tr
  refine ⟨k, ?_⟩
  have check : ∀ a d b x y : F, a+d=1 →
      (a+b)*((d+b)*x+y)+(x+(a+b)*y) = x ∧
      ((d+b)*x+y)+(d+b)*(x+(a+b)*y) = y := by decide
  intro b v
  refine ⟨(((A k).2.2+b)*v.1+v.2, v.1+((A k).1.1+b)*v.2), ?_⟩
  apply Prod.ext
  · simpa [act,ha] using (check _ _ b v.1 v.2 ht).1
  · simpa [act,hb] using (check _ _ b v.1 v.2 ht).2

/-- The value of a splitting cochain on a Frobenius square. -/
theorem square_value (f f' : G → V) (γ : G → F)
    (dγ : ∀ g h, γ (g*h) = γ g + γ h + symp (f g) (f' h)) (g : G) :
    γ (g^2) = symp (f g) (f' g) := by
  have hz : ∀ a : F, a+a=0 := by decide
  rw [sq,dγ,hz,zero_add]

section Radical
variable {U : Type} [AddCommGroup U] [Module F U] [Module.Finite F U]
abbrev Form (U : Type) [AddCommGroup U] [Module F U] := U →ₗ[F] U →ₗ[F] F

omit [Module.Finite F U] in
theorem radical_iff (B C : Form U) (e : U →ₗ[F] V) (T : V →ₗ[F] U)
    (right : ∀ x t, B x (T t) = 0)
    (onto : Function.Surjective (fun t => e (T t)))
    (change : ∀ x y, C x y = B x y + symp (e x) (e y)) (x : U) :
    C x = 0 ↔ B x = 0 ∧ e x = 0 := by
  constructor
  · intro hx
    have he : e x = 0 := by
      apply nondegenerate
      intro v
      obtain ⟨t,rfl⟩ := onto v
      have hv := change x (T t)
      simpa [hx,right] using hv.symm
    refine ⟨?_,he⟩
    ext y
    simpa [hx,he,symp] using (change x y).symm
  · rintro ⟨hb,he⟩
    ext y
    simp [change,hb,he,symp]

theorem radical_drop (B C : Form U) (e : U →ₗ[F] V) (T : V →ₗ[F] U)
    (left : ∀ t, B (T t) = 0) (right : ∀ x t, B x (T t) = 0)
    (onto : Function.Surjective (fun t => e (T t)))
    (change : ∀ x y, C x y = B x y + symp (e x) (e y)) :
    Module.finrank F (LinearMap.ker B) = Module.finrank F (LinearMap.ker C) + 2 := by
  let L := e.domRestrict (LinearMap.ker B)
  have hs : Function.Surjective L := by
    intro v
    obtain ⟨t,rfl⟩ := onto v
    exact ⟨⟨T t, left t⟩, rfl⟩
  have eq := radical_iff B C e T right onto change
  let iso : LinearMap.ker C ≃ₗ[F] LinearMap.ker L :=
    { toFun := fun x => ⟨⟨x.val, ((eq _).mp x.property).1⟩, ((eq _).mp x.property).2⟩
      invFun := fun x => ⟨x.val.val, (eq _).mpr ⟨x.val.property, x.property⟩⟩
      left_inv := fun _ => rfl
      right_inv := fun _ => rfl
      map_add' := fun _ _ => rfl
      map_smul' := fun _ _ => rfl }
  have hd := L.finrank_range_add_finrank_ker
  rw [LinearMap.range_eq_top.mpr hs, finrank_top, ← iso.finrank_eq] at hd
  simp only [V, Module.finrank_prod, Module.finrank_self] at hd
  omega

end Radical

section Inertia
variable {U W : Type} [AddCommGroup U] [Module F U] [Module.Finite F U]
  [AddCommGroup W] [Module F W]

/-- Restrict the new form to the unramified subspace. The complementary
torsion section accounts for exactly two dimensions in each count. -/
theorem inertia_split (D : Form W) (C : Form U) (i : U →ₗ[F] W)
    (j : W →ₗ[F] V) (t : V →ₗ[F] W)
    (inj : Function.Injective i) (unram : LinearMap.range i = LinearMap.ker j)
    (secJ : ∀ v, j (t v) = v)
    (left : ∀ v, D (t v) = 0) (right : ∀ x v, D x (t v) = 0)
    (res : ∀ x y, D (i x) (i y) = C x y) :
    Module.finrank F W = Module.finrank F U + 2 ∧
    Module.finrank F (LinearMap.ker D) = Module.finrank F (LinearMap.ker C) + 2 := by
  let L := i.coprod t
  have proj (u : U × V) : j (L u) = u.2 := by
    have hz : j (i u.1) = 0 := by
      rw [← LinearMap.mem_ker, ← unram]
      exact ⟨_,rfl⟩
    change j (i u.1 + t u.2) = _
    rw [map_add,hz,secJ,zero_add]
  have inject : Function.Injective L := by
    intro a b he
    have hv := (proj a).symm.trans ((congrArg j he).trans (proj b))
    change i a.1 + t a.2 = i b.1 + t b.2 at he
    rw [hv] at he
    exact Prod.ext (inj (add_right_cancel he)) hv
  have surject : Function.Surjective L := by
    intro w
    have h : w - t (j w) ∈ LinearMap.range i := by
      rw [unram,LinearMap.mem_ker,map_sub,secJ,sub_self]
    obtain ⟨x,hx⟩ := h
    exact ⟨(x,j w), (sub_eq_iff_eq_add.mp hx.symm).symm⟩
  have paired (a b : U × V) : D (L a) (L b) = C a.1 b.1 := by
    change D (i a.1 + t a.2) (i b.1 + t b.2) = _
    rw [map_add D,left,add_zero,map_add,right,add_zero,res]
  have rad (a : U × V) : L a ∈ LinearMap.ker D ↔ a.1 ∈ LinearMap.ker C := by
    rw [LinearMap.mem_ker,LinearMap.mem_ker]
    constructor
    · intro h
      ext y
      simpa [h] using (paired a (y,0)).symm
    · intro h
      ext z
      obtain ⟨b,rfl⟩ := surject z
      simp [paired,h]
  let R : LinearMap.ker C × V →ₗ[F] LinearMap.ker D :=
    { toFun := fun p => ⟨L (p.1.val,p.2), (rad _).mpr p.1.property⟩
      map_add' := fun x y => Subtype.ext (L.map_add (x.1.val,x.2) (y.1.val,y.2))
      map_smul' := fun a x => Subtype.ext (L.map_smul a (x.1.val,x.2)) }
  have hr : Function.Bijective R := by
    constructor
    · intro x y he
      have h : (x.1.val,x.2) = (y.1.val,y.2) := inject (congrArg Subtype.val he)
      exact Prod.ext (Subtype.ext (congrArg Prod.fst h)) (congrArg (@Prod.snd U V) h)
    · intro z
      obtain ⟨p,hp⟩ := surject z.val
      exact ⟨(⟨p.1,(rad p).mp (hp.symm ▸ z.property)⟩, p.2),Subtype.ext hp⟩
  have h1 := (LinearEquiv.ofBijective L ⟨inject,surject⟩).finrank_eq.symm
  have h2 := (LinearEquiv.ofBijective R hr).finrank_eq.symm
  simpa [V,Module.finrank_prod] using And.intro h1 h2

end Inertia

abbrev Space (n : ℕ) := Fin n → F

/-- The old full Selmer group is the coordinate space for the new pure group.
The cochain and comparison identity are inputs, not the radical computation. -/
def Comparison (A : G → Mat) (g : G) (s r s' r' : ℕ) : Prop :=
  ∃ (D : Form (Space (s'+2))) (i : Space (s+2) →ₗ[F] Space (s'+2))
    (j : Space (s'+2) →ₗ[F] V) (t : V →ₗ[F] Space (s'+2))
    (B C : Form (Space (s+2))) (ev : G → Space (s+2) →ₗ[F] V)
    (T : V →ₗ[F] Space (s+2)) (bit : F),
    Function.Injective i ∧ LinearMap.range i = LinearMap.ker j ∧ (∀ v, j (t v) = v) ∧
    (∀ v, D (t v) = 0) ∧ (∀ x v, D x (t v) = 0) ∧ (∀ x y, D (i x) (i y) = C x y) ∧
    ev 1 = 0 ∧
    (∀ t, ev g (T t) = act (A g) bit t) ∧
    (∀ t, B (T t) = 0) ∧ (∀ x t, B x (T t) = 0) ∧
    Module.finrank F (LinearMap.ker B) = r+2 ∧
    Module.finrank F (LinearMap.ker D) = r'+2 ∧
    ∀ x y, ∃ γ : G → F,
      (∀ u v, γ (u*v) = γ u + γ v + symp (ev u x) (ev v y)) ∧
      C x y = B x y + γ (g^2)

def extra (b : Bool) : ℕ := if b then 2 else 0

theorem one_step {A : G → Mat} {g : G} (reg : ∀ b, Function.Surjective (act (A g) b))
    {s r s' r' : ℕ} {b : Bool} (h : Comparison A (if b then 1 else g) s r s' r') :
    s' = s+2 ∧ r' = r + extra b := by
  obtain ⟨D,i,j,t,B,C,ev,T,bit,inj,unram,secJ,left,right,res,h1,hT,hl,hr,hB,hD,law⟩ := h
  obtain ⟨dim,rad⟩ := inertia_split D C i j t inj unram secJ left right res
  simp [Space] at dim
  have hC : Module.finrank F (LinearMap.ker C) = r' := by omega
  refine ⟨by omega,?_⟩
  let a := if b then (1 : G) else g
  have change (x y) : C x y = B x y + symp (ev a x) (ev a y) := by
    obtain ⟨γ,dγ,cmp⟩ := law x y
    rw [cmp, square_value (fun z => ev z x) (fun z => ev z y) γ dγ]
  cases b with
  | false =>
    have surj : Function.Surjective (fun t => ev g (T t)) := by
      intro v
      obtain ⟨t,he⟩ := reg bit v
      exact ⟨t, (hT t).trans he⟩
    have hd := radical_drop B C (ev g) T hl hr surj change
    rw [hC,hB] at hd
    simp [extra]
    omega
  | true =>
    have eq : C = B := by
      apply LinearMap.ext
      intro x
      apply LinearMap.ext
      intro y
      simpa [a, h1, symp] using change x y
    rw [eq,hB] at hC
    exact hC.symm

/-- A signed, nonzero twist with prime support at most N. -/
def Supported (d : ℤ) (N : ℕ) :=
  d ≠ 0 ∧ ∀ p : ℕ, p.Prime → p ∣ d.natAbs → p ≤ N

theorem supported_mono {d : ℤ} {m n : ℕ} (h : Supported d m) (hle : m ≤ n) :
    Supported d n := ⟨h.1, fun p hp hd => (h.2 p hp hd).trans hle⟩

theorem supported_prod {d : ℤ} {N : ℕ} (hd : Supported d N) (P : ℕ → ℕ)
    (hp : ∀ i, (P i).Prime) (u : Finset ℕ) (hu : ∀ i ∈ u, P i ≤ N) :
    Supported (d * ∏ i ∈ u, (P i : ℤ)) N := by
  induction u using Finset.induction_on with
  | empty => simpa using hd
  | @insert i u hi ih =>
    have old := ih (fun j hj => hu j (Finset.mem_insert_of_mem hj))
    rw [Finset.prod_insert hi, mul_left_comm]
    refine ⟨mul_ne_zero (by exact_mod_cast (hp i).ne_zero) old.1, ?_⟩
    intro p hpr hdiv
    rw [Int.natAbs_mul,Int.natAbs_natCast] at hdiv
    rcases hpr.dvd_mul.mp hdiv with h | h
    · have he := (Nat.dvd_prime (hp i)).mp h
      rw [he.resolve_left hpr.ne_one]
      exact hu i (by simp)
    · exact old.2 p hpr h

/-- External arithmetic input for a finite family of signed square classes.
The selected Frobenius is the square of the image of g. -/
def Supply (A : G → Mat) (s r : ℤ → ℕ) : Prop :=
  ∀ (N : ℕ) (g : G), ∃ q : ℕ, N < q ∧ q.Prime ∧
    ∀ d : ℤ, Supported d N → Comparison A g (s d) (r d) (s (d*q)) (r (d*q))

theorem prescribed (A : G → Mat) (h : Action A) {s r : ℤ → ℕ} (law : Supply A s r)
    (label : ℕ → Bool) :
    ∃ P : ℕ → ℕ, StrictMono P ∧ (∀ i, (P i).Prime) ∧
    ∀ (d : ℤ) (N : ℕ) (u : Finset ℕ), Supported d N → (∀ i ∈ u, N ≤ i) →
      let m := d * ∏ i ∈ u, (P i : ℤ)
      s m = s d + 2*u.card ∧ r m = r d + ∑ i ∈ u, extra (label i) := by
  classical
  obtain ⟨g,hg⟩ := simultaneous_units h
  let root (i : ℕ) := if label i then (1 : G) else g
  let b : ℕ → ℕ := Nat.rec 0 fun i v => (law v (root i)).choose
  let P (i : ℕ) := b (i+1)
  have step (i : ℕ) : b i < P i ∧ (P i).Prime ∧
      ∀ d : ℤ, Supported d (b i) →
      Comparison A (root i) (s d) (r d) (s (d*P i)) (r (d*P i)) :=
    (law (b i) (root i)).choose_spec
  have mono : StrictMono b := strictMono_nat_of_lt_succ fun i => (step i).1
  have hp : ∀ i, (P i).Prime := fun i => (step i).2.1
  refine ⟨P,fun _ _ hij => mono (Nat.succ_lt_succ hij),hp,?_⟩
  intro d N u hd hu
  dsimp only
  induction u using Finset.induction_on_max with
  | empty => simp
  | insert i u hi ih =>
    have hn : i ∉ u := fun hmem => (hi i hmem).false
    obtain ⟨ihs,ihr⟩ := ih (fun j hj => hu j (Finset.mem_insert_of_mem hj))
    have hd' := supported_mono hd ((hu i (by simp)).trans (mono.id_le i))
    have hold := supported_prod hd' P hp u (fun j hj => mono.monotone (hi j hj))
    obtain ⟨hs,hr⟩ := one_step hg (b := label i) ((step i).2.2 _ hold)
    rw [Finset.prod_insert hn, mul_comm (P i : ℤ), ← mul_assoc, Finset.sum_insert hn,
      Finset.card_insert_of_notMem hn, hs,hr,ihs,ihr]
    constructor <;> omega

theorem preserve (A : G → Mat) (h : Action A) {s r rank : ℤ → ℕ}
    (law : Supply A s r) (bound : ∀ d, d ≠ 0 → rank d ≤ r d) :
    ∃ P : ℕ → ℕ, StrictMono P ∧ (∀ i, (P i).Prime) ∧
    ∀ (d : ℤ) (N : ℕ) (u : Finset ℕ), Supported d N → (∀ i ∈ u, N ≤ i) →
      let m := d * ∏ i ∈ u, (P i : ℤ)
      s m = s d + 2*u.card ∧ r m = r d ∧ rank m ≤ r d := by
  obtain ⟨P,mono,hp,eq⟩ := prescribed A h law (fun _ => false)
  refine ⟨P,mono,hp,?_⟩
  intro d N u hd hu
  obtain ⟨hs,hr⟩ := eq d N u hd hu
  simp only [extra, Bool.false_eq_true, ↓reduceIte, Finset.sum_const_zero, add_zero] at hr
  refine ⟨hs,hr,?_⟩
  rw [← hr]
  exact bound _ (mul_ne_zero hd.1 (Finset.prod_ne_zero_iff.mpr fun i _ => by
    exact_mod_cast (hp i).ne_zero))

end EllipticRank.Twist
