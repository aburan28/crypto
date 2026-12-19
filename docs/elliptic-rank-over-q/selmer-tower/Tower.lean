import Mathlib.SetTheory.Cardinal.Finite
import Mathlib.Data.Finset.Lattice.Fold
import Mathlib.Algebra.Module.NatInt
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.Group.Hom.Basic

/-! Images in the pure 2-Selmer group and the precise obstruction to stabilization. -/
namespace EllipticRank.Tower

theorem cutoff {X : Type} [Finite X] (p : ℕ → X → Prop)
    (down : ∀ x m n, m ≤ n → p n x → p m x) :
    ∃ n, ∀ x, p n x ↔ ∀ m, p m x := by
  classical
  let _ := Fintype.ofFinite X
  have witness (x : X) : ∃ i, p i x → ∀ m, p m x := by
    by_cases h : ∀ m, p m x
    · exact ⟨0,fun _ => h⟩
    push Not at h
    obtain ⟨i,hi⟩ := h
    exact ⟨i,fun hx => (hi hx).elim⟩
  choose f hf using witness
  refine ⟨Finset.univ.sup f, fun x => ⟨fun hx => hf x ?_,fun h => h _⟩⟩
  exact down x _ _ (Finset.le_sup (f := f) (Finset.mem_univ x)) hx

variable {A : Type} [AddCommGroup A]
def Lift (n : ℕ) (x : A) : Prop := ∃ y, (2^n : ℕ) • y = x
def Deep (x : A) : Prop := ∀ n, Lift n x
abbrev Two (A : Type) [AddCommGroup A] := {x : A // (2 : ℕ) • x = 0}
def Primary (x : A) : Prop := ∃ k : ℕ, (2^k : ℕ) • x = 0

theorem shorter (x : A) (m n : ℕ) (h : m ≤ n) (hx : Lift n x) : Lift m x := by
  obtain ⟨y,rfl⟩ := hx
  exact ⟨(2^(n-m) : ℕ) • y, by rw [← mul_smul,← pow_add,Nat.add_sub_of_le h]⟩

theorem deep_half [Finite (Two A)] {x : A} (hx : Deep x) :
    ∃ y, Deep y ∧ (2 : ℕ) • y = x := by
  obtain ⟨z,hz⟩ := hx 1
  rw [pow_one] at hz
  obtain ⟨n,hn⟩ := cutoff (fun k (t : Two A) => Lift k (z + t.val))
    (fun t => shorter (z + t.val))
  obtain ⟨w,hw⟩ := hx (n+1)
  rw [pow_succ',mul_smul] at hw
  let y := (2^n : ℕ) • w
  have hy : (2 : ℕ) • y = x := hw
  let t : Two A := ⟨y-z, by rw [smul_sub,hy,hz,sub_self]⟩
  have e : z + t.val = y := by
    change z + (y - z) = y
    rw [add_comm,sub_add_cancel]
  refine ⟨y,?_,hy⟩
  rw [← e]
  exact (hn t).mp ⟨w,e.symm⟩

theorem coherent [Finite (Two A)] (x : A) :
    Deep x ↔ ∃ a : ℕ → A, a 0 = x ∧ ∀ n, (2 : ℕ) • a (n+1) = a n := by
  constructor
  · intro h
    let D := {y : A // Deep y}
    have step (y : D) : ∃ z : D, (2 : ℕ) • z.val = y.val := by
      obtain ⟨z,hz,e⟩ := deep_half y.property
      exact ⟨⟨z,hz⟩,e⟩
    let f : ℕ → D := Nat.rec ⟨x,h⟩ fun _ y => (step y).choose
    exact ⟨fun n => (f n).val,rfl,fun n => (step (f n)).choose_spec⟩
  · rintro ⟨a,ha,hs⟩ n
    refine ⟨a n,?_⟩
    induction n with
    | zero => simpa using ha
    | succ n ih => rw [pow_succ,mul_smul,hs,ih]

theorem deep_add {x y : A} (hx : Deep x) (hy : Deep y) : Deep (x+y) := by
  intro n
  obtain ⟨a,ha⟩ := hx n
  obtain ⟨b,hb⟩ := hy n
  exact ⟨a+b,by rw [smul_add,ha,hb]⟩

/-- This uses only finite 2-torsion, with no decomposition theorem for A. -/
theorem exponent_criterion [Finite (Two A)] (n : ℕ) :
    (∀ x : Two A, Lift n x.val → Deep x.val) ↔
    ∀ a : A, Primary a → Deep ((2^n : ℕ) • a) := by
  constructor
  · intro soc a ha
    obtain ⟨k,hk⟩ := ha
    have aux (y : A) (hy : Lift n y) (e : (2^k : ℕ) • y = 0) : Deep y := by
      clear hk
      induction k generalizing y with
      | zero =>
        simp only [pow_zero, one_smul] at e
        exact fun i => ⟨0,by rw [e,smul_zero]⟩
      | succ k ih =>
        rw [pow_succ,mul_smul] at e
        obtain ⟨b,hb⟩ := hy
        have d := ih ((2 : ℕ) • y) ⟨(2 : ℕ) • b,by rw [smul_comm,hb]⟩ e
        obtain ⟨z,hz,h2⟩ := deep_half d
        obtain ⟨w,hw⟩ := hz n
        have dz := soc ⟨y-z, by rw [smul_sub,h2,sub_self]⟩
          ⟨b-w, by rw [smul_sub,hb,hw]⟩
        simpa using deep_add (show Deep (y-z) from dz) hz
    exact aux _ ⟨a,rfl⟩ (by rw [smul_comm,hk,smul_zero])
  · intro h x hx
    obtain ⟨a,ha⟩ := hx
    rw [← ha]
    exact h a ⟨n+1,by rw [pow_succ',mul_smul,ha,x.property]⟩

abbrev Killed (A : Type) [AddCommGroup A] (n : ℕ) :=
  {a : A // (2^n : ℕ) • a = 0}

theorem finite_killed [Finite (Two A)] (n : ℕ) : Finite (Killed A n) := by
  classical
  induction n with
  | zero =>
    apply Finite.of_injective (fun _ : Killed A 0 => ())
    intro x y _
    have hx := x.property
    have hy := y.property
    simp only [pow_zero,one_smul] at hx hy
    exact Subtype.ext (hx.trans hy.symm)
  | succ n ih =>
    let _ := ih
    let dbl : A → A := fun a => (2 : ℕ) • a
    let half := Function.invFun dbl
    have e (a : A) : (2 : ℕ) • half (dbl a) = (2 : ℕ) • a :=
      Function.invFun_eq (f := dbl) ⟨a,rfl⟩
    let f : Killed A (n+1) → Killed A n × Two A := fun a =>
      (⟨dbl a.val,by
        change (2^n : ℕ) • (2 : ℕ) • a.val = 0
        rw [← mul_smul,← pow_succ]
        exact a.property⟩,
       ⟨a.val - half (dbl a.val),by rw [smul_sub,e,sub_self]⟩)
    apply Finite.of_injective f
    intro a b h
    have he : dbl a.val = dbl b.val := congrArg (fun p => p.1.val) h
    have hd : a.val - half (dbl a.val) = b.val - half (dbl b.val) :=
      congrArg (fun p => p.2.val) h
    rw [he] at hd
    exact Subtype.ext (sub_left_inj.mp hd)

theorem bound_primary (n : ℕ) (h : ∀ t : Two A, Lift n t.val → t.val = 0)
    (a : {x : A // Primary x}) : (2^n : ℕ) • a.val = 0 := by
  obtain ⟨k,hk⟩ := a.property
  have aux (x : A) (e : (2^k : ℕ) • x = 0) : (2^n : ℕ) • x = 0 := by
    clear hk
    induction k generalizing x with
    | zero =>
      simp only [pow_zero,one_smul] at e
      rw [e,smul_zero]
    | succ k ih =>
      rw [pow_succ,mul_smul] at e
      let t : Two A := ⟨(2^n : ℕ) • x, by rw [smul_comm]; exact ih _ e⟩
      exact h t ⟨x,rfl⟩
  exact aux a.val hk

theorem finite_primary_iff [Finite (Two A)] :
    Finite {a : A // Primary a} ↔ ∀ a : Two A, Deep a.val → a.val = 0 := by
  constructor
  · intro h
    let _ := h
    let p := fun n : ℕ => fun a : {a : A // Primary a} => (2^n : ℕ) • a.val ≠ 0
    have down (x : {a : A // Primary a}) (m n : ℕ) (hmn : m ≤ n)
        (hn : p n x) : p m x := by
      intro hm
      apply hn
      rw [← Nat.sub_add_cancel hmn,pow_add,mul_smul,hm,smul_zero]
    obtain ⟨n,hn⟩ := cutoff p down
    intro a ha
    obtain ⟨b,hb⟩ := ha n
    let y : {a : A // Primary a} :=
      ⟨b,n+1,by rw [pow_succ',mul_smul,hb,a.property]⟩
    by_contra ne
    have hy : p n y := fun he => ne (hb.symm.trans he)
    exact (hn y).mp hy (n+1) (by
      change (2^(n+1) : ℕ) • b = 0
      rw [pow_succ',mul_smul,hb,a.property])
  · intro h
    obtain ⟨n,hn⟩ := cutoff (fun k (a : Two A) => Lift k a.val)
      (fun a => shorter a.val)
    have annihilate := bound_primary n (fun a ha => h a ((hn a).mp ha))
    let _ : Finite (Killed A n) := finite_killed n
    let f : {a : A // Primary a} → Killed A n := fun x => ⟨x.val,annihilate x⟩
    apply Finite.of_injective f
    intro x y he
    exact Subtype.ext (congrArg (fun z : Killed A n => z.val) he)

abbrev Bits (r : ℕ) := Fin r → ZMod 2

/-- Arithmetic hypotheses. S is Sel₂ modulo all rational torsion images.
H n represents the full Selmer group for multiplication by 2^(n+1). -/
structure Data (S A : Type) [AddCommGroup S] [AddCommGroup A] where
  rank : ℕ
  kum : Bits rank → S
  independent : Function.Injective kum
  pi : S →+ A
  two : ∀ x, (2 : ℕ) • pi x = 0
  onto : ∀ a : Two A, ∃ x, pi x = a.val
  exactness : ∀ x, pi x = 0 ↔ ∃ b, kum b = x
  H : ℕ → Type
  reduce : ∀ n, H n → S
  obstruction : ∀ n, H n → A
  across : ∀ n y, pi (reduce n y) = (2^n : ℕ) • obstruction n y
  cover : ∀ n a, (2^(n+1) : ℕ) • a = 0 → ∃ y, obstruction n y = a
  adjust : ∀ n y b, ∃ z, reduce n z = reduce n y + kum b

namespace Data

variable {S : Type} [AddCommGroup S] (D : Data S A)

def survives (n : ℕ) (x : S) := ∃ y, D.reduce n y = x
def permanent (x : S) := ∀ n, D.survives n x

theorem image_iff (n : ℕ) (x : S) :
    D.survives n x ↔ Lift n (D.pi x) := by
  constructor
  · rintro ⟨y,rfl⟩
    exact ⟨D.obstruction n y,(D.across n y).symm⟩
  · rintro ⟨a,ha⟩
    obtain ⟨y,hy⟩ := D.cover n a (by rw [pow_succ',mul_smul,ha,D.two])
    have e : D.pi (x - D.reduce n y) = 0 := by
      rw [map_sub,D.across,hy,ha,sub_self]
    obtain ⟨b,hb⟩ := (D.exactness _).mp e
    obtain ⟨z,hz⟩ := D.adjust n y b
    exact ⟨z,by rw [hz,hb,add_comm,sub_add_cancel]⟩

theorem permanent_iff (x : S) : D.permanent x ↔ Deep (D.pi x) :=
  forall_congr' (fun n => D.image_iff n x)

include D in
theorem finite_two [Finite S] : Finite (Two A) := by
  let f : S → Two A := fun x => ⟨D.pi x,D.two x⟩
  apply Finite.of_surjective f
  intro a
  obtain ⟨x,hx⟩ := D.onto a
  exact ⟨x,Subtype.ext hx⟩

theorem stabilization [Finite S] :
    ∃ n, ∀ x, D.survives n x ↔ D.permanent x := by
  apply cutoff D.survives
  intro x m n h hn
  exact (D.image_iff m x).mpr (shorter _ _ _ h ((D.image_iff n x).mp hn))

theorem stable_iff [Finite S] (n : ℕ) :
    (∀ x, D.survives n x ↔ D.permanent x) ↔
    ∀ a : A, Primary a → Deep ((2^n : ℕ) • a) := by
  let _ := D.finite_two
  rw [← exponent_criterion]
  constructor
  · intro h a ha
    obtain ⟨x,hx⟩ := D.onto a
    rw [← hx,← D.permanent_iff,← h,D.image_iff,hx]
    exact ha
  · intro h x
    refine ⟨fun hx => (D.permanent_iff _).mpr ?_,fun hx => hx n⟩
    exact h ⟨D.pi x,D.two x⟩ ((D.image_iff n x).mp hx)

abbrev Persistent (A : Type) [AddCommGroup A] := {a : Two A // Deep a.val}

theorem fiber_card (P : A → Prop) (Q : S → Prop)
    (law : ∀ x, Q x ↔ P (D.pi x)) :
    Nat.card {x // Q x} = 2^D.rank * Nat.card ({a : Two A // P a.val}) := by
  classical
  have sectionExists (a : {a : Two A // P a.val}) := D.onto a.val
  choose s hs using sectionExists
  let f : Bits D.rank × {a : Two A // P a.val} → {x // Q x} := fun p =>
    ⟨s p.2 + D.kum p.1, (law _).mpr (by
      rw [map_add,hs,(D.exactness _).mpr ⟨p.1,rfl⟩,add_zero]
      exact p.2.property)⟩
  have proj (b : Bits D.rank) (a : {a : Two A // P a.val}) :
      D.pi (f (b,a)).val = a.val.val := by
    change D.pi (s a + D.kum b) = _
    rw [map_add,hs,(D.exactness _).mpr ⟨b,rfl⟩,add_zero]
  have bij : Function.Bijective f := by
    constructor
    · rintro ⟨b,a⟩ ⟨c,d⟩ e
      have h : a = d := by
        apply Subtype.ext
        apply Subtype.ext
        rw [← proj b a,e,proj]
      subst d
      have g : s a + D.kum b = s a + D.kum c := congrArg Subtype.val e
      rw [D.independent (add_left_cancel g)]
    · intro x
      let a : {a : Two A // P a.val} := ⟨⟨D.pi x.val,D.two _⟩,(law _).mp x.property⟩
      have hz : D.pi (x.val - s a) = 0 := by
        rw [map_sub,hs]
        exact sub_self _
      obtain ⟨b,hb⟩ := (D.exactness _).mp hz
      refine ⟨(b,a),Subtype.ext ?_⟩
      change s a + D.kum b = x.val
      rw [hb,add_comm,sub_add_cancel]
  rw [← Nat.card_congr (Equiv.ofBijective f bij),Nat.card_prod]
  simp [Bits]

theorem size :
    Nat.card {x // D.permanent x} = 2^D.rank * Nat.card (Persistent A) :=
  D.fiber_card Deep _ D.permanent_iff

theorem killed_step (n : ℕ) :
    Nat.card (Killed A (n+1)) =
    Nat.card (Killed A n) * Nat.card {a : Two A // Lift n a.val} := by
  classical
  let T := {a : Two A // Lift n a.val}
  have pick (a : T) : ∃ b : A, (2^n : ℕ) • b = a.val.val := a.property
  choose s hs using pick
  let f : Killed A n × T → Killed A (n+1) := fun p =>
    ⟨p.1.val + s p.2, by
      rw [pow_succ',mul_smul,smul_add,p.1.property,zero_add,hs,p.2.val.property]⟩
  have proj (p : Killed A n × T) : (2^n : ℕ) • (f p).val = p.2.val.val := by
    change (2^n : ℕ) • (p.1.val + s p.2) = _
    rw [smul_add,p.1.property,zero_add,hs]
  have bij : Function.Bijective f := by
    constructor
    · rintro ⟨x,a⟩ ⟨y,b⟩ e
      have h : a = b := by
        apply Subtype.ext
        apply Subtype.ext
        exact (proj (x,a)).symm.trans ((congrArg (fun u : Killed A (n+1) =>
          (2^n : ℕ) • u.val) e).trans (proj (y,b)))
      subst b
      have g : x.val + s a = y.val + s a := congrArg Subtype.val e
      exact Prod.ext (Subtype.ext (add_right_cancel g)) rfl
    · intro z
      let a : T := ⟨⟨(2^n : ℕ) • z.val, by
        rw [← mul_smul,← pow_succ']
        exact z.property⟩, z.val,rfl⟩
      have e : (2^n : ℕ) • (z.val - s a) = 0 := by
        rw [smul_sub,hs]
        exact sub_self _
      exact ⟨(⟨z.val - s a,e⟩,a),Subtype.ext (sub_add_cancel _ _)⟩
  exact (Nat.card_congr (Equiv.ofBijective f bij)).symm.trans (Nat.card_prod _ _)

noncomputable def count (n : ℕ) := Nat.card {x // D.survives n x}


theorem count_bounds [Finite S] (n : ℕ) : 2^D.rank ≤ D.count n ∧ D.count n ≤ Nat.card S := by
  let f : Bits D.rank → {x // D.survives n x} := fun b =>
    ⟨D.kum b,(D.image_iff _ _).mpr ⟨0,by rw [smul_zero,(D.exactness _).mpr ⟨b,rfl⟩]⟩⟩
  have inj : Function.Injective f := by
    intro a b e
    exact D.independent (congrArg (fun z : {x // D.survives n x} => z.val) e)
  constructor
  · simpa [Bits,count] using Nat.card_le_card_of_injective f inj
  · exact Nat.card_le_card_of_injective Subtype.val Subtype.val_injective

theorem count_step (n : ℕ) :
    D.count n * Nat.card (Killed A n) = 2^D.rank * Nat.card (Killed A (n+1)) := by
  unfold count
  rw [D.fiber_card (Lift n) _ (D.image_iff n),killed_step,mul_assoc,mul_comm _ (Nat.card (Killed A n))]

theorem count_product (n : ℕ) :
    ∏ i ∈ Finset.range n, D.count i = 2^(D.rank*n) * Nat.card (Killed A n) := by
  induction n with
  | zero =>
    have e : Nat.card (Killed A 0) = 1 := by
      apply Nat.card_eq_one_iff_exists.mpr
      refine ⟨⟨0,smul_zero _⟩,?_⟩
      intro a
      apply Subtype.ext
      simpa using a.property
    simp [e]
  | succ n ih =>
    rw [Finset.prod_range_succ,ih,mul_assoc,mul_comm (Nat.card _),D.count_step,
      Nat.mul_succ,pow_add,mul_assoc]

theorem last_level (n : ℕ) (zero : D.count n = 1) :
    D.rank = 0 ∧ (∀ a : {a : A // Primary a}, (2^n : ℕ) • a.val = 0) ∧
    Nat.card {a : A // Primary a} = ∏ i ∈ Finset.range n, D.count i := by
  unfold count at zero
  rw [D.fiber_card (Lift n) _ (D.image_iff n)] at zero
  have hr := Nat.eq_one_of_mul_eq_one_right zero
  have hs := Nat.eq_one_of_mul_eq_one_left zero
  have rank : D.rank = 0 := by
    have l : 2^D.rank ≤ 2^0 := by rw [hr,pow_zero]
    exact Nat.eq_zero_of_le_zero ((Nat.pow_le_pow_iff_right (by decide : 1 < 2)).mp l)
  have hk : ∀ a : {a : A // Primary a}, (2^n : ℕ) • a.val = 0 := by
    apply bound_primary
    intro t ht
    have sub := (Nat.card_eq_one_iff_unique.mp hs).1
    let u : {a : Two A // Lift n a.val} := ⟨t,ht⟩
    let v : {a : Two A // Lift n a.val} := ⟨⟨0,smul_zero _⟩,0,smul_zero _⟩
    exact congrArg (fun a : {a : Two A // Lift n a.val} => a.val.val) (sub.elim u v)
  refine ⟨rank,hk,?_⟩
  rw [D.count_product,rank,zero_mul,pow_zero,one_mul]
  exact Nat.card_congr
    { toFun := fun x => ⟨x.val,hk x⟩
      invFun := fun y => ⟨y.val,n,y.property⟩
      left_inv := fun _ => rfl
      right_inv := fun _ => rfl }

theorem plateau [Finite S] (n k : ℕ) (pos : 0 < k)
    (flat : ∀ i ≤ n, D.count i = 2^k) (drop : D.count (n+1) = 1) :
    D.rank = 0 ∧ Nat.card {a : A // Primary a} = 2^(k*(n+1)) ∧
    (∀ a : {a : A // Primary a}, (2^(n+1) : ℕ) • a.val = 0) ∧
    ∃ a : {a : A // Primary a}, (2^n : ℕ) • a.val ≠ 0 := by
  obtain ⟨hr,hk,hcard⟩ := D.last_level _ drop
  refine ⟨hr,?_,hk,?_⟩
  · rw [hcard,show (∏ i ∈ Finset.range (n+1), D.count i) =
        ∏ _i ∈ Finset.range (n+1), 2^k from
        Finset.prod_congr rfl (fun i hi => flat i (Nat.le_of_lt_succ (Finset.mem_range.mp hi)))]
    simp [pow_mul]
  · by_contra! small
    have eq : Nat.card (Killed A (n+1)) = Nat.card (Killed A n) := by
      exact Nat.card_congr
        { toFun := fun x => ⟨x.val,small ⟨x.val,n+1,x.property⟩⟩
          invFun := fun y => ⟨y.val,by rw [pow_succ',mul_smul,y.property,smul_zero]⟩
          left_inv := fun _ => rfl
          right_inv := fun _ => rfl }
    have step := D.count_step n
    rw [flat n le_rfl,hr,eq] at step
    let _ := D.finite_two
    let _ : Finite (Killed A n) := finite_killed n
    let _ : Nonempty (Killed A n) := ⟨⟨0,smul_zero _⟩⟩
    have h := Nat.eq_of_mul_eq_mul_right Nat.card_pos step
    exact (Nat.pow_lt_pow_right (by decide : 1 < 2) pos).ne h.symm

theorem rank_criterion [Finite S] (B : ℕ) :
    D.rank ≤ B ↔ ∃ n, Nat.card {x // D.survives n x} ≤ 2^B * Nat.card (Persistent A) := by
  let _ := D.finite_two
  have hp : 0 < Nat.card (Persistent A) := by
    let _ : Nonempty (Persistent A) := ⟨⟨⟨0,smul_zero _⟩,fun n => ⟨0,smul_zero _⟩⟩⟩
    exact Nat.card_pos
  constructor
  · intro h
    obtain ⟨n,hn⟩ := D.stabilization
    refine ⟨n,?_⟩
    have eq : D.survives n = D.permanent := funext fun x => propext (hn x)
    rw [eq,D.size]
    exact Nat.mul_le_mul_right _ (Nat.pow_le_pow_right (by decide) h)
  · rintro ⟨n,hn⟩
    let f : {x // D.permanent x} → {x // D.survives n x} :=
      fun x => ⟨x.val,x.property n⟩
    have hf : Function.Injective f := fun _ _ e =>
      Subtype.ext (congrArg (fun z : {x // D.survives n x} => z.val) e)
    have h := (Nat.card_le_card_of_injective f hf).trans hn
    rw [D.size] at h
    exact (Nat.pow_le_pow_iff_right (by decide : 1 < 2)).mp
      (Nat.le_of_mul_le_mul_right h hp)

theorem finite_certificate [Finite S] :
    (∃ n, ∀ x, D.survives n x ↔ ∃ b, D.kum b = x) ↔
      ∀ a : Two A, Deep a.val → a.val = 0 := by
  constructor
  · rintro ⟨n,hn⟩ a ha
    obtain ⟨x,hx⟩ := D.onto a
    rw [← hx, D.exactness, ← hn, D.image_iff, hx]
    exact ha n
  · intro h
    obtain ⟨n,hn⟩ := D.stabilization
    refine ⟨n,fun x => ?_⟩
    rw [hn, D.permanent_iff, ← D.exactness]
    exact ⟨h ⟨D.pi x,D.two x⟩,fun e k => ⟨0,by rw [e,smul_zero]⟩⟩

theorem exact_depth_iff [Finite S] :
    (∃ n, ∀ x, D.survives n x ↔ ∃ b, D.kum b = x) ↔ Finite {a : A // Primary a} := by
  let _ := D.finite_two
  exact D.finite_certificate.trans finite_primary_iff.symm

end Data

end EllipticRank.Tower
