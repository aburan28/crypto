import Uniform
namespace EllipticRank.Lines
open Twist EllipticRank.Uniform
open scoped Classical
noncomputable section

abbrev Ix := Fin 3
variable {A U W : Type} [AddCommGroup U] [AddCommGroup W]
abbrev Pair (W : Type) := W → W → F
def radical [Fintype W] (B : Pair W) := Finset.univ.filter (rad B)
def flat (B : Pair W) := ∀ x y, B x y = 0
def silent (E : A → W → V) (x y : W) := ∀ a, symp (E a x) (E a y) = 0

structure Frame (E : A → W → V) (L : Ix → U → W) : Prop where
  add : ∀ i x y, L i (x+y) = L i x + L i y
  zero : ∀ i, L i 0 = 0
  inj : ∀ i, Function.Injective (L i)
  apart : ∀ i j u v, L i u = L j v → L i u ≠ 0 → i = j
  split : ∀ i j, i ≠ j → ∀ x, ∃ u v, x = L i u + L j v
  locate : ∀ x y, x ≠ 0 → y ≠ 0 → x ≠ y → silent E x y →
    ∃ i u v, x = L i u ∧ y = L i v

structure Alt (B : Pair W) : Prop where
  add : ∀ x y z, B x (y+z) = B x y + B x z
  sym : ∀ x y, B x y = B y x
  diag : ∀ x, B x x = 0

theorem Alt.left {B : Pair W} (b : Alt B) (x y z : W) :
    B (x+y) z = B x z + B y z := by rw [b.sym,b.add,b.sym z x,b.sym z y]

theorem Alt.zero {B : Pair W} (b : Alt B) : rad B 0 := by
  intro y
  simpa using b.left 0 0 y

variable [Fintype U] [Fintype W]

theorem quarter (B : Pair U) (alt : Alt B) (nf : ¬flat B) :
    4 * (radical B).card ≤ Fintype.card U := by
  unfold flat at nf
  push Not at nf
  obtain ⟨x,y,h⟩ := nf
  have e := (binary _).resolve_left h
  let step := fun (v : F) (u : U) => if v = 1 then u else 0
  let f := fun p : V × ↥(radical B) => p.2.val + step p.1.1 x + step p.1.2 y
  have one (p : V × ↥(radical B)) : B (f p) y = p.1.1 ∧ B (f p) x = p.1.2 := by
    have hp : rad B p.2.val := (Finset.mem_filter.mp p.2.property).2
    have a := alt.sym y x
    rcases binary p.1.1 with r|r <;> rcases binary p.1.2 with t|t <;>
      simp [f,step,r,t,alt.left,hp x,hp y,alt.diag,e,a]
  have inj : Function.Injective f := by
    rintro ⟨a,u⟩ ⟨b,v⟩ h
    have ab : a = b := Prod.ext
      ((one (a,u)).1.symm.trans ((congrArg (fun w => B w y) h).trans (one (b,v)).1))
      ((one (a,u)).2.symm.trans ((congrArg (fun w => B w x) h).trans (one (b,v)).2))
    subst b
    exact Prod.ext rfl (Subtype.ext (add_right_cancel (add_right_cancel h)))
  have hv : Fintype.card V = 4 := by decide
  simpa [Fintype.card_prod,hv] using Fintype.card_le_of_injective f inj

theorem cross (B C : Pair U) (tr : ∀ x y, B x y = C y x)
    (add : ∀ x y z, B x (y+z) = B x y + B x z)
    (add' : ∀ x y z, C x (y+z) = C x y + C x z) :
    (radical B).card = (radical C).card := by
  have sum (D : Pair U) (a : ∀ x y z, D x (y+z) = D x y + D x z) :
      (∑ x, ∑ y, Mean.sign (D x y)) = ((radical D).card : ℤ) * Fintype.card U := by
    simp_rw [fun x => Mean.rowSum (fun _ : Unit => D) () x (a x)]
    rw [← Finset.sum_mul]
    congr 1
    simp [radical]
    congr 1
    ext x
    simp [rad]
  have eq := sum B add
  simp_rw [tr] at eq
  rw [Finset.sum_comm,sum C add'] at eq
  exact_mod_cast (mul_right_cancel₀ (by positivity : (Fintype.card U : ℤ) ≠ 0) eq.symm)

def heavy (R : Ix → Pair U) (i : Ix) := ¬flat (R i) ∨ ∀ j, i ≠ j → ¬flat (R j)
def fee (R : Ix → Pair U) (i : Ix) : ℤ := if heavy R i then 5 else 1
def price (R : Ix → Pair U) (i : Ix) (u : U) : ℤ := fee R i * bit (rad (R i) u)

theorem priceBound (R : Ix → Pair U) (alt : ∀ i, Alt (R i)) :
    4 * (∑ i, ∑ u, price R i u) ≤ 30 * (Fintype.card U : ℤ) := by
  let z := fun i => decide (flat (R i))
  let rate := fun (v : Ix → Bool) (i : Ix) =>
    if v i then (if ∀ j, i ≠ j → v j = false then (20:ℤ) else 4) else 5
  have rates : ∀ v : Ix → Bool, ∑ i, rate v i ≤ 30 := by
    unfold rate
    decide
  have a (i : Ix) : 4 * (∑ u, price R i u) ≤ rate z i * Fintype.card U := by
    have eq : (∑ u, price R i u) = fee R i * (radical (R i)).card := by
      unfold price bit
      rw [← Finset.mul_sum]
      simp [radical]
    rw [eq]
    by_cases t : flat (R i)
    · have all : radical (R i) = Finset.univ := by
        ext u
        simp [radical,rad,t u]
      rw [all,Finset.card_univ]
      simp [fee,heavy,t,rate,z]
      split <;> linarith
    · have low : 4 * ((radical (R i)).card : ℤ) ≤ Fintype.card U := by
        exact_mod_cast quarter _ (alt i) t
      simp [fee,heavy,t,rate,z]
      linarith
  rw [Finset.mul_sum]
  apply le_trans (Finset.sum_le_sum fun i _ => a i)
  rw [← Finset.sum_mul]
  exact mul_le_mul_of_nonneg_right (rates z) (by positivity)

def paid (L : Ix → U → W) (R : Ix → Pair U) (x : W) : ℤ :=
  ∑ i, ∑ u, if x = L i u then price R i u else 0

def weight (L : Ix → U → W) (R : Ix → Pair U) (x : W) : ℤ :=
  if x ≠ 0 ∧ ∃ i u, x = L i u then paid L R x else 1

omit [AddCommGroup U] [AddCommGroup W] [Fintype W] in
theorem paidPos (L : Ix → U → W) (R : Ix → Pair U) (x : W) : 0 ≤ paid L R x := by
  unfold paid
  apply Finset.sum_nonneg
  intro i _
  apply Finset.sum_nonneg
  intro u _
  unfold price fee bit
  split_ifs <;> decide

omit [AddCommGroup U] [Fintype W] in
theorem weightPos (L : Ix → U → W) (R : Ix → Pair U) (x : W) :
    0 ≤ weight L R x := by unfold weight; split; exact paidPos _ _ _; decide

omit [AddCommGroup U] [Fintype W] in
theorem piece (L : Ix → U → W) (R : Ix → Pair U) (i : Ix) (u : U)
    (ne : L i u ≠ 0) (r : rad (R i) u) : fee R i ≤ weight L R (L i u) := by
  rw [weight,ite_eq_left ⟨ne,i,u,rfl⟩]
  have pos (j : Ix) (v : U) : 0 ≤ if L i u = L j v then price R j v else 0 := by
    unfold price fee bit
    split_ifs <;> decide
  unfold paid
  apply le_trans _ (Finset.single_le_sum (fun j _ =>
    Finset.sum_nonneg (fun v _ => pos j v)) (Finset.mem_univ i))
  apply le_trans _ (Finset.single_le_sum (fun v _ => pos i v) (Finset.mem_univ u))
  simp [price,bit,r]

def mates (E : A → W → V) (x : W) : ℤ := ∑ y, bit (silent E x y)

theorem pure {E : A → W → V} {L : Ix → U → W} (f : Frame E L)
    (i : Ix) (u : U) (ne : L i u ≠ 0) : mates E (L i u) ≤ Fintype.card U := by
  let S := Finset.univ.filter (silent E (L i u))
  have sub : S ⊆ Finset.univ.image (L i) := by
    intro y hy
    by_cases z : y = 0
    · exact Finset.mem_image.mpr ⟨0,Finset.mem_univ _,(f.zero i).trans z.symm⟩
    by_cases e : L i u = y
    · exact Finset.mem_image.mpr ⟨u,Finset.mem_univ _,e⟩
    obtain ⟨j,v,w,h,k⟩ := f.locate _ _ ne z e (Finset.mem_filter.mp hy).2
    obtain rfl := f.apart i j _ _ h ne
    exact Finset.mem_image.mpr ⟨w,Finset.mem_univ _,k.symm⟩
  have h := (Finset.card_le_card sub).trans Finset.card_image_le
  simpa [mates,bit,S] using (Int.ofNat_le.mpr h)

theorem budget {E : A → W → V} {L : Ix → U → W} (f : Frame E L)
    (R : Ix → Pair U) (alt : ∀ i, Alt (R i))
    (sq : Fintype.card W = Fintype.card U * Fintype.card U) :
    2 * capacity (weight L R) E ≤ 21 * Fintype.card W := by
  let q : ℤ := Fintype.card U
  have point (x : W) : weight L R x * mates E x ≤
      (if x = 0 then (Fintype.card W : ℤ) else 0) + 2 + q * paid L R x := by
    have p : 0 ≤ q * paid L R x := mul_nonneg (by unfold q; positivity) (paidPos _ _ _)
    by_cases z : x = 0
    · subst x
      have h : mates E 0 ≤ Fintype.card W := by
        simpa [mates,bit] using Int.ofNat_le.mpr
          (Finset.card_filter_le Finset.univ (silent E 0))
      simp only [weight,ne_eq,not_true_eq_false,false_and,ite_false,one_mul,ite_true]
      linarith
    rw [weight]
    split
    · rename_i h
      obtain ⟨_,i,u,rfl⟩ := h
      have b := mul_le_mul_of_nonneg_left (pure f i u z) (paidPos L R (L i u))
      unfold q
      linarith
    · rename_i h
      have sub : Finset.univ.filter (silent E x) ⊆ ({0,x} : Finset W) := by
        intro y hy
        by_contra k
        simp only [Finset.mem_insert,Finset.mem_singleton,not_or] at k
        obtain ⟨i,u,v,e,_⟩ := f.locate _ _ z k.1 (Ne.symm k.2) (Finset.mem_filter.mp hy).2
        exact h ⟨z,i,u,e⟩
      have b : mates E x ≤ 2 := by
        simpa [mates,bit,Ne.symm z] using Int.ofNat_le.mpr (Finset.card_le_card sub)
      linarith
  have total := Finset.sum_le_sum (s:=Finset.univ) fun x _ => point x
  have sum : ∑ x, paid L R x = ∑ i, ∑ u, price R i u := by
    unfold paid
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro i _
    rw [Finset.sum_comm]
    simp
  simp only [Finset.sum_add_distrib,Finset.sum_ite_eq',Finset.mem_univ,ite_true,
    Finset.sum_const,Finset.card_univ,nsmul_eq_mul,← Finset.mul_sum,sum] at total
  have s : (Fintype.card W : ℤ) = q*q := by unfold q; exact_mod_cast sq
  have t := mul_le_mul_of_nonneg_left (priceBound R alt) (by unfold q; positivity : 0 ≤ q)
  change 2 * (∑ x, weight L R x * mates E x) ≤ _
  change _ ≤ q * (30*q) at t
  linarith

theorem plane {B : Pair W} (b : Alt B) (two : ∀ z : W, z+z=0)
    (size : (radical B).card = 4)
    {x y : W} (hx : rad B x) (hy : rad B y) (nx : x ≠ 0) (ny : y ≠ 0) (ne : x ≠ y)
    (z : W) (hz : rad B z) : z = 0 ∨ z = x ∨ z = y ∨ z = x+y := by
  have p : x+y ≠ 0 := fun h => ne (add_right_cancel (h.trans (two y).symm))
  have t : rad B (x+y) := by intro w; rw [b.left,hx w,hy w,add_zero]
  let S : Finset W := {0,x,y,x+y}
  have sub : S ⊆ radical B := by
    intro a ha
    simp only [S,Finset.mem_insert,Finset.mem_singleton] at ha
    rcases ha with rfl|rfl|rfl|rfl <;> simp [radical,b.zero,hx,hy,t]
  have n : S.card = 4 := by
    simp [S,Ne.symm nx,Ne.symm ny,Ne.symm p,ne,nx,ny]
  have e := Finset.eq_of_subset_of_card_le sub (by omega)
  have k : z ∈ S := e.symm ▸ (show z ∈ radical B by simp [radical,hz])
  simpa [S] using k

omit [Fintype W] in
theorem opposite {E : A → W → V} {L : Ix → U → W} (f : Frame E L)
    {B : Pair W} (b : Alt B) {i j : Ix} (ne : i ≠ j)
    (fj : ∀ v w, B (L j v) (L j w) = 0)
    {u : U} (nu : L i u ≠ 0) (ru : rad B (L i u)) :
    ∃ v, L j v ≠ 0 ∧ rad B (L j v) := by
  let D := fun u v => B (L i u) (L j v)
  let C := fun v u => B (L j v) (L i u)
  have e := cross D C (fun x y => b.sym _ _)
    (by intro x y z; unfold D; rw [f.add,b.add])
    (by intro x y z; unfold C; rw [f.add,b.add])
  have nz : u ≠ 0 := fun h => nu (by rw [h,f.zero])
  have sub : ({0,u} : Finset U) ⊆ radical D := by
    intro a ha
    simp only [Finset.mem_insert,Finset.mem_singleton] at ha
    apply Finset.mem_filter.mpr
    refine ⟨Finset.mem_univ _,?_⟩
    rcases ha with rfl|rfl
    · intro v
      unfold D
      rw [f.zero,b.zero _]
    · exact fun v => ru _
  have lo : 2 ≤ (radical C).card := by
    rw [← e]
    simpa [Ne.symm nz] using Finset.card_le_card sub
  have ex : ∃ v ∈ radical C, v ≠ 0 := by
    by_contra! h
    have small : radical C ⊆ {0} := fun a ha => Finset.mem_singleton.mpr (h a ha)
    have := Finset.card_le_card small
    simp only [Finset.card_singleton] at this
    omega
  obtain ⟨v,hv,nv⟩ := ex
  have r : rad C v := (Finset.mem_filter.mp hv).2
  refine ⟨v,fun h => nv (f.inj j (h.trans (f.zero j).symm)),?_⟩
  intro z
  obtain ⟨a,d,rfl⟩ := f.split i j ne z
  rw [b.add,fj,add_zero]
  exact r a

theorem cost {E : A → W → V} {L : Ix → U → W} (f : Frame E L)
    (R : Ix → Pair U) {B : Pair W} (b : Alt B)
    (res : ∀ i u v, B (L i u) (L i v) = R i u v)
    (two : ∀ z : W, z+z=0)
    (sizes : (radical B).card = 1 ∨ (radical B).card = 4 ∨ 16 ≤ (radical B).card) :
    16 ≤ weightSum (weight L R) B + 15 * bit (good B) + 12 * bit (visible E B) := by
  have ws : weightSum (weight L R) B = ∑ x ∈ radical B, weight L R x := by
    simp [weightSum,radical,bit,Finset.sum_filter]
  have low (x) (hx : x ∈ radical B) : 1 ≤ weight L R x := by
    by_cases h : x ≠ 0 ∧ ∃ i u, x = L i u
    · obtain ⟨n,i,u,rfl⟩ := h
      have r : rad B (L i u) := (Finset.mem_filter.mp hx).2
      have ru : rad (R i) u := by intro v; rw [← res]; exact r _
      exact le_trans (by unfold fee; split <;> decide : 1 ≤ fee R i) (piece L R i u n ru)
    · simp [weight,h]
  have lower : ((radical B).card : ℤ) ≤ weightSum (weight L R) B := by
    rw [ws]
    simpa using Finset.sum_le_sum low
  have p : 0 ≤ bit (visible E B) := by unfold bit; split <;> decide
  have t : 0 ≤ bit (good B) := by unfold bit; split <;> decide
  have z : (0 : W) ∈ radical B := by simp [radical,b.zero]
  rcases sizes with s|s|s
  · have e := Finset.eq_of_subset_of_card_le (Finset.singleton_subset_iff.mpr z)
      (by simp [s])
    have g : good B := by
      intro x hx
      have a : x ∈ radical B := by simp [radical,hx]
      rwa [← e,Finset.mem_singleton] at a
    have h : bit (good B) = 1 := by simp [bit,g]
    omega
  · by_cases v : visible E B
    · have h : bit (visible E B) = 1 := by simp [bit,v]
      omega
    have hi (x : W) (hx : x ∈ (radical B).erase 0) : 5 ≤ weight L R x := by
      obtain ⟨nx,mx⟩ := Finset.mem_erase.mp hx
      have rx := (Finset.mem_filter.mp mx).2
      have ice (y : W) (ry : rad B y) (ny : y ≠ 0) (ne : x ≠ y) : silent E x y := by
        intro a
        exact (binary _).resolve_right fun h =>
          v ⟨x,y,rx,ry,plane b two s rx ry nx ny ne,a,h⟩
      have ex : ∃ y ∈ radical B, y ≠ 0 ∧ x ≠ y := by
        by_contra! h
        have sub : radical B ⊆ ({0,x} : Finset W) := by
          intro y hy
          by_cases e : y = 0
          · simp [e]
          · simp [h y hy e]
        have := Finset.card_le_card sub
        simp [Ne.symm nx,s] at this
      obtain ⟨y,my,ny,ne⟩ := ex
      have ry := (Finset.mem_filter.mp my).2
      obtain ⟨i,u,_,rfl,_⟩ := f.locate x y nx ny ne (ice y ry ny ne)
      have heavyI : heavy R i := by
        right
        intro j nij fj
        obtain ⟨w,nw,rw'⟩ := opposite f b nij (by intro a d; rw [res]; exact fj a d) nx rx
        have diff : L i u ≠ L j w := fun e => nij (f.apart i j _ _ e nx)
        obtain ⟨k,a,d,ha,hd⟩ := f.locate _ _ nx nw diff (ice _ rw' nw diff)
        exact nij ((f.apart i k _ _ ha nx).trans (f.apart j k _ _ hd nw).symm)
      have ru : rad (R i) u := by intro a; rw [← res]; exact rx _
      simpa [fee,heavyI] using piece L R i u nx ru
    have high := Finset.sum_le_sum hi
    rw [Finset.sum_const,Finset.card_erase_of_mem z,s] at high
    norm_num at high
    have h := low 0 z
    rw [ws,← Finset.add_sum_erase _ _ z]
    linarith
  · omega

end
end EllipticRank.Lines
