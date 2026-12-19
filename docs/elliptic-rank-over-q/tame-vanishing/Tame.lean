import Affine

namespace EllipticRank.Tame
open EllipticRank.Affine

variable {G M : Type} [Monoid G] [AddCommGroup M] {ρ : G → M →+ M}

structure Data (ρ : G → M →+ M) where
  s : G
  t : G
  k : ℕ
  relation : s*t = t^(2*k+1)*s
  generate : ∀ g : G, ∃ a b : ℕ, g = t^a*s^b
  unit : ∀ x, ρ 1 x = x
  law : ∀ g h x, ρ (g*h) x = ρ g (ρ h x)
  inertia : ∃ r : ℕ, ∀ x, ρ (t^(2^r)) x = x
  exponent : ∃ n : ℕ, ∀ x : M, (2^n : ℕ) • x = 0
  bits : ∀ x : M, x+x = 0 → ρ s x = x → x = 0

theorem fixed (D : Data ρ) (x : M) (h : ρ D.s x = x) : x = 0 := by
  obtain ⟨n,hn⟩ := D.exponent
  have kill := hn x
  clear hn
  induction n with
  | zero => simpa using kill
  | succ n ih =>
    rw [pow_succ',mul_smul,two_smul] at kill
    apply ih
    exact D.bits _ kill (by rw [map_nsmul,h])

theorem primitive [Finite M] (D : Data ρ) (v : M) :
    ∃ x, ρ D.s x - x = v := by
  have inj : Function.Injective (fun x => ρ D.s x - x) := by
    intro x y e
    apply sub_eq_zero.mp
    apply fixed D
    rw [map_sub]
    change ρ D.s x - x = ρ D.s y - y at e
    rw [sub_eq_iff_eq_add.mp e]
    abel
  exact Finite.surjective_of_injective inj v

theorem move (D : Data ρ) (n : ℕ) : D.s*D.t^n = (D.t^n)^(2*D.k+1)*D.s := by
  have e : D.s*D.t^n = (D.t^(2*D.k+1))^n*D.s := by
    induction n with
    | zero => simp
    | succ m ih =>
      rw [pow_succ,← mul_assoc,ih,mul_assoc,D.relation,← mul_assoc,← pow_succ]
  rw [e,← pow_mul,← pow_mul,Nat.mul_comm (2*D.k+1)]

variable {f : G → M}

theorem zeroPowers (D : Data ρ) (hf : coc ρ f) (g : G) (h : f g = 0) (n : ℕ) :
    f (g^n) = 0 := by
  induction n with
  | zero =>
    rw [pow_zero]
    have e := hf 1 1
    rw [one_mul,D.unit] at e
    exact (add_left_cancel (show f 1 + f 1 = f 1 + 0 by rw [add_zero]; exact e.symm))
  | succ n ih => rw [pow_succ,hf _ _,ih,h,map_zero,add_zero]

theorem descend (D : Data ρ) (hf : coc ρ f) (hs : f D.s = 0)
    (r : ℕ) (ht : f (D.t^(2^r)) = 0) : f D.t = 0 := by
  induction r with
  | zero => simpa using ht
  | succ r ih =>
    apply ih
    apply fixed D
    have e := congrArg f (move D (2^r))
    rw [hf _ _,hf _ _ ,hs,zero_add,map_zero,add_zero] at e
    rw [pow_succ,pow_mul] at ht
    rw [e,pow_succ',pow_mul,hf _ _,zeroPowers D hf _ ht D.k,map_zero,add_zero]


theorem scale (D : Data ρ) (hf : coc ρ f) (g : G) (hg : ∀ x, ρ g x = x) (n : ℕ) :
    f (g^n) = n • f g := by
  induction n with
  | zero =>
    have e := hf 1 1
    rw [one_mul,D.unit] at e
    rw [pow_zero,zero_smul]
    exact add_left_cancel (show f 1 + f 1 = f 1 + 0 by rw [add_zero]; exact e.symm)
  | succ n ih => rw [pow_succ',hf _ _,hg,ih,succ_nsmul,add_comm]

theorem normalized (D : Data ρ) (hf : coc ρ f) (hs : f D.s = 0) (g : G) :
    f g = 0 := by
  obtain ⟨r,hr⟩ := D.inertia
  obtain ⟨n,hn⟩ := D.exponent
  have ht : f D.t = 0 := descend D hf hs (r+n) (by
    rw [pow_add,pow_mul,scale D hf _ hr,hn])
  obtain ⟨a,b,rfl⟩ := D.generate g
  rw [hf _ _,zeroPowers D hf _ ht,zeroPowers D hf _ hs,map_zero,add_zero]

theorem localH1 [Finite M] (D : Data ρ) (hf : coc ρ f) : ∃! x, f = bd ρ x := by
  obtain ⟨x,hx⟩ := primitive D (f D.s)
  have hc : coc ρ (fun g => f g - bd ρ x g) := by
    intro g h
    simp only [hf g h,bd,D.law,map_sub]
    abel
  have hx' : f = bd ρ x := by
    funext g
    exact sub_eq_zero.mp (normalized D hc (by simp [bd,hx]) g)
  refine ⟨x,hx',?_⟩
  intro y hy
  have e : ρ D.s y - y = ρ D.s x - x := congrFun (hy.symm.trans hx') D.s
  apply sub_eq_zero.mp
  apply fixed D
  rw [map_sub,sub_eq_iff_eq_add.mp e]
  abel

theorem toVanish [Finite M] (D : Data ρ) (four : ∀ x : M, x+x+(x+x) = 0)
    (half : ∀ x : M, x+x = 0 → ∃ y, y+y = x) : Vanish ρ := by
  refine ⟨four,half,D.law,?_⟩
  intro z hz bits
  obtain ⟨x,hx,_⟩ := localH1 D hz
  refine ⟨x,fixed D _ ?_,hx⟩
  have e := bits D.s
  rw [hx,bd,sub_add_sub_comm,sub_eq_zero] at e
  rw [map_add,e]

theorem cycleCriterion (s : G) (law : ∀ g h x, ρ (g*h) x = ρ g (ρ h x))
    (trace : ∀ x : M, x+x = 0 → ρ (s^4) x + ρ (s^2) x + x = 0)
    (x : M) (hx : x+x = 0) (h : ρ s x = x) : x = 0 := by
  have e : ρ (s^2) x = x := by rw [pow_two,law,h,h]
  have e' : ρ (s^4) x = x := by rw [show s^4 = s^2*s^2 from pow_add s 2 2,law,e,e]
  simpa only [e,e',hx,zero_add] using trace x hx

end EllipticRank.Tame
