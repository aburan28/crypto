import H119SmoothHolonomy

/-!
# H120 cyclic differences and spectral shifts

Exact conditional statements used to interpret H120.  A constant first
difference around a finite cyclic domain is annihilated by the cycle length;
if that action is injective, the constant must be zero.  Separately, equality
of calibrated powers of an element of exact order `r` determines the exponent
modulo `r`.  The concrete selector, recurrence and spectral projection remain
experimental premises.
-/

namespace H120HolonomySpectral

/-- If a function on `ZMod r` has constant forward difference `c`, then one
trip around the cycle gives `r • c = 0`; injectivity of `r`-fold addition
therefore forces `c = 0`.  This is the descent step used for any terminating
positive finite-difference tower. -/
theorem cyclic_constant_difference_zero
    {A : Type*} [AddCommGroup A] (r : ℕ) [NeZero r]
    (f : ZMod r → A) (c : A)
    (hdiff : ∀ x, f (x + 1) = f x + c)
    (hinjective : Function.Injective (fun x : A ↦ r • x)) :
    c = 0 := by
  have hstep : ∀ n : ℕ, ∀ x : ZMod r,
      f (x + (n : ZMod r)) = f x + n • c := by
    intro n
    induction n with
    | zero => simp
    | succ n ih =>
        intro x
        calc
          f (x + ((n + 1 : ℕ) : ZMod r)) =
              f ((x + (n : ZMod r)) + 1) := by congr 1 <;> push_cast <;> ring
          _ = f (x + (n : ZMod r)) + c := hdiff _
          _ = (f x + n • c) + c := by rw [ih]
          _ = f x + (n + 1) • c := by rw [add_nsmul, one_nsmul, add_assoc]
  have hloop := hstep r 0
  have hloop' : f 0 = f 0 + r • c := by simpa using hloop
  have hrc : r • c = 0 := by
    exact (add_left_cancel (show f 0 + r • c = f 0 + 0 by simpa using hloop'.symm))
  apply hinjective
  simpa using hrc

/-- Powers of an element of exact order `r` collide exactly at congruent
exponents modulo `r`. -/
theorem exact_order_power_collision
    {G : Type*} [CommGroup G] (omega : G) (r d d' : ℕ)
    (horder : orderOf omega = r) (hpow : omega ^ d = omega ^ d') :
    d ≡ d' [MOD r] := by
  rw [← horder, ← pow_eq_pow_iff_modEq]
  exact hpow

/-- A nonzero calibrated spectral factor does not make the exponent problem
disappear: equality after multiplying both powers by the same calibration
factor reduces to the exact-order power collision. -/
theorem calibrated_spectral_collision
    {G : Type*} [CommGroup G] (c omega : G) (r d d' : ℕ)
    (horder : orderOf omega = r)
    (hcalibrated : c * omega ^ d = c * omega ^ d') :
    d ≡ d' [MOD r] := by
  apply exact_order_power_collision omega r d d' horder
  exact mul_left_cancel hcalibrated

end H120HolonomySpectral

#print axioms H120HolonomySpectral.cyclic_constant_difference_zero
#print axioms H120HolonomySpectral.exact_order_power_collision
#print axioms H120HolonomySpectral.calibrated_spectral_collision
