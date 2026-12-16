import Std.Tactic

/-! Arithmetic checks only. These do not prove the coverage theorem. -/

theorem paper_m2_denominator :
    8 * (16 : Nat)^2 * (48 + 3 * 4^2 * 12) = 1277952 := by decide

theorem script_m2_denominator :
    8 * (16 : Nat)^2 * (3 * 2^2 + 4^2 * 4) = 155648 := by decide

theorem paper_m7_denominator_k4 :
    8 * (16 : Nat)^7 * 4 * (2214051840 + 3 * 4^7 * 53248) =
      41500529828730765312 := by decide

theorem paper_m2_asymptotic_bound :
    1277952 ≤ 64 * 2 * ((64 : Nat) * 2)^2 := by decide

theorem paper_m3_asymptotic_bound :
    534773760 ≤ 64 * 3 * ((64 : Nat) * 3)^3 := by decide

theorem engine_coefficient_identity :
    200 * (4 * (4096 : Nat)^200)^4 = 51200 * (2 : Nat)^9600 := by
  have hsmall : 200 * (4 : Nat)^4 = 51200 := by decide
  have hbase : (4096 : Nat) = 2^12 := by decide
  calc
    200 * (4 * (4096 : Nat)^200)^4 = (200 * 4^4) * ((4096 : Nat)^200)^4 := by
      rw [Nat.mul_pow, Nat.mul_assoc]
    _ = 51200 * ((4096 : Nat)^200)^4 := by rw [hsmall]
    _ = 51200 * ((2 : Nat)^12)^(200*4) := by rw [hbase, ← Nat.pow_mul]
    _ = 51200 * (2 : Nat)^(12*(200*4)) := by rw [← Nat.pow_mul]
    _ = 51200 * (2 : Nat)^9600 := by
      apply congrArg (fun n : Nat => 51200 * (2 : Nat)^n)
      decide

#print axioms paper_m2_denominator
#print axioms script_m2_denominator
#print axioms paper_m7_denominator_k4
#print axioms paper_m2_asymptotic_bound
#print axioms paper_m3_asymptotic_bound
#print axioms engine_coefficient_identity
