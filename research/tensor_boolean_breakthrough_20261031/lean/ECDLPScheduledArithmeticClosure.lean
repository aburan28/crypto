import ECDLPNaturalPolynomialCost
import MachinePrimeHowellBitCost
namespace TensorBoundaryBounds
 theorem alongScheduleSubexponential_const (c : Nat) (schedule : Nat → Nat) :
    AlongScheduleSubexponential (fun _ _ => c) schedule := by
  intro k hk
  simpa only [Polynomial.eval_C] using
    Polynomial.nat_eval_subexponential (Polynomial.C c) k hk
 theorem alongScheduleSubexponential_input (schedule : Nat → Nat) :
    AlongScheduleSubexponential (fun _ n => n) schedule := by
  intro k hk
  simpa only [Polynomial.eval_X] using
    Polynomial.nat_eval_subexponential (Polynomial.X : Polynomial Nat) k hk
 theorem alongScheduleSubexponential_pow {f : Nat → Nat → Nat} {schedule : Nat → Nat}
    (hf : AlongScheduleSubexponential f schedule) (e : Nat) :
    AlongScheduleSubexponential (fun m n => f m n ^ e) schedule := by
  induction e with
  | zero => simpa only [pow_zero] using alongScheduleSubexponential_const 1 schedule
  | succ e ih =>
    simpa only [pow_succ] using alongScheduleSubexponential_mul ih hf
end TensorBoundaryBounds
