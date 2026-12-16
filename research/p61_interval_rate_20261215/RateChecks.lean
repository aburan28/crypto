import Charges
import ECDLPv2.L109_CountChallenge

namespace ClockLink

/- Controls for symbol counts only. Frame membership tests reduction and prefix
length. It makes no assertion that a point lies on a nonsingular curve. -/
private def modulus : ℕ := 2^61 - 1

/-- Four zero fields add no binary digits. All five separators remain. -/
theorem zeroFields :
    let f : Population.Frame modulus 420 := ⟨0,0,0,0,0,by decide,by decide⟩
    (ECDLP109.enc (modulus,0,0,0,0,[])).length = 66 ∧ Population.length f = 66 := by
  decide +kernel

/-- Public P-61 coordinates from the #5289 fixture. -/
private def fixture (bits : ℕ) (limit : bits ≤ 70) : Population.Frame modulus 420 :=
  ⟨modulus-3, 0x54aa66b458b77ec, 0x112c917afe3d4fd3, 0x0ef721929b08bfaa, bits,
    by decide, limit⟩

private def publicWire (prefixBits : List Bool) :=
  let f := fixture 0 (by decide)
  ECDLP109.enc (modulus,f.a,f.b,f.x,f.y,prefixBits)

theorem rootLength :
    (publicWire []).length = 307 ∧ Population.length (fixture 0 (by decide)) = 307 ∧
    2^((publicWire []).length / 42) = (128 : ℕ) := by
  decide +kernel

/-- Distinct prefixes give distinct wires of the same length. -/
theorem fullLength :
    let ones := publicWire (List.replicate 70 true)
    let zeros := publicWire (List.replicate 70 false)
    ones ≠ zeros ∧ ones.length = 377 ∧ zeros.length = 377 ∧
    Population.length (fixture 70 le_rfl) = 377 ∧ 2^(ones.length / 42) = (256 : ℕ) := by
  decide +kernel

/-- The encoder accepts a list of any length, while the frame excludes 71 bits. -/
theorem overlong :
    (publicWire (List.replicate 71 true)).length = 378 ∧
      ¬ ∃ f : Population.Frame modulus 420, f.bits = 71 := by
  refine ⟨by decide +kernel, ?_⟩
  rintro ⟨f, h⟩
  have bound := f.pre
  rw [h] at bound
  exact (by decide : ¬ (71 ≤ 7 * (IntervalLength.width (420+1) + 1))) bound

/-- Reduced integers close to the modulus attain the full 380-symbol envelope. -/
theorem longestFields :
    let q := modulus - 1
    let f : Population.Frame modulus 420 := ⟨q,q,q,q,70,by decide,by decide⟩
    let xs := ECDLP109.enc (modulus,q,q,q,q,List.replicate 70 false)
    xs.length = 380 ∧ Population.length f = 380 ∧ 2^(xs.length / 42) = (512 : ℕ) := by
  decide +kernel

end ClockLink

#print axioms ClockLink.zeroFields
#print axioms ClockLink.rootLength
#print axioms ClockLink.fullLength
#print axioms ClockLink.overlong
#print axioms ClockLink.longestFields
