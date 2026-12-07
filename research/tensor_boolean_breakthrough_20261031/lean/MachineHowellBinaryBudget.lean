import MachineBooleanNetlist
import ECDLPScheduledPhaseBounds

/-!
# Scheduled operation budget for the executable binary Howell runner

The counter includes materialized input copying, binary gate parsing, wire
traversal and output gathering. No supplied arithmetic-operation prices are
needed. The loose degree-nine envelope bounds address width by wire count.
Compilation, encoding, width-template construction, source-word acquisition,
physical allocation and instrumentation arithmetic remain outside this model.
This does not instantiate end-to-end ECDLP machine overhead or semantics.
-/

namespace TensorBoundaryBounds.BooleanNetlist

/-- Uniform bound on the actual binary runner counter, including input copying.
The operation count requires neither primality nor reduced inputs. -/
theorem runHowellBinaryWords_steps_polynomial {width N L : ℕ}
    (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hw : width ≤ L+1) (hb : Nat.size N ≤ L) :
    (runHowellBinaryWords N cells).steps ≤ (100*5761^3)*(L+1)^9 := by
  let g := 9*((58*width*width+3*width)*Nat.size (N-2))+1189*width*width+3445*width+559
  let B := 5760*(L+1)^3
  have hg : g ≤ 5742*(L+1)^3 := by
    have h := PrimeModularGates.fieldHowellWordStore4_gates_le_cubic cells hw hb
    simpa only [PrimeModularGates.fieldHowellWordStore4_gates] using h
  have h := runHowellBinaryWords_steps_le N cells
  change (runHowellBinaryWords N cells).steps ≤
    16*(width+2)+5+(3+g*(4*Nat.size (16*width+2+g)+10+
      2*(5*Nat.size (16*width+2+g)+3)*(16*width+2+g+1))+
      (width+1)*(2*Nat.size (16*width+2+g)+5+
      (5*Nat.size (16*width+2+g)+3)*(16*width+2+g+1))) at h
  have hB : B = 5760*(L+1)^3 := rfl
  clear_value g B
  have hx : L+1 ≤ (L+1)^3 := by
    nlinarith only [Nat.zero_le (L^2), Nat.zero_le (L^3)]
  have hn : 16*width+2+g ≤ B := by rw [hB]; omega
  have hgb : g ≤ B := by omega
  have hwb : width ≤ B := by omega
  have hk : Nat.size (16*width+2+g) ≤ B :=
    le_trans (Nat.size_le.mpr Nat.lt_two_pow_self) hn
  calc
    (runHowellBinaryWords N cells).steps ≤ _ := h
    _ ≤ 16*(B+2)+5+(3+B*(4*B+10+2*(5*B+3)*(B+1))+
        (B+1)*(2*B+5+(5*B+3)*(B+1))) := by gcongr
    _ ≤ 100*(B+1)^3 := by
      nlinarith only [Nat.zero_le B, Nat.zero_le (B^2), Nat.zero_le (B^3)]
    _ ≤ 100*(5761*(L+1)^3)^3 := by
      gcongr
      rw [hB]
      nlinarith only [hx, Nat.zero_le L]
    _ = (100*5761^3)*(L+1)^9 := by ring

/-- The concrete counter in the adapter's arity/length family shape. -/
def HowellBinaryScheduledWork (width modulus : ℕ → ℕ → ℕ)
    (cells : (m L : ℕ) → Fin 4 → Fin 4 → PrimeModularGates.Word (width m L))
    (m L : ℕ) : ℕ :=
  (runHowellBinaryWords (modulus m L) (cells m L)).steps

/-- Pointwise connection to the existing scheduled polynomial envelope. -/
theorem howellBinaryScheduledWork_le_polynomial (width modulus : ℕ → ℕ → ℕ)
    (cells : (m L : ℕ) → Fin 4 → Fin 4 → PrimeModularGates.Word (width m L))
    (hw : ∀ m L, width m L ≤ L+1) (hb : ∀ m L, Nat.size (modulus m L) ≤ L) :
    ∀ m L, HowellBinaryScheduledWork width modulus cells m L ≤
      LengthPolynomialCost (100*5761^3) 9 m L := by
  intro m L
  exact runHowellBinaryWords_steps_polynomial (cells m L) (hw m L) (hb m L)

/-- Schedule-subexponential concrete operation work. This does not price the
remaining construction costs or supply a physical-machine refinement. -/
theorem howellBinaryScheduledWork_along_schedule (width modulus : ℕ → ℕ → ℕ)
    (cells : (m L : ℕ) → Fin 4 → Fin 4 → PrimeModularGates.Word (width m L))
    (hw : ∀ m L, width m L ≤ L+1) (hb : ∀ m L, Nat.size (modulus m L) ≤ L)
    (schedule : ℕ → ℕ) :
    AlongScheduleSubexponential (HowellBinaryScheduledWork width modulus cells) schedule := by
  intro k hk
  obtain ⟨C, hC⟩ := lengthPolynomialCost_along_schedule (100*5761^3) 9 schedule k hk
  exact ⟨C, fun L => le_trans
    (howellBinaryScheduledWork_le_polynomial width modulus cells hw hb (schedule L) L) (hC L)⟩

end TensorBoundaryBounds.BooleanNetlist
