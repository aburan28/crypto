import PrefixHistoryProducerCost
import PrefixHistoryParserCost

/-! Source-execution cost contracts. Input representation and scheduling premises remain explicit; adaptive input generation and complete bit execution are separate obligations. -/

namespace TensorBoundaryBounds
open ECDLP ECDLP.L61 ECDLP.L70 ECDLP.L77 ECDLP.L78 ECDLP.L92 ECDLP.L96
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied Factoring.Aux.Copied.PLib
open scoped BigOperators
theorem prefix_produceHistory_parsed_cost (s : ℕ) :
    ∀ q, 1 ≤ q → ∃ threshold C, ∀ L p N (xs : ℕ → Inst), threshold ≤ L → p ≤ 2^L →
      (∀ j < N, Nat.size (xs j).1 = L ∧ Gx (xs j) ∧ pre (xs j) = [] ∧
        (xs j).2.1 < (xs j).1 ∧ (xs j).2.2.1 < (xs j).1 ∧
        (xs j).2.2.2.1 < (xs j).1 ∧ (xs j).2.2.2.2.1 < (xs j).1) →
      let r := PrefixGrowingSchedule L
      let c := wrapCmd (lenCmd (r+1)) (oraC1 (r+1) 1400
        (ECDLP.L84.engCmd r (Ereal2 r) (gEreal2 r) (btReal2 r)))
      N ≤ CanonicalDrawMultiplier r*(2*sInf {root : ℕ | p ≤ root^(r+1)}+s) →
      ∀ stream stage history k l h : ℕ,
      2 ≠ history → history ≠ 0 → stage ≠ 0 → stream ≠ stage → history ≠ stage →
      stream ≠ 0 → stream ≠ history →
      (drvZ (r+1) c).narrs ≤ history → (drvZ (r+1) c).narrs ≤ stream →
      (drvZ (r+1) c).nvars ≤ k+2 → 9 ≤ k+2 → k+7 ≤ l → l+9 < h →
      ∀ (st : St) (ino outo : ℕ → ℕ), st.ar stream 0 = N → ino 0 = 1 → outo 0 = 1 →
      (∀ b, st.ar 0 0 < b → st.ar 0 b = 0) →
      (∀ j < N, ino (j+1) = ino j+((encB (xs j)).length+1)) →
      (∀ j < N, st.ar stream (ino j) = (encB (xs j)).length) →
      (∀ j < N, ∀ b (hb : b < (encB (xs j)).length),
        decide (st.ar stream (ino j+(b+1)) ≠ 0) = (encB (xs j))[b]) →
      st.ar 0 0 ≤ 16*(L+1) →
      (∀ j < N, outo (j+1) = outo j+((encodeParsedMachineOutput (parsedLexLeast r (xs j))).length+1)) →
      ∀ input payload output flags positions pk : ℕ,
      history ≠ input → history ≠ payload → history ≠ output → history ≠ flags →
      input ≠ payload → payload ≠ output → 4 ≤ pk →
      (taggedLabelArray input payload output).nvars ≤ pk →
      let B := sInf {root : ℕ | p ≤ root^(r+1)}
      (Cmd.run (.seq (produceHistory (r+1) stream stage history k l h c)
        (.seq (prepareHistoryParser (Nat.size B+1) (2*B) (r+1))
          (historyPositions history input payload output flags positions pk))) st).2 ≤ C*2^(L/q) := by
  intro q hq
  obtain ⟨Np, Cp, hCp⟩ := prefix_produceHistory_cost s q hq
  obtain ⟨Cr, hCr⟩ := prefix_prepared_historyPositions_cost s q hq
  obtain ⟨Ne, Ce, hCe⟩ := prefix_canonical_batch_oracle 1 le_rfl
  refine ⟨max Np Ne, Cp+Cr+1, fun L p N xs hn hp hx hN stream stage history k l h
    hne hh0 hs0 hss hhs hstream0 hstreamh ha has hv hk hkl hlh st ino outo
    hcount hstart hostart htail hin hlen hbits hinit hout
    input payload output flags positions pk hsi hsp hso hsf hip hpo hpk hpv => ?_⟩
  have hc := hCp L p N xs (by omega) hp hx hN stream stage history k l h
    hne hh0 hs0 hss hhs hstream0 hstreamh ha has hv hk hkl hlh st ino
    hcount hstart htail hin hlen hbits hinit
  obtain ⟨hkeep, ho⟩ := hCe L N xs (by omega) hx
  let c := wrapCmd (lenCmd (PrefixGrowingSchedule L+1)) (oraC1 (PrefixGrowingSchedule L+1) 1400
    (ECDLP.L84.engCmd (PrefixGrowingSchedule L) (Ereal2 (PrefixGrowingSchedule L))
      (gEreal2 (PrefixGrowingSchedule L)) (btReal2 (PrefixGrowingSchedule L))))
  have ho' := produceHistory_output (PrefixGrowingSchedule L) stream stage history k l h N c
    xs (fun _ => Ce*2^(L/1)) hkeep (fun j hj => (ho j hj).1)
    hne hh0 hs0 hss hhs hstream0 hstreamh ha has hv hk hkl hlh st ino outo
    hcount hstart hostart htail hin hout hlen hbits
  have hE : ∀ j < N,
      (encodeParsedMachineOutput (parsedLexLeast (PrefixGrowingSchedule L) (xs j))).length ≤
      (PrefixGrowingSchedule L+1)*(16*(L+1)+1)+1 := by
    intro j hj
    rw [encodeParsedMachineOutput_parsedLexLeast]
    exact (encOut_lexLeast_length_le _ _).trans
      (Nat.add_le_add_right (Nat.mul_le_mul_left _ (Nat.add_le_add_right (ho j hj).2 1)) 1)
  have hr := hCr L p N history input payload output flags positions pk hp
    hsi hsp hso hsf hip hpo hpk hpv
    (Cmd.run (produceHistory (PrefixGrowingSchedule L+1) stream stage history k l h c) st).1 outo
    (fun j => (encodeParsedMachineOutput (parsedLexLeast (PrefixGrowingSchedule L) (xs j))).length)
    ho'.1 hostart hout (fun j hj => (ho'.2.2.2.2.2 j hj).1) hE hN
  dsimp only
  rw [Cmd.run_seq]
  have hsum := Nat.add_le_add_right (Nat.add_le_add hc hr) 1
  have hnum : Cp*2^(L/q)+Cr*2^(L/q)+1 ≤ (Cp+Cr+1)*2^(L/q) := by
    nlinarith only [Nat.one_le_two_pow (n := L/q)]
  exact hsum.trans hnum
end TensorBoundaryBounds
