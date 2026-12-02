import MachineMatrixInverseCost
import MachinePrimeModularGates

/-! Stored-word arithmetic for the Bird recurrence.
Composes existing scalar circuits; counts emitted gates only.
Matrix access/materialization, constants, conversion, allocation, loop/index
control and circuit construction are excluded until separately implemented.
Generic laws are upstream candidates in PrimeModularGates. -/

namespace TensorBoundaryBounds.PrimeModularGates
variable {width N n : Nat} [NeZero N]

theorem modAddWord_decoded (x y : Word width)
    (hc : 2*N ≤ 2^width) (hx : wordNat x < N) (hy : wordNat y < N) :
    wordValueMod N (modAddWord N x y).value = wordValueMod N x + wordValueMod N y := by
  unfold wordValueMod
  rw [modAddWord_nat x y (NeZero.pos N) hc hx hy, ZMod.natCast_mod, Nat.cast_add]

theorem modNegWord_decoded (x : Word width)
    (hc : 2*N ≤ 2^width) (hx : wordNat x < N) :
    wordValueMod N (modNegWord N x).value = -wordValueMod N x := by
  have hp := NeZero.pos N
  unfold wordValueMod
  rw [modNegWord_nat x hp (by omega) hx, ZMod.natCast_mod, Nat.cast_sub hx.le]
  simp

def wordSumFrom (N n lo : Nat) (f : Nat → Gated (Word width)) : Gated (Word width) :=
  if lo < n then
    let x := f lo
    let tail := wordSumFrom N n (lo+1) f
    let added := modAddWord N x.value tail.value
    ⟨added.value, x.gates+tail.gates+added.gates⟩
  else ⟨ofNatWord width 0,0⟩
termination_by n-lo

theorem wordSumFrom_reduced (f : Nat → Gated (Word width))
    (hc : 2*N ≤ 2^width) (hf : ∀ k < n, wordNat (f k).value < N) (lo : Nat) :
    wordNat (wordSumFrom N n lo f).value < N := by
  induction lo using BirdDet.sumFrom_induct n with
  | step lo hlo ih =>
      rw [wordSumFrom]
      simp only [hlo, ↓reduceIte]
      exact modAddWord_nat_lt _ _ (NeZero.pos N) hc (hf lo hlo) ih
  | stop lo hlo =>
      rw [wordSumFrom]
      simpa [hlo, ofNatWord_nat] using NeZero.pos N

theorem wordSumFrom_value (f : Nat → Gated (Word width))
    (hc : 2*N ≤ 2^width) (hf : ∀ k < n, wordNat (f k).value < N) (lo : Nat) :
    wordValueMod N (wordSumFrom N n lo f).value =
      BirdDet.sumFrom n lo (fun k => wordValueMod N (f k).value) := by
  induction lo using BirdDet.sumFrom_induct n with
  | step lo hlo ih =>
      rw [wordSumFrom, BirdDet.sumFrom_step n lo _ hlo]
      simp only [hlo, ↓reduceIte]
      rw [modAddWord_decoded _ _ hc (hf lo hlo) (wordSumFrom_reduced f hc hf (lo+1)), ih]
  | stop lo hlo =>
      rw [wordSumFrom, BirdDet.sumFrom_stop n lo _ hlo]
      simp [hlo, wordValueMod, ofNatWord_nat]

omit [NeZero N] in
theorem wordSumFrom_gates (f : Nat → Gated (Word width)) (c : Nat)
    (hf : ∀ k < n, (f k).gates ≤ c) (lo : Nat) :
    (wordSumFrom N n lo f).gates ≤ (n-lo)*(c+14*width) := by
  induction lo using BirdDet.sumFrom_induct n with
  | step lo hlo ih =>
      rw [wordSumFrom]
      simp only [hlo, ↓reduceIte, modAddWord_gates]
      have h := hf lo hlo
      have hs : n-lo = n-(lo+1)+1 := by omega
      nlinarith
  | stop lo hlo =>
      rw [wordSumFrom]
      simp only [hlo, ↓reduceIte]
      exact Nat.zero_le _
end TensorBoundaryBounds.PrimeModularGates

namespace TensorBoundaryBounds.PrimeModularGates
variable {width N : Nat} [NeZero N]

def wordStepEntry (N n i j : Nat) (A F : Nat → Nat → Word width) : Gated (Word width) :=
  let diagonal := wordSumFrom N n (i+1) (fun k => ⟨F k k,0⟩)
  let row := wordSumFrom N n (i+1) (fun k => modMulWords N (F i k) (A k j))
  let negated := modNegWord N diagonal.value
  let product := modMulWords N negated.value (A i j)
  let result := modAddWord N product.value row.value
  ⟨result.value, diagonal.gates+row.gates+negated.gates+product.gates+result.gates⟩

theorem wordStepEntry_reduced (n i j : Nat) (A F : Nat → Nat → Word width)
    (hc : 2*N ≤ 2^width)
    (hF : ∀ i j, wordNat (F i j) < N) :
    wordNat (wordStepEntry N n i j A F).value < N := by
  have hd := wordSumFrom_reduced (n := n) (fun k => (⟨F k k,0⟩ : Gated (Word width)))
    hc (fun k _ => hF k k) (i+1)
  have hr := wordSumFrom_reduced (n := n) (fun k => modMulWords N (F i k) (A k j))
    hc (fun k _ => modMulWords_reduced _ _ (NeZero.pos N) hc (hF i k)) (i+1)
  have hp := NeZero.pos N
  dsimp only [wordStepEntry]
  exact modAddWord_nat_lt _ _ hp hc
    (modMulWords_reduced _ _ hp hc (modNegWord_nat_lt _ hp (by omega) hd)) hr

theorem wordStepEntry_value (n i j : Nat) (A F : Nat → Nat → Word width)
    (hc : 2*N ≤ 2^width)
    (hF : ∀ i j, wordNat (F i j) < N) :
    wordValueMod N (wordStepEntry N n i j A F).value =
      -(BirdDet.sumFrom n (i+1) (fun k => wordValueMod N (F k k))) * wordValueMod N (A i j) +
        BirdDet.sumFrom n (i+1) (fun k => wordValueMod N (F i k)*wordValueMod N (A k j)) := by
  let d := wordSumFrom N n (i+1) (fun k => (⟨F k k,0⟩ : Gated (Word width)))
  let r := wordSumFrom N n (i+1) (fun k => modMulWords N (F i k) (A k j))
  have hd : wordNat d.value < N := wordSumFrom_reduced _ hc (fun k _ => hF k k) (i+1)
  have hr : wordNat r.value < N := wordSumFrom_reduced _ hc
    (fun k _ => modMulWords_reduced _ _ (NeZero.pos N) hc (hF i k)) (i+1)
  have hn := modNegWord_nat_lt d.value (NeZero.pos N) (by have := NeZero.pos N; omega) hd
  have hm := modMulWords_reduced (modNegWord N d.value).value (A i j) (NeZero.pos N) hc hn
  have hdv := wordSumFrom_value (n := n) (fun k => (⟨F k k,0⟩ : Gated (Word width)))
    hc (fun k _ => hF k k) (i+1)
  have hrv := wordSumFrom_value (n := n) (fun k => modMulWords N (F i k) (A k j))
    hc (fun k _ => modMulWords_reduced _ _ (NeZero.pos N) hc (hF i k)) (i+1)
  have hs := BirdDet.sumFrom_congr_below (n := n)
    (fun k => wordValueMod N (modMulWords N (F i k) (A k j)).value)
    (fun k => wordValueMod N (F i k)*wordValueMod N (A k j))
    (fun k _ => modMulWords_value _ _ hc (hF i k)) (i+1)
  change wordValueMod N (modAddWord N (modMulWords N (modNegWord N d.value).value (A i j)).value r.value).value = _
  rw [modAddWord_decoded _ _ hc hm hr, modMulWords_value _ _ hc hn,
    modNegWord_decoded _ hc hd]
  rw [show wordValueMod N d.value = _ from hdv, show wordValueMod N r.value = _ from hrv, hs]

omit [NeZero N] in
 theorem wordStepEntry_gates (n i j : Nat) (A F : Nat → Nat → Word width) :
    (wordStepEntry N n i j A F).gates ≤
      n*(29*width*width+28*width)+29*width*width+24*width+1 := by
  have hd := wordSumFrom_gates (N := N) (n := n)
    (fun k => (⟨F k k,0⟩ : Gated (Word width))) 0 (by intros; exact Nat.le_refl _) (i+1)
  have hr := wordSumFrom_gates (N := N) (n := n)
    (fun k => modMulWords N (F i k) (A k j)) (29*width*width)
    (by intros; simp only [modMulWords_gates]; exact Nat.le_refl _) (i+1)
  have hsub : n-(i+1) ≤ n := Nat.sub_le _ _
  have hd' := hd.trans (Nat.mul_le_mul_right (0+14*width) hsub)
  have hr' := hr.trans (Nat.mul_le_mul_right (29*width*width+14*width) hsub)
  dsimp only [wordStepEntry]
  simp only [modNegWord_gates, modMulWords_gates, modAddWord_gates]
  nlinarith
end TensorBoundaryBounds.PrimeModularGates
