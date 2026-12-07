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

namespace TensorBoundaryBounds.PrimeModularGates
variable {width N : Nat}

def wordArrayGet (n : Nat) (A : Array (Word width)) (i j : Nat) : Word width :=
  A.getD (n*i+j) (ofNatWord width 0)

theorem wordArrayGet_value (n : Nat) (A : Array (Word width)) (i j : Nat) :
    wordValueMod N (wordArrayGet n A i j) =
      BirdDet.get n (A.map (wordValueMod N)) i j := by
  simp only [wordArrayGet, BirdDet.get, Array.getD_eq_getD_getElem?, Array.getElem?_map]
  cases h : A[n*i+j]? <;> simp [wordValueMod, ofNatWord_nat]

theorem wordArrayGet_reduced [NeZero N] (n : Nat) (A : Array (Word width))
    (hA : ∀ k : Fin A.size, wordNat A[k] < N) (i j : Nat) :
    wordNat (wordArrayGet n A i j) < N := by
  by_cases h : n*i+j < A.size
  · simpa [wordArrayGet, Array.getD, h] using hA ⟨n*i+j,h⟩
  · simpa [wordArrayGet, Array.getD, h, ofNatWord_nat] using NeZero.pos N
end TensorBoundaryBounds.PrimeModularGates

namespace TensorBoundaryBounds.PrimeModularGates
variable {width N n : Nat}

def wordMaterializedStep (N : Nat) (A F : Vector (Word width) (n*n)) :
    Gated (Vector (Word width) (n*n)) :=
  let entries := Vector.ofFn fun k : Fin (n*n) =>
    wordStepEntry N n k.divNat k.modNat (wordArrayGet n A.toArray) (wordArrayGet n F.toArray)
  ⟨entries.map Gated.value, ∑ k : Fin (n*n), (entries.get k).gates⟩

theorem wordMaterializedStep_value [NeZero N] (A F : Vector (Word width) (n*n))
    (hc : 2*N ≤ 2^width) (hF : ∀ i j, wordNat (wordArrayGet n F.toArray i j) < N) :
    (wordMaterializedStep N A F).value.map (wordValueMod N) =
      BirdDet.materializedStep (A.map (wordValueMod N)) (F.map (wordValueMod N)) := by
  simp only [wordMaterializedStep, Vector.map_ofFn, BirdDet.materializedStep]
  congr 1
  funext k
  have h := wordStepEntry_value n k.divNat k.modNat
    (wordArrayGet n A.toArray) (wordArrayGet n F.toArray) hc hF
  simpa only [wordArrayGet_value, BirdDet.stepEntry_eq, Vector.toArray_map, Function.comp_apply] using h

theorem wordMaterializedStep_reduced [NeZero N] (A F : Vector (Word width) (n*n))
    (hc : 2*N ≤ 2^width) (hF : ∀ i j, wordNat (wordArrayGet n F.toArray i j) < N) (i j : Nat) :
    wordNat (wordArrayGet n (wordMaterializedStep N A F).value.toArray i j) < N := by
  apply wordArrayGet_reduced
  intro k
  have hk : k.val < n*n := by simpa using k.isLt
  let k' : Fin (n*n) := ⟨k.val,hk⟩
  have h := wordStepEntry_reduced n k'.divNat k'.modNat
    (wordArrayGet n A.toArray) (wordArrayGet n F.toArray) hc hF
  change wordNat ((wordMaterializedStep N A F).value.get k') < N
  simpa [wordMaterializedStep, Vector.get, Fin.cast, k', Function.comp_apply] using h

theorem wordMaterializedStep_gates (A F : Vector (Word width) (n*n)) :
    (wordMaterializedStep N A F).gates ≤
      n*n*(n*(29*width*width+28*width)+29*width*width+24*width+1) := by
  have h : (∑ k : Fin (n*n),
      (wordStepEntry N n k.divNat k.modNat (wordArrayGet n A.toArray) (wordArrayGet n F.toArray)).gates) ≤
      n*n*(n*(29*width*width+28*width)+29*width*width+24*width+1) := calc
    _ ≤ ∑ _k : Fin (n*n), (n*(29*width*width+28*width)+29*width*width+24*width+1) :=
      Finset.sum_le_sum (fun k _ => wordStepEntry_gates n k.divNat k.modNat _ _)
    _ = _ := by simp
  simpa [wordMaterializedStep, Vector.get, Fin.cast] using h
end TensorBoundaryBounds.PrimeModularGates

namespace TensorBoundaryBounds.PrimeModularGates
variable {width N n : Nat}

def wordMaterializedIter (N : Nat) (A : Vector (Word width) (n*n)) : Nat → Gated (Vector (Word width) (n*n))
  | 0 => ⟨A,0⟩
  | t+1 =>
      let old := wordMaterializedIter N A t
      let next := wordMaterializedStep N A old.value
      ⟨next.value,old.gates+next.gates⟩

theorem wordMaterializedIter_reduced [NeZero N] (A : Vector (Word width) (n*n))
    (hc : 2*N ≤ 2^width) (hA : ∀ i j, wordNat (wordArrayGet n A.toArray i j) < N) (t : Nat) :
    ∀ i j, wordNat (wordArrayGet n (wordMaterializedIter N A t).value.toArray i j) < N := by
  induction t with
  | zero => exact hA
  | succ t ih =>
      exact wordMaterializedStep_reduced A (wordMaterializedIter N A t).value hc ih

theorem wordMaterializedIter_value [NeZero N] (A : Vector (Word width) (n*n))
    (hc : 2*N ≤ 2^width) (hA : ∀ i j, wordNat (wordArrayGet n A.toArray i j) < N) (t : Nat) :
    (wordMaterializedIter N A t).value.map (wordValueMod N) =
      (BirdDet.materializedStep (A.map (wordValueMod N)))^[t] (A.map (wordValueMod N)) := by
  induction t with
  | zero => rfl
  | succ t ih =>
      have h := wordMaterializedStep_value A (wordMaterializedIter N A t).value hc
        (wordMaterializedIter_reduced A hc hA t)
      simpa only [wordMaterializedIter, ih, Function.iterate_succ_apply'] using h

theorem wordMaterializedIter_gates (A : Vector (Word width) (n*n)) (t : Nat) :
    (wordMaterializedIter N A t).gates ≤
      t*(n*n)*(n*(29*width*width+28*width)+29*width*width+24*width+1) := by
  induction t with
  | zero => simp [wordMaterializedIter]
  | succ t ih =>
      have hs := wordMaterializedStep_gates (N := N) A (wordMaterializedIter N A t).value
      dsimp only [wordMaterializedIter]
      nlinarith
end TensorBoundaryBounds.PrimeModularGates

namespace TensorBoundaryBounds.PrimeModularGates
variable {width N n : Nat}

def wordMaterializedDet (N : Nat) : {n : Nat} → Vector (Word width) (n*n) → Gated (Word width)
  | 0, _ => ⟨ofNatWord width 1,0⟩
  | k+1, A =>
      let state := wordMaterializedIter N A k
      let neg := modNegWord N (ofNatWord width 1)
      let sign := powWordBits N neg.value (encode (Nat.size k) k)
      let result := modMulWords N sign.value (wordArrayGet (k+1) state.value.toArray 0 0)
      ⟨result.value,state.gates+neg.gates+sign.gates+result.gates⟩

theorem wordMaterializedDet_reduced (A : Vector (Word width) (n*n))
    (hN : 1<N) (hc : 2*N ≤ 2^width) :
    wordNat (wordMaterializedDet N A).value < N := by
  have hone : wordNat (ofNatWord width 1) < N := by rw [oneWord_nat hN hc]; exact hN
  have hn := modNegWord_nat_lt (ofNatWord width 1) (by omega : 0<N) (by omega) hone
  cases n with
  | zero => exact hone
  | succ k =>
      exact modMulWords_reduced _ _ (by omega) hc
        (powWordBits_reduced _ _ hN hc hn)

theorem wordMaterializedDet_value [NeZero N] (A : Vector (Word width) (n*n))
    (hN : 1<N) (hc : 2*N ≤ 2^width)
    (hA : ∀ i j, wordNat (wordArrayGet n A.toArray i j) < N) :
    wordValueMod N (wordMaterializedDet N A).value = BirdDet.materializedDet (A.map (wordValueMod N)) := by
  have hone : wordNat (ofNatWord width 1) < N := by rw [oneWord_nat hN hc]; exact hN
  have hval : wordValueMod N (ofNatWord width 1) = 1 := by simp [wordValueMod, oneWord_nat hN hc]
  have hn := modNegWord_nat_lt (ofNatWord width 1) (by omega : 0<N) (by omega) hone
  cases n with
  | zero => exact hval
  | succ k =>
      have hp := powWordBits_reduced (modNegWord N (ofNatWord width 1)).value
        (encode (Nat.size k) k) hN hc hn
      have hi := wordMaterializedIter_value A hc hA k
      dsimp only [wordMaterializedDet, BirdDet.materializedDet]
      rw [modMulWords_value _ _ hc hp, powWordBits_value _ _ hN hc hn,
        modNegWord_decoded _ hc hone, hval, encode_mod,
        Nat.mod_eq_of_lt (Nat.lt_size_self k), wordArrayGet_value,
        ← Vector.toArray_map, hi]

theorem wordMaterializedDet_gates (A : Vector (Word width) (n*n)) :
    (wordMaterializedDet N A).gates ≤
      n^3*(n*(29*width*width+28*width)+29*width*width+24*width+1)+
        (58*width*width+3*width)*n+29*width*width+10*width+1 := by
  cases n with
  | zero => simp [wordMaterializedDet]
  | succ k =>
      let E := (k+1)*(29*width*width+28*width)+29*width*width+24*width+1
      have hi := wordMaterializedIter_gates (N := N) A k
      have hi' : (wordMaterializedIter N A k).gates ≤ (k+1)^3*E :=
        hi.trans (Nat.mul_le_mul_right E (by nlinarith))
      have hk : Nat.size k ≤ k+1 := (Nat.size_le.mpr k.lt_two_pow_self).trans (Nat.le_succ k)
      have hp := Nat.mul_le_mul_left (58*width*width+3*width) hk
      dsimp only [wordMaterializedDet]
      simp only [modNegWord_gates, powWordBits_gates, encode_length, modMulWords_gates]
      dsimp only [E] at hi'
      omega
end TensorBoundaryBounds.PrimeModularGates

namespace TensorBoundaryBounds.PrimeModularGates
variable {width N n : Nat}

def wordReplacedRow (A : Vector (Word width) (n*n)) (i j : Fin n) : Vector (Word width) (n*n) :=
  Vector.ofFn fun k => if k.divNat = j then
    (if k.modNat = i then ofNatWord width 1 else ofNatWord width 0)
    else wordArrayGet n A.toArray k.divNat k.modNat

theorem wordReplacedRow_value (A : Vector (Word width) (n*n)) (i j : Fin n)
    (hN : 1<N) (hc : 2*N ≤ 2^width) :
    (wordReplacedRow A i j).map (wordValueMod N) = Vector.ofFn (fun k : Fin (n*n) =>
      ((Matrix.ofArray (A.map (wordValueMod N)).toArray (A.map (wordValueMod N)).size_toArray).updateRow
        j (Pi.single i 1)) k.divNat k.modNat) := by
  have h1 : wordValueMod N (ofNatWord width 1) = 1 := by simp [wordValueMod, oneWord_nat hN hc]
  have h0 : wordValueMod N (ofNatWord width 0) = 0 := by simp [wordValueMod, ofNatWord_nat]
  simp only [wordReplacedRow, Vector.map_ofFn]
  congr 1
  funext k
  simp only [Function.comp_apply, apply_ite, h1, h0, wordArrayGet_value,
    Matrix.updateRow_apply, Pi.single_apply, Vector.toArray_map, Matrix.ofArray_eq_of_getD, BirdDet.get_eq]
  split_ifs <;> simp_all [eq_comm]

theorem wordReplacedRow_reduced [NeZero N] (A : Vector (Word width) (n*n)) (i j : Fin n)
    (hN : 1<N) (hc : 2*N ≤ 2^width)
    (hA : ∀ i j, wordNat (wordArrayGet n A.toArray i j) < N) (a b : Nat) :
    wordNat (wordArrayGet n (wordReplacedRow A i j).toArray a b) < N := by
  apply wordArrayGet_reduced
  intro k
  have hk : k.val < n*n := by simpa using k.isLt
  let k' : Fin (n*n) := ⟨k.val,hk⟩
  change wordNat ((wordReplacedRow A i j).get k') < N
  have h : wordNat (if k'.divNat = j then
      (if k'.modNat = i then ofNatWord width 1 else ofNatWord width 0)
      else wordArrayGet n A.toArray k'.divNat k'.modNat) < N := by
    split_ifs
    · simpa [oneWord_nat hN hc] using hN
    · simpa [ofNatWord_nat] using NeZero.pos N
    · exact hA _ _
  simpa [wordReplacedRow, Vector.get, Fin.cast, k'] using h
end TensorBoundaryBounds.PrimeModularGates

namespace TensorBoundaryBounds.PrimeModularGates
variable {width N n : Nat}

def wordMaterializedAdjugate (N : Nat) (A : Vector (Word width) (n*n)) :
    Gated (Vector (Word width) (n*n)) :=
  let entries := Vector.ofFn fun k : Fin (n*n) =>
    wordMaterializedDet N (wordReplacedRow A k.divNat k.modNat)
  ⟨entries.map Gated.value, ∑ k : Fin (n*n), (entries.get k).gates⟩

theorem wordMaterializedAdjugate_value [NeZero N] (A : Vector (Word width) (n*n))
    (hN : 1<N) (hc : 2*N ≤ 2^width)
    (hA : ∀ i j, wordNat (wordArrayGet n A.toArray i j) < N) :
    (wordMaterializedAdjugate N A).value.map (wordValueMod N) =
      BirdDet.materializedAdjugate (A.map (wordValueMod N)) := by
  simp only [wordMaterializedAdjugate, Vector.map_ofFn, BirdDet.materializedAdjugate]
  congr 1
  funext k
  have h := wordMaterializedDet_value (wordReplacedRow A k.divNat k.modNat) hN hc
    (wordReplacedRow_reduced A k.divNat k.modNat hN hc hA)
  rw [wordReplacedRow_value A k.divNat k.modNat hN hc] at h
  simpa only [Function.comp_apply] using h

theorem wordMaterializedAdjugate_reduced [NeZero N] (A : Vector (Word width) (n*n))
    (hN : 1<N) (hc : 2*N ≤ 2^width) (i j : Nat) :
    wordNat (wordArrayGet n (wordMaterializedAdjugate N A).value.toArray i j) < N := by
  apply wordArrayGet_reduced
  intro k
  have hk : k.val < n*n := by simpa using k.isLt
  let k' : Fin (n*n) := ⟨k.val,hk⟩
  change wordNat ((wordMaterializedAdjugate N A).value.get k') < N
  have h := wordMaterializedDet_reduced (wordReplacedRow A k'.divNat k'.modNat) hN hc
  simpa [wordMaterializedAdjugate, Vector.get, Fin.cast, k'] using h

theorem wordMaterializedAdjugate_gates (A : Vector (Word width) (n*n)) :
    (wordMaterializedAdjugate N A).gates ≤ n*n*
      (n^3*(n*(29*width*width+28*width)+29*width*width+24*width+1)+
        (58*width*width+3*width)*n+29*width*width+10*width+1) := by
  have h : (∑ k : Fin (n*n), (wordMaterializedDet N (wordReplacedRow A k.divNat k.modNat)).gates) ≤ n*n*
      (n^3*(n*(29*width*width+28*width)+29*width*width+24*width+1)+
        (58*width*width+3*width)*n+29*width*width+10*width+1) := calc
    _ ≤ ∑ _k : Fin (n*n), (n^3*(n*(29*width*width+28*width)+29*width*width+24*width+1)+
        (58*width*width+3*width)*n+29*width*width+10*width+1) :=
      Finset.sum_le_sum (fun k _ => wordMaterializedDet_gates (N := N) (wordReplacedRow A k.divNat k.modNat))
    _ = _ := by simp
  simpa [wordMaterializedAdjugate, Vector.get, Fin.cast] using h
end TensorBoundaryBounds.PrimeModularGates

namespace TensorBoundaryBounds.PrimeModularGates
variable {width N n : Nat}

def wordMaterializedInverse (N : Nat) (A : Vector (Word width) (n*n)) :
    Gated (Option (Vector (Word width) (n*n))) :=
  let d := wordMaterializedDet N A
  let zero := zeroWord d.value
  if zero.value = true then ⟨none,d.gates+zero.gates⟩ else
    let inv := fermatInverseWord N d.value
    let adj := wordMaterializedAdjugate N A
    let entries := Vector.ofFn fun k : Fin (n*n) =>
      modMulWords N inv.value (wordArrayGet n adj.value.toArray k.divNat k.modNat)
    ⟨some (entries.map Gated.value),d.gates+zero.gates+inv.gates+adj.gates+
      ∑ k : Fin (n*n), (entries.get k).gates⟩

theorem wordMaterializedInverse_value [NeZero N] [Fact N.Prime]
    (A : Vector (Word width) (n*n)) (hc : 2*N ≤ 2^width)
    (hA : ∀ i j, wordNat (wordArrayGet n A.toArray i j) < N) :
    (wordMaterializedInverse N A).value.map (fun I => I.map (wordValueMod N)) =
      BirdDet.materializedInverse (A.map (wordValueMod N)) := by
  have hN := (Fact.out : N.Prime).one_lt
  have hd := wordMaterializedDet_reduced A hN hc
  have hdv := wordMaterializedDet_value A hN hc hA
  have hz : (zeroWord (wordMaterializedDet N A).value).value = true ↔
      BirdDet.materializedDet (A.map (wordValueMod N)) = 0 := by
    rw [zeroWord_correct, ← reducedWord_zero_iff _ hd, hdv]
  have ha := wordMaterializedAdjugate_value A hN hc hA
  have hi := fermatInverseWord_reduced (wordMaterializedDet N A).value hc hd
  dsimp only [wordMaterializedInverse, BirdDet.materializedInverse]
  by_cases hzero : BirdDet.materializedDet (A.map (wordValueMod N)) = 0
  · have htest := hz.mpr hzero
    simp only [htest, hzero, ↓reduceIte, Option.map_none]
  · have htest : (zeroWord (wordMaterializedDet N A).value).value ≠ true := fun h => hzero (hz.mp h)
    simp only [htest, hzero, Bool.false_eq_true, ↓reduceIte]
    have hnonzero : wordValueMod N (wordMaterializedDet N A).value ≠ 0 := by rwa [hdv]
    simp only [Option.map_some, Vector.map_ofFn]
    congr 1
    congr 1
    funext k
    simp only [Function.comp_apply, Matrix.smul_apply, smul_eq_mul]
    rw [modMulWords_value _ _ hc hi, fermatInverseWord_value _ hc hd hnonzero, hdv,
      wordArrayGet_value, ← Vector.toArray_map, ha]
    simp only [Matrix.ofArray_eq_of_getD, BirdDet.get_eq, Matrix.of_apply]

theorem wordMaterializedInverse_gates (A : Vector (Word width) (n*n)) :
    (wordMaterializedInverse N A).gates ≤
      (n*n+1)*(n^3*(n*(29*width*width+28*width)+29*width*width+24*width+1)+
        (58*width*width+3*width)*n+29*width*width+10*width+1)+
      (58*width*width+3*width)*Nat.size (N-2)+n*n*(29*width*width)+width+1 := by
  let D := n^3*(n*(29*width*width+28*width)+29*width*width+24*width+1)+
    (58*width*width+3*width)*n+29*width*width+10*width+1
  have hd := wordMaterializedDet_gates (N := N) A
  have ha := wordMaterializedAdjugate_gates (N := N) A
  have hs : (wordMaterializedDet N A).gates+(wordMaterializedAdjugate N A).gates ≤ (n*n+1)*D := by
    dsimp only [D]
    nlinarith
  have hd' : (wordMaterializedDet N A).gates ≤ (n*n+1)*D :=
    hd.trans (Nat.le_mul_of_pos_left _ (by omega))
  dsimp only [wordMaterializedInverse]
  split_ifs
  · simp only [zeroWord_gates]
    dsimp only [D] at hd'
    omega
  · simp only [zeroWord_gates, fermatInverseWord_gates]
    have hb : (wordMaterializedDet N A).gates+(width+1)+
        (58*width*width+3*width)*Nat.size (N-2)+(wordMaterializedAdjugate N A).gates+
        n*n*(29*width*width) ≤ (n*n+1)*D+
        (58*width*width+3*width)*Nat.size (N-2)+n*n*(29*width*width)+width+1 := by omega
    simpa [Vector.get, Fin.cast, D] using hb
end TensorBoundaryBounds.PrimeModularGates

namespace TensorBoundaryBounds.MatrixCertificate
open PrimeModularGates
variable {width N n : Nat} [NeZero N] [Fact N.Prime]

theorem wordMaterializedInverse_certificate (A I : Vector (Word width) (n*n))
    (hc : 2*N ≤ 2^width) (hA : ∀ i j, wordNat (wordArrayGet n A.toArray i j) < N)
    (h : (wordMaterializedInverse N A).value = some I) :
    inverseCheck (Matrix.ofArray (A.map (wordValueMod N)).toArray (A.map (wordValueMod N)).size_toArray)
      (Matrix.ofArray (I.map (wordValueMod N)).toArray (I.map (wordValueMod N)).size_toArray) = true ∧
    (wordMaterializedInverse N A).gates ≤
      (n*n+1)*(n^3*(n*(29*width*width+28*width)+29*width*width+24*width+1)+
        (58*width*width+3*width)*n+29*width*width+10*width+1)+
      (58*width*width+3*width)*Nat.size (N-2)+n*n*(29*width*width)+width+1 := by
  refine ⟨?_, wordMaterializedInverse_gates A⟩
  have hv := wordMaterializedInverse_value A hc hA
  rw [h] at hv
  have hs := BirdDet.materializedInverse_sound (A.map (wordValueMod N))
    (I.map (wordValueMod N)) hv.symm
  exact decide_eq_true_eq.mpr hs
end TensorBoundaryBounds.MatrixCertificate
