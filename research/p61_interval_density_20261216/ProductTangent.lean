import P61Population

namespace IntervalDensity

def shifts : List ℕ := [0, 2, 4, 5, 6, 7, 8]

def value (q : ℕ) (xs : List ℕ) : ℕ := (xs.map (q - ·)).prod

def slope (q : ℕ) : List ℕ → ℕ
  | [] => 0
  | a :: xs => value q xs + (q-a) * slope q xs

private def scaled (h q : ℕ) (xs : List ℕ) : ℕ := h^xs.length * value q xs

private theorem scaled_cons (h q a : ℕ) (xs : List ℕ) :
    scaled h q (a :: xs) = h * (q-a) * scaled h q xs := by
  simp only [scaled, value, List.length_cons, List.map_cons, List.prod_cons, pow_succ]
  ring

/-- The sum of products obtained by omitting one scaled factor. -/
private def omitted (h q : ℕ) : List ℕ → ℕ
  | [] => 0
  | a :: xs => scaled h q xs + h * (q-a) * omitted h q xs

private theorem omitted_eq (h q : ℕ) (xs : List ℕ) :
    h * omitted h q xs = h^xs.length * slope q xs := by
  induction xs with
  | nil => simp [omitted, slope]
  | cons a xs ih =>
    rw [omitted, scaled, List.length_cons, pow_succ, slope]
    calc
      _ = h * (h^xs.length * value q xs) + h * (q-a) * (h * omitted h q xs) := by ring
      _ = _ := by rw [ih]; ring

private theorem raise (f h q d : ℕ) (xs : List ℕ)
    (inc : ∀ a ∈ xs, h*(q-a) + d ≤ q*(f-a)) :
    scaled h q xs + d * omitted h q xs ≤ scaled q f xs := by
  induction xs with
  | nil => simp [scaled, value, omitted]
  | cons a xs ih =>
    have lead := inc a List.mem_cons_self
    have tail := ih fun b hb => inc b (List.mem_cons_of_mem _ hb)
    rw [scaled_cons, omitted, scaled_cons]
    calc
      _ ≤ (h*(q-a) + d) * (scaled h q xs + d * omitted h q xs) := by
        apply le_of_le_of_eq (Nat.le_add_right _ (d^2 * omitted h q xs))
        ring
      _ ≤ _ := Nat.mul_le_mul lead tail

/-- For a downward change, cap the leading factor at its value before
the change. This avoids paying for a simultaneous drop twice. -/
private theorem lower (f h q d : ℕ) (xs : List ℕ)
    (dec : ∀ a ∈ xs, h*(q-a) ≤ q*(f-a) + d) :
    scaled h q xs ≤ scaled q f xs + d * omitted h q xs := by
  induction xs with
  | nil => simp [scaled, value, omitted]
  | cons a xs ih =>
    have lead := dec a List.mem_cons_self
    have tail := ih fun b hb => dec b (List.mem_cons_of_mem _ hb)
    let r := min (q*(f-a)) (h*(q-a))
    have old : r ≤ h*(q-a) := min_le_right _ _
    have new : r ≤ q*(f-a) := min_le_left _ _
    have cap : h*(q-a) ≤ r + d := by unfold r; omega
    rw [scaled_cons, scaled_cons, omitted]
    calc
      _ ≤ (r + d) * scaled h q xs := Nat.mul_le_mul_right _ cap
      _ = r * scaled h q xs + d * scaled h q xs := by ring
      _ ≤ r * (scaled q f xs + d * omitted h q xs) + d * scaled h q xs :=
        Nat.add_le_add_right (Nat.mul_le_mul_left _ tail) _
      _ = r * scaled q f xs + d * (scaled h q xs + r * omitted h q xs) := by ring
      _ ≤ _ := Nat.add_le_add (Nat.mul_le_mul_right _ new)
        (Nat.mul_le_mul_left _ (Nat.add_le_add_left (Nat.mul_le_mul_right _ old) _))

private theorem compareFactor (f h q a : ℕ) (hi : q ≤ h) (ha : a ≤ q) :
    h*(q-a) + q*f ≤ q*(f-a) + q*h := by
  calc
    _ ≤ h*(q-a) + q*((f-a)+a) :=
      Nat.add_le_add_left (Nat.mul_le_mul_left _ (by omega)) _
    _ = q*(f-a) + (h*(q-a) + a*q) := by ring
    _ ≤ q*(f-a) + (h*(q-a) + a*h) := by gcongr
    _ = _ := by rw [mul_comm a h, ← mul_add, Nat.sub_add_cancel ha, mul_comm h q]

/-- A common supporting line for the seven clipped factors. The bound
also applies to inputs below the largest shift, where the product is zero. -/
theorem tangent (f h q : ℕ) (lo : 8 ≤ q) (hi : q ≤ h) :
    h^7 * value q shifts + q * h^6 * slope q shifts * f ≤
      q^7 * WordEnergy.J f + q * h^6 * slope q shifts * h := by
  have len : shifts.length = 7 := rfl
  have prod : value f shifts = WordEnergy.J f := by
    simp [value, shifts, WordEnergy.J, mul_assoc]
  have weight : omitted h q shifts = h^6 * slope q shifts := by
    apply Nat.eq_of_mul_eq_mul_left (by omega : 0 < h)
    rw [omitted_eq, len]
    ring
  have bound (a : ℕ) (ha : a ∈ shifts) : h*(q-a) + q*f ≤ q*(f-a) + q*h := by
    apply compareFactor f h q a hi
    simp [shifts] at ha
    omega
  have main : scaled h q shifts + q*f * omitted h q shifts ≤
      scaled q f shifts + q*h * omitted h q shifts := by
    rcases le_total (q*h) (q*f) with up | down
    · have plus := raise f h q (q*f - q*h) shifts fun a ha => by
        have := bound a ha
        omega
      rw [Nat.sub_mul] at plus
      have := Nat.mul_le_mul_right (omitted h q shifts) up
      omega
    · have minus := lower f h q (q*h - q*f) shifts fun a ha => by
        have := bound a ha
        omega
      rw [Nat.sub_mul] at minus
      have := Nat.mul_le_mul_right (omitted h q shifts) down
      omega
  rw [scaled, scaled, len, prod, weight] at main
  simpa only [mul_assoc, mul_left_comm, mul_comm] using main

end IntervalDensity
#print axioms IntervalDensity.tangent
