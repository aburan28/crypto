import Std

/-! Each edge in a matching loses zero, one or two incidence equations.
The two entries of a mask indicate which endpoint incidences are removed. -/
namespace IncidenceRange

abbrev Mask := Bool × Bool

def omitted : List Mask → Nat
  | [] => 0
  | (a,b) :: rest => a.toNat + b.toNat + omitted rest

def touched : List Mask → Nat
  | [] => 0
  | (a,b) :: rest => (a || b).toNat + touched rest

theorem bounds (l : List Mask) :
    touched l ≤ l.length ∧ touched l ≤ omitted l ∧ omitted l ≤ 2*touched l := by
  induction l with
  | nil => simp [touched, omitted]
  | cons e rest ih =>
    rcases e with ⟨a,b⟩
    cases a <;> cases b <;> simp [touched, omitted] <;> omega

theorem attainable (m k h : Nat) :
    (∃ l : List Mask, l.length = m ∧ omitted l = k ∧ touched l = h) ↔
      h ≤ m ∧ h ≤ k ∧ k ≤ 2*h := by
  constructor
  · rintro ⟨l,rfl,rfl,rfl⟩
    exact bounds l
  · induction m generalizing k h with
    | zero =>
      intro h₀
      exact ⟨[],rfl,by simp [omitted]; omega,by simp [touched]; omega⟩
    | succ m ih =>
      intro hb
      by_cases hm : h ≤ m
      · obtain ⟨l,hl,hk,ht⟩ := ih k h (by omega)
        exact ⟨(false,false)::l,by simp [hl],by simp [omitted,hk],by simp [touched,ht]⟩
      · by_cases single : k = h
        · obtain ⟨l,hl,hk,ht⟩ := ih m m (by omega)
          refine ⟨(true,false)::l,by simp [hl],?_,?_⟩
          · simp [omitted,hk]; omega
          · simp [touched,ht]; omega
        · obtain ⟨l,hl,hk,ht⟩ := ih (k-2) m (by omega)
          refine ⟨(true,true)::l,by simp [hl],?_,?_⟩
          · simp [omitted,hk]; omega
          · simp [touched,ht]; omega

#print axioms bounds
#print axioms attainable
end IncidenceRange
