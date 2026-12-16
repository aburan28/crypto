import Reads
import ECDLP.L92_Look
import ECDLP.L71_Shift

namespace LiteralLayout
open ECDLP.L92 Factoring.Aux.Copied.PLib

/-- The final segment reads array six in order, with offsets starting at one. -/
private theorem lastPair (n : ℕ) (hn : 2 ≤ n) :
    ∃ ps : List (ℕ × ℕ), probesL n = ps ++ [(6, n-1), (6, n)] ∧
      ps.length = 7*n-2 := by
  have tail : seg 6 n = seg 6 (n-2) ++ [(6, n-1), (6, n)] := by
    obtain ⟨m, hm⟩ := Nat.exists_eq_add_of_le hn
    rw [Nat.add_comm] at hm
    subst n
    simp only [show m + 2 = m + 1 + 1 from rfl, Nat.add_sub_cancel,
      show m + 1 + 1 - 2 = m by omega, seg, List.range_succ, List.map_append,
      List.map_cons, List.map_nil, List.append_assoc, List.cons_append, List.nil_append,
      Nat.add_comm 1 m, Nat.add_comm 1 (m+1)]
  let ps := seg 0 n ++ seg 1 n ++ seg 2 n ++ seg 4 n ++ seg 5 n ++ seg 9 n ++ seg 6 (n-2)
  have eq : probesL n = ps ++ [(6, n-1), (6, n)] := by
    simp only [probesL, tail, ps, List.append_assoc]
  have len := length_probesL n
  rw [eq, List.length_append] at len
  change ps.length + 2 = 7*n at len
  exact ⟨ps, eq, by omega⟩

/-- Both children occupy space in the flat layout, whatever answers they store. -/
private theorem suffixBound (ps tail : List (ℕ × ℕ)) (b : ℕ)
    (h : ∀ f, b ≤ weight ((dtree tail f).shift 1400)) (f : List Bool → ℕ) :
    b * 2 ^ ps.length ≤ weight ((dtree (ps ++ tail) f).shift 1400) := by
  induction ps generalizing f with
  | nil => simpa using h f
  | cons p ps ih =>
    obtain ⟨a,i⟩ := p
    have left := ih (fun bs => f (false :: bs))
    have right := ih (fun bs => f (true :: bs))
    simp only [List.length_cons, Nat.pow_succ, ← Nat.mul_assoc, List.cons_append,
      dtree, Cmd.shift, weight]
    omega

/-- Retain the last two levels of the shifted probe tree for length n. -/
theorem finalLevels (n : ℕ) (hn : 2 ≤ n) (f : List Bool → ℕ) :
    1410 * (3*n-1) * 2^(7*n-2) ≤ weight ((dtree (probesL n) f).shift 1400) := by
  obtain ⟨ps, eq, len⟩ := lastPair n hn
  rw [eq, ← len]
  refine suffixBound ps _ _ ?_ f
  intro g
  simp only [dtree, Cmd.shift, weight]
  omega

end LiteralLayout

#print axioms LiteralLayout.finalLevels
