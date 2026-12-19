import Mathlib.Topology.Instances.Real.Lemmas
import Mathlib.Data.Int.Interval
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Linarith

namespace EllipticRank.Prefix
open Filter Topology

abbrev Path := ℕ → ℕ
def Valid (r : Path) := Antitone r ∧ ∀ i, r i % 2 = r 0 % 2
def groupCount (r : Path) (k : ℕ) (i : Fin k) := r i.val
def formCount (r : Path) (k : ℕ) (i : Fin k) := r i.val - r (2*k-1-i.val)
def view (r : Path) (k : ℕ) := (groupCount r k, formCount r k)

-- Lists record one length per cyclic coordinate. d counts divisible lines.
def count (d : ℕ) (l : List ℕ) (i : ℕ) := d + (l.filter (fun a => i < a)).length
def visible (k a : ℕ) := a - 2*(a-k)

theorem restriction (k a : ℕ) : visible k a = min a (2*k-a) := by
  unfold visible
  omega

theorem image_count (k d : ℕ) (l : List ℕ) (i : Fin k) :
    formCount (count d l) k i = (l.filter (fun a => i.val < visible k a)).length := by
  suffices count d l i.val =
      (l.filter (fun a => i.val < visible k a)).length + count d l (2*k-1-i.val) by
    unfold formCount
    omega
  unfold count
  induction l with
  | nil => simp
  | cons a l ih =>
    simp only [restriction] at ih
    simp only [List.filter_cons,decide_eq_true_eq,restriction]
    split_ifs <;> (try simp only [List.length_cons]) <;> omega

theorem recover {r s : Path} (hr : Antitone r) (hs : Antitone s) (k : ℕ) :
    view r k = view s k ↔ ∀ i < 2*k, r i = s i := by
  constructor
  · intro h i hi
    have a := congrArg Prod.fst h
    have b := congrArg Prod.snd h
    change groupCount r k = groupCount s k at a
    change formCount r k = formCount s k at b
    by_cases e : i < k
    · exact congrFun a ⟨i,e⟩
    let j : Fin k := ⟨2*k-1-i,by omega⟩
    have eq : 2*k-1-j.val = i := by dsimp [j]; omega
    have h1 : r j.val = s j.val := congrFun a j
    have h2 := congrFun b j
    rw [formCount,formCount,eq] at h2
    have le : j.val ≤ i := by omega
    have := hr le
    have := hs le
    omega
  · intro h
    apply Prod.ext
    · funext i
      exact h i.val (by omega)
    · funext i
      change formCount r k i = formCount s k i
      rw [formCount,formCount,h i.val (by omega),h (2*k-1-i.val) (by omega)]

def closeAt (r : Path) (n : ℕ) : Path := fun i => if i < n then r i else r 0 % 2

theorem closed {r : Path} (hr : Valid r) (n : ℕ) : Valid (closeAt r n) := by
  constructor
  · intro i j hij
    have := hr.1 hij
    have lo : r 0 % 2 ≤ r i := (hr.2 i).symm.le.trans (Nat.mod_le _ _)
    unfold closeAt
    split_ifs <;> omega
  · intro i
    have := hr.2 i
    unfold closeAt
    split_ifs <;> omega

open scoped Classical in
noncomputable def freq (R : ℤ → Path) (s : Path) (H : ℕ) : ℝ :=
  (((Finset.Ioo (-(H : ℤ)) (H : ℤ)).filter (fun d => d ≠ 0 ∧ R d = s)).card : ℝ) / (2*H)

def Law (R : ℤ → Path) (p : ℕ → ℝ) (q : ℕ → ℕ → ℝ) :=
  ∀ s : Path, Valid s → ∀ n : ℕ, (∀ i ≥ n, s i = s 0 % 2) →
    Tendsto (freq R s) atTop (𝓝 (p (s 0) * ∏ i ∈ Finset.range n, q (s i) (s (i+1))))

variable {R : ℤ → Path} {p : ℕ → ℝ} {q : ℕ → ℕ → ℝ} {rank : ℤ → ℕ}

theorem match_low (law : Law R p q) (hp : ∀ i, 0 < p i)
    (hq : ∀ i j, j ≤ i → j%2 = i%2 → 0 < q i j)
    (kum : ∀ d, d ≠ 0 → ∀ i, rank d ≤ R d i)
    {r : Path} (hr : Valid r) (k : ℕ) :
    ∃ d, d ≠ 0 ∧ rank d ≤ r 0 % 2 ∧ ∀ j ≤ k, view (R d) j = view r j := by
  classical
  let s := closeAt r (2*k)
  have hs : Valid s := closed hr _
  have tail : ∀ i ≥ 2*k, s i = s 0 % 2 := by
    intro i hi
    dsimp [s,closeAt]
    split_ifs <;> omega
  have pos : 0 < p (s 0) * ∏ i ∈ Finset.range (2*k), q (s i) (s (i+1)) :=
    mul_pos (hp _) (Finset.prod_pos fun i _ => hq _ _ (hs.1 (Nat.le_succ i))
      ((hs.2 _).trans (hs.2 _).symm))
  obtain ⟨H,h⟩ := ((law s hs _ tail).eventually (lt_mem_nhds pos)).exists
  let t := (Finset.Ioo (-(H : ℤ)) (H : ℤ)).filter (fun d => d ≠ 0 ∧ R d = s)
  change 0 < (t.card : ℝ) / (2*H) at h
  have ht : t.Nonempty := by
    by_contra he
    simp [Finset.not_nonempty_iff_eq_empty.mp he] at h
  obtain ⟨d,hd⟩ := ht
  obtain ⟨hd0,he⟩ := (Finset.mem_filter.mp hd).2
  refine ⟨d,hd0,?_,?_⟩
  · simpa [he,s,closeAt] using kum d hd0 (2*k)
  · intro j hj
    rw [he,recover hs.1 hr.1]
    intro i hi
    exact ite_eq_left (show i < 2*k by omega)

theorem adaptive (law : Law R p q) (hp : ∀ i, 0 < p i)
    (hq : ∀ i j, j ≤ i → j%2 = i%2 → 0 < q i j)
    (kum : ∀ d, d ≠ 0 → ∀ i, rank d ≤ R d i)
    (lower : Path → ℕ) (sound : ∀ d, d ≠ 0 → lower (R d) ≤ rank d)
    {r : Path} (hr : Valid r)
    (halts : ∃ k, ∀ s, (∀ j ≤ k, view s j = view r j) → lower s = lower r) :
    lower r ≤ r 0 % 2 := by
  obtain ⟨k,hk⟩ := halts
  obtain ⟨d,hd,hle,he⟩ := match_low law hp hq kum hr k
  exact (hk _ he).symm.le.trans ((sound d hd).trans hle)

theorem sharp (k : ℕ) (hk : 0 < k) :
    ∃ r s : Path, Valid r ∧ Valid s ∧ (∀ i < 2*k-1, r i = s i) ∧ view r k ≠ view s k := by
  let u : Path := fun _ => 2
  have valid : Valid u := ⟨fun _ _ _ => le_rfl,fun _ => rfl⟩
  have a := closed valid (2*k-1)
  have b := closed valid (2*k)
  refine ⟨_,_,a,b,?_,?_⟩
  · intro i hi
    rw [closeAt,closeAt,ite_eq_left hi,ite_eq_left (by omega)]
  · intro eq
    have h := (recover a.1 b.1 k).mp eq (2*k-1) (by omega)
    simp [closeAt,u,show 2*k-1 < 2*k by omega] at h

end EllipticRank.Prefix
