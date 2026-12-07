/-
  Door4FromFibres.lean — the door-4 chain as one Lean implication.

  From fibre bounds to "door 1 closed", with every remaining input an
  explicit hypothesis:

    fibre bounds on the rectangles of kind `Good`          (the form (star))
    + the rectangle bound on the other rectangles           (the dispatches)
    + a monochromatic cover by `cover` rectangles
    + `cover ≤ 2 ^ (w + 1)`                                (hbridge)
    + the relation has `2 ^ (2 * b)` points                (|M_p| = 2^(2b))
    ⟹  door 1 is closed: `¬ (w ≤ b / 3)`.

  The links, each a Lean theorem: RectangleFibre.rectangle_bound_of_fibres
  (a non-degenerate monochromatic rectangle has at most `2 ^ (b + 2eps)`
  points), RectangleFibre.cover_ge_of_covered (so `cover ≥ 2 ^ (b - 2eps)`:
  the `hNC` hypothesis of Door4Chain), Door4Chain.door4_chain.

  In the split model, `rel s t` reads "(s, t) is a point of M_p": the
  side assignments `s`, `t` carry the x-, y- and z-bits of their side,
  and `rel` holds when the glued triple satisfies z = x * y mod p. The
  hypotheses that stay:

    * `hcard` — M_p has one point per pair (x, y): 2 ^ (2b) points.
    * `hfib` — the anti-concentration form (star) at the cubes
      `{s} × β` and `α × {t}`, with `d` the number of free opposite bits
      and `l` the pattern size, for the monochromatic rectangles of kind
      `Good` (outside the degenerate families D1-D4). This is hScale
      (through the Azuma bound and MartingaleChain's assembly arithmetic).
    * `hdisp` — the rectangle bound `2 ^ (b + 2 * eps)` for the
      monochromatic rectangles that are not `Good`: the D1-D4 dispatches
      (D1's injectivity is in Door4Chain; the D2-D4 counting is not in
      Lean).
    * `hmono`, `hcover` — the rectangles cover the relation and lie in
      it: BridgeSep gives them for a network with a tree decomposition.
    * `hbridge` — the size of the cover: BridgeSep gives `2 ^ (w + 1)`.

  Checked with Door4Chain.olean and RectangleFibre.olean compiled first
  (see the header of BridgeSep.lean for the commands). Audit:
  door4_from_fibres_audit.log.
-/

import Door4Chain
import RectangleFibre

open Classical Door4Chain RectangleFibre

namespace Door4FromFibres

variable {α β : Type*} [Fintype α] [Fintype β]

/-- **Door 1 is closed, from fibre bounds on the `Good` rectangles and
dispatch bounds on the others.** See the file header. -/
theorem door1_closed_of_fibres (rel : α → β → Prop) (Good : Finset α → Finset β → Prop)
    (b d l eps w cover : ℕ) (hl : d - l = b / 2) (heps : 4 * eps ≤ b) (hb : 8 ≤ b)
    (hcard : (points rel).card = 2 ^ (2 * b))
    (hfib : ∀ S T, Good S T → (∀ s ∈ S, ∀ t ∈ T, rel s t) →
      ((∀ s ∈ S, (completes rel s).card ≤ 2 ^ (d - l + eps)) ∧
        (∀ t ∈ T, (completesLeft rel t).card ≤ 2 ^ (d - l + eps))))
    (hdisp : ∀ S T, ¬ Good S T → (∀ s ∈ S, ∀ t ∈ T, rel s t) →
      S.card * T.card ≤ 2 ^ (b + 2 * eps))
    (S : Fin cover → Finset α) (T : Fin cover → Finset β)
    (hmono : ∀ i, ∀ s ∈ S i, ∀ t ∈ T i, rel s t)
    (hcover : ∀ s t, rel s t → ∃ i, s ∈ S i ∧ t ∈ T i)
    (hbridge : cover ≤ 2 ^ (w + 1)) :
    ¬ (w ≤ b / 3) := by
  have hbe : 2 * eps ≤ b := by omega
  have hNC : 2 ^ (b - 2 * eps) ≤ cover := by
    refine cover_ge_of_covered rel hbe hcard S T hcover fun i => ?_
    by_cases hg : Good (S i) (T i)
    · obtain ⟨h1, h2⟩ := hfib (S i) (T i) hg (hmono i)
      exact rectangle_bound_of_fibres rel (S i) (T i) b d l eps hl (hmono i) h1 h2
    · exact hdisp (S i) (T i) hg (hmono i)
  exact door4_chain b eps w cover hNC hbridge heps hb

end Door4FromFibres
