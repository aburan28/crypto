
## Appendix F (2026-12-02): the obstruction, machine-checked

`Obstruction.lean` (Lean 4 core, no Mathlib) proves the arithmetic and
combinatorial core of Appendices D–E. All five theorems audit to
`[propext, Quot.sound]` — no `sorryAx`.

| theorem | statement |
|---|---|
| `min_le_half` | `a + b ≤ B → 2 * min a b ≤ B` |
| `fooling_witness` | for every `m ≥ 1` there is an instance with total budget `4m` satisfying `a + b ≤ 4m` and `2t + 2 ≥ min a b`, yet `2t < 4m` — the fooling-set technique cannot force `t ≥ B/2` |
| `support_witness` | same for the support/size technique (`s ≤ B`, `3t + 2 ≥ s`, `2t < B`) |
| `support_combine` | `2t + 2 ≥ m → m + t ≥ s → 3t + 2 ≥ s` |
| `rectangle_core` | `4 * (x * y) ≤ (x + y)^2` (AM–GM behind `m ≤ k s^2 / 4`) |

Reproduce with `lean Obstruction.lean` (Lean 4.36, `import Init.Omega`).

## Appendix G (2026-12-02): the literal statement is false; the uniform one is the open problem

"`tw >= b/2` for networks that must compute the decomposition relation" needs
a uniformity condition, and without one it is refuted.

**Refutation (non-uniform).** Fix the target `R`. Its solution set is the
singleton `{(x1*, x2*)}` (at most two pairs, and generically one). A network
whose variables are the 2b free bits, with one **unary** constraint per bit
fixing it to its solution value, expresses exactly this relation. Unary
constraints add no edges to the primal graph, so its treewidth is 0. Hence
`tw >= b/2` is false for semantic networks in general.

**The meaningful statement.** Restrict to networks constructible in
`poly(b)` time from `(R, curve)`. Then a family with `tw < b/2` would, by
exact contraction, give a `2^{b/2 - epsilon}` decomposition oracle — i.e. a
sub-√r oracle of exactly the kind this campaign has been trying to build.
Proving the uniform statement is therefore equivalent to a circuit lower
bound for the decomposition problem, and remains open; refuting it means
building the oracle.

**Consequence for the goal.** The literal formulation admits a trivial
refutation (above). The formulation worth attacking is the uniform one, and
that is not a statement about a fixed network at all — it is the circuit
lower bound. This also explains why all the campaign's lower-bound attempts
had to reason about *a particular construction*: only construction-specific
statements are both true and provable with current techniques.

### Rectangle counting lemma (Mathlib)

`RectangleLemma.lean` closes the remaining combinatorial gap in the
support/size obstruction, using the cached Mathlib build:

| theorem | statement |
|---|---|
| `card_cells_le` | cells `(block, i, j)` with `block < k`, `i ∈ X`, `j ∈ Y` number at most `k * |X| * |Y|` |
| `amgm` | `4 * (x * y) ≤ (x + y)^2` |
| `rectangle` | `4 * |C| ≤ k * (|X| + |Y|)^2` |

Axiom audit: `[propext, Classical.choice, Quot.sound]` — no `sorryAx`.
Reproduce with `lake env lean RectangleLemma.lean` inside a project carrying
Mathlib. With support `s = |X| + |Y|` this is `|C| ≤ k s^2 / 4`, the bound
that forces a side with `≥ n/3` gates to have support `≥ 2√(n/(3k))`.
