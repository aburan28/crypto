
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

## Appendix H (2026-12-02): the separator-rank technique, and its cap

**The bound.** In a tree decomposition, a bag `S` splits the variables into
`A, B`; the relation matrix satisfies
`M[α, β] = Σ_{s ∈ 2^S} F_A(α, s) · F_B(β, s)`, a sum of at most `2^{|S|}`
rank-one terms, so `rank M ≤ 2^{|S|}` and `tw ≥ log2 rank M`.

**The universal relation (target free) gives a new bound.** Take the relation
`R = P1 + P2` with the target `R` as a variable. Every solution determines
both operands and all intermediate values, and the witness determines the
inputs, so the projected solution matrix has rank `2^{max(|I_A|, |I_B|)}`
(rows indexed by the input bits on one side; each column admits at most one
row). Hence `|S| ≥ max(|I_A|, |I_B|) ≥ (b − |I_S|)/2`, and since
`|I_S| ≤ |S|`, **`3 |S| ≥ b`, i.e. `tw ≥ b/3`.** This is strictly stronger
than the `b/4` floor, for the universal object.

**The cap on the fixed-target object.** For the oracle, `R` is a constant: the
solution set is a single pair, the matrix has `O(1)` ones, and `rank M = O(1)`
— the bound is vacuous. This is the fourth technique to be capped on the
fixed-target relation, and the cap is the same phenomenon in a new guise: the
target-fixed relation is sparse, so every partition-based invariant sees a
tiny matrix.

Technique summary for the fixed-target relation:

| technique | best bound | capped by |
|---|---|---|
| fooling set / protocol | `b/4` | `min(|I_A|,|I_B|) ≤ b/2` (input split), protocol factor 2 |
| support / size (rectangle) | `b/3` | support `≤ b`, plus the `1/3` from `3t ≥ s` |
| bramble / minor | — | universal input hitters; colliding paths |
| separator rank | vacuous | fixed-target sparsity (`rank = O(1)`) |

For the *universal* relation the rank technique gives the campaign's best
rigorous bound: **`tw ≥ b/3`**.
