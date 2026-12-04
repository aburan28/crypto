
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

## Appendix I (2026-12-02): semantic triviality — why the fixed-target theorem is not a semantic statement

For a fixed target `R` the solution set is a single pair `(x1*, x2*)` (at most
a handful). Every lower-bound technique in this campaign is a function of the
solution set:

- fooling sets are subsets of 1-entries (here O(1) entries);
- the support/rectangle bound counts gates against supports (unchanged, but it
  only yields `b/3`-scale bounds via the input split);
- bramble order counts hits on connected subgraphs (the graph is fixed by the
  constructor, not by the solution);
- separator rank bounds `rank M` (here `M` has O(1) ones, so `rank = O(1)`).

Hence **no semantic invariant can prove `tw >= b/2`**: the object is
semantically trivial, and the theorem is irreducibly a statement about the
*poly-time constructor* `R -> network` — i.e. a uniform circuit lower bound.
This is the sharpest form of the obstruction and the reason the literal
statement (refuted by the tw-0 singleton network, Appendix G) has a meaningful
uniform version that is not a statement about a fixed network at all.

The *universal* relation (target free) has `2^b` solutions and does admit
semantic methods: the separator-rank argument gives `tw >= b/3`, and that
arithmetic is machine-checked (`Obstruction.rank_cap`).

### Measurement: the universal S3 network

`Relation::S3Universal` (all three abscissae free and small, `P1+P2+P3=O`),
validated by brute force at b=8 (512 assignments, 9 positives, 0 mismatches):

| b | free bits | edges | lower | min-degree | min-fill |
|---|---:|---:|---:|---:|---:|
| 8 | 12 | 2,692 | 23 | 111 | 86 |
| 12 | 18 | 3,576 | 30 | 188 | 167 |

The fixed-target `semaev-s3-smallx` measures 22/31 lower at the same sizes, so
making the target a variable barely moves the measured width — and the b/3
rank bound (2.7 at b=8) is far below the measured 23. The b/3 theorem is
correct but weak; the gap between it and b/2 is the *uniformity* of the
fixed-target construction, not an arithmetic slack in the technique.

## Appendix J (2026-12-02): five techniques, one missing lemma

**Flattening rank.** For the fixed-target relation take the predicate tensor
over `(x1 | x2, aux)`. The witness determines the inputs, so every column
`(x2, aux)` admits at most one row `x1`; the rows are disjoint and
`rank M = 2^w` (`w = b/2`). A bag `S` factors `M = sum_{s in 2^S} F_A(α,s)
F_B(β,s)`, so `rank M <= 2^{|S|}` and `|S| >= |I_A|` for every bag that
separates `x1`'s bits from the rest; symmetrically `|S| >= |I_B|`.

**One lemma.** With `|I_A| + |I_B| + |I_S| = b` and `|I_S| <= |S|`:

    |S| >= max(|I_A|, |I_B|)  and  |S| >= |I_S|  =>  3 |S| >= b.

The entire gap to `b/2` is the input bits *inside* the separator. So the goal
is equivalent to:

> **Group-separation lemma.** In a parsimonious, poly-constructible
> decomposition network, a balanced separator of minimum size can be chosen
> with `|I_S| = 0`.

If it holds, the rank argument gives `|S| >= b/2` at once. The lopsided
escape is exactly its failure mode: a separator carrying `~b/3` input bits
satisfies every invariant while keeping `|S| ~ b/3`. Slice rank does not help —
it needs the bag to separate the three input groups, the same condition, and
degenerates to the same `b/3`.

**Technique census (all reduce to the lemma).**

| technique | bound without the lemma | with `|I_S| = 0` |
|---|---|---|
| fooling set / protocol | `b/4` | `b/2` |
| support / rectangle | `b/3` | `b/2` |
| bramble / minor | obstructed | — |
| separator rank | `b/3` | `b/2` |
| slice / flattening rank | `b/3` | `b/2` |

So the campaign's open problem has collapsed from "find a new invariant" to
"prove or refute one lemma about separators of parsimonious decomposition
networks". A refutation of the lemma would not itself give the oracle, but it
would explain why every invariant is capped; a proof would establish
`tw >= b/2`.
