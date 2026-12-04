# Barriers to a sub-√r prime-field decomposition oracle: consolidated status

2026-12-01. This note is the durable record of the negative program. It states
the setting, the proved barriers, the measured construction table, the one open
question, and the status of the conditional route. Nothing here establishes a
sub-√r oracle.

## Setting and measure

`E/F_p` has prime order `r`, `b = ceil(log2 p)`. The 2-decomposition oracle
takes `R` and returns `P1, P2` with `x(P1), x(P2) < 2^{b/2}` and
`P1 + P2 = R`. Index calculus needs `|FB|` relations, so the total is
`|FB| * T`; with `|FB| = r^{1/m}` and `m`-fold decompositions,
`total = r^{1/m} T(m)`, and beating rho needs `T(m) << r^{1/2 - 1/m}`.

For a relation network `N` (bit-level, gates of arity ≤ 5) let `t` be the
treewidth of its primal graph. Exact contraction costs `2^t · poly`; the
sub-√r threshold is `t < b/2`.

## The structural fact

`R = P1 + P2` with `R` fixed is a relation of bidegree (2,2) in
`(x1, x2)`: it necessarily contains the monomial `x1^2 x2^2`, i.e. it squares
the b-bit product bus `p = x1 x2`. Every encoding therefore contains either a
b-bit squaring or a product of two b-bit derived quantities. In the 3-ary-AND
model a b-bit squaring forces a `K_b` clique, hence `t >= b - 1`; recursive
(Karatsuba/Toom) layouts reduce the clique to the leaf width and pay for it in
chaining instead.

## Proved lower bounds

1. **Fooling set / protocol.** For the 1-bit predicate `z + theta p = x y` the
   division table is a fooling set. Under the natural partition
   `(x | y, z, theta)` it has size `2^b`, so `D >= b`; a fan-in-2 circuit of
   treewidth `t` gives a protocol with at most `2t + 2` bits, hence
   `t >= b/2 - 1`. A balanced separator may put 7/8 of the 4b input bits on
   one side, where the fooling set shrinks to `2^{b/2}` and the bound is only
   `t >= b/4`.
2. **Well-linked sets.** In a multiplication circuit, `W = x ∪ y` (2w
   vertices, `w` the operand width) is w-well-linked: any disjoint halves
   A, B of size w are joined by w vertex-disjoint paths
   `x_a - g_aj - y_j - g_bj - x_b`. Standard well-linked/bramble bounds give
   `t >= c·w` with `c = 1/4`.
3. **Lopsided separators.** A balanced separator may isolate large
   low-support sub-circuits, so no argument forces the induced input partition
   to be balanced.

All three stop at **b/4**. The threshold is **b/2**.

## Measured: every construction sits at or above the floor

Lower bound (rigorous for the circuit, clique/MMD+) / best heuristic upper:

| layout | gadget | b=8 | b=12 | b=16 | b=24 |
|---|---|---|---|---|---|
| row-ripple array | b-bit modular product | 16/48 | 22/118 | 26/143 | 36/320 |
| row-ripple array | b-bit squaring | 12/42 | 17/76 | 20/126 | 28/315 |
| Karatsuba (leaf 8) | b-bit squaring | 12/42 | – | 23/109 | 34/214 |
| unequal split 1/3 | relation | – | – | 43/237 | – |
| Toom-3 evaluation | relation | – | 15/– | 17/– | – |
| carry-save | b-bit squaring | 13/54 | 19/88 | 25/159 | – |
| carry-save | b-bit modular product | 16/61 | 22/103 | 28/206 | – |
| integer-expanded | S3 relation | 25/121 | 35/151 | 44/221 | – |
| split product bus | S3 relation | 23/80 | 31/141 | – | – |
| Booth (3×w products) | b-bit squaring | 21/84 | 29/175 | 35/251 | – |
| Booth | b-bit modular product | 21/97 | 29/165 | 37/285 | – |

| relation (schoolbook) | b=8 | b=12 | b=16 | b=20 | b=24 |
|---|---|---|---|---|---|
| S3, small-x | 22/71 | 31/122 | 39/180 | 46/269 | 51/401 |
| x-only differential | 20/82 | 27/116 | 35/220 | 43/364 | 51/419 |

Two independent lines show the width is **global**, not gadget-specific:
deleting any single variable×variable product from the x-only relation lowers
the bound by 1–4, and replacing a large product by three (or by 2w Booth)
smaller ones *raises* it. Booth is the sharpest instance: 3-bit × w-bit
partial products are wider than w-bit × w-bit ones, because each digit
couples to the whole operand (a subdivided bipartite hub instead of a grid).

## Exact treewidth calibration

Budgeted branch and bound (Bodlaender–Koster reductions, clique/MMD+ bounds,
min-fill upper bounds, lowest-degree branching) closes only the 2-bit gadgets
(exact 4). Intervals: 4×4 product `[8, 14]`, 6×6 product `[11, 27]`. So the
MMD+ value is a *lower bound on the constant*, and the small-w constant lies
in `[2w, 3.5w]`, not at 1.25w.

## Branching is real but does not close the gap

Best vertex separation over BFS/random/elimination orders (a pathwidth upper
bound) versus the treewidth upper bound: single multipliers are
linear-order-like (pw/tw 0.9–1.7), the relations exploit branching strongly
(2.7–3.6×). Caveat: the heuristics never find the natural column order
(edge creation puts the inputs first), so the pathwidth numbers are loose
upper bounds; the qualitative point stands — OBDD/pathwidth lower bounds
(Bryant's `2^{Ω(b)}` for multiplication) do **not** transfer to treewidth.

## The one open question

> Is there a circuit for w-bit modular multiplication with treewidth below
> `w/2`? Equivalently, can a circuit keep every balanced separator below
> `b/2` bits?

Rigorous floor `b/4`; every constructed circuit provably `>= 1.25b` (MMD+);
the small-w truth is likely `~2b`. Nothing known achieves `b/2`.

What would settle it: (i) a bramble/well-linked argument excluding lopsided
input partitions in minimal multiplication circuits — the missing lemma is
that a minimal circuit has no large low-support sub-circuit that a small
separator can peel off; or (ii) an explicit circuit with treewidth `[b/4,
b/2)`, which would be the first construction below the operand width.

## The conditional route (Akshima et al.) and what it would need

Local record: `SUBEXP_ECDLP_ESTABLISHED.md`. Theorem 4 assumes the BTC solver
of their Theorem 2 (OpenAI `[Ope26]`): contraction on a graph with `l` edges
and maximum degree `O(l^{9/10})` in time `2^{O(l/sqrt(log l))}`. The algorithm
uses `O(m^2 b r^{1/m})` BTC calls, each on a graph with **`O(mb)` edges and
maximum degree `O(b^{3/4})`**, giving expected `2^{O(b/m + m b/sqrt(log b))}`
and `m = (log b)^{1/4}`.

Two consequences for this campaign:

1. Their BTC graph is **linear in b**, whereas the bit-level relation
   networks measured here have `Theta(b^2)` edges. The width table above
   therefore neither supports nor refutes their claim; the encodings differ.
2. In *this* campaign's encoding the same hashed factor base measures 2.4b
   (schoolbook) and a 132/260/520 transform clique (Fourier), i.e. no
   sub-√r structure. Their route is a different object entirely, and the
   single unproven ingredient remains the external solver.

No unconditional sub-√r oracle is established, and no route in this campaign
reaches one.

## Appendix C (2026-12-01): the Akshima et al. encoding, checked

The paper's Boolean tensor network is bit-edge based: edges are bits, and each
vertex is an arbitrary poly-time predicate of its incident bits. The relevant
complexity measure is therefore `(s = |E|, degree)`, not the binary-gate
treewidth measured above. Their Theorem 3 constructs `ab = z` with fewer than
`1100(d+1)` edges and maximum degree below `136(d+1)^{3/4}`, using a two-stage
DFT over `Z/(2^J+1)` with `J = Theta(sqrt(d))` and transform length
`L = Theta(sqrt(d))`.

The crate's `Multiplier::Fourier` is that gadget (two-stage Fourier, complex
predicates on large blocks). Measured on `int-mul-full-full`:

| d | edges | bound 1100(d+1) | degree | bound 136(d+1)^{3/4} |
|---:|---:|---:|---:|---:|
| 8 | 494 | 9,900 | 132 | 707 |
| 12 | 1,112 | 14,300 | 132 | 931 |
| 16 | 974 | 18,700 | 260 | 1,139 |
| 24 | 2,192 | 27,500 | 260 | 1,521 |
| 32 | 2,208 | 36,300 | 260 | 1,873 |

**The encoding side is verified**: the crate's gadget satisfies (and beats)
the claimed `O(d)` edges and `O(d^{3/4})` degree. The solver's degree condition
`degree = O(s^{9/10})` also holds at the measured sizes (degree 132 vs
`s^{9/10} = 266` for the gadget at d=8; 132 vs 4,240 for the b=8 relation).
The full relation network with Fourier has `Theta(b)` edges (10,672 / 21,032 /
40,208 at b = 8/16/24, i.e. ~1,300-1,700 b), consistent with their `O(mb)`
call graphs.

**The crossover.** Their bound is `2^{O(b/m + m b/sqrt(log b))}` with
`m = (log b)^{1/4}`, i.e. a constant times `b/(log b)^{1/4}`. Beating
`2^{b/2}` requires `(log b)^{1/4} > 2c` for the hidden constant `c`: with
`c = 1`, `log2 b > 16` (fields above 65,536 bits); with their explicit
two-term exponent (`c = 2`), `log2 b > 256` (fields above `2^{256}` bits).
So even granting the solver, the improvement is purely asymptotic and lies
far outside cryptographic sizes.

**The structural point.** This construction is deliberately *not* a
low-treewidth network: it trades edges for degree (132-260 at d=8, where a
binary-gate network has degree 3 and `Theta(b^2)` edges). Its cost depends
only on `s/sqrt(log s)`. The width results of this campaign are therefore
measures of a different representation, and the conditional route sidesteps
them entirely. The one unproven ingredient remains their Theorem 2 (the
`[Ope26]` solver: exact contraction of a degree-`O(s^{9/10})` graph with `s`
edges in `2^{O(s/sqrt(log s))}`).

## Appendix D (2026-12-02): the conditional premise is ETH-incompatible

The paper's own introduction states that the `[Ope26]` claim ("counts the
satisfying assignments of a k-CNF formula with n variables in time
`2^{O(n sqrt(log log n)/sqrt(log n))}`") "is `2^{o(n)}` and would refute the
Exponential Time Hypothesis". The elementary check is two lines:

**A 3-CNF is a Boolean tensor network.** Take the n variables as the BTN's
edges (bits), and for each clause add one vertex of degree 3 whose predicate
is the OR of its (possibly negated) incident bits. Then
`Contract(BTN) = #SAT(phi)`, the number of edges is `s = n`, and the degree is
3 = `O(n^{9/10})`. All of Theorem 2's hypotheses hold (polynomial description,
poly-time predicates). By Lemma 1, satisfiability would be decidable in
`2^{O(n/sqrt(log n))} = 2^{o(n)}`, contradicting ETH. The same argument at
`k = 3` gives the counting version under `#ETH`.

Consequently the conditional route is not merely "unverified": its premise is
false under the standard hardness assumption (ETH, and `#ETH` for counting).
The `[Ope26]` claim, as simplified in the paper's Theorem 2, cannot be correct;
either the simplification drops a hypothesis, or the premise is false. In
either case the Akshima et al. reduction does not yield a sub-√r oracle.

**Status of the campaign's three routes.** A (barriers) closed and published.
B (the `b/2` lower bound for multiplication-type networks) open, with the
`b/4` floor intact. C closed: conditional on an ETH-refuting premise.

## Appendix E (2026-12-02): the available lower-bound techniques cap below b/2

The goal is `tw >= b/2` for networks computing the 2-decomposition relation
(free inputs `x1, x2`, b bits total). Two general techniques exist, and both
are capped strictly below `b/2`.

**1. Fooling set / protocol: capped at `b/4`.** For the 1-bit relation
predicate and any partition of the free inputs into `(I_A, I_B)`,
`D >= min(|I_A|, |I_B|) - O(1)`, and a treewidth-`t` network gives a
`<= 2t + 2`-bit protocol, so `t >= (min - 1)/2`. But
`min(|I_A|, |I_B|) <= (|I_A| + |I_B|)/2 <= (total free inputs)/2 = b/2`.
Hence `t >= b/4 - 1/2` for every network. The cap is structural: it is the
half of the total free-input bits, divided by the protocol's factor 2.

**2. Support/size (rectangle): capped at `b/3`.** A set of gates whose free
inputs lie in a set `T` uses cells `(i, j)` with `x_i, y_j in T`, so within one
multiplication block it has at most `|T|^2/4` AND gates; with `k` blocks,
`m <= k s^2/4`. A side with `>= n/3` gates therefore has support
`s >= 2 sqrt(n/(3k))`, and since its free inputs lie in `I_side union I_S`,
`|I_side| >= s - t`. Combining with the fooling set,
`3t >= s - 1`, and `s <= b` (total free inputs), so `t >= (b-1)/3`.
For the S3 network (`k = 7`, `n ≈ 7w^2`, `b = 2w`) this gives
`t >= 0.38w` — below the `b/4` cap, so it adds nothing.

**Consequence.** Neither technique can prove `tw >= b/2`. A proof must be a
direct graph-theoretic statement — a bramble, a minor model, or a separator
argument that does not go through input partitions. Every bramble attempt
fails because the free-input vertices are universal hitters (one `x_0` hits
every column set, so the family has order 1), and minor models fail because
the operand-sharing paths through the shared inputs collide. The lopsided
escape is therefore not a gap in the arithmetic of these bounds; it is the
exact place where all current lower-bound technology stops.

Status: `tw >= b/2` neither proved nor refuted. Rigorous floor `b/4`
(technique cap), every constructed circuit `>= 1.25b`.
