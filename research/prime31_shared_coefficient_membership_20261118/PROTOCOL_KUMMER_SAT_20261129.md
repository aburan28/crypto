# Prime31 balanced Kummer/S3 SAT ladder

Frozen 2026-11-29 before implementation, isolated B2/B3 grader output, formula
generation, or solver rows. This is a local, Git-only experiment under the
owner instruction to ignore object-storage checkpointing. Every result is
`[pcc:unverified]`; no row is registered evidence and no speedup is claimed by
this protocol.

## Question and falsifiable hypothesis

The frozen public predicate asks whether eight independently signed points,
one selected from each weighted slot, sum to the public target on the ordinary
Prime31 curve. The existing exact selector circuit carries eight signs, eight
ordinates, and a seven-addition Jacobian chain. Its selected B4 rows did not
finish under 900 seconds and 16 GiB.

The candidate quotient removes every sign and ordinate from the SAT instance.
It represents a point only by its class in `E/{+1,-1}`: finite abscissa or the
identity. Seven exact local Kummer additions are arranged as a balanced binary
tree and constrained by Semaev's third summation polynomial, with explicit
identity and cancellation branches.

The hypothesis is:

> This quotient and contraction order preserve the exact eight-slot relation,
> while reducing solver work enough that a selected B2/B3 ladder completes and
> grows more slowly than the generic `B^4` four-plus-four frontier; the same
> trend then survives a held-out B4 rung.

It is falsified for this implementation/solver/cap combination by failed
equivalence, an invalid replay, a forbidden transfer, a resource stop before
the advancement gate, growth at or above the frozen `B^4` threshold, or failure
to reproduce the trend at B4. A timeout or OOM is an engineering stop, not a
lower bound on SAT, Kummer formulations, or index calculus.

## Frozen public instance family

- Curve: `y^2 = x^3 + 847514846 x + 2087444724` over
  `p = 2^31 - 1 = 2147483647`.
- Prime subgroup order: `2147446831`; generator
  `(625037715, 2100627251)`.
- Ordered slot weights: `[1,3,5,7,11,13,17,19]` over the existing canonical
  factor base.
- Natural-target seed: `0x7738423442383231`.
- Existing typed relation schema: `prime31.selector-relation/v1`, exactly eight
  ordered nonempty slot domains of equal size and one finite public target.
- Development rungs: B2 then B3. Held-out rung: B4.
- At each rung the selected controls are planted index `00` and the lowest
  natural panel index labelled negative by the isolated exact grader. Only the
  case ID, public relation, and final zero/nonzero label may cross the isolation
  boundary. Multiplicities, witnesses, pair tables, and half tables may not
  enter a candidate process.

The isolated grader uses generic four-plus-four enumeration. It is a truth and
cost control, not a candidate backend. Its formal work is two tables of
`(2B)^4` ordered half words, plus target lookups.

## Exact candidate semantics

For a Kummer state `K`, write `K = O` for infinity and `x(K)` for a canonical
field word when finite. A local ternary relation `AddK(L,R,P)` is true exactly
in these disjoint cases:

1. `L=O`, `R=O`, and `P=O`;
2. `L=O`, `R` finite, `P` finite, and `x(P)=x(R)`;
3. `R=O`, `L` finite, `P` finite, and `x(P)=x(L)`;
4. `L,R` finite, `P=O`, and `x(L)=x(R)`;
5. all three are finite and `S3(x(L),x(R),x(P))=0`.

For `y^2=x^3+a x+b`, the frozen convention is

```text
S3(u,v,w) = (u-v)^2 w^2
             - 2 ((u+v)(uv+a) + 2b) w
             + (uv-a)^2 - 4b(u+v).
```

Every free field word is canonical in `[0,p)`, and an infinity state must have
an all-zero abscissa. Leaves are finite selected public abscissae. Six internal
states are existential Boolean inputs. The seven relations are

```text
k01 = leaf0 + leaf1       k23 = leaf2 + leaf3
k45 = leaf4 + leaf5       k67 = leaf6 + leaf7
k03 = k01 + k23           k47 = k45 + k67
target-class = k03 + k47
```

where `target-class` is finite with the public target abscissa. The quotient
predicate asks for the target class, not its sign. If the tree realizes `-Q`,
negating all eight leaf representatives realizes `Q`. After SAT, an independent
affine verifier enumerates the 256 sign vectors in lexicographic mask order and
must recover the first vector summing the decoded indices to the exact public
target. Sign enumeration is post-solve witness recovery; it is never supplied
to the SAT solver.

The Boolean lowering must use the existing carry-save multiplication and
Mersenne end-around reduction. It must allocate all selector and internal-state
inputs before auxiliary gates so the external wrappers can return one complete
semantic prefix. It must emit strict ordinary DIMACS and CryptoMiniSat XOR
DIMACS from one gate graph.

## Automatic contraction screen

Before solver rows, source code enumerates all 429 full binary
parenthesizations of the eight ordered leaves. For each shape it records:

- 15 vertices, 14 edges, seven local relations, and six existential states;
- maximum and summed leaf depth;
- Sethi-Ullman live-state number;
- maximum frontier-state bits and the corresponding log2 cut-rank upper bound,
  charging 32 bits per finite/infinity Kummer state;
- local algebraic degree (two in each abscissa and four total), exact field
  operation counts, Boolean gates/clauses/XOR rows, and formula bytes;
- exact precision growth, frozen to zero because all arithmetic is canonical
  in `F_p`.

The solver candidate is selected without outcome data by the tuple
`(maximum leaf depth, summed leaf depth, canonical shape string)`. For eight
leaves this must select the displayed perfect balanced tree. Any discrepancy is
an implementation failure and blocks solving. Other shapes are structural
controls only; no solver-shape cherry-picking is allowed.

## Correctness and mutation gates

All gates below must pass before an isolated Prime31 grader or solver row.

1. Exhaust every canonical Kummer-state triple on `y^2=x^3+2x+3` over
   `F_31`, including infinity. The Boolean `AddK` result must equal an
   independent affine definition obtained by lifting both input classes and
   trying both signs.
2. On an independently constructed B2 toy eight-slot relation over `F_31`,
   enumerate all 256 index words and all 256 sign vectors. Dynamic composition
   of the five-case Kummer relation must match exact affine target reachability
   for every index word.
3. A planted semantic assignment must satisfy every Boolean gate and assertion,
   and independent 256-mask recovery must replay the exact affine target.
4. Mutations of a selector, each class of internal abscissa/infinity bit, the
   target, an omitted model bit, a contradictory model bit, and a gate output
   must be rejected. At least one cancellation-to-infinity and one
   identity-propagation witness must be covered.
5. Negating any public slot representative changes ordinates but not the
   rendered Kummer formula. This proves the encoder does not consume leaf
   ordinates after validation.
6. CNF and XNF renderings must parse strictly, be deterministic, and agree on
   the same gate graph. All forbidden counters must be zero.

The local relation exhaust plus tree composition is the family-invariant proof
obligation for this bounded experiment. It does not prove a solver complexity
bound.

## Controls and measured quantities

The candidate is compared with:

- the existing exact full-coordinate selector encoding on the same relation;
  formula statistics and the already frozen B4 outcomes are reused, not rerun;
- the isolated generic four-plus-four truth grader, including its exact half
  word counts and measured wall/RSS;
- the Kummer topology screen above.

For every candidate formula record variables, AND gates, XOR gates, assertions,
ordinary clauses, XOR rows, formula bytes, semantic selector bits, existential
state bits, local relations, exact field additions/negations/multiplications/
zero tests, word muxes, generation wall/CPU/RSS, and forbidden counters.

For every solve record status, exit, wall/CPU/RSS, conflicts, decisions,
propagations, solver/formula/source hashes, complete semantic prefix when SAT,
sign masks tried during post-solve recovery, and independent affine replay.
Missing counters are `null`, never zero by inference.

## Solvers, resources, order, and stops

Fresh single-threaded processes use the already source-pinned external wrapper:

1. CryptoMiniSat 5.8.0-rust1 on CNF-XOR;
2. CryptoMiniSat 5.8.0-rust1 on ordinary CNF;
3. CaDiCaL through cadical-sys 0.8.0 on ordinary CNF.

Each case has a 180-second wall cap, 8 GiB virtual-memory cap, and
100,000,000-conflict request. The exact GNU Time executable is hash-bound. No
same-row retry, cap raise, option tuning, alternate seed, or formula mutation is
authorized.

Within each rung and arm run planted-00 before the selected natural negative.
An arm stops after one OOM, two consecutive selected-row timeouts, a missed
planted row, an invalid SAT model/replay, or a solver/process error. A global
implementation failure stops every arm.

## Advancement and held-out decision

An arm advances from B2 to B3 only if both B2 rows complete with the isolated
labels, every SAT row replays, and all forbidden counters are zero.

An arm advances from B3 to held-out B4 only if the same conditions hold at B3
and both of these ratios are strictly below `(3/2)^4 = 5.0625` on the selected
negative row:

```text
max(1, B3 conflicts)    / max(1, B2 conflicts)
max(1, B3 propagations) / max(1, B2 propagations)
```

The analogous formula-variable and rendered-constraint ratios must also be
below 5.0625. At least one arm must qualify; only qualifying arms may see B4.

The candidate is promoted beyond this bounded experiment only if a qualifying
arm completes both held-out B4 controls and its B4/B3 negative-row conflict and
propagation ratios are each strictly below `(4/3)^4 = 3.160493827...`. Formula
shrinkage alone, a planted-only success, or one fast SAT witness is not a pass.

Even a pass establishes only a bounded oracle trend. Before any Prime31/B31 or
index-calculus claim, the quotient family invariant must be written generally,
then witness extraction, relation probability, duplicate handling, relation
collection, sparse linear algebra, preprocessing, memory, and cold/64/1024
target costs must be inserted into the complete model against generic MITM,
shared BSGS, and matched rho. No B6/B8/B12/B16/B31 run is authorized here.

## Custody and reporting

Source, protocols, selected public relations, compact formulas or deterministic
formula manifests, solver records, resource records, replay receipts, topology
scores, decisions, and reports are committed to Git. Raw artifacts too large
for ordinary Git are deterministically compressed/split with hashes and
reassembly instructions before publication. A failed push blocks the next
rung. No S3/AWS checkpoint or custody claim is made.

Reports must distinguish mathematical rejection, implementation failure,
bounded engineering stop, and open question. They must preserve unsuccessful
rows and cannot turn `UNKNOWN`, timeout, OOM, or unchecked UNSAT into a negative
mathematical result.
