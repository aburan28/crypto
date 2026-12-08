# BTMS1 constrained high-carry factorization

Frozen: 2026-12-08T09:19:27Z, before implementation and before every audit
command

Status: deterministic structural experiment; no SAT or proof-checker call

## Question

Does replacing only the final-column carry predicate in each schoolbook row,

```text
MAJ(x, h, d)  ->  h AND (x OR d),
```

lower the strict Boolean tensor-network score after canonical local
normalization? Here `x` is the accumulated high bit, `h` is the row's high
partial product and `d` is the incoming row carry. The replacement is not a
general majority identity: it is admitted only where the schoolbook state
implies `x AND d => h`. `[pcc:unverified]`

This is a representation experiment. It does not use SAT per relation, alter
the multiplication truth table, or claim an index-calculus improvement.

## Sources checked

- The shared research-KB MCP was not loaded. The required repository fallback
  `scripts/research-kb status` returned `research-kb: no executable found`.
  The local lead-atlas entry point was also absent from this sparse checkout.
  These access failures are not evidence of novelty.
- [`../PROTOCOL.md`](../PROTOCOL.md) records the prior primary-source review:
  Akshima et al.'s parsimonious multiplier, SAT treewidth and exact-synthesis
  encodings, maintained Percy/mockturtle sources, and Bryant's multiplication
  representation lower bound.
- [`../../multiplication_treewidth_bounds_20261201/README.md`](../../multiplication_treewidth_bounds_20261201/README.md)
  reports that schoolbook, Karatsuba, carry-save, Booth and split-bus layouts
  all remain above the target width, and warns that a local gadget replacement
  usually does not change the global operand-sharing obstruction.
- [`../../karatsuba_treewidth_20261130/README.md`](../../karatsuba_treewidth_20261130/README.md)
  shows that fewer edges need not imply lower width.
- [`../../p31_frontier_revalidation_20261204/STATUS.md`](../../p31_frontier_revalidation_20261204/STATUS.md)
  keeps a globally different multiplier network open while closing another
  parameter sweep.
- [`../../prime_ic_elimination_20261101/RANK1_QUOTIENT_RESULT.md`](../../prime_ic_elimination_20261101/RANK1_QUOTIENT_RESULT.md)
  distinguishes useful exact alias engineering from an exponent or complete
  relation-cost result.

No reviewed record evaluates this exact guarded final-column factorization.
That is a search-scope statement, not a novelty claim. `[pcc:unverified]`

## Family invariant

Let the operands be `A` and `B`, each `w` bits. Before row `r`, where
`1 <= r < w`, the accumulated word equals

```text
A * (B mod 2^r).
```

At the final column `c = w - 1`:

1. `x` is bit `w+r-1` of that accumulated product. If the top bit of `A`
   is zero, then `A < 2^(w-1)` and `B mod 2^r < 2^r`, so the product is
   strictly below `2^(w+r-1)`. Therefore `x` implies the top bit of `A`.
2. `d` is the carry generated while adding row `r`. If bit `r` of `B` is
   zero, every partial product in that row is zero. Starting from carry zero,
   `MAJ(x, 0, d) = x AND d` keeps every row carry zero. Therefore `d`
   implies bit `r` of `B`.
3. `h` is exactly the conjunction of those two operand bits. Consequently
   `x AND d => h`.

For Boolean `x,h,d`,

```text
MAJ(x,h,d) = (x AND h) OR (x AND d) OR (h AND d).
```

Under `x AND d => h`, the middle term is absorbed by the other two, giving
`h AND (x OR d)`. The native controls must enumerate all eight Boolean triples,
reject the forbidden triple `(1,0,1)`, and exhaustively check the three
structural implications above on every admitted width. This written argument
and finite control are producer evidence, not independently verified standing.
`[pcc:unverified]`

## Frozen construction

Generate both networks from the same typed canonical schoolbook builder:

- **baseline:** the registered `BTMS1` shift/add multiplier;
- **candidate:** the same network, except each row's final `MAJ3(x,h,d)` is
  emitted as `OR2(x,d)` followed by `AND2(h,or)`.

The existing fixed slot budget has `2(w-1)` padding slots; the candidate uses
only `w-1` of them. Apply the already committed local semantic normalizer to
both arms before scoring. This removes constant special cases without hiding
the added binary factor. Recompute shared and strict elimination orders from
each normalized candidate. No hand-edited order, hyperedge shortcut or score
reuse is admitted.

## Controls

For each opened width:

1. Exhaust every one of the `2^(2w)` operand assignments.
2. Require baseline and candidate outputs to agree and both to equal integer
   multiplication.
3. Require every final-column site to have zero violations of `x=>a_top`,
   `d=>b_r` and `x AND d=>h`.
4. Require candidate generation, normalization, canonical bytes and reports
   to repeat byte-identically.
5. At width two, require the synthetic forbidden triple `(1,0,1)` to
   distinguish majority from the guarded factorization. At widths three and
   above, also find a non-final carry site where `x AND d=>h` is false, apply
   the same rewrite only there, and require exhaustive replay to detect the
   mutation. Width two has no such reachable non-final site because its only
   non-final incoming carry is constant zero.
6. Replay every admitted normalized candidate with the previously published
   pre-factorization runner.
7. Require empty stderr and record exact source, runner, protocol and artifact
   hashes.

## Sequential cells and holdout

1. Width two is an equality/control cell. It must remain semantically exact
   and no worse than baseline; it is not an advancement gate.
2. Width three is the only training cell.
3. Width four and then width five are unopened holdouts. Open them only if
   width three passes every control and its normalized candidate is strictly
   better under the frozen lexicographic score below. Width five opens only
   if width four also passes and is strictly better.

The local command shape will be:

```text
tensor-multiplier-synth high-carry-audit <w> <output-directory>
```

The implementation, tests, protocol and exact release-runner hash must be
committed and remotely published before the first command. Runs are local at
the user's explicit request; no S3 checkpoint, randomized seed, solver,
benchmark timing or paid resource is involved.

## Frozen score and decisions

Compare normalized candidate to normalized baseline lexicographically by:

1. strict width;
2. exact strict table operations;
3. strict edges;
4. strict maximum degree;
5. live nonconstant gates.

The canonical digest is recorded as a determinism and identity check, not as
a cost tie-break and never as a reason to open a holdout.

Also record shared width, strict lower bound, vertices, interface edges,
explicit orders and canonical round-trip status.

- **ADVANCE:** every control passes and the candidate is strictly better.
  Open the next sequential cell.
- **EQUAL_STOP:** the candidate is score-equal at width three or a holdout.
- **REGRESSION_STOP:** the candidate score is worse, including equal width
  with greater exact work.
- **INVALID:** any invariant, semantic, multiplication, determinism, mutation,
  canonical or replay control fails.

A timeout or resource stop is censored and is not a structural verdict.
Passing through width five would justify a separate separator-rank, precision,
peak-memory and contraction-order protocol. Only after those measurements and
a complete relation-network composition may this component enter relation
collection and linear-algebra cost accounting. `[pcc:unverified]`
