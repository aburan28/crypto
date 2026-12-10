# LEAD-MORE-border-basis

## Lead record

- **Family**: algebraic solver / border bases.
- **Disposition**: `proposed_unrun`; high risk; `[pcc:unverified]`.
- **Title**: Direct border-basis solving of factor-base-constrained Semaev systems.
- **Repository distinction**: this is not another term-order tweak; it tests
  whether direct finite-dimensional border computations avoid the DRL-to-lex
  pipeline.

## Mechanism and hypothesis

Border bases describe a zero-dimensional quotient using a chosen finite order
ideal and its border.  Direct algorithms can avoid first computing a DRL
Gröbner basis and can use smaller linear-algebra subproblems on some systems.
The lead is that Semaev symmetry and factor-base range equations define a
particularly favorable order ideal.

A favorable staircase alone is insufficient; the direct computation must also
be cheaper and recover exactly the same admissible roots.

## Frozen experiment

1. Freeze identical generators and root domains for direct border-basis, F4 and
  FGLM arms.  Begin with `m = 2` and small digit/range constraints, then grow.
2. Enumerate candidate order ideals under a deterministic support-aware rule.
   Record border sizes, multiplication-matrix dimensions and every linear
   algebra extension.
3. Compute the border basis directly, recover roots, and compare against the
   exact F4/FGLM solution set.  Reject any missing or extra root.
4. Charge order-ideal selection, all syzygy/extension work, root recovery and
   verification.  Retain memory failures and non-zero-dimensional inputs.
5. Positive control: a small system with a known compact border basis.  Null:
   a support-matched random system with the same monomial universe.

## Decision conditions

- **Positive**: a compact border basis exists, solution sets match, and total
  candidate/baseline cost is at most 0.90 across the required panel and
  holdouts.
- **Negative for this protocol**: border linear algebra is no smaller than the
  incumbent or the support-aware order ideal gives no advantage over the null.
- **Obstructed**: no suitable finite order ideal exists, or intermediate
  dimensions exceed the frozen memory budget.
- **Inconclusive**: the known-border positive control fails or root comparison
  is incomplete.

## What this cannot establish

Numerical-stability motivations for border bases do not themselves create a
finite-field advantage.  Only exact arithmetic and measured total cost decide
this lead.
