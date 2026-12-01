# End-to-end cost with the L1+C1 descent, and what it means for L2

Lane `e2e-l1c1`, 2026-12-01. All numbers are [pcc:unverified].

**Status: exploratory, post hoc.** This is a composition of measurements that
the frozen l1c1-cost run 1 (`../l1c1-cost/runs/`) already made on its 128 fresh
p1009 targets. No new compute was run. The composition was not preregistered,
so no row goes to the IC leaderboard: the validation gate needs a replay
certificate, a validator report and a matched rho.

## What is composed

For each measured target:

- **Front:** every pipeline phase except descent, taken from that target's [pcc:unverified]
  `pipeline.summary.json` (`diagnostic_priced_bitops`, bitop/v1). The phases
  are relations, factor base, model, linear algebra and verification. These
  are **lower bounds**: the graph containers, RREF bookkeeping and PRNG
  internals have null counts (`../complete-accounting/` gaps #9–#13).
- **Descent:** the counted cost to K = 2 verified successes (`C_base` or
  `C_l1c1` in `targets.tsv`). The learning RREF is charged at its upper bound,
  and the linear stage is counted completely. A solve uses two accepted descents
  (`accepted_descents = 2`).
- **Rho:** negation, batch 1, expected cost. This is rho-fold's Run50
  expectation (4.579e8 iterations) scaled by `sqrt(l / l_Run50)` for each
  target's own `l`. Two per-step prices are used: the registered arithmetic
  (338,229 bitops) and the Karatsuba tower (213,699, a model).

Script: `compose.py`. Outputs: `compose.json` and `compose.per-target.json`.

## Result (means over 128 targets) [pcc:unverified]

| Component | Base descent | L1+C1 descent |
|---|---:|---:|
| Relations (collection) | 2.084e12 | 2.084e12 |
| Linear algebra | 4.41e11 | 4.41e11 |
| Front total | 2.526e12 | 2.526e12 |
| Descent (counted, K = 2) | 1.761e12 | 5.00e11 |
| **End to end** | **4.287e12** | **3.026e12** |
| Descent share of the total | 36.6% | 15.9% |

- **End to end, L1+C1 against base:** 0.706, from the ratio of sums. That is
  1.42x on a full solve, against 3.5x on the descent alone.
- **Where the cost is now:** relation collection is 69% of the L1+C1 total,
  linear algebra 15%, and descent 16%.

**Distance to rho at w = 0** is a ratio of two lower bounds. §5a forbids ranking
while the null-count gaps on both sides stay open.

| | vs rho (registered) | vs rho (Karatsuba model) |
|---|---|---|
| Base descent | 0.0277 (median 0.0254, range 0.016–0.059) | 0.0438 |
| **L1+C1 descent** | **0.0195** (median 0.0193, range 0.015–0.031) | **0.0309** |

The 0.1 and 1 GAE rows of the §5a band need counts for the null gaps. They are
not computed here. As in Run50, the distance is set by the front-end lower
bound, and the gap to rho cannot be ranked until the graph-container and
bookkeeping work is counted (`../complete-accounting/` next step 3).

## Consequence for L2 (more anchors past rank readiness) [pcc:unverified]

L2 buys a larger `D_exact` with extra relation collection, and the only thing
it can save is descent. Even if L2 removed the whole L1+C1 descent, it could
pay only if the extra sources cost less than that descent:

- **Break-even extra collection:** at most a fraction `descent_l1c1 / relations`
  of the current sources. That is 0.24 mean (median 0.22) across the 128
  targets, and this is an upper bound.
- **What L2 actually showed:** the l2-anchor-trajectory run found
  `|D_exact|` growing 6.6x at 2x sources. Even so, on that trajectory every
  10-checkpoint window had model saving < cost, and that was before C1.
- **The model agrees:** its "with C1" variant (C) already gave KILL at all
  151 checkpoints. The measured L1+C1 descent (0.50e12) is smaller than that
  variant assumed.

**Verdict: L2 is not worth running for single targets on p1009.** This is a
bound on measured descent, not a new experiment. One door stays open:
amortizing the extra collection over several targets on the same curve. Each
target's descent saving recurs, while the collection is paid once. Rho
amortizes too, at about `sqrt(n)` for n targets. That needs its own
preregistered multi-target protocol.

## Where the next improvement is

With L1+C1 in place, relation collection is 69% of the end-to-end lower bound.
The next measurable gains are in the collection phase: the deferred-graph
relation search, its candidate refusal rate (about 70% of candidates are
refused) and the cost per accepted source. Closing the null-count gaps is
needed before any distance to rho can be ranked.
