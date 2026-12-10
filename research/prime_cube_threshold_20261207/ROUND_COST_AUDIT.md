# Expected-cost condition for the claimed round bound

In Section 6.6 of the pinned [Kaarelson v2 preprint](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/paper.pdf),
the stated success lower bound is `δ = (7/16) σ_gen`, conditional on its
coverage, generation, sampling and other stated inputs. This note does not
independently verify those inputs. It records a sufficient set of conditions
for turning a per-round success bound into a complete expected-time bound;
other valid cost analyses need not satisfy these particular conditions.

For a fixed input, let `N` be the first successful round, taking `N=∞` if
none succeeds; let `C_j ≥ 0` be the entire cost of round `j`, and let
`H_(j-1)` be the pre-round information on which the claims are conditioned.
Assume the first round starts almost surely, each unsuccessful terminating
round is followed by another, and the process stops after the first success.
The event that round `j` starts must be determined by this history. Relevant
hidden state may need to be included, but this does not require revealing
future randomness. Suppose that, almost surely on the event that round `j`
starts, the following bounds hold conditional on that history:

1. The conditional probability that the round **terminates successfully** is
   at least `δ > 0`.
2. Its conditional expected **total** cost, including failed and singular
   cases, is at most `C < ∞`.

Count a nonterminating round as having infinite cost; condition 2 therefore
also implies that each started round terminates almost surely.
Then `Pr(N>j) ≤ (1-δ)^j` by conditioning successively on the history. If
`I_j` indicates that round `j` starts, define its charged cost to be zero
when it does not start. The conditional cost bound gives
`E[I_j C_j] ≤ C Pr(I_j)`. Nonnegative summation gives

`E[T] ≤ T_setup + C/δ = T_setup + 16 C/(7 σ_gen)`.

Here `T_setup` is the expected cost of any work done once before the rounds;
its finiteness must also be established. Final verification and other work
must be included in the successful round's cost or bounded separately and
added to the right-hand side. The argument does not require independent
rounds, but both bounds must hold uniformly over histories that can arise.
A worst-case cap on every round is a sufficient, stronger cost condition; a
finite uniform conditional expectation is enough.

Even a uniform *unconditional* expected charge for each numbered round does
not replace the conditional cost bound. For an abstract example, suppose each
started round succeeds independently with probability `1/2`, and charge
`2^(j-1)` for round `j` if it starts, zero otherwise. The process terminates
and its total cost is finite almost surely. However, the chance
round `j` starts is `2^-(j-1)`, so each numbered round has unconditional
expected charge 1 and the expected total cost is infinite. Its cost
conditional on reaching round `j` is `2^(j-1)`, which has no uniform bound.
This is a generic counterexample, not a claim about the preprint's procedure.

Conversely, the uniform conditional cost bound is sufficient, not necessary,
for a finite expected total. For example, draw and reveal `K ≥ 1` in setup
with `Pr(K=k)=2^-k`, then always succeed in one round costing `K`. The
conditional cost has no uniform bound over the revealed histories, but the
expected total round cost is `E[K]=2`. This example likewise makes no claim
about the preprint's procedure.

This distinction matters for the cited solver interface: a bound established
only for nonsingular blocks or for successful rounds does not supply the
second condition for all rounds. Even almost-sure termination and a positive
success probability do not by themselves give finite expected cost. For an
abstract example, let a successful round cost one; otherwise choose
`C_j=2^k` with probability `2^-k`, for integers `k≥1`. Every chosen cost is
finite, but the mean cost of a failed round is infinite. This example is not
an assertion about the preprint's implementation.

Consequently the source's `7 σ_gen/16` statement can bound the expected
number of rounds once its probability hypotheses hold. One way to justify
the displayed expected-time conclusion is to bound the total conditional
cost of every kind of round, including the singular path, and setup costs;
another valid analysis could use different sufficient conditions. Neither
this note nor the probability theorem alone supplies a complete-work bound
or a finite crossover.

The preprint explicitly instructs the algorithm to detect a singular block and end that round (Algorithm H'', step (iii), PDF p. 35). Neither stated solver input supplies that detector: `(W″)` is for a **nonsingular** system and `(W′)` is a Las Vegas solver for a **consistent** system. The abort branch therefore exists, but the detection probability, attempt count and cost of reaching it are not stated. The paper also reports toy checks of singular detection; those checks are not a general cost theorem.

A [bounded-detector note](SINGULAR_PATH_REPAIR.md) supplies a concrete handling and prices it. The interface change is to cap verified Wiedemann attempts at a fixed `K` and return "failed" if none verifies. On a nonsingular block the paper's `W″` bound writes the one-attempt failure probability as `O(f/ℓ)` and gives no numerical `C`; with `ℓ > 4f²`, `K` consecutive failures cost `O(f^{-K})`, which is absorbed in the paper's `o(1)` for any fixed finite `C`. For the finite `7/16` constant, `C ≤ 8`, `f ≥ 12` and `K=3` give at most `1/216`, inside the `0.048` slack of the paper's own `497301/1024000` versus `7/16` chain. Each attempt costs `O(fw+f²)` field operations and `O(f)` working memory, so a fixed `K` keeps the paper's per-solve asymptotic time and avoids the `2f²` memory of Wiedemann's deterministic singularity certificate. On the forced inconsistent block every attempt fails verification, so the detector ends the round after at most `K` attempts. The note's [native control](singular_path_native_receipt.json) terminates on the same 42-dimensional forced block that made the uncapped toy hang, with Berlekamp–Massey degree 32 and a zero leading coefficient on each attempt, and solves a nonsingular shift (nonzero determinant `1014`, verified solution in one attempt); it is a small abstract field test, not a curve transcript or a proof of the probability bound.

With that cap the two conditions at the top hold uniformly. Let `C_round` be the deterministic per-round ceiling: at most `K(fw+f²)` field operations for the detector or solve attempts, one verification product, the final CRT/point check, and the paper's capped oracle draws (`2(f+12)/c_m(4)` scalar multiplications). `K=3` is a constant absorbed in the `O(fw+f²)` per-solve budget, and the draw count is `O(f)` with a constant depending on `m`; hence `C_round = O(fw+f²)` for fixed `m`, finite and history-independent. The paper's chain gives round-success probability at least `7σ_gen/16`; the cap removes at most `1/216` (less than the `0.048` slack), so it remains at least `7σ_gen/16`. Therefore `E[T] ≤ T_setup + 16 C_round/(7σ_gen)`. `T_setup` covers the one-time counting, factoring, small-prime Pohlig–Hellman and other setup, which the paper's cost section bounds by `p^{o(1)}` and `p^{1/m+o(1)}`. This is the composition the audit was missing; it remains conditional on the paper's coverage, generation and lattice inputs, and on attributing the capped detector to the algorithm.

The lab's related [finite replay](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/ordinary-one-third-gate-20261203/fixed-m6-wiedemann-replay-20261203/README.md) reports 29 correct recoveries and one detected singular block in 30 toy rounds, using an exhaustive small-instance oracle. Its [patch](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/ordinary-one-third-gate-20261203/fixed-m6-wiedemann-replay-20261203/0002-wiedemann-dixon-replay.patch) applies a separate small-matrix diagnostic before the sparse solve; the event is not evidence that the sparse solver itself detected the singularity. The [retained summary](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/ordinary-one-third-gate-20261203/fixed-m6-wiedemann-replay-20261203/replay.json) records the singular event in aggregate; the detailed successful-round data do not separately price that detection. The study is a useful finite positive control, not a proof of the singular-path expected cost or a cube-root benchmark. The companion [retry-constant analysis](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/ordinary-one-third-gate-20261203/fixed-m6-wiedemann-constant-20261204/README.md) explicitly assumes a nonsingular matrix.

## Scope of the lab's fixed-`m=6` cost ledger

The lab's [conditional assembly](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/ordinary-one-third-gate-20261203/fixed-m6-end-to-end-cost-assembly-20261204/README.md) explicitly lists missing oracle, coverage, sparse-solver and restart inputs and does not claim end-to-end completion. Its [ledger code](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/ordinary-one-third-gate-20261203/fixed-m6-end-to-end-cost-assembly-20261204/cost_assembly.py) assigns rational exponent labels and calculates their maximum. This verifies arithmetic on those assigned labels, not the actual phase costs or the required conditional expectations.

In particular, `test_failures_are_charged` checks only that the key `relation_queries_including_failures` occurs in the ledger. Its passing does **not** establish a cost bound for failed queries, singular paths, or unbounded retries. The README's wording that the test confirms failures are included can support the narrower claim that the ledger has a named category; it cannot replace the all-round cost hypothesis above.

Likewise, the ledger's `0` entries for factorization and other subpolynomial phases are asymptotic exponent labels, not assertions that those costs are constant or vanish. Even if all assigned labels were justified, an `m=6` upper bound of `p^(1/3+o(1))` alone does not imply a finite `p^(1/3)` crossover or a polylogarithmic overhead bound. The arithmetic ledger correctly states that completion fails without its named premises.

The preprint explicitly lists point counting and group-order factorization among its required inputs and includes them in its cost discussion; this audit does not claim those phases are omitted. Their cited bounds and hidden finite costs are separate from the singular-round question. The locally completed independent comparator in [the counting audit](V2_COUNTING_STATEMENT_AUDIT.md) checks the distinct version-2 counting theorem. Separately, the [version-1 search audit](UPSTREAM_CI_AUDIT.md) records a local Lean build and exact-pinned upstream CI reporting Nanoda and comparator acceptance of the fixed-parameter encoded-search statement; our own targeted second-kernel search comparator timed out. Neither check establishes the complete pipeline cost or a finite crossover.

For one solver-success estimate, the lab's [conditional assembly](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/ordinary-one-third-gate-20261203/fixed-m6-end-to-end-cost-assembly-20261204/README.md) notes that the stated asymptotic expression hides a constant, so the displayed size condition alone does not extract a numerical retry guarantee from that estimate. This is a finite-certificate limitation of that estimate, not a refutation of the asymptotic claim or of separately stated conditional probability bounds.

The corresponding [Lean assembly source](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/ordinary-one-third-gate-20261203/fixed-m6-end-to-end-cost-assembly-20261204/KaarelsonCostAssembly.lean) makes the same boundary concrete. Its `assembled_work_le` theorem assumes five separate natural-number phase costs are already bounded by `4X²`, `8X²`, `16X²`, `288X²`, and `4X²` respectively, and concludes that their sum is at most `320X²`. The assumptions refer to abstract numbers; the theorem does not derive those bounds from an executable algorithm, include unspecified setup or oracle costs, or show that failed and singular rounds satisfy them. Its `assembled_memory_le` similarly assumes bounds on two abstract cell counts. We locally replayed the source with Lean 4.35.0 and cached Mathlib dependencies after matching its SHA-256 to the lab receipt. The [guard receipt](cost_assembly_guard_receipt.json) records exit zero and peak summed RSS 7,390,744 KiB; the [log](cost_assembly_guard_0.log) reports only standard axioms for all five printed declarations. This is not a fresh check of every cached import. Consequently `320X²` cannot be treated as a complete runtime certificate or a finite threshold.

On 2026-12-09 at approximately 03:38 UTC, connected GitHub commit listings returned `d1deb5abe008e981206ed58cbd83012b6afc3740` as the latest listed upstream preprint commit and `adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519` as the latest listed lab workspace commit. Those are the revisions used here; this is a point-in-time source check, not evidence that future revisions cannot appear.

## Check of the paper's probability composition

The following is an arithmetic check **assuming** the paper's coverage,
conditional cap, shift-independence and lattice-generation lemmas, and
eventual correct completion of the nonsingular solves. It is not an
independent proof of those inputs or of singular-path termination.

Given a generating tuple, the paper's good-model estimate at `X≥300` is
at least `3/4−56/300 = 169/300 > 14/25`. On that good event it has
`f≥6m`, hence `N_r=f+12≥24`; its conditional cap-failure bound is at most
`e^(-N_r/4) ≤ e^-6 < 1/256`. The last inequality follows, for example,
from `e>8/3` and `(8/3)^6>256`. The paper bounds singular-block failure
by `1/8` conditional on the relevant observable transcript, and its
conditional lattice-generation failure by less than `1/200`.

Applying the chain rule to these **conditional** statements gives the
following lower bound on success given generation:

`(14/25)(255/256)(7/8)(199/200) = 497301/1024000 > 7/16`.

Thus, if each conditional bound applies to the preceding events as stated,
the paper's looser `7 σ_gen/16` round-success constant follows. No mutual
independence of the four events is assumed. In particular, the conditioning
requirements in the shift and lattice lemmas still need to hold, and this
probability calculation does not bound the time spent on a failed or singular
round.

## The displayed cap as a finite certificate

For `m=7`, the paper's explicit `c₇(4)` is the reciprocal of
`41,500,529,828,730,765,312`. On its good-model event,
`f≥X/2≥150`, so the displayed draw cap `2(f+12)/c₇(4)` is at least
`13,446,171,664,508,767,961,088`. The [integer check](check_cap_certificate.py)
reproduces this using the constant independently checked in Lean.

Consider only a certificate that charges one unit for every draw permitted by
that cap. For this *particular cap-only upper bound* to fit within `p^(1/3)`
on every good model, a necessary condition is that p be at least the cube of
the number above. That cube lies between `2^220` and `2^221`, so this simple
certificate cannot fit that budget for any p with at most 220 bits. It is an
integer comparison, not a prime-existence claim or a sufficient crossover.

The algorithm can stop well before the cap. Therefore the cap is **not** a
lower bound on actual draws or runtime, and another analysis or implementation
could have a much smaller bound. The check omits all other costs and does not
price an oracle or prove its running time.
