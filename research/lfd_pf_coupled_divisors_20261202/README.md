# Coupled residual divisors over prime fields

Status: **negative structural gate; solver benchmark not admitted**.

## Question and frozen decision rule

For `E/Fp: y^2=x^3-3x+b`, can four jointly constructed functions with cancelling internal divisors reduce total cost per independent verified five-point relation by at least 20% against the fastest matched chained/balanced S3 or direct function-first baseline at three field sizes? Every miss, slice retry, timeout, recovery, verification, and setup cost counts. Relations are replayed on the curve and ranked modulo the prime subgroup order `N`.

The lead is not admitted to S59 until it clears that gate without censoring and the exact S59 curve has a verified subgroup.

## Sources checked

The research-KB wrapper was queried for the mechanism, its negative form, Nagao/function-first decompositions, and the minor identity. It returned `no executable found`, so no KB source IDs are available. The fallback review read:

- `research/ic_candidate_tournament_20260915/campaign_20260916/DECOMPOSITION-SURVEY.md`, especially the algebraic-decomposition cost model;
- `src/cryptanalysis/glv_gaudry.rs::function_first_system`, a function-first `L(4O)` precedent over `Fp3`, not a matched `E/Fp` baseline;
- `research/extension_ic_graph_20261115/LEAD_ANCHORED_QUADRATIC_DESCENT.md`, including its primary-source receipt for Joux--Vitse, *Cover and decomposition index calculus*, sections 3.1--3.3, and its warning that `U` without oriented `V` is insufficient;
- `src/cryptanalysis/ic_framework/pkm_semaev.rs` and the frozen chained/balanced projective F4 studies;
- `research/s59_f4_storage_20261201/`, the authoritative S59 F4 replay.

No novelty claim is made.

## Algebraic audit

Write a degree-two divisor as `u=x^2+u1*x+u0`, `v=v1*x+v0`. The curve condition contributes the two remainders of `v^2-F mod u`; each incident function contributes the two oriented remainders of `a+bv mod u`.

Exact pole orders force:

- `L(6O)`: `deg(a)<=3`, `deg(b)<=1`, normalized by `a3=1`;
- `L(5O)`: `deg(a)<=2`, `deg(b)<=1`, normalized by `b1=1`.

After leading normalization, the degree-two system has 34 variables and 30 displayed equations, but generic Jacobian rank 29 on a valid boundary relation. Its expected dimension is five:

1. one free internal Picard-class point from `(U,V,W,Z) -> (U+T,V-T,W-T,Z+T)`;
2. one representative dimension in each fiber `Sym^2(E) -> Pic^2(E)` for `U,V,W,Z`.

A zero-dimensional solve therefore requires five target-blind generic slices. Slice failure and retry cost cannot be hidden.

The degree-one control must use poles `(4,3,4,3)`, not `(6,5,6,5)`. Its normalized system has 18 variables, generic rank 17, and exactly the one free Picard-class dimension, so it needs one slice.

For `Dij=ai*bj-aj*bi`, oriented incidences imply

`U|D12, V|D14, W|D23, Z|D34`.

These divisibilities are redundant. The proposed

`D12*D34-D13*D24+D14*D23=0`

is the universal Pluecker identity for four pairs `(ai,bi)` and expands identically to zero. It supplies no new polynomial constraint unless `Dij` are introduced as auxiliary variables; in that form it only changes presentation. Minor divisibility alone loses the `y` orientation and is not a valid cancellation certificate.

## Executable result

`src/cryptanalysis/coupled_divisors.rs` adds fail-closed witness primitives, not a solver. It checks:

- monic degree-one/two Mumford divisors and `u | v^2-F`;
- exact normalized pole orders five and six;
- oriented `a+bv=q*u` incidences and boundary-point vanishing;
- explicit minors and the Pluecker identity;
- the final signed relation `R=P2+P5-P1-P3-P4` with production curve arithmetic.

The tests include an orientation mutation that retains the norm support but must reject, minor divisibility, exact normalization, signed replay, and the same structural telemetry at nominal 7-, 13-, and 31-bit tiers. Raw structural output is in `results/structural.json`.

## Matched-baseline review and S59 decision

The authoritative S3 arms are the left-chain and balanced projective `m=4` configurations in `pkm_semaev.rs`. The existing `jv_nagao_*` code is an extension-cover workload; `glv_gaudry::function_first_system` is `Fp3`, `j=0`, `L(4O)`. Neither is a matched prime-field direct baseline without an adapter.

The S59 registry uses `p=288230445959117953`, `a=112459185902291534`, `b=225627685978838802`, seed `1347112276`, one worker, 15 seconds per target, and one million nonzeros. The separate `a=-3,b=11` S59 coordinate fixture has no registered prime subgroup/decomposition instance. Combining their claims would be invalid.

Because the proposed extra equations add no algebraic information and the unsliced system is positive-dimensional, a solver timing panel would measure arbitrary slicing and presentation choices rather than the claimed cancellation lever. The engineering gate therefore fails before paid or large runs: there is no justified expectation of a reproducible 20% reduction. S59 was not attempted.

## Reproduction

```bash
cargo +1.98.0 check --lib
cargo +1.98.0 test --lib coupled_divisors  # on a runner with >17 GiB RAM
git diff --check
```

On the 17 GiB Cloud runner, `cargo +1.98.0 check --lib` completed successfully in 4m04s. Both release and debug monolithic test builds were stopped before test execution when the final library-test compile approached the image's safe memory envelope (about 13.4 GiB RSS and rising, no swap). Those are retained infrastructure failures, not passing tests and not mathematical evidence. `git diff --check` passed.

The full requested five-arm cost/rank panel remains conditional on a new construction that removes the five dimensions without target-guided slicing and contributes nonredundant equations. If such a construction is supplied, use the fixed prime-order `a=-3` panel recorded in `PROTOCOL.md`, identical named seed streams, alternating arm order, rank modulo `N`, and the upper paired-confidence-bound threshold `lead/baseline < 0.8` at every size.
