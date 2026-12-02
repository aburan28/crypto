# Coupled residual divisors over prime fields

Status: **v2 benchmark instrument implemented; decisive panel not yet run**.

## Question

For `E/Fp: y^2=x^3-3x+b`, can four jointly constructed functions whose
internal effective divisors cancel reduce total cost per independent verified
five-point relation by at least 20% against the fastest matched chained or
balanced S3, direct-function, or degree-one baseline at each of three field
sizes? Every setup, miss, slice retry, timeout, recovery, verification, and
failed child counts. Relations are replayed on the curve and ranked modulo the
prime subgroup order `N`.

The lead is not admitted to S59 until it clears the frozen gate without
censoring. No end-to-end DLP improvement is claimed.

## Sources checked

The research-KB wrapper was queried for the mechanism, its negative form,
Nagao/function-first decompositions, and the minor identity. It returned
`no executable found`, so no KB source IDs are available. The fallback review
read:

- `research/ic_candidate_tournament_20260915/campaign_20260916/DECOMPOSITION-SURVEY.md`;
- `src/cryptanalysis/glv_gaudry.rs::function_first_system`, a function-first
  `L(4O)` precedent over `Fp3`, not a matched `E/Fp` baseline;
- `research/extension_ic_graph_20261115/LEAD_ANCHORED_QUADRATIC_DESCENT.md`,
  including its Joux--Vitse primary-source receipt and the warning that `U`
  without oriented `V` is insufficient;
- `src/cryptanalysis/ic_framework/pkm_semaev.rs` and the frozen
  chained/balanced projective F4 studies;
- `research/s59_f4_storage_20261201/`, the authoritative S59 F4 replay.

No novelty claim is made.

## Structural audit

Write a degree-two divisor as `u=x^2+u1*x+u0`, `v=v1*x+v0`. The curve
condition contributes the two remainders of `v^2-F mod u`; each incident
function contributes the two oriented remainders of `a+bv mod u`.

Exact pole orders force `deg(a)<=3, deg(b)<=1, a3=1` in `L(6O)` and
`deg(a)<=2, deg(b)<=1, b1=1` in `L(5O)`. The normalized degree-two system
has 34 variables and 30 displayed equations, but generic Jacobian rank 29 on a
valid boundary relation. Its expected dimension is five: one free internal
Picard-class point and one representative dimension in each of the four
`Sym^2(E) -> Pic^2(E)` fibers. The instrument therefore uses five
target-blind generic slices and charges every failed slice.

The degree-one control uses poles `(4,3,4,3)`. Its normalized system has 18
variables, generic rank 17, and one free Picard-class dimension, so it uses one
slice.

For `Dij=ai*bj-aj*bi`, oriented incidences imply
`U|D12, V|D14, W|D23, Z|D34`. These divisibilities are redundant. The proposed
`D12*D34-D13*D24+D14*D23=0` is the universal Pluecker identity for four pairs
`(ai,bi)` and expands identically to zero. It contributes no algebraic
constraint. Minor divisibility alone also loses the `y` orientation and is
not a valid cancellation certificate.

## Implemented experiment

`src/cryptanalysis/coupled_divisors_bench.rs` and
`examples/lfd_pf_coupled_divisors.rs` implement six matched arms, a natural
chained-S3 A/A replicate, deterministic targets and schedules, fresh-process
attempts, durable JSONL, exact witness verification, signed relation replay,
rank modulo `N`, same-input msolve export, and independent raw reconstruction.

Witness recovery enforces normalized nonzero functions, Mumford curve
membership, oriented incidences, correct boundary vanishing, exact signed
replay, pairwise-distinct boundary/target x-support, squarefree internal
divisors, and pairwise-disjoint internal and boundary support. This
prospectively restricts inference to an open dense locus; it does not silently
claim multiplicity correctness on collisions.

The fixed panel has three nonsingular `b` values at each of `p=127`, `769`,
and `12289`, with factor-base sizes 5, 5, and 7. Each curve has eight natural
and eight planted positive-control targets. All arms share the same 250 ms and
F4 resource envelope, with at most three charged slices for the sliced arms.

The measured Job is built from an exact source commit and a later frozen
metadata commit, checkpointed through GitHub OIDC, run once on an L2-isolated
`m8a.2xlarge` Pod, and independently admitted from manifest, Job/Pod, image,
binary, protocol, and raw hashes. The workflow retains partial output and has
zero experiment retries.

## Decision and current evidence

The earlier negative structural result remains useful: the minor identity does
not reduce dimension, and the degree-two presentation must pay for five
slices. It is not a measured cost/rank result. No natural target from the v2
stream has run, so the 20% engineering gate, external-solver qualification,
and S59 eligibility are all unresolved.

After the one admitted panel completes, this file will report raw failures,
per-size cost/rank and success, timing phases, counted field work, memory,
processed degrees, Macaulay dimensions, A/A noise, confidence bounds, and the
S59 decision. A negative or capped result is valid and will be retained.

## Reproduction

```bash
python3 ../crypto-autoresearcher/tools/experiment_protocol.py validate \
  research/lfd_pf_coupled_divisors_20261202/protocol.json
rustfmt --edition 2021 --check \
  examples/lfd_pf_coupled_divisors.rs \
  src/cryptanalysis/coupled_divisors_bench.rs
cargo +1.99.1 check --locked --example lfd_pf_coupled_divisors
cargo +1.99.1 test --locked --lib cryptanalysis::coupled_divisors_bench
bash taskq/deploy/eks-karpenter/lfd-pf-coupled-divisors/test-run.sh
```

The exact measured run and analysis commands are frozen in `protocol.json`
and must execute through `.github/workflows/lfd-pf-coupled-divisors.yml`
after the metadata commit is merged to `main`.
