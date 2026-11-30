# Actual Round72 shift transported through degree311

The new evaluator correctly transports the actual quadratic shift R_6S to
the constructed degree311 codomain. Its denominator is nonzero, the image is
on the target curve, and twice the image remains nonrational. The signed
translation controls agree with the target group law. This closes the
coordinate-compatibility check for the tested shift; it supplies the bridge
needed for a later source/codomain Round72 experiment.

The complete local run and fresh-source semantic replay pass. All 48 points
of the degree3 toy curve over F7 squared agree with direct Velu, including
infinity and both finite kernel poles. All 28 saved signed rational P192
fixtures and the signed translations at j = -3,-1,0,1,2,5 agree. The toy record
has 12 passing named checks and the P192 record has 23. Reconstructed kernel
points, descended coefficients, normalization and target polynomial identity
match the frozen source data.

## Recorded shift and costs

The field is Fp[W]/(W²+1). The actual shift image is

```
x = 6168555544950184242414887816822496365669938290006818532407
y = 71028849706025484652655211142082701546645073944500622021 * W
```

[Native P192 data](publication/p192.json) retains the original point, image,
codomain coefficients, denominators, all signed outputs and exact counters.
The actual shift evaluation records 947 extension-capable multiply calls,
938 add calls and one inversion, including both curve-equation guards.
The 934 Horner steps and three polynomial evaluations are included in those
calls; they are not additional costs. Different call types have different
internal costs, and even base-field operands use the generic Field interface.
This implementation is a compatibility reference, not a fastest evaluator.

![Recorded actual-shift calls](shift-calls.svg)

The native P192 correctness process recorded 388,547,626 CPU ns,
388,569,186 wall ns and peak RSS 6,928 KiB. Reconstructing and qualifying the
supplied map recorded 341,727,271 CPU ns; the subsequent qualification phase
recorded 44,127,214 CPU ns. The actual shift call recorded 500,492 CPU ns.
These are single descriptive observations, **not A/A-admitted timing
comparisons**. Phase clocks have stated boundaries and nested observations;
do not sum nested point timings into their containing phase a second time.

Setup includes import, field/source checks, all 310 nonzero kernel points,
map reconstruction, coefficient checks, normalization mutations and Fp2
bridge construction. The kernel generator is supplied by the frozen
certificate: discovery is not performed or priced. Shared GMP/group internals,
reductions, allocation and inversion internals are opaque where not explicitly
counted. Whole-process resources include their execution. No cold ECDLP price
or group-addition-equivalent total is inferred.

## Replay and failure controls

The source checkpoint is `89ce9b8ca410b0e5e5403addad2674184ff9444f`, published
in [PR #5892](https://github.com/isogeny-labs/crypto/pull/5892) before complete
calls. All 27 study blobs were compared with remote Git; all 25 frozen
source/input/runtime hashes passed before and after execution and replay.
A separate O2 build reproduced every semantic field in both complete records.
Only the five declared timing/RSS fields were excluded from comparison.

Four deliberately modified copies were rejected:

| Mutation | Native rejection |
|---|---|
| Changed output y | semantic native replay differs |
| Changed operation count | semantic native replay differs |
| False check | failed/nonboolean check |
| Removed point | complete toy scope |

Both diagnostic builds had zero warnings. No complete scientific command
failed or was repeated to change a decision. The two full-mode re-executions
were the prospectively required fresh-source replay. Arithmetic primitives
are shared with the reference, so this is not independent arithmetic
replication. The native checker additionally checks fixed scope and all check
booleans; it does not execute curve arithmetic.

## Custody and next obligation

[RUN.md](RUN.md) describes commands and resources. The [run archive](publication/local-20261130-a.tar.gz)
and [qualification archive](publication/qualification.tar.gz) preserve every
raw file. Extract them from the repository root. [RESULT_INPUTS.sha256](publication/RESULT_INPUTS.sha256)
binds the archives and direct JSON copies; [source custody](publication/source-custody.json)
binds the published checkpoint. Local CPU0 pinning is recorded; there was no
dedicated occupancy monitor and no L2 admission. No timing advantage is claimed.
Existing local/Git custody applies; no S3 admission is asserted.

The public `--transport` path and the actual source/codomain Round72
scalar/witness/cost comparison have **not** run in this study. They remain the
next experiment: preserve public labels and witness scope, verify recovered
scalars against original G,Q, and charge map, shift and target transport.
This result does not supply CM scalar extraction, a short class-group return,
a KU backend or full-order P192 extraction.
