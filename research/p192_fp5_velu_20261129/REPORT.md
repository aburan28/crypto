---
title: "P-192: explicit Fp5 Vélu evaluator implementation"
date: "2026-11-29"
geometry: margin=22mm
fontsize: 10pt
---

The native Rust implementation now contains original full-point Vélu evaluation,
a paired rational evaluator, and a Frobenius-trace evaluator for base-field
inputs. Three toy unit tests pass. The public P-192 executable has **not run**:
the mandatory checkpoint upload failed because this environment has neither
the required AWS profile nor a checkpoint upload token. No P-192 kernel,
codomain coefficients, evaluation record, timing, or acceleration is claimed.
Round-72's coordinate-input extractor remains separately open. [pcc:unverified]

## Construction and scope

The fixed source is NIST P-192, in its short-Weierstrass model
$y^2=x^3-3x+b$, with

```
p = 6277101735386680763835789423207666416083908700390324961279
r = 6277101735386680763835789423176059013767194773182842284081
b = 0x64210519E59C80E70FA7E9AB72243049FEB8DEECC146BC9B1
```

The source generator and every fixture are pinned in `native/src/main.rs`.
The intended map has degree 311 and a Frobenius-stable kernel with eigenvalue
6. Its target coefficients will be computed from the kernel, not supplied as
an assumed curve. Exact target identity is therefore still pending execution.
The earlier arithmetic assessment is
[PR #5648](https://github.com/isogeny-labs/crypto/pull/5648).

`PROTOCOL.md`, published in tracking
[PR #5658](https://github.com/isogeny-labs/crypto/pull/5658), freezes 32 field
candidates $Z^5-Z-c$ and 32 kernel-lift candidates $x=Z+i$. The constructor
checks irreducibility, computes the extension group order with a signed trace
recurrence, and projects a lifted point by $\#E(\mathbb F_{p^5})/311$.
It requires nonzero exact kernel order and the stated Frobenius eigenvalue.
The square-root shortcut requires $p^5\equiv3\pmod4$; higher 311-adic valuation
is explicitly unsupported. Known primality of the supplied characteristic is
a caller precondition. This is variable-time research code.

For each sign pair the implemented standard Vélu terms are
$T=6u^2+2a$ and $V=4(u^3+au+b)$. The paired x contribution is
$T/(x-u)+V/(x-u)^2$, with the derivative supplying the normalized y map.
The trace variant groups these terms only when both input coordinates lie in
$\mathbb F_p$. For the intended kernel this changes 155 pairs to 31
sign/Frobenius representatives. These are structural counts, **not a measured
cost ratio**. Source: Banegas, Gilchrist, Le Dévéhat and Smith,
[ePrint 2023/995](https://eprint.iacr.org/2023/995), sections 2 and 5.
This short-Weierstrass trace implementation is not Montgomery Algorithm 6;
the paper's operation table is not transferred to it.

The constructor also checks source/target nonsingularity, complete signed
orbit coverage, Frobenius correspondence of every term, distinct poles and
nonzero double-pole coefficients. The last checks are the programmed premises
for a degree-311 pole argument; there is no new formal identity certificate
or symbolic polynomial expansion in this delivery. Original and paired maps
handle kernel points before inversion and assert source membership. The trace
API returns an error for off-curve or extension-field inputs.

![Implementation and evidence boundary. Counts on the P-192 route are planned structural sizes; no P-192 scientific run completed.](evaluator-flow.png){width=95%}

## Development evidence

The retained `development-checks.txt` records native development checks on
the shared cloud workspace, using Rust 1.100.1, pinned dependencies and one
build job. No isolation or benchmark admission is asserted.

| Check | Observed development result |
|---|---|
| Field and group arithmetic | Matrix/power Frobenius, inverses, fifth Frobenius and Jacobian/affine agreement pass over F7 |
| Paired formula | Original/paired full-point equality on extension inputs for a rational order-13 kernel passes |
| Degree-five kernel | Original/paired/trace equality on all 10 rational points of an F7 curve with an order-11 extension kernel passes |
| Homomorphism control | All 100 ordered pairs of those rational points pass additivity |
| Negative controls | Wrong eigenvalue, nonbase trace input, off-curve input and mutated image are rejected |

These tests share the native field arithmetic. They are independent formula
paths, not an independent arithmetic implementation or a P-192 qualification.
Initial development found a compile-time integer-inference error and an
unsigned-trace underflow on the negative-trace toy curve; both were fixed.
Read-only review found a mutation check that only compared values, combined
setup counters, omitted GCD costs and implicit input preconditions. The final
code tests mutations with a full-image verifier, splits the counters, charges
GCD multiplication/inversion, and checks those preconditions.

## Cost ledger and remaining execution

The executable retains abstract extension additions, multiplications,
inversions and Frobenius calls, plus base multiplications and inversions.
Intervals separate field candidates, source guards, kernel construction,
kernel enumeration, map preparation, inputs, each evaluator and validation.
Failed field candidates retain their ledgers. These counters are **nested**:
an extension multiplication also increments its base-multiplication count;
columns must not be summed. Accepted-field counts appear both in the attempt
record and the setup summary, and must not be charged twice.

Wall time, allocation peak, base additions/negations/reductions/comparisons,
integer order arithmetic, and modular-exponentiation internals within an
abstract base inversion remain unpriced. No counter values from P-192 exist
yet. This is not complete physical cost accounting.

Next action: restore the repository's checkpoint admission and supported
execution route, publish the exact launch configuration, then run the frozen
public P-192 case once within its 120-second cap. Preserve failures or timeout
as such. Require full-coordinate agreement at O and [1,2,3,5,8,13]G,
descent, codomain checks, kernel killing and every negative control before
claiming a qualified P-192 evaluator. Only afterward can a separately frozen
timing comparison or walk-level trigger-frequency study be designed.

Conductor and the research-KB executable were unavailable; source records,
the scoped PR and read-only code review supplied coordination context. No
novelty assertion is made. The prior study diagram and the canonical IC
scoreboard, timeline and performance graphs remain unchanged because no new
P-192 measurement or extractor result exists. This workflow diagram records
implementation coverage only; no performance entry is added to `benchmarks/`.
