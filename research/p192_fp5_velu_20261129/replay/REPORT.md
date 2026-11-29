---
title: "P-192 degree-311: separate GMP replay"
date: "2026-11-29"
geometry: margin=20mm
fontsize: 10pt
papersize: a4
---

The separately implemented C++/GMP replay passed **all 34 named checks** in
one local process. It reconstructed all **310 nonzero kernel points**, every
coefficient of **D, N and M**, and the target curve. All **28 stored signed
fixtures** reproduced their saved full-point outputs; **12 additional signed
fixtures** agreed between rational evaluation and direct full-kernel Vélu
sums. [pcc:unverified]

This is implementation-diverse replay by the same author and on the same
host. It strengthens the arithmetic evidence through a different library,
code path and evaluation formula. It is not an independent reviewer
signature, formal proof, L2 admission or an external performance comparison.
The previous timing experiment was not repeated.

## What was replayed

The source is standard P-192, `EC1P192Cp192h20829656e5e9`, with the same
field representation $\mathbb F_p[Z]/(Z^5-Z-8)$ and order-311 kernel generator
as the corrected original evaluator. The new program uses GMP 6.3.0 rather
than Rust `num-bigint`; it implements polynomial division and Euclidean
inversion, affine group arithmetic and coefficient operations separately.
It imports coordinates and coefficient arrays, not producer success flags.

The program establishes irreducibility by checking the degree-five Frobenius
identity and the linear-factor gcd condition. It enumerates the kernel by
repeated addition, checks all points are distinct and nonzero before reaching
infinity at 311, and compares all stored points. It checks
$\pi(K)=[6]K$, rebuilds $D$ from 155 sign-paired abscissae, and requires all
its coefficients to descend to $\mathbb F_p$. Full-kernel sums reproduce the
saved target coefficients. [pcc:unverified]

![Replay paths and their accounting boundary. Source: replay.cpp and the retained native result.](replay-flow.png){width=88%}

The normalized map is evaluated as

$$ (x,y)\longmapsto\left(\frac{N(x)}{D(x)^2},
                  \frac{yM(x)}{D(x)^3}\right),\qquad M=N'D-2ND'.$$

This evaluates three polynomials directly; the producer used a Taylor-jet
representation. A second check sums the original Vélu formula over all
310 nonzero kernel points. Both checks reproduce the 28 saved outputs and
agree on the 12 additional fixed controls. The inputs themselves are
reconstructed from the standard generator and their scalar/sign labels.

## Exact checks and negative controls

| Check | Observed outcome |
|---|---|
| Degrees and leading coefficients | D/N/M degrees 155/311/465; each monic |
| Coprimality | gcd(D,D'), gcd(D,N), gcd(D,$x^3+ax+b$) all equal 1 |
| Target equation | Every coefficient of $fM^2-N^3-a'ND^4-b'D^6$ is zero |
| Normalization | M equals N'D−2ND' |
| Group controls | Eight additive pairs, infinity, standard-generator order and target-image order pass |
| Changed coefficients | D[0]+1, N[0]+1, M[0]+1 and target a'+1/b'+1 fail the target identity |
| Domain/output controls | Changed kernel/output y, off-curve input, extension input and noncanonical coefficient are rejected |

These are exact computations at the stated parameters. The sign control
specifically confirms that **replacing M by −M still satisfies the target
equation, but fails normalization**. Thus an equation-only check does not
establish the signed normalized map. The stored fixtures also retain their
full y coordinates. [pcc:unverified]

\newpage

## Inputs, execution and evidence

The additional control scalars were frozen before the run:
512, 1024, 4093, 65537, 104729 and 1000003, each with both signs. They are
fixed reproducibility controls, not a random or statistically independent
sample. Eight additive pairs are $([i]G,[i+19]G)$ for $i=1,\ldots,8$.

Before the P-192 call, the toy tests checked all 48 nonzero elements of
$\mathbb F_7[Z]/(Z^2+1)$ for inverse correctness. The explicit degree-three
map on $y^2=x^3+1$ passed all 12 rational points and 144 ordered additive
pairs, plus infinity, kernel-pole and mutation controls. One development
compile error involved a GMP expression-template conversion; it was fixed
before source freeze. Both build logs are preserved in `DEVELOPMENT.txt`.
There was no P-192 run failure or retry. [pcc:unverified]

The immutable qualifier and criteria were published at source commit
`70dead82a45eb745e99b6bc1a4f5c6543e3b940f` in PR #5744 before execution.
One process ran on CPU0 under a 120-second timeout and 2-GiB virtual-memory
ceiling. Native whole-process wall observation was 1,264,827,243 ns and peak
RSS was 7,264 KiB. These resource receipts document the cap; they are not
per-query timing measurements and do not update the earlier speed ratio.

| Artifact | Purpose |
|---|---|
| `PROTOCOL.md` | Frozen requirements, source citations, controls and limits |
| `replay.cpp`, `build.sh` | Native implementation and pinned JSON parser build |
| `INPUTS.sha256` | Source, qualifier, input and library hashes |
| `runs/local-20261129-a/result.json` | All checks, reconstructed coefficients and full outputs |
| `runs/local-20261129-a/pre-call.sha256` and `post-call.sha256` | Matching manifests captured around the call |
| `runs/local-20261129-a/output-sha256.txt` | Retained raw-file digests |

The reference-input SHA256 is
`d805fd0a3622d05bcb5a661f01fff412eefbf1a8d266b0680b6daac3438d1183`;
the polynomial-input SHA256 is
`b58aef592d824ad512826d7e0b79240869fad180bd16c4dd237f6d613d6f5b60`.
The replay-result SHA256 is
`264293c97014c4a057bd93170e711f6eee3bc36b10c505ead10c8ccfb80db76c`.
Pre-call and post-call manifests match. Git custody is retained; no S3 upload
is asserted.

Primary sources are the official Sage isogeny reference, Sage source pinned
at `82c3b42bdf65b8a3a00dff3d978aa1d8e44ecc51`, and the GMP 6.3.0 arithmetic
and modular-inverse manuals; exact links are in `PROTOCOL.md`. These are
standard formulas. The research-KB executable was unavailable, so the
repository evidence and primary sources supplied the review.

## Completion and remaining dependencies

Kernel reconstruction, coefficient replay, normalized-map checks, full-point
fixtures and frozen negative controls are complete for this instance.
The raw result retains every output and check. The implementation remains
variable-time research code, and this delivery does not add external
adjudication or a formally checked theorem. [pcc:unverified]

External implementation timing of the same map, carrier/return/walk costs
and the Round-72 extractor remain open. The previously reported local timing
ratio remains attached to its original frozen run and its original limits.
No performance benchmark or global timing series is created by this replay.
