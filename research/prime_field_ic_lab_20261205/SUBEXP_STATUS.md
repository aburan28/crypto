# Prime-field ECDLP: status of the 2026 subexponential claim

Date: 2026-12-03. This file records what the literature actually provides, after the
native harness measured every executable route at alpha >= 0.5.

## The construction

- **Akshima, Bacho, Huang, Kiltz, Nishaburi, Nooripoor, Tittelbach, Wiedijk,
  “A Subexponential Time Algorithm for Elliptic Curve Discrete Logarithm,”
  version 1.0, 2 Dec 2026** (Bochum / MPI-SP).
  Algorithm: index calculus with **randomly hashed factor bases**
  `F_i = {A in G : (alpha_i A + beta_i) mod h < tau}`, relation finding encoded as a
  **Boolean tensor network (BTN)**, and OpenAI’s contraction algorithm
  `[Ope26, Theorem D.1]`. Stated expected time
  `2^{O(b/(log b)^{1/4})}` for b-bit prime fields.
  The paper itself: “Our estimated crossover with Pollard’s rho lies far beyond the
  group sizes of deployed curves such as NIST P-256, NIST P-521, and Ed25519.”

- **Liu, Zhang, Ren, ePrint 2026/3020**, “A Deterministic Subexponential-time
  Algorithm for the Discrete Logarithm Problem.” Same OpenAI BTN construction,
  deterministic variant, time `2^{O(b/sqrt(log log b))} = p^{o(1)}`, Lean-checked
  at `prove2.me`.

The repository `bochum-crypto/subexponential-ecdl` contains the paper and a Lean 4
formalization. Its README is explicit: **“Nothing to run. The algorithm is the object
the theorems are about, not a program to execute: `dlog` and the networks it queries
are `noncomputable`.”** The contraction solver is an **argument** (`ContractionSolver`),
not an implementation; running time is not modelled.

## The constants

Dias–Lima, arXiv:2611.00517, “Limits and Constants of OpenAI’s Claimed ETH Refutation,”
extracts the constants from the tensor-contraction proof:

- The bound beats brute force only beyond `n ≈ 10^32` (C=2), `10^126` (C=3), [pcc:unverified]
  `10^3517` (C=10) in the general form.
- For the tensor-contraction proof at bounded density, the certified running time stays
  above `2^n` unless **`log2(n+m) > 10^9`**; on random 3-CNF at threshold unless
  **`log2 n > 5 × 10^11`**.
- The interpolation route’s crossover is about `n = 2^65536` (base-2 logarithms).

So the construction is subexponential **asymptotically**, but it certifies no speed-up [pcc:unverified]
over brute force for any input that could be written down. It is not an executable or
practical prime-field ECDLP attack.

## What this means for the harness

The native measurements remain the practical frontier:

| method | fitted alpha |
|:--|--:|
| Pollard rho | 0.5160 |
| BSGS | 0.5407 |
| Pair-table MITM | 0.6889 |
| 3-sum k-sum | 0.7672 |
| Semaev S3 exhaustive | 1.0439 |

No executable candidate is below 0.5. The subexponential claim requires the OpenAI
contraction oracle, which is not published as code, is left uninterpreted in the Lean
formalization, and whose extracted constants put the crossover beyond any feasible
input. The correct status is: **asymptotic conditional construction found; practical
subexponential prime-field ECDLP remains open.**

## Novel attempts (2026-12-03)

- **Low-Hamming-weight factor base + SMT decomposition.** Base
  `{P : wt(x(P)) <= w}`, relation `S_3(x1,x2,xR)=0` as bit-vectors, z3.
  z3 returned `unknown` after 60 s at 16 and 20 bits (w=2) and `unsat` for w=1:
  a solver wall, not a measured exponent.
- **Low-Hamming-weight factor base + pair table.** New smoothness notion, same
  MITM loop: alpha = **0.6768** (R² 0.9922) over 20–26 bits, every log verified. [pcc:unverified]
  Indistinguishable from the ordinary base (0.6889); the base choice does not
  move the exponent.
- **ROBDD contraction of the low-weight relation.** Truth-table build is
  `2^(2b)` entries; at b=10 it reduces to 20 unique nodes, but at b=20 the
  construction alone is `2^40`, worse than rho's `2^10`. The truth-table route
  is closed; a symbolic BDD builder is the only remaining form, and arithmetic
  BDDs are expected to be exponential.
- **Level-2 theta bilinear addition.** Fitted a 4x4x4 tensor on 29 triples over
  `F_103`; nullity 0, so the naive theta model is not bilinear. The correct
  theta model (right line bundle/normalization) is still an open construction.
- **Frobenius–Stickelberger Wronskian circuit.** Verified the identity for
  m=3,4,5 (20/20 sum-O triples have determinant 0; non-O nonzero). This is a
  new summation identity: decomposition becomes a sparse linear circuit in the
  jets `(1,x,2y,℘'',...)`. Brute force is worse than rho; an ideal `poly(B)`
  circuit finder would give `n^(2/m)`, subexponential for `m ~ sqrt(log n)`.
  The open piece is the curve-specific sparse-circuit algorithm.
- **Prony/BM test of the jet code.** 60 base points over `F_1009`: all jet
  sequences have BM linear complexity 30/60, exactly the random value. No short
  recurrence; the jet code is random-like, so a poly(B) decoder is not
  available from the standard structure. The Frobenius/Prony route is closed.
- **Non-standard divisor.** Shifting all jets by a random point `T` also gives
  BM 30/60 for two shifts; the shifted code is random-like too. This closes the
  divisor/function-space variant.
- **Veronese degree-2 embedding.** Addition is projectively bilinear in
  `(1,x,y,x^2,xy,y^2)` (40/40), but the fit has no symmetric tensor (nullity 0)
  and the raw tensor is neither commutative nor associative. The non-constant
  2-cocycle blocks the `T^m` factorization.

## Exhausted novel object families (2026-12-03)

| object | test | outcome |
|:--|:--|:--|
| low-weight base + SMT | z3 on S_3 bit-vectors | `unknown` 60 s, b=16/20 |
| low-weight base + pair table | 20–26 bits | alpha 0.6768, no change |
| ROBDD of relation | b=10 truth table | 20 nodes, but build 2^(2b) |
| level-2 theta bilinear | 29 triples, F_103 | nullity 0, not bilinear |
| Frobenius–Stickelberger jets | m=3,4,5 | identity verified | [pcc:unverified]
| jet code BM | 60 points, F_1009 | 30/60 = random |
| shifted-divisor BM | two random shifts | 30/60 = random |

The Frobenius identity is the only new object that survived verification, and
its algorithmic core is a random-like minimum-weight circuit problem. No
subexponential attack has been found.

Neither is the hashed-base/BTN construction, and neither reaches below 0.5.
The measured conclusion is that novel factor-base choices alone do not help; a
new decomposition/contraction method is required.

## Structural no-go: associative bilinear laws need dimension ≥ 525,165

If an associative bilinear map on a `d`-dimensional `F_p`-space represents the
group law, the group embeds in `GL_d(F_p)`, so `n ∣ |GL_d(F_p)|`. For
`p = 0xFFEE3`, `n = 0x1006DB`, `gcd(n, |GL_6|) = 1` and
`ord_n(p) = 525165 = (n−1)/2`, so **no associative bilinear representation
exists below dimension 525,165**. This rules out the Veronese `T^m` /
associative-algebra family structurally, not just the fitted 6-dimensional
tensor. Lean artifact: `fast-ecdlp/lean/ECDLP/GLNoGo.lean`; the general Lagrange
step is axiom-clean, the numeric certificates use `native_decide`. Full note:
`prime-field-ic-big/GL_OBSTRUCTION.md`.

## What would change the status

1. An executable contraction solver with constants far below the Dias–Lima extraction.
2. A proof of OpenAI Theorem D.1 that survives the constant analysis.
3. A different relation source that avoids the BTN contraction entirely.

Absent one of these, further implementation repeats the measured negatives.
