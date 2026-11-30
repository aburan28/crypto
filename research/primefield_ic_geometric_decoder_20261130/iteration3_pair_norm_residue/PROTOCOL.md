# Protocol 003: Dickson pair-norm residue census

Frozen: 2026-11-30, before candidate or verifier implementation.  This is a
bounded structural experiment, not a claimed ECDLP algorithm or lower bound.
All conclusions remain `[pcc:unverified]`.

## Question

Protocol 001 found dense ordinary/Fourier structure in an exact cyclic
pair-support zero test.  Protocol 002 found maximal natural and Gray Kummer
tensor-train ranks for the same values.  This experiment changes the algebra:
it eliminates one complete **Dickson pair scheme multiplicatively** before
examining the surviving second-pair state.

For the normalized Dickson polynomials

```text
D_1(T) = T,
D_(2m)(T) = D_m(T)^2 - 2,
q_(s,p)(T) = T^2 - s T + p,
D_(2^t)(T) mod q_(s,p) = u_t(s,p) T + v_t(s,p),
```

the exact recurrence is

```text
u_0 = 1,                       v_0 = 0,
u_(j+1) = u_j^2 s + 2 u_j v_j,
v_(j+1) = v_j^2 - u_j^2 p - 2.
```

When `D_n` is square-free, `u_t=v_t=0` is the unordered distinct-root pair
scheme of size `N=n(n-1)/2`.  For a finite target abscissa `r`, let
`Phi_r(A,B)` be the exact fifth Semaev polynomial on the two unordered pairs
`A=(s,p)`, `B=(S,P)` and `r`.  The candidate first-pair norm is

```text
G_r(B) = product over A in Pair(D_n) of Phi_r(A,B).
```

Thus `G_r(B)=0` exactly when at least one first pair completes `B` on the
full algebraic Dickson fibre.  The experiment asks whether the full
second-pair residue has a compact norm-one-torus character representation,
or already needs `Theta(n^2)` live coefficients before a second elimination.

This is the precise nonlinear multiplicative-rectangle lead named by Protocol
002.  It is not the already-rejected claim that the elliptic pair support is
itself another uniform `D_2` fibre.

## Closure and prior-work boundary

Before freezing, the following committed work was inspected:

- `problems/prime31-exact-pair-spectrum-query.md` at object `de17330d62`,
  especially its requested Dickson remainder transfer and `o(n^2)` live-state
  gate;
- `research/pplus_dickson_s5_structure_20261127/REPORT.md` at that object,
  including the exact rank-15 polar form and the recurrence above;
- the leaf-to-pair norm identity and explicit failure of automatic `D_2`
  inheritance in
  `iteration10/quotient_followup/DICKSON_PAIR_NORM_REVIEW.md`;
- the factor-base encyclopedia and Protocols 001--002.

The quotient recurrence, Semaev resultants, Dickson fibres, multiplicative
norm, and Fourier/character analysis are prior techniques.  No novelty or
priority claim is made.  The new item is only this exact combination, frozen
panel and measured residue object.  The repository KB wrapper has no
executable in this workspace; absence of a local hit is not evidence of
literature novelty.

## Exact formulas

For a pair with invariants `(s,p)`, write

```text
S3_(s,p)(z) = c2 z^2 + c1 z + c0,
c2 = s^2 - 4p,
c1 = -2(s(p+a)+2b),
c0 = (p-a)^2 - 4bs.
```

The candidate must compute

```text
S4_(S,P,r)(z) = Res_w(S3_(S,P)(w), S3(w,r,z)),
Phi_r(A,B)    = Res_z(S3_A(z), S4_B,r(z)).
```

For distinct first-pair roots `c2 != 0`, it may reduce the quartic modulo the
monic quadratic and use the exact quadratic norm.  A second-pair diagonal is
not part of `Pair(D_n)`, but it must be evaluated by the correct linear
diagonal formula to give a deterministic full `n by n` character-analysis
extension.  Target infinity is out of scope and must not be encoded as an
affine `r`.

## Frozen panel

Fields and curve in every field:

| id | prime `p` | curve |
|---|---:|---|
| F0 | 65,537 | `y^2=x^3+x+1` |
| F1 | 786,433 | `y^2=x^3+x+1` |
| F2 | 2,013,265,921 | `y^2=x^3+x+1` |

Use `n=8,16,32,64`.  In each field choose the least primitive root `g`, set
`eta=g^((p-1)/(4n))`, and order the `n` distinct roots as

```text
x_i = eta^(2i+1) + eta^(-(2i+1)),  0 <= i < n.
```

The candidate must verify `D_n(x_i)=0`, root distinctness, and
`N=n(n-1)/2`.  The curve discriminant and every denominator used by the
resultant shortcut must be checked nonzero in its named chart.

Two target arms are fixed:

1. `fresh`: the first canonical curve point at or after the SplitMix64-derived
   x-coordinate with master seed `0xbb67ae8584caa73b` xor the field and size;
2. `planted`: the first lexicographic four distinct lifting Dickson roots and
   sign pattern whose point sum is finite, with its four points retained for
   direct group-law replay.

The planted source must split into two distinct-root pairs and must make the
corresponding `Phi` and `G` values zero.  Algebraic zeros involving nonlifting
roots are counted but are not called rational ECDLP witnesses.

## Arms and measurements

For every field, size and target, emit the full canonical `n by n` extension
of `G`, its SHA-256-bound raw row, and:

- number of distinct second pairs with `G=0`;
- equality of `G(B)=0` with a direct scan of all first-pair `Phi(A,B)` values;
- ordinary matrix rank under forward and reverse pivots;
- exact two-dimensional NTT support and inverse round trip;
- field multiplications and inversions used by the norm construction;
- `N`, `n^2`, and normalized rank/support.

Controls:

- **shuffled:** a deterministic global permutation of the exact norm matrix;
- **character positive control:** `eta^(4(i+j))`, an exact rank-one cyclic
  character with one nonzero two-dimensional Fourier coefficient;
- **planted witness control:** the retained four curve points replay to the
  target and the named algebraic entries are zero.

Run the complete candidate twice.  Raw mathematical output must be
byte-identical.  Wall time is diagnostic only and is not a speed comparison.

## Independent verification

A separately structured verifier must:

- reconstruct the Dickson roots and recurrence checks;
- reconstruct both targets and replay every planted point sum;
- independently evaluate all emitted matrices through `n<=32` and a frozen
  deterministic set of 128 second-pair/diagonal positions per `n=64` cell;
- recompute all full-matrix ranks, Fourier supports and round trips from the
  emitted matrices;
- check the direct-zero equivalence counts and both controls; and
- reject any changed field, size, curve, seed, row count or decision.

The verifier may use a Sylvester determinant for sampled `Phi` checks while
the candidate uses quadratic remainders; this is the intended implementation
independence.

## Frozen decision rule

The decision sizes are `n=16,32,64`.

`PAIR_NORM_DENSE_STOP` applies if, in every field and both target arms at
`n=32,64`, the exact norm residue has both

```text
rank / n >= 0.75
Fourier support / n^2 >= 0.75,
```

the fitted `log2(state)` slope for Fourier support over `n=8,16,32,64` is at
least `1.75`, all exactness checks pass, and the positive control is rank one
with support one.  This stops only the direct norm-one-torus character residue
and does not prove that every nonlinear transfer needs quadratic state.

`PAIR_NORM_COMPACT_FOLLOWUP` applies if every correctness/control check passes
and either rank is at most 8 or Fourier support is at most `8n` in every
`n=32,64` geometry cell.  The next step would then be an explicit direct
coefficient recurrence, empty-inclusive locator, witness recovery and charged
cost proof; compact measurements alone are not an algorithm.

All other outcomes are `INCONCLUSIVE`.  Any semantic mismatch,
non-byte-identical repeat, failed planted replay, rank-pivot disagreement,
Fourier round-trip failure or positive-control failure is
`INVALID_EXPERIMENT`, not evidence for or against the lead.

## Claim boundary and next branches

Even a passing compact result would concern the full algebraic Dickson fibre,
not its rational lift-filtered subset, relation yield, sparse linear algebra,
or an end-to-end prime-field ECDLP.  A dense stop would rotate to a genuinely
different target-specific locator (elliptic-normal secants with an explicit
query map), rather than another ordering of these values.  A Lean proof is
reserved for a complete admitted algorithm; this protocol makes no such
claim.
