# Frozen protocol: cyclic pair-support zero-test decoder

Frozen: 2026-11-30, before implementation or execution.

Status: protocol only. No result exists in this file. All future measurements
remain `[pcc:unverified]` unless separately admitted.

## 1. Question and claim boundary

Test one coordinate-defined mechanism for the missing prime-field IC
decomposition oracle.  Let

```text
V = g * mu_d subset F_p^*,
F = { P in E(F_p) : x(P) in V },
X = { x(P + Q) : P,Q in F and P + Q != O }.
```

Both signs of every lifted abscissa are in `F`.  Define the square-free
pair-support polynomial

```text
H_X(Z) = product_{u in X} (Z-u).
```

For a target `R`, a lifted cyclic index pair `(i,j)`, and signs
`sigma,tau in {+1,-1}`, evaluate

```text
M_R^(sigma,tau)[i,j]
  = H_X(x(R - sigma P_i - tau P_j)).
```

An invalid factor-base row or column is assigned the nonzero value `1`.
Infinity is handled as a separate exact support bit.  Because `F` is closed
under negation, a zero is equivalent to

```text
R - sigma P_i - tau P_j in F + F,
```

and therefore gives a complete signed four-point decomposition.  Every zero
must be checked against a point-keyed pair table and replayed as an explicit
witness.  This equivalence, not a low rank of a Semaev evaluation matrix, is
the semantic gate.

The candidate mechanism is that the cyclic indexing of `g*mu_d` makes these
dense, exact zero-test matrices have bounded cyclic displacement rank or
linear-size two-dimensional Fourier support.  Such structure would be only a
component lead: this protocol does **not** claim that the matrix can be built
sublinearly, that its zeros can be decoded in polylogarithmic time, or that an
ECDLP exponent changes.

## 2. Prior-work and repository boundary

The mandatory `scripts/research-kb status` call returned
`research-kb: no executable found; set RESEARCH_KB_BIN or put research-kb on
PATH`.  The fallback review used repository primary records and primary paper
text.

Repository records already cover the factor-base set `g*mu_d`, its Kummer
tower presentation, matched-random relation yield, cyclic-norm folding, F4
degree growth, and exact pair-spectrum queries.  In particular:

- `docs/ic/factor-base-encyclopedia/README.md` sections 0.1 and A4 report that
  the high-degree multiplicative-coset form has random-level yield and that a
  known cyclic-norm representation still emits degree `Theta(B)` target
  output;
- the historical problem record
  `problems/prime31-exact-pair-spectrum-query.md` (latest inspected object
  `de17330d62`) requires an exact empty-inclusive sublinear query and warns
  that low ordinary rank is not a decoder;
- `research/fp_ic_p25_20261129/LEDGER.md` (inspected historical object
  `f407fb3506`) identifies the required `m=4` query as polylogarithmic in the
  pair-spectrum size for the `r^(2/5)` target.

Primary-paper fallback:

- Semaev, ePrint 2004/031, supplies summation-polynomial decomposition;
- Petit--Kosters--Messeng, PKC 2016, leaves prime-field algebraic solving
  complexity open;
- McGuire--Mueller, ePrint 2017/1262, states that its prime-field IC algorithms
  remain exponential and worse than square-root algorithms;
- Joux--Vitse, ePrint 2011/020, concerns cover/decomposition over extension
  fields, not this prime-field cyclic query.

Searches for elliptic pair-spectrum displacement rank, cyclic addition
matrices, and multiplicative-coset Fourier decoders found no direct primary
paper describing this exact matrix test.  This is an absence of located hits,
not a novelty proof.  The factor base itself is established prior work; only
the named displacement/Fourier mechanism is being tested.

## 3. Frozen public toy panel

Use short Weierstrass curves `y^2=x^3+a*x+b` over these public prime fields:

| cell | `p` | `a` | `b` | `d` values |
|---|---:|---:|---:|---|
| F0 | 65537 | 5 | 7 | 8, 16, 32, 64 |
| F1 | 786433 | 11 | 19 | 8, 16, 32, 64 |
| F2 | 2013265921 | 2 | 7 | 8, 16, 32, 64 |

All discriminants are checked nonzero at runtime and every `d` divides
`p-1`.  These are toy coordinate-structure cells, not security-sized curves,
not a random sample of all curves, and not evidence of an asymptotic family.

Find the least primitive root by exact factorization of `p-1`; set
`zeta = primitive^((p-1)/d)`.  A SplitMix64 stream with master seed
`0x6a09e667f3bcc909` proposes nonzero coset multipliers.  Accept the first
coset with at least `ceil(d/3)` lifted abscissae.  Use the smaller square root
as canonical `P_i`; both signs enter `F`.  Record the accepted proposal count,
root order checks, lift mask and all curve/factor-base cardinalities.

Two target arms are mandatory:

1. `fresh`: deterministic hash-to-curve from a domain-separated seed;
2. `planted`: a non-infinite sum of four deterministically selected distinct
   signed factor-base points, with the four source indices retained only for
   verification, never for matrix construction.

For every target, construct all four sign blocks.  Pair-support setup and
target work are counted separately in field multiplications, inversions,
point additions, table probes, polynomial factors and wall time.  Misses are
fully charged.

## 4. Exact metrics

For each sign block over `F_p`, record:

- matrix rank;
- cyclic Hankel displacement rank
  `rank(M - S*M*S)`;
- cyclic Toeplitz displacement rank
  `rank(M - S*M*S^-1)`;
- exact two-dimensional NTT support size using the same order-`d` root;
- zero count, baseline pair-table hit count, zero/hit mismatch count;
- recovered and replayed witness count;
- the same ranks/support for a deterministic global entry shuffle;
- the same ranks/support for a synthetic cyclic-Hankel positive control with
  approximately matched zero density and nonzero values taken from the arm.

Here `S` is the forward cyclic permutation matrix.  The implementation must
check that a synthetic matrix `C[i,j]=h[(i+j) mod d]` has Hankel displacement
rank zero.  NTT followed by inverse NTT must reproduce every input matrix.
Ranks are recomputed by independent pivot orders; disagreements are failures,
not averaged.

Aggregate medians and ranges by `(field,d,target,control)`.  Fit the
least-squares slopes of `log2(min displacement rank)` against `log2(d)` and
of `log2(Fourier support)` against `log2(d)` only when all fitted values are
nonzero.  The raw cells remain authoritative.

## 5. Frozen decision rule

`STRUCTURE_ADVANCE` requires all of the following on **both** target arms in
all three fields at `d=32,64`:

- every semantic mismatch count is zero and every reported zero has a replayed
  four-point witness;
- every sign block has minimum displacement rank at most 8;
- every sign block has Fourier support at most `8d`;
- the positive control passes and the shuffled control does not improve either
  median metric by more than 10% relative to the geometry arm.

`DENSE_STRUCTURE_STOP` applies when semantic checks pass and, at both
`d=32,64`, the cross-field median of

```text
min displacement rank / d >= 0.50
```

and the cross-field median of

```text
Fourier support / d^2 >= 0.50
```

for each target arm.  This stops only the bounded displacement/Fourier
mechanism for this zero-test representation.  It is not a lower bound for all
decomposition algorithms or all coordinate systems.

Any other complete outcome is `INCONCLUSIVE_STRUCTURE`.  A semantic,
replay, rank-repeat, NTT-roundtrip, source-hash or A/A failure is
`INSTRUMENT_FAILURE` and decides no mathematics.

## 6. Reproducibility and custody

The implementation, source SHA-256, compiler version, exact command, raw
JSONL, summary, stderr/stdout and verifier output must be committed.  Run the
same binary twice and require byte-identical canonical JSONL after excluding
wall-clock fields; retain both output hashes.  A separately implemented
verifier recomputes curve membership, each disclosed witness sum, all
cardinality/decision arithmetic, and raw/summary hashes.

No result wording may say `novel algorithm`, `subexponential ECDLP`, or
`r^(2/5)` without a separately proved construction/query algorithm, full
relation and linear-algebra accounting, a growing prime-order curve family,
and an end-to-end Lean theorem.  If this arm stops, the next candidate is
frozen separately rather than silently changing this protocol.
