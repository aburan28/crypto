# Protocol 017: signed Mumford-pair quotient lift

Protocol ID: `PRIMEFIELD-IC-SIGNED-MUMFORD-LIFT-017`

Frozen: 2026-11-30, before implementation, solver execution, target scoring,
or timing. Status: `[pcc:unverified]`.

## Question

Can four signed factor-base points summing to a target be located through their
unreduced Mumford pair `(q,Y)`, without norm squaring and without enumerating
coefficient triples, factor-base pairs, triples, four-subsets, or quartic root
sets? The experiment tests whether the sparse signed equations have a smaller
complete elimination-and-recovery profile than Protocol 006's norm remainder
and Protocol 016's norm quotient lift.

## Literature and repository boundary

The shared research KB is unavailable: `scripts/research-kb status` returned
`research-kb: no executable found`. The fallback review checked:

- Lange, *Efficient Arithmetic on Genus 2 Hyperelliptic Curves over Finite
  Fields*, Theorem 2.2, <https://eprint.iacr.org/2002/121>. Mumford pairs
  `(u,v)` with `u | v^2-f` and Cantor arithmetic are established prior art.
- Gorla--Massierer, *An Optimal Representation for the Trace Zero Subgroup*,
  <https://eprint.iacr.org/2014/333>. Mumford representation on elliptic and
  hyperelliptic curves and Frobenius-compatible divisor encoding are prior art.
- Arnold--Giesbrecht--Roche, *Sparse interpolation over finite fields via
  low-order roots of unity*, <https://arxiv.org/abs/1401.4744>, and
  Josz--Lasserre--Mourrain, *Sparse polynomial interpolation: sparse recovery,
  super resolution, or Prony?*, <https://arxiv.org/abs/1708.06187>. Root-of-
  unity sparse interpolation, Hankel kernels, and Prony support recovery are
  prior art; they do not by themselves locate this unknown elliptic divisor.
- Diem, *On the discrete logarithm problem for prime-field elliptic curves*,
  <https://eprint.iacr.org/2017/609>, Amadori et al., *A New Index Calculus
  Algorithm for the ECDLP*, <https://eprint.iacr.org/2017/1262>, and Semaev,
  <https://eprint.iacr.org/2004/031>. Prime-field decomposition and summation-
  polynomial searches are the established comparison boundary.
- Repository Protocols 006 and 016. Protocol 006 defines the exact norm-
  remainder locus. Protocol 016's quotient lift is exact on two retained
  `n=5` development cells but reached 900 seconds with no output on the first
  refrozen `n=10` diagnostic.

No checked source was found applying the exact signed lift below to this
root-of-unity elliptic factor base. That search gap is not a novelty or
priority proof.

## Exact signed divisor bridge

Let

```text
E: y^2=f(x)=x^3+a*x+b,       T=(r,s),
q=x^4+q3*x^3+q2*x^2+q1*x+q0,
Y=y3*x^3+y2*x^2+y1*x+y0.
```

For four points `P_i=(x_i,y_i)` with distinct abscissas, the unreduced
Mumford pair is

```text
q=product_i (x-x_i),       Y(x_i)=y_i.
```

The conditions

```text
q*h = x^n-1,              Y^2-f = q*k
```

with monic `h` of degree `n-4` and `deg(k)<=2` imply that every `x_i` is an
`n`-th root of unity and `(x_i,Y(x_i))` lies on `E`. Since `p` does not divide
`n`, `x^n-1` is squarefree, so `q` supplies four distinct abscissas. Unlike the
norm system, a polynomial `Y` explicitly fixes the rational sign at each root;
nonsplit fibers cannot enter an accepted solution.

To impose `P_1+...+P_4=T`, construct an `L(5O)` section
`F=A(x)+B(x)y` that vanishes at the four points and at `-T`. Two disjoint
projective charts cover every nonzero `B` of degree at most one:

### Main chart `B=x+b0`

Write the degree-at-most-three remainder

```text
C=(x+b0)*Y-y3*q = c3*x^3+c2*x^2+c1*x+c0.
```

Require

```text
c3=0,                    C(r)+s*(r+b0)=0.
```

Then `A=-C` has degree at most two, `F(P_i)=0`, and
`F(-T)=A(r)-s*(r+b0)=0`.

### Boundary chart `B=1`

Require

```text
y3=0,                    Y(r)+s=0.
```

Then `A=-Y` has degree at most two, `F(P_i)=0`, and `F(-T)=0`. The case
`B=0` cannot vanish at four distinct abscissas because `deg(A)<=2`.

The divisor of a nonzero `F in L(5O)` has five zeros and pole `5O`, so the
five zero points sum to `O`; with `-T` as the fifth zero, the four factor-base
points sum to `T`. The executable must still recover every point and replay
the group sum directly. The experiment does not accept the divisor argument
as a substitute for replay.

## Frozen solver

For each chart, introduce coefficients of monic `h` and quadratic `k`, and
solve all coefficients of

```text
q*h-(x^n-1)=0,
Y^2-f-q*k=0,
```

together with that chart's two equations. Every displayed coefficient equation
has total degree at most two. Use a reduced lexicographic Groebner basis with
auxiliary variables before signed divisor variables. Recover solutions only
through staged univariate eliminants and complete scans of `F_p`; verify every
original coefficient equation before accepting a tuple.

The solver may not enumerate coefficient pairs/tuples, root quartics,
four-subsets, triples, or factor-base pairs. Duplicate `(q,Y)` solutions across
algebraic branches are canonicalized before point recovery. A missing staged
eliminant, non-shape basis, timeout, memory limit, or solver exception is
retained as `INCOMPLETE`, not reclassified as absence of witnesses.

## Frozen cells, seeds, and limits

Reuse the twelve Protocol 006/016 cells exactly:

```text
(p,a,b)=(31,5,10),(61,6,29),(101,8,15)
n=5,10; arm=fresh,planted.
```

The `n=5` cells are the development panel and the `n=10` cells are held out.
Targets, target seeds, planted IDs, and factor-base ordering come byte-for-byte
from Protocols 004/006. `SEEDS.json` fixes every new random stream. No failed,
empty, or slow cell may be replaced.

Each cell/chart/control process has a 900-second wall limit, one thread, and a
4-GiB RSS limit. EKS Spot is the preferred qualified backend. If EKS cannot be
reached, local output is explicitly nonqualifying development evidence.

## Controls and measurements

For every cell retain:

1. complete generic 2+2 witnesses, hashes, and direct group replay;
2. Protocol 006 remainder status and complete symbolic/recovery counts;
3. Protocol 016 quotient status and complete symbolic/recovery counts;
4. main-chart and boundary-chart solution counts, duplicates, rejected tuples,
   point recovery, witness hashes, and chart coverage;
5. a seeded support-matched random-bilinear control for each chart, obtained by
   replacing coefficients on the exact nonzero monomial supports of the two
   chart equations while retaining the quotient and curve-validity equations;
6. a planted positive control reconstructed from the declared planted witness,
   independent of the Groebner solver; and
7. Protocol 015's direct-pair operation count and result digest.

Measure equation/variable counts, individual degrees and terms, Groebner basis
polynomials/terms/max degree, each staged eliminant degree, field evaluations,
branches, candidate `(q,Y)` pairs, exact divisions, interpolation checks,
factor-base evaluations, group additions, witnesses, wall time, and peak RSS.
Wall/RSS are diagnostics and never replace algebraic work counts. Failed cells
remain in every aggregate.

## Custody and independent verification

- Freeze protocol, seeds, producer, independent verifier, Lean source,
  commands, dependency versions, and hashes before the first measured run.
- Qualified evidence requires two fresh invocations with byte-identical
  canonical scientific JSON; timing lives in separate receipts.
- The verifier must not import the producer. It reconstructs factor base,
  target, `q*h`, `Y^2-f=q*k`, chart equations, signed points, direct witness
  set, random-control stream, predecessor bindings, and decision.
- Reject mutations of the curve coefficient, target sign, one `q`, `Y`, `h`,
  and `k` coefficient, chart equation, planted control, witness hash, random
  coefficient, operation count, predecessor digest, and decision.
- Retain every pre-freeze and failed trial. A post-freeze source repair requires
  a disclosed refreeze before any replacement execution.

## Lean obligations

The pinned Lean file must prove, without `sorry` or `admit`:

1. `q*h=x^n-1` and `q(z)=0` imply `z^n=1`;
2. `Y^2-f=q*k` and `q(z)=0` imply `Y(z)^2=f(z)`;
3. the main-chart coefficient `c3=0` makes `A=-C` degree at most two and the
   target equation gives `F(-T)=0`;
4. the boundary-chart equations give the same pointwise and target identities;
5. either chart plus `q(z)=0` gives `F(z,Y(z))=0`.

The Lean boundary does not certify empirical Groebner completeness, factor-base
construction, the divisor/group-sum theorem, Python, timing, or an ECDLP
complexity claim. Direct executable replay remains mandatory.

## Frozen decisions

- `SIGNED_MUMFORD_LIFT_ADVANCE`: all twelve cells complete, both charts recover
  exactly the direct witnesses, every control passes, and total symbolic plus
  recovery work is strictly below both Protocol 006 and Protocol 016 in every
  held-out cell without enumerating pairs or subsets.
- `SIGNED_MUMFORD_EXACT_BUT_EXPANDED`: exactness and controls pass, but the lift
  matches/exceeds a predecessor or expands to an equivalent enumeration.
- `SIGNED_MUMFORD_LIFT_INCOMPLETE`: at least one qualified cell reaches a
  frozen resource bound or lacks staged eliminants, with completed cells exact.
- `INVALID_EXPERIMENT`: any custody, algebra, exact replay, A/A, verifier,
  mutation, or source-binding check fails.

This is a bounded solver-presentation experiment. It makes no novelty,
subquadratic, subexponential, scalar-recovery, or complete-ECDLP claim.
