# Protocol: rank-15 S5 special-resultant displacement gate

Date frozen: 2026-12-02 UTC. Branch:
`codex/pplus-s5-special-resultant-20261202`. Continuation draft PR: #6565.
Tracking-only PR #6558 merged before this protocol or any source existed.
Standing: prospective deterministic local algebra experiment,
`[pcc:unverified]`.

This protocol is frozen before candidate source, a scientific execution, or an
outcome exists. It authorizes one bounded Rust experiment on the public Prime31
fixture. It does not authorize an m=7 relation census, a complete ECDLP claim,
a speed claim, a pair-grid oracle, or amortization across targets.
[pcc:unverified]

## 1. Question and cost boundary

Let `M=2n=2^s`, and let the target-specialized fifth Semaev polynomial in
norm-one-torus coordinates be

```text
F_r(z1,z2,z3,z4)
  = S_5(z1+z1^-1, z2+z2^-1, z3+z3^-1, z4+z4^-1, r).
```

The merged parent study found a complete Laurent box `[-8,8]^4` and exact
rank 15 across the `(z1,z2)|(z3,z4)` coefficient split for both public targets.
Those are prior unverified replay results, not assumptions that a short
resultant generator exists. [pcc:unverified]

The present experiment asks whether the rank-15 channel survives two
binomial eliminations in a representation whose **generator-vector width**
has a recurrence with base strictly below four. Constant Toeplitz/Hankel
displacement rank alone is not a pass: the structured-linear-algebra cost is
quasi-linear in the matrix dimension when displacement rank is constant, so a
generator vector of length `Theta(M^2)` retains the forbidden base four.
[pcc:unverified]

An algorithmic promotion requires an exposed ordinary-field recurrence

```text
T_s, S_s <= C * rho^s * s^k,  fixed C,k and rho < 4,
```

covering one target's setup, zero decision, exact witness recovery, and a
complete finite miss. A low rank, a fitted slope, a short name for a resultant,
or a constant displacement rank does not satisfy this requirement.

## 2. Literature and repository review before design

The shared research KB was unavailable: `scripts/research-kb status` reported
that no executable was present, and no direct KB MCP endpoint was loaded. The
lead-atlas wrapper and the documented native-tool selection registry were also
unavailable. No exhaustive novelty claim is made.

Primary sources read:

- Bostan--Flajolet--Salvy--Schost, *Fast Computation of Special Resultants*,
  especially Theorem 1, Section 4.1/Lemma 7, and the power-projection bound.
  Composed sums/products can be quasi-linear in their output, while the general
  diamond product retains a superlinear dependence on output degree:
  <https://cs.uwaterloo.ca/~eschost/publications/BoFlSaSc05.pdf>.
- Bostan--Jeannerod--Schost, *Solving structured linear systems with large
  displacement rank*, especially the generator definition, Proposition 4, and
  the `O~(alpha^(omega-1) N)` solve bound:
  <https://cs.uwaterloo.ca/~eschost/publications/tcs.pdf>.
- Petit--Kosters--Messeng, *Algebraic approaches for the Elliptic Curve
  Discrete Logarithm Problem over prime fields*, Sections 3.1--3.2 and 5. Its
  relation-search cost retains the unsolved term `T(E,m,L)`, and it explicitly
  calls dedicated generalized root finding an open problem:
  <https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf>.
- Amadori--Pintore--Sala, *On the discrete logarithm problem for prime-field
  elliptic curves*, Sections 3.2--3.4. Its `m=7` crossover row assumes
  comparable system-solving costs; the reported experiments use only
  `m in {3,4,5}`:
  <https://iris.unitn.it/retrieve/e3835194-60e8-72ef-e053-3705fe0ad821/Amadori%2C%20Pintore%2C%20Sala%20-%20On%20DLP%20for%20prime-field%20EC%20%28rev%29.pdf>.
- Semaev, *Summation polynomials and the discrete logarithm problem on elliptic
  curves*, for the zero criterion and resultant recursion:
  <https://eprint.iacr.org/2004/031.pdf>.

Repository controls read:

- `research/pplus_torus_binomial_support_20261127/{PROTOCOL.md,REPORT.md}`;
- `research/pplus_pair_divisor_transfer_20261127/REPORT.md`;
- `problems/prime31-exact-pair-spectrum-query.md`;
- `research/prime31_summation_compression_20261122/iteration10/
  quotient_followup/DICKSON_PAIR_NORM_REVIEW.md`; and
- `research/prime31_summation_compression_20261122/iteration13/
  {RANK_STAR_CONTRACTION.md,EXPLICIT_KSUM_FRONTIER.md}`.

These sources fix the component target: with pair support `D=Theta(n^2)`, an
advance needs an exact empty-inclusive query in `O~(D^theta)` for `theta<1`
after comparable charged setup. Fast construction of a degree-`D` polynomial
is not itself such a query. [pcc:unverified]

## 3. Exact objects and specializations

Clear the Laurent denominator once:

```text
Fhat_r = (z1*z2*z3*z4)^8 * F_r.
```

`Fhat_r` has degree at most 16 in every variable. For each frozen `M`, define
the first special resultant and its deterministic scalar specialization

```text
R_(M,r)(z1,z2,z3) = Res_z4(Fhat_r, z4^M + 1),
A_(M,r)(z3)       = R_(M,r)(2,3,z3).
```

Define the twice-eliminated polynomial on one retained coordinate

```text
Q_(M,r)(z1,z2)
  = Res_z3(R_(M,r)(z1,z2,z3), z3^M + 1),
B_(M,r)(z2) = Q_(M,r)(2,z2).
```

The prospective degree bounds are

```text
deg A_(M,r) <= 16M,
deg B_(M,r) <= 16M^2.
```

The values `2` and `3` are coefficient-ring specializations, not claimed
torus leaves. Any denominator-free polynomial recurrence identity for the
symbolic coefficient vectors must survive them. A failure at these points is
therefore a lower bound only for that recurrence class; it is not a universal
arithmetic-circuit lower bound. [pcc:unverified]

For coefficients `a_0,...,a_(16M)` and `b_0,...,b_(16M^2)`, construct the
square Hankel matrices

```text
H1[i,j] = a_(i+j),  0 <= i,j < 8M,
H2[i,j] = b_(i+j),  0 <= i,j < 8M^2.
```

Record their exact ranks and elimination-pivot products over `Fp`. Also record
the Hankel displacement ranks under `Z*H-H*Z^T`. The matrix dimension and the
displacement rank are separate quantities. A full-rank `H2` supplies an exact
lower bound of `8M^2` state scalars for the frozen scalar linear-recurrence
representation even though its Hankel displacement rank is at most two.
[pcc:unverified]

## 4. Frozen public inputs and depths

Use registered fixture `icv1-fp31-tm3989-ae9db972`:

```text
p = 2147483647
E: y^2 = x^3 + 2147483644*x + 21
G     = (1391443431, 177979044)
[17]G = (1960828035, 1167167028)
```

Only the public target abscissae enter `Fhat_r`. Execute exactly the depths

```text
M in {2,4,8}.
```

Each target is built and run in a separate fresh candidate process and a
separate fresh verifier process. No evaluated polynomial, transform, rank
state, or transcript may pass between the targets. The run is deterministic;
`seed_manifest=null` and there is no pseudorandom stream.

## 5. Candidate construction

The Rust candidate must:

1. construct the actual pair-invariant S5 polar through the padded Semaev
   resultant and subset-dynamic determinant used by the merged parent;
2. specialize one public target and produce the full cleared `17^4`
   coefficient tensor;
3. compute `A_(M,r)` by repeated Graeffe/binomial norm steps
   `e(w)^2-w*o(w)^2`, using ordinary coefficient arithmetic and no roots;
4. compute `B_(M,r)` by evaluating the retained variable at every interpolation
   point `0..16M^2`, applying the same nested Graeffe resultants, and exact
   interpolation over `Fp`; and
5. emit every coefficient, exact operation counters, nonzero counts, degrees,
   Hankel ranks, pivot products, dimensions, and explicit forbidden-operation
   markers.

Karatsuba multiplication of coefficient polynomials is allowed. An FFT over a
root or pair grid is forbidden. The candidate must not enumerate a torus root,
leaf pair, or pair-spectrum entry.

## 6. Independent verifier and analyzer

The verifier shares no Rust module with the candidate. It must:

1. build S5 directly in `(x1,x2,x3,x4,r)` using all 720 determinant
   permutations and four independent binomial substitutions;
2. reconstruct the cleared coefficient tensor coefficient-for-coefficient;
3. at every required interpolation point, compute scalar resultants with an
   independently written Euclidean resultant routine rather than Graeffe;
4. reconstruct `A_(M,r)` and `B_(M,r)` by independent divided-difference
   interpolation, compare every coefficient, and recompute ranks and pivot
   products; and
5. reject any target mismatch, cross-target marker, missing coefficient,
   forbidden pair materialization, or inconsistent operation count.

A third Rust analyzer reparses both complete records, reconstructs both Hankel
matrices, recomputes their ranks, checks the frozen ratios, and applies only the
decision rule below. Candidate and verifier may share the public constants and
line-oriented schema, but no implementation module.

## 7. Prospective decision rule

### Exactness gate

All are required for both targets and all three depths:

1. the independent cleared S5 tensors agree coefficient-for-coefficient;
2. candidate and verifier agree on every coefficient of `A_(M,r)` and
   `B_(M,r)`;
3. all declared degrees, nonzero counts, Hankel ranks, pivot products,
   displacement ranks, and operation counters reparse and recompute;
4. all forbidden-operation markers are zero; and
5. the analyzer returns zero errors.

Any failure gives `INVALID_STOP`.

### Scoped outcomes

- `SECOND_GENERATOR_BASE4_STOP`: for both targets, `H2` is full rank at every
  frozen depth and its exact dimensions follow `8M^2`, hence adjacent widths
  have ratio four. This closes only the frozen scalar Hankel-generator route;
  it does not rule out another representation or recurrence class.
- `SPECIAL_RESULTANT_GENERATOR_LEAD`: at least one target has a verified exact
  second-stage generator width strictly below the full bound and the sequence
  is consistent with base below four at all frozen depths. This is only a lead.
  Before another run, freeze a new protocol containing the explicit recurrence,
  one-target setup/query costs, exact witness recovery, complete finite misses,
  and sensitivity controls. [pcc:unverified]
- `INDETERMINATE_CAP`: a prospective resource cap is reached after preserving
  the partial record; no miss, rank verdict, or extrapolated recurrence follows.

No outcome of this diagnostic alone is `ALGORITHM_PASS`.

## 8. Resource, custody, and proof model

Run locally, as explicitly requested by the owner, with one process per target,
one thread, at most 1 GiB RSS, and 20 minutes per process. Build artifacts go to
a memory-backed target directory because the shared filesystem is nearly full.
Retained text evidence is capped at 32 MiB per process. A cap returns
`INDETERMINATE_CAP`.

Commit and hash all candidate, verifier, analyzer, manifest, and wrapper source
before the first scientific execution. Run `scripts/checkpoint.sh gate` and do
not launch if it fails. Preserve stdout, stderr, exit status, wall/RSS record,
Rust version, source commit, and SHA-256 for every artifact. Failed and capped
runs remain in evidence.

All inputs, coefficients, and rank witnesses are public. The proof object is a
deterministic coefficient transcript plus independently recomputed resultant
and pivot certificates. This is deliberately **not** called a zero-knowledge
proof: there is no private witness or random seed to hide, and no zkVM or
trusted execution backend is in scope. `seed_manifest=null` means no seed was
used, not that a seed was omitted. Until a signed PCC verifier covers the
artifacts, every result remains `[pcc:unverified]`.
