# `quartic-ic` implementation audit

This note records what the paired `quartic-ic` pull requests implemented and
what their passing tests do not establish.  It is a historical implementation
audit, not a new solver or performance claim.

## Primary repository records

- [`isogeny-labs/crypto` PR #1389](https://github.com/isogeny-labs/crypto/pull/1389)
  merged into `main` on 2026-10-05.  Final head:
  `6c6247bde5e585642773ed5b6b933b4ec4c6fd4f`; merge commit:
  `7ea1db7a6b4b6962f3fa38d70ac65300d25ceb4b`.
- [`isogeny-labs/cryptanalysis` PR #290](https://github.com/isogeny-labs/cryptanalysis/pull/290)
  merged on 2026-10-05.  Final head:
  `3b14ec30de6c79fbc9dd72f4ed3eb8ea19d5a642`; merge commit:
  `54cbf1dc27879b9bd441df7b64e2c629e9d9d9ea`.  That merge is an ancestor
  of the current default branch.

The former `aburan28/*` URLs redirect to the `isogeny-labs/*` repositories.
The two PRs added corresponding 13-file, 1,856-line implementations.  Their
final-head core and CLI snapshots were byte-identical and those corresponding
files remain identical on current `main`:

| Artifact | SHA-256 |
| --- | --- |
| Core | `54ef65c7325a7c850741a8def84ee2b2ceddcc3689a0879afd2796eb7cb01e52` |
| CLI | `0f71936014b3ff54dacc9dc6b642c88bea60b70a658f6e42c467aab73f11a069` |
| Protocol | `d4f6ca4e9a5cacecff96608a643e6c45c092997bb049e3b8a094cd20f36b08f4` |

The audited primary files are the
[`README`](https://github.com/isogeny-labs/crypto/blob/6c6247bde5e585642773ed5b6b933b4ec4c6fd4f/research/bielliptic_quartic_20261005/README.md),
[`PROTOCOL.md`](https://github.com/isogeny-labs/crypto/blob/6c6247bde5e585642773ed5b6b933b4ec4c6fd4f/research/bielliptic_quartic_20261005/PROTOCOL.md),
and
[`bielliptic_quartic.rs`](https://github.com/isogeny-labs/crypto/blob/6c6247bde5e585642773ed5b6b933b4ec4c6fd4f/src/cryptanalysis/bielliptic_quartic.rs).

## Mathematical classification

The implemented family is

```text
C: v^4 = x^3 + a*x + b,
E: y^2 = x^3 + a*x + b,
pi(x,v) = (x,v^2),
```

over prime fields in the hard-bounded range `5 <= p <= 257`.  Its projective
closure is

```text
V^4 = X^3*Z + a*X*Z^3 + b*Z^4.
```

The elliptic discriminant gate makes this plane quartic smooth.  A smooth
plane quartic has genus `3` and is non-hyperelliptic.  Consequently this is
not an explicit hyperelliptic-cover construction.

The morphism `pi:C -> E` is generically degree two.  The implementation
constructs full line-section principal-divisor certificates on `C`, including
multiplicity and infinity data, pushes each section through `pi`, and checks
that the resulting elliptic sum is zero.  Only after this norm/pushforward
projection does it build linear-algebra columns.  Those columns are folded
points of `E`, not canonical divisor classes in `Jac(C)`.  Deck-conjugate
quartic points are deliberately identified after projection even though their
Prym components can differ.

## Exact evidence boundary

The retained evidence supports:

- exact tiny-field line-section construction and independent certificate
  verification;
- checked elliptic norm sums;
- bounded projected linear algebra and supplied-target elliptic recovery;
- the frozen `p=53`, `a=2`, `b=1`, `#E=59` fixture, with 45 rational quartic
  points, 79 certified sections, 22 nonidentity norm images, 11 folded
  columns, and rank 11;
- nine native tests covering 118 known-answer scalar controls over two
  generators and all 990 secant pairs; and
- the recorded final CI results: 31 successful checks in `crypto` and 90 in
  `cryptanalysis`.

It does **not** establish:

- a hyperelliptic construction;
- canonical representation, validation, reduction, equality, addition,
  negation, or scalar multiplication for the full genus-three Jacobian;
- a relation matrix over a full-Jacobian factor base;
- arbitrary Jacobian target decomposition;
- large-prime recombination, extension-field descent, production parameters,
  scaling, or comparative advantage; or
- a general Jacobian index-calculus solver.

The accurate handoff wording is:

> `quartic-ic` is a certified, hard-bounded non-hyperelliptic genus-three
> plane-quartic relation experiment whose linear algebra and target recovery
> occur after projection to the elliptic norm factor.  Its tests validate that
> tiny-field projected diagnostic; they do not validate hyperelliptic covers,
> full Jacobian arithmetic, or full Jacobian index calculus.

The PR title uses “index calculus,” but the PR body and retained source
documents preserve these limitations.  The separate full-Jacobian solver
acceptance gate still requires genuine Jacobian relations, independently
checked linear algebra and target decomposition, reproducible output checks,
explicit supported parameters, and complete accounting for preprocessing,
failed searches, duplicates, memory, and total runtime.
