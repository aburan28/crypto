# Genus-two theta counts and polynomial equality

The four point counts in [#8447](https://github.com/isogeny-labs/crypto/pull/8447)
agree with an independent enumeration over two fields. Its Rust fixtures
count membership in the theta divisor. They do not evaluate a net quotient,
and the geometric dimension argument in [§3, O2](https://github.com/isogeny-labs/crypto/blob/73986fd421dc1842bd47dc67cf3a747c3ae3dd8b/research/elliptic_net_lhalf_genus2_20261216/GENUS2_OBSTRUCTION.md#L163-L167)
does not by itself determine the number of rational zeros. [pcc:unverified]

## Independent check

For the four odd-degree curves in [check.rs](check.rs), let N₁ and N₂ count
points over the prime field and its quadratic extension, including the one
point at infinity. The first test counts square roots of each field element by
enumeration in each field. It uses no Jacobian arithmetic. [pcc:unverified]

| Curve | p | N₁ = theta count | N₂ | Jacobian count |
| --- | ---: | ---: | ---: | ---: |
| A | 5 | 6 | 46 | 36 |
| B | 7 | 11 | 61 | 84 |
| C | 7 | 7 | 43 | 39 |
| D | 11 | 18 | 138 | 220 |

For genus two the theta divisor based at infinity is the image of the
curve under its Abel embedding. To compute the last column, count rational
effective divisors of degree two. There are N₁(N₁+1)/2 unordered pairs
of rational points with repetition and (N₂−N₁)/2 conjugate pairs.
Riemann–Roch gives a unique effective representative for each degree-two
class except the canonical class. The canonical pencil has p+1 members
over the base field. Subtract its p excess representatives and translate
by twice infinity to obtain (N₁²+N₂)/2 − p. [pcc:unverified]

## What the geometry implies

The [division-polynomial divisor formula](https://arxiv.org/pdf/1306.4030#page=2)
has both a pullback term and a pole term on theta. A zero criterion using
the quotient needs its domain specified. Each of the four [original test
inputs](https://github.com/isogeny-labs/crypto/blob/73986fd421dc1842bd47dc67cf3a747c3ae3dd8b/src/cryptanalysis/genus2_theta_obstruction.rs#L295-L358)
has a degree-one Mumford polynomial u, hence lies on theta. The test
checks group membership counts correctly but cannot certify that the
displayed quotient is defined at those inputs. [pcc:unverified]

A nonempty zero divisor of a nonzero regular function on a smooth integral
surface has [pure codimension one](https://stacks.math.columbia.edu/tag/01WQ).
This rules out a single isolated **geometric** zero. A positive-dimensional
zero set can have just one rational point. For instance, over the field of
three elements, x²+y² vanishes only at the origin, while over the algebraic
closure its zero set consists of two lines. A rational point estimate of
order q needs further hypotheses, such as a geometrically irreducible
component over the base field with bounded genus. The count for the
smooth theta curve does not imply a general impossibility result.
[pcc:unverified]

## Comparison with the pinned module

The optional test reuses #8447's group law. It checks every input outside
theta whose order is at least half the group size. Entries count inputs,
including distinct generators of the same subgroup. Hits exclude the
identity. [pcc:unverified]

| Curve | Order | Nonidentity theta hits | Inputs |
| --- | ---: | ---: | ---: |
| A | No qualifying input | — | 0 |
| B | 42 | 4 | 12 |
| B | 84 | 10 | 22 |
| C | 39 | 6 | 18 |
| D | 110 | 6 | 38 |
| D | 110 | 7 | 38 |
| D | 110 | 8 | 36 |

For full-order generators the count must equal N₁−1 because the nonzero
multiples visit every nonidentity element once. For D the three observed
counts force three distinct index-two subgroups. There can be at most
three since the 2-part of 220 is four. [pcc:unverified]

The pinned enumerator writes some constant polynomials with a trailing
zero. For example, on B the pair `([0,0,1], [1,0])` becomes
`([0,0,1], [1])` after adding the identity. Of 379 elements, raw vector
equality fails on 10, 19, 8 and 12 elements in A–D respectively. Every
pair agrees after trimming high-degree zeros. The standalone regression
also checks that internal zero coefficients remain significant. The raw
counts describe only the pinned module. No production code changes here.
[pcc:unverified]

## Reproduce from the repository root

The default run requires Rust and the lab's exp wrapper. For the optional
comparison, the Git object for the pinned revision must be available.
The script verifies the source blob ID before compiling the copy.
Neither mode writes to the other branch. [pcc:unverified]

```sh
exp build -- bash docs/genus2-theta-audit/check.sh
# Only if the commit is absent from the local object database
git fetch origin 73986fd421dc1842bd47dc67cf3a747c3ae3dd8b
exp build -- bash docs/genus2-theta-audit/check.sh --pinned
```
