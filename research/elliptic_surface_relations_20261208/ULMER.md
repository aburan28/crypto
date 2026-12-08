# Ulmer trace lifts on prime-field Legendre fibers

This follows the marked-pencil study and its
[tangent-cone checker](https://github.com/isogeny-labs/crypto/pull/7319).
The different section family is the explicit Legendre construction in
[Ulmer, Explicit points on the Legendre curve](https://arxiv.org/abs/1002.3313).

## Rank and image

Write the curve as y² = x(x+1)(x+u^d), where d = p²+1 and p is odd.
For a d-th root of unity ζ, the section has x-coordinate uζ and
y-coordinate uζ(1+uζ)^(d/2). Ulmer's Theorem 12.1 gives rank d−2 over
the field containing the markings and rank (p²−1)/4 over the prime
constant field. This corrects the rank discrepancy flagged in the
[earlier extension-field experiment](https://github.com/isogeny-labs/crypto/blob/main/research/exotic_ecdlp_20261021/H5_ulmer_f2/RESULTS.md).
Proposition 8.4 identifies the two parity sums with torsion from d=2.
The nontrivial length-four marking-orbit sums are independent modulo
generic torsion.

On a smooth prime-field fiber t=u², Frobenius π satisfies
π²A = A+T or π²A = −A+T on a marked point A, with T=(0,0).
The sign follows the quadratic character of 1+uζ over F_(p⁴).
The second branch has zero fourfold trace.

The signed first branch is the affine set (π²−1)^−1(T).
It is one coset of E(F_(p²)). On it, fourfold trace equals 2(1+π)A,
so its image is C+2E(F_p), where C is one calibration trace.
The norm (1+π) from E(F_(p²)) surjects onto E(F_p). Also C cannot
belong to 2E(F_p). If C=2R for rational R, then (1+π)A−R would be
rational two-torsion, whereas π((1+π)A)=(1+π)A+T.
Thus the traces generate a subgroup of index two, containing the
full odd-primary group. The coset calculation was checked on 28 toy
fibers at p=7,11,19,31.

## Coordinate lift

For a target Q of odd order dividing n, choose an active calibration A
and let C be its trace. The marked point A+[4^-1 mod n]Q has trace
C+Q, and its x-coordinate divided by u gives the signed section marking.
If the full order is 2^a n, remove the odd-primary component of C
by a rational shift of the calibration. The odd-primary projection
of one marked trace then equals Q directly.

The [native replay](ulmer_trace/README.md) checked all 2,297 odd-primary
test points on 201 smooth square fibers at p=7,11,19,31,43,101,211.
This includes 2,096 nonidentity targets. Calibration took 405 trials
across the 201 fibers, with a maximum of seven trials on any fiber.
The computation produces a coordinate-driven representation of a
target point. The generic section identities supply no scalar readout.

## Two Frobenius components

For an odd prime r dividing both p²+1 and the rational curve order,
π has eigenvalues 1 and p on E[r], and π² has eigenvalues 1 and −1.
After clearing the two-torsion translation in the first branch,
the r-component belongs to the rational line. In the second branch,
it belongs to the complementary line.

On a 72-fiber toy panel with r from 17 to 113, four samples per fiber
gave 284 nonzero rational components and 281 nonzero complementary
components out of 288 samples in each branch. The other projections
were the identity. All component and torsion identities passed.
This is a torsion decomposition on embedding-degree-four subgroups,
with no pairing-based scalar recovery benchmark.

### Direct Frobenius control

Let K = ker(1+π²). The direct map (1−π²) from E(F_(p⁴)) has image K.
Indeed, it lands there and its kernel is E(F_(p²)). The factorization
π⁴−1 = (π²−1)(π²+1) and separability of these isogenies give
the image size |K| = (p−1)² + tr(π)². A uniform extension-field
point therefore gives a uniform point of K.

The signed trace-zero markings form a coset of K. For any point A
in the coset, π²A = −A+T implies x^(p²) = t/x, and the fiber equation
gives y = ±x(1+x)^((p²+1)/2). Hence each marking parameter represents
one sign pair. Multiplying a coset point by two clears the translation
since (1+π²)[2]A=O. Multiplication by 2 is invertible on the r-primary
part, which is cyclic because K[r] is the one-dimensional p-eigenspace.
The common cofactor |K|/r gives an identity probability of 1/r under
either sampler, since choosing a sign preserves this event.

The matched comparison on the same 72 fibers gave 281 nonidentity
points out of 288 samples for each sampler. All outputs satisfied
[r]B=O and πB=[p]B. The replay counted 594 marking draws, 569 direct
point proposals, and 138 quartic nonresidue proposals. These counts
have different arithmetic costs. Both samplers supply the same
complementary line used by the ordinary embedding-degree-four pairing.

## Multiplicative marking test

The normalized raw x-coordinate marking is injective on the rational
points but does not preserve addition as multiplication. For a nonzero
rational generator H, the rational function comparing a translated
normalized x-coordinate with its required multiplicative translate has
two distinct double poles. It has at most four zeros. Even after
projection to the multiplicative group of order r, none of the 288
toy calibrations on the 72-fiber panel preserved all generator steps.
There were 558 passing steps out of 24,688, with a maximum of six in a
single calibration. The projected conclusion applies to the tested panel.

### Weighted orbit products

Let G have prime order r, let H=⟨G⟩, and set d=p²+1. For an active
calibration A, define z_j=(x(A+jG)/x(A))^(d/r) in μ_r, with j read
modulo r. The weighted product W_A(k)=∏_j z_(k+j)^j satisfies
W_A(k+1)/W_A(k)=C(A)=(∏_j z_j)^−1 by cycling the indices. Thus W_A(k)/W_A(0)
is a character of k on H. Its multiplier only uses the norm of x
to E/H. If φ:E→E/H is the normalized Vélu isogeny, then
∏_j x(X+jG)=L·(x(φX)−x(φT)), where L=∏_(j≠0)x(jG).
The two functions have the same divisor, and their leading terms at O
give L.

For an active A, the point A+T is also active. The identity
x(X+T)=t/x(X) gives C(A+T)=C(A)^−1. Any character from the calibration
translations into μ_r kills T, since T has order two and r is odd.
Consequently C cannot be such a character on a calibration set that
contains a nontrivial value. This rules out a bilinear pairing in the
target and calibration translations producing these multipliers, even
though each fixed-calibration character on H is a power of a pairing.
The native replay checked the inversion on 304 calibrations over
76 synthetic fibers. It changed the value in all 294 cases with a
nonidentity multiplier.

There is also an obstruction before finite-field evaluation. As a
rational function of X, let W(X)=∏_(j=0)^(r−1) x(X+jG)^j. Its divisor
has coefficients 2j at T−jG and −2j at −jG. The two orbits are disjoint
because T has order two and G has odd order. For each j from 1 to r−1,
both coefficients are nonzero modulo r. The divisor of a fixed-input
Miller function for r-torsion is divisible by r. This divisibility is
preserved by pullback and multiplication, so such functions cannot
represent W modulo r-th powers. More generally any rational function
representing the same class has pole degree at least
∑_(j=1)^(r−1) min(2j mod r, r−(2j mod r)) = (r²−1)/4. This is a degree
bound on a rational representation. It leaves the evaluation cost of
other representations open.

No result here compares an ECDLP solver with a generic square-root
baseline. The remaining obligation is to obtain independent scalar
constraints or a different correspondence that preserves the subgroup
relation at lower total cost.
