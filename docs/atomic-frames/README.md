# The atomic obstruction for Jacobi second singular values

We reduce the sharp asymptotic constant to a problem about
finite sets of complex numbers. We also bound it explicitly:

    1/√2 ≤ C ≤ √((1+√0.97)/2) < 0.996215.                    (1)

The lower bound is exact for supports of size at most three.
Whether larger configurations beat it is open. The upper bound
uses the ordinary complex absolute value after passage to
characteristic zero. The reduction uses the diffuse estimate
of [#8241](https://github.com/isogeny-labs/crypto/pull/8241).

## 1. Two definitions of the same constant

For primes p increasing to infinity, let q=p−1 and let f be
a counting unit vector on F_p off 0,1. On multiplicative
characters put

    T(χ,ψ)=|Σ_z f(z) χ(z) ψ(1−z)|²/q,   E=T−AllOnes/q.

Define C as the supremum of limsup ‖E‖op over all such
sequences with max T tending to zero. Subsequences of primes
are allowed. This is the second singular value problem since
T has all row and column sums one.

For any field and any finite set of distinct points z_i off
0,1, define the ratio matrix D(c) by placing

    c_i conjugate(c_j)  at  (r,t)=(z_j/z_i,(1−z_j)/(1−z_i))
    for i≠j,

zero elsewhere. The two ratios determine i,j since
z_i=(1−t)/(r−t). Only the occurring rows and columns matter.
In F_p, E has the same singular values up to zeros as D(f)
by unitary character Fourier transforms on both axes. Indeed
expanding the square gives these entries off the diagonal
and the removed diagonal contributes the constant 1/q.

Let C_* be the supremum of ‖D(c)‖op over finite **complex**
point sets with real nonnegative c and Σ c_i²=1. We prove

    C=C_*.                                                      (2)

Complex amplitudes cannot improve C_* by entrywise absolute
values. Points ±a off 0,1 with equal amplitudes give two
entries 1/2 in the same row and distinct columns. Thus
C_*≥1/√2. For unequal amplitudes this row has norm
√2 |c₁c₂|≤1/√2.

## 2. Moving finite configurations between fields

For fixed support size only the two equality patterns among
the ratios affect the matrix. These patterns are specified
by integer polynomial equations and inequations, including
distinctness and avoidance of 0,1. Clear the nonzero
denominators and make the product of the inequations
invertible using one auxiliary variable.

A pattern occurring modulo arbitrarily large primes occurs
over the complex numbers. Otherwise the weak Nullstellensatz
over the algebraic closure of the rationals gives a certificate
of inconsistency. The coefficients in such a certificate
can be taken rational by solving the finite linear system
at the certificate's degrees. Clearing denominators puts a
nonzero integer in the ideal, excluding all but finitely many
primes. In particular, for fixed size all patterns over
sufficiently large prime fields occur over the complex numbers.

Conversely a complex solution gives one over the algebraic
numbers by the same Nullstellensatz. Place its coordinates
including the auxiliary inverse in a number field generated
by an algebraic integer θ. They are polynomials in θ with
rational coefficients. Infinitely many primes give a root
of the monic minimal polynomial P modulo p. Indeed the prime
divisors of nonzero integer values of P cannot lie in a finite
list: take P(a)=b≠0 and let L be the product of the listed
primes. Then P(a+bLn)/b is an integer congruent to 1 modulo
L and unbounded in modulus. Excluding finitely many denominator
primes, evaluation at such a root reduces all the equations,
including the inverse condition. Amplitudes stay unchanged
as complex weights. With support size J, max T≤J/q by Cauchy.
This proves C≥C_*.

## 3. Persistent atoms and the diffuse part

Pass to a subsequence realizing the limsup. Order the
amplitudes by decreasing modulus and use a diagonal
subsequence on which each modulus tends to a limit d_j
(pad by zeros). Put a_J=Σ_{j≤J} d_j² and a=lim a_J≤1.

Split f into its first J entries and the tail. The two
mixed parts of D have combined norm at most

    2√J |f_{J+1}|.

For fixed i in the head, the varying j in the tail gives
distinct rows and distinct columns, hence a weighted partial
permutation of norm at most |f_i| |f_{J+1}|. Sum and apply
Cauchy, then interchange i,j. In the iterated limit this
bound vanishes since J d_{J+1}² tends to zero by summability
and monotonicity.

For fixed J the head has limiting upper norm ≤C_* a_J by
§2 and homogeneity. The tail's unnormalized maximum Jacobi
entry is ≤(√max T + √(J/q))², which tends to zero.
If a<1, after normalizing the tail its supremum tends to
d_{J+1}/√(1−a_J). The quantitative bound #8241 (2) thus
gives in the iterated limit a tail norm at most
(1−a)/√3: use its first error alternative with the normalized
supremum tending to zero as J increases. If a=1 the same
conclusion follows from the Hilbert–Schmidt bound by tail
mass. Altogether

    limsup ‖E‖op ≤ a C_* + (1−a)/√3.                            (3)

This proves (2). In particular every maximizing sequence,
after extraction along its limsup, has all mass in persistent
atoms. If the limiting value is within η of C, the escaped
mass is at most η/(1/√2−1/√3). This does not guarantee a
maximizer of finite support.

## 4. An explicit numerical gap in characteristic zero

Work with nonnegative amplitudes, μ_i=c_i², d=Σ μ_i²,
σ=‖D‖op and δ=1−σ². Then d≤δ by the Hilbert–Schmidt
identity ‖D‖HS²=1−d. Draw i,j independently from μ,
including equality. Let r,t be the two ratios and s=r/t.
For any two of r,t,s form the matrix of square roots of
their joint probabilities. It is the corresponding off-
diagonal ratio matrix with one isolated entry √d at (1,1).

For each such matrix B put L(B)=tr((BB*)²). We claim

    L(B) ≥ σ⁴ − d(1−d) + d².                                   (4)

For the original pair this follows by retaining the top
singular value and the isolated entry. To compare pairs,
orient their common coordinate first. As in #8241 §2 the
off-diagonal squared Gram sums of the two ratio matrices
agree. The identity is algebraic and holds over the complex
numbers. To recall the details, invert the second column
index convention so that the ratios are y/z,(1−z)/(1−y).
Replacing z by z/(z−1) realizes the frame (s,1/t) in the
original convention, up to index inversions. The new matrix
up to permutations is

    K(a,b)=f(a/b) conjugate(f((a+1)/(b+1))),     a,b off 0,−1,

where f is zero outside the finite set. Inner products of
distinct rows a,c are those of old rows c/a,(c+1)/(a+1)
by the substitution (b−a)/(b−c) for the old second index.
The row correspondence is bijective on distinct indices off
the missing unit. All sums are finitely supported. Swapping
z and 1−z handles the other comparison. A squared row norm
is ≤d by Cauchy on the two copies of μ matched at a fixed
ratio. Thus the diagonal contribution to the off-diagonal
matrix's fourth trace is ≤d(1−d), proving (4).

For any such B, let X,Y be unit-modulus functions of its
row and column respectively under the joint law. Then

    |E[XY]−E[X]E[Y]|² ≤ 4(1−L(B))(1−|E[X]|²).                 (5)

Indeed write A=B_ij B_kl and A'=B_il B_kj. Four times the
covariance is the sum over i,j,k,l of
(A²−A'²)(X_i−X_k)(Y_j−Y_l). Now Σ(A−A')²=2−2L(B), while
Σ(A+A')²|X_i−X_k|²|Y_j−Y_l|²≤32(1−|E[X]|²) by
(A+A')²≤2(A²+A'²) and |Y_j−Y_l|≤2. Cauchy proves (5).

Suppose δ<0.01 since otherwise (1) already holds. For
v=r,t,s consider the three continuous functions of real ξ

    M_v(ξ)=E exp(iξ log |v|).

Each is real and nonnegative, being a squared modulus by
independence of the two sampled points. All start at one.
Their long interval averages equal Pr(|v|=1) by averaging
each exponential. The events |r|=1 and |t|=1 together
require the two points to have the same distances from
both 0 and 1. Each distance pair represents at most two
points, so the intersection probability is ≤2d by Cauchy.
Thus the smaller of the first two averages is ≤1/2+d<3/5.
At some ξ the minimum of the three functions equals 3/5.

Let their maximum there be M. Each ratio is a product or
quotient of the other two. Apply (5) to the two producing
the maximum, ordering the minimum first and using signs of
ξ as required. The means do not change upon conjugation.
The covariance is at least M−(3/5)M≥6/25. Therefore

    1−L(B) ≥ (6/25)² / [4(1−9/25)] = 9/400.

By (4) and d≤δ<0.01 we have 1−L(B)≤3δ−3δ².
Solving the quadratic proves (1).

## 5. A criterion for the conjectured bound

Group row and column indices separately into inversion
orbits. A maximizing singular pair can be taken nonnegative
and inversion invariant: the matrix commutes with simultaneous
inversion, so add the inverted pair to a nonnegative maximizing
pair and normalize. For nonzero norm the two new norms agree
by the singular equations. In orthonormal orbit indicators,
an unordered point pair contributes

    c_i c_j       if neither ratio is −1,
    √2 c_i c_j    if one ratio is −1.

Indeed the two directed entries have total 2c_i c_j before
division by the square root of the orbit sizes. Both ratios
cannot be −1. Call a pair special if its points sum to 0 or 2.

If distinct unordered pairs occupy distinct orbit cells and
the special pairs are a matching, the compressed squared
Hilbert–Schmidt norm is

    (1−d)/2 + Σ_{special pairs} μ_i μ_j ≤ 1/2,

using 2μ_i μ_j≤μ_i²+μ_j². This proves the desired bound
under those conditions.

Two different pairs sharing a point cannot collide. Orient
them (x,y),(x,z). Both ratios must invert as equality in
either would give y=z. Thus yz=x² and (1−y)(1−z)=(1−x)²,
forcing y+z=2x and y=z=x. In particular no collision occurs
on three points. If two special pairs there share a point,
the set is {−a,a,2−a}. The special cells have different
rows and different columns. The third cell can connect them
only if its row matches that of (a,2−a) and its column
matches that of (−a,a), since neither ratio is −1. Row
agreement up to inversion requires (2−a)²=−a², giving
a=1±i. Column agreement requires (1−a)²=−(1+a)², giving
a=±i. These cannot both hold. Therefore each connected
component of the row-column graph has at most two entries.
The squared norm on each component is ≤1/2: the two edges
share a point of mass b and their squared entries sum to
at most 2b(1−b). This proves the three-point claim.

Hence any finite counterexample must contain four or more
points and either a collision on four distinct points or
two special pairs sharing a point. We have not ruled out
these configurations.

## 6. Native checks

Run `sh replay.sh` with C++17 and UBSan. The [source](check.cpp)
enumerates every support of size 2 through 5 from the Gaussian
integers with real part −1 through 2 and imaginary part
−1 through 1, excluding 0,1, together with the additional
real points −3,−2,3,4. Each amplitude independently takes
the value 1 or 2 before normalization.

Ratio equality uses integer cross products. For each matrix
with unnormalized amplitudes of squared norm m the program
finds a strictly positive integer vector v satisfying
2 DD* v ≤ m² v componentwise. Diagonal scaling and the
row-sum bound certify the conjectured inequality on that
sample. It also checks the Gram comparison and samples
the covariance inequality at equal weights. The [output](check.txt)
records 83,356 certificates. The finite search gives no
certificate for arbitrary amplitudes or point sets.
