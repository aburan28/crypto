# A budget interval for the punctured cube

For the seven binary vertices other than 111, let M* be the infimum
budget in the local and circle tests below. Allow arbitrary positive
masses. We obtain

    1.856 < M* < 1.9980562.

The lower bound improves the rank projection estimate 7/4. Its proof
uses the disjointness of opposite difference supports, traces on two
three-dimensional spaces and one quadratic polynomial. It requires no
mass grid or lower bound on the smallest marginal.

The upper bound improves [#8261](https://github.com/isogeny-labs/crypto/pull/8261).
It holds along a family whose three light masses tend to zero. A second
table passes at 1.99999 with **every marginal above 0.00085**. Thus one
can pass below two with a specified positive mass floor. We do not know
whether approaching M* forces a degenerating sequence, whether M* is
attained, or which face shapes are optimal. The bounds concern the
abstract tests only.

## Setup

Let v_i be the three bits of i=0,...,6 as real vectors. For a symmetric
joint probability table q on I,J with positive marginals m_i, put
W=v_J−v_I and write s_w=P(W=w), s=s_0. Define

    z_ij = q_ij²/(m_i m_j s_w),  w=v_j−v_i,   R_i=Σ_j z_ij,   E_i=Σ_j z_ij².

Absent labels cost zero. With Z_w the sum of z on difference w, require

    R_i ≤ M,    Z_w ≤ M,    Σ_i z_ii/(1−E_i/(2M²)) ≤ M.             (1)

Then E_i≤M². Passing persists when M increases. We derive a contradiction
at M=232/125, with strict slack in the final algebraic certificate.

## 1. Two trace bounds

On functions with the marginal inner product let P be conditional
expectation from J to I. It is self-adjoint. Split this seven-dimensional
space orthogonally into constants, centered affine functions and the
remaining space. The dimensions are 1,3,3. Let x,y be the traces of
the last two diagonal blocks of P. Put

    p_i=q_ii/m_i,    T=Σ p_i=1+x+y,    U=Σ p_i².

For each bit h let r_h be the correlation of its two endpoint values.
Use d=max(0,max_h(x/3−r_h)) and set

    B=1+(x²+y²)/3+3d²/2,    A=(1−x/3+d)/4.

The squared Hilbert–Schmidt norm satisfies

    B ≤ ‖P‖²_HS = Σ_w s_w Z_w ≤ M(1−s)+U.                         (2)

Indeed the constant costs one. Sum squared diagonal entries in
orthonormal bases of the two blocks. When d>0 choose the standardized
bit realizing it first in the affine block. Its diagonal entry is
x/3−d, and the other two have average x/3+d/2. This gives the extra
3d²/2. The upper bound separates the zero label.

Every nonzero label has s_w≤A. Choose a bit that changes. If its
marginal mean is a, each orientation of the crossing has probability
a(1−a)(1−r_h), by symmetry. The label forces one orientation.

Next take conditional expectation from I to W. Its squared
Hilbert–Schmidt norm is Σ_i m_i R_i≤M, by symmetry of z. In the
output space take the odd part under w ↦ −w. For w≠0, the possible
sources of w and −w are disjoint because one bit must change.
Consequently the odd part has exactly half the squared norm contributed
by nonzero labels. This follows by applying the projection to each
normalized site indicator and using s_w=s_{−w}.

For an affine function f, its odd conditional part at W is
(f(I)−f(J))/2 since the increment is determined by W. On an
orthonormal basis of the centered affine space this costs (3−x)/2.
Thus the nonzero labels cost at least 3−x. The zero label costs
Σ m_i p_i²/s ≥ s when present, and zero otherwise. Hence

    s ≤ S := M−3+x.

In particular x≥3−M. From (2) and Z_0≤M we have
|x|,|y|≤√(3(M−1))<1.61. Thus T>0, forcing s>0. Also S<1 and A>0.

## 2. Lower bound on total row lengths

Let L=Σ_i √E_i/M. For each source i, the outgoing nonzero labels
are distinct and contain at most one member of each opposite pair.
The sum of their squared probabilities is at most A(1−s)/2.
By Cauchy, the off-diagonal part of row i has Euclidean length at
least Σ_{j≠i} s_{v_j−v_i} z_ij divided by √(A(1−s)/2).
Combine this with its diagonal entry as a two-vector and apply the
triangle inequality over rows. By (2) and U≤Ms this gives

    M L ≥ ‖( U/s, (B−Ms)/√(A(1−s)/2) )‖₂.

Here B≥1>MS for the bounds on x above. The second component decreases
as s increases to S since B≤M. Using U≥T²/7, put H=√(A(1−S)/2) to get

    M L ≥ ‖( T²/(7S), (B−MS)/H )‖₂.                               (3)

## 3. Charge the circle loss to the endpoint norm

Write h_i=E_i/(2M²), α=43/100 and G=Σ p_i² h_i/(1−h_i).
The circle test gives U+G≤Ms. Equation (2) therefore implies
G≤Ms−U≤M−B. In particular

    U+G/α ≤ K := MS+(1/α−1)(M−B).

Applying weighted Cauchy to T with these weights gives

    T²/K ≤ 7−Σ_i g(√E_i/M),   g(u)=u²/(2α+(1−α)u²).

Indeed the reciprocal of 1+h_i/(α(1−h_i)) is 1−g(√E_i/M).
Set t=43/100 and p=g′(t). On [0,1] the tangent at t lies below g.
The sign of the second derivative is that of 2α−3(1−α)u², positive
at t. After the inflection point the difference from the tangent is
concave and the endpoint at one has positive slack. Consequently

    T²/K + p L ≤ 7(1−g(t)+p t).                                    (4)

## 4. Rational quadratic certificate

The following constants are terminating decimals used exactly.
They select supporting inequalities for the left side of (4).

    k=3.182,   a=.2918,   b=.9564,   h=1.61,
    c₀=4.284,  c₁=−5.961, c₂=−2.8,   c₃=.189.

Use T²/K≥2kT−k²K. In (3) take the dot product with (a,b), whose
squared length is below one, and use T²/(7S)≥2T−7S. For the second
component complete a square with C=1+M(3−M)−3M²/4>0. Then

    B−MS = C+(x−3M/2)²/3+y²/3+3d²/2,
    J = C c₀+(x−3M/2)c₁/3+y c₂/3+3d c₃/2,
    N = C c₀²+(c₁²+c₂²)/3+3c₃²/2.

Subtract H times the c vector from (1,x−3M/2,y,d), take its squared
norm with the displayed weights and divide by H. Using the arithmetic
mean bound on H yields

    (B−MS)/H ≥ 2J−N H ≥ V := 2J−N(h A+(1−S)/(2h))/2.

Therefore (4) requires the following diagonal quadratic to be nonpositive.

    2kT−k²K + (p/M)(a(2T−7S)+bV) − 7(1−g(t)+p t).

Its global minimum on all real x,y,d exceeds **0.03293689**.
The checker extracts each linear and quadratic coefficient by evaluating
at ±1 on that axis and at zero. It verifies the expansion on the whole
three-point product grid, sufficient for degree at most two in each
variable, and completes all three squares in rational arithmetic.
This contradiction has strict slack. The quadratic coefficients and
minimum vary continuously with M, and the auxiliary strict bounds
above persist nearby. Thus the infimum itself exceeds 1.856.

## 5. Upper certificates and the role of small masses

The two integer arrays in [check.cpp](check.cpp) are normalized by
their full entry sums. The search used smooth maximum approximations
in the logarithms of the symmetric weights. A penalty on a small
marginal produced the second example. Only the exact tables matter
for verification.

| Array | Budget | Row upper bound | Label upper bound | Circle upper bound |
|---|---:|---:|---:|---:|
| nearLimit | 1.9980562 | 1.998056102 | 1.998056073 | 1.998055738 |
| interior | 1.99999 | 1.999967702 | 1.999643128 | 1.999941258 |

For nearLimit, multiply entries touching vertices 4,5,6 once by
a common parameter in (0,1] before normalizing. The bounds hold
throughout this interval. As in #8261, cancel that factor from each
light row sum and from each label sum crossing the layers. In the
cost formula using raw weights, the squared cell factor cancels
exactly. The remaining numerator uses the total weight at parameter
one as an upper bound. Each remaining denominator factor is affine
nondecreasing and bounded below by its value at zero. Positivity is
checked for every used factor. The row, label and circle expressions
are increasing in the costs in this range. All bounds are strict, so
a slightly smaller budget also works at parameter one.

Run `sh docs/cube-budget/replay.sh` with GNU C++17, 64-bit long
and GMP C++ development headers. The replay uses UBSan and compares
the report with [check.txt](check.txt). A separate calculation at
21 dyadic parameter values and the interior table groups actual bit
vectors, normalizes probabilities directly, inverts the bit covariance
matrix to compute x and checks the trace bounds as well as (1).
These sample checks are independent of the uniform upper certificate.
