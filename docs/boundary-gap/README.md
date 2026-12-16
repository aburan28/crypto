# A boundary gap below six millionths

For the global boundary problem of the cube punctured at 111 we obtain

    1.99805 < M∂ < 1.9980559619682794498962229.

The new lower bound improves [#8323](https://github.com/isogeny-labs/crypto/pull/8323).
The upper endpoint is from the certified strict local minimum of
[#8280](https://github.com/isogeny-labs/crypto/pull/8280). Global
optimality, equivalence of all global minimizers and the unrestricted
interior problem remain open.

## Surviving window

Use the heavy square and light triangle reduction of
[#8308](https://github.com/isogeny-labs/crypto/pull/8308).
Write h=n/S for the heavy masses where S=Σ n_i and

    n = (p, pt², 1−p, (1−p)t²w²)

up to exchanging the last two entries and a common XOR shift
of the heavy indices. The light masses are l_j=x_j²/Σ x_k²
where x consists of the positive square root shares summing to
one. Swap low bits on both layers first to impose x₅≥x₆.

At budget at most H=1.998056 every reduced candidate must lie in

    31/64 ≤ p ≤ 33/64,     31/32 ≤ t ≤ 1,     15/16 ≤ w ≤ 1,
    3/8 ≤ x₄ ≤ 7/16,       x₅ ≤ 13/32,        x₆ ≥ 3/16.

In particular the normalized masses satisfy

    .212 < h_i < .275,    l₄ > .38,    l₅ > .21,    l₆ > .095.

The previous heavy interval was (.133,.348). For the new heavy
bounds check positivity of n_i−.212S and .275S−n_i at all eight
corners in p,t²,w². Both expressions are separately affine.
For a light lower bound b it suffices to check

    x_j > √b ‖x‖₂

on the vertices of the polygon. Indeed the triangle inequality
extends this strict inequality to convex combinations. The
independent GMP audit enumerates all nonparallel pairs of boundary
lines in coordinates (32x₄,32x₅), discards infeasible intersections
and checks the squared inequalities exactly. The new window still
extends outside the two-percent local chart.

## Cover and two budgets

By #8323 we need only consider

    7/16 ≤ p ≤ 9/16,      7/8 ≤ t ≤ 1,     13/16 ≤ w ≤ 1,
    5/16 ≤ x₄ ≤ 1/2,      x₅ ≤ 29/64,      x₆ ≥ 1/8.

Take the triangle x₄≥5/16, x₅≥x₆≥1/8 with unit sum. Its vertices
in units of 1/32 are (10,11,11), (10,18,4) and (24,4,4).
A subtriangle wholly above either inherited upper cap may be
skipped, as certified by its three vertices. There are two heavy
orders and four shifts. Every split requires both children.

Follow the scaled certificate of #8323. Use H for all static
and adaptive cost inequalities AX≤b. Outside the new window
exclude H. Only when the entire box and triangle are inside
may the checker instead exclude L=1.99805. A law at L gives
a valid test vector for H by scaling every cost by r=H/L.
All products of loop square roots and all mixed geometric means
scale by r. The circle denominators stay unchanged because each
sum of squared costs and the squared budget scale together.
Every nonconstant slot remains in [0,2]. Scaling the constant
column by r as well preserves the mass equations. At H itself
take r=1.

For a common nonnegative combination of the seven corrected
mass equations of #8323 write the negative residual at a corner
as c₀r+c·X. The corner passes only with nonnegative prices u
such that

    −c₀r > u·b + 2 Σ_j max(0,c_j−(uᵀA)_j).

This forces strict negativity there. The right side is
nonnegative, so a corner passing at one also passes at H/L.
The scaled test uses exact integer cross multiplication by
1998056 and 1998050. Different corners may use different u.

To interpolate, independently sample endpoints matching the means
of p,t²,w² and a triangle vertex with mean x. As in equations
(2) and (3) of #8308, divide the second pair's small-site row
by w. The left mass terms are separately affine, apart from
a nonpositive correction which only helps. On the right use
convexity of 1/w in w², the upper bound (v+y²/v)/2 for first
powers y=t,w with midpoint v, and (pv+(1−p)/v)/2 for √(p(1−p))
with the positive v from makeRows. Thus expected corrected
left-minus-right residuals are nonpositive for a passing law.
Strict negativity of the negative combination at all 24 corners
contradicts this. The finite strict cover and compactness of
the bounded slots exclude limiting budget L as well.

## Search and independent checks

The center problem now uses the [basis update](initial.md)
when adding rows. This makes more rounds possible in small
regions. The geometric mean and circle tangents and the
signed loop directions are the necessary inequalities of
[#8315](https://github.com/isogeny-labs/crypto/pull/8315).
All are independent of the mass region at fixed H and chart.
When splitting, retain rows with positive price above 10⁻⁸
in the best center solve and restore the parent list on return.

In the second order at shift three, once depth reaches 52,
a failed test also gets a fresh attempt starting from the static
rows. This uses smaller geometric mean regularization and up to
48 rounds. After an unsuccessful retry retain all rows from
the first attempt. Neither solver success nor failure certifies
anything by itself. The unperturbed inequalities and a separate
padded integer verification at the corners decide acceptance.

As in #8323, use nearest binary64 without contraction or fast
math. Direction components and positive tangent parameters
are binary choices with the same explicit bounds. Clamp the
seven weights to [0,1] and round cost prices to multiples of
10⁻⁹. Round coefficients outward with five units of padding
after nearest rounding. No new coefficient formula is needed.
The previous bound of 200 terms of magnitude below 100 with
200 operations per path gives below .45 scaled units of error.
The box starts at depth 16 with denominator at most 32. At
most 47 bisections per path keep all endpoints exact, and
one further midpoint fits in 53 bits. With at most 800 rows,
prices and coefficients below or equal to 100, 66 slots and
a final multiplier below two million, signed 128-bit sums
suffice including all deficit penalties.

Run `sh replay.sh` with GNU C++17 and GMP on x86-64 Linux.
The script checks all eight cases with signed overflow trapping,
including both children of every split. It also runs the exact
mass audit and 2,048 original-label and interpolation tests.
The sampled checks are separate from the continuous exclusion.
An exhausted depth limit, failed task or output mismatch is fatal.
