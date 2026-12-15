# Positive excess selects the upper 66 branch

In the two-percent punctured-cube chart of
[#8292](https://github.com/isogeny-labs/crypto/pull/8292), take
0 ≤ ε ≤ .01 and let a be the allowed excess above the minimum
budget M(ε). Write C, L and b₀ for the sharp leading entry,
omitted mass and conditional share from that result.

There is a **single a₀>0** such that for 0<a<a₀ the following
hold simultaneously at every scale, including the reduced endpoint.

* The maximum and minimum of Q₆₆−Q*₆₆ are attained uniquely, on
  exactly the original 20 cells. Their values are respectively
  +C√a + J a + O(a^(3/2)) and −C√a + J a + O(a^(3/2)).
  Since .15 < J < .23, the unique largest absolute entry error
  over all cells and tables is an **increase** at 66.
* The maximum omitted unordered mass is attained uniquely, on
  the original support plus exactly 24 and 35. Its value is
  L a + T a² + O(a³) with 200 < T < 265. The fraction on 24 is
  b₀ + S a + O(a²) with −41 < S < −33. Thus 24 loses share
  while both new cells gain mass.
* All three tables bind exactly the original nine distinct tests.
  They are analytic in ε and respectively √a or a, extending to
  zero. The two absolute signed errors and maximum omitted mass
  are strictly increasing in ε. Their worst scale is .01.

Enclosures below are open. All expansions are uniform. The proof
does not give a numerical a₀. In particular the feasible examples
at 10⁻⁸ in #8292 do not certify branch optimality there.

| ε | J | T | S |
|---|---|---|---|
| 0 | (.196418,.196420) | (209.479489,209.479490) | (−34.769245,−34.769244) |
| .01 | (.185707,.185709) | (256.232292,256.232293) | (−38.785757,−38.785756) |

## Data and analytic reduction

Use symmetric nonnegative chart blocks X,Y,Yᵀ,Z on sites 0–3
and 4–6. The totals of X and of Y together with Z are one.
Rows of X and [Yᵀ Z] lie within two percent relatively of the
[#8280](https://github.com/isogeny-labs/crypto/pull/8280) masses.
Write N=1+ε(1+sum Y), m for row sums of [X εY] and [Yᵀ Z],
and D_w for the sum on directed real bit difference w in X plus
εZ horizontally or Y upward, with reversal downward. Costs are

    z_ij = N Q_ij²/(m_i m_j D_w).

A zero cell costs zero and zero denominators require zero cells.
Rows and labels of costs must sum to at most B=M+a, as must

    Σ_i z_ii/(1−Σ_j z_ij²/(2B²)).

The last test is the circle. Retained coordinates x are ordered

    00 01 02 04 11 12 13 14 15 22 23 26 33 36 44 45 46 55 56 66.

Use nonnegative variables for the singleton omissions 03,05,06,
16,25,34 and write Q₂₄=ρb, Q₃₅=ρ(1−b), ρ≥0 and 0≤b≤1.
Each singleton's cost cancels one power of its mass. For 24 and
35 the numerators after label cancellation are ρb² and ρ(1−b)²
before multiplying by N and dividing by the marginal product.
Thus all tests extend analytically in these variables near the
optimizer, uniformly even at the endpoints of b. At ρ=0 the
physical table is independent of b.

Let G collect the residuals (left side minus bound) of the six
rows excluding 5 and two positive horizontal axes, followed by
the two normalization residuals. Write p for the first eight
prices and c for the circle price of #8292, all positive. Set F
equal to p times the first eight residuals plus c times the circle
residual minus the linear combination of normalization residuals
making F_x=0 at the base. Freeze these prices and multipliers.
Use the following facts proved in #8292 at the base.

    A=G_x has rank ten, H=F_xx is positive definite on ker A,
    F_a=−D<−1,   F_ρ=k(b),   F_singleton>.8 for each singleton.

Here k is strictly quadratic with positive minimum below .5 at
b₀ in (.55,.58), and k''=2(d₂₄+d₃₅) where
d_ij=(p_i+p_j)N/(m_i m_j) using row prices with p₅=0.
The bordered matrix K has blocks [H,Aᵀ; A,0]. Put e at 66 and
solve K(w,t)=(e,0). Then P=eᵀw>0, C²=2DP and L=D/k(b₀).

The implicit function theorem gives local coordinates for x
using G=(s,0) with s≤0 and ten free coordinates tangent to
ker A at the base. For the entry problem one free coordinate
can be d=Q₆₆−Q*₆₆ since eᵀw>0. In these coordinates put
R=F−p·s, the priced circle residual. The remaining feasibility
condition is R≤0 since other inequalities have strict slack.
At the base R_s=−p, R_a=−D and the omission derivatives are
those of F, also when d is fixed. These identities follow from
F_x=0. The tangent Hessian is the restriction of H.

All local arguments can be made in finitely many parameter
neighborhoods with smaller nested coordinate balls. The
nondegenerate signs and positive definiteness persist there by
compactness. By [#8290](https://github.com/isogeny-labs/crypto/pull/8290)
every feasible table approaches the base uniformly, including
all retained entries and all omissions. Thus comparison paths
starting at feasible competitors can be taken inside the larger
balls. In particular increasing s to zero decreases R strictly
if any component was slack. Minimization over the free tangent
coordinates (or the nine remaining at fixed d) has a unique
analytic interior solution by positive definiteness and the
implicit function theorem. Use convex coordinate balls for this
comparison. These arguments reduce global competitors in the
chart to the local minima below.

## Entry branches

At fixed d all omission derivatives of R stay positive, uniformly
in b. Setting all omissions to zero therefore minimizes in those
variables. With s=0 minimize over the remaining nine coordinates.
The reduced function has expansion

    −D a + d²/(2P) + O(a² + |ad| + |d|³).

Indeed the least quadratic cost at unit d uses w/P by the
bordered equations. Substitute a=h², d=h u and divide by h².
The analytic extension has simple roots ±C at h=0. This gives
two analytic endpoints, and strict convexity in d places all
feasible d between them. At either endpoint all comparisons
must be equalities, giving uniqueness. The strict gap between
66 and every other leading entry in #8292 excludes other cells
uniformly for sufficiently small positive a.

For the next term set α=P/(2D) and a=α r², using signed r on
the two branches so that d=P r + J α r² + O(r³). The minimizing
retained path has x=x*+w r+y r²+O(r³). Along just the straight
part x*+w r, a=α r², denote Taylor coefficients by subscripts
in brackets. Then A y=−G[2]. The cubic coefficient of F on the
true path vanishes and equals

    F[3] + wᵀH y = F[3] + eᵀy + tᵀG[2].

Thus J=−(F[3]+tᵀG[2])/α, the same for both signs.

## Omitted mass and conditional split

By the uniform limit in #8292 any maximum omitted mass is
asymptotic to L a and its normalized pattern tends uniformly
to the unique pair split. In particular ρ>0 and b is near b₀.
Maxima exist by compactness and continuity in the localized
coordinates. At fixed total omitted mass, moving a singleton
to the pair at fixed b strictly decreases R by the derivative
gap. All singleton masses must vanish at a maximum, since
strict slack in R would allow increasing ρ. The same argument
forces s=0 and the unique tangent minimum.

Call that minimum f(a,ρ,b). Since f(a,0,b) is independent of b,

    f(a,ρ,b) = f(a,0,b₀) + ρ [ k(b) + O(|a|+|ρ|) ]

with analytic remainder inside the brackets. Thus f_b/ρ extends
analytically and has a simple zero at b₀ when a=ρ=0. The nearby
minimizing b is unique, analytic and interior. Substitution into
f=0 gives a unique analytic ρ(a) with derivative L at zero.
This branch is feasible and exhausts the possible maxima.

To compute the next coefficients fix b and set a=r, ρ=Lr
with L frozen at the base optimum. At x=x* put l=F_x[1],
g₁=G[1], q=F[2]. The minimized coefficient of r² is

    Q(b) = min { q + lᵀu + uᵀHu/2 : Au=−g₁ }.

Indeed the first coefficient u of x is constrained by G=0
and stationarity of the tangent minimum differentiates to

    K(u,μ) = −(l,g₁).

The normalization subtraction makes the second coefficient
of x immaterial. Equivalently Q=q+(lᵀu+μᵀg₁)/2. Differentiating
the constrained minimum gives

    Q' = ∂_b F[2] along x=x*+r u with u held fixed, plus μᵀ∂_b g₁.

Returning to ρ=L a+T a² and b=b₀+S a, the order-two terms in
f=0 and f_b=0 give

    T=−Q(b₀)/k(b₀),     S=−Q'(b₀)/(L k''(b₀)).

In particular the effect of adjusting the retained cells enters
the share derivative even though the leading pair loss is stationary.
Analyticity on finitely many neighborhoods gives uniform Taylor
remainders also after one scale derivative. The strict positive
lower bounds on the leading scale derivatives in #8292 then
give the claimed worst scale.

## Verification

Run `sh replay.sh` here with GCC and OpenMP on x86-64 Linux.
The replay includes the optimizer continuation and unordered
bordered Hessian from #8292 so it can run on its own. It uses
upward-rounded packed binary64 intervals, checks the rounding
environment per worker, traps signed overflow and compares
against check.txt. The 7,000 slabs in the heavy parameter
τ=ε/(1+ε sum Y) cover the original scale interval. Endpoints
are solved separately and joined to the same tube.

The new calculation starts at Series. It rebuilds chart costs
by scanning both orientations directly, carrying Taylor
coefficients through degree three, a dual derivative in b and
retained gradients through degree one. Pair costs are evaluated
after analytic cancellation. The code can omit the fixed linear
normalization subtraction in F since only degree two and higher
or mixed derivatives are used, with the second-order substitution
check imposing exact zero normalization coefficients. It checks
the ordered constraint gradients against A and the mixed gradient
on w against the bordered equation on every slab.

For a point proposal v to the column solve, enclose the residual
at the slab center, then subtract the interval displacement times
K'(slab)v. This mean-value enclosure keeps the common scale
variation together. With approximate inverse B and E=I−BK, the
correction for residual r solves z=Br+Ez. The infinity norm of E
is below 1/2. Start with radius ‖Br‖∞/(1−‖E‖∞) and apply eight
interval iterations. The same enclosure method solves for (u,μ).
All final inequalities are comparisons with rationals.

As cross-checks, the two forms of Q must overlap on each slab.
At both endpoints an additional solve constructs y satisfying
the second-order constraints and eᵀy=Jα. Substitution into the
ordered series must enclose zero for all second-order constraints
and the weighted cubic term, with absolute cubic bound 10⁻⁵.
The ordered mixed gradients also check the leakage stationarity
equations there. The interval bounds on coefficients come from
the formulas above, independently of these consistency checks.
