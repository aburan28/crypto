# Asymmetric refinement and two plane witnesses

We continue [SS #8225](https://github.com/isogeny-labs/crypto/pull/8225)
using [LS #8224](https://github.com/isogeny-labs/crypto/pull/8224),
[CS #8220](https://github.com/isogeny-labs/crypto/pull/8220)
and [RW #8219](https://github.com/isogeny-labs/crypto/pull/8219).

**Theorem.** For every fixed ε>0 the full linear primitive
(2,1,1) statistic has D=o(1) through

    n ≤ b^(9/5−ε).

SS gave 12/7. The new estimate uses the small number of types
removed from the heaviest role. When that role is a point,
we only refine planes through rich meeting points. Two planes
meeting a secant at different points supply a second dependent
triple on which to use RW. Larger n and the quadratic test
remain open.

## 1. Setting and tools

Use SS §1. N is prime, b=N^(1/4), the environment includes a
uniform base of k−3 letters in Z/N in the critical window
k ≍ √N and the targets. At one target use multiplicity rows
of unordered triples with repetition. For each new letter use
one pivot to eliminate its column from its new rows, taking
the residual span modulo old rows. Use zero for old letters
or no pivot. Ranks are real. Identical residual spaces form
a type with mass μ equal to label count divided by N. Take
type bins (1/(2n_i),1/n_i] with n=min n_i and designate one
minimizing role as heaviest, breaking ties deterministically.

A hit consists of a rank-two A and distinct rank-one y,z
outside A with span(y,z) meeting A in rank one. Use uniform
distinct u,v and (1−r)u+rv with r independent uniform off
0,1. For a statistic G put

    D(G)=√N ‖E[G | r]−E G‖₂.

All counting masses use independent labels conditional on
the environment. Fixed polylogarithmic factors for allowed
one-label weights are suppressed. All savings are powers,
allowing the bin sum, bounded environment weights, both
targets and all plane positions.

As in LS §2 project generically to vector dimension four,
preserving ranks up to four on the finite configuration.
Represent A by its basis wedge and points by vectors. Let Z
be the zero indicator for their trilinear exterior product.
It is precisely dependence. The union of the pair defects
y=z, y in A, z in A is negligible in D by LS §2. We work on
Z including these defects and remove their union only at the
end. Geometric arguments about flats below use original space.

We recall the SS inputs.

* A bounded table of mass p (mass of its support) reading
  only K categories in one role and arbitrary labels in the
  other two costs O(E√(Kp)) by SS §1. K may be random. A
  general type table can use K≤2n on the heaviest bin.
* On any measure of dependent triples of distinct labels with
  each two-position marginal ≤1/N² per ordered pair, expected
  total mass is O(log(b)/b) by RW (2). Also E Pr(Z given the
  environment) ≪ 1/b. On a uniform s-set of labels for s≤b
  expected rank loss is O(s²/b), including on preselected
  subspaces inside residuals (CS §1).
* For partitions of the three roles let U_J test identical
  vanishing when inputs in J range over the spans of their
  encoded pieces, fixing the rest. Use the signed residual

      L = Σ_{J ⊆ {1,2,3}} (−1)^|J| U_J,     U_empty=Z.

  L is bounded and supported on Z. If for one role each
  actual query from the other two has zero mass ≤q on pieces
  where it is not identically zero, L has completion mass
  ≤49q in that role. This also holds on a union of pieces
  using just its partial-query bound. Indeed in the alternating
  sum pair terms differing by that role. A nonzero difference
  gives a zero at the actual input with nonzero restriction
  to its piece for some query from actual bases of the other
  two pieces or the fixed inputs. There are ≤(1+6)² candidate
  queries independent of the varying piece. This is SS §2.
  When refining one role the change of L reads only the new
  category there, since all terms omitting the role cancel.

## 2. Mass of adaptively extracted groups

Remove up to R groups greedily maximizing remaining mass
among a fixed family of tests. Use whole types, deterministic
ties and stop if the maximum vanishes. Each group must have
one direction per label in a common flat of dimension ≤4.
Write M_R for total removed mass. For 1≤R≤b^(3/5),

    E M_R ≪ √(R/b),       E M_R² ≪ (R/b) log b.                 (1)

Indeed choose the directions and zero elsewhere. Their span
has rank ≤4R. On a uniform s-set the conditional expected
loss is ≥s M_R−4R. Take s=floor(√(Rb)) for the first bound.
For t≥16R/b use s=ceil(8R/t) when t≤1. On M_R≥t the same
loss is ≥st/2, so Pr(M_R≥t)≪R/(bt²). Integrate the smaller
of this and one against 2t dt, bounding the initial interval
trivially. This proves the second bound. Greed leaves mass
≤M_R/R on every test. We also use ρ, the maximum plane-label
mass meeting a fixed rank-two flat nontrivially, maximized
over flats in the tested pool. Taking R=1 gives Eρ≪b^(−1/2).

## 3. Paying for the removed heaviest types

Fix 0<θ<3/5 with 3/2+θ/2>9/5−ε. Let T be the largest power
of two ≤b^θ. From the heaviest role greedily extract T groups
meeting any flat of rank ≤4 nontrivially. Write M=M_T and
a=M/T. On the remaining role any such flat captures mass ≤a.
The case of an empty remainder is harmless.

First handle Z restricted to the removed heaviest types.
Run SS §§3–4 on these bins with this one-label restriction
and stop at dyadic budget B comparable to b^(2/5). All SS
bounds hold for restricted roles since the sampling bounds
permit setting subspaces to zero. The initial approximation
and all increments are negligible by SS (3), as 2/5<3/7.
For clarity the SS partial-query bound is

    q₀ = 1/N + 7 Σ_i M_{i,B}/B,

where each M_{i,B} is the union of B greedy query groups,
each meeting a common flat of rank ≤3 within its group.
By (1), E q₀² ≪ log(b)/(Bb). If p is the residual support
mass on distinct labels then E[p/q₀]≪log(b)/b by the fiber
bound and RW. At most 2nM heaviest types remain in this part,
so the squared category cost is bounded up to constants by

    (E√(n M p))² ≤ n E[M q₀] E[p/q₀]
      ≪ n √(T/B) (log b)² / b².

Here Cauchy in (1) handles correlation. Since n≤b^(9/5)
and √(T/B)≪b^(1/10), this saves a power. Repeats add
O(√(n/N)) to the cost by independent mass ≤3/N. The table
is kept on all labels in the category estimate. Only its
mass bound was split. This completes the removed part.

## 4. Partitions of the remaining roles

Keep the remaining heaviest role as one category. Take
dyadic R from 1 through T. For each other point role use
the nested SS §3 point construction. In brief take R greedy
rank-three queries, then inside each group recursively
extract proper subspaces of remaining mass ≥m/R where m
is the node's initial mass. Keep remainders and resume
extraction on doubling. There are at most two dimension
drops inside a rank-three group, hence O(R³) categories.
If P_R is the total extracted at the top, nonuniversal
zeros cost O(P_R/R) per query by summing node thresholds
at each depth, including the greedy remainder. Here and
below a universal query on a piece vanishes on its span.

If A is heaviest, every nonuniversal plane query costs ≤a
because the fixed points determine a secant, or coincide
and give a universal query. Thus all fibers are already
controlled.

If a point is heaviest, name it y. For the plane role
greedily extract R **stars**, planes through a common
projective point. Write W_R for their total mass. In wedge
coordinates each group spans dimension ≤3, since its
vectors have a common wedge factor in vector dimension four.
Refine each group by the same recursion as for points.
This again gives O(R³) categories. Keep the unextracted
planes in one category. Their mass through any point is
≤W_R/R. On the extracted groups the nonuniversal zeros
of any plane query cost O(W_R/R), by the depth sum.
Consequently for each fixed y,z the mass of planes on
the support of L through **any one** point is O(W_R/R).
For the extracted part this follows by the restricted
fiber lemma, for the rest by greed. We need no bound of
this order for the mass meeting the whole secant.

For adjacent mixed stages use the actual budgets R_i in
each role (R or 2R). In both cases take

    q=C (1/N + a + Σ_points other than heaviest P_{R_i}/R_i
                      + W_{R_A}/R_A),

omitting the star term for a heaviest plane. Use a large
absolute C to absorb all fiber constants. By (1),
E q ≪ 1/√(Rb). Both point fibers have mass ≤q, including
the heaviest point since every nonuniversal query there
asks membership in a flat of rank three. For a heaviest
plane its fiber has mass ≤q. Otherwise each star in that
fiber has mass ≤q and y has total available mass ≤a in
each rank-four flat. These are support statements, so no
change to a signed summand is needed.

## 5. Transferring separate meetings

Let p be the support mass of L on distinct labels with
different point types y,z. We claim

    E[p/q] ≪ log(b)/b.                                         (2)

For a heaviest plane this is immediate by RW. Otherwise
for each such pair let β be its mass of plane completions
on the support. When β≤2q all pair marginals after division
by 2q obey RW directly. For β>2q assign each completing
plane a meeting point on the secant. This exists by Z.
If the plane equals the secant use any fixed point of it,
for instance y. A meeting at an endpoint is allowed.

Give the endpoint pair its independent weight times β.
Draw A,B independently by mass from the completions there.
Keep only draws with different meetings. Conditional on A,
the discarded probability is ≤q/β by the star bound, so
at least half the weight remains. Push to (A,B,y). These
are distinct labels since the plane types are different
and the point has different rank. Both y and z lie in A+B
because the two meetings span their secant. Hence the new
triple is dependent.

For fixed A,y, summing over B cancels the normalization
and leaves possible z mass ≤q, giving marginal ≤q/N².
The same holds for B,y. For fixed A,B the marginal after
factoring out 1/N² is bounded by

    Σ_{y,z eligible for A,B with separate meetings} μ_y μ_z / β
       ≤ a q / (2q) ≤ q.

Indeed y must be in A+B of rank ≤4, and for each y the
z completion at A has mass ≤q. The sum uses type masses,
equivalently independent label copies. RW after division
by q proves (2). This transfer controls the support of
the residual directly. It does not factor the original
test through a selected meeting.

### Equal points and repeated labels

If y=z as types then the plane query itself is universal.
The signed residual can still be nonzero. For the plane
fiber use the SS lemma with bound ρ on **all** pieces:
a nonuniversal query from two actual points requires
distinct points, and all its zeros meet their secant.
Thus the equal-type support has mass ≤49ρ/n by the type
cap on one point. Literal repeated labels have independent
mass ≤3/N. Combining these bounds with (2), for the full
support mass p_all we obtain

    E√p_all ≪ R^(−1/4) b^(−3/4) √log b
               + b^(−1/4)/√n + N^(−1/2).                       (3)

The first term uses Cauchy with E q. This calculation uses
the independent measure only, leaving the type table intact.

## 6. Summation

At R=1 the signed approximation Z−L has boundedly many
categories on one cut per term, so costs O(b^(−1/2)).
Double one budget at a time. The change reads O(R³)
categories in that role and is supported on the union of
the two residual supports. Its cost by (3) is at most

    C R^(5/4) b^(−3/4) √log b + O(b^(−1/4) + √(n/N)).

For the last two terms use the smaller of the category
bound and the general type count 2n, both available for
the whole increment. Equivalently apply the cheaper
representation to (3) before distributing the bound.
Since θ<3/5 the sum saves a power. Finally use 2n categories
on L at T. The leading cost is O(√n b^(−3/4−θ/4) √log b),
negligible by the choice of θ. This proves the theorem.

Both the point and the star refinements use R³ categories.
The limiting estimate balances this count against the
completion threshold. No lower bound on the signal follows.

## Native checks

Run `sh replay.sh` with C++17 and UBSan. See [check.cpp](check.cpp)
and [check.txt](check.txt). The fixture checks finite weighted
transfer identities and the exponent arithmetic. It does
not test the random rank estimate.
