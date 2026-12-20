# How much prime information can a higher descent see?

**Proposed consequence and extension of the [inert tower argument](../inert-tower/README.md), for review.**
The arithmetic induction is still on paper. The [Lean checks](Observed.lean)
cover the inequalities and finite calculations specified at the end.
The question of a uniform rank bound over Q remains open. [pcc:unverified]

## 1. Statement

Fix E/Q with Galois image S₃ on E[2]. Take Σ finite containing 2,
infinity and all bad primes. Start with primes outside Σ acting by
three-cycles. We may further require Frobenius in a fixed finite
Galois extension L/Q to lie in a specified union of conjugacy
classes. Assume the resulting set I has positive prime density δ
and omit ramified primes of L. Finite additional exclusions are fine.
Use positive squarefree products of I, including 1, ordered by size.
Choose d uniformly from those at most X.

Let Pᵢ be the alternating pairing on the mod-two image Tᵢ of
Sel(2ⁱ), as in the preceding argument. Fix m≥2. Observe all of

* the local profile at Σ, T₁ and the pairings through Pₘ₋₁,
* the entire factorization of d outside an initial segment of I,
* the counts of factors inside that segment in each of c colors.

Here c is fixed. Colors may be any function of the prime and X,
chosen before sampling d. The segment can grow arbitrarily slowly
provided its endpoint tends to infinity. It may contain all eligible
primes up to X. More generally it can be the portion up to a growing
endpoint of any fixed subset of I with divergent reciprocal sum.

**Proposed law.** The expected total variation distance between the
conditional law of Pₘ given these observations and the uniform law
on alternating forms on the observed Tₘ tends to zero. In fact the
same holds for the entire continuation, using successive uniform
alternating forms and passing to their radicals. The expectation
is over observations. A particular rare observation may reveal d
completely. No assertion is made for functions of the hidden primes
that cannot be recovered from their color counts.

For example on a surviving plane the next pairing has one bit. Even
the best prediction from these data succeeds with probability tending
to 1/2 conditional on that plane, provided its event has positive
limiting probability. Section 5 gives an application to curves of
different ranks with the same initial pairings.

## 2. The cancellation needed after a prime restriction

We use the [induction claim, §§3–5](../inert-tower/README.md) with
one change. For the family I use the claim **only with a nonempty
list J of auxiliary quadratic directions**. Their supports are
disjoint and consist of primes in I. Each direction is locally
square at Σ. Keep the nonzero projected wedge hypothesis in that
claim. As there, one can condition on a fixed occurring profile,
remove finitely many primes and take fixed multipliers supported
on I. Here are the changes needed in the induction.

**Base.** At level one of an auxiliary object, use the same comparison
and finite quotient, also adjoining L. In the commutator construction
each chosen inertia element τⱼ acts trivially on L since its prime
is unramified there. After the first commutator with τⱼ the resulting
h fixes L even if the starting h₀ did not. Further commutators preserve
this property. Thus the final [h,k] both reverses the combined sign
and fixes L and every local-profile character. The independent choice
of h₀,k uses the kernel of the two-torsion and multiquadratic actions,
without the additional requirement to fix L. The map on inert
Frobenius elements stays within the selected union and preserves
uniform measure. The resulting signed prime mean is zero even with
the restriction. This step would fail for the empty list if L
already determined the first pairing.

For the counts use [Loughran–Matthiesen, Lemma 2.8](https://ems.press/content/serial-article-files/48228?nt=1#page=12).
The total count is asymptotic to C X(log X)^(δ−1), with C positive.
The local profiles are asymptotically uniform in the subgroup generated
by the allowed prime profiles. Indeed every character nontrivial on
that subgroup is negative on a positive density of primes by Chebotarev
and has signed prime mean less than δ. Each occurring prime profile
recurs with positive density. This also holds after finite exclusions.
No equidistribution of the first pairing for E in the filtered family
is required.

**Inductive step.** New prime factors need not individually be local
squares. In forming correlations only compare subproducts of matching
local profiles. Their square-class quotient u is then locally square
and has fresh nonempty support. For each fixed pair r,t with this
property, the two objects have matching mod-two spaces and actions.
The [matched-lift and Fourier argument](../inert-tower/README.md)
applies verbatim with multipliers br,bt. The list becomes J together
with u, hence remains nonempty. If n has to be in a specified profile,
apply the hypothesis in that profile. Thus for the level-m summand
f of the induction the cross mean of f(rn)f(tn) vanishes for such
distinct r,t, with n avoiding the chosen primes. Extend f by zero
off the prescribed history and profile. No assertion on unmatched
pairs is needed. The weighted count below completes this induction
using just the finitely many profile colors.

**Application to E itself.** At the desired original level m≥2
start with J empty and a nonzero Fourier coefficient on Tₘ. Only
the cross means are needed. These use the induction at m−1 with
one direction, where the strengthened base case applies.

## 3. Unequal cutoffs and arbitrary colors

Fix a finite set P of hidden primes first and split d=rn, with r a
subproduct of P and n avoiding P. Use the full family count for
normalization. Split the r into cells by their color counts, refining
the colors by their prime profiles at Σ. Write c for the resulting
fixed upper bound on the number of colors. All r in a cell have the
same local profile. Let

    M = Σᵣ 1/r = ∏_{p in P}(1+1/p),      Mⱼ = Σ_{r in cell j} 1/r.

The count of n up to X is asymptotic to 1/M times the original count.
For each cell allow an arbitrary weight of absolute value at most one
depending on n, j and X. This covers observations of all factors outside
P and the counts on P. For a longer hidden segment it still covers the
specified weights, since all its other prime factors can be read from n.
The history is already fixed by the indicator in f.

Split the interval for s=n/X at the finitely many thresholds 1/r.
On an interval with Nⱼ active terms in cell j the limiting upper
second moment of their sum is at most Nⱼ, by pairwise cancellation
and |f|≤1. This holds on the interval by subtracting counts to its
endpoints. The interval mass relative to the n count tends to its
length. Cauchy–Schwarz therefore bounds the limsup absolute sum
of the weighted f, divided by the whole family count, by

    (1/M) Σⱼ ∫₀¹ √Nⱼ(s) ds ≤ (2/M) Σⱼ √Mⱼ.

Indeed Nⱼ(s) ≤ Mⱼ/s. There are finitely many colorings for fixed P,
so the estimate is uniform in the choice at X. It is also uniform
in the weights, which disappear under the absolute value on the
inner sum before Cauchy–Schwarz.

Let kⱼ be the number of prime factors per subproduct in cell j.
For wⱼ=(3/2)^kⱼ we have

    Σⱼ 1/wⱼ ≤ (1−2/3)^(−c) = 3^c,
    Σⱼ wⱼ Mⱼ = ∏_{p in P}(1+3/(2p)) ≤ M^(3/2).

The first inequality sums over all nonnegative count vectors. The
second follows from (1+3x/2)² ≤ (1+x)³ for x≥0. Weighted Cauchy
gives the bound for each limiting absolute Fourier bias B,

    B⁴ M ≤ 16 · 9^c.

Let P increase along the fixed hidden set. Every fixed P is eventually
available, and M tends to infinity. This also closes the induction
in §2 for nonempty J, with weights one and P chosen from all of I.
The estimate is a limsup for fixed P, with no uniform error term in X.

## 4. From correlations to observations

For a fixed preceding history and a nontrivial character of the
next form, choose the weight to be the sign of its conditional
mean given the observations, zero on a tie. The resulting correlation
is the probability of the history times the expected absolute
conditional Fourier coefficient on it. Section 3 makes this tend to
zero. Finite Fourier inversion and summation over the finitely many
histories give the expected total variation assertion.

Apply this for each of finitely many subsequent levels, retaining
the observations and all earlier forms. The triangle inequality for
successive conditional kernels gives the joint statement at any
fixed horizon. For the infinite continuation the comparison process
absorbs at dimension zero or one. At dimension j≥2 the probability
of staying is 2^(−j(j−1)/2)≤1/2. There is a fixed starting dimension
bound for this E since there are finitely many local profiles.
The probability of failing to absorb by a fixed horizon in the
comparison process thus goes to zero as the horizon increases,
uniformly over starting histories. After absorption all later forms
are forced in both processes. Take X to infinity first at fixed
horizon, then send the horizon to infinity. This is an averaged
statement about sequences of binary forms, without identifying the
rank of a surviving line.

## 5. Matching a specified curve

Take any fixed E with full S₃ action and any finite list of places
where local isomorphism is required. Enlarge Σ accordingly. One
can choose I of positive prime density so that **every** product is
locally square at Σ and has exactly E's initial Selmer space and
first pairing under the standard identification.

To see this, use the [first comparison cochains](../inert-products/README.md)
for E and a basis of its Selmer space. Adjoin the multiquadratic data
for Σ. The finite image over S₃ has 2-group kernel. On the kernel of
the action on V the basis cocycles are additive, and after killing
them the binary cochains are additive too. Thus an element of order
three in the finite image projects to a three-cycle. It fixes the
multiquadratic data. The first-pairing comparison bit is zero since
it is the cochain on the cube of this element by the
[cube identity](../inert-products/README.md). Take primes in this
conjugacy class. Chebotarev supplies positive density. All products
therefore preserve the first data. The modified base case in §2
is essential for this choice of I.

For any fixed L≥1, require P₂ through P_L to equal E's actual forms
in the same mod-two spaces. Then prescribe a maximal-rank alternating
form at P_{L+1}. The proposed law assigns this exact sequence relative
density

    ∏_{i=2}^{L+1} 2^(−dim(Tᵢ)(dim(Tᵢ)−1)/2) > 0

in the chosen products. A finite prescription is meant, regardless
of how long the original classes survive. If dim W is even these
twists have rank zero. For odd dim W the conclusion is rank at most
one. This does not identify the original curve's rank from its
prefix or identify distinct global higher torsion modules.

For example take as base the [409 twist of the conductor-389 curve](../same-pairing/README.md),
which has rank two and dim W=2. All its forms vanish because the
rational image fills W. For each L≥1 the prescription gives relative
density 2^(−L) of twists agreeing through P_L but with rank zero and
2-primary Sha isomorphic to (Z/2^L)². The exponent follows from the
[paired cyclic summands description](../inert-tower/README.md).
One may take a sequence with increasing L and increasing local sets.
Thus, subject to the arithmetic induction, no finite query of these
specific pairing tables and local isomorphism classes certifies the
positive rank of this base. Explicit independent rational points can certify positive rank.

## 6. Evidence and boundaries

[Observed.lean](Observed.lean) in EllipticRank.Observed checks
eulerFactor, euler, colorBound, finalBound, signedSum and interval
for the inequalities, blindBit and plane for probability algebra,
and witness for a small product identity. The [C test](controls.c)
uses all two-colorings of six primes and synthetic orthogonal Walsh
characters. It enumerates actual integer cutoffs and changes two
character bits as a negative control. It tests the counting argument
under exact orthogonality, without using arithmetic correlations.

The [GP check](examples.gp) hides 5 and 13, with colors given by
the residue modulo eight and the first pairing sign. The products
35 and 91 both leave 7 visible and both first pairings vanish.
Their exact plus modular sums are 32 and zero. The
[separate 35 certificate](../twist-cubes/README.md) discusses the
rank interpretation. The same script rechecks the 409 point equations
and two residue characters. These examples do not establish the law.

The use of Weil restriction, the cochain comparison, the induction
over powers of two, the prime counts and the probability limits
are paper arguments outside Lean. In particular this result depends
on the proposed tower theorem's proof technique. Review should
check the nonempty direction in §2 and the information available
to the weights in §3.

    sha256sum -c SHA256SUMS
    exp build -- env LEAN_NUM_THREADS=4 bash verify.sh /path/to/mathlib4 | diff -u verification.log -
