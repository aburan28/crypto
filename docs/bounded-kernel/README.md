# The sparse triple law at bounded tripling kernel

Choose a uniform k-subset of a finite abelian group G of order N.
Group its unordered triples with repetition by sum. A profile counts
triples on three, two and one letters (ABCs, doubles and constants).
X counts unordered pairs of equal-profile fibers with different
rational ranks of their multiplicity rows. Assume

    k ~ c N^(1/3),   c>0,   h=|2G|,   l=|3G|,
    k^(5/3)=o(h),   k^(3/2)=o(l).

This removes the l=o(N) restriction of
[#8205](https://github.com/isogeny-labs/crypto/pull/8205).
The new case is bounded |G[3]|=N/l, including prime orders.
A characteristic-five coincidence is real but produces too few
doubles to change the law.

## Result

Set v=c³, u=v/6, π_j=Pr(Poisson(u)=j), R=Σ_j π_j π_{j+1} and

    S=u R k³/(6l³),     η=v³/(6k³),     γ=v⁴/(72k³),     m=k²/h.

For m→d finite take D and M independent with respective laws
Poisson(u) and Poisson(d/2). Define

    Z | D,M ~ Poisson(π_{2+D} (v²/6 + v M)),
    q_d = 1 − Σ_j π_j exp(−(v²/6)π_{2+j} + (d/2)(exp(−v π_{2+j})−1)).

Then

    Pr(X>0) ~ S + η q_d + γ,
    E X → (v³/72) Σ_j π_j π_{6+j}.

Conditional on a hit, normalize the following weights. The
components are disjoint up to vanishing conditional probability.
Use the indicated limit on components of nonvanishing relative
weight.

| Source | Weight | Conditional count |
|---|---|---|
| Tripling seed | S | X tends to one |
| Six letters | η q_d | X tends to Z given Z>0 |
| Grid | γ | X/N tends in law to π_{6+D} |

The finite count limits hold in total variation. For m→∞ use
q_∞=1 and replace the six-letter limit by X/m converging in law
to (v/2) π_{2+D}. Apply these statements along subsequences
if m oscillates.

In particular **for prime orders** the coefficient of k^(−3)
in the hit probability is

    (v³/6) [1 − Σ_j π_j exp(−(v²/6)π_{2+j})] + v⁴/72.

Here m→0, there are no seeds, and the six-letter component
has a finite mixed Poisson score. The grid component accounts
for the positive mean. This same coefficient applies at bounded
tripling kernel whenever h/k²→∞, even for elementary groups
of characteristic five.

## Reduction to the new case

Pass to subsequences with N/l either diverging or bounded.
The former case is #8205, so below N/l≤C. Then S=o(k^(−3)).
We use the circuit and planting arguments there, specifying
all changes to the rank, arithmetic and collision estimates.

Work with iid uniform letters and condition on distinctness
of probability 1−O(1/k). In upper bounds retain cancellation
on witnesses, since two rows in a fiber can share at most one
occurrence. For bounded plantings, the mixed ABC, collision,
fresh repeat and exterior intersection bounds at fixed targets
are O(k²/N+k/h+k/l) as before. The remaining ABC degrees
converge jointly to independent Poisson(u) variables at any
fixed number of distinct targets. The dependency-neighborhood
bound of Arratia, Goldstein and Gordon (Theorem 2) costs
O(k⁵/N²) by private unit pivots. Only equations on the
planted letters require new arithmetic checks.

A seed is an ABC with sum equal to all three constant sums.
Its iid intensity is binom(k,3)/(Nl). Internal collisions
need not be rare now. For an upper bound any match requires
some other tripling value with at least three letters.
Given the seed all remaining letters are iid, so the cost
of this requirement is O(k³/l²). The hit contribution is
o(k^(−3)), and even k partners per seed cost o(1) in mean.

We will use four elementary facts about multipliers.

* |3G|≥N/C and |6G|≥h/C.
* |4G|≥h²/N→∞ by restricting doubling to 2G.
* |5G|≥N/h because G[2] lies in 5G. If |5G| stays bounded,
  all multipliers prime to five act injectively on the
  diverging subgroup G[5].
* For free independent group coordinates, a linear form of
  coefficient gcd g has uniform image gG by Bézout. The
  chance of zero is 1/|gG|. In particular a fixed power
  3^j kills at most C^j elements by repeated tripling.

### Small patterns already bounded in #8205

Here are the estimates that allow us to reuse that proof.
Good blocks (four letters of equal double with zero offset
xor) and cyclic four-sets have total intensity O(k/h²).
The constant-root tests of #8205 give conditional partner
or failure cost O(k²/N+k/h+k/l+k⁴/h³). They use fresh
pivots, a uniform translation and the internal four-set
identities, without a large tripling kernel. The product
is o(k^(−3)).

The five-letter pattern there has intensity O(1/(kh)).
For h/k²→∞ discard the witness itself. Otherwise take
h=O(k²). The required partner bound o(h/k²) in #8205
still holds. In particular the old sums are of the form
ja plus a binary offset for 0≤j≤6 and uniform a. For
discrepancies 1 through 6 the union bound now costs
O(1/N+1/h+1/l+N/h²+h/N)=o(h/k²), using the four facts
above. The fresh configurations and overlaps in the
four-double exhaustion there cost at most a constant times

    k³/h² + k/h + 1/k + k/l + k⁴/h³
    + k³ h/N² + k⁶ h/N³,

also o(h/k²). Thus no unexamined characteristic-five
event can promote this source. The same bounds suffice
when h/k² oscillates by passing to subsequences.

For larger supports use the simultaneous divided-difference
bound and support table of #8205. For clarity, a minimal
rational dependence is connected and every site occurs at
least twice. At a repeat circuit on s positions the affine
rank at each odd prime is at least floor(s/2). If the
binary affine rank r is lower, the private-site projection
in #8205 supplies floor(s/2)−r independent additional
directions by dividing differences of doubles with the
same odd letter by two. Hence the relevant Smith factors
after the r units are exactly two. With r≥ceil(s/3)
and the improvements at 8 and 11 this costs o(k^(−3))
after k^s placements for s≥8 except nine. Seven sites
have three units and a fourth factor dividing two. At six
sites the binary rank-two exception costs O(1/h²).
Long connected prefixes and all-ABC supports other than
nine retain their bounds there. None of these steps uses
a lower bound on N/l. This leaves just six and nine sites,
with respectively at least three and four unit factors,
where an extra ternary pivot used to suffice.

## Integral certificate for the two critical supports

Write b=4 on six sites and b=5 on nine. Let A have as rows
the multiplicity vectors of the circuit, augmented by one
final coordinate equal to one. Subtracting a first row shows
that the Smith factors of A are those of the equal-sum
differences with one extra unit. Thus its first b factors
are one. Rational dependence is unchanged by augmentation
since all row sums equal three.

The following finite lemma is certified by
[check.cpp](check.cpp). Among the circuits under consideration
the only ones with either of the following properties are the
six-letter circuit and the grid respectively.

1. The augmented rank is b over some prime p≥5.
2. The augmented rows lie modulo eight in the span of b
   of them independent modulo two.

To see sufficiency, suppose the rational augmented rank is
b. The first property then holds. Otherwise write g for
the next Smith factor. Every prime ≥5 dividing g gives the
first property. If 8 divides g we have the second property:
choose a binary basis from the rows. A unit minor of that
basis over the ring modulo eight gives pivots. The vanishing
of every (b+1)-minor there forces all remaining coordinates
after elimination to vanish. If neither property holds,
g divides 4·3^j for bounded j by the fixed matrix size.
Consequently

    |gG| ≥ |4G|/C^j → ∞.

The extra Smith condition saves this diverging factor on
top of k^s/N^(b−1)=O(k^(−3)). This argument covers mixed
invariant factors and groups with large eight-torsion.

### Exhaustion details

For odd primes start with a constant, double or ABC up to
renaming. Extend the basis by touching rows introducing new
sites until every site is covered. This is possible by
connectedness and every new coefficient is nonzero. Complete
the basis on covered sites. The code allows all such
histories, including touching additions without new sites.
New letters get consecutive names with either multiplicity
order allowed. Compatibility enforces cancellation. For
each prime retain independent bases and enumerate every
compatible extension in their span and every compatible
subset of those extensions. All (b+1)-minors have magnitude
at most 10^((b+1)/2)≤1000 by the augmented row norm.
Primes through 1009 therefore suffice: any larger prime
giving rank b forces rational rank b, already covered.

For the ring test one cannot require binary connected
growth. Each repeat reduces to its odd singleton. A basis
covers every position since each position occurs twice
or more and no two rows double the same position. Start
with all distinct singleton residues, which are independent,
and complete with ABCs in any order, allowing disjoint
supports. Then lift each singleton to every possible
repeat by adding two at any site, including its own.
Reducing against the basis in insertion order and storing
only unit pivots implements exact membership modulo eight
when all b pivots exist. Enumerate extensions and subsets
as above. For both tests the basis key sorts site columns
for each row permutation and takes the least encoding,
which only identifies relabelings. Support degrees below
two are rejected. Full rank modulo 101 certifies rational
independence, and every remaining list is required to be
isomorphic to the claimed model. The replay counts include
repetitions across primes and choices of basis.

| Sites | Test | Distinct basis candidates | Surviving dependent lists |
|---|---|---:|---:|
| 6 | primes ≥5 | 68 | 501 |
| 6 | modulo 8 | 36 | 2 |
| 9 | primes ≥5 | 187 | 167 |
| 9 | modulo 8 | 170 | 1 |

## Planting and the characteristic-five tests

It remains to verify the actual multiplicities of the surviving
patterns. One can pass to subsequences with |5G| diverging or
bounded. In the former case all nonzero coefficients through
six have diverging image, exactly the small-equation test
used in #8205. In the latter case h≥N/|5G|, so m→0.
A nonzero coefficient modulo five gains at least |G[5]|.
We must allow **all** equalities modulo five, whether or
not they lift to the particular group.

### Six letters

Take three free centers x_i, put t=Σ x_i and y_i=t−2x_i.
The centers and the odds each form one ABC at t. Twice
the center ABC plus the odd ABC equals the sum of the
three doubles. The defect is one by independence of the
doubles and the center ABC. The six forms are e_i and
1−2e_i with 1 the all-ones vector. Their values, doubles
and triples are distinct with probability tending to one:
differences of two distinct forms have coefficient gcd
one or two, so use 1,2,3,4 or 6 as multipliers.

[forms.inc](forms.inc) sums all 56 triples of these forms.
Reduction modulo five takes the 28 integer targets to
22 targets. Exactly three classes merge. Up to permuting
coordinates one is

    (3,−2,2),  (−2,3,2),  (3,3,−3).

The entire merged profile consists of two doubles and
one constant. There is still just one target with three
doubles, at (1,1,1), of profile (2,3,0). Hence partial
lifting of these coincidences cannot create a second
six-letter circuit or an old partner. This is stronger
than assuming that no extra equalities occur.

There are (k)_6/6 placements with cost N^(−3), giving
intensity asymptotic to η. Falling factorials count distinct
indices. As in #8205, another six-letter placement with
fresh indices is negligible given this one. On restricting
the equations to fresh columns, one or two columns give
a unit, three through five including an odd give two units,
and three centers alone give Smith factors 1,2,2. Six
fresh positions cost O(k⁶/N³). On the same support the
unique target and roles force the same placement.

### Unplanted partners of the six-letter fiber

The fresh partner calculations of #8205 count two types
of templates for three doubles with no constant.

* A pair P,Q with 2P=2Q and a leaf x,y,w gives target
  2P+y=2x+w. At m→d finite the pair count tends to
  Poisson(d/2). A pair supplies Poisson(v) leaves in
  the limit. If d=0 simply discard all pairs by Markov.
* A singleton template uses three different center colors
  with separate odds, all six positions different. Its
  intensity is (k−6)_6/(6N²) → β.

The path, cycle and mixed-role exclusions there use
k³/(Nl), k²/N, k/h and k(k²/N+k/h)² tending to zero.
A fresh triple of one color costs O(k³/h²). Extra fresh
doubles at any old-only target cost O(k²/N+k/h). Thus even
a merged class of two old doubles in characteristic five
cannot provide a partner with nonvanishing probability.
An independent translation of the original plant deals
with cross equations using a pivot 1, 2 or 3.

For bounded m, count i ordered singleton templates and
j ordered pairs with n_r ordered distinct leaves on pair r.
The disjoint contribution tends to

    β^i (d/2)^j v^(Σ n_r).

Here disjointness permits the prescribed sharing of each
pair. The overlap estimates of #8205 apply unchanged to
partially exposed objects: an old-only edge fixes the target,
a mixed edge costs O(k) followed by two O(k²/N+k/h)
tests, and a partially exposed leaf costs O(k²/N+k/h).
The first unintended wholly exposed object must be ruled
out on a generic disjoint planting. If |5G| diverges the
formal parity proof there applies. Explicitly, free
representatives of center classes and one free target per
equation give odd forms t−2x. An equality of two doubles
forces the same formal parity for their odds. Distinct
members of a center pair leave a binary offset. Two odds
of one target specify both center representatives by their
difference. Offset coincidences are negligible since pairs
are retained only for d>0, when |G[2]| diverges.

**When |5G| is bounded**, only singleton templates remain.
Use independent variables T for each template and independent
center representatives x_i for every site of its center
triple. The associated odd forms are T−2x_i. Consider
a double on any two distinct planted positions. Its target
coefficients on the T variables are between zero and three,
so equality modulo five forces those coefficients literally.
Classify the possibilities by their sum.

| Sum | Center-variable part modulo five | Consequence |
|---:|---|---|
| 0 | 2x_i+x_j | Both indices are determined. |
| 1 | 2x_i−2x_j | For i=j one obtains the designated target, otherwise both indices are determined. |
| 2 | −4x_i+x_j = x_i+x_j | Only the unordered pair is determined. At most two doubles agree. |
| 3 | −4x_i−2x_j = x_i+3x_j | The indices are distinct and determined in order. |

In the third line i=j is possible and gives only one
double. For i different from j a reversal also needs the
same T coordinate. Thus there are new equalities, but
the only triple of doubles is the prescribed one for each
target. At T itself a triple must use one odd of that
template and two centers. Their coefficient sum has to
equal twice the representative of that odd. This forces
the same center twice, so no ABC or constant is added.
In a single template the direct enumeration gives 21
single-double targets, three two-double targets and one
three-double target modulo five. The coefficient argument
works for arbitrarily many disjoint templates.

This completes the missing overlap and marking tests.
Conditionally on exterior degree D=e at the six-letter
source, each clean partner must have degree 2+e and full
rank. The fixed planting estimate for each disjoint list
multiplies its limiting factorial contribution by
π_{2+e}^(i+Σ n_r). Partitioning leaf slots by their shared
pair gives exactly the moments of Poisson(π_{2+e}(β+vM))
mixed over M. Finite exponential moments identify this
law, and truncation in e is justified by tightness. For
m→∞, |5G| necessarily diverges. The same disjoint
first and second moments, with O(1) leaves for one
specified pair and o(m) overlapping templates per planted
template, give X/m → (v/2)π_{2+e} in probability at the
source. Singleton partners have bounded expectation there.
These calculations concern comparisons from one source.
The disjointness estimates below transfer them to X.

### Grids

A grid is a 3 by 3 array with equal row and column sums.
Choose its common target and upper-left square freely.
The incidence equations then force the five other values.
Its intensity is (k)_9/(72 N⁴) ~ γ, allowing interchange
and permutation of the two parallel classes.

The second arithmetic check in [forms.inc](forms.inc)
uses these five free coordinates over the integers.

* Every cell difference is primitive. Thus old collisions
  of values and their doubles or triples have vanishing
  probability, by 1/N, 1/h and 1/l.
* Subtracting the target from each of the 165 old triples
  leaves just six identities. Every other coefficient gcd
  is in {1,2,3,4,6}. No estimate for 5G is needed.
* There are 5040 placements of a grid on the same support.
  Place label zero first, sort the two remaining first-row
  and first-column entries separately and break transpose
  symmetry. For each other placement subtract its own
  first line from all its lines, allowing its target to
  differ from the original one. In all 5039 cases the
  combined entries have gcd one. Thus some nonzero
  coefficient has magnitude at most six and is not
  divisible by five. The probability of that equation
  alone is o(1) in either arithmetic regime.

With fresh cells the grid projection argument of
[#8201](https://github.com/isogeny-labs/crypto/pull/8201)
gives at least one unit pivot for one site, two for two
through five, and four for six or more. It uses the
difference space of arrays a_i+b_j with Σa_i+Σb_j=0
over every prime. Hence another grid is conditionally
negligible, also under a six-letter planting. These
counts need no tripling condition. The grid has defect
one by the row-versus-column relation. At one or two
independent uniform partner targets, old arrivals cost
O(k²/N), and the fixed planting estimate applies.
Given exterior degree e, the first two moments therefore
give a fraction π_{6+e} of matching independent targets
in probability. The fraction is bounded by one.

## Combining the estimates

The grid and six-letter source have asymptotically unique
placements and their intersection has probability o(k^(−3)).
Every other source of a hit has probability o(k^(−3))
in the bounded-kernel case. Conditioning on distinctness
multiplies positive masses by 1+O(1/k). This proves the
probability and conditional assertions.

For the mean, constant-root witnesses cost at most k
comparisons each, and all repeat witnesses at most k².
The five-site term therefore contributes O(k/h)=o(1).
The remaining nonleading repeat terms vanish by the
bounds above. A nongrid all-ABC witness contributes at
most N comparisons, giving o(1) by the integral rank
saving and the other support bounds. Clean repeated
counting of one grid is avoided by uniqueness, and
exceptional grid comparisons cost o(Nγ) even with
multiplicity by charging each planting. Averaging the
bounded clean partner fraction gives the stated limit.

## Replay

Run `sh replay.sh` with a C++17 compiler and the undefined
behavior sanitizer. [check.txt](check.txt) records the
rank and arithmetic checks. The enumeration tests structural
claims exactly. No convergence rate for the conditional
Poisson approximation is claimed.
