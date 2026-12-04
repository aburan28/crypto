# M61 interval six-point relations: a cleaner input, no fast locator

## Result at the tested scope

For $E:y^2=x^3-3x+40$ over $p=2^{61}-1$, an exact pair-sum census on
the quadratic twist finds that **no three or four distinct nonsquare
interval x values below 5000 have signed zero sum**. It follows that an
algebraic-closure five-point decomposition of a *nonzero rational* target
with five distinct x values in this interval uses only rational points.
Thus the full falling factorial $F_X(Z)=\prod_{x=0}^{X-1}(Z-x)$ can
describe the candidate x set for a prospective x-only $S_6$ evaluator
on this finite instance; the irregular liftability mask need not be
encoded in that input polynomial. The exact witness-finding algorithm
remains absent.

A second tested construction compresses the *description* of five-sum
counts using Newton identities in the elliptic group ring. Direct
coefficient extraction expands the first $O(B^2)$ target grid to
$O(B^3)$ shifted requests, and one shared five-sum predicate can accept
a repeated first column. These are scoped failures of direct extraction
and a shared predicate, not lower bounds on every circuit algorithm.

## Instance, prior art, and relation budget

The repository's [native Rust M61 fixture](../m61_root_relation_20261126/README.md)
certifies $\#E(\mathbb F_p)=7r$ with prime
$r=329406144237565159$. An exact coordinate check in this study finds
1,764 canonical rational lifts for $0\le x<3500$. All 1,764
cofactor projections $[7]P$ are nonzero, and both their full points
and x classes are distinct; the ordered projected-coordinate SHA-256 is
`a924f46cd65530595f0142a7a0d263f723c47b28abaee125ea021150232ef5f8`.
The same [projection control](interval_projection.py) finds 2,503
distinct nonzero projected x classes for $x<5000$.

[Semaev (2004)](https://eprint.iacr.org/2004/031.pdf) proposed bounded
prime-field x roots and explicitly noted possible quadratic-extension
lifts. [Petit, Kosters and Messeng (2016)](https://christophe.petit.web.ulb.be/files/16PKC_primeECDLP.pdf)
used structured factor-base polynomials but left their point-decomposition
cost as a separate $T(E,m,L)$ term. [Amadori, Pintore and Sala (2017)](https://eprint.iacr.org/2017/609.pdf)
reduced a prime-field variant to one polynomial-system solve rather than
removing that solve. The existing [M61 locator contract](../m61_root_relation_20261126/locator_contract.md)
and the earlier scratch interval audit already identified witness
localization as the missing operation. This report claims neither an
original interval base nor a new summation-polynomial identity.
The [protocol](PROTOCOL.md) was committed before these repository result
files, while exploratory scratch controls were already running; its
thresholds are a replay specification, not a blinded prospective test.

For $B$ base columns, a fixed raw target has modeled signed
distinct-column six-tuple mean $\mu=64\binom{B}{6}/\#E$. For $X=3500$,
$B=1764$, $B^2=3{,}111{,}696$, and $\mu\approx1.1516$; the Poisson
success estimate is 0.684. At $X=5000$, $B=2503$, $B^2=6{,}265{,}009$,
and $\mu\approx9.423$. These are supply models, not measured relation
rank or target-query outcomes. Seven rational 7-torsion shifts can be
tested per subgroup target as a constant-factor cofactor option. Every
shift and unsuccessful call must be charged.

## Exact twist certificate

Because $p\equiv3\pmod4$, write a nonsquare lift of $E$ as
$(x,i z)$, where $i^2=-1$ and $z^2=-(x^3-3x+40)$. Its image on the
rational twist $E':Y^2=X^3-3X-40$ is $(X,Y)=(-x,z)$. Frobenius fixes
ordinary rational lifts and negates nonsquare lifts. The selected curve
has odd order; its quadratic twist has order
$2(p+1)-\#E=2305843008764431791$, also odd, so $E(\mathbb F_{p^2})$
has odd order. If five x-only leaves sum to nonzero rational $R$,
Frobenius implies twice the nonsquare-leaf subtotal is zero, hence that
subtotal is zero. With distinct x, its size cannot be one or two;
five would force $R=O$. Only a three- or four-leaf twist zero sum can
cause a false rational five-point candidate.

The [selected Rust census](twist_short_zero_census.rs) and an [independent C++ replay](twist_short_zero_census.cpp) test those two
cases using one twist point per nonsquare x. For each unordered pair it
records both $x(T_i+T_j)$ and $x(T_i-T_j)$, which cover signed pairs
modulo simultaneous negation. A pair x equal to a third base x detects
a three-zero candidate. Equal pair x values from disjoint index pairs
detect a four-zero candidate. All comparisons use exact finite-field
arithmetic, and the saved indices distinguish repeated-column
identities. Sorting makes the method $O(U^2\log U)$ time and $O(U^2)$
space for $U$ nonsquare x values.

| $X$ | Rational x | Nonsquare x $U$ | Pair x records | Distinct pair x | 3-zero | 4-zero |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3500 | 1764 | 1736 | 3,011,960 | 3,011,960 | 0 | 0 |
| 5000 | 2503 | 2497 | 6,232,512 | 6,232,512 | 0 | 0 |

The $X=5000$ absence covers every nested shorter interval. The
[independent affine crosscheck](twist_small_direct_crosscheck.py)
compares every optimized pair x with group addition at selected-field
$X=18,24,40$, and all counts agree. The [toy positive control](twist_toy_control.py)
at $p=131071$, $X=128$, detects a nonsquare twist zero triple
(8,70,127), 18 three-zero hits, and 240 disjoint four-pair
collisions. It also checks the resulting false five-x target equation
directly in $E(\mathbb F_{p^2})$. The selected zero result is therefore
checked against a positive instance and independent point arithmetic.

This is a finite certificate only. It does not establish that all growing
intervals have the same property. For a six-leaf x-only $S_7$ query,
a remaining five-nonsquare subset can also occur when its sole rational
leaf equals the target, so the five-leaf implication is cleaner.

## Compact count circuit and its extraction failure

Let $[P]$ denote a basis element of $\mathbb Z[E(\mathbb F_p)]$ and
$a_i=[P_i]+[-P_i]$. The coefficient of $[R]$ in

$$
e_5=[z^5]\prod_{i=1}^{B}(1+z a_i)
$$

counts signed distinct-column five-sums equal to $R$. Newton's
identities compute its *formal description* from five power sums
$S_j=\sum_i a_i^j$, each with $O(B)$ listed terms. The
[selected-field control](group_ring_newton.py) checks the identities
against direct distinct-column dynamic programming for $B=8$. Its
support counts for $e_0,\ldots,e_5$ are
`1, 16, 112, 448, 1120, 1792`; the direct sparse Newton implementation
touches 41,698 convolution pairs, versus $B^2=64$ at this toy size.
The circuit description is compact, but these tests show no compact
target-coefficient extractor.

For a first-leaf residual $R=T-\epsilon P_i$, the needed count is
$e_5^{(-i)}[R]$, excluding column $i$. The exact leave-one-out
recurrence $e_k^{(-i)}=e_k-a_i e_{k-1}^{(-i)}$ matches direct deletion
for all eight toy columns. The same control finds a concrete residual
with shared $e_5[R]=1$ but $e_5^{(-i)}[R]=0$: using the common
five-sum predicate would admit a repeated-column false hit. On a
planted target, the leave-one-out first grid records six hits for one
signed six-tuple, as required by its six first-leaf choices.

Extracting the coefficient of one grid residual from $e_5$ through
the direct recurrence requests $e_4$ at every base translation of that
residual. Across $O(B^2)$ first residuals, this exposes $O(B^3)$
second-shift requests before lower levels. The previously tested
single-quotient remainder approach also fails because elliptic
translation changes the evaluation set. A different implicit,
output-sensitive algorithm could still avoid these explicit states.

## Full cost ledger and remaining gate

The [multi-$B$ toy control](six_sum_toy_multib.py) uses an exhaustive
coordinate-keyed six-sum table solely to validate rows, augmented rank,
and recovery. Its `attack(G,Q,base,table)` receives only $G,Q$ point
coordinates; panel scalars construct and check targets outside the
locator. All 25 runs for $B=7,\ldots,11$ recover the target log and
reach augmented rank $B+1$. Exact toy order is $37\cdot3541$,
with prime $3541$. Table setup and query point additions are charged;
each complete toy total exceeds same-target Floyd rho additions in the
frozen panel. Floyd rho is a mechanism control, not the strongest
optimized negation-map comparator for an M61 claim.

| $B$ | Enumerated signed tuples | Table points | Setup point adds | Smallest full toy total |
| ---: | ---: | ---: | ---: | ---: |
| 7 | 448 | 438 | 2,296 | 3,515 |
| 8 | 1,792 | 1,430 | 9,024 | 9,684 |
| 9 | 5,376 | 2,940 | 26,952 | 27,306 |
| 10 | 13,440 | 3,486 | 67,276 | 67,667 |
| 11 | 29,568 | 3,539 | 147,920 | 148,347 |

| Route | Setup or state | One target | $K=\Theta(B)$ targets | Missing or charged part |
| :--- | :--- | :--- | :--- | :--- |
| Exhaustive six-sum table | $\Theta(B^6)$ | $O(1)$ lookup | $\Theta(B)$ | Table dominates at $\Theta(p)$; witness stored. |
| Explicit 3+3 meet in middle | $\Theta(B^3)$ | $\Theta(B^3)$ | $\Theta(B^4)$ | Direct triple inventory and target probes. |
| Explicit 2+4 table | $\Theta(B^4)$ | $\Theta(B^2)$ | $\Theta(B^3)$ | Four-sum setup dominates at $\Theta(p^{2/3})$. |
| $1+5$ first grid | $\Theta(B^2)$ residual addresses | **unknown** five-sum oracle | **unknown** | Needs $\widetilde O(1)$ amortized membership plus witness per address. |
| Twist false-lift certificate | $O(B^2\log B)$ | No locator | No locator | Makes full-interval $F_X$ input sound only on tested finite base. |
| Sparse rank solve if rows exist | $\widetilde O(B^2)$ | N/A | N/A | Must verify enough independent actual rows. |

The direct 2+4 target column in the table is the cost *after* a full
four-sum table exists; a pair-table-only four-sum membership scan leads
to a higher per-target bill. These are algorithms/representations
tested or directly enumerated, not lower bounds on every algebraic
method. An optimistic six-sum row supply does not establish rank.
For example, under independent uniform six-column rows, merely making
the expected number of untouched columns below 0.1 would take about
2,870 rows at $B=1764$ or 4,220 at $B=2503$; independence beyond
coverage still needs measurement. The target-dependent augmented system
can solve for base logs and $\log_G Q$ together once it has full rank;
a preprocessing variant must additionally charge separate $G,Q$
descents.

To reach $\widetilde O(p^{1/3})$, a new coordinate-input evaluator must
handle $\widetilde O(B^2)$ first-grid residuals with
$\widetilde O(B^2)$ total setup, membership, witness recovery,
matrix work, and any descent. No code in this study provides that
evaluator. No M61 relation rank, complete ECDLP cost, or matched-rho
gain is asserted.

## Reproduce

From the repository root, with Python 3, Rust, and a C++20 compiler:

```sh
cd research/m61_interval_locator_20261129
rustc --edition=2021 -C opt-level=3 -C debug-assertions=on twist_short_zero_census.rs -o /tmp/m61_twist_zero_rs
/tmp/m61_twist_zero_rs 3500 | diff -u twist_x3500.out -
/tmp/m61_twist_zero_rs 5000 | diff -u twist_x5000.out -
g++ -O3 -std=c++20 -Wall -Wextra twist_short_zero_census.cpp -o /tmp/m61_twist_zero_cpp
/tmp/m61_twist_zero_cpp 3500 | diff -u twist_x3500.out -
/tmp/m61_twist_zero_cpp 5000 | diff -u twist_x5000.out -
python3 twist_small_direct_crosscheck.py | diff -u twist_small_direct_crosscheck.out -
python3 twist_toy_control.py | diff -u twist_toy_control.out -
python3 interval_projection.py 3500 | diff -u interval_projection_x3500.out -
python3 interval_projection.py 5000 | diff -u interval_projection_x5000.out -
python3 group_ring_newton.py | diff -u group_ring_newton.out -
python3 six_sum_toy_multib.py | diff -u six_sum_toy_multib.out -
```

The C++ selected census measured 317 ms and 48,768 KiB peak RSS at $X=3500$,
and 609 ms and 99,072 KiB at $X=5000$, using its optional `--bench` flag; timings are not frozen. The Rust port compiled with
rustc 1.100.0 in this executor and matched both C++ frozen outputs byte for byte.
The earlier M61 reference fixture and sparse solver also remain in Rust.
