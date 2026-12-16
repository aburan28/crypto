# Exact checks and dependencies

[Initial protocol](https://github.com/isogeny-labs/crypto/commit/9fc0721f4464ddc5fde36a969320eceec5a600c4) · [Spacing supplement](PAIRS.md) · [Main theorem](README.md)

From this directory run on a 64-bit machine with rustc, sha256sum, diff and cmp.

~~~sh
sh replay.sh
# Full cross-study replay with the earlier package at the pinned revision
sh replay.sh ../quartic_polarized_20261212
~~~

The first command needs only the committed files in this directory. The second uses [#7908 at 3a9e02cb](https://github.com/isogeny-labs/crypto/tree/3a9e02cb7c75aac5c034835ef2ef1841d0dc92e8/research/quartic_polarized_20261212). It reruns the earlier package in isolation, extracts the fixtures and compares every byte before running this census. Fresh native replay of both packages passed using rustc 1.100.0, warnings denied and overflow checking enabled. No crates, seeds, floating-point thresholds or remote services are needed. [pcc:unverified]

## Reading the count

[census.rs](census.rs) reports the following for the frozen fields in [census.txt](census.txt).

* Signed counts include every strict triple before sign folding. The canonical half uses $a>0$ or $a=0,c\ge0$. Exactly $4p-1$ strict triples are fixed by the sign involution, since then $a=c=0$ and $-p<b<3p$. They are nonordinary. The program checks this correction.
* From the folded triples remove nonordinary ones first, then reducible ones, then cubic and seventh-power degree drops. The remaining population is ordinary absolutely simple. Parity slots are indexed by the three bits $a,b,c$ modulo two, from 000 through 111. The zero-trace count is after the exclusions.
* D4 and D5 are cumulative counts with $D\le p^4$ and $D\le p^5$. The trace maximum applies to D4. The two arrays of survivors successively exclude simple non-self-conjugate roots at 5, 13, 17, 29, 37, 41, skipping the characteristic. The second array also requires D4. A survivor is **not** a counterexample to the theorem.
* The paired counts use a prime table for the two orders. The control column counts matched positive $H$ fixtures from #7908 only for primes through 17. A zero beyond 17 means no fixtures were loaded. There is no hyperelliptic classification at those larger primes in this computation.

| Field | Ordinary absolutely simple orbits | Trace zero | Paired primes | D4 | D5 |
|---:|---:|---:|---:|---:|---:|
|29|253,081|13,988|9,736|19|340|
|43|848,130|38,597|15,064|23|877|
|61|2,469,238|94,320|34,510|83|2,234|
|101|11,401,927|338,806|192,516|158|7,779|

### Polynomial checks

The cubic $h$ has distinct roots in the open interval precisely for the strict real-root test. [intervals.rs](intervals.rs), from #7908, compares the exact discriminant and endpoint column to the full Sturm interval and checks the reflected column for the opposite sign. Direct Sturm evaluations check all included constants on the nonnegative-trace-coefficient side and the adjacent excluded constants. The formulas are derived in the [real-root calculation](https://github.com/isogeny-labs/crypto/blob/a6d498f7837e1e649930b151bd6eebdc625fee60/research/quartic_weil_body_20261211/CHECKS.md#two-root-calculations), with no restriction to odd constants here.

For strict roots, $h$ is irreducible exactly when it has no integer root in that interval. If irreducible, adjoining a root of $Y^2-wY+p$ to the totally real cubic gives degree six since the discriminant is negative at every embedding. Conversely a rational factor of $h$ gives one of $F$. The middle coefficient condition $p\nmid c$ is equivalent to three unit roots by the reciprocal shape and the Newton polygon. Thus the power tests are applied only to irreducible ordinary sextics.

The [degree-drop proof](https://github.com/isogeny-labs/crypto/blob/072e9d10d458792637fb07092e8e2055856492d3/research/quartic_parity_20261211/SIMPLE.md) needs primality only to deduce irreducibility, which is tested separately here. In brief, if a power generates a proper field it is imaginary quadratic $E$ by ordinarity and the divisors of six. Then $\pi^3/N_{K/E}(\pi)$ is a norm-one root of unity. If it belongs to $E$, cubing drops degree and $a=b=0$. Otherwise it generates $K$ over $E$, and its cyclotomic degree must be six. The only orders are 7, 9, 14 and 18. The even orders fail the norm-one test on their order-two part. At nine the relative norm is the twelfth power, nontrivial. At seven divide $\pi$ by the seventh root whose cube is this ratio. The quotient has cube in $E$ and belongs to $E$ since $\mathbf Q(\zeta_7)$ contains no primitive third root. This gives the explicit norm-$p$ generators in $\mathbf Q(\sqrt{-7})$ multiplied by primitive seventh roots. They have odd $a,b$ for odd $p$ since the generators reduce to one at two. Conversely both descriptions give the stated drops. [powers.rs](powers.rs) checks the explicit lists against Newton sums of the third and seventh powers through index 21. No trace division is used.

With $s_j=\sum_i w_i^j$, the real trace matrix $(s_{i+j})_{0\le i,j\le2}$ has determinant $\operatorname{disc}(h)$. The weighted matrix $(4p s_{i+j}-s_{i+j+2})$ has determinant $D$ by Vandermonde factorization. The code compares both to coefficient formulas and runs zero controls for a repeated root and endpoint contact. At each auxiliary prime the sextic and derivative are evaluated directly after solving for the constant coefficient. A second calculation tests the cubic projection, requiring nonzero derivative and nonzero square $w^2-4p$. Their entire residue masks must agree.

### Cross-study controls

[controls.rs](controls.rs) uses the signed reference, exact counts and prediction files at the earlier revision. It requires 4,090 paired orbits, 1,934 with positive $H$, ten using supplemental measures and 355 with a successful short-return test. The stored fixtures list the positive $H$ IDs, signed coefficients and bounds. During enumeration each of these IDs must have the expected triple and strict inequality. The total paired population must match separately at each field. The earlier package's own replay includes the independent local-divisibility and lattice checks, not just the aggregate counts.

## Sieve and rotation controls

[frequencies.txt](frequencies.txt) records the exact spectrum entries and the number of close pairs, off-diagonal pairs and determinant failures. The original denominators divide 1105 and therefore exercise diagonal cases at these scales. The [supplement](PAIRS.md) was written and hashed before the first pair run to include nonzero separations. For example at $P=400$, denominators 185 and 377 give 1,134 close pairs with no nonzero determinant. At $P=4$ the widened window fails on 4,776 of 5,328 pairs.

[rotations.rs](rotations.rs) uses the sum of two squares representation for each auxiliary prime. It checks the determinant, the integral Smith factors of the two blocks and their contragredients, the two single moves and their composition. It computes the rank of the tangent directions at the diagonal with entries 0, 1 and 2 by checking the six independent pivots. [rotations.txt](rotations.txt) lists orders in frozen field order, with zero for the excluded characteristic. Nine tested rotations have order at most four, illustrating why the proof requires a size restriction.

These are arithmetic and linear algebra checks. They do not compute the leading degree at the product, certify the analytic class number estimates, or test a guessed rate by fitting the finite rows. The general proof relies on the cited geometric and analytic theorems.
