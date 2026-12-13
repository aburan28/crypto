# Reduced lex interpolation for split S₄ systems

[Illustrated report](report.pdf) · [Rust construction](fiber.rs) · [Exact checks](checks.txt) · [Certificate checker](certificate.rs) · [Sparse variant](sparse.md)

For a smooth short Weierstrass curve in characteristic greater than three, fix the fourth coordinate $t$ of $S_4$. Give each of $x,y,z$ a set of at most $w$ distinct field elements. The task is to return the **entire reduced Gröbner basis in lex order $x>y>z$** of $S_4(x,y,z,t)$ together with the three monic domain polynomials. Let $P$ be the grid zero set, $N=|P|$ and $h$ the number of basis polynomials. The cost model counts field operations including inversion at unit cost. These are algorithmic bounds as the field and domains grow, with implementation size limits removed. [pcc:unverified]

| Method | Worst-case arithmetic in $w$ | What was checked |
|---|---:|---|
| [Dense solver](../../src/cryptanalysis/f4_fp/split_domain_scaled/mod.rs), including its zero-factor skip | $\Theta(w^6)$ | Lower bound on a family of S₄ inputs below |
| [Descending interpolation](fiber.rs) | $O(w^4)$ | Rust with Newton interpolation, Horner evaluation and reused coefficients |
| Same recursion with fast univariate operations | $\widetilde O(w^3)$ | Derived below, not implemented |

The first two rows give a strict separation **against this solver**. They apply to the reconstruction step, and still hold when including a direct $O(w^3)$ grid scan for fixed $S_4$. They give no lower bound for other algorithms. The comparison keeps the lex order, field, ideal and expanded output fixed. No timing, fitted exponent or claim of priority is involved. The old executable refuses oversized inputs. The analysis extends its exact loop ordering and skip rule, never assigns a running cost to a refused solve. [pcc:unverified]

## Why the geometry helps

The quotient by the domain polynomials is a product of fields by the Chinese remainder theorem. Adding $S_4$ retains exactly the factors at its zeros. Thus the requested ideal is the vanishing ideal of $P$, including when the specialized polynomial has repeated roots. If $P$ is empty return $\{1\}$.

For any fixed $(y,z)$, lift $y,z,t$ to points over the algebraic closure. Each has at most two lifts, related by sign. Each choice determines the remaining point by the sum constraint. Reversing all signs preserves its abscissa. Equivalently, fix one lift of $t$ and choose at most two lifts each for $y$ and $z$. Ignore a completion at infinity. The [zero-set characterization, Proposition 2.1](https://arxiv.org/pdf/1503.08001#page=3) therefore gives at most four distinct $x$ values even when a leading coefficient vanishes. In particular $N\le4w^2$. A degree assertion alone would miss the possibility of an identically zero specialization.

## Interpolation without a dense system

Group the points by the suffix $s$ after their first coordinate $u$. Write $U_s$ for the distinct coordinate values in that group, $m_s=|U_s|$ and $P_j=\{s:m_s>j\}$. To interpolate arbitrary values $v(u,s)$, build $F(u,s)=\sum_j u^j F_j(s)$ in descending $j$, starting at $\max m_s-1$. The one-coordinate base case is ordinary interpolation.

1. When $j=m_s-1$, the terms of degree at least $m_s$ are known. Subtract their values from $v(u,s)$ on that group. Interpolate the residual at its $m_s$ nodes in $u$ once, giving a polynomial $L_s$ of degree less than $m_s$.
2. Interpolate $F_j$ recursively on $P_j$ from the samples $[u^j]L_s$. Every participating group has already computed $L_s$.
3. Evaluate $F_j$ at shorter groups that have yet to enter. Store their high terms by Horner's rule. Just before a group enters, the stored value at each $u$ is $\sum_{r\ge m_s} u^{r-m_s} F_r(s)$, so multiply it by $u^{m_s}$ before subtracting. This works at $u=0$ without division.

For example, on $(x,y)=(0,0),(1,0),(2,1)$ over $\mathbb F_5$, the long group fixes the coefficient of $x$ in the interpolant of $x^2$ to one. At the singleton the residual is $4-2=2$. Hence the reduced relation is $x^2-x-2y$. Omitting the subtraction would give $x^2-x-4y$, which fails at $(2,1)$. The Rust test takes $z=0$ throughout.

### Correctness and reducedness

Define $B(P)$ recursively as the disjoint union of $u^j B(P_j)$ over nonempty $P_j$. For one variable use the first $|P|$ powers. This set is closed under divisors since the suffix sets are nested and, inductively, inclusion of point sets implies inclusion of these monomial sets. Its size is $\sum_j |P_j|=N$. The construction interpolates every function on $P$ in this span. Indeed at each suffix the lower coefficients agree exactly with $L_s$, and adding back the higher terms restores the data. Dimension then gives uniqueness.

For a monomial $u^a b(s)$, the interpolation has no terms of first exponent greater than $a$. In descending order, at every level $j>a$ the local polynomial is exactly $u^a b(s)$ since $m_s>j>a$ and the higher coefficients are zero. At level $a$ the coefficient is the recursive interpolant of $b$ on $P_a$, or zero if that set is empty. By induction the result is lexicographically no larger than the input, and strictly smaller when the input is outside $B(P)$.

Take every divisibility-minimal monomial $b$ outside $B(P)$ and output $b-I_P(b)$, where $I_P$ denotes this interpolation operator. These monic relations vanish on $P$, have minimal leading monomials and tails in $B(P)$. Division leaves at most $N$ standard monomials. Since the point quotient already has dimension $N$, equality forces both the correct ideal and the indicated initial ideal. The relations form its reduced lex basis. This also proves that the recursively generated staircase agrees with the dense solver's staircase. [pcc:unverified]

### How many relations?

For each $x$ exponent $i<4$, let $m_i(z)$ count the $y$ with more than $i$ distinct $x$ values above $(y,z)$. The standard monomials in that slice are
$$
x^i y^j z^k,\qquad 0\le k<d_{ij},\qquad d_{ij}=|\{z:m_i(z)>j\}|.
$$
At fixed $i$, a minimal outside monomial must have $k=d_{ij}$ and either $j=0$ or a strict drop from $d_{i,j-1}$. Each drop accounts for a distinct positive group size. With $N_i=\sum_z m_i(z)$ the number of such sizes is at most $\sqrt{2N_i}$, since the smallest $r$ distinct positive sizes sum to $r(r+1)/2$. At $i=4$ only $x^4$ can be minimal. Therefore
$$
h\le 5+\sum_{i=0}^3\sqrt{2N_i}\le 5+\sqrt{8N},\qquad h\le 4(w+1)+1 .
$$
The Rust code also checks immediate divisors in earlier slices. Merely taking all slice corners would include redundant leading terms.


## Arithmetic upper bounds

The schoolbook construction uses $O((h+1)Nw)$ field operations for nonempty $P$. The extra interpolation of zeros extracts the staircase. Consider one right-hand side.

* At the $x$ level, the local lines have length at most four. The at most four recursive $(y,z)$ problems have total size $N$.
* In a bivariate subproblem on $s$ points, the local $y$ lines and the univariate $z$ interpolation calls each have total length $s$, with individual lengths at most $w$. Each length-$a$ Newton interpolation uses $O(a^2)$ operations. The sum is $O(sw)$. For each degree $j$, Horner evaluation of its univariate coefficient at the waiting $z$ values costs $O(w d_{ij})$. Sum over $j$ using $\sum_j d_{ij}=s$. Updating all waiting tails over the levels costs at most $sw$ multiply-adds.
* To evaluate a bivariate coefficient at waiting $(y,z)$, first evaluate its rows in $z$ once per distinct $z$. Each row stores precisely its initial interval of exponents, so this costs at most $O(ws)$. Specialize in $y$ by Horner at each waiting pair using at most $w$ coefficients. There are at most $N$ pairs and only four outer layers.
* Evaluating a corner on $P$ by repeated squaring costs $O(N\log(w+1))$. Computing the staircase and testing its border needs $O(N\log(N+1))$ ordered-set work, separately from field arithmetic. The coefficient cache occupies at most $O(w^2)$ field elements. The expanded result can occupy $O(Nh)$ additional terms.

Thus the implemented arithmetic is $O(w^4)$, also $O(N^{5/2})$ for reconstruction alone if $w$ is replaced by the maximum number of distinct **occupied** coordinates. This analysis counts each call to modular inversion as one abstract field operation. Its machine cost can depend on the modulus.

**Fast variant.** In the bivariate step, store the high coefficients evaluated at each waiting $z$, instead of updating every waiting point at every level. At activation evaluate that high polynomial in $y$ at the group's nodes in one batch. There are at most $w$ groups and $w$ levels. Each level needs one univariate interpolation and one batch evaluation, each activation one batch evaluation and one local interpolation, all of length $O(w)$. Similarly, evaluating a bivariate coefficient on a whole $w$ by $w$ box takes at most $2w$ univariate batches. Using [fast univariate evaluation and interpolation](https://cs.uwaterloo.ca/~eschost/publications/BostanSchost.pdf#page=2) with product trees and quasi-linear multiplication gives $\widetilde O(w^2)$ per corner and $\widetilde O(w^3)$ overall. The tilde hides polylogarithmic factors. Replacing Newton alone would leave the repeated tail updates. [pcc:unverified]

## A lower bound that survives skipped rows

A dense set of roots by itself does not imply cubic elimination. We establish the cost of the [specific pivot loop](../../src/cryptanalysis/f4_fp/split_domain_scaled/mod.rs#L346-L382) including its skipped factors. The argument uses only the first slice of its actual staircase ordering.

**A family of genuine S₄ inputs.** Use $E:Y^2=X^3+X+1$ over primes $p>3$ other than 31, ensuring smoothness. Partition all abscissas according to whether the right side is a square (zero included) or a nonsquare. Let $D$ be the larger class and $w=|D|\ge p/2$. Take all three domains equal to $D$, and any $t\in D$. Fix one lift per abscissa over the quadratic extension. In the square class Frobenius fixes each lift. In the nonsquare class it negates each, a sign shared also by any rational two-torsion points. This overlap requires care because the partition assigns the latter to the square class.

For any pair $(y,z)$, negate the sum of the lifts of $y,z,t$. This completion has the same Frobenius sign. Unless it is infinity or one of at most three affine two-torsion points, its abscissa belongs to $D$. For each fixed $z$ and exceptional completion there is at most one possible lift of $y$, by group cancellation. Hence at least $w-4$ choices of $y$ work at each $z$. In the square class only infinity needs exclusion, giving $w-1$. The general $w-4$ suffices. The finite check also tests a stronger count on its listed examples only. Thus $N=\Theta(w^2)$.

**The pivot invariant.** The first slice has $x$ exponent zero. It contains the rectangle $y^i z^j$ with $0\le i<w-4$, $0\le j<w$. The reference lists it by increasing $i$, then increasing $j$, possibly interspersed with further columns of the same slice. Before pivoting a column, the entries of unselected rows equal evaluations of its monomial minus a linear combination of earlier monomials. To see this, the preceding pivot rows are combinations of the originally selected rows. The leading square submatrix on those original rows is invertible. Subtracting the unique combination of earlier columns matching the current column at the original pivot labels gives the same Schur complement on unselected rows. This residual is zero on the **original labels** of all selected rows, regardless of later Gauss–Jordan updates to the pivot rows.

For $0\le i,j<\lfloor w/4\rfloor$ the residual has the form
$$
y^i (z^j+q(z))+\sum_{a<i} y^a q_a(z),\qquad \deg q<j .
$$
At least $w-j$ values of $z$ have nonzero leading coefficient. At each of them at least $w-4-i$ occupied $y$ values give a nonzero residual. At least one original row lies over each such pair. These $\Omega(w^2)$ labels must all be unselected. After choosing the pivot, all but one still require elimination. The trailing row length is at least the number of unselected rows, also $\Omega(w^2)$. One pivot therefore costs $\Omega(w^4)$ updates, and there are $\Omega(w^2)$ such pivots. The $N$ pivots on an $N$ by $(N+h)$ matrix give the matching $O(w^6)$ upper bound. Matrix setup by repeated squaring costs at most $O(w^4\log(w+1))$. [pcc:unverified]


## Extension to any fixed order $r\ge3$

Fix the last input of $S_r$ and put $d=r-1$. Keep the same field and curve assumptions. The same proof gives at most $C=2^{r-2}$ choices of the first coordinate above each suffix, so $N\le Cw^{d-1}$. Minimal outside exponents are at most $C$ in the first coordinate and at most $w$ elsewhere. For any fixed first $d-1$ exponents there is at most one corner, so $h\le(C+1)(w+1)^{d-2}$.

For $k$ unrestricted coordinates, one recursive interpolation costs $O_k(w^{k+1})$ with schoolbook arithmetic or $\widetilde O_k(w^k)$ with fast univariate routines. To see this, in each of $w$ levels solve one problem in $k-1$ coordinates and evaluate its coefficients on the suffix box by successive axis transforms. One transform has $w^{k-2}$ lines of length at most $w$ in this box for $k\ge2$. The local univariate interpolations and high-term evaluations at activation are each batched once per suffix. The base case $k=1$ is univariate. At the outermost coordinate there are only $C$ levels and bounded-length lines. This gives the following **full reduced basis** bounds, with $r$ fixed throughout.

$$
O_r(w^{2d-2})\quad\text{schoolbook},\qquad
\widetilde O_r(w^{2d-3})\quad\text{fast univariate}.
$$

These cover reconstruction from the listed roots. Add $O_r(w^d)$ to scan the grid by direct evaluation. For $r=3$ this scan can dominate the fast variant. The bounds hide dependence on $r$, including the size of the fixed summation polynomial.

On the same family, for each choice of $d-2$ trailing coordinates at most four choices of the remaining suffix coordinate need exclusion. The projection misses at most $4w^{d-2}$ tuples. A polynomial whose leading lex term has suffix exponents $a_1,\ldots,a_{d-1}$ each below $w$ is nonzero on at least $\prod_i(w-a_i)$ box tuples. Indeed the leading coefficient in the first variable has the remaining leading exponents, and at each nonzero specialization at most $a_1$ first values are lost. Induct on dimension. For $a_i<\lfloor w/4\rfloor$ this leaves $\Omega_r(w^{d-1})$ occupied tuples even after the exclusions. It also proves these monomials are standard since no relation with such a leading term vanishes on the set. Applying the pivot invariant to $\Omega_r(w^{d-1})$ such columns gives $\Theta_r(w^{3d-3})$ for the natural uncapped dense loop in that same lex order. The Rust companion implements only $d=3$. [pcc:unverified]

## Checks and reproduction

From a full checkout on Linux, run

```sh
research/summation_fiber_lex_20261212/check.sh
```

The command uses Rust 2021, Bash, GNU coreutils, a linker and the [source-pinned helpers](../summation_split_scaling_20261208/extract_helpers.rs). It needs no cached library. The check binary has overflow checks, a 512 MiB address-space limit and a 120 second safety timeout. It calls the existing solver and feeds independently scanned points to the new interpolation. This research module is outside the production crate.

The [test driver](check.rs) checks all 4,096 subsets of a $2\times3\times2$ box over $\mathbb F_5$, nine dense S₄ examples and the 12 prior [fixed S₄ inputs](../summation_split_scaling_20261208/generator.rs). It changes no random streams. The dense domains are constructed by enumeration. The prior fixtures use the existing seed `0x6a09e667f3bcc909 XOR p`. These tests cover equality and refusal behavior and carry no sampling or timing claim.

The [first attempt](first-check.txt) at 27c495f630 halted at the 600-point cap of the reference. At 41d8b7d496 all subsets and 18 S₄ cases within the cap matched the full reference output. With 629, 1,093 and 2,029 points the code checks for the exact refusal, with no comparison claim on those rows. The [separate checker](certificate.rs) uses 128-bit arithmetic and counts monomials outside the returned leading ideal. It checks distinct points, vanishing, monic minimal leaders, sorted irreducible tails and dimension $N$. This suffices by the quotient dimension argument above. An altered coefficient and a deleted basis element failed the check. The driver also reverses the S₄ points and checks the same complete basis. A clean source export reproduced the results. At a4ebff7f792 the [batched schedule](schedule.rs) also matched each nonempty example using direct evaluation. The [final output](checks.txt) includes that check. Suppressing the tail in a scratch copy failed the ragged example. [pcc:unverified]

## Prior work and scope

[Lederer](https://arxiv.org/abs/math/0604133) builds lex bases for finite point ideals by induction and interpolation. [Dahan, ACA 2017, Result 1](https://www.csd.uwo.ca/~mmorenom/HPCA-ACA-2017/Dahan-HPC-ACA.pdf) gives fast constructions for a minimal lex basis and explicitly distinguishes the reduced output. This study specializes finite-point interpolation, accounts for the expanded reduced output and lower-bounds this repository's skipped-row algorithm. It does not establish a new best bound in the literature. The old [operation chart](../summation_split_scaling_20261208/results/chart.pdf) still describes its original two algorithms. This proof and correctness suite leave those data unchanged.

Rebuild the illustrative report with `typst compile --creation-timestamp 0 report.typ report.pdf` in this directory using Typst 0.14.2. The accompanying [diagram](fibers.svg) shows the short-fiber test. No performance benchmark was run.
