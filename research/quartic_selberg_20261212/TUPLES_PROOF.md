# A sum over overlapping prime bands

Let $H=\log p$, $\theta_*=1/22$, $\alpha=6\theta_*/5$ and $p^{-\alpha}\le\tau\le1$. Write
$$
 Y=p^{\theta_*}\tau^{8/11},
 \qquad p^{7\theta_*/55}\le Y\le p^{\theta_*}.
$$
Use eligible primes $\ell\equiv1\bmod4$ after the fixed bounded rotation deletions. On a curve let $X_\ell$ count Frobenius-invariant lines on its six-dimensional $\ell$-torsion. Under independent uniform multiplier-$p$ cosets at the different primes, the first moment of $X_\ell$ is one and its second moment is three, as justified in [the moment argument](MOMENTS.md).

We construct a nonnegative function $\mathcal A$ of these line counts and a number $R_0\asymp Y/H$ such that
$$
 \mathcal A\gg R_0^2 \text{ on missed separable sextics},\qquad
 \mathbf E_{\rm coset}\mathcal A\ll R_0.
$$
Moreover $\mathcal A$ expands into $O(R_0^2)$ signed permutation characters counted with multiplicities, each of degree $O(Y^{10})$. The implied constants are independent of $p,\tau$. [pcc:unverified]

## 1. Choice of bins

For the longer test take one bin $[Y/2,Y]$ and one singleton tuple. For the shorter test use disjoint bins $(2^{j-1},2^j]$ and the following five-element tuples of bin indices. Put $J_0=\lfloor\log_2 Y\rfloor$. Choose $j_1,\ldots,j_4$ independently within $0.001J_0$ of
$$
 (0.188,\ 0.194,\ 0.200,\ 0.206)J_0
$$
respectively, and set $j_5=J_0-\sum_{i=1}^4 j_i$. Then $0.208J_0\le j_5\le0.216J_0$, while $j_4\le0.207J_0$. Every tuple has strictly increasing indices. Each prime lies above $Y^{0.18}$ for large $p$, and at most $Y^{0.216}\le p^{0.216/22}<p^{1/100}$. Thus a failure with no hit in the short list misses all these bins. Both constructions have a uniform positive lower power of $p$ for every chosen prime, and the product of the bin upper endpoints in each tuple is at most $Y$.

Write $m_b$ for the size of bin $b$ after restricting the primes. The fixed-progression prime theorem gives $m_b\asymp2^b/H$ in the five-bin case, uniformly even after deletions. There are $\asymp H^4$ tuples, each accounting for $\asymp Y/H^5$ choices. Consequently
$$
 R_0=\sum_{T}\prod_{b\in T}m_b\asymp Y/H
$$
in both constructions. A single fixed five-bin tuple would lose four powers of $H$ here.

## 2. Correcting the centered product

Set
$$
 S_b=\sum_{\ell\in b}(1-X_\ell),\qquad
 V_b=\sum_{\ell\in b}X_\ell^2,\qquad
 Z_b=\sum_{\ell\in b}X_\ell.
$$
For each subset $I$ of some tuple, including the empty set, define
$$
 R_I=\sum_{T\supseteq I}\ \prod_{b\in T\setminus I} S_b,
 \qquad
 \mathcal A=\sum_I R_I^2\prod_{b\in I}V_b .
$$
In particular the tuples are summed **before** squaring.

Suppose $F$ is separable over $\mathbf Q$ and has no hit in the tested list. Every selected prime with $X_\ell>0$ divides its discriminant. Indeed away from the discriminant an invariant line gives a simple eigenvalue. A self-paired eigenvalue would have even multiplicity since the generalized eigenspace is symplectic. The discriminant is $O(p^{15})$ by the Weil bound. Thus at most a fixed $C$ selected primes can have positive counts, by their uniform lower power of $p$.

The following identity restores the full size even when a few eigenspaces are very large.
$$
 R_0=\sum_T\prod_{b\in T}(S_b+Z_b)
 =\sum_I R_I\prod_{b\in I}Z_b .
$$
Here $R_0$ denotes the deterministic size, while $R_{\varnothing}$ uses the centered sums. At most $2^C$ terms on the right are nonzero. For them $Z_b^2\le C V_b$. Cauchy yields $R_0^2\le2^C\max(1,C)^5\mathcal A$. This uses only a bound on the number of primes, with no bound on their individual line counts.

## 3. Mean and degree

In the coset model different bins are independent. Their means are $\mathbf E S_b=0$, $\mathbf E S_b^2=2m_b$ and $\mathbf E V_b=3m_b$. In $R_I^2$ two different tuples containing $I$ always have a bin outside $I$ appearing just once, which kills that main term. Thus for tuple size $k=1$ or $5$,
$$
 \mathbf E_{\rm coset}\mathcal A
 =\sum_T\sum_{I\subseteq T}3^{|I|}2^{k-|I|}\prod_{b\in T}m_b
 =5^k R_0.
$$
No stochastic independence of the actual curves is used.

For the trace error expand in ordered tuple pairs $T,T'$. There are at most $2^k$ choices of $I\subseteq T\cap T'$. For each one the number of choices of primes is at most $(\prod_{b\in T}m_b)(\prod_{b\in T'}m_b)$, since a corrected bin uses a single prime twice. Expanding each $1-X_\ell$ gives at most $2^{2k}$ terms. Each monomial is the character of a tensor product of line permutation representations, with no more than two copies at any prime. Its dimension is bounded by a constant times the fifth power of the product of the two tuple upper products, hence $O(Y^{10})$. This proves the asserted error budget.

The [finite tuple checks](tuples.txt) use synthetic variables with second moment two in place of three. Their numerical means therefore differ from the symplectic means above.
