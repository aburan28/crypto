# An output-sensitive variant for sparse projections

This is a theoretical corollary for **listed points** over prime fields. It separates the number of solutions from the width of the original domains. The [Rust code](fiber.rs) uses the simpler arithmetic algorithm. [pcc:unverified]

**Claim.** For a fixed number of variables, from $N$ distinct points of $\mathbb F_p^d$ and with $h$ minimal monomials outside the lex staircase, the [descending construction](README.md) can be scheduled in
$$
(h+1) N^{1+o(1)}\operatorname{poly}(\log p)
$$
bit operations for $N\to\infty$. For split S₄ the bound $h\le5+\sqrt{8N}$ gives $N^{3/2+o(1)}\operatorname{poly}(\log p)$. This includes expanded coefficients but excludes finding the points. It is an upper bound in a different cost model from the Rust arithmetic comparison. It may be impractical.

## The dependency that permits batching

Let a call have $n$ input points. Use the notation $u,s,U_s,m_s,P_j$ of the main derivation. Associate every group to its activation index $a_s=m_s-1$. At activation the algorithm needs exactly the contributions from coefficients $F_j$ with $j>a_s$, at its own points. Once computed, its univariate polynomial $L_s$ supplies a coefficient to every level $j\le a_s$.

Replace the loop over decreasing indices by the following recursion. Initially each data value is its own residual. Lists of groups, points and samples are indexed by activation and level beforehand. Their total sizes are linear since $\sum_j |P_j|=n$.

```text
solve(lo, hi)                                    # [lo, hi)
    if hi = lo + 1
        interpolate the residual of each group with a_s = lo in u
        solve recursively in one fewer coordinate for F_lo on P_lo
        return
    mid = floor((lo + hi)/2)
    solve(mid, hi)
    G = sum over mid <= j < hi of u^(j-mid) F_j(s)
    batch evaluate G at the points with lo <= a_s < mid
    subtract u^mid G there from the residuals
    solve(lo, mid)
```

Call this on $[0,\max_s m_s)$. At entry to an interval, the groups activating inside it have already subtracted the terms of index at least its upper endpoint. The high call preserves this invariant. The intervening evaluation establishes it for the low call. Equivalently, for each pair $j>a_s$ the subtraction occurs at the unique split separating those indices. Higher groups have saved their $L_s$ before any lower call needs them. Thus the schedule computes precisely the same interpolant, including when a coordinate is zero.

## Bounding a batch without paying for an enclosing cube

Write $B=\sum_{\mathrm{mid}\le j<\mathrm{hi}}|P_j|$ and let $T$ be the number of target points. Retain zero coefficients. After shifting the first exponent by $\mathrm{mid}$, the support slots of $G$ form a divisor-closed set of size $B$ since the suffix staircases are nested.

Partition each exponent range into $\{0\},[1,2),[2,4),[4,8),\ldots$. There are $O_d(\log^d(2B))$ product boxes. For a nonempty box containing a slot $b$, its volume is at most $\prod_i(b_i+1)\le B$ by divisor closure. Skip empty boxes. Factor out the lower corner monomial and fill unused entries inside each box with zeros. The volume bound holds even if one side is long and another has length one.

Use [Bhargava, Ghosh, Guo, Kumar and Umans, Theorem 1.1](https://arxiv.org/pdf/2205.00342#page=4). It evaluates a polynomial of individual degree below $D$ in $m$ variables at $T$ points over a finite field in $(D^m+T)^{1+o(1)}\operatorname{poly}(m,D,\log p)$ time, for sufficiently large $D$. To avoid the polynomial dependence on the largest side, take $D=\lceil\log_2(n+2)\rceil$. For a side of length $L_i$ encode exponents by $\lceil\log_D L_i\rceil$ base-$D$ digits. Substitute variables for $X_i,X_i^D,X_i^{D^2},\ldots$ and evaluate them at the corresponding powers of each coordinate. Constant boxes need no oracle. Then
$$
m=O_d(1+\log n/\log D),\qquad D^m\le D^d\prod_i L_i\le D^d B.
$$
Thus each batch costs $(B+T)n^{o(1)}\operatorname{poly}(\log p)$ including padding, computing powers, restoring lower corner factors and adding the box answers. Skip batches with no targets. All polylogarithmic factors in $n$ are absorbed here. This use of a bit algorithm makes no assumption that it is a field-operation circuit.

At a fixed depth of the interval tree the high blocks are disjoint, so $\sum B\le n$. The target sets are also disjoint, so $\sum T\le n$. There are logarithmically many depths. Local lines have total length $n$, and fast univariate interpolation costs quasi-linear time in that length up to polynomial factors in $\log p$. For example, one can use product trees and multiply polynomials by packing integer coefficients in blocks wide enough to avoid carries, then reducing modulo $p$. The lower-dimensional calls on the $P_j$ also have total input size $n$. Inducting over the fixed dimension gives $n^{1+o(1)}\operatorname{poly}(\log p)$ per interpolated function.

Finally use one zero-valued call for the staircase. Test its immediate border in $O_d(N\log(2N))$ ordered-set operations. Evaluate each of the $h$ leading monomials by repeated squaring at the given points and apply the interpolation result. This proves the claimed bound. The [Rust companion](schedule.rs) checks the interval schedule with direct evaluation on each nonempty test case. The fast multipoint kernel and its bit bound are theoretical. No claim of priority is made. [pcc:unverified]
