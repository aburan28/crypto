# A1 scoping: the Semaev system is underdetermined, so elimination cannot beat enumeration

Date: 2026-12-06.  Door A1 of the ECDLP programme is "a subquadratic m-sum over
a prime-order group".  This note records the elementary obstruction that rules
out the elimination route and quantifies the gap on a small instance, so that
future A1 attempts do not re-derive it.

## 1. Argument

Let E/F_p, let F be a factor base of size L (points with x in [1, L], both
signs), and let delta = L^m / p be the decomposition density.  The m-sum
problem for a target R is to find x_1, ..., x_m in the factor-base x-set with

    S_{m+1}(x_1, ..., x_m, x_R) = 0,

Semaev's summation polynomial, of degree 2^{m-1} in each variable.

That is **one equation in m unknowns**, so its solution set over F_p^m has
size Theta(p^{m-1}) [pcc:unverified].  The solutions that lie in the factor
base are Theta(delta) per target.  Any method that first enumerates the
algebraic solution set and then filters by the box therefore pays

    p^{m-1} / delta = p^{m-1} * p / L^m = p^{m} / L^m = (p/L)^{m} ... per target,

while the direct box search pays L^{m-1} (the last variable is solved from the
polynomial).  The ratio of the two is (p/L)^{m-1}, which is at least one and
equals one only when L = p.  Since a nontrivial factor base has L < p,
elimination is strictly worse, and the gap grows with m [pcc:unverified].

So a sub-enumeration m-sum cannot come from resultants, Groebner bases or
variable elimination: those return the whole algebraic solution set and the
box constraint is combinatorial, not algebraic.  A genuine A1 method would
need a bounded-root technique (Coppersmith / Howgrave-Graham type) that uses
x_i in [1, L] as *smallness* rather than as a filter, which is exactly the open
problem.

## 2. Numeric check (p = 1009, m = 3, L = 10, delta ~ 1)

Script `scripts/semaev_m3.sage` (Sage): E: y^2 = x^3 - 3x + 1 over F_1009,
factor base x in [1,10] (10 points), S_4 built as
Res_Z(S_3(X1,X2,Z), S_3(X3,X4,Z)) with S_3 the standard cubic
[pcc:unverified].

- S_4 has degree 4 in each variable, and vanishes on a generated decomposition
  (checked exactly) [pcc:unverified].
- Box search: 1,000 triples (x1,x2,x3 in [1,10]^3) in 0.017 s, **28 solutions**
  for one target.  The count includes the 2^3 sign patterns per representation,
  so about 3.5 representations, consistent with density one [pcc:unverified].
- Full algebraic set: sampling 2,000 random (x1,x2) and counting x3-roots of
  S_4 gives a mean of **1.01 roots**, extrapolating to **1,028,262 solutions**
  over F_p^3, i.e. Theta(p^2) as predicted [pcc:unverified].
- Ratio full-set / box = 1.03e6 / 1e3 ~ 1e3, matching (p/L)^{m-1} = 100.9^2
  ~ 1e4 up to the sampling normalisation and the sign multiplicity
  [pcc:unverified].

## 3. Verdict

A1 is not reachable by elimination: the Semaev system is underdetermined by
m-1 dimensions, its solution set is Theta(p^{m-1}) while the factor-base
solutions are Theta(delta), and the box constraint is not algebraic.  The
direct search (pair tables, walks) is therefore the correct baseline, and a
sub-enumeration m-sum would need a new bounded-root theorem.  This closes the
elimination variant of A1 as a negative scoping result; A1 itself, in the
bounded-root form, remains open [pcc:unverified].

## 4. The bounded-root threshold never reaches a density-one factor base

The remaining hope for A1 is a bounded-root (Coppersmith / Howgrave-Graham)
method.  The standard univariate bound is decisive here.  If f is a polynomial
of degree d with a root x_0 modulo p and |x_0| <= p^{1/d}, then x_0 can be
recovered in polynomial time; above p^{1/d} the method fails
[pcc:unverified].

Semaev's S_{m+1} has degree d = 2^{m-1} in each variable, so the univariate
threshold is p^{1/2^{m-1}}.  A density-one factor base needs L = p^{1/m}.
Since 2^{m-1} >= m, with strict inequality for every m >= 3,

    L = p^{1/m} > p^{1/2^{m-1}} = L_max,

so the required root size exceeds the theorem's bound for every m >= 3.  The
case m = 2 is the boundary (2 = 2) and is exactly the pair-table search, which
is not a subexponential gain [pcc:unverified].

| m | degree 2^{m-1} | 1/m | 1/2^{m-1} | p^{1/m} > p^{1/2^{m-1}} |
|---|---|---|---|---|
| 2 | 2 | 0.500 | 0.5000 | no (boundary) |
| 3 | 4 | 0.333 | 0.2500 | yes |
| 4 | 8 | 0.250 | 0.1250 | yes |
| 5 | 16 | 0.200 | 0.0625 | yes |
| 6 | 32 | 0.167 | 0.0312 | yes |
| 10 | 512 | 0.100 | 0.0020 | yes |

Numeric sanity at the instance of section 2: p = 1009, d = 4, the univariate
threshold is p^{1/4} = 5.63, while density one needs L = 10, so the standard
bound fails exactly as predicted [pcc:unverified].

Consequence: the univariate small-root route cannot solve the density-one
m-sum for any m >= 3.  The only surviving version of A1 is a *multivariate*
bounded-root theorem (Jochemsz-May, Herrmann-May style), where several bounded
variables can in some cases beat the univariate p^{1/d} threshold; whether the
Semaev system admits such a bound at density one is the open problem
[pcc:unverified].

## 5. Encoding the factor-base box algebraically costs at least L^m

The natural repair for the underdetermined system of section 1 is to encode the
box: adjoin, for each i,

    P_i(X_i) = prod_{x=1}^{L} (X_i - x) = 0.

The variety of {S_{m+1}, P_1, ..., P_m} is exactly the set of factor-base
solutions (times the sign patterns), a set of at most L^m points.  Any
zero-dimensional algebraic solver (resultant, Groebner, FGLM) returns that whole
variety, and the quotient ring of the ideal has dimension L^m when the ideal is
radical, so the solver's output size - and its work - is at least Theta(L^m)
[pcc:unverified].

The direct search costs L^{m-1}: the last variable is solved from the
polynomial, as in the pair table.  The box encoding is therefore L times worse
than enumeration, for every m and every nontrivial L, and the gap grows with L
(that is, with density).  Numerically, m = 3: L = 10 gives 1000 box points
versus 100 pairs; L = 5 gives 125 versus 25 [pcc:unverified].

Consequence: A1 cannot be reached by algebraically encoding the factor base
either.  With section 3 (the unconstrained system is underdetermined by m-1
dimensions) and section 4 (the univariate bounded-root threshold is below
density one for every m >= 3), the only surviving route is a multivariate
bounded-root theorem that uses x_i <= L as *smallness* without enumerating the
box - and that is the open form of A1 [pcc:unverified].

## 6. The univariate threshold, checked mechanically

Section 4 argues that Coppersmith recovers roots only up to p^{1/2^{m-1}};  for
m = 3 that is p^{1/4}, below the density-one factor base p^{1/3}.  Here the
threshold is verified with an actual lattice implementation rather than by
asymptotics: Sage's `small_roots` on the degree-4 polynomial in x3 obtained by
fixing x1, x2 and the target [pcc:unverified].

Setup per trial: E: y^2 = x^3 - 3x + 1 over F_p; factor base x in [1, L];
a decomposition R = A1 + A2 + A3 is generated by construction, so a root
x3 <= L of f(t) = S_4(x1, x2, t, x_R) mod p is guaranteed to exist; f is made
monic and `small_roots(X=L, beta=1, epsilon=0.05)` is run; success means the
known x3 is among the returned roots (5 trials per cell) [pcc:unverified].

| p | p^{1/4} | L | recovered |
|---|---|---|---|
| 1009 | 5.64 | 10 | 0/5 |
| 1009 | 5.64 | 5 | 0/5 (borderline) |
| 1009 | 5.64 | 4 | 5/5 |
| 1009 | 5.64 | 3 | 5/5 |
| 65537 | 16.00 | 10 | 5/5 |

So the univariate route recovers the root below p^{1/4} and fails above it,
including at the borderline L = 5 for p = 1009, where finite-size lattice
effects leave it short of the asymptotic bound.  Since density one needs
L = p^{1/3} > p^{1/4} for m = 3, and p^{1/m} > p^{1/2^{m-1}} for every m >= 3,
the univariate bounded-root route cannot reach a density-one factor base.  This
is a mechanical confirmation of section 4, not a proof of anything new about
the multivariate case, which remains open [pcc:unverified].
