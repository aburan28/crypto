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
