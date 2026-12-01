# Higher-genus index calculus: non-branch rational support audit (run 3)

Status: elementary correctness note; no algorithm or performance improvement. Follow-up to merged #6206, #6221 and #6252. Read the main charter and both previous notes. Bounded PR searches for higher-genus, rational support, and Mumford/non-2-torsion identified related investigations but no duplicate of this specific four-genus witness.

## Published scope
- Diem, *Index calculus with double large prime variation for curves of small genus with cyclic class group* (2006), https://arxiv.org/abs/math/0606607 : expected soft-O(q^(2-2/g)) for fixed g >= 2, bounded-degree plane model and cyclic degree-zero class group. The toy witnesses below do not establish these group hypotheses. This is an upper bound, not a concrete estimate or lower bound.
- Falcone and Filippone, *Mumford representation and Riemann-Roch space of a divisor on a hyperelliptic curve* (2024), https://doi.org/10.1007/s12095-024-00713-2 : section 1, Remark 1, establishes the unique reduced representation and polynomial congruence in the odd-degree model. Section 1 also explains the principal vertical divisors used below.
- Recent adjacent preprint: Pizarro-Madariaga and Riquelme, *Factorization patterns and fields of definition of ell-torsion points on the Jacobians of genus 3 hyperelliptic curves*, 2 September 2026, https://arxiv.org/abs/2609.03171 . Abstract and introduction concern Frobenius orbits and point counting, not a new classical index-calculus bound. Preprint results not independently verified; publication status not established. Bounded recent-literature search, not an exhaustive survey.

## Proven: the run-2 obstruction is not confined to 2-torsion

Let C/F3 be the smooth projective curve y^2=f(x), with f monic squarefree of degree 2g+1, g in {2,3,4,5}, and f congruent to 1 modulo u=x^2+1. The unique rational point at infinity is O. Let i^2=-1 in F9. Since u has no F3 root, Frobenius interchanges i and -i. The points (i,1),(-i,1) therefore form one degree-two closed point Q+. They are not hyperelliptic opposites and neither is a branch point. Similarly (i,-1),(-i,-1) form Q-. Both Q+-2O and Q--2O are reduced, with distinct Mumford pairs (u,1) and (u,-1). The polynomial u has simple zeros at these four geometric points and a pole of order four at O. Thus div(u)=Q++Q--4O, making the two classes inverses. Uniqueness of reduced representatives implies the classes are distinct, nonzero and not killed by multiplication by two. It also rules out an alternative reduced representative supported on degree-one places. The same u can therefore encode two distinct inverse classes. This is a statement about representation and validation, not about generic relation frequencies or an attack. It strengthens run 2 by removing the branch-point/order-two restriction, but does not establish prime-order membership.

## Executed exact synthetic validation (F3)

| g | f | gcd(f,f') | f mod u | gcd(f,u) |
|---|---|---|---|---|
|2|x^5-x+1|1|1|1|
|3|x^7+x+1|1|1|1|
|4|x^9-x+1|1|1|1|
|5|x^11+x^2+x-1|1|1|1|

In all four cases u(0),u(1),u(2) modulo 3 are 1,2,2; both signed pairs satisfy the congruence and their v difference modulo u is -1 (nonzero). Retained negative control: x^11+x+1 also has remainder 1 but gcd(f,f')=x-1, so it is excluded as singular. This shows why the squarefree guard cannot be omitted.

Reproduction: executed local Python/SymPy exact arithmetic (Rust compiler unavailable); all assertions passed. No group arithmetic or key computation was performed.

```python
from sympy import Poly, symbols, gcd
x = symbols('x')
P = lambda f: Poly(f, x, modulus=3)
u = P(x*x+1)
v = P(1)
assert [int(u.eval(a)) % 3 for a in range(3)] == [1,2,2]
fs = [x**5-x+1, x**7+x+1, x**9-x+1, x**11+x*x+x-1]
for g, expr in enumerate(fs, 2):
    f = P(expr)
    assert f.degree() == 2*g+1 and gcd(f,f.diff()) == P(1)
    assert (f-v*v).rem(u) == P(0) and (f-(-v)*(-v)).rem(u) == P(0)
    assert gcd(f,u) == P(1) and (v-(-v)).rem(u) != P(0)
    assert u.degree() <= g and v.degree() < u.degree()
f = P(x**11+x+1)
assert f.rem(u) == P(1) and gcd(f,f.diff()) == P(x-1)
```

## Evidence labels and limits
- Proof: inverse classes are distinct and have no split reduced support under the stated hypotheses.
- Exact computational observation: four squarefree toy polynomials and one rejected singular control, as above.
- Negative result: rationality need not imply split reduced support even away from branch points and outside the 2-torsion subgroup.
- Untested: exact orders, odd-order or prime-order subgroup membership, longer non-reduced representations, distribution in generic Jacobians, concrete costs.
- No conjecture or new asymptotic complexity claim. No deployed curve, real key, benchmark or repository CI used. Source inspection covered the Diem abstract, Falcone–Filippone section 1, and recent preprint abstract/introduction, not full independent proof reviews.
