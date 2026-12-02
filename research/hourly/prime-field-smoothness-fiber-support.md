# Prime-field smoothness: base polynomial versus geometric fiber support

Run 2; follow-up to merged #6207 and #6225. Status: elementary algebraic proof and exact toy validation, not a new cryptanalytic algorithm.

## Prior work and scope

Read the charter and Run 1's [representation audit](prime-field-smoothness-invariance.md) on main. Run 1 established coordinate model dependence and distinguished integer, polynomial and divisor smoothness. The present note addresses a distinct issue: a polynomial that splits on the base line need not pull back to a divisor supported on rational points of the curve. A bounded PR-title search for smoothness and divisor smoothness found no matching fiber-support audit; this is not an exhaustive repository search.

## Proven: splitting on the base is not splitting on the curve

Let E be a nonsingular short Weierstrass curve y^2=f(x) over F_p, p>3, with its rational identity O. For a in F_p, the polynomial x-a is always degree-one smooth on the affine base line. The coordinate algebra of its fiber on E is F_p[y]/(y^2-f(a)).

* If f(a) is a nonzero square, the fiber consists of two distinct degree-one closed points.
* If f(a) is a nonsquare, the quadratic is irreducible and the fiber is a single degree-two closed point.
* If f(a)=0, the fiber is one degree-one point of multiplicity two. Squarefreeness of f ensures that the curve is smooth at this point.

These cases follow from factorization of the quadratic over F_p and the fiber coordinate algebra. In the nonsquare case, the degree-two point is a Frobenius orbit of two conjugate geometric points, not two rational points.

Moreover, the fiber divisor is the zero divisor of the function x-a, which has a pole of order two at O (the standard Weierstrass local parameter x/y gives ord_O(x)=-2). Thus the fiber divisor minus 2O is principal and represents the zero class in Pic^0(E), in all three cases. In particular, even a split fiber by itself is not a certificate of a nonzero class. These statements concern this specific family of functions, not all functions or all smoothness predicates.

## Executed synthetic check

For E: y^2=x^3+x over F_7, nonsingularity follows from 4 != 0 mod 7. Exact Python enumeration of all seven possible a and seven possible y gave:

| a | f(a) mod 7 | rational y roots | fiber |
|---|---|---|---|
| 0 | 0 | 0 | ramified |
| 1 | 2 | 3,4 | split |
| 2 | 3 | none | inert |
| 3 | 2 | 3,4 | split |
| 4 | 5 | none | inert |
| 5 | 4 | 2,5 | split |
| 6 | 5 | none | inert |

Reproduction (Python 3, standard library):
```python
p=7
assert 4%p
for a in range(p):
    r=(a**3+a)%p
    roots=[y for y in range(p) if y*y%p==r]
    print(a,r,roots)
```
All seven base polynomials are linear; three fibers are split, one ramified, and three inert. These are exact counts for one toy curve, not statistical estimates or cryptographic performance measures. The algebraic proof, rather than a software divisor implementation, establishes the multiplicities and class identity.

## Literature and limitations

* P. Gaudry, *An Algorithm for Solving the Discrete Log Problem on Hyperelliptic Curves*, EUROCRYPT 2000, https://doi.org/10.1007/3-540-45539-6_2 . The published paper's section 2.2 defines smoothness in terms of divisor support; its later polynomial discussion assumes a valid divisor representation. Relevant passages inspected via https://scispace.com/papers/an-algorithm-for-solving-the-discrete-log-problem-on-3dof9vd72e . The present counterexample concerns an arbitrary base polynomial, not a valid Mumford representation, so it does not contradict Gaudry's framework.
* A. Enge, P. Gaudry and E. Thomé, *An L(1/3) Discrete Logarithm Algorithm for Low Degree Curves*, https://arxiv.org/abs/0905.2177 . The author abstract explicitly restricts the asymptotic claim to families with degrees low relative to genus and controls field growth; it uses heuristic assumptions. It does not establish a corresponding prime-field genus-one result.

Negative result: base polynomial smoothness alone does not certify rational divisor support or a nonzero divisor class. No general impossibility claim, conjecture of speedup, deployed curve, or real key is involved. Rust compiler unavailable in the local environment; Python arithmetic check executed. No CI or benchmark executed. Literature review limited to indexed paper passages and author abstract.
