# Prime-field smoothness: representation versus divisor support

Run 1; follow-up to #6207 (merged). Status: elementary proof and synthetic validation, not an algorithmic advance.

## Prior work reviewed

The charter on main contains no previous run results. Related repository notes: [Q3 integer structure](../fp_ic_p25_20261129/goal_engine/Q3-integer-structure.md) and [integer-lift result](../lead_sweep_20261110/LEAD-ICP-char0-lifting-xedni-smoothness/RESULT.md) already discuss coordinate lifting and report negative statistical findings. Those measurements are not independently replayed here. This note instead gives an exact representation-dependence counterexample and clarifies three distinct meanings of smoothness.

## Definitions and barrier

* Integer B-smoothness: every prime factor of a positive integer is at most B. A least nonnegative coordinate representative is an integer label, not an additive elliptic-group factorization.
* Polynomial d-smoothness: all irreducible factors of a polynomial over a specified finite field have degree at most d. For a rational coordinate a, T-a is already linear; this test alone does not distinguish rational elliptic points.
* Divisor d-smoothness: the closed points supporting the divisor have degrees at most d. Gaudry (2000, section 2.2) uses this notion for hyperelliptic Jacobians, where the factorization of the polynomial u in a valid Mumford representation corresponds to divisor support. Validity of that representation matters. For an elliptic curve with rational identity O, every class represented by P-O for P rational is already supported on degree-one points. Thus degree-one support of these representatives by itself supplies no reduction to a smaller factor base.

## Proven: integer coordinate smoothness is not intrinsic to a rational point

For p > 3, the change (x,y) -> (u^2 x,u^3 y), u nonzero in F_p, maps y^2=x^3+a*x+b to y^2=x^3+(u^4*a)*x+u^6*b. It extends to an isomorphism preserving O: substitution establishes the equation, and scaling by the inverse of u provides the inverse.

For p=11, a=1, b=7, u=2, the new coefficients are 5 and 8. Both curves are nonsingular because 4a^3+27b^2 is nonzero modulo 11, and the expression scales by u^12. The point (5,4) maps to (9,10). Indeed 4^2=5^3+5+7 mod 11 and 10^2=9^3+5*9+8 mod 11. The canonical integer x-label 5 is not 3-smooth; its image 9 is 3-smooth. This disproves invariance under rational changes of model. It does not prove that coordinate-dependent methods can never be useful.

## Synthetic validation (executed)

Exact Python arithmetic enumerated all 121 affine coordinate pairs on each curve, checked nonsingularity, both witness points, and equality of the image point set with the second curve's point set. Both curves have 14 affine points (15 including O); all assertions passed. Reproduce with Python 3:

```python
p=11; a=1; b=7; u=2
A=a*u**4%p; B=b*u**6%p
P=(5,4); Q=(P[0]*u**2%p,P[1]*u**3%p)
def pts(a,b):
    return {(x,y) for x in range(p) for y in range(p)
            if (y*y-x**3-a*x-b)%p==0}
assert (4*a**3+27*b*b)%p and (4*A**3+27*B*B)%p
assert P in pts(a,b) and Q in pts(A,B)
assert {(x*u**2%p,y*u**3%p) for x,y in pts(a,b)}==pts(A,B)
assert P[0]==5 and Q[0]==9
print(A,B,P,Q,len(pts(a,b)),len(pts(A,B)))
```

No Rust implementation or CI run; no deployed curves or keys; no performance or asymptotic claim. This is an elementary negative result, not a novel theorem in the literature.

## Original literature

* I. Semaev, *Summation polynomials and the discrete logarithm problem on elliptic curves* (2004), https://eprint.iacr.org/2004/031 . The author's abstract explicitly conditions the proposed speedup on efficient bounded modular polynomial solving.
* M. J. Jacobson et al., *Analysis of the Xedni Calculus Attack* (2000), https://doi.org/10.1023/A%3A1008312401197 . The publisher abstract reports a negative asymptotic result for the lifting construction studied, not a universal impossibility theorem for all integer methods.
* P. Gaudry, *An Algorithm for Solving the Discrete Log Problem on Hyperelliptic Curves* (2000), https://doi.org/10.1007/3-540-45539-6_2 . Definition 3 and Proposition 2 in the indexed paper text motivate the divisor-versus-polynomial distinction. Publisher DOI fetch failed; paper text was available through a third-party index, so no full proof review is claimed.

Conclusion: the three predicates refer to different algebraic objects; neither a smooth coordinate nor a linear coordinate polynomial automatically supplies a useful elliptic group relation. No conjecture of general impossibility is made.
