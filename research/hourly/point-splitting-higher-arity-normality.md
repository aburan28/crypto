# Higher-arity summation hypersurfaces: normalization and two-branch obstruction

2026-12-01. Follow-up to merged #6204, #6429 and #6442. Reviewed current charter, full latest two PR notes and prior binary-normality, quotient-count, projective-census and fiber-multiplicity result sections. Bounded default-branch searches for higher arity, two-block, normal crossing and S4 nonnormal, and open point-splitting PR search, did not identify a matching hourly follow-up. No literature-wide priority claim.

## Proven: the normalization need not be the hypersurface

Work geometrically over an algebraically closed field k, with an elliptic curve E and the quotient map x:E -> P1 by negation. Let N_m=ker(sum:E^m -> E), isomorphic to E^(m-1), and H_m the projective summation hypersurface, with its integral scheme structure. Diem Proposition 3.2(a,b) proves that N_m/{±1} -> H_m is finite birational and H_m has multidegree (2^(m-2),...,2^(m-2)). The source quotient is normal: on invariant affine charts the invariant subring of a normal domain under a finite group is integrally closed in its fraction field. Thus this map is the normalization (also in characteristic two). This conclusion follows from the published theorem and the standard normalization criterion, not a new priority claim.

For every m>=4, H_m is not geometrically normal. Partition the m coordinate indices into nonempty blocks I,J of sizes at least two, and consider
    Z = ker(sum_I) x ker(sum_J) inside N_m.
This is irreducible, isomorphic to E^(m-2). On a nonempty open of Z all points are away from E[2] (geometric points), and no signed sum vanishes except those whose signs are constant within each block. Indeed, eliminate the final point in each block by the block's zero-sum condition. Every other sign pattern then induces a nonzero homomorphism from E^(m-2) to E, with at least one coefficient +2 or -2. Multiplication by 2 is a nonzero morphism even in characteristic two, so these finitely many kernels are proper closed subsets. The exclusions of the 2-torsion coordinates are also proper. Therefore the stated open is nonempty and dense.

At any such geometric tuple there are exactly four lifts to N_m with the specified abscissas: the independent signs of the two blocks. Simultaneous negation identifies them in pairs, leaving exactly two distinct geometric points of the normalization above the same H_m point. A normal integral scheme would have its normalization isomorphic to itself; hence H_m is not normal. The image of Z is irreducible of dimension m-2 by finiteness, while H_m has dimension m-1. The nonnormality occurs in codimension one, not merely at isolated torsion points. In particular the earlier S3 isomorphism and surface-specific resolution point counts cannot simply be carried over to S4 or above. No rational point-count discrepancy follows just from the geometric fiber count.

## Proven: local crossing distinction by characteristic

On the open away from all coordinate branch values, the product x^m is a finite etale cover, with coordinatewise sign group. Pulling H_m back along this cover gives the reduced union of the translates of N_m by the sign group: after flat base change its support is that union, and the etale pullback of the reduced scheme is reduced. At a point of the open of Z just described exactly two distinct translated hypersurfaces pass through it (up to global sign). Each is smooth, since its defining signed sum map becomes ordinary addition after a coordinate automorphism.

Use invariant tangent coordinates on E. Their normal covectors are d(sum_I)+d(sum_J) and d(sum_I)-d(sum_J). In odd characteristic they are independent, since both blocks are nonempty and 2 is invertible. Thus on this etale chart the local hypersurface is a union of two transverse smooth divisors, with completed local equation uv=0 in a formal smooth ambient space of dimension m. This is a codimension-one crossing, not the isolated ordinary double point of a surface.

In characteristic two the same two distinct smooth divisors instead have identical tangent hyperplanes. The transverse-crossing assertion is false there. The precise intersection multiplicities and characteristic-two local normal form are not computed here. The nonnormality proof above does not use transversality.

## Executed small synthetic symbolic control (F5)

Reuse the charter's nonsingular teaching model y²=x³+x+1, and its boundary tuple (0,0,2,2). The new check is the ambient S4 singularity and quadratic tangent cone, not the earlier finite-root-loss assertion. P=(0,1), Q=(2,1) are non-2-torsion. Their doubles have distinct abscissas 4 and 2, respectively, so no cross-block signed sum can vanish except the independent cancelling pairs. Exactly two normalization points lie above the tuple.

Form the generic degree-two resultant of S3(u,v,t) and S3(w,z,t) before specialization. The value and all four first derivatives vanish at (0,0,2,2) modulo 5. The Hessian is diag([[1,4],[4,1]],[[4,1],[1,4]]), of rank two. With u,v,w,z now denoting increments, the quadratic tangent form is
    3*((u-v)^2-(w-z)^2)
and factors into two independent linear forms over F5. This agrees with the geometric transverse-crossing proof.

Executed Python / SymPy 1.14.0, four assertion statements passed. Rust was not on PATH; this is a short symbolic reproducibility check, not new production code. Exact replay:

```python
import sympy as s
u,v,w,z,t=s.symbols('u v w z t'); vs=[u,v,w,z]
def S(a,b): return (a-b)**2*t*t-2*((a+b)*(a*b+1)+2)*t+(a*b-1)**2-4*(a+b)
f=s.resultant(S(u,v),S(w,z),t); p=dict(zip(vs,[0,0,2,2]))
assert f.subs(p)%5==0
assert all(s.diff(f,x).subs(p)%5==0 for x in vs)
H=s.hessian(f,vs).subs(p).applyfunc(lambda x:x%5)
assert H==s.Matrix([[1,4,0,0],[4,1,0,0],[0,0,4,1],[0,0,1,4]])
V=s.Matrix(vs); Q=(V.T*H*V)[0]*3
assert s.Poly(Q-3*((u-v)**2-(w-z)**2),*vs,modulus=5).is_zero
print('4 assertion statements passed; Hessian:',H)
```

## Literature and limitations

- Claus Diem, *On the discrete logarithm problem in elliptic curves*, Compositio Math. 147 (2011), pp. 75–104, https://doi.org/10.1112/S0010437X10005075. Original publisher PDF pages 86–87 visually inspected; Proposition 3.2 supplies the finite birational map and multidegree in all characteristics. The two-block obstruction and tangent argument above are elementary consequences, not claims of priority.
- Igor Semaev, *Summation polynomials and the discrete logarithm problem on elliptic curves*, https://eprint.iacr.org/2004/031 ; author-posted original text https://www.researchgate.net/publication/2869464_Summation_Polynomials_and_the_Discrete_Logarithm_Problem_on_Elliptic_Curves , Section 2 / Theorem 1 checked (affine algebraic-closure identity, generic recursive resultant, irreducibility).
- Koray Karabina, *Point Decomposition Problem in Binary Elliptic Curves*, https://arxiv.org/abs/1504.02347 (author abstract checked; auxiliary-variable degree/variable-count tradeoff is distinct from normalization).
- Stacks Project, normalization of varieties, https://stacks.math.columbia.edu/tag/0BXQ (reference for the standard normalization setting).

Bounded literature searches did not establish a recent result changing this geometric conclusion. This is a mathematical correctness boundary, not a new algorithm, complexity bound or indication of restricted relation-generation success. Full singular-locus classification, characteristic-two intersection multiplicity, arithmetic normalization-fiber census and independent replication are untested. No deployed curves, real keys, solver modifications, repository CI or automatic merge.
