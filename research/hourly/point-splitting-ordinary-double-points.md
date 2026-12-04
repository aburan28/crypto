# Point splitting: ordinary double points of the affine S3 surface

Date: 2026-11-30. Charter: [point-splitting.md](point-splitting.md). Follow-up to merged PRs #6204, #6210, #6243, #6267, #6295, #6320. Read the current charter, the earlier PR diffs and the merged [singular-locus note](point-splitting-affine-singularity.md). A bounded related-PR search for summation and Hessian returned #5260 (coordinate model comparison), not this statement; the related open-PR search returned no matches. This does not establish novelty.

## Proven statement (elementary local geometry)

For the standard normalization of the third summation polynomial S over a field of characteristic other than 2 or 3, with f(X)=X^3+AX+B squarefree, all six geometric affine singularities classified in #6320 are ordinary double points. More precisely, the determinant of the three-variable Hessian of S at each such point is

    det Hess(S) = -32 disc(f) = 32(4A^3+27B^2).

This formula depends on the normalization of S and the chosen coordinates. Nondegeneracy of the quadratic tangent cone does not depend on those choices. Here disc(f) is the monic cubic discriminant, not the Weierstrass discriminant.

Proof. Write S=a*t^2+b*t+c with a=(u-v)^2 and use the discriminant identity b^2-4ac=16 f(u)f(v) derived in #6320 from Semaev's formula. At any of the six singularities, u=r and v=s are distinct roots of f, a0=(r-s)^2 is nonzero, and h=2at+b vanishes. The functions U=u-r, V=v-s, h are local coordinates in the ambient space because the Jacobian of this coordinate change has determinant 2a0. The identity

    4aS=h^2-16 f(u)f(v)

has homogeneous quadratic part in those coordinates

    h^2-16 f'(r)f'(s) U V.

The Hessian of that quadratic form has determinant -512 [f'(r)f'(s)]^2, nonzero because the roots are simple and characteristic is not 2. Thus the tangent cone is a nondegenerate quadric and the surface has multiplicity exactly two there (ordinary double point). Since S and its first derivatives vanish at the point, the Hessian transforms without extra lower-derivative terms. Multiplication by 4a scales the Hessian at the point by 4a0, and the coordinate change contributes the square of its Jacobian determinant. Consequently

    det Hess(S) = (2a0)^2 * (-512 [f'(r)f'(s)]^2) / (4a0)^3
                = -32 [f'(r)f'(s)]^2 / a0
                = -32 disc(f).

For the final equality let the third root be w; the ratio is (r-s)^2(r-w)^2(s-w)^2, exactly the monic cubic discriminant.

**Negative result:** the vanishing first derivatives at these affine singularities do not imply a degenerate quadratic tangent cone or multiplicity greater than two. In particular, counting affine singularities alone is not a certificate of more severe local degeneracy. This is a statement about the hypersurface, not a multiequation system.

**Further proven check:** at a rational singular point over F_p the projectivized tangent cone has exactly p+1 rational directions. In the coordinates above write its equation as h^2=C U V with C nonzero. The chart U=1 has p points (each h uniquely determines V), and U=0 gives exactly [0:1:0] in the coordinate order U,V,h. The coordinate change is defined over the base field.

## Executed small synthetic validation

Python with SymPy 1.14.0 was used; rustc was not found on PATH. No new standalone implementation is added. This snippet independently differentiates the published expression, checks the symbolic determinant under the root parametrization, and enumerates projective tangent directions directly in the original coordinates, without using the local-coordinate proof. It is limited to coefficient models over F5, F7 and F11.

```python
from itertools import product, permutations
import sympy as s
u,v,t,A,B,r,w=s.symbols('u v t A B r w')
S=(u-v)**2*t*t-2*((u+v)*(u*v+A)+2*B)*t+(u*v-A)**2-4*B*(u+v)
H=s.hessian(S,(u,v,t))
sub={u:r,v:w,t:-r-w,A:-(r*r+r*w+w*w),B:r*w*(r+w)}
assert s.expand((H.det()+32*(-4*A**3-27*B**2)).subs(sub, simultaneous=True))==0
hfun=s.lambdify((u,v,t,A,B),H.tolist(),'math')
for p in (5,7,11):
    models=split=nodes=dirs=0
    for a,b in product(range(p),repeat=2):
        d=-4*a**3-27*b*b
        if d%p==0: continue
        models+=1
        roots=[x for x in range(p) if (x**3+a*x+b)%p==0]
        if len(roots)!=3: continue
        split+=1
        for x,y,z in permutations(roots):
            M=hfun(x,y,z,a,b)
            assert int(s.Matrix(M).det())%p==(-32*d)%p!=0
            directions=[(1,j,k) for j,k in product(range(p),repeat=2)]+[(0,1,k) for k in range(p)]+[(0,0,1)]
            n=sum(sum(q[i]*M[i][j]*q[j] for i,j in product(range(3),repeat=2))%p==0 for q in directions)
            assert n==p+1
            nodes+=1; dirs+=len(directions)
    print(p,models,split,nodes,dirs)
print('SymPy',s.__version__)
```

Exact observed output (exit zero):

```text
5 20 2 12 372
7 42 5 30 1710
11 110 15 90 11970
SymPy 1.14.0
```

All 132 Hessian determinant assertions and all 132 tangent-direction count assertions passed. 14,052 candidate projective directions were evaluated. The 172 nonsingular coefficient models are not distinct isomorphism classes. The symbolic check also passed; it substitutes the three roots r,w,-r-w and the corresponding cubic coefficients. The census uses the earlier singular-locus classification, rather than rerunning the exhaustive search for all singularities. No extension-field point enumeration was executed; the geometric statement follows from the proof.

## Literature and limits

- Igor Semaev, *Summation polynomials and the discrete logarithm problem on elliptic curves* (2004), https://eprint.iacr.org/2004/031 ; author-posted full text https://www.researchgate.net/publication/2869464_Summation_Polynomials_and_the_Discrete_Logarithm_Problem_on_Elliptic_Curves (Section 2, Theorem 1: checked standard S3 normalization, algebraic-closure convention and recursive resultant formulation).
- Igor Semaev, *New algorithm for the discrete logarithm problem on elliptic curves* (2015), https://arxiv.org/abs/1504.01175 (original abstract checked; the complexity analysis is heuristic and concerns different systems).
- Stavros Kousidis and Andreas Wiemers, *On the first fall degree of summation polynomials* (2019), https://arxiv.org/abs/1906.05594 (original abstract checked; first-fall degree bounds for Weil-descent systems are not statements about the local Hessian of this affine hypersurface).

The determinant and tangent-cone proof here are independent elementary derivations from the published expression; no novelty or priority claim is made. No conjectures are advanced. Characteristic two, projective boundary, higher arities, and solving-degree implications are untested. No repository CI, solver benchmarks, deployed curves, real keys, or cryptanalytic performance results are involved.


## Follow-up: boundary singularities in the (2,2,2) compactification

Date: 2026-11-30. Prior charter #6204 and affine Hessian follow-up #6339 were confirmed merged. Reviewed the main-branch charter and the four separate prior notes (symmetric rationality, fiber multiplicity, affine singularities, ordinary double points). Bounded PR searches for summation/boundary/singular and open point splitting/boundary returned no matching classification; this is not an exhaustive search. The shared research-KB connector was not exposed in this session. No novelty claim.

**Proven statement.** In characteristic other than 2 or 3, let f(X)=X^3+AX+B be squarefree. Take the multihomogenization of the standard S3 to degree two in each of three projective-line factors. Its geometric singular locus consists of precisely 16 ordinary double points: the six previously classified affine points, nine permutations of (r,r,infinity) for the three roots r of f, and (infinity,infinity,infinity). Exactly two infinite coordinates never occur on this hypersurface. If f has j rational roots over the base field, there are 1+3j+j(j-1)(j-2) rational singularities, equivalently (1+j)^2 since j is 0, 1 or 3.

**Proof.** By S3 symmetry it suffices to examine the chart with t=1/w and u,v finite. The chart polynomial is

    F=(u-v)^2-2*((u+v)*(uv+A)+2B)*w
      +((uv-A)^2-4B*(u+v))*w^2.

At w=0 its zeros satisfy u=v=r, and its partial derivatives in u,v vanish while F_w=-4 f(r). Thus these boundary points are singular precisely at roots of f. Put u=r+a, v=r+b, w=c and d=f'(r). The quadratic part at such a point is

    (a-b)^2-2d(a+b)c+d^2 c^2.

The constant and linear terms vanish and the Hessian determinant of this quadratic form is -32 d^2, nonzero since f is squarefree. Hence each is an ordinary double point. In the chart where precisely u and v are infinite, substitute u=1/a, v=1/b, multiply by a^2 b^2 and set a=b=0. The resulting polynomial is 1, regardless of the finite third coordinate. Finally invert all three coordinates and multiply by a^2 b^2 c^2. At the origin the constant and linear terms vanish and the quadratic part is (a-b)^2-2(a+b)c+c^2, with Hessian determinant -32. This gives one more ordinary double point. The earlier affine proof gives the remaining six, proving completeness. The rational count follows directly from the displayed tuples.

**Negative result:** the six affine nodes are not the full singular locus of this particular projective closure. Boundary counts depend on the chosen compactification; they cannot be transferred without proof to a different projective model or a system of equations. The classical Kummer count of sixteen nodes is consistent with this calculation; this note does not rely on an identification of the projective model with a Kummer quotient.

### Executed exact synthetic validation

Python/SymPy 1.14.0 (rustc not found on PATH). Constructed all eight chart polynomials directly from monomial exponents, differentiated them independently, and enumerated the disjoint rational strata (each inverted coordinate is fixed to zero to represent infinity). This is the executed arithmetic, with a simplified equivalent symbolic assertion for the one-infinity Hessian.

```python
from itertools import product
import sympy as s
x,y,z,A,B=s.symbols('x y z A B')
variables=(x,y,z)
S=(x-y)**2*z*z-2*((x+y)*(x*y+A)+2*B)*z+(x*y-A)**2-4*B*(x+y)
terms=s.Poly(S,*variables).terms()
charts={}
for mask in product((0,1),repeat=3):
    F=sum(c*s.prod(v**(2-e if inv else e)
          for v,e,inv in zip(variables,exps,mask)) for exps,c in terms)
    G=[s.diff(F,v) for v in variables]; H=s.hessian(F,variables)
    charts[mask]=(s.lambdify((*variables,A,B),[F,*G],'math'),
                  s.lambdify((*variables,A,B),H.tolist(),'math'))
    if mask==(0,0,1):
        r=s.symbols('r'); sub={x:r,y:r,z:0,B:-r**3-A*r}
        assert s.expand(H.det().subs(sub,simultaneous=True)+32*(3*r*r+A)**2)==0
    if mask==(1,1,1):
        assert H.det().subs({x:0,y:0,z:0})==-32
for p in (5,7,11):
    models=boundary_checks=boundary_points=boundary_nodes=affine_checks=affine_nodes=0
    counts=[0,0,0,0]
    for a,b in product(range(p),repeat=2):
        if (4*a**3+27*b*b)%p==0: continue
        models+=1; roots={i for i in range(p) if (i**3+a*i+b)%p==0}
        nodes=0
        for mask,(fg,h) in charts.items():
            for q in product(*[(0,) if inv else range(p) for inv in mask]):
                f,*g=fg(*q,a,b)
                on=f%p==0; singular=on and all(v%p==0 for v in g)
                if not any(mask):
                    affine_checks+=1; affine_nodes+=singular
                    assert singular==(len(set(q))==3 and set(q)<=roots)
                    continue
                boundary_checks+=1; boundary_points+=on
                finite=[v for v,inv in zip(q,mask) if not inv]
                expected=(sum(mask)==3 or (sum(mask)==1 and
                          finite[0]==finite[1] and finite[0] in roots))
                assert singular==expected
                if singular:
                    assert int(s.Matrix(h(*q,a,b)).det())%p!=0
                    nodes+=1; boundary_nodes+=1; counts[sum(mask)]+=1
        assert nodes==1+3*len(roots)
    print(p,models,boundary_checks,boundary_points,boundary_nodes,
          affine_checks,affine_nodes,counts)
print('SymPy',s.__version__)
```

Observed exit-zero output:

```text
5 20 1820 320 68 2500 12 [0, 48, 0, 20]
7 42 7098 924 150 14406 30 [0, 108, 0, 42]
11 110 43670 3740 410 146410 90 [0, 300, 0, 110]
SymPy 1.14.0
```

All 52,588 boundary classifications and 163,316 affine classifications passed, as did 628 boundary-node Hessian checks and two symbolic determinant identities. Counts concern 172 nonsingular coefficient models, not isomorphism classes. This is an exact finite census; no extension-field enumeration or independent external replay is claimed.

### Literature and scope

- Igor Semaev (2004), *Summation polynomials and the discrete logarithm problem on elliptic curves*, https://eprint.iacr.org/2004/031 ; author-posted HTML https://www.researchgate.net/publication/2869464_Summation_Polynomials_and_the_Discrete_Logarithm_Problem_on_Elliptic_Curves, Section 2 and Theorem 1 checked for S3 formula, symmetry, multidegree and affine convention.
- Igor V. Dolgachev (2024), *K3 surfaces of Kummer type in characteristic two*, Bulletin of the London Mathematical Society 56, 1903–1919, https://doi.org/10.1112/blms.13033 ; introduction checked for classical odd-characteristic Kummer node count and product-surface context.
- Koray Karabina (2015), *Point Decomposition Problem in Binary Elliptic Curves*, https://arxiv.org/abs/1504.02347 ; abstract checked for auxiliary-variable motivation in its distinct characteristic-two setting.

No conjecture, new solver, PCC claim, relation-generation cost, or solving-degree bound is advanced. No repository CI, production target or real key was involved. Characteristic two and higher arity remain outside the proof.
