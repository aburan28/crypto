# Point splitting: nodal resolution point-count correction

Date: 2026-12-01. Follow-up to merged #6372 and charter #6204 (both statuses verified). Read the current main-branch charter and all five separate notes: fiber multiplicity, symmetric rationality, affine singularities, ordinary double points (including projective boundary), and projective census. A bounded PR search for S3/resolution in titles returned no matches; no exhaustive priority claim.

## Proven statement

Let E: y²=x³+Ax+B be nonsingular over F_q, characteristic not 2 or 3. Let X be the (2,2,2) projective S3 hypersurface from the previous notes, and Y its blowup at the reduced geometric singular locus, defined over F_q. Put tau=q+1-#E(F_q), k=#E(F_q)[2]. Then

    #Y(F_q) = (q+1)^2 + tau^2 + q k^2.

Proof: the prior notes establish that X has precisely 16 geometric ordinary double points, k² of them rational, and #X(F_q)=(q+1)^2+tau². The blowup of an ordinary double point of a surface hypersurface in a smooth threefold has exceptional fiber the projectivized nondegenerate quadratic tangent cone, a smooth plane conic. This blowup resolves the node: in each blowup chart the strict transform equation has leading term the dehomogenized quadratic form, whose derivative along the exceptional divisor is nonzero on its smooth zero locus. Away from the centers the morphism is an isomorphism. A smooth conic over a finite field has a rational point (e.g. a nondegenerate ternary quadratic form is isotropic over a finite field of odd characteristic), and projection from that point identifies the conic with P¹. Thus each rational node replaces one point by q+1 points. A nonrational node cannot have a rational point above it because the morphism is defined over F_q. This proves the identity; it does not assume a Kummer quotient identification.

The identical argument over every F_{q^n} gives

    #Y(F_{q^n}) - #X(F_{q^n}) = q^n #E(F_{q^n})[2]^2.

The geometric nodes are Frobenius-equivariantly indexed by ordered pairs of geometric 2-torsion points: map (P,Q) to (x(P),x(Q),x(P+Q)), with x(O)=infinity. Distinct ordered pairs have distinct first two coordinates and the 16 resulting triples are exactly the prior classification. If c_d is the number of length-d Frobenius orbits on those pairs, then by the definition of the zeta function,

    Z_Y(T)/Z_X(T) = product_d (1-(qT)^d)^(-c_d).

Indeed, the node count over F_{q^n} is sum_{d|n} d c_d, and expanding the formal logarithm of the product gives the displayed count correction. A Frobenius permutation of the three nonidentity 2-torsion points is identity, transposition or 3-cycle. On the ordered pairs these give respectively (c_1,c_2,c_3)=(16,0,0),(4,6,0),(1,0,5). This orbit formula is proof-derived, not independently enumerated over extension fields.

## Negative result: equal singular-surface counts need not imply equal resolved-surface counts

Over F5 take the synthetic models A: y²=x³+4x and B: y²=x³+4x+1. Both have 8 rational curve points, hence tau=-2 and identical singular projective surface counts (40). The rational 2-torsion sizes are 4 and 2. Their resolved surface counts are respectively 120 and 60. The two curves have identical ordinary elliptic zeta functions, and the prior projective count identity implies identical X point counts over every extension. The resolution nevertheless distinguishes their rational node contributions. These are geometric consistency checks, not relation counts, complexity estimates, or evidence of weakness.

## Executed synthetic validation

Python 3.13.5 / SymPy 1.14.0; rustc was not on PATH. Documentation-only replay of exact symbolic and finite arithmetic, not new solver code. Enumerated the disjoint projective charts, directly differentiated the chart equations, identified rational nodes and enumerated their projective tangent cones; counted curve points independently by ordinate enumeration. The resolved count is assembled from the unchanged smooth locus and enumerated exceptional fibers, not from a separately implemented global blowup scheme.

```python
from itertools import product
import sympy as s
x,y,z,A,B=s.symbols('x y z A B'); vs=(x,y,z)
S=(x-y)**2*z*z-2*((x+y)*(x*y+A)+2*B)*z+(x*y-A)**2-4*B*(x+y)
charts={}
for mask in product((0,1),repeat=3):
    F=sum(c*s.prod(v**(2-e if i else e) for v,e,i in zip(vs,exps,mask)) for exps,c in s.Poly(S,*vs).terms())
    charts[mask]=(s.lambdify((*vs,A,B),[F,*[s.diff(F,v) for v in vs]],'math'),s.lambdify((*vs,A,B),s.hessian(F,vs).tolist(),'math'))
for p in (5,7,11):
    dirs=[(1,u,v) for u,v in product(range(p),repeat=2)]+[(0,1,v) for v in range(p)]+[(0,0,1)]
    models=nodes=checks=resolved=0
    for a,b in product(range(p),repeat=2):
        if (4*a**3+27*b*b)%p==0:continue
        models+=1; X=k=exc=0
        for mask,(fg,h) in charts.items():
            for pt in product(*[(0,) if inv else range(p) for inv in mask]):
                f,*g=fg(*pt,a,b)
                if f%p:continue
                X+=1
                if any(v%p for v in g):continue
                k+=1; M=h(*pt,a,b)
                n=sum(sum(d[i]*M[i][j]*d[j] for i,j in product(range(3),repeat=2))%p==0 for d in dirs)
                assert n==p+1
                exc+=n; checks+=len(dirs)
        N=1+sum((v*v-u**3-a*u-b)%p==0 for u,v in product(range(p),repeat=2))
        r=1+sum((u**3+a*u+b)%p==0 for u in range(p))
        R=X-k+exc
        assert k==r*r and R==(p+1)**2+(p+1-N)**2+p*r*r
        nodes+=k;resolved+=R
        if p==5 and a==4 and b in (0,1):print('witness',a,b,N,X,k,exc,R)
    print(p,models,nodes,checks,resolved)
```

Observed exit-zero output (witness columns: A,B,#E,#X,node count, exceptional points,#Y; field rows: p,models,nodes,candidate tangent directions,sum of resolved counts):

```text
witness 4 0 8 40 16 96 120
witness 4 1 8 40 4 24 60
5 20 80 2480 1216
7 42 180 10260 4236
11 110 500 66500 22540
```

All 760 node-fiber assertions and 172 model-level conjunctions passed (79,240 candidate tangent directions, 172 coefficient models, not isomorphism classes). The earlier chart census is reused as a method, not claimed as a new independent discovery.

## Literature and limitations

- Igor Semaev (2004), Summation polynomials and the discrete logarithm problem on elliptic curves, https://eprint.iacr.org/2004/031 ; author-posted HTML https://www.researchgate.net/publication/2869464_Summation_Polynomials_and_the_Discrete_Logarithm_Problem_on_Elliptic_Curves (Section 2 and Theorem 1 checked for S3 normalization, algebraic-closure definition and recursive resultant).
- Igor V. Dolgachev (2024), K3 surfaces of Kummer type in characteristic two, https://doi.org/10.1112/blms.13033 (publisher introduction checked for classical odd-characteristic Kummer resolution, 16 exceptional rational curves and product-surface context; the proof here uses local node geometry independently).
- Koray Karabina (2015), Point Decomposition Problem in Binary Elliptic Curves, https://arxiv.org/abs/1504.02347 (original abstract checked; the auxiliary-variable trade-off in that binary setting does not imply any complexity consequence for this surface resolution).

No conjecture or attack idea advanced. Higher arity, characteristic two/three, global blowup implementation, extension-field replay, restricted systems, and any connection to solving degree remain untested. No repository CI, deployed curves, real keys or solver benchmarking. No automatic merge or literature-wide novelty claim.
