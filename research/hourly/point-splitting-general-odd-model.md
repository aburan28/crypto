# Point splitting: general odd-characteristic cubic model

2026-12-01. Follow-up to merged #6392 and #6204 (verified). Reviewed main charter and preceding PR notes #6210, #6243, #6267, #6295, #6320, #6339, #6354, #6372, #6383, #6387 and #6392; latest note confirmed on main. Bounded related PR title search for S3/general returned no matches; no comprehensive novelty claim.

## Proven: extend the geometric consistency formulas to the full odd-characteristic model

Let K have odd characteristic and let E: y²=f(x)=x³+a*x²+b*x+c with f squarefree. Completing the square in a general Weierstrass equation is valid since 2 is invertible. Unlike deleting the quadratic term by translating x, this does not require 3 to be invertible. The previous short-model characteristic-three audit did not cover a nonzero quadratic coefficient.

Define the symmetric polynomial
    S(u,v,w)=(u-v)^2*w^2
      -2*((u+v)*(u*v+b)+2*a*u*v+2*c)*w
      +(u*v-b)^2-4*c*(u+v+a).
It specializes to the earlier normalization when a=0. For distinct u,v, the chord law gives the two possible sum/difference abscissas as (f(u)+f(v) ± 2*y_u*y_v)/(u-v)^2 - a-u-v, where y_u²=f(u), y_v²=f(v). Taking their sum and product gives the displayed polynomial. This is a geometric identity, not an assertion that the ordinates are rational. Semaev's original Section 2 excludes characteristic 2 and 3, and this derivation is independent of his theorem outside those hypotheses.

Write S=A*w²+B*w+C. Expansion proves symmetry and
    B²-4*A*C=16*f(u)*f(v),
    S(u,u,w)=-4*f(u)*w+f'(u)^2-4*f(u)*(a+2*u).
The earlier affine argument therefore works unchanged: on the diagonal a zero has f(u) nonzero, so its w derivative is nonzero. Off the diagonal use 4*A*S=(2*A*w+B)^2-16*f(u)*f(v). At a singular point, the first derivatives of f(u)*f(v) vanish and its value vanishes. Simplicity of the cubic roots forces both u and v to be roots; conversely these conditions and 2*A*w+B=0 give a singular point. The chord identity at distinct roots (or Vieta) gives w=-a-u-v, the third root. The local coordinates (u-r,v-s,2*A*w+B) are valid since 2*A is nonzero. The same quadratic tangent cone proof as #6339 gives Hessian determinant -32*disc(f) in the original coordinates, hence six geometric affine nodes.

For the multihomogenization of degree (2,2,2), at one infinity w=[1:0] the local chart begins with (u-v)^2. On u=v=r its derivative in the inverted coordinate is -4*f(r); hence precisely the three root choices are singular in that chart. At a root r the quadratic part in local coordinates U,V,W is (U-V)^2-2*f'(r)*(U+V)*W+f'(r)^2*W², of determinant -32*f'(r)^2. Here determinant means Hessian determinant. Exactly two infinities have chart value 1. At triple infinity the quadratic part is (U-V)^2-2*(U+V)*W+W², with Hessian determinant -32. Thus the full projective surface X still has exactly 16 geometric ordinary double points and k² rational nodes over a finite field, where k=1+#rational cubic roots. The point-count proof from #6372 applies using the displayed discriminant and diagonal identity: each finite pair contributes 1+chi(f(u)*f(v)) projective third coordinates (including on the diagonal), and the remaining pairs contribute 2q+1. Consequently
    #X=(q+1)^2+tau²,
    #X_aff=q²-q+tau²,
    #X_boundary=3q+1,
where tau=q+1-#E(F_q). The nodal blowup has #Y=#X+q*k² as in #6383. Over every extension the same formulas yield the earlier zeta factors (#6387), since the three cubic roots are permuted by Frobenius in the same way as the three nonidentity 2-torsion points. These latter statements are proof-derived, not independent blowup enumerations.

**Negative result:** a nonzero quadratic term in characteristic three does not by itself introduce worse singularities in this compactification. Neither the full geometric census nor its extension determines solving degree, rational lift success for restricted systems, or computational complexity. No conjecture or attack idea advanced.

## Executed synthetic validation

Python and SymPy 1.14.0 (rustc not on PATH; documentation-only symbolic replay). All squarefree monic cubic coefficient models over F3 and F5 were enumerated, with no sampling. Independently enumerated curve ordinates and chart points; differentiated each chart symbolically. Three exact polynomial identity checks preceded the census.

```python
from itertools import product
import sympy as s
u,v,w,a,b,c=s.symbols('u v w a b c'); xyz=(u,v,w)
f=lambda x:x**3+a*x*x+b*x+c
S=(u-v)**2*w*w-2*((u+v)*(u*v+b)+2*a*u*v+2*c)*w+(u*v-b)**2-4*c*(u+v+a)
assert s.expand(S-S.xreplace({u:w,w:u}))==0
assert s.expand(s.discriminant(S,w)-16*f(u)*f(v))==0
assert s.expand(S.subs(v,u)+4*f(u)*w-s.diff(f(u),u)**2+4*f(u)*(a+2*u))==0
charts={}
for mask in product((0,1),repeat=3):
    F=sum(co*s.prod(x**(2-e if i else e) for x,e,i in zip(xyz,es,mask)) for es,co in s.Poly(S,*xyz).terms())
    charts[mask]=s.lambdify((*xyz,a,b,c),[F,*[s.diff(F,x) for x in xyz],s.hessian(F,xyz).det()], 'math')
D=s.lambdify((a,b,c),s.discriminant(f(u),u),'math')
for p in (3,5):
    models=nonshort=checked=nodes=0
    for A,B,C in product(range(p),repeat=3):
        if D(A,B,C)%p==0: continue
        models+=1; nonshort+=A!=0
        vals=[(x**3+A*x*x+B*x+C)%p for x in range(p)]
        roots={x for x in range(p) if vals[x]==0}
        N=1+sum(y*y%p==z for z,y in product(vals,range(p)))
        tau=p+1-N; counts=[0]*4; ns=0
        for mask,fun in charts.items():
            k=sum(mask)
            for pt in product(*[(0,) if i else range(p) for i in mask]):
                checked+=1
                val,du,dv,dw,det=fun(*pt,A,B,C)
                on=val%p==0; singular=on and all(g%p==0 for g in (du,dv,dw))
                finite=[x for x,i in zip(pt,mask) if not i]
                predicted=(k==3 or (k==1 and finite[0]==finite[1] and finite[0] in roots) or (k==0 and len(set(finite))==3 and set(finite)<=roots))
                assert singular==predicted
                if singular:
                    ns+=1; assert det%p!=0
                counts[k]+=on
        assert counts==[p*p-p+tau*tau,3*p,0,1]
        assert ns==(1+len(roots))**2
        nodes+=ns
    print(p,models,nonshort,checked,nodes)
print('sympy',s.__version__)
```

Observed exit-zero output (p, models, models with nonzero quadratic coefficient, candidate triples, rational node Hessian checks):
```text
3 18 12 1152 60
5 100 80 21600 400
sympy 1.14.0
```
All 22,752 classification assertions, 460 Hessian nondegeneracy checks, 236 model-level assertions and three symbolic checks passed. Models are coefficient tuples, not distinct isomorphism classes. No performance timing or extrapolation.

## Literature and limitations

- Igor Semaev, 2004, Summation polynomials and the discrete logarithm problem on elliptic curves, https://eprint.iacr.org/2004/031 ; author-posted text https://www.researchgate.net/publication/2869464_Summation_Polynomials_and_the_Discrete_Logarithm_Problem_on_Elliptic_Curves (Section 2, Theorem 1 and chord derivation checked; explicit characteristic restrictions).
- Igor Dolgachev, 2024, K3 surfaces of Kummer type in characteristic two, https://doi.org/10.1112/blms.13033 (publisher introduction checked for classical odd-characteristic Kummer node context; not a proof of this specific chart model).
- Koray Karabina, 2015, Point Decomposition Problem in Binary Elliptic Curves, https://arxiv.org/abs/1504.02347 (original abstract checked; auxiliary-variable trade-off in a different setting).
- Igor Dolgachev and Shigeyuki Kondo, 2025 preprint, Desmic quartic surfaces in arbitrary characteristic, https://arxiv.org/abs/2505.01033 (abstract checked; birational model of a self-product Kummer surface, not the explicit (2,2,2) count here).

No priority claim. Characteristic two, general higher arities, subgroup distributions, independent extension-field replay with nonzero quadratic term, global blowup enumeration and CI remain untested. No deployed targets, real keys, solver code, performance claims or automatic merge.
