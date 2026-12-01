# Supersingular teaching S3: normalized blowup and resolution count

2026-12-01. Follow-up to merged #6204 and #6417 (both verified). Read main charter, prior result sections and full binary normality, ordinary and mixed resolution notes. Bounded searches for related open PRs and supersingular normalized blowup returned none. This is a correctness note, not a priority claim.

## Proven: explicit resolution for the fixed teaching model

Let E: y²+y=x³ over F2, and X its projective (2,2,2) third summation hypersurface. The preceding normality note identifies X with the geometric simultaneous-negation quotient. Its affine equation is (uv+uw+vw)²+u+v+w=0; the only singular point is the triple infinity. In inverse coordinates a,b,c the local equation there is

    (a+b+c)² + abc(ab+ac+bc)=0.

The tangent cone is a double plane, not a smooth conic. Blow up the origin. In the chart a=t,b=tv,c=tw the strict transform is

    (1+v+w)²+t³ h(v,w)=0,
    h(v,w)=v²w+vw²+v²w².

Its entire reduced exceptional line t=0,w=1+v is singular (all partial derivatives vanish there). Thus one ordinary blowup does not resolve the singularity, unlike the ordinary double point case. This conclusion holds over the geometric field, not only for rational directions.

Normalize the blowup chart by adjoining r=(1+v+w)/t, integral since r²=t h(v,w). Eliminating w gives

    r²+t h(v,1+v+tr)=0.

This chart is finite and birational over the original blowup chart. To see it is the normalization, it is integral: the equation is not divisible by t, so the hypersurface ring injects into its localization at t, where it is isomorphic to the integral original chart. Outside t=0 it is smooth. At t=0 one has r=0, and the only potentially nonzero partial derivative is the t derivative h(v,1+v)=v⁴+v. This has four simple roots geometrically. Permuting a,b,c covers the exceptional line, and the omitted direction [0:1:1] is an additional simple root by symmetry. The reduced exceptional line maps isomorphically onto the projective line of directions a+b+c=0. The five singular directions are precisely the zeros of abc(ab+ac+bc) on that line. The chart is a hypersurface (S2) and has isolated singularities (R1), hence normal by Serre. The finite birational charts therefore glue as the normalization. At any of the four finite roots v0, writing d=v-v0 gives quadratic tangent cone r²+td since the derivative of v⁴+v is 1. The same local description holds in a permuted chart at the fifth direction.

The projectivized cone r²=td is smooth, including in characteristic two (the t and d partial derivatives cannot both vanish at a point of the conic). Blowing up each of the five geometric nodes, equivalently their closed points over F2, resolves them: the strict transform along a smooth projectivized tangent cone is smooth by the local chart Jacobian criterion. Each exceptional conic is P1 over its residue field via [s:u] -> [su:s²:u²]. The composite is a proper resolution Y of X, isomorphic away from the original singular point. No minimality assertion is necessary.

## Proven count correction and negative result

Over F_q with q=2^n, the five directions are v=0,1, the two roots of v²+v+1, and the omitted direction. Exactly m=3+2*1_(2 divides n) are rational. The normalization replaces the original point by a reduced P1 with q+1 rational points; blowing up the rational nodes adds q each, while a node of higher residue degree contributes no F_q-points. Thus for this explicit resolution

    #Y(F_q)-#X(F_q) = q(1+m)
                     = 4q (n odd), 6q (n even).

Using the preceding quotient identity #X=(q+1)²+tau² gives the resolved count. This is an extension-dependent correction, not the 16q correction previously obtained for ordinary and almost ordinary products. A single geometric singularity does not imply a single blowup, and even the number of geometric exceptional components does not determine the correction over the base field without Frobenius information.

## Executed finite arithmetic control

Python 3.13.5, rustc not on PATH. Enumerated projective directions and conic points, checked h(v,1+v)=v⁴+v for every field element, and independently counted E. This tests ingredients of the proof, not a full global resolution enumeration. Exact replay:

```python
from itertools import product
for q,mod in [(2,3),(4,7),(8,11),(16,19)]:
    def mul(a,b):
        c=0
        while b:
            if b&1: c^=a
            b>>=1; a<<=1
            if a&q: a^=mod
        return c
    def sq(x): return mul(x,x)
    def cube(x): return mul(sq(x),x)
    def h(v,w): return mul(sq(v),w)^mul(v,sq(w))^mul(sq(v),sq(w))
    assert all(h(v,1^v)==v^sq(sq(v)) for v in range(q))
    directions=[(1,v,1^v) for v in range(q)]+[(0,1,1)]
    roots=[(a,b,c) for a,b,c in directions if mul(mul(mul(a,b),c),mul(a,b)^mul(a,c)^mul(b,c))==0]
    assert len(roots)==(5 if q%3==1 else 3)
    proj=[(1,x,y) for x,y in product(range(q),repeat=2)]+[(0,1,x) for x in range(q)]+[(0,0,1)]
    conic=[(r,t,d) for r,t,d in proj if sq(r)==mul(t,d)]
    assert len(conic)==q+1
    assert sum(t==r==0 for r,t,d in conic)==1
    N=1+sum(sq(y)^y==cube(x) for x,y in product(range(q),repeat=2))
    tau=q+1-N; X=(q+1)**2+tau*tau
    print(q,N,len(roots),len(conic),X,q*(1+len(roots)),X+q*(1+len(roots)))
```

|q|#E|Rational nodes|Conic points|#X (derived)|Correction (derived)|#Y (derived)|
|---:|---:|---:|---:|---:|---:|---:|
|2|3|3|3|9|8|17|
|4|9|5|5|41|24|65|
|8|9|3|9|81|32|113|
|16|9|5|17|353|96|449|

All 16 assertion statements passed across four field cases, including 30 polynomial identity checks. These are exact finite controls, not solver benchmarks.

## Original literature and scope

- Diem, *On the discrete logarithm problem in elliptic curves*, https://doi.org/10.1112/S0010437X10005075 (publisher abstract rechecked; the equation and quotient input are from the prior note's Proposition 3.2 and Lemma 3.4 review).
- Schröer, *The Hilbert scheme of points for supersingular abelian surfaces*, https://arxiv.org/abs/math/0606267 (author abstract checked, full PDF unavailable in this run; minimally elliptic singularities in the supersingular case).
- Dolgachev, *K3 surfaces of Kummer type in characteristic two*, https://doi.org/10.1112/blms.13033 (publisher full text, introduction: 2-rank-zero quotient is geometrically rational).
- Semaev, https://eprint.iacr.org/2004/031 (original author-posted abstract, computational implication conditional).
- Karabina, https://arxiv.org/abs/1504.02347 (author abstract, auxiliary-variable tradeoff; separate from this geometric resolution).

No conjecture, new complexity theorem, novelty claim, or inference about restricted systems. Independent global resolution enumeration, minimality, other supersingular forms and higher arity remain untested. No deployed curve, real key, solver modification, repository CI or automatic merge.
