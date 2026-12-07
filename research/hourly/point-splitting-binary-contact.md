# Higher-arity summation hypersurfaces: exact binary two-branch contact

2026-12-01. Follow-up to merged #6204 and #6452. Read the current charter and full higher-arity normality and supersingular minimality notes. Bounded PR searches for point splitting and intersection multiplicity did not identify this follow-up. No literature-wide novelty claim. Scope: local geometric correctness, no algorithm or performance claim.

## Proven: transverse length and completed local model

Work over an algebraically closed field k. Let H_m be the integral projective summation hypersurface of Diem, Proposition 3.2, m >= 4. Use precisely the open two-block locus from #6452: the two blocks I,J each have at least two coordinates, each block sum is O, no coordinate is a geometric 2-torsion point, and no signed sum vanishes except those constant in sign on each block. In particular exactly two distinct local branches occur after pulling back along the etale product of the degree-two quotient maps. At the chosen geometric point this etale map induces an isomorphism on completed local rings. This is not a claim about all singular points or nonzero block-sum strata.

Put A=sum_I P_i, B=sum_J P_i. The map to E x E with coordinates A,B is smooth: replacing one coordinate in each block by its sum is an isomorphism of products of elliptic curves. With a local parameter t at O on E, write s=t(A), u=t(B) and let i(s)=t(-A) be the formal inverse. The two local branches are the graphs u=s and u=i(s), with m-2 additional smooth parameters z. Their reduced union has ideal the product of the two distinct prime equations, since the completed ambient ring is factorial. Thus

    R = k[[s,u,z_1,...,z_(m-2)]] / ((u-s)(u-i(s))).

The scheme-theoretic intersection is the quotient by both equations. Its transverse length e is ord_s(i(s)-s), equivalently the local degree at O of multiplication by 2: the diagonal intersection is the pullback of the identity under A -> A-(-A). On smooth curves an isogeny factors into purely inseparable and etale parts, so the local degree equals the inseparable degree. Since [2] has total degree 4, e=1 in odd characteristic, e=2 for ordinary curves in characteristic two, and e=4 for supersingular curves in characteristic two.

For an elementary binary verification, write a nonsingular generalized Weierstrass equation
    y²+a1*x*y+a3*y=x³+a2*x²+a4*x+a6.
Use t=x/y and w=1/y near O. The curve equation gives
    w=t³+(a1*t+a2*t²)*w+(a3+a4*t)*w²+a6*w³,
hence w=t³+O(t⁴). Negation sends y to y+a1*x+a3, so
    i(t)=t/(1+a1*t+a3*w),
    i(t)-t=t*(a1*t+a3*w)/(1+a1*t+a3*w).
If a1 is nonzero the leading term is a1*t². If a1=0, nonsingularity forces a3 nonzero, and the leading term is a3*t⁴. These cases agree with the ordinary and supersingular distinction above.

Write i(s)-s=s^e h(s) with h a unit. Changing variable v=(u-s)/h(s) makes the completed equation exactly

    v*(v-s^e)=0

with the m-2 smooth parameters retained. In characteristic two minus and plus coincide. The transverse intersection length is e, not the multiplicity of the whole hypersurface, which is two in each case. The ordinary and supersingular generic two-branch germs therefore differ even though they share a tangent hyperplane in characteristic two.

## Proven: local normalization quotient and conductor

Let S=k[[s,z_1,...,z_(m-2)]]. The normalization of the displayed completed ring is S x S, with v mapping to (0,s^e). Its image is precisely the pairs (a,b) satisfying b-a in s^e S: every such pair is represented by a+v*(b-a)/s^e. Hence the normalization quotient is isomorphic as an S-module to S/(s^e), by taking the difference modulo s^e. The conductor in S x S is s^e S x s^e S, because multiplication by either coordinate idempotent must preserve the congruence. On the transverse formal slice z=0 the normalization quotient has k-dimension e. Thus the reduced intersection locus alone does not describe the normalization defect; the thickening is twice as long in the supersingular binary case as in the ordinary binary case.

Negative result: the odd-characteristic node equation cannot be used unchanged in characteristic two, and even coincident tangent hyperplanes do not fix the contact order. No global normalization quotient, point-count correction or solver complexity is inferred from this local length.

## Executed synthetic verification

Python 3.13.5, Rust not on PATH. Enumerated all 32 binary coefficient tuples over F2. The discriminant formula selects 16 nonsingular models. For each, solved the identity-chart equation for w by fixed-point iteration in F2[t]/(t^12), checked the leading term and inverse involution, and independently counted the image of multiplication by i(t)-t in that finite ring. This tests the local inverse and quotient length, not the whole summation hypersurface or an implementation of point decomposition.

```python
from itertools import product
from collections import Counter
N=12
mask=(1<<N)-1
t=2

def mul(a,b):
    out=0
    while b:
        if b&1: out^=a
        a<<=1; b>>=1
    return out&mask

def comp(a,b):
    r=0
    for j in reversed(range(N)):
        r=mul(r,b)^((a>>j)&1)
    return r

def inv(a):
    assert a&1
    b=1
    for j in range(1,N):
        if (mul(a,b)>>j)&1: b^=1<<j
    assert mul(a,b)==1
    return b

counts=Counter()
for a1,a2,a3,a4,a6 in product(range(2),repeat=5):
    b8=(a1*a6)^(a1*a3*a4)^(a2*a3)^a4
    disc=(a1*b8)^a3^(a1*a3)
    if not disc: continue
    def rhs(w):
        w2=mul(w,w)
        return 8^mul(a1*t^a2*4,w)^mul(a3^a4*t,w2)^mul(a6,mul(w2,w))
    w=0
    for _ in range(N): w=rhs(w)
    assert rhs(w)==w and w&15==8
    i=mul(t,inv(1^a1*t^mul(a3,w)))
    assert comp(i,i)==t
    d=i^t
    e=(d&-d).bit_length()-1
    assert e==(2 if a1 else 4)
    image={mul(d,x) for x in range(1<<N)}
    assert (1<<N)//len(image)==1<<e
    counts[e]+=1
print('N=',N,'smooth models by contact:',dict(counts),
      'ring multiplications:',sum(counts.values())*(1<<N))
```

Observed output: N=12, smooth models by contact {4:8, 2:8}; 65,536 image-enumeration multiplications. All assertions passed on both executions (the second removed a redundant Boolean short-circuit). No extrapolation from finite tests is needed for the proof.

## Literature and limitations

- Claus Diem, On the discrete logarithm problem in elliptic curves, Compositio Math. 147 (2011), 75–104, https://doi.org/10.1112/S0010437X10005075. Publisher PDF p.86 inspected visually; Proposition 3.2 provides the finite birational quotient and hypersurface structure, not the contact calculation above.
- Andrew Sutherland, MIT 18.783, Lecture 13, 2025-10-21, https://ocw.mit.edu/courses/18-783-elliptic-curves-fall-2025/resources/mit18_783_f25_lec13_pdf/ ; lecture page visually checked for separable degrees of [p] and isogeny factorization. The elementary inverse-parameter proof above independently derives the lengths in characteristic two.
- Antonia W. Bluher, Formal groups, elliptic curves, and some theorems of Couveignes, https://arxiv.org/abs/math/9708215 (author abstract checked, formal group background).
- Igor Semaev, Summation polynomials and the discrete logarithm problem on elliptic curves, https://eprint.iacr.org/2004/031 (author-posted abstract checked at https://www.researchgate.net/publication/2869464_Summation_Polynomials_and_the_Discrete_Logarithm_Problem_on_Elliptic_Curves ; computational conclusion is conditional).
- Koray Karabina, Point Decomposition Problem in Binary Elliptic Curves, https://arxiv.org/abs/1504.02347 (author abstract checked; degree/variable tradeoff, not a local contact theorem).

A bounded fresh search did not identify a recent directly matching contact theorem. The result is an elementary consequence of established geometric and elliptic-curve facts, not a claim of priority. No conjecture is required. Untested: strata containing coordinate ramification, additional signed-sum branches, global conductor, arithmetic descent and independent hypersurface-level replication. No deployed curves, real keys, solver modifications, repository CI or automatic merge.
