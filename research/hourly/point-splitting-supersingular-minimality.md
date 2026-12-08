# Supersingular S3: minimality and uniform arithmetic resolution correction

2026-12-01. Follow-up to merged #6204 and #6429. Read main charter, full binary-normality and supersingular-resolution notes; bounded default-branch code and open-PR searches found no matching minimality follow-up. This is a derivation in the summation-polynomial model, not a priority claim: the geometric resolution graph is established prior art.

## Proven: general characteristic-two supersingular Weierstrass family

Let k be a finite field of characteristic two and E: y²+c*y=x³+A*x²+D*x+B with c nonzero. Write K=A*c²+D². Diem's Lemma 3.4 gives the affine S3 equation (uv+uw+vw)²+c²(u+v+w)+K=0. The earlier binary-normality note proves the projective hypersurface X is the simultaneous-negation quotient and has just one geometric singularity at triple infinity. Its inverse-coordinate equation is

    (a+b+d)²+c²*abd*(ab+ad+bd)+K*a²*b²*d²=0.

Use the a=t, b=tv, d=tw blowup chart. Its strict transform is
    (1+v+w)²+t³*c²*h(v,w)+t⁴*K*v²*w²=0,
    h(v,w)=v²*w+v*w²+v²*w².
Adjoining r=(1+v+w)/t gives an integral element, with normalized chart equation
    r²+t*c²*h(v,1+v+tr)+t²*K*v²*(1+v+tr)²=0.
The same localization and Serre R1/S2 argument as #6429 applies: the equation is not divisible by t, the localization at t is integral and smooth, and on t=0 the only singular directions are the simple roots of h(v,1+v)=v⁴+v, together with the omitted direction in a permuted chart. The charts cover the exceptional line, and the map is finite birational, hence gives its normalization. The reduced exceptional line is P1 with precisely five geometric nodes, independent of c and K. They are the three F2-rational directions and the two directions conjugate over F4.

For a finite node v0, put z=v-v0. Its degree-two tangent form is
    r²+c²*t*z+kappa*t²,  kappa=K*v0²*(1+v0)².
For the omitted direction use a permutation of the coordinates and the finite root zero, so kappa=0. The conic is smooth since its t,z derivatives cannot simultaneously vanish on the conic; it has the rational point [r:t:z]=[0:0:1] over the residue field. The blowup of each node resolves it (smooth projectivized tangent cone). Each exceptional component is a P1 over the residue field, and the strict transform C of the reduced exceptional line is smooth. In the z-chart r=zR,t=zT, the strict transform has derivative c² with respect to T at R=T=z=0. The strict transform of C has R=T=0, and z=0 is the node-exceptional component; they meet transversely once. The five outer curves are disjoint.

## Proven: relative minimality and exceptional intersection matrix

Work geometrically. Let M be the effective Cartier exceptional divisor of the first blowup and Z its pullback to the resolved surface. At a generic point of the central curve C, h is a unit, and t has valuation two (r is a local parameter). At each node blowup the valuation of t along the new exceptional conic is one, as its linear initial form is not identically zero on the conic. Therefore Z=2C+sum_i E_i. The first blowup's O(M) restricts to O(-1) on the reduced projective line of tangent directions, and C maps isomorphically to that line. Each E_i maps to a point on the first blowup. Thus Z.C=-1 and Z.E_i=0. Since C.E_i=1 and E_i.E_j=0 for i!=j,

    2*C²+5=-1, hence C²=-3;
    2+E_i²=0, hence E_i²=-2.

There is no exceptional (-1)-curve, so the resolution is relatively minimal by the standard minimal-resolution criterion for normal surfaces. This is not a claim of global minimality of the smooth projective surface. The star intersection matrix has determinant 32*(3-5/2)=16 (Schur complement of the five -2 leaves). It is negative definite. Z²=-2, consistent with the published superspecial graph. Schröer section 7, Figure 5 and Proposition 7.1, attributes the graph to Katsura and identifies five nodes on the normalized blowup. The present calculation identifies the weights directly in the S3 coordinates.

## Proven arithmetic consequence; negative result

For q=2^n, exactly m=3+2*1_(2 divides n) of the five nodes are rational. The central P1 replaces the original rational point and adds q; each rational node blowup adds q and nonrational nodes add none. Therefore for the minimal resolution Y,

    #Y(F_q)-#X(F_q)=q*(4+2*1_(2 divides n)).

This generalizes #6429 from one teaching model to the stated family. The correction is independent of the curve coefficients, even though #X itself need not be. Over a fixed F_q, using the definition of the zeta function by extension counts, the ratio is
    Zeta(Y,T)/Zeta(X,T) = (1-q*T)^(-6) if n even,
                          (1-q*T)^(-4)*(1-q²*T²)^(-1) if n odd.
The latter follows by summing the even-extension contribution 2*q^j*T^j/j. Thus six geometric exceptional components do not imply a correction of 6q over every base field. Nor is the ordinary 16q correction valid here.

## Executed small synthetic local controls

Python 3 (rustc not on PATH); tested the local tangent forms only, not independent global resolution enumeration. Exhausted nonzero c and all K in F2,F4,F8,F16, and all rational directions. Exact replay:

```python
from itertools import product
for q,mod in [(2,3),(4,7),(8,11),(16,19)]:
    def mul(a,b):
        r=0
        while b:
            if b&1:r^=a
            b>>=1;a<<=1
            if a&q:a^=mod
        return r
    def sq(x):return mul(x,x)
    h=lambda v,w:mul(sq(v),w)^mul(v,sq(w))^mul(sq(v),sq(w))
    assert all(h(v,1^v)==sq(sq(v))^v for v in range(q))
    roots=[v for v in range(q) if h(v,1^v)==0]
    proj=[(1,t,d) for t,d in product(range(q),repeat=2)]+[(0,1,d) for d in range(q)]+[(0,0,1)]
    cases=0
    for c,k in product(range(1,q),range(q)):
        for v in roots+[None]:
            kappa=0 if v is None else mul(k,sq(mul(v,1^v)))
            pts=[(r,t,d) for r,t,d in proj if sq(r)^mul(sq(c),mul(t,d))^mul(kappa,sq(t))==0]
            assert len(pts)==q+1
            assert all(t or d for r,t,d in pts)
            assert [p for p in pts if p[1]==0]==[(0,0,1)]
            cases+=1
    print(q,len(roots)+1,cases,cases*len(proj))
```

|q|Rational directions|Local conic cases|Projective evaluations|
|---:|---:|---:|---:|
|2|3|6|42|
|4|5|60|1260|
|8|3|168|12264|
|16|5|1200|327600|

All 1,434 local cases passed; 341,166 projective evaluations. Checks count rational points, test the gradient criterion at rational points, and verify the unique incidence direction t=0. The geometric smoothness and intersection weights are proof-derived, not empirically inferred.

## References and limits

- Claus Diem, *On the discrete logarithm problem in elliptic curves*, Compositio Math. 147 (2011), https://doi.org/10.1112/S0010437X10005075, Proposition 3.2 and Lemmas 3.4–3.5 checked in original publisher text (including homogeneous resultant convention).
- Stefan Schröer, *The Hilbert scheme of points for supersingular abelian surfaces*, Ark. Mat. 47, https://doi.org/10.1007/s11512-007-0065-6, section 7 / Figure 5 / Proposition 7.1 original article text checked; the geometric configuration and normalized blowup are prior art, not claimed new.
- Igor Dolgachev, *K3 surfaces of Kummer type in characteristic two*, https://doi.org/10.1112/blms.13033, publisher introduction.
- Igor Semaev, https://eprint.iacr.org/2004/031, original abstract (conditional computational claim).
- Koray Karabina, https://arxiv.org/abs/1504.02347, author abstract (auxiliary-variable tradeoff).

No conjecture or new complexity bound. These are local geometry and point-count statements; they do not certify restricted rational decomposition success, solver cost or security. Independent full resolution enumeration and higher arity are untested. No deployed curves, real keys, solver changes, repository CI or automatic merge.
