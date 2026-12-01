# Binary projective S3 normality and quotient identification

2026-12-01. Follow-up to merged #6409 and #6204. Reviewed current charter, result sections of twelve supplementary notes and full mixed-binary-resolution note. Bounded directory and PR title searches found no matching follow-up; no priority claim.

## Proven

Let k have characteristic two. Let X be the projective (2,2,2) hypersurface of Diem's third summation polynomial. His Proposition 3.2(a,b) gives a finite birational morphism from (E x E)/{1,-1} to the integral hypersurface X, using the kernel of three-point addition, isomorphic to E x E. Lemma 3.4 gives the equations below. Normality is the remaining obligation for an isomorphism.

For the nonsingular ordinary family E: y²+xy=x³+A*x²+B, B nonzero, the affine equation is S=(uv+uw+vw)^2+uvw+B. Its derivatives are vw,uw,uv. Their simultaneous vanishing implies at most one coordinate nonzero, contradicting S=0 since B nonzero. At w=infinity use s=1/w: the equation is (u+v)^2+uv*s+(u²v²+B)*s²=0. At s=0, u=v, and the s derivative is uv, so only (0,0,infinity) is singular on this stratum. Symmetry gives its two permutations. Two infinite coordinates force all three infinite. The triple inverse-coordinate chart has equation a²+b²+c²+abc+B*a²*b²*c²=0, singular at the origin. There are exactly four geometric singularities.

For the nonsingular supersingular family E: y²+C*y=x³+A*x²+D*x+B, C nonzero, the equation is S=(uv+uw+vw)^2+C²*(u+v+w)+A*C²+D². All affine derivatives are C², so affine points are smooth. At w=infinity the equation again restricts to (u+v)^2=0, but the s derivative is C², so this stratum is smooth. Two infinite coordinates force three. The all-infinity chart has no constant or linear terms, hence precisely that point is singular.

Over the algebraic closure both integral hypersurfaces are S2 (local complete intersections) and R1 (isolated singularities in dimension two). Serre's criterion gives normality, hence normality over k. A finite birational morphism to a normal integral scheme is an isomorphism. Thus X is the simultaneous-negation quotient as a scheme for both stated families, not just a birational model.

## Proven consequences and negative result

The previous quotient count now applies to actual polynomial hypersurfaces: with tau=q+1-#E(F_q), #X=(q+1)^2+tau². The distinct boundary points are (u,u,infinity) and permutations with u finite, plus the all-infinity point, hence #boundary=3q+1 and #affine=q²-q+tau².

Affine smoothness does not certify projective smoothness. Dolgachev's 2024 introduction identifies the ordinary four singularities as D4 and the supersingular singleton as elliptic; the latter quotient is geometrically rational, not K3. The ordinary resolution correction is not justified for the supersingular family; its resolution count is not calculated here. Counts are distinct points, not scheme lengths or rational ordinate certificates.

## Executed synthetic validation

Python 3.13.5; rustc absent on PATH. Reused teaching curves y²+xy=x³+1 and y²+y=x³. Direct projective triple enumeration, termwise local-chart derivatives and independent elliptic point counts. Exact replay:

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
    def power(a,n):
        r=1
        for _ in range(n): r=mul(r,a)
        return r
    assert all(power(a,q-1)==1 for a in range(1,q))
    common=[(2,2,0),(2,0,2),(0,2,2)]
    for ordinary in (True,False):
        terms=common+([(1,1,1),(0,0,0)] if ordinary else [(1,0,0),(0,1,0),(0,0,1)])
        def evaluate(exps,xyz):
            r=0
            for e in exps:
                r^=mul(mul(power(xyz[0],e[0]),power(xyz[1],e[1])),power(xyz[2],e[2]))
            return r
        zeros=[]; singular=[]
        for xs in product(range(q+1),repeat=3):
            es=[tuple(2-e[i] if xs[i]==q else e[i] for i in range(3)) for e in terms]
            xyz=tuple(0 if x==q else x for x in xs)
            if evaluate(es,xyz): continue
            zeros.append(xs)
            derivatives=[[tuple(e[j]-(j==i) for j in range(3)) for e in es if e[i]&1] for i in range(3)]
            if all(evaluate(d,xyz)==0 for d in derivatives): singular.append(xs)
        N=1+sum((mul(y,y)^mul(x if ordinary else 1,y))==(power(x,3)^int(ordinary)) for x,y in product(range(q),repeat=2))
        tau=q+1-N
        expected={(q,q,q)} | ({(0,0,q),(0,q,0),(q,0,0)} if ordinary else set())
        assert set(singular)==expected
        assert len(zeros)==(q+1)**2+tau*tau
        assert sum(q in xs for xs in zeros)==3*q+1
        print(q, 'ordinary' if ordinary else 'supersingular', N, tau, len(zeros),len(singular),sum(q not in xs for xs in zeros))
```

|q|Family|#E|tau|#X|Singular|#Affine|
|---:|---|---:|---:|---:|---:|---:|
|2|ordinary|4|-1|10|4|3|
|2|supersingular|3|0|9|1|2|
|4|ordinary|8|-3|34|4|21|
|4|supersingular|9|-4|41|1|28|
|8|ordinary|4|5|106|4|81|
|8|supersingular|9|0|81|1|56|
|16|ordinary|16|1|290|4|241|
|16|supersingular|9|8|353|1|304|

11,588 projective triples examined, 24 surface assertions passed plus four finite-field checks. No statistical inference or complexity claim.

## Literature and limitations

- Diem, Compositio Math. 147 (2011) 75–104, https://doi.org/10.1112/S0010437X10005075, original PDF pp. 86 and 88 inspected (Prop. 3.2, Lemmas 3.4–3.5). Finite birational and equation facts are published; normality is an elementary deduction.
- Semaev 2004, https://eprint.iacr.org/2004/031 (original abstract, conditional algorithm result).
- Karabina 2015, https://arxiv.org/abs/1504.02347 (original abstract and introduction; auxiliary variables trade degree for variable count).
- Dolgachev 2024, https://doi.org/10.1112/blms.13033 (publisher introduction, D4/D8/elliptic classification).
- Schilson 2020, https://doi.org/10.5427/jsing.2020.20m (original abstract; wild product quotient context).
- Gonzalez-Hernandez, 2026-08-21, https://arxiv.org/abs/2608.21534 (preprint abstract, wild supersingular exclusion; peer review unverified, not a complexity theorem).

No conjecture or solver optimization. General coordinate normalization, independent external replication, resolution enumeration, higher arity, restricted systems and computational implications remain untested. No deployed curves, real keys, repository CI or automatic merge.
