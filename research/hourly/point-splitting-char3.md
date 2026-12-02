# Point splitting: characteristic-three scope audit

2026-12-01. Follow-up to merged #6387 and original charter #6204 (both verified). Reviewed the charter, #6243 boundary patch, and seven prior supplementary notes, including the latest extension-zeta note, which is present on this branch. Bounded title searches for S3/characteristic three and S3/characteristic 3 returned no matches; no priority claim.

## Proven

The preceding notes excluded characteristics 2 and 3. For the restricted model E: y^2=x^3+A*x+B over F_q, q a power of 3, A nonzero, the previous projective surface count and node identities extend to characteristic 3. The cubic f is squarefree since f'=A. This is a restricted model, with j=0; general characteristic-three elliptic curves may require an x^2 term. Semaev's original Section 2 expressly excludes characteristics 2 and 3; this note does not invoke his theorem outside its stated hypotheses.

Define X by reducing the earlier integer S3 polynomial modulo 3 and multihomogenizing to degree (2,2,2). The integer discriminant and diagonal identities from the affine singularity note remain true:
    disc_t(S)=16*f(u)*f(v)
    S(u,u,t)=-4*f(u)*t+f'(u)^2-8*u*f(u).
Off-diagonal, the previous discriminant argument divides only by powers of 2 and u-v, and uses simplicity of f's roots. Thus its six affine singularities are still the permutations of the three distinct roots. On the diagonal, f(u)=0 gives the nonzero A^2; otherwise the t derivative is nonzero. The affine Hessian determinant -32*disc(f) is nonzero. The prior one-infinity chart has boundary (u-v)^2=0, with inverted-coordinate derivative -4*f(r) at u=v=r; its nodes have Hessian determinant -32*A^2. Exactly two infinite coordinates give 1=0; the triple-infinity node has Hessian determinant -32. None of these arguments divides by 3.

Consequently, there are still precisely 16 geometric ordinary double points, k^2 of them rational for k=1+#(rational roots of f)=#E(F_q)[2]. The earlier quadratic-character point-count proof also uses only odd characteristic, the diagonal identity and the boundary strata, so with tau=q+1-#E(F_q),

    #X_aff=q^2-q+tau^2
    #X_boundary=3q+1
    #X=(q+1)^2+tau^2.

The earlier blowup argument uses the nondegenerate tangent cone and the finite-field conic count, hence gives #Y=#X+q*k^2 for the nodal resolution Y. The same proofs over every extension justify the prior zeta factors. The resolution and zeta statements are proof-derived, not fresh global blowup or zeta enumerations.

**Negative result:** characteristic three alone does not cause worse singularities for this short-model polynomial surface. This does not extend Semaev's general theorem to characteristic three, address all characteristic-three models, or establish any solver or cryptanalytic complexity result.

## Executed validation

Python 3.13.5 / SymPy 1.14.0; rustc not on PATH. All short-model coefficient pairs with A nonzero over F3 and F9 were checked. Field F9 uses i^2=-1, irreducible over F3. The chart equations, gradients and Hessian determinants were expanded over the integers and reduced modulo 3. Direct ordinate enumeration supplies independent curve point counts.

Executed reproduction:

```python
from itertools import product
import sympy as s
x,y,z,A,B=s.symbols('x y z A B'); vs=(x,y,z)
S=(x-y)**2*z*z-2*((x+y)*(x*y+A)+2*B)*z+(x*y-A)**2-4*B*(x+y)
charts={}
for mask in product((0,1),repeat=3):
    F=sum(c*s.prod(v**(2-e if inv else e) for v,e,inv in zip(vs,es,mask))
          for es,c in s.Poly(S,*vs).terms())
    polys=[F,*[s.diff(F,v) for v in vs],s.hessian(F,vs).det()]
    charts[mask]=[[(es,int(c)%3) for es,c in s.Poly(P,*vs,A,B).terms() if int(c)%3] for P in polys]
for q in (3,9):
    R=range(q)
    def add(a,b): return (a%3+b%3)%3+3*((a//3+b//3)%3)
    def mul(a,b):
        u,v=a%3,a//3; w,t=b%3,b//3
        return (u*w-v*t)%3+3*((u*t+v*w)%3)
    plus=[[add(a,b) for b in R] for a in R]
    times=[[mul(a,b) for b in R] for a in R]
    powers=[[1,a,times[a][a]] for a in R]
    for a in R:
        for i in range(3,13): powers[a].append(times[powers[a][-1]][a])
    def ev(terms,pt):
        ans=0
        for es,c in terms:
            for i,e in enumerate(es): c=times[c][powers[pt[i]][e]]
            ans=plus[ans][c]
        return ans
    models=checks=nodes=hchecks=0
    stratum=[0]*4; node_stratum=[0]*4; root_hist=[0]*4
    for a,b in product(R,repeat=2):
        if a==0: continue
        models+=1
        f=[plus[plus[powers[u][3]][times[a][u]]][b] for u in R]
        roots={u for u in R if f[u]==0}; root_hist[len(roots)]+=1
        N=1+sum(powers[v][2]==f[u] for u,v in product(R,repeat=2)); tau=q+1-N
        counts=[0]*4; ns=[0]*4
        for mask,polys in charts.items():
            k=sum(mask)
            for xyz in product(*[(0,) if inv else R for inv in mask]):
                checks+=1; pt=(*xyz,a,b)
                on=ev(polys[0],pt)==0
                singular=on and all(ev(P,pt)==0 for P in polys[1:4])
                finite=[v for v,inv in zip(xyz,mask) if not inv]
                expected=(k==3 or (k==1 and finite[0]==finite[1] and finite[0] in roots)
                          or (k==0 and len(set(finite))==3 and set(finite)<=roots))
                assert singular==expected
                counts[k]+=on; ns[k]+=singular
                if singular:
                    assert ev(polys[4],pt)!=0
                    hchecks+=1
        assert counts==[q*q-q+tau*tau,3*q,0,1]
        assert sum(ns)==(1+len(roots))**2
        nodes+=sum(ns)
        stratum=[x+y for x,y in zip(stratum,counts)]
        node_stratum=[x+y for x,y in zip(node_stratum,ns)]
    print(q,models,checks,stratum,node_stratum,nodes,hchecks,root_hist)
print('SymPy',s.__version__)
```

Observed exit-zero output (q, models, triples, point strata, node strata, total nodes, Hessian checks, root-count histogram):
```text
3 6 384 [54, 54, 0, 6] [6, 18, 0, 6] 30 30 [2, 3, 0, 1]
9 72 72000 [5832, 1944, 0, 72] [72, 216, 0, 72] 360 360 [24, 36, 0, 12]
SymPy 1.14.0
```

All 72,384 classifications, 390 Hessian checks and 156 model-level assertions passed. These are coefficient models, not isomorphism classes or prevalence estimates.

## Sources and limitations

- Semaev (2004), https://eprint.iacr.org/2004/031 ; author-posted full text https://www.researchgate.net/publication/2869464_Summation_Polynomials_and_the_Discrete_Logarithm_Problem_on_Elliptic_Curves (Section 2 and Theorem 1 inspected; explicit characteristic restriction).
- Dolgachev (2024), https://doi.org/10.1112/blms.13033 (introduction checked; classical odd-characteristic Kummer node geometry as context).
- Karabina (2015), https://arxiv.org/abs/1504.02347 (original abstract checked; auxiliary-variable formulation concerns binary curves).
- SageMath reference, https://doc-gitlab.sagemath.org/html/en/reference/arithmetic_curves/sage/schemes/elliptic_curves/ell_generic.html (short-model restriction in characteristic three).

No conjecture or algorithmic idea advanced. General characteristic-three models, characteristic two, higher arities, external replication, global blowup census and solver costs remain untested. Documentation-only; no CI, real keys, deployed targets, solver benchmarks, performance claims or automatic merge.
