# Point splitting: explicit zeta factors and extension-field census

Date: 2026-12-01. Follow-up to merged #6383 and charter #6204. Read the charter and all six supplementary notes at the preceding merge commit (2f166c507f313d0afd22dcb5e384056eef1e9404); confirmed the preceding note is on the new branch. Bounded PR searches for S3/zeta and point splitting/extension found no matches; no priority claim.

## Proven: explicit rational zeta functions

Let X be the standard (2,2,2) projective S3 surface for a nonsingular short Weierstrass curve E over F_q, characteristic not 2 or 3, and Y its nodal blowup. Let tau=q+1-#E(F_q). Let alpha,beta be the two elliptic Frobenius eigenvalues, so alpha+beta=tau and alpha*beta=q. Previous notes establish #X(F_{q^n})=(q^n+1)^2+(alpha^n+beta^n)^2 for every n and the correction #Y-#X=q^n times the number of rational nodes. Expansion yields

    #X(F_{q^n})=1+q^(2n)+4q^n+alpha^(2n)+beta^(2n).

Applying the formal definition Z(T)=exp(sum_{n>=1} #X(F_{q^n}) T^n/n) gives

    Z_X(T)^(-1) = (1-T)(1-q^2 T)(1-q T)^4
                  * (1-(tau^2-2q)T+q^2 T^2).

The previous node orbit formula gives the fully explicit inverse zeta function for Y: multiply the displayed denominator by

    (1-q T)^16                     if Frobenius fixes all 2-torsion;
    (1-q T)^4 (1-q^2 T^2)^6        if it acts as a transposition;
    (1-q T) (1-q^3 T^3)^5          if it acts as a 3-cycle.

Each resulting denominator has degree 24 (including degree 1 and 1 factors from H^0/H^4 in the usual smooth projective K3 context; no cohomology calculation is used here). The formula is valid even when factors coincide.

## Proven: twist ambiguity is geometric, not merely numerical

For any nonzero d in F_q, write E_d: y^2=x^3+d^2 A x+d^3 B. Direct substitution in the homogeneous S3 formula with the coordinate automorphism [U:V] -> [d U:V] in each factor scales the entire defining equation by d^4. Thus X_E and X_Ed are isomorphic over F_q, not just equal in point counts. The automorphism preserves the reduced singular locus and functoriality of blowup gives Y_E isomorphic to Y_Ed over F_q. In particular quadratic twisting cannot be distinguished by these projective surfaces, regardless of whether tau is zero. This strengthens the previous trace-sign counting observation. No claim about any restricted affine-coordinate domain or solver follows.

## Executed independent small extension-field replay

Node.js v22.16.0, exact arithmetic on base-5 coefficient vectors. rustc was not on PATH; this is a documentation-only replay, not a new implementation in the solver. Tested all three Frobenius orbit types on teaching curves (A,B)=(4,0),(4,1),(1,1) over F5, F25 and F125. Used irreducible polynomials X^2+2 and X^3+X+1 over F5 (the former has no root by the square list, the latter has no root by direct substitution). Direct curve ordinate counts, full affine S3 evaluation, independent affine gradient and one-infinity chart enumeration, then comparison against the base-field trace recurrence and node orbit formula. The two-infinity and triple-infinity strata use the previously proved chart formulas. The Y count is assembled from X plus the proven conic correction, not independently enumerated as a global blowup.

Executed replay:

```js
const assert = require('node:assert/strict');
const mod = x => ((x % 5) + 5) % 5;
for (const [n,poly] of [[1,[0,1]],[2,[2,0,1]],[3,[1,1,0,1]]]) {
  const q=5**n, range=Array.from({length:q},(_,i)=>i);
  const digits=range.map(i=>Array.from({length:n},(_,j)=>Math.floor(i/5**j)%5));
  const encode=d=>d.slice(0,n).reduce((s,v,j)=>s+mod(v)*5**j,0);
  const add=range.map(i=>range.map(j=>encode(digits[i].map((v,k)=>v+digits[j][k]))));
  const mul=range.map(i=>range.map(j=>{
    const d=Array(2*n-1).fill(0);
    for(let a=0;a<n;a++)for(let b=0;b<n;b++)d[a+b]+=digits[i][a]*digits[j][b];
    for(let k=d.length-1;k>=n;k--)for(let l=0;l<n;l++)d[k-n+l]-=d[k]*poly[l];
    return encode(d);
  }));
  const A=(...v)=>v.reduce((x,y)=>add[x][y],0), M=(...v)=>v.reduce((x,y)=>mul[x][y],1);
  const neg=x=>M(4,x), sub=(x,y)=>A(x,neg(y)), sq=x=>M(x,x);
  for(const [a,b,tau,k0] of [[4,0,-2,4],[4,1,-2,2],[1,1,-3,1]]){
    assert.notEqual(mod(4*a**3+27*b*b),0);
    const f=x=>A(M(x,x,x),M(a,x),b);
    let E=1, roots=0;
    for(const x of range){const v=f(x);roots+=+(v===0);for(const y of range)E+=+(sq(y)===v);}
    let t0=2,t1=tau;
    for(let j=2;j<=n;j++) [t0,t1]=[t1,tau*t1-5*t0];
    assert.equal(E,q+1-t1);
    const c=k0===4?[16,0,0]:k0===2?[4,6,0]:[1,0,5];
    const expectedNodes=c.reduce((s,v,i)=>s+(n%(i+1)===0?(i+1)*v:0),0);
    assert.equal((1+roots)**2,expectedNodes);
    let affine=0, affineNodes=0;
    for(const u of range)for(const v of range){
      const s=A(u,v), d=sub(u,v), r=M(u,v), aa=sq(d), bb=M(3,A(M(s,A(r,a)),M(2,b))), cc=sub(sq(sub(r,a)),M(4,b,s));
      for(const w of range){
        if(A(M(aa,sq(w)),M(bb,w),cc)!==0)continue;
        affine++;
        const du=A(M(2,d,sq(w)),M(3,A(r,a,M(s,v)),w),M(2,sub(r,a),v),neg(M(4,b)));
        const dv=A(M(3,d,sq(w)),M(3,A(r,a,M(s,u)),w),M(2,sub(r,a),u),neg(M(4,b)));
        const dw=A(M(2,aa,w),bb);
        if(du===0&&dv===0&&dw===0)affineNodes++;
      }
    }
    let oneInf=0, oneInfNodes=0;
    for(const u of range)for(const v of range){
      const d=sub(u,v), beta=M(3,A(M(A(u,v),A(M(u,v),a)),M(2,b)));
      if(sq(d)===0){oneInf++;if(M(2,d)===0&&M(3,d)===0&&beta===0)oneInfNodes++;}
    }
    const X=affine+3*oneInf+1, nodes=affineNodes+3*oneInfNodes+1;
    assert.equal(X,(q+1)**2+t1*t1);assert.equal(affine,q*q-q+t1*t1);
    assert.equal(nodes,expectedNodes);assert.equal(oneInf,q);
    console.log(n,a,b,E,roots,X,nodes,X+q*nodes,q**3);
  }
}
```

Observed exit-zero output (extension degree, A, B, #E, cubic roots, #X, nodes, derived #Y, affine candidate triples):

```text
1 4 0 8 3 40 16 120 125
1 4 1 8 1 40 4 60 125
1 1 1 9 0 45 1 50 125
2 4 0 32 3 712 16 1112 15625
2 4 1 32 3 712 16 1112 15625
2 1 1 27 0 677 1 702 15625
3 4 0 104 3 16360 16 18360 1953125
3 4 1 104 1 16360 4 16860 1953125
3 1 1 108 3 16200 16 18200 1953125
```

All nine model-extension cases passed all seven assertions per case, including nonsingularity. In total 5,906,625 affine candidate triples were evaluated; 48,825 ordered pairs in the one-infinity chart (one representative chart per model-extension). The transposition case acquires all sixteen nodes over F25 and loses the extra rational nodes over F125, while the 3-cycle case acquires all sixteen only over F125 among these three fields. These are exact finite observations, not prevalence or hardness estimates.

## Literature and limitations

- Igor Semaev (2004), Summation polynomials and the discrete logarithm problem on elliptic curves, https://eprint.iacr.org/2004/031 ; author-posted full text https://www.researchgate.net/publication/2869464_Summation_Polynomials_and_the_Discrete_Logarithm_Problem_on_Elliptic_Curves (Section 2 and Theorem 1 checked for normalization, algebraic-closure semantics and recursive resultant).
- Igor V. Dolgachev (2024), K3 surfaces of Kummer type in characteristic two, https://doi.org/10.1112/blms.13033 (publisher introduction checked for the classical odd-characteristic 16-node resolution and product-surface context, not a source of the explicit S3 zeta derivation).
- Koray Karabina (2015), Point Decomposition Problem in Binary Elliptic Curves, https://arxiv.org/abs/1504.02347 (original abstract checked for auxiliary-variable formulation in a distinct setting).
- Standard elliptic Frobenius characteristic polynomial and trace recurrence are used; see also Rene Schoof (1995), Counting points on elliptic curves over finite fields, https://doi.org/10.5802/jtnb.142 (bibliographic record and abstract checked).

No conjectures or untested algorithmic ideas advanced. No independent global blowup census, twist-isomorphism code test, repository CI, higher arity, characteristic 2/3, or solving-degree experiment. No deployed curves, real keys, solver performance, or automatic merge. No literature-wide novelty claim.
