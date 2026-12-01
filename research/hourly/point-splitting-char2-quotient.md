# Point splitting: characteristic-independent quotient census, characteristic-two resolution boundary

2026-12-01. Charter: [point-splitting.md](point-splitting.md). Follow-up to merged #6397 and original #6204 (both verified). Read the main charter and the result sections of the nine supplementary notes, including the latest generalized odd-model note, confirmed present on this branch. Bounded searches for point splitting/quotient, S3/characteristic two and Kummer/orbit identified related work but no matching hourly note; no open point-splitting research PR was returned. Not a literature-wide novelty claim.

## Proven: count identity for the geometric quotient, including characteristic two

Let E be any elliptic curve over F_q, F the q-power Frobenius on geometric points, and K the projective geometric quotient (E x E)/{1,-1}, where negation acts simultaneously on both factors. This is a statement about the quotient, not an identification of a characteristic-two polynomial model with that quotient.

Put A=E(F_q), B={P: F(P)=-P}, and T=A intersect B=E(F_q)[2] (geometric points, not scheme lengths). Write N=|A|, M=|B|, k=|T|. Since F²(P)=P for P in B, both A and B lie in E(F_{q²}).

The geometric points of a finite group quotient are orbits. An orbit of simultaneous negation is rational precisely if Frobenius preserves it; thus every rational orbit has a representative either in A x A or in B x B. Their intersection is T x T, consisting of singleton orbits. Burnside's lemma for the two-element action gives

    #K(F_q) = (N²+k²)/2 + (M²+k²)/2 - k²
             = (N²+M²)/2.

The identical argument for E alone, whose negation quotient is the x-line P¹, gives q+1=(N+M)/2. Writing tau=q+1-N yields M=q+1+tau and therefore

    #K(F_q) = (q+1)²+tau².

All divisions by two in this proof take place in ordinary integers, not in the coefficient field. The proof works in characteristic two as well. It also works over each extension field by replacing q with q^n; the earlier formal inverse-zeta expression for the unresolved count sequence therefore applies to K. No claim is made about a specific characteristic-two summation-polynomial compactification being scheme-isomorphic to K.

The rational orbits admitting rational representatives number (N²+k²)/2. The remaining (M²-k²)/2 rational orbits have only quadratic-extension representatives. These are counts of geometric orbits, not restricted point-decomposition statistics.

## Negative result / scope of the odd-characteristic resolution argument

The numerical unresolved quotient count is characteristic-independent, but the odd-characteristic assertion that all sixteen geometric singularities are ordinary double points cannot be transported to characteristic two. In the ordinary elliptic self-product case the abelian surface is ordinary and the quotient has four geometric D4 singularities; in the supersingular self-product case it is superspecial and has an elliptic singularity, not an A1 node. These are published geometric results (Katsura–Kondo, Theorem 2.14; Lazda–Skorobogatov, introduction), not findings of the finite orbit census. In particular the earlier per-node smooth-conic correction proof does not apply. We make no new resolved-point-count claim here.

## Executed exact synthetic validation

Two nonsingular teaching curves over F2 were used: y²+xy=x³+1 (ordinary) and y²+y=x³ (supersingular). Nonsingularity follows from the affine derivatives (on the first model simultaneous vanishing requires x=y=0, not on the curve; on the second the y derivative is 1), and the usual point at infinity of each Weierstrass cubic is smooth. Enumerated all F4 points and ordered pairs, quotienting by simultaneous negation and testing Frobenius stability directly. No group addition, decomposition search or discrete logs were computed.

The following JavaScript was executed as an inline exact arithmetic replay; rustc was not on PATH, and no new standalone implementation is introduced. F4 is represented by bit coefficients in F2[t]/(t²+t+1).

```javascript
const mul=(a,b)=>{let c=0;for(let i=0;i<2;i++)if((b>>i)&1)c^=a<<i;return c&4?c^7:c};
const sq=a=>mul(a,a), eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
for(const [a1,a3,b] of [[1,0,1],[0,1,0]]){const E=[[-1,-1]];for(let x=0;x<4;x++)for(let y=0;y<4;y++)if((sq(y)^mul(mul(a1,x),y)^mul(a3,y))===(mul(sq(x),x)^b))E.push([x,y]);
const neg=([x,y])=>x<0?[x,y]:[x,y^mul(a1,x)^a3], F=([x,y])=>x<0?[x,y]:[sq(x),sq(y)];
const plus=E.filter(P=>eq(F(P),P)),minus=E.filter(P=>eq(F(P),neg(P))), k=plus.filter(P=>eq(P,neg(P))).length;
const orbits=new Map();for(const P of E)for(const Q of E){const v=JSON.stringify([P,Q]),w=JSON.stringify([neg(P),neg(Q)]);const key=[v,w].sort()[0];if(orbits.has(key))continue;const fp=F(P),fq=F(Q);if((eq(fp,P)&&eq(fq,Q))||(eq(fp,neg(P))&&eq(fq,neg(Q))))orbits.set(key,eq(fp,P)&&eq(fq,Q));}
const lift=[...orbits.values()].filter(Boolean).length, anti=orbits.size-lift;
if(plus.length+minus.length!==6||orbits.size!==9+(3-plus.length)**2||lift!==(plus.length**2+k*k)/2||anti!==(minus.length**2-k*k)/2)throw Error("mismatch");
console.log({a1,a3,b,E4:E.length,plus:plus.length,minus:minus.length,k,candidatePairs:E.length**2,quotient:orbits.size,lift,anti})}
```

Observed exact output, columns in the order shown:

| Model | #E(F4) | N | M | k | Ordered pairs | Rational orbits | Rational-lift orbits | Other rational orbits |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ordinary | 8 | 4 | 2 | 2 | 64 | 10 | 10 | 0 |
| supersingular | 9 | 3 | 3 | 1 | 81 | 9 | 5 | 4 |

All eight scalar comparisons passed across 145 candidate ordered pairs. This is an orbit census, not enumeration of a polynomial model or exceptional resolution fibers. The difference between the two lift counts is a finite observation only.

## Literature and limits

- Igor Semaev (2004), *Summation polynomials and the discrete logarithm problem on elliptic curves*, https://eprint.iacr.org/2004/031 ; author-posted HTML https://www.researchgate.net/publication/2869464_Summation_Polynomials_and_the_Discrete_Logarithm_Problem_on_Elliptic_Curves . Remark 1 specifically gives binary examples even though the principal formula and theorem are presented with characteristic restrictions. Do not interpret the prior odd-characteristic theorem as excluding all binary summation polynomials.
- Koray Karabina (2015), *Point Decomposition Problem in Binary Elliptic Curves*, https://arxiv.org/abs/1504.02347 (original abstract checked; auxiliary-variable formulation is a separate computational question).
- Igor Dolgachev (2024), *K3 surfaces of Kummer type in characteristic two*, https://doi.org/10.1112/blms.13033 (publisher introduction: classical quotient and odd-characteristic nodes).
- Toshiyuki Katsura and Shigeyuki Kondo, *Kummer surfaces and quadric line complexes in characteristic two*, https://arxiv.org/abs/2301.01450 ; https://www.researchgate.net/publication/366874705_Kummer_surfaces_and_quadric_line_complexes_in_characteristic_two (author text Theorem 2.14: characteristic-two singularity classification).
- Christopher Lazda and Alexei Skorobogatov (2023), *Reduction of Kummer surfaces modulo 2 in the non-supersingular case*, https://doi.org/10.46298/epiga.2023.volume7.9657 ; https://arxiv.org/abs/2205.13831 (published record and introduction: wild characteristic-two geometry).
- Alvaro Gonzalez-Hernandez, *The classification of generalised Kummer surfaces in positive characteristic*, https://arxiv.org/abs/2608.21534 (2026-08-21 preprint, abstract checked; the exclusion of supersingular abelian surfaces with wild group action is consistent with the distinction above, not a new summation-polynomial theorem; publication not verified).

No conjecture or solver idea advanced. Scheme identification of the binary polynomial surface, characteristic-two resolution counts, higher arities, restricted systems, independent replication and computational complexity implications remain untested. No repository CI, performance benchmark, deployed curve, real key or automatic merge. The orbit-count proof is elementary and no priority claim is made.
