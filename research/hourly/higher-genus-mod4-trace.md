# Higher-genus representation audit: mod-4 trace rigidity (run 18)

## Scope and provenance
Read the main charter, 16 track PR summaries (including initial #6206), and complete run 16 and run 17 notes. Initial #6206 and preceding #6435 are confirmed merged. Bounded searches for higher-genus and mod-4 titles found no duplicate of this note. Only abstract finite symplectic modules are studied; no deployed curves, keys, or discrete logarithm computation.

## Original literature checked December 1, 2026
- Morgan (2025), https://doi.org/10.1112/plms.70066, sections 2 and 8: mod-2 Weil pairing and even branch subsets modulo complement; publisher text inspected.
- Yelton, https://arxiv.org/abs/1410.2668 (2014 preprint, 2015 publication DOI 10.1016/j.jnt.2014.10.020): in its generic odd-degree characteristic-zero family, identifies the Galois image with a level-two congruence subgroup and describes the 4-division field. The author abstract was inspected. These hypotheses are NOT a finite-field Frobenius realization theorem.
- Yelton (2021), https://doi.org/10.1002/mana.201800244, publisher abstract: number-field congruence subgroup containment under specific discriminant and valuation assumptions. Not a claim about arbitrary Jacobians.
- Diem (2006), https://arxiv.org/abs/math/0606607: bounded-degree model and cyclic degree-zero class group. The general fixed-genus theorem (2011), https://doi.org/10.1090/S0025-5718-2010-02281-1, is explicitly restated in Diem's 2012 introduction, https://jtnb.centre-mersenne.org/articles/10.5802/jtnb.815/. For g=2,3,4,5 the expected soft-O exponents in q are 1,4/3,3/2,8/5. Internal randomization, not average input security. The 2012 nonhyperelliptic genus-three quartic bound is expected soft-O(q); the general fixed plane-degree result uses a distinct rational line section. These are upper bounds, not lower bounds. Author abstracts and indexed 2012 introduction inspected. A bounded recent arXiv/ePrint search found no new applicable fixed-genus classical complexity theorem; not an exhaustive absence claim.

## Proven: exact trace rigidity criterion for abstract lifts
Let J be a unimodular alternating matrix over Z/4, n=2g, and let F be symplectic modulo 2. Fix an odd multiplier mu in {1,3}. Suppose one lift M exists with M^t J M=mu J and reduction F. Let B be the reduced alternating pairing. Define D(F)=#{v:B(v,Fv)=1}, as in run 16 at k=1.

Every lift with the same multiplier and reduction is uniquely M(I+2X), where X ranges over the F2 matrices with X^t Jbar+Jbar X=0. This follows by multiplying by M^{-1} and expanding the pairing equation modulo 4. The trace changes by 2 tr(FX) mod 4. The space of X is isomorphic to symmetric n-by-n matrices by X -> Jbar X, hence has dimension n(n+1)/2. It is spanned by rank-one matrices X_v=v v^t Jbar: symmetric matrices are spanned by the squares of coordinate vectors and their pairwise sums (and Jbar is invertible). For those rank-one directions tr(F X_v)=B(v,Fv).

Therefore the trace is constant on the entire lift fiber if and only if D(F)=0. Otherwise both residues of the required parity occur, each exactly 2^(n(n+1)/2-1) times. This is a linear functional on the full kernel, not an independence assumption or a sampled probability. In particular equality of mod-2 symplectic conjugacy does not force a common mod-4 trace for arbitrary lifts.

## Proven: branch-cycle characterization
For N=2g+2 and H=even subsets modulo complement, B is intersection parity. If the permutation is the identity, or consists entirely of transpositions, B(v,Fv)=0 for every v. In the latter case each swapped pair contributes twice. If a cycle has length at least 3, take the subset consisting of two consecutive labels in that cycle; its image intersects in exactly one label. If all cycles have length at most 2 but both fixed and moved labels exist, take one fixed and one moved label; again the intersection has size one. Thus exactly two partition types per genus have rigid trace. This proof covers every g>=2.

The five remaining conjugate pairs in run 17 all contain cycles of length >=4, so trace is flexible for every member. Their common mod-2 trace is zero (either by conjugacy and direct count, or by noting all have an even number of fixed labels and the quotient removes two trivial composition factors from the permutation representation). For either odd multiplier the possible mod-4 traces for each member are precisely {0,2}. Consequently mod-4 trace alone cannot force these abstract pairs to separate. Different actual Frobenius lifts might still be distinguished; the proof does NOT settle actual J[4] or full mod-4 conjugacy.

## Executed finite validation
Rust compiler was not present on local PATH. Exact JavaScript integer arithmetic was executed twice in V8. The following standalone code is the executed audit (Node replay command is provided, not claimed executed). The chain basis comprises the first n adjacent pairs of N labels; it is independent modulo complement because its representatives omit the last label. Its integral alternating lift J has superdiagonal 1 and subdiagonal -1; the even-dimensional determinant is 1 by recurrence. The final adjacent pair reduces to the sum of even zero-indexed chain vectors. Adjacent transpositions lift as integral symplectic transvections, and the diagonal multiplier matrix alternates 1 and mu. Direct subset permutation checks are independent of matrix multiplication. The rank-one perturbations use all coordinate vectors and their pairwise sums, which span the kernel as proved above, rather than enumerating the exponentially large fiber.

Save the following as audit.js and run node audit.js.
```javascript
function audit() {
 const range=n=>Array.from({length:n},(_,i)=>i);
 const mat=(n,f)=>range(n).map(i=>range(n).map(j=>f(i,j)&3));
 const id=n=>mat(n,(i,j)=>+(i===j));
 const tr=A=>A.reduce((s,r,i)=>s+r[i],0)&3;
 const tp=A=>mat(A.length,(i,j)=>A[j][i]);
 const mul=(A,B)=>mat(A.length,(i,j)=>A[i].reduce((s,x,k)=>s+x*B[k][j],0));
 const eq=(A,B)=>JSON.stringify(A)===JSON.stringify(B);
 const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
 const parity=x=>pop(x)&1;
 const check=(v,msg)=>{if(!v)throw Error(msg);};
 function* parts(n,lo=1){if(!n)yield [];for(let d=lo;d<=n;d++)for(const a of parts(n-d,d))yield [d,...a];}
 const out=[], pairTypes=new Map();
 for(let g=2;g<=5;g++){
  const n=2*g,N=n+2,full=(1<<N)-1;
  const J=mat(n,(i,j)=>j===i+1?1:i===j+1?-1:0);
  const basis=range(n).map(i=>3<<i);
  const unit=i=>range(n).map(j=>+(i===j));
  const vLast=range(n).map(i=>+(i%2===0));
  const T=(v,c)=>mat(n,(i,j)=>+(i===j)+c*v[i]*v.reduce((s,x,k)=>s+x*J[k][j],0));
  const gens=range(n).map(unit);
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)gens.push(range(n).map(k=>+(k===i||k===j)));
  const mask=v=>v.reduce((s,x,i)=>s^((x&1)?basis[i]:0),0);
  let row={g,types:0,rigid:0,flexible:0,lifts:0,perturbations:0,subsetChecks:0};
  for(const ds of parts(N)){
   row.types++;
   let A=id(n),perm=[],off=0;
   for(const d of ds){
    for(let i=0;i<d;i++)perm.push(off+(i+1)%d);
    for(let j=off;j<off+d-1;j++)A=mul(A,T(j===n?vLast:unit(j),1));
    off+=d;
   }
   const image=x=>range(N).reduce((s,i)=>s|(((x>>i)&1)<<perm[i]),0);
   const canon=x=>Math.min(x,x^full);
   for(let j=0;j<n;j++)check(canon(mask(A.map(r=>r[j])))===canon(image(basis[j])),"wrong reduction");
   let D=0;
   for(let x=0;x<(1<<(N-1));x++)if(!parity(x)){D+=parity(x&image(x));row.subsetChecks++;}
   const rigid=D===0;
   check(rigid===(ds.every(x=>x===1)||ds.every(x=>x===2)),"branch criterion");
   row[rigid?"rigid":"flexible"]++;
   const sets=[];
   for(const mu of [1,3]){
    const M=mul(mat(n,(i,j)=>i===j?(i%2?mu:1):0),A);
    const target=mat(n,(i,j)=>mu*J[i][j]);
    check(eq(mul(mul(tp(M),J),M),target),"multiplier");
    row.lifts++;
    const residues=new Set([tr(M)]);
    for(const v of gens){
     const P=mul(M,T(v,2));
     check(eq(mul(mul(tp(P),J),P),target),"perturbed multiplier");
     check(P.every((r,i)=>r.every((x,j)=>(x&1)===(M[i][j]&1))),"perturbed reduction");
     const w=M.map(r=>r.reduce((s,x,i)=>s+x*v[i],0));
     check(((tr(P)-tr(M))&3)===2*parity(mask(v)&mask(w)),"trace formula");
     residues.add(tr(P));row.perturbations++;
    }
    check(residues.size===(rigid?1:2),"trace criterion");
    sets.push([...residues].sort());
   }
   pairTypes.set(ds.join(","),sets);
  }
  out.push(row);
 }
 const pairs=[[[1,1,4,4],[2,4,4]],[[1,1,8],[2,8]],[[1,1,1,1,4,4],[2,2,4,4]],[[1,1,1,1,8],[2,2,8]],[[1,1,2,8],[4,8]]];
 const pairResults=pairs.map(([a,b])=>{const s=pairTypes.get(a.join(",")),t=pairTypes.get(b.join(","));check(eq(s,t)&&s.every(x=>x.length===2),"pair overlap");return {a,b,residues:s};});
 return {out,pairResults};
}
console.log(JSON.stringify(audit(),null,2));
```

Observed output (compact JSON):
```json
{"out":[{"g":2,"types":11,"rigid":2,"flexible":9,"lifts":22,"perturbations":220,"subsetChecks":176},{"g":3,"types":22,"rigid":2,"flexible":20,"lifts":44,"perturbations":924,"subsetChecks":1408},{"g":4,"types":42,"rigid":2,"flexible":40,"lifts":84,"perturbations":3024,"subsetChecks":10752},{"g":5,"types":77,"rigid":2,"flexible":75,"lifts":154,"perturbations":8470,"subsetChecks":78848}],"pairResults":[{"a":[1,1,4,4],"b":[2,4,4],"residues":[[0,2],[0,2]]},{"a":[1,1,8],"b":[2,8],"residues":[[0,2],[0,2]]},{"a":[1,1,1,1,4,4],"b":[2,2,4,4],"residues":[[0,2],[0,2]]},{"a":[1,1,1,1,8],"b":[2,2,8],"residues":[[0,2],[0,2]]},{"a":[1,1,2,8],"b":[4,8],"residues":[[0,2],[0,2]]}]}
```

| genus | types | rigid | flexible | base lifts (both multipliers) | kernel-direction checks | subset checks |
|---|---:|---:|---:|---:|---:|---:|
|2|11|2|9|22|220|176|
|3|22|2|20|44|924|1408|
|4|42|2|40|84|3024|10752|
|5|77|2|75|154|8470|78848|
|total|152|8|144|304|12638|91184|

All checks completed without exception. All five pairs had matching attainable residue sets for both multipliers.

## Evidence classification and limitations
- Proven: trace rigidity criterion conditional on a lift, uniform half-fiber count in the flexible case, branch partition classification, and overlapping attainable traces for all five abstract conjugate pairs. No literature-wide novelty claim.
- Exact finite observations: the counts and residue sets above; no timings or actual Jacobian arithmetic.
- Negative result: arbitrary abstract lifts cannot be identified by mod-2 polarized data plus the multiplier alone; adding a mod-4 trace does not necessarily distinguish the five pairs.
- Untested: realization by actual finite-field Jacobian Frobenius, full mod-4 conjugacy and higher congruence levels, external replication and CI. No conjecture, DLP algorithm, computational complexity improvement, deployed curve, key, or auto-merge.
