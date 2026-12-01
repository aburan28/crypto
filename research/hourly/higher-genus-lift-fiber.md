# Higher-genus representation audit: congruence lift fibers (run 19)

## Scope and provenance
Reviewed the main charter, 17 prior track PR summaries (including initial #6206), and the full run 17 and 18 notes. #6206 and #6444 confirmed merged. Bounded duplicate search for higher-genus lift fibers found no matching note. Only abstract finite symplectic modules are considered; no actual curve, key, transfer or discrete-log computation.

## Literature checked December 1, 2026
- Diem (2006), https://arxiv.org/abs/math/0606607, author abstract: fixed genus, nonsingular curve given by a bounded-degree plane model and cyclic degree-zero class group; expected soft-O(q^(2-2/g)).
- Diem (2011), https://doi.org/10.1090/S0025-5718-2010-02281-1, general fixed-genus theorem, explicitly restated in the introduction of Diem (2012), https://jtnb.centre-mersenne.org/articles/10.5802/jtnb.815/ (publisher abstract and indexed author introduction inspected). For genera 2,3,4,5 the exponents are respectively 1,4/3,3/2,8/5. The 2012 separate nonhyperelliptic genus-three bound is expected soft-O(q); its general plane-degree bound assumes a line section splitting into distinct rational points. Expected time concerns internal algorithm randomness, not average input security. These are upper bounds, not lower bounds.
- Yelton (2014 preprint), https://arxiv.org/abs/1410.2668, author abstract: congruence image and 4-division fields in a generic characteristic-zero odd-degree family over a field containing all 2-power roots of unity. This is not a finite-field realization theorem.
- Pizarro-Madariaga and Riquelme, September 2, 2026, https://arxiv.org/abs/2609.03171, author abstract: genus-three torsion fields and orbit factorization; its O(ell^4) field-of-definition degree bound concerns point counting, not a classical index-calculus runtime. Bounded fresh literature search did not identify an applicable new fixed-genus classical complexity theorem; not an exhaustive absence claim.

## Proven: conjugate abstract lift fibers at all finite 2-power levels
Let J be a fixed unimodular integral alternating matrix of size n=2g. Let F_A,F_B in Sp(J mod 2) be symplectically conjugate by S0. For a fixed odd multiplier mu modulo 2^r define L(F,mu,r) to consist of all matrices M reducing to F with M^t J M=mu J modulo 2^r.

Lemma: every S0 in Sp(J mod 2) lifts to Sp(J mod 2^r). Indeed, suppose S is symplectic modulo q=2^k with k>=1. Choose an integer representative and write E=(S^t J S-J)/q mod 2. E is alternating, so in characteristic two it is symmetric with zero diagonal. Choose Y strictly upper triangular with Y+Y^t=E, and put X=(J mod 2)^(-1)Y. Then S'=S(I+qX) reduces to S modulo q and is symplectic modulo 2q: expansion gives error E+X^t J+JX=E+Y^t+Y=0 modulo 2; the quadratic term vanishes modulo 2q. Induction proves the lemma. The proof uses only unimodularity and alternation, not division by two in F2.

Theorem: conjugation by a symplectic lift S of S0 defines a bijection L(F_A,mu,r) -> L(F_B,mu,r). It preserves the multiplier and has inverse conjugation by S^(-1). Therefore the sets of attainable full symplectic conjugacy classes coincide, as do the sets and uniform-fiber distributions of every conjugacy-invariant statistic, jointly, including characteristic polynomials, traces of powers and fixed module sizes. This is stronger than the trace-only overlap of run 18. Nonemptiness in the chain basis of run 18 follows by first lifting F and multiplying by the diagonal matrix with alternating diagonal entries 1,mu, which has multiplier mu and reduces to identity. More generally a symplectic basis gives the same construction.

Apply to the five explicit F2 conjugacies in run 17: two genus-four and three genus-five pairs. For every r>=1 and every odd multiplier their abstract lift fibers have identical attainable conjugacy classes. No statistic depending solely on abstract conjugacy can be guaranteed to separate these partition types without additional constraints. This does NOT prove that arbitrary two lifts are conjugate, nor that actual Jacobian Frobenius matrices realize all or any prescribed abstract lifts. For example the identity and I+2vv^t J for a primitive v are distinct symplectic lifts of identity modulo 4, and cannot be conjugate since identity is central. No literature-wide priority claim; congruence lifting is standard, the incremental result is its application to the five certified branch-type pairs.

## Executed small synthetic validation
Rust unavailable on local PATH; exact JavaScript integer arithmetic executed in V8. The following standalone code uses the previous fixed witnesses, checks their intertwining in the chain basis, lifts them independently at moduli 4, 8 and 16, then tests every odd multiplier at each modulus. The tests exhibit a conjugate pair per multiplier, not an enumeration of the lift fibers. The theorem, not sampling, supplies the full-fiber statement.

Save as audit.js and run node audit.js (replay command not itself executed).
```javascript
function audit(){
 const W=[
 [[1,1,4,4],[2,4,4],[5,12,20,60,65,192,320,63],[77,215,380,63,197,335,43,60]],
 [[1,1,8],[2,8],[5,12,20,60,68,204,340,3],[77,215,380,123,136,408,343,3]],
 [[1,1,1,1,4,4],[2,2,4,4],[17,48,80,240,257,768,1280,255,3,5],[305,851,1520,255,785,1331,175,240,3,1365]],
 [[1,1,1,1,8],[2,2,8],[17,48,80,240,272,816,1360,15,3,5],[305,851,1520,495,544,1632,1375,15,3,1365]],
 [[1,1,2,8],[4,8],[17,48,80,240,272,816,1360,15,5,12],[177,467,629,1695,1103,831,1360,15,819,1365]]
 ];
 const check=(ok,msg)=>{if(!ok)throw Error(msg)};
 const R=n=>Array.from({length:n},(_,i)=>i);
 const mat=(n,f)=>R(n).map(i=>R(n).map(j=>f(i,j)));
 const id=n=>mat(n,(i,j)=>+(i===j));
 const mod=(x,q)=>(x%q+q)%q;
 const red=(A,q)=>A.map(r=>r.map(x=>mod(x,q)));
 const eq=(A,B)=>JSON.stringify(A)===JSON.stringify(B);
 const tr=A=>mat(A.length,(i,j)=>A[j][i]);
 const mul=(A,B)=>mat(A.length,(i,j)=>A[i].reduce((s,x,k)=>s+x*B[k][j],0));
 const gram=(A,J,q)=>red(mul(mul(tr(A),J),A),q);
 function inv(A,q){
  const n=A.length,T=red(A,q).map((r,i)=>r.concat(id(n)[i]));
  for(let j=0;j<n;j++){
   const k=T.findIndex((r,i)=>i>=j&&r[j]%2===1);check(k>=0,"nonunit pivot");
   [T[k],T[j]]=[T[j],T[k]];
   const a=R(q).find(x=>mod(x*T[j][j],q)===1);
   T[j]=T[j].map(x=>mod(x*a,q));
   for(let i=0;i<n;i++)if(i!==j){const c=T[i][j];T[i]=T[i].map((x,l)=>mod(x-c*T[j][l],q));}
  }
  const B=T.map(r=>r.slice(n));check(eq(red(mul(A,B),q),id(n)),"inverse");return B;
 }
 function lift(A,J,target){
  check(eq(gram(A,J,2),red(J,2)),"initial pairing");
  const n=A.length,Ji=inv(J,2);
  for(let q=2;q<target;q*=2){
   const G=mul(mul(tr(A),J),A);
   const E=mat(n,(i,j)=>{const d=G[i][j]-J[i][j];check(d%q===0,"error divisibility");return mod(d/q,2);});
   check(E.every((r,i)=>r[i]===0)&&eq(E,tr(E)),"alternating error");
   const Y=mat(n,(i,j)=>i<j?E[i][j]:0);
   const X=red(mul(Ji,Y),2);
   const next=red(mul(A,mat(n,(i,j)=>+(i===j)+q*X[i][j])),2*q);
   check(eq(red(next,q),red(A,q))&&eq(gram(next,J,2*q),red(J,2*q)),"lift correction");
   A=next;
  }
  return A;
 }
 const counts={pairs:0,levelPairs:0,conjugateLifts:0,distinctSameFiberControls:0};
 for(const [a,b,u,v] of W){
  const n=u.length,N=n+2,full=(1<<N)-1,J=mat(n,(i,j)=>j===i+1?1:i===j+1?-1:0);
  const basis=R(n).map(i=>3<<i),coord=new Map([[0,0]]),Smap=new Map([[0,0]]);
  for(let i=0;i<n;i++){
   for(const [x,y] of [...coord])coord.set(x^basis[i],y^(1<<i));
   for(const [x,y] of [...Smap])Smap.set(x^u[i],y^v[i]);
  }
  check(coord.size===1<<n&&Smap.size===1<<n&&new Set(Smap.values()).size===1<<n,"bases");
  const perm=(x,ds)=>{let y=0,off=0;for(const d of ds){const mask=(1<<d)-1,z=(x>>off)&mask;y|=(((z<<1)&mask)|(z>>(d-1)))<<off;off+=d;}return Math.min(y,y^full)};
  const fromMap=f=>mat(n,(i,j)=>{const x=coord.get(f(basis[j]));check(x!==undefined,"coordinate");return (x>>i)&1});
  const FA=fromMap(x=>perm(x,a)),FB=fromMap(x=>perm(x,b)),S0=fromMap(x=>Smap.get(x));
  check(eq(red(mul(S0,FA),2),red(mul(FB,S0),2)),"mod2 intertwining");
  counts.pairs++;
  for(const q of [4,8,16]){
   const S=lift(S0,J,q),A=lift(FA,J,q),Si=inv(S,q);
   counts.levelPairs++;
   for(let mu=1;mu<q;mu+=2){
    const D=mat(n,(i,j)=>i===j?(i%2?mu:1):0),M=red(mul(D,A),q);
    const P=red(mul(mul(S,M),Si),q),target=red(J.map(r=>r.map(x=>mu*x)),q);
    check(eq(gram(M,J,q),target)&&eq(gram(P,J,q),target),"multiplier");
    check(eq(red(M,2),FA)&&eq(red(P,2),FB),"reductions");
    check(eq(red(mul(S,M),q),red(mul(P,S),q)),"intertwining");
    counts.conjugateLifts++;
   }
   const I=id(n),T=mat(n,(i,j)=>+(i===j)+(i===0?2*J[0][j]:0));
   check(eq(gram(T,J,q),red(J,q))&&eq(red(T,2),I)&&!eq(red(T,q),I),"distinct same-fiber control");
   counts.distinctSameFiberControls++;
  }
 }
 return counts;
}
console.log(JSON.stringify(audit()));
```
Observed output:
```json
{"pairs":5,"levelPairs":15,"conjugateLifts":70,"distinctSameFiberControls":15}
```
All assertions passed: five prior pairs, fifteen pair/modulus cases, seventy conjugate-lift examples, fifteen distinct same-fiber controls (the identity/transvection example repeated for each pair and modulus). The control is a direct mathematical nonconjugacy proof, not a general conjugacy algorithm.

## Evidence classification and limitations
- Proven: elementary symplectic lifting lemma and conjugacy-class fiber equivalence at every finite 2-power level, conditional on the previously verified mod-2 conjugacy.
- Exact finite observations: above checks, not cryptanalytic timings.
- Negative result: changing the level alone cannot resolve the five ambiguities for unrestricted abstract lifts; this does not settle actual Frobenius lifts.
- Untested: arithmetic realization under curve-specific constraints, Weil polynomial restrictions, distribution of actual Jacobian lifts, external replication and repository CI. No new complexity bound, conjecture, deployed curve, real key, solver or automatic merge.
