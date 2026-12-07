# Higher-genus representation audit: even-degree branch-cycle ambiguity (run 13)

## Scope and provenance
Read main charter and the preceding eleven research notes (earlier notes' scope, proof and limitations sections; full run-12 note). Initial #6206 and latest #6399 are merged. A bounded PR search did not identify a duplicate of this specific even-branch profile counterexample. This extends run 12's odd-degree recovery theorem by testing its boundary, not by developing a discrete-log algorithm.

## Literature and complexity scope
- Diem (2006), https://arxiv.org/abs/math/0606607, gives expected soft-O(q^(2-2/g)) under fixed genus, bounded-degree plane model and cyclic class-group hypotheses. Exponents for genera 2,3,4,5 are 1,4/3,3/2,8/5.
- Important bibliographic correction: Diem's later 2011 paper, https://doi.org/10.1090/S0025-5718-2010-02281-1, states the general fixed-genus bound without the earlier cyclic class-group restriction in its abstract (also explicitly summarized in the introduction of his 2012 paper). The earlier notes' cyclicity restriction describes the 2006 theorem, not the whole subsequent literature. The 2011 publisher page was inaccessible in this run; the abstract reproduction and 2012 author statement were cross-checked, not the entire proof or input model.
- Diem (2012), https://www.numdam.org/articles/10.5802/jtnb.815/ : expected soft-O(q) for nonhyperelliptic genus-three plane quartics; separate fixed-plane-degree result has a split rational line-section hypothesis.
- Morgan (2023), https://doi.org/10.1112/plms.12565, Section 5, Lemma 5.3 and Corollary 5.5 proof: geometric 2-torsion as even subsets of branch roots modulo complementation; parity-dependent rational torsion dimension and cyclic Galois action. Our counting derivation below specializes this established structure to finite fields.
- Derickx and Terao, 19 February 2026, https://arxiv.org/abs/2602.17417 : practical class-group and gonality computation, a different stated task; its abstract does not establish a new fixed-genus DLP bound. Bounded recent search, not an exhaustive literature audit.

## Proof: even-degree extension fixed counts
Let q be odd and C be smooth hyperelliptic with squarefree f of degree N=2g+2. Let ds be the multiset of Frobenius cycle lengths on the branch roots. The geometric 2-torsion module consists of even-cardinality subsets modulo complement. Write c(n)=sum_d gcd(d,n), and let E(n) mean every d/gcd(d,n) is even.

A fixed complement class under Frobenius^n is represented by a subset S such that either F^n S=S or F^n S=S^c. In the first case S is a union of cycles of F^n. If any cycle is odd, precisely half of the 2^c(n) unions have even cardinality; otherwise all do. In the second case membership must alternate around every cycle, possible only if E(n) holds. Each of the 2^c(n) alternating choices has size N/2=g+1, even precisely when g is odd. Divide the total eligible subsets by two, because complementary subsets represent the same class. Thus:
    K(n)=2^(c(n)-2) if E(n) is false;
    K(n)=2^(c(n)-1+(g mod 2)) if E(n) is true.
This is a proof of the finite-field specialization of the known rational torsion description, not a novelty claim for that formula.

## Negative result: complete extension profiles can coincide
For every g>=2 take A consisting of g+1 cycles of length two. Set k=1+(g mod 2). Form B by replacing k of these length-two cycles by 2k singleton cycles. A and B have different cycle types. For even n both powers are the identity, so both K(n)=2^(2g). For odd n, A has c=g+1 and E=true; B has c=g+1+k and E=false. The exponents coincide because k=1+(g mod 2). Therefore K_A(n)=K_B(n) for EVERY positive n. This disproves extension of run 12's injectivity to arbitrary even-degree models. These are abstract Frobenius permutations, not an assertion of matching integral zeta functions. The distinction comes from complement-fixed classes and parity, not computational hardness.

## Executed synthetic validation
Exhaustively enumerate all partitions of 6,8,10,12 and explicit even subsets modulo complement. Check the formula by direct action for n=1..N. Group complete profiles by values at divisors of lcm(1,...,N): sufficient since gcd(d,n) depends only on gcd(n,L) for d|L. Full-profile grouping uses the proven formula; only the n=1..N entries are independently enumerated. The witness family is also checked across all divisor representatives. Exact JavaScript integer arithmetic in the available runtime; rustc not on PATH. No production solver code.

```javascript
function validate(){
 function* partitions(n,lo=1){if(n===0)yield [];for(let d=lo;d<=n;d++)for(const t of partitions(n-d,d))yield [d,...t];}
 function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
 function count(ds,n,g){let c=ds.reduce((s,d)=>s+gcd(d,n),0);let even=ds.every(d=>(d/gcd(d,n))%2===0);return 2**(even?c-1+g%2:c-2);}
 function check(x){if(!x)throw Error("assertion failed");}
 let output=[];
 for(let g=2;g<=5;g++){
 let N=2*g+2,full=(1<<N)-1,L=1;
 for(let i=1;i<=N;i++)L=L*i/gcd(L,i);
 let divisors=[];for(let i=1;i<=L;i++)if(L%i===0)divisors.push(i);
 let profiles=new Map(),types=0,checks=0;
 for(let ds of partitions(N)){
  types++;let perm=[];for(let d of ds){let a=perm.length;for(let j=0;j<d;j++)perm.push(a+(j+1)%d);}
  let masks=[];for(let m=0;m<=full;m++){let parity=0;for(let a=m;a;a&=a-1)parity^=1;if(!parity&&m<(m^full))masks.push(m);}
  check(masks.length===2**(N-2));let power=Array.from({length:N},(_,i)=>i);
  for(let n=1;n<=N;n++){
   power=power.map(i=>perm[i]);let fixed=0;
   for(let m of masks){let t=0;for(let i=0;i<N;i++)if(m>>i&1)t|=1<<power[i];if(t===m||t===(m^full))fixed++;checks++;}
   check(fixed===count(ds,n,g));
  }
  let key=divisors.map(n=>count(ds,n,g)).join(",");profiles.set(key,(profiles.get(key)||0)+1);
 }
 let a=Array(g+1).fill(2),k=1+g%2,b=[...Array(2*k).fill(1),...Array(g+1-k).fill(2)];
 check(divisors.every(n=>count(a,n,g)===count(b,n,g)));
 output.push({g,types,checks,distinctAllExtensionProfiles:profiles.size,ambiguousBuckets:[...profiles.values()].filter(x=>x>1).length,witnessA:a,witnessB:b,oddCount:count(a,1,g),evenCount:count(a,2,g)});
 }
 return output;
}
console.log(JSON.stringify(validate(),null,2));
```

Output:
```json
[
  {
    "g": 2,
    "types": 11,
    "checks": 1056,
    "distinctAllExtensionProfiles": 9,
    "ambiguousBuckets": 2,
    "witnessA": [
      2,
      2,
      2
    ],
    "witnessB": [
      1,
      1,
      2,
      2
    ],
    "oddCount": 4,
    "evenCount": 16
  },
  {
    "g": 3,
    "types": 22,
    "checks": 11264,
    "distinctAllExtensionProfiles": 19,
    "ambiguousBuckets": 3,
    "witnessA": [
      2,
      2,
      2,
      2
    ],
    "witnessB": [
      1,
      1,
      1,
      1,
      2,
      2
    ],
    "oddCount": 16,
    "evenCount": 64
  },
  {
    "g": 4,
    "types": 42,
    "checks": 107520,
    "distinctAllExtensionProfiles": 37,
    "ambiguousBuckets": 5,
    "witnessA": [
      2,
      2,
      2,
      2,
      2
    ],
    "witnessB": [
      1,
      1,
      2,
      2,
      2,
      2
    ],
    "oddCount": 16,
    "evenCount": 256
  },
  {
    "g": 5,
    "types": 77,
    "checks": 946176,
    "distinctAllExtensionProfiles": 70,
    "ambiguousBuckets": 7,
    "witnessA": [
      2,
      2,
      2,
      2,
      2,
      2
    ],
    "witnessB": [
      1,
      1,
      1,
      1,
      2,
      2,
      2,
      2
    ],
    "oddCount": 64,
    "evenCount": 1024
  }
]
```

## Evidence labels and limitations
- Proven: count formula under odd characteristic and even-degree squarefree model; explicit all-extension ambiguity for every g>=2.
- Negative result: even the complete extension inversion profile cannot recover branch-cycle type in general.
- Empirical observation: exact finite census of abstract cycle partitions, not sampled curves. All executed assertions passed.
- Untested: external replay, explicit finite-field curve arithmetic, characteristic two, full integral zeta coincidences, higher torsion, computational complexity implications and repository CI. No conjecture or new complexity claim, no deployed targets or real keys, no automatic merge.
