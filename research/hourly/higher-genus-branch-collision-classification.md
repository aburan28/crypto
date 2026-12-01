# Higher-genus representation audit: complete branch-cycle collision classification (run 14)

## Scope and provenance
Read main charter, prior PR result summaries (#6206, #6221, #6252, #6277, #6300, #6328, #6348, #6361, #6382, #6385, #6390, #6395, #6399, #6403), and full diffs of the two immediately preceding torsion notes and the earlier all-degree note. Initial #6206 and latest #6403 confirmed merged. Bounded PR searches for higher-genus and branch-cycle classification found no duplicate of this particular classification. This extends run 13's existence counterexample to a complete characterization, not a discrete-log algorithm.

## Published context (checked December 1, 2026)
- Morgan (2023), https://doi.org/10.1112/plms.12565, Section 5 equation (5.1), Lemma 5.3: even subsets of branch points modulo complement and parity-dependent rational 2-torsion. We use the finite-field specialization from run 13.
- Diem (2006), https://arxiv.org/abs/math/0606607: fixed-genus bound with bounded-degree plane model and cyclic class group. Diem (2011), https://doi.org/10.1090/S0025-5718-2010-02281-1, generalizes the earlier cyclicity restriction; the author explicitly restates the general fixed-genus result in his 2012 introduction. Expected soft-O(q^(2-2/g)) exponents for genera 2,3,4,5 are 1,4/3,3/2,8/5. These are upper bounds at fixed genus, not lower bounds, concrete attack costs or uniform growing-genus bounds.
- Diem (2012), https://jtnb.centre-mersenne.org/articles/10.5802/jtnb.815/ : separate expected soft-O(q) bound for nonhyperelliptic genus-three plane quartics; separate plane-degree theorem assumes a line section of distinct rational points. These assumptions are not established by the synthetic permutation census.
- Recent adjacent work: Pizarro-Madariaga and Riquelme, 2 September 2026, https://arxiv.org/abs/2609.03171, investigates genus-three torsion fields and point counting; not a new fixed-genus index-calculus bound. Borodin and May, 23 August 2025, https://arxiv.org/abs/2508.16886, concerns characteristic-two Weil-polynomial obstructions and curve enumeration, outside this odd-characteristic torsion model. Bounded recent search did not establish a new applicable general complexity theorem. Inspected original author abstracts and Morgan publisher HTML; not complete independent proof audits.

## Proof: exact classification of indistinguishable branch cycle types
Let C be a smooth hyperelliptic curve in odd characteristic, with N=2g+2 branch points, g>=2. Consider abstract partitions A and B of N describing branch Frobenius cycles. For a partition D let r_d(D) count cycles of length d, c_D(n)=sum_d r_d(D) gcd(d,n), and a_D=min_d v2(d) over present cycle lengths. Let k=1+(g mod 2). By run 13 and Morgan's module description, the logarithm of the extension fixed-class count is
    log2 K_D(n)=c_D(n)-2+k * 1[v2(n)<a_D].
The theorem below also applies to an odd-degree model after including the branch point at infinity; such a partition necessarily has a singleton.

**Theorem (proven):** Two distinct partitions have the same fixed-class counts for n=1,...,N, equivalently for every positive n, if and only if after exchanging A and B they differ by precisely one of these replacements:
1. A has minimum 2-adic valuation 1, and contains at least k cycles of length 2. Replace exactly k length-2 cycles by 2k singleton cycles to obtain B.
2. g is odd, A has minimum 2-adic valuation 2, and contains a length-4 cycle. Replace one length-4 cycle by lengths 1,1,2 to obtain B.

All other cycles remain unchanged. In particular every ambiguity class has exactly two members, never three or more.

Proof. The functions G_d(n)=gcd(d,n), d=1,...,N, are linearly independent on n=1,...,N over the rationals. Indeed, gcd(d,n)=sum_(e|d,e|n) phi(e); if sum_d x_d G_d(n)=0, increasing-n divisor inversion gives sum_(e|d) x_d=0 for every e, then decreasing-e inversion gives x_d=0. If a_A=a_B, equality of fixed counts implies c_A=c_B and hence A=B.

Otherwise choose a=a_A>b=a_B. Equality on the prefix implies
    c_B(n)-c_A(n)=k(1[2^b divides n]-1[2^a divides n]).
For h>=1, 1[2^h divides n]=(G_(2^h)(n)-G_(2^(h-1))(n))/2^(h-1), and the indicator for h=0 is G_1. All involved powers of two are <=N. If b>=1, the unique G-basis expansion of the right side has coefficient -k/2^(b-1) at G_(2^(b-1)). But neither A nor B contains a cycle of this length, contradiction. Thus b=0 and
    c_B-c_A=k G_1 + (k/2^(a-1)) (G_(2^(a-1))-G_(2^a)).
The coefficient of G_(2^a) must be integral, so 2^(a-1) divides k. Since k is either 1 or 2, only a=1, or a=2 with k=2, are possible. The unique coefficients are precisely the two replacements in the theorem. Conversely either replacement gives the displayed equality for all n by the indicator identity. The distinct-type collision pairs necessarily consist of one all-even partition and one with odd cycles. For the same a there can be no collision; for distinct positive a there can be no collision by b>=1 contradiction. Two partitions with a=0 cannot collide either. Therefore a profile contains at most one of each kind. QED.

**Negative result:** complete extension torsion counts are not injective, but their ambiguity is strictly limited: the earlier exhibited family is only one of two possible mechanisms. In particular the second mechanism is restricted to odd genus. This is an elementary classification of the permutation model; no literature-wide priority claim.

## Executed independent synthetic census
Enumerate all partitions of N=6,8,10,12 and compare every unordered pair, using the formula for log2 fixed count through N and separately the theorem's replacement predicate. For each colliding type directly enumerate even subsets modulo complement and apply explicit permutation powers, checking the formula. A separate assertion verifies no type is in more than one pair. Exact JavaScript integer arithmetic (rustc not on PATH). No production solver code.

Executed reproduction:
```javascript
function validate(){
  function* partitions(n,lo=1){if(!n)yield [];for(let d=lo;d<=n;d++)for(const t of partitions(n-d,d))yield [d,...t];}
  function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
  function v2(d){let k=0;while(d%2===0){d/=2;k++;}return k;}
  function minv(ds){return Math.min(...ds.map(v2));}
  function profile(ds,g){const N=2*g+2;return Array.from({length:N},(_,i)=>{let n=i+1;return ds.reduce((s,d)=>s+gcd(d,n),-2)+(1+g%2)*Number(v2(n)<minv(ds));}).join(",");}
  function same(a,b){return a.join(",")===b.join(",");}
  function predicted(a,b,g){if(minv(a)<minv(b))[a,b]=[b,a];if(minv(b)!==0)return 0;let k=1+g%2,t=[...a],h=minv(a);
    if(h===1&&t.filter(d=>d===2).length>=k){for(let i=0;i<k;i++)t.splice(t.indexOf(2),1);t.push(...Array(2*k).fill(1));}
    else if(h===2&&k===2&&t.includes(4)){t.splice(t.indexOf(4),1);t.push(1,1,2);}
    else return 0;
    return same(t.sort((x,y)=>x-y),b)?h:0;
  }
  function check(x){if(!x)throw Error("assertion failed");}
  function direct(ds,g){let N=2*g+2,full=(1<<N)-1,perm=[];for(let d of ds){let a=perm.length;for(let i=0;i<d;i++)perm.push(a+(i+1)%d);}
    let masks=[];for(let m=0;m<=full;m++){let p=0;for(let x=m;x;x&=x-1)p^=1;if(!p&&m<(m^full))masks.push(m);}
    let power=Array.from({length:N},(_,i)=>i),out=[];for(let n=1;n<=N;n++){power=power.map(i=>perm[i]);let fixed=0;for(let m of masks){let y=0;for(let i=0;i<N;i++)if(m>>i&1)y|=1<<power[i];if(y===m||y===(m^full))fixed++;}out.push(Math.log2(fixed));}
    check(out.join(",")===profile(ds,g));return masks.length*N;
  }
  let out=[];
  for(let g=2;g<=5;g++){let types=[...partitions(2*g+2)],profiles=types.map(t=>profile(t,g)),pairs=0,first=0,second=0,used=new Set(),checks=0;
    for(let i=0;i<types.length;i++)for(let j=i+1;j<types.length;j++){pairs++;let p=predicted(types[i],types[j],g),eq=profiles[i]===profiles[j];check(Boolean(p)===eq);if(eq){check(!used.has(i)&&!used.has(j));used.add(i);used.add(j);if(p===1)first++;else second++;}}
    for(let i of used)checks+=direct(types[i],g);
    out.push({g,types:types.length,pairs,first,second,directSubsetPowerChecks:checks});
  }
  return out;
}
console.log(JSON.stringify(validate(),null,2));
```
Output:
```json
[
  {
    "g": 2,
    "types": 11,
    "pairs": 55,
    "first": 2,
    "second": 0,
    "directSubsetPowerChecks": 384
  },
  {
    "g": 3,
    "types": 22,
    "pairs": 231,
    "first": 2,
    "second": 1,
    "directSubsetPowerChecks": 3072
  },
  {
    "g": 4,
    "types": 42,
    "pairs": 861,
    "first": 5,
    "second": 0,
    "directSubsetPowerChecks": 25600
  },
  {
    "g": 5,
    "types": 77,
    "pairs": 2926,
    "first": 5,
    "second": 2,
    "directSubsetPowerChecks": 172032
  }
]
```

## Evidence labels and limitations
- Proven: exhaustive symbolic collision classification and sufficiency of the prefix 1..N for equality of all extension profiles in this abstract branch-point model.
- Exact empirical observations: every unordered pair among the enumerated partitions agrees with the classification; direct subset checks independently verify the counts for the colliding types. This is not a census of actual curves.
- Negative result: inversion-fixed count profiles are not complete branch invariants. The ambiguity classes are bounded by two.
- Untested: independent external replay, explicit finite-field Jacobian arithmetic, characteristic two, higher torsion, relation independence and computational complexity implications. No new conjecture or new DLP complexity bound. No deployed curves, real keys, or automatic merge. Repository CI not run.
