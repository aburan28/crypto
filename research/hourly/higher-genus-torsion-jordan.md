# Higher-genus representation audit: Frobenius Jordan structure versus extension counts (run 15)

## Scope and provenance
Read main charter and the proof/result/limitation summaries of all 13 preceding supplementary notes, plus the complete run-14 classification. Initial #6206 and latest #6407 confirmed merged. Bounded search of higher-genus PRs found no duplicate of the present comparison. This is an audit of abstract finite permutation modules, not a discrete-log algorithm.

## Literature checked December 1, 2026
- Morgan (2023), https://doi.org/10.1112/plms.12565, equation (5.1) and Lemma 5.3: the even-subset quotient model for geometric J[2] in odd characteristic and its rational fixed dimension.
- Diem (2006), https://arxiv.org/abs/math/0606607, earlier cyclic class-group and bounded-degree model theorem. Diem (2011), https://doi.org/10.1090/S0025-5718-2010-02281-1, general fixed-genus expected soft-O(q^(2-2/g)) upper bound, as explicitly restated in the introduction of Diem (2012), https://jtnb.centre-mersenne.org/articles/10.5802/jtnb.815/ . For g=2,3,4,5 the exponents are 1,4/3,3/2,8/5. These are expected over internal randomization, not input-distribution estimates or lower bounds. The separate 2012 nonhyperelliptic genus-three plane quartic bound is expected soft-O(q); the more general plane-degree result assumes a distinct rational line section. None follows from torsion statistics.
- Recent adjacent preprint: Barbulescu, Barcau, Pasol and Turcas (January 23, 2026), https://arxiv.org/abs/2601.17142, concerns Mordell-Weil ranks over Q and implications for quantum algorithms, not a new classical fixed-genus index calculus bound. Bounded recent search found no applicable new classical bound. Source inspection: Morgan relevant section, Diem author abstracts and indexed 2012 introduction, recent preprint abstract; not full proof audits.

## Proven: which extension-profile collisions survive full linear Frobenius structure?
Let N=2g+2, V=F2^N, W=ker(sum), U=span(all-ones vector), H=W/U. Let F permute coordinates according to the branch cycle lengths. Put T=F-I. This model describes geometric J[2] in odd characteristic; the calculations below apply to abstract partitions of N. Run 14 showed that equal extension fixed-count profiles can occur only through mechanism A (replace k=1+(g mod 2) length-two cycles by 2k singletons in an all-even partition of minimum 2-adic valuation 1) or B (replace one length-four cycle by 1,1,2 in an all-multiple-of-four partition, necessarily odd genus).

**Theorem.** For collision pairs of mechanism A, the two induced linear Frobenius maps on H are conjugate over F2. For mechanism B, they are conjugate if N=4 mod 8, and not conjugate if N=0 mod 8. In the latter case only rank(T^3) differs, by one: it is lower for the all-multiple-of-four partition. Thus extension counts, even combined with the characteristic polynomial, need not determine the linear Frobenius conjugacy class. Conversely even the full linear conjugacy class need not determine the branch cycle partition.

Proof. A permutation cycle of length d has a cyclic module with polynomial X^d-1. Its eigenvalue-one primary block has length m_d=2^v2(d). Consequently rank(T^j on V)=sum_d [d-min(j,m_d)], counting cycles with multiplicity. Let m=min m_d. For j>=m, ker T^j contains an odd-weight vector: on a cycle with m_d=m, repeat a length-m pattern containing one 1, an odd number d/m of times. Therefore T^j W=T^j V. Also the all-ones vector is not in T^j V, because its restriction to a minimum cycle is a nonzero fixed vector at the bottom of the length-m primary block, outside the image of the m-th power. Hence rank on H equals rank on V for j>=m.

For mechanism A, the all-even side has m=2, the odd side m=1. Their full-space ranks agree for all j>=2, since the replaced blocks contribute zero there. Rank on H at j=1 agrees by equality of extension fixed counts. For mechanism B, the all-multiple-of-four side has m=4 and the other m=1. Equality of ranks on H at j=1,2 follows from equal fixed counts over the base and quadratic extension (T^2=F^2-I). For j>=4 full-space ranks agree. At j=3 the all-multiple-of-four side has ker T^3 contained in W: T^4=F^4-I, so a kernel vector is periodic with period 4 on each cycle, and T^3=I+F+F^2+F^3 forces the four-entry period sum to be zero. Thus restricting to W decreases rank by one. The all-ones vector lies in T^3 V, e.g. take one 1 per four consecutive coordinates on each cycle. Any such preimage has parity N/4 mod 2, since all preimages differ by even-weight kernel vectors. Passing to H therefore removes one further rank exactly when N/4 is even. The full-space rank on the all-multiple-of-four side exceeds the other by one at j=3 (a length-four block contributes 1, replaced blocks contribute 0). This gives the stated difference.

Finally the non-one primary components of F are unchanged both by the replacements (only powers-of-two cycle lengths change) and by passage V to W/U (the two deleted trivial composition factors are one-primary). The complete ranks of powers of T determine the one-primary Jordan blocks when the non-one component is fixed. Hence equality of those ranks is equivalent to linear conjugacy in these pairs. The characteristic polynomial is identical for both sides: each replacement preserves the full-space polynomial over F2, and passage to H divides by (X-1)^2. This proves the classification. No claim of symplectic conjugacy, integral 2-adic conjugacy or literature-wide priority.

## Executed exhaustive synthetic validation
Enumerated every branch partition of N=6,8,10,12. Compute extension profiles by the run-14 formula; independently enumerate the images of all even-subset classes modulo complement under successive T powers, with no Jordan-form library. Compare every collision pair, testing the theorem's rank-difference prediction. Exact JavaScript bit arithmetic (N<=12); rustc was not on PATH in the local environment. Reproduction below was executed in the available JavaScript runtime. No actual curve or key.

```javascript
function* partitions(n,lo=1){if(!n)yield [];for(let d=lo;d<=n;d++)for(const t of partitions(n-d,d))yield [d,...t];}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function v2(d){let k=0;while(d%2===0){d/=2;k++;}return k;}
function profile(ds,g){return Array.from({length:2*g+2},(_,i)=>{let n=i+1;return ds.reduce((s,d)=>s+gcd(d,n),-2)+(1+g%2)*Number(v2(n)<Math.min(...ds.map(v2)));}).join(",");}
function ranks(ds){let N=ds.reduce((a,b)=>a+b),full=(1<<N)-1,perm=[];for(let d of ds){let a=perm.length;for(let i=0;i<d;i++)perm.push(a+(i+1)%d);}
function step(x){let y=x;for(let i=0;i<N;i++)if(x>>i&1)y^=1<<perm[i];return Math.min(y,y^full);}
let xs=[];for(let x=0;x<=full;x++){let p=0;for(let y=x;y;y&=y-1)p^=1;if(!p&&x<(x^full))xs.push(x);}
let r=[];for(let k=1;k<=N;k++){xs=xs.map(step);r.push(Math.log2(new Set(xs).size));}return r;}
for(let g=2;g<=5;g++){let ts=[...partitions(2*g+2)],ps=ts.map(d=>profile(d,g)),rs=ts.map(ranks),pairs=0,diff=0,ex=[];for(let i=0;i<ts.length;i++)for(let j=i+1;j<ts.length;j++){if(ps[i]!==ps[j])continue;pairs++;let a=ts[i],b=ts[j];if(a.some(d=>d%2))[a,b]=[b,a];let expected=a.every(d=>d%4===0)&&(2*g+2)%8===0;let ds=rs[i].map((v,k)=>v!==rs[j][k]?k+1:0).filter(Boolean);if(ds.join(",")!==(expected?"3":""))throw Error("mismatch");if(expected){diff++;ex.push({a:ts[i],b:ts[j],ra:rs[i],rb:rs[j]});}}
console.log({g,types:ts.length,pairs,diff,steps:ts.length*(2*g+2)*2**(2*g),ex});}
```

Observed:
| genus | types | collision pairs | distinguished by rank powers | class-power applications |
|---|---:|---:|---:|---:|
|2|11|2|0|1056|
|3|22|3|1|11264|
|4|42|5|0|107520|
|5|77|7|0|946176|

All assertions passed. The sole distinguished pair is (1,1,2,4) versus (4,4), with ranks [4,2,1,0,0,0,0,0] and [4,2,0,0,0,0,0,0], respectively. The other 16 collision pairs retain identical rank profiles; the conjugacy conclusion is proof-derived. The synthetic enumeration does not test actual Jacobians, nor does it imply the equality of any integral Weil polynomials.

## Evidence and limitations
- Proven: exact conjugacy boundary conditional on run-14 collision theorem and Morgan's geometric module; characteristic polynomial equality; rank-power difference.
- Exact finite observations: 152 partitions, 17 profile collision pairs, 1,066,016 class-power applications, no assertion failures.
- Negative result: even the entire mod-2 linear Frobenius conjugacy class does not always recover branch cycle type; fixed-point counts and mod-2 characteristic polynomial also do not always recover conjugacy.
- Untested: symplectic conjugacy, higher torsion, actual finite-field Jacobian arithmetic, independent external replay, CI, computational complexity implications. No new conjecture, DLP algorithm, speedup, deployed curve, real key or automatic merge.
