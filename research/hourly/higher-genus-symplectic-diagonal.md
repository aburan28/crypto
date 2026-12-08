# Higher-genus representation audit: symplectic diagonal invariants (run 16)

## Scope and provenance
Read the main charter, all fourteen preceding follow-up PR summaries, and the complete run-14 and run-15 notes. Initial #6206 and previous #6411 are merged. Bounded searches for higher-genus and symplectic follow-ups did not identify a duplicate of this exact census. This is an abstract permutation-module audit, not an algorithm for discrete logarithms.

## Literature checked December 1, 2026
- Morgan (2023), https://doi.org/10.1112/plms.12565, equation (5.1), identifies geometric J[2] with even branch subsets modulo complement in odd characteristic.
- Morgan (2025), https://doi.org/10.1112/plms.70066, section 8, equation (8.1) and preceding paragraph, explicitly identifies the intersection-parity pairing on that quotient with the Weil pairing. This is the additional published input for this run.
- Diem (2006), https://arxiv.org/abs/math/0606607, earlier fixed-genus theorem with bounded-degree plane model and cyclic class group. Diem (2011), https://doi.org/10.1090/S0025-5718-2010-02281-1, general fixed-genus expected soft-O(q^(2-2/g)) theorem, explicitly restated in the introduction of Diem (2012), https://jtnb.centre-mersenne.org/articles/10.5802/jtnb.815/. For g=2,3,4,5 the exponents are 1,4/3,3/2,8/5. Expectation concerns internal randomization; these are upper bounds at fixed genus, not lower bounds or concrete security estimates. The separate 2012 nonhyperelliptic genus-three plane-quartic bound is expected soft-O(q); the separate general plane-degree result assumes a line section consisting of distinct rational points.
- Recent search: Pizarro-Madariaga and Riquelme (2 September 2026), https://arxiv.org/abs/2609.03171, studies genus-three torsion fields and point counting; not a new classical DLP bound. October 2026 article https://doi.org/10.47974/JDMSC-3081 discusses computational complexity, but its publisher abstract does not establish a new fixed-genus theorem; its subexponential wording must not be conflated with fixed-genus exponents. Bounded search only, not a literature-wide absence proof. Inspected relevant Morgan publisher sections and Diem abstracts/introduction, plus recent abstracts.

## Proven: a pairing-sensitive invariant
Let N=2g+2, W the even-weight subspace of F2^N, U the span of the all-ones vector, and H=W/U. Define B(x,y) as the coordinate dot product mod 2. U is exactly the radical on W, since W is the orthogonal complement of the all-ones vector in the nondegenerate full dot product. Thus B descends to a nondegenerate alternating form on H. For a branch permutation F, define
    D_k(F) = # { x in H : B(x,F^k x)=1 }.
Changing either even-weight representative by the all-ones vector preserves the dot product. If S is symplectic and G=S F S^(-1), then B(Sx,G^k Sx)=B(x,F^k x). Hence D_k is a symplectic conjugacy invariant. Unequal D_k certifies nonconjugacy in Sp; equal counts alone do not certify conjugacy. The sequence is periodic with period dividing the permutation order, so comparing through the lcm of two permutation orders covers every positive k.

## Proven family: involutions from transpositions versus split transpositions
For every g>=2, consider A consisting entirely of g+1 transpositions and B obtained by splitting k=1+(g mod 2) of them into 2k singletons. There is at least one retained transposition. Run 14 proves identical all-extension fixed counts; run 15 proves linear conjugacy. Equivalently both are involutions and their equal fixed dimensions determine the sizes of their Jordan blocks (all blocks have size at most 2). But B(x,F_A x)=0 for every x because every swapped pair contributes twice the same product. For F_B choose an even subset consisting of one singleton and one member of a retained transposition; its dot product with its image is 1. Since F_B is a symplectic involution, its adjoint equals itself and the function x -> B(x,F_B x) is linear: the two cross terms cancel. Being nonzero, it equals 1 on precisely half of H. Thus D_1(A)=0 and D_1(B)=2^(2g-1). This proves an infinite family of linearly conjugate but symplectically nonconjugate abstract branch actions, without claiming literature priority.

## Executed exhaustive finite validation
Exact JavaScript bit arithmetic for N<=12 in the available runtime; rustc not found on local PATH. Enumerate all partitions and every even-subset class. Compute fixed counts and diagonal counts over each full permutation period, checking both representative changes and the final period. Compare all pairs through their common period. No actual curve, solver or key.

```javascript
function* parts(n,lo=1){if(!n)yield [];for(let d=lo;d<=n;d++)for(const t of parts(n-d,d))yield [d,...t];}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function lcm(a,b){return a/gcd(a,b)*b;}
function pop(x){let s=0;for(;x;x&=x-1)s++;return s;}
function audit(ds){
  const n=ds.reduce((a,b)=>a+b), full=(1<<n)-1, period=ds.reduce(lcm,1);
  const perm=[];for(const d of ds){let a=perm.length;for(let i=0;i<d;i++)perm.push(a+(i+1)%d);}
  const xs=[];for(let x=0;x<=full;x++)if(pop(x)%2===0&&x<(x^full))xs.push(x);
  let power=Array.from({length:n},(_,i)=>i),fixed=[],diag=[],checks=0;
  for(let k=1;k<=period;k++){
    power=power.map(i=>perm[i]);let f=0,h=0;
    for(const x of xs){
      let y=0;for(let i=0;i<n;i++)if(x>>i&1)y|=1<<power[i];
      f+=Number(y===x||y===(x^full));
      const b=pop(x&y)%2;
      if(b!==pop((x^full)&y)%2||b!==pop(x&(y^full))%2)throw Error("complement");
      h+=b;checks++;
    }
    fixed.push(f);diag.push(h);
  }
  if(fixed.at(-1)!==xs.length||diag.at(-1)!==0)throw Error("period");
  return {period,fixed,diag,checks};
}
function compare(){
 let out=[];
 for(let g=2;g<=5;g++){
  let ts=[...parts(2*g+2)],rs=ts.map(audit),pairs=[],checks=rs.reduce((s,r)=>s+r.checks,0);
  for(let i=0;i<ts.length;i++)for(let j=i+1;j<ts.length;j++){
    let a=rs[i],b=rs[j],p=lcm(a.period,b.period);
    if(Array.from({length:p},(_,k)=>a.fixed[k%a.period]===b.fixed[k%b.period]).some(x=>!x))continue;
    let diff=[];for(let k=0;k<p;k++)if(a.diag[k%a.period]!==b.diag[k%b.period])diff.push(k+1);
    pairs.push({a:ts[i],b:ts[j],period:p,first:diff[0]??null,values:diff.length?[a.diag[(diff[0]-1)%a.period],b.diag[(diff[0]-1)%b.period]]:[]});
  }
  if(pairs.length!==[2,3,5,7][g-2]||pairs.filter(x=>x.first!==null).length!==[2,3,3,4][g-2])throw Error("unexpected census");
  out.push({g,types:ts.length,checks,pairs});
 }
 return out;
}
console.log(JSON.stringify(compare(),null,2));
```

Observed counts (all assertions passed):
| genus | types | all-extension collision pairs | distinguished by D_k | still equal D_k | class-power checks |
|---|---:|---:|---:|---:|---:|
|2|11|2|2|0|608|
|3|22|3|3|0|7552|
|4|42|5|3|2|81408|
|5|77|7|4|3|838656|
|total|152|17|12|5|928224|

One of the 12 distinguished pairs was already separated by linear Jordan structure in run 15; the other 11 are new certified symplectic nonconjugacies among the 16 linearly conjugate collision pairs. The five pairs that remain equal for every D_k are:
- g=4: (1,1,4,4) / (2,4,4); (1,1,8) / (2,8).
- g=5: (1,1,1,1,4,4) / (2,2,4,4); (1,1,1,1,8) / (2,2,8); (1,1,2,8) / (4,8).

A useful extra witness is genus 5 (1,1,2,4,4) vs (4,4,4), distinguished first at k=2 with counts 512 vs 0. These were linearly conjugate in run 15. The full-period enumeration is exact for these abstract types.

## Evidence labels and limitations
- Proven: symplectic invariance and periodicity, and the transposition family of counterexamples to sufficiency of linear conjugacy.
- Exact finite observations: 152 partitions, 17 collision pairs, 928224 class-power evaluations, 12 pairing distinctions (11 additional to linear comparison); all assertions passed.
- Negative result: the full diagonal-count profile is not injective on branch-cycle types. No claim that the five unresolved pairs are symplectically conjugate.
- Untested: full symplectic conjugacy classification of the five pairs, actual finite-field Jacobians, integral 2-adic structures, external independent replay, repository CI and complexity implications. No new DLP bound, conjecture, solver, deployed curve, real key or automatic merge.
