# Higher-genus representation audit: zeta-profile support ambiguity (run 8)

## Scope and provenance
Read the main charter and seven preceding results (regime-audit, rational-support, nonbranch-support, degree2-census, degree3-census, generating-series, profile-reciprocity). Confirmed initial #6206 and all seven follow-ups through #6361 merged. Bounded PR searches for higher-genus with zeta, ramification and histogram returned related work, but no duplicate of this specific counterexample. This note concerns mathematical consistency of representation counts only, with no target, solver, key recovery, or performance study.

## Published context
- Diem (2006), https://arxiv.org/abs/math/0606607 : fixed genus g>=2, bounded-degree plane model, cyclic degree-zero class group; expected soft-O(q^(2-2/g)). For genera 2,3,4,5 the exponents are respectively 1,4/3,3/2,8/5. These are upper bounds subject to hypotheses, not lower bounds or concrete costs.
- Diem (2012), https://jtnb.centre-mersenne.org/articles/10.5802/jtnb.815/ : expected soft-O(q) for nonhyperelliptic genus-three plane quartics; the more general plane-degree result has a completely split distinct rational line-section hypothesis.
- Falcone and Filippone (2024), https://doi.org/10.1007/s12095-024-00713-2 : section 1 describes the odd-degree model with rational Weierstrass infinity and reduced Mumford representation.
- Cornelissen (2013), https://doi.org/10.1073/pnas.1217710110 : ordinary zeta functions do not in general determine the curve; equal zeta functions correspond to isogenous Jacobians. Our example specializes this information-loss observation to the reduced-support census; no literature-wide novelty claim.
- Recent adjacent paper: Pizarro-Madariaga and Riquelme, 2 September 2026, https://arxiv.org/abs/2609.03171 : torsion fields and point counting, not a classical DLP complexity result. Bounded recent search also found Tafazolian and Top (28 September 2026), https://doi.org/10.69763/polyjmath.4.3 , on CM Jacobians over Q, not a new finite-field index calculus bound. Source inspection was at author abstract, publisher page and representation-section level, not a full independent proof audit.

## Proof and negative result
The previous note proves that the reduced-degree histogram determines the zeta numerator for smooth odd-degree hyperelliptic models. The converse for *support-refined* histograms fails.

Over F3 consider the smooth genus-two curves
A: y^2=x^5-x^4+x^2+x,
B: y^2=x^5-x^4+x^3+x^2+x.

The exact finite counts below give N1=4 and N2=6 for both, where Nj is the number of projective points over F_(3^j). Newton identities and the genus-two Weil reciprocity determine the same numerator P(t)=1-2t^2+9t^4. Thus both have identical zeta functions and the same canonical reduced-degree profile (1,3,4), with P(1)=8.

Nevertheless their rational finite fiber types differ. A has one split and one ramified fiber; B has zero split and three ramified fibers. With A0=N1-1 and s,r the split and ramified fiber counts, the run-4 identity gives the degree-two fully rational support count A0(A0+1)/2-s-r. This equals 4 for curve A and 3 for curve B, despite identical total reduced counts. The difference follows also from the run-6 rational support generating series. Therefore neither the exact reduced-degree histogram nor the entire ordinary zeta function suffices to recover the split-support histogram in general. This is a negative information-sufficiency result, not a statement about the distribution of sampled relations, their rank, or computational hardness. Only genus two is witnessed here.

## Executed synthetic validation
Local Python 3.13.5 with SymPy, rustc unavailable on PATH. Exhaustively inspected 243 monic quintic coefficient models over F3, of which 162 were squarefree. Grouped the smooth models by the first two exact extension-field point counts; the first pair with different finite rational ramification counts was retained. For those two models independently enumerated all 81 degree-two Mumford pairs each, testing the polynomial congruence and whether the monic quadratic is irreducible. Results:

| Model | N1 | N2 | s | r | split support | nonsplit support |
|---|---:|---:|---:|---:|---:|---:|
| A | 4 | 6 | 1 | 1 | 4 | 0 |
| B | 4 | 6 | 0 | 3 | 3 | 1 |

The following is the code actually executed (the output is given beneath it).

```python
from itertools import product
from sympy import Poly, symbols, gcd
x=symbols('x'); q=3
P=lambda a:Poly(a,x,modulus=q)
F=list(product(range(3),repeat=2))
def mul(a,b): return ((a[0]*b[0]-a[1]*b[1])%3,(a[0]*b[1]+a[1]*b[0])%3)
def ev(cs,a):
    b=(0,0)
    for c in reversed(cs):
        t=mul(b,a); b=((t[0]+c)%3,t[1])
    return b
sq={a:sum(mul(b,b)==a for b in F) for a in F}
seen={}; n=0; pair=None
for c in product(range(3),repeat=5):
    cs=c+(1,); f=P(sum(a*x**j for j,a in enumerate(cs)))
    if gcd(f,f.diff())!=P(1): continue
    n+=1
    vals=[ev(cs,(a,0))[0] for a in range(3)]
    s,r=vals.count(1),vals.count(0)
    n1=1+2*s+r; n2=1+sum(sq[ev(cs,a)] for a in F)
    key=(n1,n2)
    if key in seen and seen[key][0]!=r and pair is None: pair=(seen[key],(r,s,cs),key)
    seen.setdefault(key,(r,s,cs))
print('nonsingular',n,'pair',pair)
for r,s,cs in pair[:2]:
    f=P(sum(a*x**j for j,a in enumerate(cs))); counts=[0,0]
    for a,b,c,d in product(range(3),repeat=4):
        u=P(x*x+a*x+b);v=P(c*x+d)
        if (f-v*v).rem(u).is_zero: counts[int(u.is_irreducible)]+=1
    print(f.as_expr(),r,s,counts)
```

```text
nonsingular 162 pair ((1, 1, (0, 1, 1, 0, 2, 1)), (3, 0, (0, 1, 1, 1, 2, 1)), (4, 6))
x**5 - x**4 + x**2 + x 1 1 [4, 0]
x**5 - x**4 + x**3 + x**2 + x 3 0 [3, 1]
```

The field used for N2 is F3[i]/(i^2+1), irreducible since -1 is not a square in F3. Squarefree f guarantees the congruence excludes repeated ramified points. No timing or group-operation measurements were performed.

## Evidence labels and limitations
- Proven conditional identity: identical ordinary zeta functions imply identical total canonical degree histograms for the stated odd-degree models, but do not generally imply identical support-refined histograms, as witnessed by the exact counterexample.
- Exact observation: both independent counting routes agree for the two small models; the polynomial census is not an isomorphism-class census.
- Negative result: a zeta/cardinality check alone cannot certify support classification.
- Untested: existence of analogous pairs at genera 3,4,5, characteristic two, even-degree models, other fields, subgroup distributions, sampling independence, CI and external replay. No new conjecture or complexity claim. No deployed parameters or real keys.
