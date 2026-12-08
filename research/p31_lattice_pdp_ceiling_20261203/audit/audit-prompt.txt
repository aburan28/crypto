ROLE: hostile referee. You are auditing a claimed *negative* result about lattice attacks on the point decomposition problem (PDP) in ECDLP over prime fields. You are not asked for a literature survey and not asked to agree. Your job is to break the result: find a mathematical error, a gap between the claim and the code, a measurement artefact producing a false negative, or a concrete lattice construction that evades the stated family and would matter at the benchmark.

If you cannot break it, say so explicitly and list the strongest attack you tried and why it failed. Do not pad with restatements.

## Benchmark
p = 2147483647 = 2^31 - 1. Curve y^2 = x^3 - 3x + 21, prime-order subgroup n = 2147487637. Factor base V = {x in [1,B]}, B = 1536. Relations from S_4(x1,x2,x3,x_R) = 0 with x_i in V (m = 3). Measured incumbent: 111.191 ms per 1024-target descent, ~104 ms relation budget, relation-stage slope alpha = 0.716 vs rho 0.500.

The claim under audit: lattice small-root methods cannot supply this relation source, by an exponent-level margin, not a constant.

## Claim 1 (univariate)
f in Z[x], degree delta, leading coefficient = 1 mod p, root x0 mod p. Lattice from x^i f^j p^(t-j), 0<=i<delta, 0<=j<=t, dimension N = delta(t+1). After column scaling x -> Xx,
    det = p^(delta*t(t+1)/2) * X^(N(N-1)/2).
Howgrave-Graham condition 2^((N-1)/4) det^(1/N) < p^t/sqrt(N) gives X < p^(1/delta), independent of t.
At delta=4: p^(1/4) = 215.2695; B = 1536; 1536^4 = 5,566,277,615,616 > p.

## Claim 2 (multivariate construction C_t)
f in Z[x1..xn], deg_i f <= delta, coefficient of x1^delta...xn^delta = 1 mod p. Shifts x^a f^j p^(t-j), 0<=j<=t, a in {0..delta-1}^n. N = delta^n (t+1) rows, column m scaled by X^|m|. Leading monomial of (a,j) is a + j*delta; the map is injective; projection onto those N coordinates is triangular with diagonal p^(t-j) X^|a+j delta|; a coordinate projection cannot increase covolume. Hence
    det(L) >= p^(delta^n t(t+1)/2) * X^(delta^n [(t+1) n(delta-1)/2 + n delta t(t+1)/2]).
Substituting into HG with X_i = X and dividing by p^t:
    X^(n(delta-1+delta t)/2) < p^(t/2) 2^(-N/4) sqrt(w)
so the certified box volume is
    prod X_i = X^n < p^( t/(delta-1+delta t) ) -> p^(1/delta) as t -> infinity.
For S_4: delta=4, certified volume < p^(1/4), per-variable beta(t) = t/(9+12t) -> 1/12.
Exact certificate at B: B^12 > p (128 vs 31 bits); LLL guarantee short by 131.0 bits at t=1, 195.2 at t=2, 259.4 at t=3, 387.7 at t=5, 708.2 at t=10, 1348.8 at t=20.

Verified shape of the real polynomial (for several x_R): S_4(x1,x2,x3,x_R) has total degree 12, degree 4 in each variable, full 5x5x5 = 125-monomial box support, leading monomial (4,4,4) with coefficient exactly 1.

## Measurements
Univariate, delta=4, planted roots from actual curve decompositions, coefficients centred mod p, made monic mod p:
  X=100 (< 215.27): 45/60 recovered (t=1..12: 2,6,7,10,10,10 of 10).
  X=1536 (> 215.27): 0/60, at every t.
Multivariate, t in {1,2}, beta in {0.17,0.25,0.3415}, 6 trials per cell, 72 runs: Semaev 0/18 and 0/18; random same-support control 0/18 and 0/18. Every instance passed f(x1,x2,x3) = 0 mod p. Lattice dimensions 128 and 192; ambient 512 and 1728 columns.
Recovery test: unscale each reduced row by X^deg, reconstruct h, evaluate at the planted root over Z, count h(root)=0 with h != 0.
Exact determinant check: the 128x128 and 192x192 leading-monomial projection matrices were built in exact integer arithmetic; det equals the closed form bit-for-bit (16211 and 39486 bits).

## Code under audit (verbatim, Sage/Python)
```python
# lattice construction (multivariate)
def build_lattice(fdict, t, X):
    f_poly = R3({m: c for m, c in fdict.items()})
    rows = []
    for j in range(t + 1):
        fj = f_poly ** j
        for a in ALPHA:                      # ALPHA = [(a,b,c) for a in range(4) for b in range(4) for c in range(4)]
            shift = x1**a[0] * x2**a[1] * x3**a[2] * fj * (P ** (t - j))
            rows.append(shift)
    cols = sorted(set(m for r in rows for m in r.dict().keys()))
    colidx = {m: i for i, m in enumerate(cols)}
    M = []
    for r in rows:
        v = [0] * len(cols)
        for m, c in r.dict().items():
            v[colidx[m]] = int(c) * (X ** (m[0] + m[1] + m[2]))
        M.append(v)
    return M, cols, f_poly

# recovery test
Lr = matrix(ZZ, M).LLL()
for i in range(min(5, Lr.nrows())):
    v = Lr[i]
    h, integral = {}, True
    for j, c in enumerate(v):
        if c:
            m = cols[j]; den = X ** (m[0] + m[1] + m[2])
            if int(c) % den: integral = False; break
            h[m] = int(c) // den
    if not integral: continue
    hh = R3({m: ZZ(c) for m, c in h.items()})
    if int(hh(root[0], root[1], root[2])) == 0 and hh != 0:
        hit

# univariate lattice: rows x^i f^j p^(t-j), i in range(delta), j in 0..t
# coefficients centred: c -> ((c + P//2) % P) - P//2, then multiplied by lc^-1 mod P
```

## Audit questions, in priority order
A1. Is the covolume step correct in the direction used? Projection onto N coordinates of a rank-N row lattice: does covolume(projection) <= covolume(L) hold as used, and is the projection matrix genuinely triangular with the stated diagonal (not merely "triangular after a change of order" that could introduce a unit-determinant factor != 1)? If there is an error, give the corrected determinant.
A2. Is the HG condition applied correctly? The standard sufficient condition includes the number of monomials w and the 2^((N-1)/4) LLL factor; is w handled in a way that is conservative for the *attacker* (i.e. would your correction make the bound looser and by how much)? Does the univariate reduction X^delta < p 2^(-N/4) sqrt(N) actually follow?
A3. Does "certified volume < p^(1/delta)" survive if the attacker uses BKZ, sieving, or a different reduction quality? Quantify the best possible improvement over the LLL guarantee given the determinant, and whether it can close a 131-bit gap at t=1.
A4. Is the measurement capable of a false negative? Specifically: (i) is the unscale-and-evaluate test the right test, or could a genuine Howgrave-Graham vector be missed because only the first 5 reduced rows are examined; (ii) could centred-coefficient reduction or the monic normalisation destroy the planted root; (iii) does the positive control at X=100 actually validate the same code path used at X=1536?
A5. The multivariate control also fails (0/18). Is that evidence for the bound, or evidence that the multivariate harness is broken (so that the 0/18 on Semaev is uninformative)? What single control would settle this, and what result would falsify the claim?
A6. Are there algebraic specialisations of S_4 (symmetry x_i <-> x_j, the resultant factorisation, the 125-monomial box, x_R fixed vs variable) that make the leading-monomial projection degenerate or the determinant bound inapplicable at some x_R? The script asserts lm = (4,4,4) and lc = 1 for several x_R; what is the set of bad x_R and its density?
A7. Does anything about p = 2^31 - 1 (Mersenne, p = 3 mod 4, the specific curve having small |a|,|b|) change the HG arithmetic, e.g. because coefficients of f are much smaller than p and W = max|coeff| X^deg is not ~X^deg?

## Evasion section (mandatory)
Give at most TWO concrete lattice constructions that are NOT in C_t and that a competent attacker would try at this benchmark. For each: the exact lattice (rows, scaling), its dimension at p=2^31 / B=1536, the reason it is outside the C_t determinant argument, the cost in the programme's units, and the first <=1-day experiment with a kill criterion. If you believe none exists, say so and give the single strongest candidate you rejected and the number that killed it.

## Output
1. Verdict: SOUND / SOUND WITH FIXES / BROKEN, one line.
2. Numbered objections, each: severity (fatal / major / minor / nit), the exact claim or code line, the counter-derivation or counterexample, and the fix or test.
3. Evasion section.
4. The strongest attack you could not make work.

Rules: no literature survey, no restating the claim, no vague objections. Every objection must be checkable against the text above. If a number you need is not given, say which number and how it would change the verdict.
