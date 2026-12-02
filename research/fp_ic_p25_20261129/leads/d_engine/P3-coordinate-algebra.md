# P3-coordinate-algebra: sub-box small-root decomposition engine, and why the coordinate algebra of F_p stops at degree

Date 2026-11-29. Proposer P3, angle "coordinate algebra of F_p itself" (idea round (d) of `../LEADS_PROTOCOL.md`).
Every lab number is `[pcc:unverified]`. Nothing was run in this session: every figure below is a derivation from the relayed ledger, X1 and the m61 report, each checkable by hand (labelled "derived"). Prior art is cited from memory and is unverified. research-kb was not called (no such tool in this runtime), so there is no `source_id` and **no novelty claim is made**.

## 0. Verdict

**Nothing from this angle reaches r^(2/5), and nothing from it beats the lab baseline r^(2/3).**

- The one F_p structure that gives polylog-time decisions about *small* x is the archimedean one: F_p = Z/p carries an ordering and a size, so "x in an interval of length B" is a lattice (small-root) condition. A generic group has no coordinates, no ordering and no polynomial relation to exploit; that is exactly why Corrigan-Gibbs-Kogan applies to it and not to this.
- The best concrete mechanism is the **sub-box Coppersmith decomposition engine** (section 1). Its full ledger gives total time **p^(5/6)** at m = 2, B = p^(1/6), and p^(11/12), p^(77/80) at m = 3, 4 (derived). That is above rho (1/2), above the pair-table baseline (2/3), and above the target (2/5).
- The gap has one exact name: a small-root step needs an *effective modular degree* of at most 5/m (m = 4: 5/4, i.e. essentially linear; m = 5: 1), and the summation polynomial has degree 2^(m-1). No F_p-rational coordinate makes the group law affine (section 4).
- Second mechanism checked and killed: Strassen-Pollard fast products over an interval base (section 5). It gives one genuinely sublinear step (one variable in O~(sqrt B)) but the m-variable decision costs O~(B^(m/2)), the generic k-SUM cost; at m = 4 it is the pair-spectrum scan (theta = 1) again.
- One arithmetic correction to LEDGER.md P8 (section 6): its "total over B relations" appears to count the factor B twice. The corrected exponents are 5/6, 11/12, 77/80, not 1, 23/24, 39/40. Conclusion unchanged.

## 1. The mechanism (sub-box Coppersmith engine, "SB-Cop")

**Structure used.** Base V = { P in E(F_p) : x(P) in [1, B] } (integer representatives). Membership is `x <= B`, an archimedean condition. The decomposition condition for R = P_1 + ... + P_m is S_{m+1}(x_1, ..., x_m, y) = 0 mod p with y = x(R) and 0 < x_i <= B (Semaev). This is one modular polynomial equation of degree delta = 2^(m-1) in each unknown, with all unknowns small. That is the exact shape of Coppersmith's small-root problem. The group-theoretic content is only in S_{m+1}; the speedup over enumeration comes only from the size structure of F_p.

**Reach (relayed, LEDGER P8, sweep R4; the lab value at m = 2 and a formula elsewhere).** A lattice built from shifts of S_{m+1} finds every root in a box of volume X_1...X_m <= p^(theta_m), theta_m = 2/((m+1) 2^(m-1)) = 1/3, 1/8, 1/20 for m = 2, 3, 4. Per variable that is p^(1/6), p^(1/24), p^(1/80). (m = 2 matches the classical bivariate bound XY < W^(2/(3 delta)) for bidegree delta = 2; the general-m formula is extrapolated in the ledger and not re-derived here. A symmetric-function re-parametrisation by e_1..e_m, unknown sizes X, X^2, ..., X^m, total degree 2^(m-1), gives the same per-variable reach 2/(m(m+1)2^(m-1)), a consistency check, derived.) Rational-height bases x = a/b with |a|,|b| <= X give the same base size p^(1/d): the invariant is the search volume, not the shape.

**Algorithm.**

Setup (once):
1. Scan x = 1..B, keep x with f(x) = x^3 + a x + b a square (Legendre symbol), solve the square root. Result: about B/2 base points, columns of the relation matrix (signs identified).
2. Choose sub-box width W = p^(theta_m/m). Pick lattice parameters (shift multiplicity k, monomial set); dimension d is a constant that grows as 1/eps^c when the reach is taken to (1 - eps) of the asymptotic value.

Per residual (an attempt):
3. R = aG + bQ with fresh (a, b) (one group addition from the previous residual if (a, b) walk by a known increment). Compute y = x(R).
4. Form F(x_1..x_m) = S_{m+1}(x, y) mod p (O(1) F_p ops at fixed m, coefficients are polynomials in y, a, b).
5. For each of N_box = max(1, (B/W)^m) sub-boxes: substitute x_i = u_i W + t_i with t_i < W, build the shift lattice, run LLL, take m short vectors, compute the common roots by resultants or Groebner on the integer polynomials (they vanish over Z), map back.
6. For each candidate root tuple, verify by group arithmetic (the signed sum equals R) and that each x_i is a base x-coordinate; emit a relation row. Otherwise return "no decomposition in this box".
7. Refusals: "no" is the usual answer; it costs the same LLL call as a "yes". Failures of the algebraic-independence step (m vectors that do not cut out a zero-dimensional ideal) are logged and counted as a false "no" (heuristic loss of yield, never of soundness, because rows are verified).

Linear algebra (once): sparse (Wiedemann or the lab graph collector) on B/2 columns, weight m: O~(m B^2).

**Why this is not generic.** The engine decides "does R lie in V + ... + V" for B^m candidate tuples with N_box = B^m / p^(theta_m) polylog-cost lattice calls, instead of B^(ceil(m/2)) group operations. It uses only that F_p is ordered and that the equation is polynomial of fixed degree. A generic oracle cannot run it: it has no coordinates to bound. (And a generic oracle of this strength would contradict the S T^2 >~ r bound, m61 section 2.2; the engine is not contradicting the bound because the bound is for generic groups, and here the per-query work is the lattice, not group operations. The preprocessing S = B = p^(1/6) at T = polylog would violate S T^2 >= p massively, which is why section 3 finds that the engine simply does not have T = polylog at useful B.)

## 2. Cost ledger

Notation: B = p^beta columns ~ B/2; y_m = probability that a random residual has a decomposition = 2^m C(B',m)/p with B' = B/2 base x-values (KN-FIND-007, derived), so y_m = Theta(B^m / p). Constants (2^m, 1/2 factors, Delta spare rows) never enter an exponent.

| phase | group ops | F_p ops | space | exponent in p |
|---|---|---|---|---|
| setup: scan x = 1..B, square roots | 0 | B * polylog | B | beta |
| per residual: fresh R | 1 | O(1) | O(1) | 0 |
| per residual: N_box lattice calls, each c_LLL = poly(d, log p) | 0 | N_box * c_LLL | O(d^2) | max(0, m beta - theta_m) |
| failures and refusals | same as above: every attempt pays the full N_box calls, a "no" is not cheaper | | | included |
| attempts needed | A = max(1, B/(y_m)) = p / B^(m-1) when y_m < 1 | | | 1 - (m-1) beta |
| verification of candidate roots | O(1) per candidate | O(1) | | negligible |
| linear algebra | | m (B/2)^2 sparse | B | 2 beta |

Total exponent e(beta) = max( beta, 2 beta, [1 - (m-1) beta] + max(0, m beta - theta_m) ).

- For m beta <= theta_m (one sub-box): relation phase p^(1 - (m-1) beta), decreasing in beta; optimum at m beta = theta_m, i.e. beta = theta_m / m.
- For m beta > theta_m: relation phase p^(1 - theta_m + beta), increasing in beta; so the optimum is the same point.

| m | beta* = theta_m/m | relation phase p/B^(m-1) | LA (2 beta) | e (total) |
|--:|:--|:--|:--|:--|
| 2 | 1/6 | 5/6 | 1/3 | **5/6** |
| 3 | 1/24 | 11/12 | 1/12 | 11/12 |
| 4 | 1/80 | 77/80 | 1/40 | 77/80 |

(all derived: 1 - (m-1) theta_m / m.) At the target base size beta = 1/5, m = 4, the same ledger charges N_box = p^(4/5 - 1/20) = p^(3/4) lattice calls per residual and p^(2/5) residuals, p^(23/20) in total. The engine is worse than doing nothing there.

Cost against the lab line: for m = 2 the engine at e = 5/6 sits above the pair-table baseline 2/3 (LEDGER P1) by 1/6, above rho by 1/3, above the target by 13/30. Combining SB-Cop with the materialised table does not help (checked: enumerate g points then call the pair engine costs B^g per residual; scan a table over one half and use the lattice on the other costs table-scan times lattice; in every combination the exponent is at least 2/3, derived in my working, not a lab result).

## 3. The exact distance, as a degree condition

For any per-attempt step that is a small-root call on one modular equation of total degree delta in unknowns of total volume V, the heuristic reach is V <= p^(c/delta) with c = O(1). The target needs, per attempt returning all decompositions, N_box = 1 (polylog per attempt) at B = p^(1/5), i.e. V = B^m = p^(m/5). So the required effective degree is delta <= 5c/m: about 5/4 at m = 4 (essentially linear), about 1 at m = 5, below 1 for m >= 6 (derived, constant c ignored). The equation actually available has delta = 2^(m-1) = 8 at m = 4 (or in e_k-coordinates, weighted degree as above). The deficit in the exponent is the factor 16 recorded in the ledger (needed 1/5 per variable, reach 1/80).

Two ways to read it: (i) Coppersmith reach is a lattice (algorithmic) limit, not a counting limit: at V = p^(4/5) the expected number of roots is p^(-1/5), so the *answer* is almost always "none"; the engine fails to certify that fast, it does not miss roots. (ii) Sub-box splitting converts the shortfall into calls at exchange rate 1 call per p^(theta) of volume, which is the p^(1-theta) per-relation wall (section 2).

## 4. Why no F_p coordinate linearises the group law (the real obstruction)

A relation of effective degree about 1 modulo p, with R-independent small-coordinate maps phi_i, would read sum_i phi(P_i) = psi(R) (mod p) with phi: E(F_p) -> F_p additive. Hom(E(F_p), Z/p) = 0 because |E(F_p)| = r is a prime different from p. So no degree-one relation modulo p exists. A degree-one relation modulo r exists only as the discrete logarithm itself (phi = log). Everything between (degree 2^(m-1) from Semaev, or 2 for the three-term collinearity relation; section 1 of the sweep notes) is what Coppersmith reach prices. Auxiliary unknowns do not rescue it: the y-coordinates and chord slopes are full-size (about p) so they cannot be lattice unknowns, and no rational function of small x_i is both small and low degree. This is a heuristic argument (the degree-one case is clean; the intermediate degrees are priced only by the heuristic reach formula), so it is a reason, not a proof. In the extension-field case (Gaudry, Diem) the Frobenius supplies the missing additive structure: F_q is a subfield, membership is x^q = x, linear over F_q. F_p has no such subfield, hence no analogue; this is the lab's earlier conclusion (m61 section 2.3) and it holds here for the archimedean replacement of the subfield.

## 5. Second mechanism, killed: Strassen-Pollard products over the interval

Structure: for an interval base, prod_{i<B} f(i) is computable in O~(sqrt B) field operations (Pollard 1974, Strassen 1976, Bostan-Gaudry-Schost 2007, Costa-Harvey 2014) because consecutive integers give polynomial-matrix shifts. This is a real non-generic coordinate fact: "there is an x_1 in [0,B) with S_3(x_1, x_2, y) = 0" for a given x_2 costs O~(sqrt B), against B for a scan.

Ledger of the best algorithm built on it, decision "R in V + ... + V" as the zero test of the grid product Phi(y) = prod over [0,B)^m of S_{m+1}(i_1..i_m, y):

- m = 2: G(j) = prod_{i<B} S_3(i, j, y) has degree 2B in j; product tree O~(B); then prod_{j<B} G(j) by multipoint evaluation O~(B). Decision in O~(B), equal to the hash scan of V.
- m = 4 as 2 + 2: P(z) = prod_{i,j<B} S_3(i, j, z) of degree 2B^2 (setup O~(B^2), space B^2 coefficients); per query a resultant of P(z) and P(rho_R(z)): O~(B^2) = D. This is the pair-spectrum scan, theta = 1, e = 2/3.
- general m: O~(B^(ceil(m/2))) by nesting, the generic k-SUM time. At odd m the sqrt trick does not combine across dimensions, so the m = 3, 5 costs stay B^2, B^3.

So the interval gives: one variable at O~(sqrt B), two at O~(B), four at O~(B^2) = N^(1/2) with N = B^4 the grid size. The target needs polylog for four variables. Zero-testing is easier than evaluating the product, but nothing here exploits that. Exponent from this mechanism: **2/3 at m = 4 (identical to the baseline)**, with O(B^2) space for P's coefficients.

## 6. Correction to LEDGER.md P8 (derived)

P8 writes "per-relation cost p/B^(m-1) ... total over B relations = p^(1 - (m-2) theta_m / m)". The quantity p/B^(m-1) is the number of attempts for **all** B relations (A = B / y_m, y_m = B^m / p), not per relation (that is p/B^m). Multiplying by B again double counts. With T = polylog the total is p^(1 - (m-1) theta_m / m) = p^(5/6), p^(11/12), p^(77/80) for m = 2, 3, 4. Sweep note R4 already states p^(5/6) at m = 2. The ledger's P8 "about 0.975 at m = 4" becomes 0.9625. Either way the verdict is the same; the correction is offered so the figure that enters any later table is the right one.

## 7. Assumptions

A1. Coppersmith-type reach for S_{m+1} is theta_m = 2/((m+1) 2^(m-1)) in volume (m = 2 lab-confirmed; m >= 3 extrapolated by the ledger).
A2. Algebraic independence of the shortest lattice vectors (the standard multivariate heuristic). Failures are counted as refusals.
A3. Each Legendre test and square root costs polylog F_p operations; c_LLL is a constant at fixed d (it grows as the reach is pushed toward its limit).
A4. Mean yield y_m = 2^m C(B', m)/p (KN-FIND-007), not an assumption about this engine.
A5. Group order r about p; exponents are stated in p and r interchangeably.
A6. Section 4 is a heuristic argument for why a lower effective degree does not exist, not a theorem.

## 8. Prior art (from memory, unverified)

- Coppersmith, small roots of univariate and bivariate modular and integer polynomials (Eurocrypt 1996, J. Cryptology 1997); Howgrave-Graham 1997; Coron 2004, 2007; Blomer-May 2005; Jochemsz-May 2006 (multivariate Newton-polytope shifts).
- Semaev, summation polynomials, ePrint 2004/031; Gaudry, index calculus on abelian varieties, J. Symb. Comp. 2009; Diem, 2011; Faugere-Gaudry-Huot-Renault 2014 and Petit-Quisquater 2012 (binary fields); Joux-Vitse 2010 (n-1 variant); Petit-Kosters-Messeng, PKC 2016 (prime fields, 2-power structured bases, no gain from sparse membership).
- Corrigan-Gibbs and Kogan 2018 (preprocessing S T^2 >~ N); Bernstein-Lange 2013 (preprocessing rho, p^(2/5) per target with p^(1/5) advice).
- Pollard 1974, Strassen 1976, Bostan-Gaudry-Schost 2007, Costa-Harvey 2014 (products over an interval).
- Lab: Kaarelson v2 (sweep R10; counting-engine route, interval base x < p^(1/m), engine past log2 log2 p of about 6e7, never run); LEDGER P5, P7, P8; m61 sections 2.1-2.3 and 6.
- Small-root and lattice attacks on the prime-field summation polynomials have been examined in the lab (S3 falsifier, 192 cells, 0/10 recovery at beta >= 0.20; S4 at dimension 455 did not finish in 5 h 10 min, LEDGER P8). No external source was read this session to compare.

## 9. Cheapest falsifiers

F1 (desk, minutes, exact rationals). Compute the exact Coppersmith/Jochemsz-May lattice exponent for S_3, S_4 and S_5 from their Newton polytopes (shift set = box, multiplicity k = 1..8, determinant versus p^(k * dim) inequality), reporting reach per variable as a function of k. If any exceeds the formula theta_m / m by a factor of 1.5 or more, section 2's exponents move and the 5/6 figure is wrong (it would improve; the verdict "does not reach 2/5" holds until the reach per variable exceeds 1/5 at m = 4, which is 16 times the formula).

F2 (toy measurement, host-local). At p about 2^80, a = -3-type short Weierstrass curve with prime order, S_3 with planted pair x_1, x_2 of size p^(0.17), p^(0.19), p^(0.21) (formula reach 0.167), lattice dimension 60 to 150, 100 trials per cell, A/A on the lattice code, positive control at p^(0.10). Decision wording: "recovery rate r at beta = b" per cell. A recovery rate of at least 0.5 at beta = 0.21 kills the reach formula (the exponent would become 1 - beta, 0.79). The lab's earlier S3 falsifier (0/10 at beta >= 0.20) is the existing evidence on the other side; this adds the 0.17 to 0.19 cells it did not cover (derived from the relayed summary, to be checked against R4).

F3 (counting, instant). Any proposal claiming the target from this angle must state its effective degree: if it needs a reach per variable above 1/(2 m delta) for a single modular polynomial equation of degree delta, it is claiming a small-root bound beyond every published lattice bound for that Newton polytope; the proposal is dead unless it names the new bound.

F4 (for the section 5 mechanism). Measure the grid-product decision at m = 2 and m = 4 (2 + 2) at B = 2^10 to 2^14: the claim is O~(B) and O~(B^2); a measured exponent in B below 1.7 at m = 4 would indicate unexploited structure.

## 10. If this angle were to be pushed further

The only direction with a non-zero chance is a *new* algebraic presentation of "sum of m points equals R" whose modular equation has effective degree at most 5/4 in small unknowns, or a *multi-equation* system whose lattice reach is not governed by one equation's degree. Both are statements about E(F_p) coordinates that the Hom(E(F_p), Z/p) = 0 argument of section 4 says cannot be linear; the intermediate regime (delta between 1 and 2) has no known presentation, and I have none. This proposal makes no exponent claim.
