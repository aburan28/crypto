# P1-structured-base: Lucas-companion elimination over a multiplicative-subgroup base

Date 2026-11-29. Proposer P1, angle "factor base with algebraic structure". Idea round (d) of `../LEADS_PROTOCOL.md`.
Every lab number is `[pcc:unverified]`. The two toy computations in section 6 are local development checks (public synthetic parameters, p about 2e4 to 6e5), not benchmark rows.
research-kb was not reachable in this runtime (no MCP server, `scripts/research-kb` has no binary), so there is no `source_id` and **no novelty claim is made**. Prior art in section 7 is cited from memory and is unverified.

## 0. Verdict

Nothing from this angle reaches r^(2/5). The best concrete mechanism I can state exactly is the **Lucas-companion resultant sieve over mu_B**. It is real and cheap: with B | p-1 and V = {P : x(P) in mu_B}, membership in V costs log B multiplications and no table, and **one summand can be eliminated in polylog time**. It does not help beyond that:

- Two summands are eliminated at cost B (about 24 B multiplications measured), not polylog. The three-way and four-way eliminations cost B^2 and B^3 respectively, no better than generic k-SUM, and for m = 4 worse.
- The target needs a **four-variable joint elimination** ("y in V+V+V+V") at polylog cost at every m = 4, 5, 6 (section 3). This angle has delivered one variable.
- Even a hypothetical polylog **two**-variable elimination would leave m = 4 at r^(2/3) (section 4). The structure that makes membership cheap has to reach all four summands, or the whole 2+2 sumset.
- Best exponent this angle reaches with its full ledger: **2/3 at m = 4** (the materialised pair spectrum, theta = 1), identical to the lab baseline. At the target base size B = r^(1/5) the same ledger costs r^(4/5). The structure buys space (O(B) instead of B^2) and a free membership test, not time.

## 1. The mechanism

**Base.** Take an even d | p-1 with d about r^(1/5) (A1 below). H = mu_d, the d-th roots of unity in F_p. V = { P in E(F_p) : x(P) in H }. About d/2 of the x in H carry a rational point, so |V| is about d, B := |V|. V is a set of explicit curve points, so relations among their logarithms are ordinary index-calculus relations.

**Primitive (a), free membership.** x in H iff x^d = 1: log2 d squarings, no table.

**Primitive (b), one-variable elimination.** Semaev's S_{k+1}(x_1, ..., x_k, y) has degree 2^(k-1) in x_1. For a polynomial Q(x) = lc * prod_i (x - rho_i) of degree n over F_p and even d,

    prod_{xi in mu_d} Q(xi) = lc^d * det(C_Q^d - I)

where C_Q is the companion matrix. Reason: prod_{xi}(xi - rho) = (-1)^d (rho^d - 1) = rho^d - 1 for even d, so the product is lc^d prod_i (rho_i^d - 1) = lc^d det(C_Q^d - I). Cost: n^3 log d multiplications by repeated squaring.

For k = 2, n = 2: write S_3(x_1, x_2, y) = a x_1^2 + b x_1 + c with a, b, c quadratic in x_2 and y. Then

    G_y(x_2) := prod_{xi in H} S_3(xi, x_2, y) = a^d + c^d - V_d(-b, a c),

with V_d the Lucas sequence (alpha^d + beta^d for roots of z^2 - P z + Q). Evaluating G_y at any x_2 costs about 24 multiplications at d = 96 (2.5 log2 d + c; section 6).

**What it decides.** G_y(zeta) = 0 iff there is xi in H with S_3(xi, zeta, y) = 0, i.e. P + Q = +-R' for x(P) = xi, x(Q) = zeta, x(R') = y. For y = x(R') with R' rational there are no twist false positives: if P is a twist point and Q rational then P +- Q is twist, never the rational R'; if both are twist, the sum is twist. So for rational y the test over all of H is exact (constant 2 wasted on twist x in H).

Consequence: "y in V+V" is decided by evaluating G_y at the d points zeta in H, d * polylog(d) multiplications, space O(1). Generic: d hash lookups, space d.

## 2. Algorithm (relation phase at m = 4, base mu_d, all costs charged)

Setup (once, per curve and base):
1. Factor p-1 (known for any practical p); pick an even divisor d in [B_lo, B_hi]; find a generator g of mu_d. Cost polylog(p) group-order-free operations.
2. For each xi in mu_d, one Legendre symbol and, if rational, one square root: d * O(log p) multiplications. Keep V as an explicit list (space B points), with a hash by x.
3. (Table variant) materialise the signed couple spectrum S2 = { +-P +- Q }, D = 2 B^2 entries: 2 B^2 group additions, space D.

Per residual R_t = a_t G + b_t Q (uniform):
4. Table variant: scan s in S2, test x(R_t - s) in X2 by hash. Cost 2 B^2 additions per residual, success or refusal alike. This is the lab's pair-spectrum pipeline unchanged; mu_d adds nothing.
5. Table-free variant: enumerate P1 in V, P2 in V (B^2), and test R_t - P1 - P2 in V+V by the Lucas test of section 1: B * 24 multiplications. Cost 24 B^3 multiplications and a refusal costs the same. Space O(B).
6. Verify every candidate by group replay (a few group operations), as in the lab pipeline.

Relations and linear algebra: rows needed about B + 10; sparse Wiedemann, m B^2 ring operations; large-prime graph optional and exponent-neutral (ledger P4).

## 3. What the target needs from a structured base

Per residual, target time is r^0 (m = 4), B (m = 5), B^2 (m = 6) (LEDGER_REVIEW.md section 2). In each case the decomposition has m summands and the allowed enumeration is m-4 summands (m = 4: none; m = 5: one, cost B; m = 6: two, cost B^2). So **all three targets reduce to the same primitive: decide y in V+V+V+V at cost r^(o(1)) per query** (a four-variable joint elimination). The ledger's "missing factor B" is exactly this.

| j variables eliminated jointly | generic (space) | this mechanism (space O(1)) |
|--:|:--|:--|
| 1 (y in V) | O(1) (hash B) | log B, no table |
| 2 (y in V+V) | B (B) | **B * 24**, no table |
| 3 | B^2 (B) | B^2 * 24 |
| 4 | B^2 (B^2) | B^3 * 24 |
| needed for 2/5 | | **polylog** |

The mechanism gives j = 1 and ties generic at j = 2 up to a constant (and saves space). That is the whole contribution.

## 4. Cost ledger and exponent

Notation: B = r^beta, m = 4, y_mean = 16 C(B,4)/r (KN-FIND-007, base-geometry invariant), attempts A = B / y_mean, LA = m B^2.

| phase | table variant | table-free variant |
|:--|:--|:--|
| setup | 2 B^2 group adds; B log p mults | B log p mults |
| per residual, success | 2 B^2 adds | 24 B^3 mults |
| per residual, refusal | 2 B^2 adds (full scan) | 24 B^3 mults |
| residuals | A = 1.5 r B^(-3) | same |
| relation phase | 3 r B^(-1) adds | 36 r mults (exponent 1) |
| LA | 4 B^2 | 4 B^2 |
| space | 2 B^2 | O(B) |
| exponent | max(2 beta, 1 - beta): beta = 1/3, **e = 2/3**; at beta = 1/5: r^(4/5) | **1** |

So the structured base moves no exponent: table variant 2/3 (identical to the baseline P1 of LEDGER section 3), table-free variant worse.

**Even a polylog two-variable elimination would not help at m = 4.** Suppose "y in V+V" cost r^(o(1)) per query, no table. The 2+2 test then needs the enumeration of (P1, P2) in V^2 and a query each: B^2 per residual, theta = 1, e = 2/3 again. Polylog "y in V+V" is therefore insufficient; polylog "y in V+V+V+V" is the requirement. A two-variable sub-engine of cost B^(1-delta) gives: m = 3, per-attempt B^(2-delta), e = 2/(2+delta) (2/3 at delta = 1, never below the m = 3 floor 1/2); m = 4: no change. Nothing here approaches 2/5.

## 5. Why the structure stops at one variable (obstructions)

1. **The two-variable product is a double resultant with no known compression.** y in V+V iff N(y) := prod_{xi, zeta in H} S_3(xi, zeta, y) = 0, a polynomial of degree 2 B^2 whose root set is the pair spectrum. G_y of section 1 compresses the inner product to an SLP of size O(log d), but G_y has degree about 3d in zeta and is dense modulo zeta^d - 1. Deciding a root in mu_d, i.e. gcd(G_y mod zeta^d - 1, zeta^d - 1), needs all d coefficients: d log^2 d. A faster test would need either a short linear recurrence in the values (G_y(g^i))_i (Berlekamp-Massey linear complexity, section 6: exactly d/2, the random value) or an SLP-aware root-in-subgroup algorithm; none is known to me.
2. **Mixed additive/multiplicative structure.** The condition is "exists P in E(F_p) with x(P) in mu_d and x(R'-P) in mu_d", a function of the additive group E(F_p) restricted by the multiplicative group F_p^*. The toy pair spectrum has no multiplicative structure at all (|S2 cap lam S2| equals the random expectation for every lam in H, section 6), so there is no symmetry to quotient by.
3. **Sumset collapse is the only way to a polylog sumset oracle, and it kills yield.** A set V whose k-fold sumset has a small description (so that "y in V+V+V+V" is polylog) is, in every known case, a subgroup or progression of E: V + V = V or |V + V| = 2|V|. Then the number of distinct decomposable residuals is O(B), not B^4/r-scaled, and relations degenerate. E(F_p) has prime order r, so it has no nontrivial subgroup; subgroups of E(F-bar) (kernels of isogenies, E[n]) are not F_p-rational points of this group. A subfield is the other known compressor (Gaudry-Diem, Joux-Vitse) and F_p has none (m61 REPORT section 2.3).
4. **Galois trick unavailable.** For torsion points on a curve over Q (Ruppert, Beukers-Smyth) one uses (xi, zeta) -> (xi^k, zeta^k), which preserves the curve because Galois acts on the roots of unity and fixes the coefficients. Over F_p, mu_d is inside F_p and the coefficients of S_3(., ., y) are not fixed by xi -> xi^k, so the curve does not map to a curve of the same family.
5. **Miller-type evaluation needs an arithmetic-progression divisor.** The divisor of x^d - 1 on E is the 2d-point set {P : x(P) in H}, not {iP_0}. Weil reciprocity relates the product over div(x^d-1) of a function to the product over the other divisor, but both are d-term products. An arithmetic progression {iP_0} would be Miller-evaluable but its logarithm relation to G is unknown, and membership in {iP_0} is a short-interval discrete log (sqrt cost).
6. **Kummer recursion (x -> x^2).** Pulling the incidence curve back through squaring raises the degree by 4 per level: degree 4^t = d^2 at the top, which is the double-product size. Consistent with the lab's F4 data: solving degree 6, 7, 7, >= 8 at N = 8..20, rising with N (LEDGER K10, P6).
7. **Character sums.** 1_H(x) = (1/k) sum over characters of order dividing k = (p-1)/d, k about r^(4/5) terms; the dual indicator for index-d subgroups has d' = r^(4/5) terms. Not sublinear.
8. **x-line automorphisms.** j = 0 or 1728 give |Aut| = 6 or 4; mu_d with 3 | d (or 2 | d) is closed under the action and S2 is invariant. Folds the base and the table by |Aut| = 6 at best: a constant.

## 6. Toy checks (local, `P1-toy/toy.py`, `P1-toy/bm.py`; `[pcc:unverified]`)

Curve y^2 = x^3 + 3x + 7 over F_p, p = 20161 (B = d = 96) and p = 600577, 617473 (d = 256, 512, 1024). Public synthetic parameters, no security relevance.

- **Identity.** prod_{xi in mu_96} S_3(xi, zeta, y) equals a^d + c^d - V_d(-b, ac) (Lucas chain): 0 mismatches in 300 random (zeta, y).
- **Cost per evaluation.** 2281.5 multiplications per S2-membership test over all zeta in H (d = 96), i.e. 23.8 per zeta: the table-free test costs about 24x a hash lookup per element.
- **Pair spectrum structure.** |V| = 98 signed points, |S2| = 2133 distinct x. For lam in mu_96 the overlap |S2 cap lam S2| divided by its random expectation: 70 of 95 values at 1.0, 23 at 1.1, 2 at 0.9. No multiplicative structure.
- **Value-sequence compressibility.** Berlekamp-Massey linear complexity of (G_y(g^i))_{i < d} for random y: 128, 128, 128 (d = 256); 256, 256, 256 (d = 512); 512, 512, 512 (d = 1024). Exactly d/2 in all 9 trials: the value sequence is not sparse in the DFT domain and has no short recurrence.

These support the statements in section 5, items 1 and 2, and kill the cheapest compression hopes for this base. They do not prove a lower bound.

## 7. Prior art (from memory, unverified, no KB receipt)

- Semaev, "Summation polynomials and the discrete logarithm problem on elliptic curves", ePrint 2004/031 (S_3, the x-line relations).
- Gaudry, J. Symbolic Comput. 44 (2009), and Diem, Math. Comp. 80 (2011): subfield bases and Weil descent.
- Joux-Vitse (ePrint 2010/157 and 2013): the n-1 variant over extensions.
- Petit-Kosters-Messeng, PKC 2016: multiplicative-subgroup and tower bases over prime fields; the lab's measured F4 degree behaviour (LEDGER P5, P6) is the empirical counterpart.
- Corrigan-Gibbs-Kogan 2018 (S T^2 >= r) and Bernstein-Lange 2013 (preprocessing rho): m61 REPORT section 2.2.
- Schroeppel-Shamir 1981 (4-SUM in time B^2, space B).
- Ruppert (1993) and Beukers-Smyth (2002): torsion points on curves; the Galois argument of section 5 item 4 is theirs, in characteristic 0.
- Lidl-Mullen-Turnwald: Dickson polynomials and Lucas sequences; the identity of section 1 is the standard resultant of x^d - 1 with a polynomial, nothing new.
- Kedlaya-Umans (2011): fast modular composition, giving d^(1+o(1)) for the double product but no sublinear bound.
- Kaarelson (R10): the only claimed polylog engine, galactic.
Whether Lucas-type elimination over mu_d has been used in an ECDLP index-calculus ledger before is unchecked.

## 8. Assumptions

- A1. p-1 has an even divisor d in [B/2, 2B] with B = r^(1/5) (or d is a small multiple; a union of cosets of a smaller subgroup works with a constant factor). Most primes do; the chosen p is given by the instance, so this is a real condition.
- A2. The curve is ordinary with prime order r about p; uniform residuals R = aG + bQ.
- A3. d even, so the sign (-1)^d is +1 in section 1.
- A4. y = x(R - a) with R - a rational, so twist false positives do not occur (section 1).
- A5. KN-FIND-007 (yield = domain size / r) for the mu_d base: assumed from the lab's 288-cell result for other bases; not separately measured for mu_d.
- A6. Ledger constants: group addition counted as one op; Lucas multiplication count measured at d = 96 only.

## 9. Cheapest falsifier

The claim to falsify is "a mu_d base lets 'y in V+V' (or any j >= 2 elimination) be decided in o(d) operations." Kills:

1. **Done, supports the negative.** Linear complexity of (G_y(g^i)) is d/2 (section 6); no short recurrence. A sublinear gcd would have shown up as complexity much below d/2.
2. **Desk, 10 minutes.** Count the degree of N(y): 2 B^2 = 2 r^(2/5) against an SLP of size B log B; any claimed sublinear route must produce a polynomial of degree 2 B^2 with an SLP of size o(B). The toy shows the zero set S2 is multiplicatively and (by BM) spectrally unstructured.
3. **Toy measurement that would revive it.** Run the same script for the three-variable and four-variable eliminations (S_4, S_5 with the 4- and 8-dimensional companion power) and compute BM complexity of the value sequence of the **double** product (zeta -> prod over xi of S(xi, zeta, ., y) with a second variable also running over mu_d). Any complexity below d/2 or a nontrivial |S2 cap lam S2| excess would be the first evidence of structure that the single-variable elimination does not show. Both would be minutes at d about 1024.
4. **Kill for the target itself.** If no sublinear four-variable engine exists, the target needs a non-F_p-structure route; this angle's answer would be final.

## 10. Distance to 2/5

Baseline exponent 2/3; this angle 2/3 (table variant) or 1 (table-free); target 2/5. Distance to target 4/15, unchanged. The single new fact is a clean statement of the missing primitive: a polylog (or B^(o(1))) oracle for y in V+V+V+V, of which a mu_d base supplies one summand's worth (and the second at cost B).
