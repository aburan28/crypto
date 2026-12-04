# P2 (amortized precomputation): nothing from this angle reaches r^(2/5); exact frontier, and the one primitive that is missing

Date 2026-11-29. Proposer P2 of the idea round (lead (d), `../LEADS_PROTOCOL.md`). Angle: precomputation reused across the r^(2/5) residuals, structured residual choice (coset, arithmetic progression), precomputation charged and bounded by r^(2/5). All lab numbers quoted are `[pcc:unverified]`. Everything labelled "derived" is checkable by hand. Two toy scripts were run (development checks on synthetic p = 100003 and p = 1000003; no EKS, no S3, no admitted run; outputs next to this file).

## 0. Verdict (stated first)

1. **No mechanism from this angle reaches the target.** The target needs a decomposition engine cheaper than generic k-SUM by one factor r^(1/5) per residual. Amortizing over residuals, choosing residuals in a coset or progression, storing advice up to r^(2/5): every one of these is a group-law-only device. A group-law-only device cannot beat Shoup's sqrt(r) for one discrete logarithm, so none can reach total time r^(2/5) (section 3.1). Structured residuals give no coordinate structure at all (section 2).
2. **Best exponent this angle reaches, fully charged:** the one-sided join with a streamed progression of residuals, e = i/(2i-1) for a table of i-fold sums (m = 4, i = 3 gives 3/5 at B = r^(1/5); i = 4 gives 4/7; the limit is 1/2 from above), and, with space held to r^(2/5), e = 3/5 + 2/(5m). Both are at or above 1/2. They are baby-step giant-step with an index-calculus wrapper, not an engine. Ledger in section 4.
3. **The missing primitive, stated once for this angle:** batch membership in a sumset, "which of K residuals lie in Sigma_2(V) + Sigma_2(V)?", in near-linear time in the list size D = B^2 = r^(2/5). Every subquadratic 3SUM technique (FFT, hashing with Balog-Szemeredi-Gowers, bit-sliced convolution) needs an approximately additive map from the group to a small cyclic group, which from coordinates is a partial discrete-logarithm bit. A toy measurement (section 6, F1) shows no such map in the coordinates, with a positive control that sees one when it exists.
4. The only structure of F_p that survives is algebraic (membership polynomials of mu_n or an interval, Semaev systems, small roots). Precomputing those once and reusing them across residuals saves polynomial factors per residual and moves no exponent (section 5).

## 1. The amortized problem, exactly

Notation as `LEDGER.md` section 1: r prime group order, V the factor base of B = r^beta x-coordinates (2B signed points), m summands, mean yield y = 2^m C(B,m)/r, attempts A = max(1, (B+Delta)/y), sparse linear algebra m B^2 field operations in F_r. Residuals R_t = a_t G + b_t Q are chosen by the attacker, so the residual list is any family of known pairs (a_t, b_t).

Amortized form of the problem (target beta = 1/5, m = 4): given V and an on-demand stream of residuals, find about B pairs (t, (v_1..v_4)) with R_t = sum of signed v_i. Equivalent 3-list statement used below: lists S2 = Sigma_2(V) (size D), S2 again, and the residual list U (size T); find (a, a', t) with a + a' = R_t. Expected solutions D^2 T / r, which equals B at T = D = r^(2/5). So the engine is a 3SUM over three lists of size r^(2/5) in the group E(F_p), output size B, with budget Otilde(D) in total. Generic cost D^2.

## 2. Why structured residuals buy nothing

- Points of known representation are exactly the points aG + bQ. Their coordinates are a pseudorandom function of (a, b): any algebraic description of x(R_{a,b}) in (a,b) other than the group law itself would be a discrete logarithm.
- The only structure available on the residual side is therefore translation: R_t = R_0 + tH (a progression) or R_{a,b} on a grid in the lattice Z^2. Translation is the group law, so it is invisible to a coordinate-based test. It does give three real things, all constants or space: the stream is generated at one addition per residual with zero stored space; the stream can be re-enumerated (for a join) at no cost; and R_{t+1} - v = (R_t - v) + H lets the probes for a fixed v run incrementally (still one addition per probe, so no saving in the counted unit).
- Choosing residuals with x(R) in a structured set W (an interval, say) costs p/|W| trials per residual, because x(R_{a,b}) is pseudorandom. Making all five variables of S_5(x_1..x_4, x_R) small to feed a lattice costs that on top of a lattice reach of r^(1/80) per variable at m = 4 (`LEDGER.md` P8). Section 5, M-E.
- Cofactor or small-subgroup cosets: the curve has prime order r, so there is no coset to use. (For a curve with cofactor h the yield rises by h, a constant, `m61` M6.)

## 3. Why the target is out of reach for any group-law-only amortization

### 3.1 The generic floor
A relation phase producing B relations plus linear algebra yields log_G(Q). If the phase used only group additions, equality tests and a membership predicate for V that carries no information about discrete logarithms, the whole algorithm is a generic algorithm for one discrete logarithm. Shoup (1997) gives Omega(sqrt(r)) group operations. Target total r^(2/5) < r^(1/2). So an engine reaching the target must read coordinates and exploit F_p structure beyond the group law and beyond a random-looking V. Precomputation, tables, and residual choice are all within the generic model. This argument is independent of the amortization scheme; it is a necessary condition, not a construction.

(Sharper, same direction: Corrigan-Gibbs and Kogan 2018 prove S T^2 >~ r for discrete log with S words of advice and T operations per instance; the m61 report section 2.2 uses it to price any generic oracle at >= r^(1/5) per query. For the batch problem at D = r^(2/5): a polylog-time membership oracle with advice D would need D >~ r.)

### 3.2 What subquadratic 3SUM would have to use, and why it is unavailable
Known subquadratic 3SUM and 3SUM-indexing methods over structured universes (Gajentaan-Overmars; Baran-Demaine-Patrascu 2008 hashing; Chan-Lewenstein 2015 via Balog-Szemeredi-Gowers; FFT when the universe is about n; Demaine-Vadhan and Goldstein-Kopelowitz-Lewenstein-Porat for the indexing version; Golovnev et al. 2020 for tradeoffs; citations from memory, not checked against the knowledge base) all reduce to one device: a map h from the group to a small cyclic group with h(x + y) - h(x) - h(y) in a small set. In E(F_p) the isomorphism to Z/r is the discrete logarithm, and the natural h is floor(M log(P)/r). By the hidden-number and hardcore-bit results (Boneh-Venkatesan 1996; Boneh-Shparlinski 2001; Fischlin-Schnorr 2000), computing the top bits of log(P) from coordinates with noticeable advantage is as hard as the discrete logarithm. So the engine cannot be the additive-combinatorial kind. Not a proof for every possible h; it is the reason the standard tools do not transplant, and F1 below tests the cheapest family of candidates.

## 4. Mechanisms from this angle with fully charged ledgers

All in units of group additions (GA, one affine addition, about 1 inversion and 3 multiplications in F_p; with the x-only sign handling folded in), hash operations (H), F_p operations, and F_r operations (linear algebra, unpriced native work, to be priced at 0, 0.1 and 1 GAE under AGENTS.md section 5a). B = r^beta, y = (2/3) B^4/r at m = 4, rows needed B + Delta.

### M-A. m = 4, pair table Sigma_2 against the residual stream (the lab pipeline P1 with a progression)
- Setup: B^2 GA (the pair sums), 2B^2 H inserts, space about 2B^2 words.
- Residual stream: T GA (R_t = R_0 + tG, b fixed and nonzero).
- Per residual: about 2B^2 probes of R_t - a over the table entries, 1 GA + 1 H each. Failures cost the same as successes. T = (B + Delta)/y = 1.5 r/B^3 (1 + Delta/B).
- LA: 4 B^2 F_r operations.
- Total: B^2 + 2 T B^2 GA, so r^(1-beta) beyond B^2; with the balance 2 beta = 1 - beta: beta = 1/3, e = 2/3. Space r^(2/3). The progression changes nothing against random residuals (measured theta = 1.00 in X34, `report/REPORT.md`). Constant improvement only (the 1.22x of re-balancing B).

### M-B. One-sided join: table of i-fold sums, residual stream enumerated at zero space (the best this angle gets)
For i < m: table Sigma_i(V); right side enumerates V^(m-i) times the stream. Derived:
- Setup: about (2^i/i!)/2 B^i GA and H inserts (signs, negation quotient), space the same.
- Right side: B^(m-i) T GA/H with T = c_m r / B^(m-1), so B^(m-i) T = c_m r / B^(i-1), independent of m apart from the constant c_m = m!(1+Delta/B)/2^m (m = 4: 1.5).
- LA: m B^2 F_r.
- Time exponent: max(i beta, 1 - (i-1) beta, 2 beta). Balance i beta = 1 - (i-1) beta: beta = 1/(2i-1), **e = i/(2i-1)**; LA 2/(2i-1) is below it for i >= 2.

| i | beta | time exponent | LA exponent | space exponent (table) |
|--:|:--|:--|:--|:--|
| 2 | 1/3 | 2/3 | 2/3 | 2/3 |
| 3 | 1/5 | 3/5 | 2/5 | 3/5 |
| 4 | 1/7 | 4/7 | 2/7 | 4/7 |
| 5 | 1/9 | 5/9 | 2/9 | 5/9 |
| 7 | 1/13 | 7/13 | 2/13 | 7/13 |
| limit | 0 | 1/2 | 0 | 1/2 |

At m = 4, i = 3, beta = 1/5 (the target's own base size): setup (2/3) B^3 = 0.67 r^(3/5) GA; stream T = 1.5 r^(2/5) residuals; right side 2B T = 3 r^(3/5) GA and probes; LA 4 r^(2/5) F_r. Total about 3.7 r^(3/5) GA plus 4 r^(2/5) F_r. Against matched rho, 0.89 r^(1/2): a factor about 4 r^(1/10), about 2^28 at 256 bits. Distance to target: r^(1/5) in time and in space (table B^3 against B^2). Refusals are the failed probe sets, charged in the right-side term. Nothing here is below 1/2.

Space held to r^(2/5): the table is Sigma_m (i = m), the stream is checked by one lookup per residual: space B^m = r^(2/5) forces beta = 2/(5m), T = r^(3/5 + 2/(5m)) lookups, LA r^(4/(5m)): **e = 3/5 + 2/(5m)** (m = 4: 7/10; m = 10: 0.64; limit 3/5). This is baby-step giant-step at S T = r with a relation wrapper.

Claim class: derived exponents, checked by exact rational arithmetic (`P2-frontier-and-polynomial-toy.out`, table above), no lab data.

### M-C. Batch the membership as polynomial arithmetic over F_p (coordinate structure used)
- Setup: P(z) = prod over Sigma_2 of (z - x_a): product tree Otilde(D) F_p; interpolation H(z) of the y-coordinates, Otilde(D). Both charged within r^(2/5).
- Per residual R: test whether some a, b in Sigma_2 satisfy x(a + b) = x_R, i.e. gcd(P(z), P(phi_R(z))) nontrivial where phi_R(z) = ((y_R - H(z))/(x_R - z))^2 - x_R - z. Needs P(phi_R) mod P: modular composition, Otilde(D^((omega+1)/2)) (Brent-Kung 1978) or D^(1+o(1)) only over small fields (Kedlaya-Umans 2011; not applicable to a 256-bit prime field). Output size alone is D.
- Total: T D^(1+) F_p operations, no better than M-A's T D scan; in F_p operations M-A is about 10 F_p per probe, so M-C is not even a constant win.
- Batching K residuals into one composition does not work: the K conditions are "gcd nontrivial" for K distinct polynomials phi_{R_t}, not a linear condition; a product over t of the resultants costs K D. Forming the single eliminant E_4(s) of Sigma_4 has degree 2 D^2 = B^4 = r^(4/5), over budget by r^(2/5).
- For V = mu_n the vanishing polynomial of Sigma_2 at one point costs Otilde(B) by nested resultants (inner Lucas power sum, outer resultant against a^n - 1; as in m61 M4), against B for the plain scan of V with an O(1) membership test: equal. The nested form for Sigma_m costs Otilde(B^(m-1)) per point, worse than the one-sided join for m >= 3.
- Exponent: 2/3 in the m = 4 pair-table regime; nothing new.

### M-D. Parametric reuse of Groebner or lattice work across residuals
- The residual enters S_5(x_1..x_4, x_R) only through x_R, so a comprehensive Groebner system or a parametric lattice basis could be computed once (symbolic in x_R) and specialized per residual.
- Charge: precomputation at least the solving-degree cost of the generic problem, already measured as rising (solving degree 6, 7, 7, then >= 8 at m = 4, N = 8, 12, 16, 20, P5/P6) with N = 16 cells killed by memory; specialization per residual is evaluation of the stored basis, polynomial in the stored size, which grows with the solving degree.
- Lattice side: reach r^(1/80) per variable against the needed r^(1/5) (P8); a parametric basis does not change the reach, which is a property of the polynomial's shape.
- Effect on exponent: saves the per-residual share of a polynomial-degree cost; does not remove the dependence of the solving degree on N = m t. Exponent unchanged. This is the only part of this angle that would matter if some other proposer shows bounded solving degree: it would turn per-residual gamma into specialization cost. Not claimed.

### M-E. Residual filtering to a structured set, then algebraic solve
Filter residuals to x_R in an interval W of length r^(xi): cost r^(1 - xi) per residual, so r^(2/5) residuals cost r^(7/5 - xi) (more than rho for xi < 9/10). The interval makes all five variables small, but the lattice reach (volume r^(1/20) at m = 4, r^(1/3) at m = 2) is far below the base-and-residual volume B^4 |W|. Dead.

### M-F. Multiplier-extended support {[k] v}
Known multipliers k in [1, K] give a support B K with only B unknown columns, yield multiplied by K^m, LA unchanged. Derived exponent with the generic one-sided join: (1 + beta)/2, minimized as beta tends to 0 at 1/2: it degenerates to BSGS (support = all multiples of one point). With algebraic description x([k]v) = f_k(x_v), degree k^2 per variable, the Semaev solve has degree growing as K^2 per variable: polynomial in K, but the solving degree is already the unresolved quantity. No exponent below the generic 1/2.

### M-G. Automorphism or endomorphism multiplicity
j = 0 or 1728 curves give |Aut| = 6 or 4, a constant factor in yield and in rho alike. Elements of the endomorphism ring of a generic ordinary curve act on E(F_p) as integers (pi acts as 1), computable in log r anyway; non-scalar endomorphisms have norm >= about p. Constants only.

## 5. The residual algebraic hook, and what it would need

The only F_p structure known to give a polylog description of a set is: a multiplicative subgroup mu_n (membership x^n - 1), a geometric progression, an interval (vanishing polynomial a falling factorial, evaluated in Otilde(sqrt(L)) by Bostan-Gaudry-Schost, membership O(1)), and low-degree images of these. The engine needs the x-set Sigma_4(V) (size r^(4/5)) to have a polynomial-size straight-line program for its vanishing polynomial. For V = mu_n the nested-resultant construction gives size Otilde(B^3) for Sigma_4 (section 4, M-C), i.e. r^(3/5); the target needs polylog. Precomputation can store such a program only if it is small; the program for Sigma_2 is already as large as the table. So: the missing object is a small circuit for the sumset's vanishing polynomial (a Kaarelson-type structure), and amortization over residuals does not produce one.

## 6. Cheapest falsifiers

**F1 (additive hook in coordinates).** Claim being tested: no approximately additive hash from coordinates (the device 3SUM-speedups need). Toy measurement, run: p = 100003, y^2 = x^3 - 3x + 40, point G of order 12462, 300,000 random pairs per cell, statistic = standardized chi-square of d = h(u) - h(s) - h(t) (mod M) against uniform, u = s + t. Positive control (h = floor(M log/n), needs the logarithm): M = 4: z = 1.2e5; M = 16: z = 3.8e5 (M = 2 is blind by construction, d is uniform for a one-bit carry; the control sees M >= 4). Coordinate hashes h(x) = floor(M (c x mod p)/p), M in {2, 4, 16, 64}, 8 multipliers c each (32 cells): |z| <= 2.41, consistent with uniform. Kill condition for the negative claim: any cell with |z| >> 4 at scale. Script `P2-approx-homomorphism-test.py`, output `.out` (SHA-256 prefixes `01e8625f…` and `5c961adb…`). Limits: one prime, one curve, one cyclic subgroup, a single family of hashes; it does not test x-coordinate hashes of sums of several points, nor non-linear hashes.

**F2 (weak, recorded).** Vanishing polynomial of Sigma_2 over an interval base, p = 1000003, B = 30, 45, 60 (D = 182, 506, 992): all D + 1 coefficients nonzero, Berlekamp-Massey linear complexity D/2 (92, 254, 497), identical to a random set and an interval set of the same size. This is weak evidence because the interval control also has maximal complexity; it only rules out sparsity and a short coefficient recurrence. Script `P2-frontier-and-polynomial-toy.py`.

**F3 (the decisive one, not run).** Replace the scan in M-A with any candidate membership structure and measure the per-residual counted cost against D = 2^14 .. 2^22 (C4 of `LEDGER.md` section 7); the measured exponent was theta = 1.00 for the table (X34). A fitted theta below 1 with preprocessing at most Otilde(D), on a ladder of at least four primes, would falsify section 0 items 1 and 3. Desk version: a polylog-size circuit for the Sigma_2 vanishing polynomial at p about 2^20, B = 64 (D about 8000), verified by evaluating it at 10^4 random points.

## 7. Assumptions

1. The factor base is a set of x-coordinates with O(1) membership; its dlogs are unknown (the usual IC setting), and the discrete logarithm of V carries no information visible from coordinates (random-subset behaviour).
2. Shoup's generic bound applies to a pipeline whose group access is addition, equality and the V-membership predicate (section 3.1). A V that is not random-looking (a subgroup of F_p^*) is exactly the structure the engine would have to exploit; nothing here shows it can.
3. Yield y = 2^m C(B,m)/r is geometry invariant (KN-FIND-007, `LEDGER.md` K6).
4. Linear algebra is sparse Wiedemann, m B^2 operations in F_r.
5. Delta about 10 extra rows; constants indicative, exponents are the claim.
6. Sources of the lab figures are the six files named in the task, read in full (R10 and the m61 report in part: the m61 sections 0, 1, 2, 4, 6 and R10 to the Kaarelson sections); the knowledge base (`research-kb`) is not available in this runtime, so no `source_id` and no novelty claim: the frontier in section 4 is textbook meet-in-the-middle and is stated as such.

## 8. Prior art

Shoup, Lower bounds for discrete logarithms (EUROCRYPT 1997); Corrigan-Gibbs and Kogan, The discrete-logarithm problem with preprocessing (EUROCRYPT 2018); Bernstein and Lange, Non-uniform cracks in the concrete (ASIACRYPT 2013; preprocessing rho at r^(2/5) per target with r^(1/5) advice, precomputation r^(3/5)); Schroeppel and Shamir (1981); Wagner, a generalized birthday problem (CRYPTO 2002); Erickson, lower bounds for linear satisfiability problems; Gajentaan and Overmars (3SUM); Baran, Demaine, Patrascu (subquadratic 3SUM, 2008); Chan and Lewenstein (clustered integers and 3SUM, STOC 2015); Golovnev, Guo, Horel, Park, Vaikuntanathan (3SUM with preprocessing, STOC 2020); Boneh and Venkatesan (hidden number problem, 1996); Boneh and Shparlinski (hard-core bits for elliptic curve Diffie-Hellman, 2001); Fischlin and Schnorr (2000); Semaev (summation polynomials, 2004); Gaudry (2009), Diem (2011); Petit, Kosters, Messeng (PKC 2016, tower bases); Joux and Vitse (ePrint 2010/157); Coppersmith (1996) and Howgrave-Graham; Brent and Kung (1978); Kedlaya and Umans (2011); Bostan, Gaudry, Schost (2007, factorial mod p); lab: `LEDGER.md` P1 P5 P6 P8 P9 P10, `m61_p25_ic_20261129` sections 2 and 4, the Kaarelson engine of R10 (a p^(o(1)) engine conditional on a counting network, never run). Citations from memory; not checked against the knowledge base.

## 9. Bottom line for the round

- This angle supplies no engine. Its best exponent is the generic one-sided join, i/(2i-1) (3/5 at the target's base size), above rho.
- The same missing factor r^(1/5) sits in every amortized form: D per residual at m = 4 (target polylog), B^3 per residual at m = 5 (target B), B^3 at m = 6 (target B^2).
- Any surviving proposal from another angle should be asked this amortization question: can its per-residual saving be paid once in Otilde(r^(2/5)) and then reused for the 4 B to r^(2/5) residuals? Only a parametric (symbolic in x_R) algebraic object of size at most r^(2/5) qualifies; its size is the solving degree or the circuit size of the sumset polynomial, which are the open quantities.
