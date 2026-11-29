# R8 literature sweep: prime-field ECDLP index calculus and the p^(2/5) exponent

Reader R8-literature. Read-only except this note. No experiments run. Lab numbers are [pcc:unverified].
Labels: MEASURED (read from a fetched primary text this session), CLAIMED (secondary or abstract-level), DERIVED, OPEN, RECALLED (from memory, not re-fetched; verify before use).

Tooling status: research-kb MCP not reachable (ToolSearch "research-kb" returned no tool; kb_status and search_knowledge not run). Swept by WebSearch/WebFetch plus grep of sibling notes. ePrint 403'd for 2015/1022 and 2017/609 full text and HAL was bot-blocked, so Galbraith-Gaudry and APS full texts were NOT read; only abstracts and search snippets.

No existing R8 note was present at start (ls of sweep/ showed R1-R7, R10 only).

## 1. Headline

- No source found states an exponent p^(2/5) (or r^(2/5)) for prime-field ECDLP. Searches for "2/5" with prime field, summation polynomial, four-sum returned nothing that states it (CLAIMED negative; WebSearch extended).
- In the lab, 2/5 appears only as a DERIVED consequence of the PKM cost model at m=4: relation cost n/B^(m-1), linear algebra B^2, saturation B^m ~ n gives r^(2/(m+1)), i.e. 2/5 at m=4, with a free decomposition oracle (T = r^(o(1))). Source: /home/user/crypto/research/fp_ic_p25_20261129/sweep/R1-techniques-encyclopedia.md:64, :95-101, :199, :233 [pcc:unverified]. The model is PKM Sec 3.2 below, with the m-sum oracle cost T left as a free parameter. So 2/5 is a conditional floor of the model, not a published theorem.
- Every paper surveyed leaves the oracle cost (solving the summation-polynomial system over F_p) open. That cost is exactly what the 2/5 target needs to be p^(o(1)) to p^(1/5).

## 2. Per-paper ledger

### 2.1 Semaev 2004, summation polynomials
- Semaev, "Summation polynomials and the discrete logarithm problem on elliptic curves", IACR ePrint 2004/031. https://ia.cr/2004/031
- Claim: S_m(x1..xm) vanishes iff there are points with those x-coordinates summing to O, giving a point-decomposition framework; factor base for prime fields = points with x in a small interval/set of size B (PKM Sec 2.3 says Semaev gives one prime-case factor base but no algorithm to compute relations). MEASURED via PKM text; CLAIMED for 2004 content beyond that.
- No exponent. Status: framework, not an algorithm with proven complexity. Joux-Vitse describe it as "impractical" (search snippet, CLAIMED).

### 2.2 Gaudry 2009 and Diem 2011, why extension fields
- Gaudry, "Index calculus for abelian varieties of small dimension and the elliptic curve discrete logarithm problem", J. Symb. Comput. 44 (2009). Diem, "On the discrete logarithm problem in elliptic curves", Compositio Math. 147 (2011), https://www.cambridge.org/core/services/aop-cambridge-core/content/view/59B877810708C90F6287972486A5BF0C/S0010437X10005075a.pdf/on-the-discrete-logarithm-problem-in-elliptic-curves.pdf
- MEASURED (PKM Sec 1, 2.2, 2.3, text read): their factor bases are implicitly L(x)=x^q - x for a subfield F_q (the roots are F_q-rational x), which needs a proper subfield; for fixed n>3 and large q the algorithm beats generic and is subexponential when q and n grow together; "of little interest" for standards over prime fields. Prime p has no proper subfield, so the Weil-descent step (polynomial system over F_q in n*(m-1) variables) has no meaning for n=1.
- RECALLED: Gaudry gives Otilde(q^(2-2/n)) for E/F_{q^n} at fixed n, versus rho q^(n/2); Diem proves subexponential for n ~ sqrt(log q) region. Exponents here are in q, not applicable to n=1. Proven for Gaudry (with heuristic for Groebner step) and Diem (rigorous variants).

### 2.3 Petit-Kosters-Messeng, PKC 2016
- Petit, Kosters, Messeng, "Algebraic approaches for the elliptic curve discrete logarithm problem over prime fields", PKC 2016, LNCS 9615, pp. 3-18, doi 10.1007/978-3-662-49387-8_1; PDF used: https://christophe.petit.web.ulb.be/files/16PKC_primeECDLP.pdf (text extracted with pdftotext this session).
- Factor bases (MEASURED, intro): F = {(x,y) in E(K) : L(x)=0}, L a large-degree rational map that is a composition of small-degree maps, so L(x)=0 becomes x2=L1(x), x3=L2(x2), ..., Ln0(xn0)=0. Instance 1: p-1 has a large smooth divisor, roots of L form a coset of a smooth-order subgroup (NIST P-224 qualifies). Instance 2: auxiliary curve with large smooth subgroup, L from the isogeny. Generalises Diem/Gaudry L=x^q-x and Semaev L=prod_{a<B}(x-a).
- Heuristic cost (MEASURED, Sec 3.2, computation model: F_p ops and scalar mults unit cost): expected solutions per target about (deg L)^m/(m! p); total cost P(p,m) + (m! p/(deg L)^(m-1)) T(E,m,L) + (deg L)^omega. Beats rho when below p^(1/2); at (deg L)^m ~ m! p this needs T(E,m,L) < p^(1/2 - 1/m). This is the relation-cost n/B^(m-1), saturation B^m ~ n heuristic with B = deg L, n = p.
- Assumptions: Groebner-basis solving of System (4); "Delta ~ 10" extra relations for linear dependencies; deg-of-regularity experiments only.
- Exponent claim: NONE. Quote: "The complexity of our algorithms remains an open problem"; "At the moment all attacks are outperformed by generic discrete logarithm algorithms for practically relevant parameters"; "we do not know their asymptotic complexity" (MEASURED). Status: heuristic framework plus small experiments; no exponent; experiments say systems easier than generic but "too limited to draw any conclusion".
- Also: Semaev-original factor-base variant solved by Groebner was found easier than theirs in preliminary tests (MEASURED, conclusion).

### 2.4 Amadori-Pintore-Sala, FFA 2018
- "On the discrete logarithm problem for prime-field elliptic curves", Finite Fields Appl. 51 (2018) 168-182, doi 10.1016/j.ffa.2018.01.009; ePrint 2017/609 https://eprint.iacr.org/2017/609 (full text 403, not read).
- CLAIMED (search abstract-level): index calculus over any finite field needing a single relation among factor-base points (relation-solving instead of linear algebra), aimed at prime fields; claims to beat Semaev's original and the PKM algorithm; uses decomposition constant m and final factor-base size s. Complexity: not extracted; see /home/user/crypto/research/fp_ic_p25_20261129/sweep/R5-aps-prime-field.md:16-17, :55 which records no exponent in the APS files [pcc:unverified]. Status: heuristic, not an exponent claim; no 2/5.
- Follow-ups (CLAIMED, MaRDI): "Acceleration of index calculus for solving ECDLP over prime fields and its limitation" (Kyushu), "Complexity bounds on Semaev's naive index calculus method for ECDLP". Neither read.

### 2.5 Semaev 2015 and responses
- Semaev, "New algorithm for the discrete logarithm problem on elliptic curves", ePrint 2015/310, arXiv 1504.01175. MEASURED (arXiv abs): binary curves only; new method to find zeros of summation polynomials, cubic Boolean system, experiments suggest degree of regularity at most 4; heuristic 2^(c sqrt(n ln n)), c ~ 1.69, field size 2^n; beats Pollard on some FIPS binary curves. Not a prime-field exponent. Status: heuristic, disputed (the degree-of-regularity-4 assumption).
- Kosters-Yeo, "Notes on summation polynomials", arXiv 1503.08001. MEASURED (abstract): under an assumption, deciding whether S_r has a zero is NP-complete; unconditional for singular curves; casts doubt on Groebner heuristics "first fall degree close to degree of regularity"; discusses Semaev's and Karabina's preprints; explicitly does not imply ECDLP NP-hard. Status: proven (conditional) negative evidence about solving cost.
- Huang-Kosters-Yeo, "Last fall degree, HFE, and Weil descent attacks on ECDLP", CRYPTO 2015, ePrint 2015/573. MEASURED (abstract): last fall degree, monomial-order independent; HFE systems have small last fall degree. Replaces first fall degree as the right invariant; relevant to binary/extension Weil descent, not a prime-field exponent.

### 2.6 Galbraith-Gaudry survey
- Galbraith, Gaudry, "Recent progress on the elliptic curve discrete logarithm problem", Des. Codes Cryptogr. 78(1):51-72 (2016), ePrint 2015/1022, doi 10.1007/s10623-015-0146-7. Abstract MEASURED (search): reviews summation-polynomial index calculus "and claims about their complexity". Full text not read (403 / bot block).
- RECALLED, unverified: the survey states the m-summand heuristic (relation cost about n/B^(m-1) trials of the m-sum oracle, B^m >= n to saturate, linear algebra B^2) and concludes no prime-field attack beats rho, and warns that Groebner-based complexity claims rest on unproven degree-of-regularity assumptions. Re-fetch via a mirror before citing line-level.

### 2.7 Coppersmith / Boneh-Durfee small roots
- No paper found applying small-root lattice methods to summation polynomials for prime-field ECDLP (CLAIMED negative; two searches). OPEN. Note: over prime fields the interesting roots (x_i in a short interval of length B) are exactly small-root shaped, but S_m has degree 2^(m-2) in each variable and the bound X < p^(1/(deg)) is not met at B ~ p^(1/m) (DERIVED, unchecked; for m=4 deg_x = 4 per variable, need joint small roots in 3 variables at size p^(1/4) against deg 4 monomial structure).

### 2.8 McGuire-Mueller, ePrint 2017/1262
- "A New Index Calculus Algorithm for the Elliptic Curve Discrete Logarithm Problem and Summation Polynomial Evaluation". MEASURED (abstract): fast evaluation of summation polynomials, no Groebner basis; second algorithm without summation polynomials; "complexity estimate" given but not extracted, "extensive computational data". Works for any finite field. Exponent not retrieved. OPEN: read the PDF for the stated exponent.

## 3. Other 2020-2026 items found
- Index calculus for subfield curves, ePrint 2020/1315 (CLAIMED title only; extension/subfield setting).
- EasyChair preprint 15613, "Implementation Analysis of Index Calculus" (CLAIMED title; not read; likely classical DLP).
- IIT Kanpur CS496 report (2025), https://www.cse.iitk.ac.in/users/nitin/theses/johari-2025.pdf: student report; states no subexponential method demonstrated for prime-field curves (CLAIMED secondary).
- No 2023-2026 preprint found on prime-field ECDLP index calculus, MITM 4-sum decompositions, or pair-spectrum/sumset queries (CLAIMED negative, 2 extended searches). OPEN: this is an absence of search hits, not proof of absence.

## 4. Verdict table

| Source | Exponent stated | Status |
|---|---|---|
| Semaev 2004 | none | framework |
| Gaudry 2009, Diem 2011 | q-exponents, extension fields only | proven/heuristic, n>=2 only |
| PKM 2016 | none ("open problem"); cost model in Sec 3.2 | heuristic |
| APS 2018 | not extracted | heuristic |
| Semaev 2015 | 2^(c sqrt(n ln n)), binary only | heuristic, disputed |
| Kosters-Yeo 2015 | NP-hardness of root test | conditional proof |
| HKY 2015 | none | proven for HFE |
| GG 2016 survey | none (survey) | survey, full text unread |
| anything with p^(2/5) | none found | OPEN |

## 5. For the orchestrator
1. Cite p^(2/5) as "derived from PKM Sec 3.2 at m=4 with T = p^(o(1))", never as published.
2. The decisive unknown in every source is T(E,m,L), the m-sum oracle cost over F_p; PKM state p^(1/2-1/m) as the break-even, i.e. 1/4 at m=4 for saturation, 1/5 for the 2/5 target (R1:98 [pcc:unverified]).
3. Cheap follow-ups: read McGuire-Mueller 2017/1262 and APS 2017/609 PDFs for their stated estimates; obtain Galbraith-Gaudry full text via a non-blocked mirror; knowledge-base search once research-kb is reachable.
