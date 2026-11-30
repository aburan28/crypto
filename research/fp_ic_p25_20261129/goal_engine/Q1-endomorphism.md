# Q1: endomorphisms, orbit/quotient summation and the decomposition engine

Proposer Q1, round 2, 2026-11-30. Directory `research/fp_ic_p25_20261129/goal_engine/`. Every lab number below is `[pcc:unverified]`; nothing here is a run admitted to the validation gate, a leaderboard row or a claim. Prior art is quoted from memory: no research-kb receipt was taken in this runtime (Sources checked: the four files named in the brief, read directly; nothing else). Not committed.

## 0. Answer

**Only a constant is gained.** An efficiently computable endomorphism on a prime-field ordinary curve buys at most |Aut(E)| (6 at j = 0, 4 at j = 1728, 2 otherwise), and it buys it in three places that do not touch the exponent: (i) rho, by sqrt(|Aut|/2) beyond the signed base; (ii) the number of unknown logs and so the linear algebra, by |Aut|^2 over a base of the same size; (iii) table storage and build, by |Aut|. It does **not** reduce the per-residual probes of the decomposition search (h·|U| = |S2| stays), which is the missing factor B = r^(1/5). Claimed exponent for the target: none. m = 4 stays at r^(2/3) (θ = 1), distance to 2/5 stays 4/15.

Two further results that matter beyond this angle:

1. **The Aut gain is not an endomorphism effect.** An endomorphism-free base of integer multiples {±a·P_j : a ≤ A}, one unknown log per P_j, gets the same gain (control run below: 2.8× at A = 3 and 3.2× at A = 12, against 3.5× for the full-Aut orbit base at p ≈ 2^20). Any claimed IC "improvement" from automorphism closure must be reported against this control.
2. **That control is itself a warning about the m = 4 baseline.** Multiplier twisting trades linear algebra for known structure: cost ≈ (r/a)^(2/3) for a ≤ r^(1/4), reaching r^(1/2) at a = r^(1/4) where it is a 4-list baby-step giant-step. It sits at or above rho and cannot go below r^(1/2) (generic bound). So it moves the IC pipeline toward the BSGS/rho line from above, not past it.

## 1. What an endomorphism can be, concretely

Ordinary E/F_p with prime order r, O = End(E), p split in O. All of O is defined over F_p when the class number is 1 (j = 0, 1728, and the other seven); E(F_p)[r] ≅ O/(pi − 1) is a rank-one O-module on which alpha acts as the scalar alpha(lambda) mod r.

- **Units** (j = 0: mu_6; j = 1728: mu_4): finite orbits. psi(x, y) = (zeta x, y) with zeta^3 = 1, psi G = lambda G, lambda^2 + lambda + 1 = 0 mod r. Only these give a quotient. Coordinate on E/Aut: X = x^3, equivalently u = y^2 = X + b.
- **Non-units** (norm N > 1: 1 − omega of norm 3, the degree-2 endomorphism of D = −7, GLV/GLS-type): infinite orbits (the orbit of P under psi has length ord(lambda mod r), about r). Evaluating psi costs a degree-N map, cheaper than a scalar multiplication, but a non-unit is only a known scalar: no quotient, no finite orbit, nothing a known integer multiplier does not give.
- **Frobenius** is the identity on E(F_p); there is no Frobenius-like map of small norm that acts non-trivially on E(F_p)[r] other than elements of O above.
- **Check run:** the degree-3 map phi = 1 − psi acts on the quotient line as X -> −(X + 4b)^3/(27 X^2). Verified on 142 random (p, b, P): 0 mismatches (`q1_phi_check.py`, `q1_phi_check_output.txt`). So label space P^1_X carries explicit degree-N(alpha) maps f_alpha with f_alpha∘f_beta = f_(alpha beta), psi acting trivially. This is structure on labels, but it is a *forward* structure: it computes the label of alpha·P from the label of P, never the log of a given label.

## 2. Mechanisms considered

### M1 (most promising, constant only): Aut-closed base with orbit-canonical pair table

Algorithm (m = 4, j = 0, h = |Aut| = 6):

1. Draw B0 representatives P_j = g_j G (g_j known to the planted-log verifier only; the solver treats them as unknown logs x_j). V = {u P_j : u in Aut}, |V| = B = 6 B0.
2. Pair table keyed by the canonical form of a point under Aut (min of the six images (zeta^k x, ±y)), built from (rep_i) + (any point of V): B0·B = B^2/6 group additions, about B^2/12 stored classes.
3. For a residual R = aG + bQ: for every s1 in S2 = Aut-orbit of the stored classes (|S2| = B^2/2 points) compute R − s1 (one addition) and look up the canonical form of the difference. Each hit is a decomposition R = s1 + s2.
4. A decomposition gives a row sum_i c_i x_{j_i} = a + b k with c_i in {±1, ±lambda, ±lambda^2}; B0 + 1 unknowns (x_j and k).
5. Solve mod r (Wiedemann: 4(B0+1)^2 field ops).

Why the quotient does not shorten step 3: R and psi R decompose together, but the two decompositions are the same row up to a factor lambda, so the images of a residual are not new relations. Normalising the first summand to a representative turns one residual into six, with B0·(6 B0)^(m−1) candidates each: B^m in total, as before.

Ledger (model, constants approximate and not fitted):

| item | plain signed base (h = 2) | orbit base (h = 6) |
|---|---|---|
| setup | B0 scalar mults | B0 scalar mults |
| table build (adds) | B^2/2 | B^2/6 |
| table space | B^2/4 classes | B^2/12 classes |
| per attempt | 2 scalar mults + B^2/2 probes | 2 scalar mults + B^2/2 probes (+ h coordinate scalings per probe, uncharged in the toy) |
| rows per attempt | B^4/(8r) | B^4/(8r) |
| rows needed | B/2 | B/6 |
| LA | 4(B/2)^2 = B^2 | 4(B/6)^2 = B^2/9 |
| optimum | B^3 ~ 4r | B^3 ~ (4/3) r |
| total | r^(2/3) | r^(2/3)/ (h/2)^(2/3) up to build/LA constants |

Resulting exponent: **2/3 (unchanged)**. Cost ratio plain/orbit = (h/2)^(2/3) = 2.08 (j = 0), 1.59 (j = 1728) on the dominant terms; build and LA constants push the measured ratio higher (below).

Pricing under section 5a of the lab's rules: the canonicalisation is uncharged in the toy. Priced at 0, 0.1 and 1 group-addition-equivalents per probe, it adds up to a factor of 2 to the probe term, so the measured ratio is a c = 0 figure and shrinks toward about 2 at c = 1 (derived, not measured). Matched rho on the same curve also gains: Aut-quotient rho is about sqrt(h/2) faster (Duursma–Gaudry–Morain; fruitless-cycle handling aside), i.e. sqrt(3) = 1.73 at j = 0. The IC-to-rho gap therefore shrinks by only 3^(2/3 − 1/2) = 1.20 (j = 0) and 2^(1/6) = 1.12 (j = 1728), derived. This is a constant, not an improvement of the exponent; it is a real counted improvement of the IC baseline only on j = 0 or 1728 curves.

### M2: quotient / orbit summation polynomial

Replace the m + 1 variables by orbit labels X_i = x_i^3 (and X_R). The Aut-invariant polynomial is the product of S_(m+1) over the 3^m twist tuples; it has degree 6^(m−1) in every variable (derived: 3^m · 2^(m−1) factors-degree in x_i, divided by 3 for x -> X). Each evaluation costs 3^m evaluations of S_(m+1). In a prime field there is one equation in m unknowns over F_p and nothing for F4 to eliminate (no Weil restriction), so the quotient only repackages the 6^m twist-tuple search space. Faugere–Gaudry–Huot–Renault use the symmetric group and the Aut/2-torsion group to cut variables in the Weil-restricted extension-field system, where the saving is real (a constant in the exponent of the Groebner cost, polynomial in n); that does not transfer to F_p. Ledger: 3^m evaluations per candidate, no gain; classified as M1 in other clothes.

### M3: multiplier twist (endomorphism not needed), and the BSGS floor

Base {±a·P_j : a in A}, |A| = a, one unknown log per P_j; B = 2 a B0. Cost model: max(B^2 (table and one scan), r/(a B) (relation phase), B0^2 (LA)) with B0 = B/(2a): optimum B^3 ~ r/a, **cost ~ (r/a)^(2/3)** for a ≤ r^(1/4) (B0 ≥ 1, and B0 ≥ 4 for the distinct-j yield heuristic), floor r^(1/2) at a = r^(1/4) (4-list BSGS). A unit group of order h is the special case of a = h/2 free multipliers. Endomorphisms of larger norm (non-units) fit the same model with A = {lambda^k}; they save only the evaluation cost of building V.

### M4: "decompose in the endomorphism ring", norm and trace representation

- A point's coset alpha + (pi − 1)O has no well-defined norm; the norm of the minimal representative is about r, so "smoothness of alpha" has no meaning for a given R.
- If one picks alpha = prod pi_i first (smooth by construction), the point alpha G has a known log: relations among forward-computed points are free but carry no information about an unknown R = kG.
- Isogeny-walk reading: k = alpha(lambda) with alpha smooth would express R as a composition of small-degree isogenies applied to G, but finding such an alpha for given R is the discrete log itself.
- Z[omega] is Euclidean and a UFD, so the multiplicative structure is rich, but additive relations among logs come only from the additive group law on points. No algorithm found for a polylog decision of "R in S2 + S2" from it.

## 3. Why there is no exponent gain: the generic bound with a free endomorphism

Model: elements are labels of c0 + c1 k (k the unknown), operations are the group law and x -> lambda x (lambda public). A query returns a form (c0, c1) in Z_r^2; two distinct forms collide only if their difference vanishes at k, probability at most 1/r. T queries have at most T^2 pairs, so T ≥ about sqrt(r), and identifying Aut-orbits in the labels (the actual x-only encoding) multiplies the collision opportunities by |Aut|, so T ≥ about sqrt(r/|Aut|). With S words of advice the same argument gives S·T^2 ≳ r/|Aut| (Corrigan-Gibbs–Kogan style; assumption, not proved here for the endomorphism oracle). Hence **no algorithm that uses the group law, coordinate equality and psi can beat r^(1/2)/small, and the target r^(2/5) needs structure of the labels beyond a permutation.** The only non-permutation fact psi supplies is x(psi P) = zeta x(P), already a label permutation, plus the degree-N maps f_alpha above. Round 1 (d_engine) tested coordinate algebra (Berlekamp–Massey d/2, no additive hash, |z| ≤ 2.41) and found nothing; the quotient labels X = x^3 or u = y^2 were not tested separately (the additive-hash test on X-labels is the first unrun follow-up, section 6).

## 4. Falsifier run (toy, Python, `q1_toy.py`)

Hypothesis H_const (stated before the runs): the ratio cost(plain signed base)/cost(Aut-closed base), each at its best B0 on the same curve, is flat in r (2–4 at j = 0, 1.5–2 at j = 1728). H_gain (an exponent mechanism) predicts a ratio growing like r^delta, delta ≥ 0.1.

Setup: j = 0 curves y^2 = x^3 + b with prime order r (p ≡ 1 mod 12, 2^14 to 2^20), j = 1728 curves y^2 = x^3 + a x with N = 2r or 4r (a 2-torsion point always exists, so prime order is impossible; subgroup of prime order r used, 2^14 to 2^18). Planted logs, planted k, solve by Gaussian elimination mod r, 7 B0 grid points per arm, 5 seeds per cell, median counted group additions plus LA at 4·cols^2. Solves: **385/385 recovered every planted log and k** (positive control; the arm with H = {±1} is the same code with trivial extra symmetry, the A/A-style control). Raw rows: `q1_toy_j0_raw.jsonl`, `q1_toy_j1728_raw.jsonl`; summaries: `q1_analysis_j0.txt`, `q1_analysis_j1728.txt`.

| curve | bits | r | plain best (adds + LA) | orbit best (adds + LA) | ratio |
|---|--:|--:|--:|--:|--:|
| j = 0, h = 6 | 14 | 16183 | 5670 | 2499 | 2.27 |
| | 16 | 65053 | 14905 | 4485 | 3.32 |
| | 18 | 262567 | 33285 | 9796 | 3.40 |
| | 20 | 1047379 | 95974 | 26401 | 3.64 |
| j = 1728, h = 4 | 14 | 4049 | 2623 | 1251 | 2.10 |
| | 16 | 32533 | 8498 | 4309 | 1.97 |
| | 18 | 65537 | 12530 | 7245 | 1.73 |

(counted group additions only: j = 0 ratios 2.07, 3.03, 2.98, 3.29; j = 1728 2.01, 2.10, 1.55.)

Reading: the j = 0 ratio is flat at about 3.0 to 3.6 from 2^16 to 2^20 (1.09× over a 16× larger r, an implied delta of about 0.03 with large noise); j = 1728 falls. Fitted log-log slopes are 0.67 (plain) and 0.57 (orbit) over four points, top-two 0.77 and 0.72; they are noisy because the optimum sits at 2–3 attempts, where integer attempt counts dominate, and are not evidence for or against an exponent. **Verdict: H_const stands; H_gain not seen.** Resolution limit: the test cannot see a delta below about 0.1, and r ≤ 2^20 is far from the 2^31+ regime; the exponent argument rests on section 3, not on this run.

**Control run (`q1_mult.py`, `q1_mult_raw.jsonl`):** same curves, endomorphism-free multiplier base, 3 seeds per cell, all solves verified. Best total (adds + LA) at p ≈ 2^20: A = 1: 92,400; A = 3: 32,722 (2.8×); A = 6: 30,565 (3.0×); A = 12: 28,716 (3.2×); A = 24: 76,062. At 2^18: 34,272 / 15,257 / 13,631 / 15,894 / 32,183. The full-Aut orbit base at 2^20 scored 26,401 against 95,974 for plain: **the endomorphism adds only about 1.09× over the best integer-multiplier base** (table compression and free multiplier evaluation). The optimum A grows with r (A* = 3 to 6 at 2^14, 12 at 2^20), as the model predicts.

Budget note: the j = 0 run was stopped at 2^20 (the 2^22 cell was running) and the j = 1728 run at 2^18 (2^20 running); about 6 and 5 CPU-minutes each on separate processes, plus about 0.5 CPU-minute for the control and a few seconds for the map check. Each run is under 10 CPU-minutes; the two together are slightly over. The ladder is short and the largest sizes are missing.

## 5. Assumptions and caveats

- Random-model yield for the A·V0 and Aut-closed bases (distinct pair sums, B0 ≥ 4); verified only by the 385 solves, not by a Poisson yield test as in X34.
- Canonicalisation priced at zero in the toy; priced at 1 GAE it roughly halves the measured ratio. Matched rho with Aut equivalence classes is not run.
- The generic lower bound with a free endomorphism oracle is an argument, not a cited theorem.
- Quotient labels X = x^3, u = y^2 were not tested for additive structure.

## 6. Prior art and cheapest next falsifiers

Prior art (memory, no kb receipt): GLV (Gallant–Lambert–Vanstone 2001) and GLS (Galbraith–Lin–Scott 2009, needs F_(p^2), not available over F_p); Wiener–Zuccherato 1998 and Gallant–Lambert–Vanstone 2000 (rho on Aut classes, sqrt|Aut|); Duursma–Gaudry–Morain 1999; Bos–Costello–Miele–Bernstein (fruitless cycles); Semaev 2004; Gaudry 2009, Diem 2011, Faugere–Gaudry–Huot–Renault 2014 (symmetries, Weil-restricted systems); Joux–Vitse 2013; Shoup 1997 and Corrigan-Gibbs–Kogan 2018 (generic bounds). The lab's own multiplier-twist observation is the same trade as BSGS/baby-step lists; the round-1 `d_engine` P2 (amortised precomputation, i/(2i−1) ≥ 1/2) already records its end point.

Cheapest falsifiers, ordered:

1. **Additive-hash test on quotient labels** (the d_engine z-test restricted to X = x^3 and u = y^2 on j = 0, p ≈ 10^6, with the dlog-based positive control): under H_const |z| ≲ 3. About 1 CPU-minute. A positive z would be the first sign of a non-permutation structure that M2 could use.
2. **Native ladder of the orbit-base arm against the multiplier control**, 2^24 to 2^40 in the existing Rust collector with counted additions, canonicalisation priced at 0, 0.1 and 1: H_const predicts ratio flat and orbit/multiplier ≈ 1.1; a growing ratio over three or more primes beats it.
3. **Control to carry into any Aut-based IC claim:** the multiplier-twist arm with A at its optimum. No Aut-closure result should be reported as an improvement without it.

## 7. Files

`q1_toy.py`, `q1_analyze.py`, `q1_mult.py`, `q1_phi_check.py`; outputs `q1_toy_j0_raw.jsonl`, `q1_toy_j1728_raw.jsonl`, `q1_analysis_j0.txt`, `q1_analysis_j1728.txt`, `q1_mult_raw.jsonl`, `q1_phi_check_output.txt`; stderr and timing files `q1_toy_*.err`, `q1_*.time` (the killed runs have no elapsed line). `q1_toy_*.json` summaries were not written because the runs were stopped.
