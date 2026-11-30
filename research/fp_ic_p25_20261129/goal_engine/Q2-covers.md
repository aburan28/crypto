# Q2: covers and transfers defined over F_p itself

Proposer Q2, round 2, 2026-11-30. Every lab number is `[pcc:unverified]`. Prior art is from memory (research-kb not reachable from this runtime); no novelty claim. Toy: `q2_toy/hasse_blowup.py`, outputs `q2_toy/run_k2.txt`, `run_k3.txt`, `toric_check.txt` (about 3.5 CPU-minutes total, 4 vCPU container, fixed seeds). Not committed.

## 1. Verdict

No F_p-defined cover, Jacobian embedding or isogenous-product transfer supplies the missing r^(1/5) decomposition engine. Best fully charged exponent of the best concrete cover mechanism is **4/3** (g = 2, Mumford-splitting membership), 1 with large primes, against the lab baseline 2/3 (E-only, cover dropped), rho 1/2 and target 2/5. Distance to the target is not reduced; the cover side is worse than E alone by a factor p^(g-1) in group size. Only constants (and negative ones) are possible. The reason is one inequality (Hasse), tested below.

## 2. Mechanism studied (most promising of the F_p-cover family)

**M1, polylog g-fold sumset membership in J(C).** E/F_p of prime order r. Choose E' with E'[2] anti-isometric to E[2] (Galois modules), glue E x E' along it (Kani, Frey-Kani, Richelot) to a genus-2 C/F_p with J(C) -> E (degree-4 isogeny, kernel (Z/2)^2). Factor base V = {P in C(F_p) : x(P) in mu_d}, B = |V| about d (d | p-1). Membership of a degree-2 class D = (u, v) in V+V is "x^d = 1 mod u", polylog(d) (this is the structure E lacks: a g-fold sumset test in polylog time, not a table). Descent: a relation in J(C) projects to E; the discrete log of a V point is its image pi_*(P) in E[r] (cyclic when r does not divide #E'(F_p)); target R is lifted as pi^* R + alpha, alpha in A(F_p).

**Variants (all reduce to M1 or to E alone).**
- M2 *toric/Kummer covers* (x_E = x_C^k, bielliptic y^2 = f(x^2), C -> E, (x,y) -> (x^2,y)). They are the only covers that keep the membership polynomial sparse. For them pi(V) is exactly the root base mu_{d/2} of E (checked: toric_check.txt, all pi(V) x-coordinates in mu_{d/2}, |W| = |V|/2 in all cells). So M2 is the lab's PKM/Kummer-tower presentation; its solving-degree wall (6, 7, then memory-killed at N = 16, X2) is the same object. No new structure.
- M3 *isogeny covers* E -> E' (degree l, rational kernel): V = psi^{-1}(root base of E'). Decomposing R in V is decomposing psi(R) on E' with a root base; psi is an isomorphism on the r-part, descent is free, no structure gained. This is the volcano null (measured 1.022 / 0.980, lab) in other words.
- M4 *non-toric covers* (x_E = rational function of degree n in x_C, y_C): membership of pi(V) is a resultant of degree n*d, dense; the sparse polylog structure is destroyed and each variable's degree in the Semaev system is multiplied by n (worse for any Coppersmith or Groebner step).
- M5 *E inside J(C) for g >= 3, Smith / Diem*: weak classes (Smith (2,2,2) transfer, about 18.6 % of genus-3 hyperelliptic, density of rational kernels first factor), not a transfer from a random E/F_p.

## 3. Why M1 fails: the Hasse blow-up

A = ker(J(C) -> E) is an abelian variety of dimension g-1 over F_p, and by Hasse-Weil #A(F_p) >= (sqrt p - 1)^(2(g-1)) about p^(g-1), so #J(C)(F_p) about p^g while the target subgroup has r about p. Weil descent (GHS, Diem, Joux-Vitse) avoids this only because J(C) is isogenous to Res_{F_{q^n}/F_q} E, whose F_q-points are E(F_{q^n}) itself; over prime F_p there is no such restriction, so the p^(g-1) is unavoidable. Consequences, in three equivalent forms:

1. **Thin orbit.** The E-image pi^*E has only r about p classes in J(C); B relations from it need B^g/p^g * p >= B, i.e. B >= p. No.
2. **Relations must vanish in both components.** A J(C)-relation is an E-relation that also vanishes in E'. Dropping the E' condition returns the pure E problem with base pi(V): the cover contributes nothing.
3. **Counting.** d-term relations: B^d/#J = B^d/p^g versus B^d/p on E.

## 4. Cost ledger (m = 4 analogue, g = 2; B = p^beta, units: counted group additions or Cantor additions, constants dropped)

| item | cost | note |
|---|---|---|
| find C: E' with E'[2] ~ E[2], r not dividing #E'; Richelot gluing | O~(1) expected tries x SEA(E'), polylog p | cheap; also needs sqrt/cubic splitting-type match, density about 1/6 |
| pi^*, pi_*, Cantor arithmetic on J(C) | constant factor (about 20-30 field mults per J addition vs 12 per E addition) | charge as c ~ 2 |
| membership "u splits over mu_d" | O(log d) mults | polylog; needs d | p-1 near B (public p fixes the available d) |
| relation phase | trials per relation p^2/B^2 x polylog; B relations: p^2/B | a class of J(C) is a V-pair with prob. about B^2/(2p^2) |
| linear algebra | B^2 (sparse, weight 2 per row plus target) | |
| total | max(p^2/B, B^2), minimised at B = p^(2/3): **p^(4/3)** | g general: p^(2g/(g+1)) |
| large primes / GTTD | p^(2 - 2/g): p^1 (g = 2), p^(4/3) (g = 3) | Diem's non-hyperelliptic g >= 3 same order |
| E-only (cover dropped) | p^(2/3) (lab, X34 measured 0.667) | strictly better than every row above |
| descent back | free in r-part (J(C)[r] cyclic) | |
| exponent | **>= 1 with the best known tricks; 4/3 for M1 as stated** | rho 1/2, target 2/5 |

Gap to matched rho is not reduced: the cover row is p^(1/2) or more above rho and p^(2/3) above target at g = 2; larger g is worse (2 - 2/g increases).

**What the cover does supply, and why it does not help.** The one real algebraic gain is polylog membership for the g-fold sumset of J(C). It buys a polylog membership test on a sumset whose density is (B/p)^g, a factor p^(g-1) thinner than E's: the engine is bought with exactly the factor it needs to remove.

## 5. Toy (falsifier), run

Set-up. Bielliptic C: y^2 = x^6 + a x^4 + b x^2 + c over F_p, E1: y^2 = t^3 + a t^2 + b t + c prime order r (the target), E2: Y^2 = X^3 + b X^2 + ac X + c^2, J(C) ~ E1 x E2, iota(D) = (pi1_* D, pi2_* D) (kernel at most 4). Primes p = 4111..262151, two seeds (A/A) and two base arms (mu_d, random x) per p. Statistic: estimated image size C(n,2)/collisions of unordered k-subsets of the base, trivial inverse pairs excluded.

- **k = 2 (the m = 4 2+2 pair spectrum, 12 cells, p = 4111, 16417, 65537):** J(C) nontrivial collisions = **0 in 12/12 cells** (E1: image estimates 4,047 to 6.6e4 = r within a few percent, 4.2e4 to 2.1e6 collisions). Reason: Sym^2 C -> J(C) is birational for g = 2, so no two distinct pairs share a class; the lab's m = 4 pair-spectrum mechanism has nothing to collide in J(C). This is exact, not statistical, and kills the transfer of the 2+2 meet-in-the-middle.
- **k = 3 (3+3, 16 cells, p = 4129 to 262151):** image estimate in J(C) = 7e9..1.3e10 at p about 6.5e4 and 8e10..1.4e11 at 2.6e5 (about #E1 #E2 = p^2), against E1 image about r. Ratio imgJ/imgE1 = 2.3e3..2.0e5 tracking #E2 (4e3..2.6e5); log-log slope in p **1.08 (mu_d) and 1.10 (random)** over n = 7-8 cells (collision counts 6..1048 per cell, Poisson errors 3 to 40 percent, so slope 1 to within about 0.15). Matches the p^(g-1) = p blow-up; no mu_d vs random difference beyond noise (the cover coordinate gives the lab's already-measured null).
- **Toric check:** pi1(V) = root base mu_{d/2} of E1 exactly (3/3 primes).

## 6. Assumptions

d | p-1 near B exists (not for arbitrary public p); E'[2] ~ E[2] with r not dividing #E'; heuristic uniform class distribution, confirmed to about 20 percent only at p <= 2.6e5; GTTD/Diem exponents from memory, valid for the full J(C), not for a thin subgroup.

## 7. Prior art (memory, unreceipted)

Gaudry-Hess-Smart 2002 (Weil descent on E over F_{2^n}); Diem, GHS in odd characteristic and *On the discrete logarithm problem in elliptic curves* (Compositio 2011: E over F_{q^n}, covers of degree small, subexponential in n only); Joux-Vitse 2012 (cover and decomposition, E over F_{p^6}, lab row VAL-20261103-c31c76); Gaudry 2009 (index calculus for abelian varieties of small dimension, p^(2-2/g)); Gaudry-Thome-Theriault-Diem 2007 (double large prime); Smith 2009 (isogenies and genus-3 hyperelliptic); Kani 1997 and Frey-Kani 1991 (gluing, genus-2 covers of elliptic curves); Jao-Miller-Venkatesan (random self-reduction across an isogeny class: volcano null). Lab: husemoller assessment 4.2 (lifting and transfers closed, only weak classes via MOV/Frey-Ruck), m61 report 2.3 (descent to F_{p^2} reproduces E(F_p) as whole base), P1 round-1 (sparse membership on mu_n gives space not time).

## 8. Cheapest falsifier and how to overturn this note

One line: compute #A(F_p) for the complementary variety of any F_p-cover with g >= 2; it is at least (sqrt p - 1)^(2(g-1)) by Hasse-Weil, so the p^(g-1) loss is a theorem, not a measurement. To overturn, a construction would need J(C) with #J(F_p) about r (impossible over prime F_p) or a relation source that stays inside the r-part with polylog membership for a sumset of density >= B^m/r (then cover is irrelevant and it is the E-only engine). Cheapest experimental check, done: toy k = 3 slope (1.08 / 1.10); would be overturned by slope near 0 on a ladder with c >= 100 per cell (rerun with p up to 2^20 and more seeds; about 30 CPU-minutes, C rather than Python).

## 9. Bottom line for the round

Q2's angle reduces to the single missing primitive of the earlier rounds (non-generic polylog sumset decision at B = r^(1/5)); covers over F_p convert that decision into a cheaper-looking one on a group p^(g-1) larger, or return E unchanged (toric, isogeny). Exponent: no gain; only constants, and those negative.
