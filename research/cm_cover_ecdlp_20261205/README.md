# CM and cover/decomposition programme for ECDLP over prime fields

Focus (owner, 2026-12-05): complex multiplication and cover/decompositions of
E(F_p).  This file is the standing state: read it first, do one tranche, record
the outcome, and open a PR for anything substantial.  Timestamps come from
`date -u` or the commit, never from estimate.  Public synthetic benchmarks
only; no key recovery against deployed systems; no fabricated results.

## 1. CM endomorphisms are generic on E(F_p) (C1 - DONE)

**Lemma.** Let E/F_p be an elliptic curve and G the prime-order subgroup of [pcc:unverified]
E(F_p) (cyclic of order r). Every endomorphism phi in End(E) restricts to a
group endomorphism of G, hence acts as multiplication by an integer lambda mod
r. Any algorithm that uses only the group law on G and endomorphisms of E is
therefore a generic-group algorithm on G and cannot beat the Omega(sqrt(r))
generic lower bound.

*Proof.* G is cyclic of prime order r, so End(G) = Z/r, i.e. every group
endomorphism of G is multiplication by a scalar. An endomorphism of E maps G
to G (it is defined over F_p or at least maps F_p-points to F_p-points when
it is F_p-rational; a non-rational endomorphism maps G into E(F_{p^k}), which
does not give an operation on G). Hence phi|_G = lambda for some lambda mod r.
Qed.

**Numerical check** (`cm_generic.sage`): j = 0 curve y^2 = x^3 + 2 over
p = 10069 (p = 1 mod 3, n = 9871 prime), phi(x,y) = (zeta x, y) with zeta a
primitive cube root of 1. phi acts as the same scalar lambda = 9219 on five
random points, and lambda^2 + lambda + 1 = 0 mod n, as the j = 0 theory
predicts. The CM structure is invisible on E(F_p).

Consequence: CM (j = 0, j = 1728, or any ordinary curve whose Frobenius field
is quadratic) gives no non-generic DLP operation on E(F_p).  The only
non-generic handle remains the coordinate representation (the 2026 circuit
route), which is independent of CM.

## 2. Covers cannot beat the generic exponent (C2 - argument, numeric check pending)

**Lemma (cover cost).** Let C -> E be a cover of degree d defined over F_p with [pcc:unverified]
C of genus g >= 2. The Albanese map J_C -> E embeds the DLP of E(F_p) into
J_C(F_p), a group of size about p^g. An index-calculus attack in J_C(F_p)
with a factor base of size p^{g alpha} and m summands has density
p^{g alpha m}/p^g = 1 (so alpha m = 1) and relation cost
p^{g alpha (m-1)} = p^{g (1 - 1/m)} >= p^{1/2}, with equality only for
g = 1, m = 2 (E itself). For g >= 2 the exponent is at least 1/2 and grows
with g and m. Covers therefore cannot improve the exponent over E(F_p).

Numeric check pending: construct a small genus-2 cover, count J_C(F_p), and
confirm the density/exponent bookkeeping.

## 3. Decomposition leads (all closed in the p31 programme)

Semaev/lattice (reduction-independent pivot theorem), SAT oracle
(2^{1.06 b} per bit), algebraic and sparse bases (resultant degree 16 L^2),
hash pruning, treewidth contraction (2.17 b).  The open doors remain A1 (a
subquadratic m-sum over a prime-order group) and A2 (a contraction theorem
better than 2^{O(s/sqrt(log s))}).

## 4. Queue for the standing loop (one tranche per run)

- C3 (DONE): j = 1728 curve y^2 = x^3 + 199x over p = 10069, prime-order
  subgroup r = 997: phi(x,y) = (-x, i y) acts as the scalar lambda = 836 on
  two independent generators, lambda^2 + 1 = 0 mod r [pcc:unverified].  On the
  full composite-order group the scalar is only determined modulo each
  point's order (1833 vs 836), which is the same lemma.
- C4 (DONE): supersingular y^2 = x^3 + 10x + 48 over p = 10069 has #E = p+1 =
  10070 and cyclic group Z/10070, so every endomorphism restricts to a scalar
  on it [pcc:unverified]; the same barrier applies.
- C5 (DONE): genus-2 cover C: y^2 = x^6 + 3x^4 + 5x^2 + 7 over q = 1009 with the
  degree-2 map (x,y) -> (x^2,y) to E: y^2 = u^3 + 3u^2 + 5u + 7 (#E = 989):
  #J_C(F_q) = 950,429 vs q^2 = 1,018,081 (ratio 0.9335, within the Hasse-Weil
  bound), confirming the ~q^2 group growth behind the cover-cost exponent
  [pcc:unverified].
- C6: split genus-2 Jacobian (J_C ~ E x E'): check whether the split gives
  any structural advantage for the DLP in E (expected none: the projection
  is a group homomorphism and the DLP stays in E).
- C7: Mumford-representation factor bases for genus 2: measure whether small
  u-polynomial height gives a cheaper decomposition than x-intervals
  (expected no; it is the same m-sum in a bigger group).
- C8: x-only covers and Semaev systems with covers: check the degree/count
  bookkeeping (expected closed by the cover-cost lemma).

Closed after this file: C1 (CM generic), C2 argument (cover exponent).

## 5. Record

Every tranche appends a dated section to `CM_COVER_LOG.md` (timestamp from
`date -u`, what was run, the exact numbers, verdict, next item) and, for a
substantial result, a research note under `research/` in the repository with a
PR (branch off the latest `main`, local pre-push checks first: `pcc lint-prose`,
`artifacts check`, `prepush_research_gate`; draft-first if the PR adds `.md`).
