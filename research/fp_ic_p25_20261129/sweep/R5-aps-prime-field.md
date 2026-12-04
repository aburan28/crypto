# R5 APS prime-field reader (2026-11-29)

Reader R5 of the p^(2/5) prime-field IC sweep. Read-only; this is the one note. Paths are relative to
`/home/user/crypto` (`crypto:`), line numbers from `cat -n`. Every lab number is `[pcc:unverified]` unless a
pcc id is named; the only ids in these files are PCC-20261104-56667f, PCC-20261116-ff48d3, PCC-20261117-f0f239,
all standing unverified. Labels: measured = read from a recorded file or README table; claimed = a document
says so; derived = arithmetic on recorded values; open. research-kb: ToolSearch "research-kb" returned no such
server, so kb_status/search_knowledge were not run; swept by reading and grep. No source_ids.
No earlier R5 note existed. The APS paper itself (https://iris.unitn.it/handle/11572/202653) was not re-read here; paper
statements below are as the lab READMEs relay them.

## 0. Bottom line

1. APS is a SINGLE-relation route: one summation-polynomial equation S_m(x1..xm, x(R))=0 with factor-base
   partition constraints, not the ordinary many-relation S_(m+1) pipeline. Lab states no exponent for it.
2. The lab has NO measured or derived APS exponent, and no p^(2/5) figure anywhere in the APS files (grep of
   research/aps_*/ for 2/5 and exponent found nothing relevant). The paper leaves solver cost as a parameter.
3. All APS measurements are tiny-fixture correctness (F101/F103/F211, order 97..227), operation counts that are
   explicitly unpriced. No timing, no scaling, no fitted exponent, no rho gap.
4. The charged-accounting contract exists (GOAL.md) but the instrument does not yet supply it; F4 counters omit
   most phases.

## 1. What the APS relation path is

- Paper: Amadori-Pintore-Sala, On the discrete logarithm problem for prime-field elliptic curves, sections 3.1-3.4,
  eqs (10)-(12) (crypto:research/aps_prime_field_exponent_20261117/GOAL.md:163-167).
- Polynomial system: construct R = uG + vQ with known labels (u,v); require distinct abscissae; solve the exact
  membership constraints of S_m with native F4 plus finite-field substitution; decode coordinates, try signs,
  check zero sum; accumulate AG+BQ=O, reject B=0, d=-A/B mod n, verify dG=Q
  (crypto:research/aps_extensions_20261026/README.md:29-40). No log table, oracle, rho fallback or planted scalar (:41-42).
- Single relation: uses S_m=0 not S_(m+1) (crypto:research/aps_extensions_20261026/SOURCES.md:18-19).
  Equations (10)-(11) give the partition constraints; section 3.4 already uses two joined S3 equations for m=4 (SOURCES.md:19-20).
- Factor base: disjoint partitioned bases with labelled points; APS-E1 labels: odd arity uA+Q gives odd signed sum,
  nonvanishing mod n when n>m; even arity weights 1,2,4,... need n>sum(weights)
  (crypto:research/aps_extensions_20261026/README.md:54-62).
- m: paper experiments are 11-22 bit fields with m=3,4,5 (SOURCES.md:21). The lab implementation covers m=3 (S3)
  and m=4 (Expanded S4, joined/split S3+S3); m=5 NOT covered
  (crypto:problems/aps-single-relation-complete-cost.md:35-36).
- Quartic cells: m=4 with four absolute-B label classes 1/2/4/8, two points each, repeated labels become ordered
  singleton slots; 19 disjoint cells cover 70 quadruples; 9 valuation-safe cells cover 48, 10 uncertain cells keep 22
  (crypto:research/aps_quartic_cells_20261116/README.md:9,15).
- Solver presentations compared: Expanded4 (resultant) vs Split4 (paper section 3.4 split S3/S3, fifth auxiliary
  coordinate over full field) (crypto:research/aps_quartic_encodings_20261117/README.md:11,43).

## 2. Heuristic exponent and the lab's charged accounting

- Paper: the displayed expected relation cost leaves solver cost as a parameter; it is not a prime-field scaling
  result (crypto:research/aps_prime_field_exponent_20261117/GOAL.md:166-167). Section 3.2 explicitly leaves solver
  complexity unresolved and claims none (SOURCES.md:22-23). [claimed, via lab relay]
- Lab planning model (hypothesis scaffold, not a theorem): M(r)~r^beta, setup r^s, attempt r^tau,
  pi_informative = coverage * useful_probability * min(1, c_m M^m / r); coverage r^-chi, usefulness r^-gamma;
  alpha_rel = max(s, tau + max(0,1-m*beta) + chi + gamma) (GOAL.md:58-75). [derived scaffold, unverified]
  Consequence (derived, my arithmetic): with tau=0 and no losses, m*beta=1 gives the first term 0; so the exponent
  is then set by setup s and by the F4/solve cost folded into tau. tau is exactly what the lab has not measured.
  The p^(2/5) target is not derived from this model in the lab.
- Warnings in the model: fixed equal partitions change a constant, not an exponent; sparse equations do not make
  construction free; a vanishing polynomial on an arbitrary finite set has degree >= number of roots (GOAL.md:79-85).
- Output K=1 valid informative relation incl. nonzero recovery denominator; C_rel is cold cost from (E,P,Q); must charge
  factor-base generation, labels, partitions, equations, joins, quotient reduction, cache training/replay, every
  failed draw, witness checks, dedup (GOAL.md:33-46). Priced in GAE at 0, 0.1, 1; unpriced total stays unknown (:47-52).
- Acceptance (GOAL.md:91-135): >=6 sizes spanning >=24 subgroup bits, smallest b>=32; >=32 targets per size below
  b=64, >=8 above; fit log C = a + alpha log r per phase and per price; paired exponent contrast upper 95% limit < -delta;
  held-out size >=8 bits above largest fit size; retain all failures; independent replay, cross-host audit, signed standing.
  A finite fit cannot prove an asymptotic reduction (:127-128). Relation-scope win does not give a full-solve win (:130-135).
- What the instrument charges today: F4 counter excludes complete factor-base/label construction, symbolic polynomial
  construction, root decoding, sign search, dedup and final verification (crypto:problems/aps-single-relation-complete-cost.md:8-12);
  F4 solving_degree is the top-level productive degree, not a tree maximum; its multiplication counter covers F4 only and can
  interleave under concurrent solves (crypto:research/aps_extensions_20261026/README.md:266-271).

## 3. What is measured, on which fixtures

All [pcc:unverified]; all tiny; none is timing or scaling.

- Fixtures: y^2=x^3+59x+6 / F101, n=107, G=(78,4), d=37; y^2=x^3+166x+158 / F211, n=227, d=73; y^2=x^3+5 / F103, n=97, d=17
  (extensions README:247-251). Field cap MAX_FIELD=65521 (:47). Goal doc: bounded runs used one F101/order-107 fixture, scalar 37,
  two streams, counts unpriced (GOAL.md:20-23).
- Correctness: 15 module + 4 fixture-runner tests pass (extensions README:238-241); Lean core proof of coefficient lemmas,
  16 audited theorems (:253-258); EC bridge not formalized.
- Replay: 34 APS lib tests, 10 runner tests, 12 arms in both enumeration modes, 14 transcripts, 3 curves; `costs_attested=false`,
  `execution_history_attested=false` (replay README:9-17,28,47-52; problems/aps...:96-102). Four fixed controls give d=37, 73, 17,
  and a null (replay README:89-94).
- Quartic cells (PCC-20261116-ff48d3): 19 cells/70 quadruples per stream; seed 20261115: 7 distinct root quadruples, 3 informative
  incidents in safe cells, 3 in uncertain, 1 B=0; seed 20261116: 5 roots, 3, 2, 0. Cold and shared routes complete, equal to
  affine oracle, recovered 37 (quartic_cells README:15-22). Two streams, ONE target (:9).
- Expanded4 vs Split4 (PCC-20261117-f0f239): 8/8 arms completed. Certification multiplications: seed 20261115 Expanded4 1676 vs
  Split4 230; seed 20261116 2223 vs 257; pairs 24/42 and 29/41; reductions 81/112 and 104/111 (quartic_encodings README:13-18).
  Derived: Split4 is about 7.3x and 8.7x fewer certification multiplications, but more pairs and reductions; README states no
  runtime or total-cost ranking (:20) and the goal doc says fewer certification multiplications alone is not a lower C_rel (GOAL.md:51-52).
- APS-E3a toy isogeny-fiber control, F101, 99 targets: 48/99 accepted, 30/99 informative; APS-PKM attempt 11,162 group additions
  vs rho 905 on the 30 solved (loses on all, ratio 3.67-45.28); hashed join 3,289 vs 905 (ratio 1.80-9.39); with rho fallback
  35,488 and 11,791 vs 3,229 for rho alone (extensions README:100-130). Random-image model: constant yield needs t=Omega(M^(1/3)),
  two-sum cost Theta(t^2)=Theta(M^(2/3)), above square-root scaling (:157-162). [derived, scoped cost model, no Lean]
- Prime-order gate (F101 cofactor 1, 300 rows, 3 recipes): direct_three recovers only d=3,98; doubling_orbit 86 mismatch, 14 duplicate;
  over all 100 targets cost 2,371 additions, 7,463 with rho fallback vs 5,216 rho alone (extensions README:172-207).
  Negative control: multiplication-by-8 permutes the prime-order subgroup, so tower structure is not inferable from labels (:187-192).
- Native timing instrument `ic.aps_v1` (one clock, five online phases) and export adapter exist (problems/aps...:104-137);
  ic.aps_v3 adds F4 trace reuse, line chart, retained-base controls, optional Ir instruction reader (:159-176). Implementation
  deliverables, not observations. No experiment launched (:181-182).

## 4. Exact gaps named

1. No APS exponent: paper leaves solver cost open; lab model is a scaffold with s, tau, beta, chi, gamma all unmeasured (GOAL.md:58-75).
2. No size ladder: toy caps (field<=65521), m=5 and the 11-22-bit paper ladder unsupported (problems/aps...:35-36; extensions README:47,20-21).
3. Phases unpriced: label/factor-base construction, polynomial construction, decoding, sign search, dedup, verification (problems/aps...:8-12).
4. No complete GAE tally; Ir reader frame excludes process start, input load, serialization, post-run audit (problems/aps...:170-176).
5. Replay does not attest cost or execution history (replay README:47-52).
6. Protocol not frozen; four held-out size classes plus disjoint pilot, controls, admission all open (problems/aps...:178-184; GOAL.md:143-149).
7. Source checkpoint upload approved (2026-10-30) but credential/auth missing; no checkpoint readback; T9/T10 open (problems/aps...:37-44,181-183).
8. Canonical experiment.protocol/export schema bodies unreadable (encrypted blobs); no conforming unified export (quartic_encodings README:32,43; GOAL.md:147-149).
9. No external solver or matched-rho comparison for APS proper; toy rho comparison does not price the baseline APS solver (extensions README:273-275).
10. Yield: one target in every quartic panel; informative-relation rate and B=0 rate not estimated over targets (quartic_cells README:9,22).
11. Coverage/usefulness correlation and cache-reuse stochastic law unspecified (GOAL.md:71-75).
12. Growing prime-order family not selected; m(r), M(r) laws unregistered (GOAL.md:14,96-97).
13. Substitution backend enumerates field values; success on tiny fields is no evidence enumeration disappears at scale (extensions README:49-51).
14. Next bounded control named: varied label profiles/domain sizes, then full cost instrumentation (quartic_encodings README:45).
15. Not novelty-checked: KB unavailable in the goal doc (GOAL.md:172-173) and in this sweep.

## 5. Pointers not read in full

crypto:research/aps_extensions_20261026/{SOURCES,TRACKER,PROTOCOL_PLAN}.md, research/aps_four_leads_20261117/README.md,
research/aps_cost_leads_20261106/{ACCOUNTING,PROTOCOL}.md, tools/aps-export/CONTRACT.md. Not opened; they may hold the
operation-count definitions an exponent derivation would need.
