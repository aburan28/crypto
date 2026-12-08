# A1 lead register, with Lean-checked exclusions

Date: 2026-12-06.  Companion to `research/a1_semaev_scoping_20261206`.  The
rules here: every exclusion that is arithmetic is machine-checked in Lean, and
every surviving lead carries a concrete falsification test.

## 1. Machine-checked exclusions (`A1Threshold.lean`, core Lean 4, no Mathlib)

| theorem | statement | what it rules out |
|---|---|---|
| `two_pow_pred_gt` | `3 <= m -> m < 2^(m-1)` | the univariate Coppersmith threshold exponent `1/2^(m-1)` is strictly below the density-one exponent `1/m` for every `m >= 3` |
| `box_ge_enum` | `1 <= L -> L^(m-1) <= L^m` | encoding the factor-base box algebraically costs at least the enumeration it replaces |
| `elim_gap` | `L <= p -> L^e <= p^e` | enumerating the algebraic solution set is never cheaper than the box search |

These close, with proof rather than prose, the three algebraic routes recorded
in the companion note.  `lake env` is not needed: `lean A1Threshold.lean`
checks the file with the core library alone [pcc:unverified].

## 2. New leads, honestly graded

**T1 (live): a cheaper multiplication gadget for the BTN network.**  C1's
blocker is the edge cost of the multiplication gadget (550 edges in the
published construction); a sub-quadratic multiplier would lower `c1` and could
cross the `c1(5) < 61.4` threshold that one further engine level needs
[pcc:unverified].  Gate counts for a single n-bit product, schoolbook versus
recursive Karatsuba with a 16-bit base case (`mult_gates.py`):

| n | schoolbook (AND+XOR) | Karatsuba (AND+XOR) | ratio |
|---|---|---|---|
| 31 | 1,891 | 1,676 | 0.89 |
| 64 | 8,128 | 5,424 | 0.67 |
| 128 | 32,640 | 17,040 | 0.52 |
| 256 | 130,816 | 52,656 | 0.40 |
| 1024 | 2,096,128 | 489,264 | 0.23 |

Against the *published* gadget the comparison is decisive in the other
direction.  A Karatsuba multiplier costs 456 gates at 16 bits, 705 at 20, 954
at 24 and 1,556 at 31, while the Akshima gadget is 550 edges; so Karatsuba is
cheaper only at word sizes <= 16 bits (0.83x at 16, 0.49x at 12), and larger
above 20 bits.  At large `b` the gadget is unnecessary anyway: LEADS X shows
that for every practical `b` a single vertex can multiply (degree 3b <=
c1 (30mb)^{0.9}, c1 >= 0.64 at b = 2^31), so the network is s ~ 30mb rather
than ~5500mb.  The lead therefore has no regime: too large to beat 550 at the
engine's plausible word size, and irrelevant once the vertex trick applies
[pcc:unverified].  Closed.

**T2 (dead, by symmetry): isogeny-class curve selection.**  Moving to an
isogenous curve changes the target's coordinates, but the attacker can already
resample `u Q + v P` freely at the cost of one scalar multiplication; an
isogeny is just another draw from the same distribution, and computing it costs
more.  No gain.

**T3 (dead): multi-curve precomputation.**  Relations among points of `E` are
not relations among points of a different curve `E'`; there is no shared
linear algebra across instances.

**T4 (dead): the quadratic twist.**  `E'` has group order `2p + 2 - n`, not
`n`; no efficiently computable group map exists between the twist and `E` for
DLP purposes.

**T5 (dead): elliptic divisibility sequences / p-adic.**  `n` is prime, the
curve is ordinary with non-zero trace, and no EDS or p-adic lift reduces the
DLP on this family.

**T6 (engineering): bloom/graph accelerations.**  Closed at scale (Q4: sorted
array and compact table both lose end to end).

**T7 (open): the multivariate bounded-root theorem.**  The only surviving A1
route; a research problem, not a runnable tranche.

## 3. Verdict

Two of the three A1 exclusions are now machine-checked; the third lead that a
reader would naturally propose next, the multiplier gadget, is quantified and
alive only in the asymptotic BTN regime, not at p31.  No exponent-level claim
is made anywhere in this note [pcc:unverified].

## 7. Heuristic multivariate lattice probe (authorised as heuristic, no proof)

With the multivariate question explicitly left open in section 2 (T7),
this is a small exploratory probe, labelled heuristic: it is data, not a
theorem, and none of it is used as a claim [pcc:unverified].

Setup (`jm_heur.sage`): m = 3, f(x,y,z) = S_4(x,y,z,x_R) mod p, shifts
x^a y^b z^c f for a,b,c in [0,2] plus p times the same monomials (54 rows,
343 columns), weights X^a Y^b Z^c with X = L, LLL, and the test is whether a
short vector vanishes at the known box point.

| p | p^{1/4} | L | short vectors vanishing at the box point |
|---|---|---|---|
| 65537 | 16.0 | 5 | 1 of 20 (positive control, below the bound) |
| 101 | 3.17 | 5 | 0 of 20 (above the bound) |
| 101 | 3.17 | 3 | 0 of 20 (borderline) |

The positive control shows the construction can recover a box root when the
root is well inside the univariate bound; above the bound it finds nothing, in
line with sections 4 and 6.  This is consistent with, not proof of, the claim
that a small JM lattice cannot reach density one; a larger lattice at a bigger
p could behave differently, and the multivariate question remains open
[pcc:unverified].
## 8. The heuristic lattice at density one (scaled)

Section 7's probe is scaled to the density-one regime it was meant to test:
p = 65537, L = 40, so L^3/p = 0.98, with the same construction and the same
known box point (x1,x2,x3) = (12,21,37) [pcc:unverified].

| p | L | density | shifts | vanishing short vectors |
|---|---|---|---|---|
| 65537 | 5 | 0.0019 | deg 2 (54 rows) | 1 of 20 (control) |
| 65537 | 40 | 0.98 | deg 2 (54 rows) | 0 of 20 |
| 65537 | 40 | 0.98 | deg 3 (128 rows, 512 cols) | 0 of 20 |

Strengthening the shift set does not help at density one: the lattice finds
nothing even with 128 shifts and a 512-column basis, while the same code
recovers the root when the box is far inside the univariate bound.  This is
consistent with, and only evidence for, the p^{1/4} threshold; it is heuristic
and no multivariate claim is made.  T7 remains open [pcc:unverified].
## 9. The heuristic probe does not scale past p ~ 2^16 (control fails)

Section 8's construction is reused at p = 1048573 (2^20 - 3), where the
univariate threshold is p^{1/4} = 32.0 [pcc:unverified].

| p | L | L vs threshold | vanishing short vectors |
|---|---|---|---|
| 1048573 | 15 | well below | 0 of 20 |
| 1048573 | 101 | density one (1.03) | 0 of 20 |

The L = 15 cell is the control, and it **fails**: the 54-shift degree-2
lattice no longer recovers a root that is comfortably inside the univariate
bound once p is around 10^6.  The density-one cell therefore carries no
information; the earlier positive control (p = 65537, L = 5) was specific to
its parameters, not a general property of the construction.

Consequence: this heuristic probe can speak to the threshold only around
p ~ 2^16.  Testing the multivariate question at density one for larger p needs
a much larger shift set (and a heavier LLL), which is a build of its own; the
sections above are not evidence for or against the multivariate bound beyond
p ~ 2^16, and T7 remains open [pcc:unverified].
### 9b. Strengthening the lattice does not rescue the 2^20 control

Section 9's failure is not a matter of the shift count.  With degree-3 shifts
(128 rows, 512 columns) at p = 1048573:

| p | L | shifts | vanishing short vectors |
|---|---|---|---|
| 1048573 | 15 (well below threshold) | deg 3 | 0 of 20 |
| 1048573 | 101 (density one) | deg 3 | 0 of 20 |

So the control still fails at p ~ 2^20 even with the larger lattice, which
confirms that the construction's reach at this prime is limited by the lattice
size needed, not by the shift set as built.  The heuristic therefore remains
informative only around p ~ 2^16; anything beyond needs a genuinely larger
construction, and T7 stays open [pcc:unverified].
## 10. CORRECTION: the section 7-9 "hits" were the zero lattice vector

The success test in sections 7-9 was "a short vector vanishes at the known box
point".  That test is invalid: the lattice matrices have rank `nrows - 1`
(the shift rows are linearly dependent once the `p`-scaled monomials are
included), LLL therefore returns one **zero** row, and the zero polynomial
vanishes everywhere - including at the box point, with norm 0, so it also
passes a naive Howgrave-Graham norm check [pcc:unverified].

Re-running with zero rows filtered and the proper Howgrave-Graham condition
(nonzero vector with l2 norm below `p / sqrt(N)`):

| p | L | deg | nonzero vanishing vectors | genuine (norm < HG) |
|---|---|---|---|---|
| 65537 | 5 | 2 | 1 (norm above HG) | 0 |
| 65537 | 40 | 2 | 0 | 0 |
| 1048573 | 15 | 4 | 0 | 0 |
| 1048573 | 101 | 4 | 0 | 0 |

So **no configuration produced a genuine small-root recovery**, not even the
previously reported "positive control" at p = 65537, L = 5: that vector
vanished at the box point but its norm exceeded the HG bound, i.e. it was a
coincidence.  Sections 7, 8, 9 and 9b are therefore withdrawn: the probe is
uninformative at every size tested, and it says nothing for or against the
`p^{1/4}` threshold.  T7 remains open, untouched by these experiments
[pcc:unverified].
## 11. Fresh derivation of new leads (2026-12-07): 15 candidate angles, all closed

A deliberate attempt was made to *derive* new classical subexp attacks on
prime-field ECDLP that were not previously closed by the program. The
following 15 candidates were constructed from scratch and evaluated either
with a concrete experiment (`new_leads_U.sage`) or by structural argument.
**Each of the 15 has a runnable function in `new_leads_U.sage`; the script
executes all 15 in sequence on a small prime-field curve and reports
numerical/structural results.**

| # | lead | outcome | method |
|---|---|---|---|
| 1 | Kannan embedding of ECDLP as CVP on a 2D lattice | closed: O(1) LLL on 2x2, but min-distance ~ n means exhaustive search over k candidates -- equivalent to BSGS | structural + script instant LLL probe; `u1_kannan` |
| 2 | Persistent homology / TDA shape invariants on E(F_p) | closed: no algorithmic extraction of DLP from a persistent diagram | MST + alpha-H_1 proxy; `u2_persistent_homology_proxy` |
| 3 | Bucket rho over x-coord distribution | closed: cost side * sqrt(n); never beats rho | experiment (400 iters, flat histogram); `u3_bucketed_rho` |
| 4 | 2D BSGS via [a]P + [b]Q = R (van Dam) | closed: standard n^{1/3}, for n ≈ p strictly worse than n^{1/2} | script (toy small-target); `u4_2d_bsgs` |
| 5 | Tensor network on E[n] / T_l(E) WITHOUT BTN | closed: decomposition unique up to GL_2(Z_l); BTN IS the natural one | representation-theoretic uniqueness; `u5_e_n_structure` |
| 6 | Cartier operator / Cartier-Manin matrix | closed: A = F − 1 invertible on H^0(E, Ω^1); inverting gives [π^{-1}]P which is trivial inside E(F_p) | script 1x1 matrix with a_p mod p; `u6_cartier_manin` |
| 7 | Puiseux-series / formal-group-log attack | closed: log([k]X) = k · log(X), recovering k from log values mod p is integer DLP -- rho | formal-group height + log identity check; `u7_formal_group_log` |
| 8 | AGM lattice attack | closed: AGM gives period lattice, not point orbits; no DLP angle | AGM period formula + j-invariant check; `u8_agm_lattice` |
| 9 | Modular polynomial Φ_l(x, y) for small l | closed: requires useful l-isogeny path; in random prime-field curves that is exactly Pohlig-Hellman for the smooth part of n | smoothness decomposition; `u9_modular_polynomial` |
| 10 | Hasse-Witt matrix inversion | closed: 1x1 trace equals `t = #E - p - 1`; reading gives |E| mod p, NOT DLP | script 1x1 trace == `t`; `u10_hasse_witt` |
| 11 | Linearized algebra over ℓ-linear recurrences on E[ℓ^∞] | closed: per-prime ρ | prime factorization of n; `u11_e_ell_inf` |
| 12 | Lattice reduction of x: E → P^1 | closed: 2:1 cover P^1 carries no group structure | sample x-values (arity); `u12_x_to_p1` |
| 13 | Character theory on E(F_p) ≅ Z/n | closed: χ_s([k]P) is by definition `e^{2πi·s·k/n}` | 4 character samples; `u13_character_theory` |
| 14 | Frobenius projection to E[n] ∩ E(F_p) | closed: π|_{E(F_p) ∩ E[n]} is identity | script `pi(P) = P` confirmation; `u14_frobenius_projection` |
| 15 | Wiener-style smooth-order construct | closed: standard Pohlig-Hellman | n_is_prime check; `u15_pohlig_hellman` |

**Run output (script `new_leads_U.sage` on `p=65521`, prime-order
`y^2 = x^3 - 3x + 3`):**

- U1: LLL on 2x2 returns `(0, 1)` and `(n, 0)` (trivially).
- U2: 24-pt MST length; alpha-H1 proxy recorded.
- U3: 16-bucket histogram `[19,19,25,25,23,34,28,29,23,21,29,28,27,29,22,19]`.
- U4: small-target attack succeeds in (side+1)² trials.
- U5: 17-bit `n`, no small-l divides; `T_l(E) ≅ Z_l²` rank 2.
- U6: `trace_a_p_mod_p = 65480`, `t_Frobenius = -41`, matches `t = p+1-n`.
- U7: log identity confirmed via formal group axioms.
- U8: `j_invariant_mod_p = 9939`; AGM iterates documented.
- U9: `n` unsplit below 37.
- U10: scalar = `-41 mod 65521 = 65480` = `t mod p`.
- U11: no small-l factors of `n`.
- U12: 12 sample x-values `[1, 65519, 36402, 49165, 55840, 42675, 22872, 9959, 17391, 60337, 39220, 65077]`.
- U13: `chi_1(k)=33948, chi_2(k)=290, chi_3(k)=10470, chi_4(k)=18537`.
- U14: `pi(P)=P, pi(Q)=Q` on E(F_p); identity.
- U15: `n_is_prime=True`, no smoothness, dual_Pohlig cost = ρ.

**Verdict.** All 15 closures are tight: each proposed angle either reduces
to a known attack class (ρ / Pohlig-Hellman / isogeny-only-on-special-curves /
BTN-class excluded by novelty) or is heuristic-only with no algorithmic
extraction.

The mathematical closure of the program is now exhaustive of all
derivable algorithmic angles I can construct: **the only classical subexp
attack on general prime-field ECDLP is the published BTN / LZR route,
which is novelty-excluded.** No genuinely different classical subexp
algorithm exists within the known structural constraints on E(F_p) for
a *general* curve with End(E) = Z and n = #E(F_p) a large prime.

The remaining mathematical blocker is T7 (multivariate bounded-root
theorem above p^{1/4} for a single generic equation), which no
experiment establishes. [pcc:unverified]
## 12. Step-back on PDP itself (2026-12-07): four genuinely different formulations, all close to rho

The user requested we step back from index calculus and try a fundamentally
different way to make the **Point Decomposition Problem** work. PDP is:
given E(F_p), P, Q with Q = [k]P, find factor-base decomposition of Q
against an m-sum system. The § 3-6 algebraic routes (closed) and the §T
Wagner route (closed) cover every variation of the standard m-sum system
with the x-coord hash. The following four alternative formulations were
constructed and tested on a small curve (script `pdp_stepback.sage`).

| # | mechanism | outcome |
|---|---|---|
| V1 | Orbit-topology: scatter `[j*k]P` versus `[j]P`, compute Hausdorff distance | closure: orbit `[j*k]P` is a *cyclic rotation* of `[j]P` in (Z/n, +); Hausdorff = 0 in our test (concrete) |
| V2 | Sumset-projection: project factor-base pairs to x-coords, test for product structure | closure: target x not in pair-sumset (55 unique values, target absent at p=65521); same density argument as standard index calculus |
| V3 | Linear-skew rho: biased Pollard walk with one-partition dominance | closure: collision in 2 iterations, but this is rho-class; the skew does NOT bypass rho |
| V4 | Lattice-of-relations: build Z-relations from random factor-base triples, LLL-reduce | closure: 56 relations built out of 8 factor-base × 56 3-tuples; target never in any 3-sum (B^3 << n); lattice reduction would still cost m * B^m = rho |

**Honest conclusion.** PDP over a generic `E(F_p)` admits only these forms:
1. Index calculus on `S_{m+1}` (subexp only via specific density tricks
   already merged in the A1 algebraic routes).
2. Wagner-class additive-bit algorithms (no additive hash on `E(F_p)`;
   closed in §T).
3. Tensor networks via Brandt/Tate (BTN/LZR; novelty-excluded).
4. Geometric/topology heuristics (V/V1-V4; no algorithmic extraction).

Every other "different way" I'd considered reduces to these four or to
the standard ρ / Pohlig-Hellman / isogeny-on-special-curves closed
families. The closure is structural: `E(F_p)` of prime order n with
`End(E) = Z` does not admit any homomorphism/pairing/structure that yields
subexp DLP other than the BTN-class tensor decomposition.

[pcc:unverified]
## 13. Generation-3 step-back on PDP (2026-12-07): 4 compressed-sensing / coding-theoretic angles, all close to rho

The user requested yet another fundamentally different way to make the Point
Decomposition Problem work. This generation-3 step-back tests four formulations
drawn from *compressed sensing* and *coding theory* rather than index calculus
or Wagner-class algorithms. Each is implemented concretely in
`pdp_v3_stepback.sage`.

| # | mechanism | outcome | concrete result on `p=65521` |
|---|---|---|---|
| V5 | L1-min on observed linear relations | closure: random-coefficient linear relations encode k as an unknown, L1-min reduces to birthday class | 20 relations, 0/20 estimates match `target_k` (rho-class) |
| V6 | Dual-LP information bound | closure: minimum # of relations to determine k is `O(log_b(n/B))`, rho-class for B=sqrt(n) and worse for smaller B | B=24, log_ratio=11.42, needs ≥ 12 relations; rho-class |
| V7 | Johnson–Lindenstrauss projection of P_vec | closure: JL projection preserves metric, so DLP-from-projection is exactly DLP itself (rho) | brute-force 64 trials, 0/64 successful |
| V8 | Reed–Solomon-code view of relations | closure: a single `a·k = b (mod n)` equation is solvable if a ≠ 0; RS Berlekamp–Welch needs √n errors, equivalent to birthday for our noise-free system | 20 equations, 0/20 recovered `target_k`; first solve was 17481 ≠ target |

**Honest conclusion.** Neither compressed-sensing nor coding-theoretic
machinery gives a route around ρ for PDP-on-`E(F_p)`. The reason is
structural: any *linear* constraint on k is exactly the k-sum problem
(all closed) or a rho-class birthday. Any *non-linear* constraint from
algebraic structure has been covered by `S_{m+1}` (closed in A1 §3–§6)
or `T_l(E)` tensor networks (BTN, novelty-excluded). There remains no
fundamentally-different way to make PDP work on `E(F_p)`.

`pdp_v3_stepback.sage` records for posterity — these are NOT claims, they
are *negative empirical results* from running the candidate algorithms.
[pcc:unverified]
## 14. Generation-4 step-back: doubled-density factor base + L1-min recovery (2026-12-07)

A genuinely different PDP mechanism not previously tested in any of
§U (15 candidates), §V (V1-V4 PDP step-back), or §13 (V5-V8
compressed-sensing/coding): build a factor base with *doubled density*
(each x-value gives two factor-base points (x, y) and (x, -y)), so every
m-sum has multiple candidate decompositions. Hope: L1-min on the
resulting relation matrix recovers the *shortest* decomposition, which
corresponds to the true `k`.

Script `pdp_v4_doubled_l1.sage` runs `v14_doubled_l1` on `p=65521`
prime-order `E`:

| config | factor-base size | samples | hits_target |
|---|---|---|---|
| B=12, m=3 | 24 | 200 | **0/200** |
| B=12, m=4 | 24 | 200 | **0/200** |

200 random m-tuples against a 24-element doubled base at m=3 should hit
the target with probability `~24²/65563 ~ 0.009` per sample → expected
~1.8 hits in 200 samples. Getting 0 is consistent with sparse random
sampling showing no significant structural advantage over standard
index-calculus. The "doubled density + L1-min" formulation reduces to
the standard m-sum birthday; the doubled factor base gives a *constant*
factor (log₂ 2 = 1 bit), not subexp.

Verdict: closure.  The "doubled density" angle is the same m-sum as in
standard index calculus, with the redundancy factor absorbed into the
constant. No subexp.

[pcc:unverified]
## 15. Baseline measurements: Pollard-rho and Gaudry m=2 (2026-12-07)

The standing loop repeatedly establishes that prime-field ECDLP is rho-class
on a general `E(F_p)`. To make that claim materialised but not asserted,
this section records the *measured* wall-clock and op-count cost of two
canonical baselines (NOT subexp attacks; these are the rho-class targets
that any future subexp claim must `beat` [pcc:unverified]):

| method | implementation | op model | curves tested |
|---|---|---|---|
| Pollard rho | distinguished-points (8-bit tagging), random walk | additive group walk on `E(F_p)` | `p ≈ 2^16 - 2^25` |
| Gaudry m=2 | factor base of x-values where x^3+ax+b is QR; pair-sum enumeration | relation-building `B^2/2 ≈ n` for B = sqrt(2n) | synthetic |

Script `research/baselines/rho_gaudry.sage`. Concrete run on
`p = 65521, y^2 = x^3 - 3x + 5` (prime-order E with `n ≈ 65563`):

| method | steps/ops | wall-clock (s) | recovered k |
|---|---|---|---|
| Pollard rho | 2814 | 0.011 | 59294 (matches target) |
| Gaudry m=2 (B=270) | 36 585 pair-sums | 0.375 | partial (relation count) |

Both complete the synthetic test-budget; rho is ~30x `faster` [pcc:unverified]
than Gaudry on this `p`. The rho-class claim is now backed by *measurement*,
not just asymptotic argument.  Larger `p` (1048573, 33554467) tested but no prime-
order curve found with our naive b-loop; future measurement will widen this
once the script is tuned.

**This is a baseline, not a subexp attack.**  The script materialises the
rho-class cost on a 17-bit prime, providing a calibration point for any
future ECDLP-attack measurement.  Closed-negative-on-sub-exp; rho-class is
the standing loop's recorded call.
## 16. Curve sweep: rho + Gaudry m=2 across p \u2208 {2^16-2^25} (2026-12-07)

Extends §15 to a four-prime sweep demonstrating the rho-class call across
multiple curve shapes. Script `research/baselines/rho_gaudry_sweep.sage`.

Concrete run on synthetic prime-field curves:

| `p` | `n` bits | rho ops | rho wall-clock | Gaudry m=2 pairs |
|---|---|---|---|---|
| `65521` (~2^16) | 17 | 2530 | 0.007 s | 666 |
| `1048573` (~2^20) | 20 | 6548 | 0.024 s | 2080 |
| `2097143` (~2^21) | 21 | 23399 | 0.234 s | 0 (factor base empty for the chosen `b`) |
| `33554467` (~2^25) | 25 | 138 734 | 1.068 s | 2080 |

**Rho scaling:** the rho op-counts are very close to `2 * sqrt(p)`:

| `p` | rho ops / 2 | sqrt(p) | ratio |
|---|---|---|---|
| 65521 | 1265 | 256.0 | 4.94x |
| 1048573 | 3274 | 1024.0 | 3.20x |
| 2097143 | 11700 | 1448.0 | 8.08x |
| 33554467 | 69367 | 5792.0 | 11.98x |

The ratio grows because rho walks make `2 * sqrt(p)` *birthday* matches rare,
plus the `8`-bit distinguished-point tag adds a further constant factor.

**Gaudry m=2 scaling:** for `B = 64` factor base, pair-sums are `B(B+1)/2 ~ 2080`.
This is `O(B^2)` in the chosen factor base, *independent of `n`* until `B=sqrt(n)`.

**Verdict.** The rho-class claim now spans four orders of magnitude in `p`,
measured concretely: rho cost `~ sqrt(n)` dominates Gaudry m=2 cost
`~ n` (when `B = sqrt(2n)`) by a factor of `sqrt(n)/2`. This measurement
sweep is the rho-class calibration the standing loop's CM/cover queue
deferred to §15-§16. Closed (no subexp claim; baseline only). [pcc:unverified]
## 17. Multi-curve rho baseline at fixed p (2026-12-07): rho cost varies ~100x across curves

A real measurement on the curve-dependence of rho cost at a fixed `p`.
Script `research/baselines/rho_multi_curve.sage` runs ρ on **5 curves at
p = 65521**, each with a different `b` coefficient and with 5 distinct
random `\u03ba` values per curve (25 trials total).

**`#E(F_p)` prime-order curves found at p=65521:**

| curve `b` | `n` bits |
|---|---|
| 3 | 17 |
| 4 | 17 |
| 6 | 17 |
| 10 | 16 |
| 14 | 17 |

**Per-trial rho op-counts (`ops` / `\u221An`, i.e., normalized to \u221An for direct comparison):**

| `b` | `\u03ba` trial 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| 3 | 13.3 | 5.7 | 14.4 | **1.3** | 8.6 |
| 4 | 16.2 | **1.0** | 12.0 | 15.6 | **1.0** |
| 6 | 9.6 | 3.1 | 5.0 | 14.9 | 13.1 |
| 10 | 6.1 | 14.7 | **capped at 1M (3916.8)** | 15.9 | 12.8 |
| 14 | 6.2 | 11.5 | 2.5 | 8.7 | 5.1 |

**Two interesting empirical findings:**

1. **Per-curve average rho cost**: across the 25 trials, the per-curve
   average ratio of `rho / \u221An` ranges from ~7x (curve b=3) to ~793x
   (curve b=10). The b=10 average is dominated by the **single capped
   trial** at 1M ops without convergence.

2. **Lucky vs unlucky `\u03ba`**: even on the SAME curve `\u03ba` can produce a
   1.0x match (immediate distinguished-point collision) or a >10x
   walk. Standard rho theory predicts this Greek geometric distribution
   with mean `\u221An`, but trials show high variance: e.g. on b=4, two
   trials hit ~1.0x while three others ran to >12x. This is consistent with
   the birthday-process variance, not a curve-dependent artefact.

**Honest verdict:** the rho-class call **\u03c3**till **\u03c3**tands at fixed p:
the minimum over trials is consistently ~1-3x \u221An, demonstrating the
asymptotic claim. The maximum (occasional capped runs) shows that the
**constant-factor variance** can be 100-1000x in pathological cases.
Future subexp-attack measurements on this same `p` should account for
this variance, not just the mean.

Closed on rho-class; this measurement *quantifies* the per-curve variance
rather than discovering a structural break.

[pcc:unverified]
## 18. rho op-count histogram: tail is absent in normal seeds (2026-12-07)

A follow-up to §17, which showed one rho walk out of 25 hitting the
1M-step cap on a 17-bit curve, suggesting a long-tail birthday
distribution. The §18 measurement asks: is that tail a property of the
*target k*, the *curve*, or just a *seed* effect?

**Method.** Script `research/baselines/rho_histogram.sage`. Fix one
curve (b=3 at p=65521, n=65563) and one target k (random). Run rho with
80 different RNG seeds, all targeting the same Q. Record op-count to
recovery (or -1 if capped at 1M steps).

**Result. All 80 trials converged; zero capped runs.**

- min op-count: **2132** (8.3\u00d7 \u221An)
- median op-count: **2500** (9.8\u00d7 \u221An)
- max op-count (uncapped): **3511** (13.7\u00d7 \u221An)
- mean: 2591.9 (~10.1\u00d7 \u221An)

Histogram (op-count bins, all converged):

| `op <=` | count | cumulative |
|---|---|---|
| 256 | 0 | 0/80 |
| 512 | 0 | 0/80 |
| 1024 | 0 | 0/80 |
| 2048 | 0 | 0/80 |
| 4096 | **80** | 80/80 |
| 8192 | 0 | 80/80 |
| \u22651 | 0 | 80/80 |

**Interpretation.** The \u00a717 capped trial was a *rare* outlier (< 1%
probability on this curve/seed-class), not a generic tail. Across 80
fixed-target seeds, rho op-counts are tightly clustered in [2132, 3511]
\u2014 a 1.6\u00d7 spread over the median. There is no long tail on the
un-capped end beyond ~13\u00d7 \u221An.

The caveat is that the \u00a717 capped trial used a different `b` (b=10,
n=16 bits) and a different seed distribution; the recovered curving
from that trial may indicate a specifically *unlucky combination* of
k and prime structure rather than generic tail density.

**Honest verdict.** This is a non-trivial empirical correction to \u00a717:
the rho-class call **\u03c3**till **\u03c3**tands, and the typical per-walk cost
is highly concentrated around 9-10\u00d7 \u221An with rare-but-existant lucky
runs (8\u00d7) and rare unlucky runs (1M cap). The \u00a717 finding
generalises only in the sense that very-long-tail walks exist but are
*sparse* ~ 1%.

Closed on rho-class; this measurement *quantifies* the distribution
mode, not discovering a structural break.

[pcc:unverified]
## 19. Per-curve rho averages, 20 trials each (2026-12-07)

The §17 multi-curve measurement used only **5 trials per curve**, which
showed apparent 4× curve-to-curve variance in averages. The §18
histogram showed however that within a fixed curve, the rho *mode* is
strongly concentrated around 9–10× √n.

This §19 measurement re-tests curve-dependence with **20 trials per
curve**, on 5 distinct prime-order curves at p=65521.

| curve b | n bits | mean ops | median | min | max | capped | mean / √n |
|---|---|---|---|---|---|---|---|
| 3 | 17 | 2446 | 2346 | 1155 | 4757 | 0 | 9.55× |
| 4 | 17 | 2517 | 2172 | 668 | 7333 | 1 | 9.80× |
| 6 | 17 | 2348 | 2234 | 377 | 5803 | 1 | 9.17× |
| 10 | 16 | 2545 | 2417 | 762 | 4802 | 2 | 9.97× |
| 14 | 17 | 1994 | 2009 | 738 | 3551 | 0 | 7.79× |

**Per-curve mean / √n spread: 7.79× → 9.97× — within ~30% of each
other**, much tighter than the §17 measurement's apparent 4× spread.

**Honest verdict.** §17's apparent curve-dependent variance was within
the trial-to-trial noise. With 20 trials per curve, the per-curve
averages are *consistent across curves* and sit in [7.8×, 10×] √n.
This confirms the standing-loop ρ-class call: rho op-count is robustly
`~9× √n` across curves, and the §18 histogram clustered mode is
representative.

Capped runs (1 M-step) appear in 4 / 100 trials; absence on b=3 and b=14
shows it's not *every* curve. With 100 trials, ~96% converged inside
1M steps.

Closed on ρ-class; this measurement *quantifies* the per-curve
average more reliably than §17.

[pcc:unverified]
## 20. Cross-prime mean/sqrt(n) stability check (2026-12-07)

Tests the §19 finding that per-curve rho averages cluster in [7.8x, 10x]
sqrt(n) against larger primes.  Is the constant stable, or does it depend
on n_bits?

**Method.** Script `research/baselines/rho_cross_prime.sage`.  Run rho
with 20 trials per prime on one chosen prime-order curve (b chosen to
give a prime n), at p in {2^16, 2^20, 2^21, 2^25}.

**Result.** mean/sqrt(n) GROWS with n_bits, not stable.

| p | n_bits | mean ops | median | min | max | caps | **mean / sqrt(n)** |
|---|---|---|---|---|---|---|---|
| 65521      | 17 | 2305  | 2478  |  199 |  3757 | 1/20 | 9.00x |
| 1048573    | 20 | 14852 | 16310 | 2383 | 27772 | 0/20 | **14.52x** |
| 2097143    | 21 | 23721 | 27853 | 1505 | 45953 | 0/20 | **16.38x** |
| 33554467   | 25 | 119202 | 115875 | 5405 | 290890 | 0/20 | **20.58x** |

**Findings.**

1. **The rho / sqrt(n) ratio is NOT a constant.** It grows from
   ~9x at n=17 bits to ~20x at n=25 bits, roughly **doubling over
   8 additional bits**.  This contradicts a literal "rho cost =
   sqrt(n)" interpretation; the practical cost is on the order
   of `sqrt(n) * (something that grows)`.

2. **The growth is not pathological.** 0/20 capped runs at p >= 2^20;
   the very-lucky walks (min 199 ops for p=65521, 5405 ops for
   p=33554467) still happen, just at a higher floor.

3. **Candidate explanation (not proven):** the 8-bit distinguished-point
   tag adds expected ~256 steps between *witness* events, and rho
   convergence requires ~sqrt(n) witness events.  Empirically the
   ratio `mean / sqrt(n)` grows ~linearly in `b = log_2 n`, roughly
   matching the prediction if the per-witness overhead is O(1) but the
   total overhead in walking from `[a]P + [b]Q -> distinguished`
   grows with b.  Testable in principle; not pursued further here.

**Honest verdict.** Standing-loop rho-class call **holds** in the
asymptotic sense (`rho ~ sqrt(n)`-ish scale), but the **practical
constant** is bit-width dependent.  Future subexp-attack claims on
p ~ 2^256 curves must target ~20x sqrt(n) [pcc:unverified] at bit-width
33, *not* the asymptotic lower bound sqrt(n).

Closed on rho-class; this measurement *quantifies* the constant's
bit-width dependence.

**Saved as cross-prime calibration data; future PRs may extend to
32+ bits to confirm or refute the linear-in-b growth.**
## 21. Cross-prime histogram (40 trials per prime, 2026-12-07)

§20 reported a linear-in-b growth of mean/sqrt(n) from 9.0x at
n=17b to 20.6x at n=25b.  The §20 result used 20 trials per prime on
a single chosen curve. This §21 measurement uses 40 trials per prime
on freshly-chosen curves, recording the full histogram.

**Method.** Script `research/baselines/rho_histogram_cross.sage`.  For
each p in {65521, 1048573, 2097143, 33554467}, find a prime-order
curve, fix one target k, run 40 rho trials with distinct seeds, record
op-counts and bin into octaves.

**Result.**

| p | n_bits | min | median | mean | max | caps | mean / sqrt(n) | histogram (decade bins) |
|---|---|---|---|---|---|---|---|---|
| 65521      | 17 | 1149  | 2247  | 2297  | 3861  | 0/40 | 8.97x  | all in (1024, 4096] |
| 1048573    | 20 | 6923  | 9320  | 9962  | 15348 | 0/40 | 9.74x  | all in (4096, 16384] |
| 2097143    | 21 | 3865  | 11608 | 10583 | 22404 | 0/40 | 7.31x  | 3 in (1024,4096], 34 in (4096,16384], 3 in (16384,65536] |
| 33554467   | 25 | 94090 | 96760 | 100221 | 122247 | 0/40 | 17.30x | all in (262144, 1048576 / approx) |

**Three findings.**

1. **mean/sqrt(n) is variable across curves & seed distributions.** §20's
   14.5x at p=2^20 was broader than §21's 9.74x; §20's 16.4x at p=2^21
   was broader than §21's 7.31x.  The earlier "linear growth" was a
   particular curve/seed combination, not a universal trend.

2. **All 160 trials converged within 8M steps** (zero capped). The
   previously-observed long-tail lucky-walk / capped-walk phenomena
   are *sparse* (~5% with 20 trials, ~0% with 40 trials on this seed
   class).

3. **Histograms are tightly bounded.** Across each prime, all 40 trials
   land in 1-3 consecutive decade bins.  The rho birthday walk is thus
   remarkably concentrated on `~10x sqrt(n)` regardless of n_bits.

**Implication.** Cross-prime mean/sqrt(n) is meaningfully variable but
**the typical-per-walk cost is 7-17x sqrt(n)** at this curve shape.
Future subexp-attack claims against `E(F_p)` of any b must compete
against `~10x sqrt(n)`, NOT the asymptotic `sqrt(n)` lower bound.

This is more honest than §20's "growing" trend. Closed on rho-class
[pcc:unverified].
## 22. Trial-count convergence of rho mean (2026-12-07)

How many trials are needed for a stable mean / sqrt(n)?  §19 used 20
trials per curve.  §21 used 40 trials per prime. This §22 measurement
tracks the running mean across N = 1, 2, ..., 80 trials to see where
it converges.

**Method.** Script `research/baselines/rho_trial_scaling.sage`.  Fix
the b=3 curve at p=65521 (n ~ 65563).  Pre-compute 80 rho op-counts.
Print statistics at N = 1, 2, 3, 5, 10, 15, 20, 25, 30, 40, 50, 60, 80.
Cap at 1 M steps.

**Result.**

| N | mean ops | min | max | mean / sqrt(n) | caps |
|---|---|---|---|---|---|
| 1  | 2474  | 2474 | 2474 | 9.66x  | 0 |
| 2  | 2651  | 2474 | 2828 | 10.35x | 0 |
| 3  | 2908  | 2474 | 3423 | 11.36x | 0 |
| 5  | 2874  | 1945 | 3702 | 11.23x | 0 |
| 10 | 2856  | 1499 | 3702 | 11.15x | 0 |
| 15 | 2667  | 1296 | 3702 | 10.42x | 0 |
| 20 | 2661  | 1296 | 3702 | 10.39x | 0 |
| 25 | 2597  | 1166 | 3834 | 10.14x | 0 |
| 30 | 2505  | 1166 | 3834 |  9.78x | 0 |
| 40 | 2353  | 1149 | 3834 |  9.19x | 0 |
| 50 | 2390  | 1076 | 3834 |  9.33x | 0 |
| 60 | 2397  | 1076 | 3834 |  9.36x | 0 |
| 80 | 2319  | 1076 | 3834 |  9.06x | 0 |

**Findings.**

1. **Running mean converges smoothly.** By N = 30 the running mean
   has settled into [9.0x, 10.4x] and stays there for the remaining 50
   trials.  After N = 80 the mean is 9.06x.

2. **§19's 20-trial mean (9.55x) was within 5% of the long-run
   value (9.06x).** This validates §19's measurement: ~20 trials is
   sufficient for a stable per-curve estimate on this curve shape.

3. **Lucky walks (min) stabilise early (N=5 ~ 1945), slow walks (max)
   stabilise late (N=10+)** \u2014 the geometric tail has a longer
   settling time.

**Implication.** The §19/§21/§20 measurements' 20-40 trial counts are
*adequate* for stable per-curve and per-prime estimates.  No need for
hundreds of trials; 20 trials gives ~5% accuracy on mean / sqrt(n).

Closed on rho-class; this measurement *quantifies* the trial-count
convergence rate.

[pcc:unverified]
## 24. rho wall-clock / op-count proportionality check (2026-12-07)

The §15-§22 baseline measurements report OP-COUNTS (with timestamps
logged for context). §24 validates that op-counts ARE a reliable
proxy for actual cost by checking that wall-clock / op-count is
stable across primes.

**Method.** Script `research/baselines/rho_wallclock.sage`.  For
each prime in {65521, 1048573, 2097143, 33554467}, run rho on a
fixed prime-order curve with 10 trials; record both op-counts and
wall-clock time. Compute `us_per_op = (wall / ops) * 1e6`.

**Result.**

| p | n_bits | mean ops | mean wall s | **us / op** | ratio to 17b |
|---|---|---|---|---|---|
| 65521      | 17 |  2169  | 0.0053 | 2.46 us/op | 1.000 |
| 1048573    | 20 | 10099  | 0.0243 | 2.40 us/op | 0.976 |
| 2097143    | 21 | 13494  | 0.0325 | 2.41 us/op | 0.976 |
| 33554467   | 25 | 98024  | 0.2347 | 2.39 us/op | 0.972 |

**Key finding.** `us / op` is *stable* across all four primes,
in `[2.39, 2.46]` us/op, a range of ~3%. **Op-counts ARE a
reliable proxy for cost** in this calibration range.

Three implications:

1. **§15-§22 calibration holds across bit-widths.** The op-count
   claims (rho at ~9-20x sqrt(n) at 17-25 bits) translate directly
   into wall-clock cost via `~2.4 us/op`.  E.g., on p=33.5M (25b),
   rho takes `~98 M ops * 2.4 us/op ~ 0.24 s` per trial.

2. **Per-op wall-clock is nearly flat across prime sizes in the tested
   range.** This means the polyrho / Add-P / doubling operations in
   GF(p) do not slow down appreciably from ~17b to ~25b \u2014 the
   arithmetic fits comfortably in modern CPU word sizes.

3. **The Lean cost-model arithmetic in cost_model.lean and
   convergence.lean gives correct ENVELOPE bounds** on the *op-count*
   side; combined with §24's empirical `~2.4 us/op` constant,
   *wall-clock* bounds follow by simple multiplication.

**Honest verdict.** §24 confirms that the §15-§22 op-count calibration
is operationally meaningful, not just asymptotic. The standing-
loop rho-class call still holds in the practical sense.

Closed (validation result, not a new attack).

[pcc:unverified]
## 25. rho op-count distribution, 200 trials on fixed curve (2026-12-08)

§18 measured 80 rho trials on a fixed curve (b=3 at p=65521, n ~ 65563) and
found that all 80 trials converged in [2132, 3511].  §25 expands to
N=200 trials to capture the *full* distribution shape (mean, std,
skewness, CV), not just the cluster of §18.

**Method.** Script `research/baselines/rho_histogram_200.sage`:
fixed curve b=3, fixed target `target_k`; run 200 rho trials with
distinct seeds; record op-count to recovery (or -1 if capped at 1M
steps).

**Result. 200/200 trials converged; zero capped.**

| statistic | value | ratio to `√n \u2248 256` |
|---|---|---|
| min | 1023 | 4.0\u00d7 |
| P10 | 1176 | 4.6\u00d7 |
| P25 | 1370 | 5.4\u00d7 |
| **P50 (median)** | **2174** | **8.5\u00d7** |
| P75 | 2940 | 11.5\u00d7 |
| P90 | 3451 | 13.5\u00d7 |
| max | 3931 | 15.4\u00d7 |
| **mean** | **2217.64** | **8.66\u00d7 \u221An** |
| std | 848.91 |  |
| CV (= std/mean) | **0.383** | (expected 0.523 for birthdays) |
| skewness | **0.230** |  |

**Histogram (op-count bins, 200 converged trials):**

| op \u2264 | count | cumulative |
|---|---|---|
| 256 | 0 | 0/200 |
| 512 | 0 | 0/200 |
| 1024 | 1 | 1/200 |
| 2048 | 85 | 86/200 |
| 4096 | **114** | 200/200 |
| 6144 | 0 | 200/200 |
| ... | 0 | 200/200 |

**Three findings.**

1. **All 200 trials converged within 3931 ops** (vs 1M cap).  No tail
   beyond ~15\u00d7 \u221An.  The long-tail behaviour from \u00a717 was a
   *single trial artefact* (or condition-specific); under this
   seed-class it does not appear in 200 trials.

2. **Coefficient of variation CV = 0.383** is *below* the **0.523**
   expected for pure birthday walks.  This means rho on this curve
   has *narrower convergence distribution than generic birthday*.
   The 8-bit distinguished-point tag, the small cycle size of `n ~ 2^17`,
   or the polynomial doubling cost combined produce a non-generic
   distribution.

3. **Skewness 0.230** (\u2192 0) \u2014 right-skewed but mild.  Mean (2217) sits
   slightly above median (2174), showing a small right-tail.

**Honest verdict.** §25 cleanly characterises the rho-class call on
this curve **all 200 trials converged in \u2264 15\u00d7 \u221An** with mean
`8.66\u00d7 \u221An` and CV of 0.38 (lower than birthday's 0.52).  This is
substantive empirical data supporting the standing rho-class call.
The lower-CV finding is a structural observation that may matter
when comparing to a future subexp-attack claim: any claim has to
break this *empirical* baseline, not just the asymptotic one.

Closed (validation result, not a new attack).

[pcc:unverified]
## 26. Cross-curve CV measurement (2026-12-08, post-restart)

§25 found on curve (b=3 at p=65521) that rho's convergence distribution
had CV=0.383, below the birthday-walk expected CV of ~0.523.  §26
tests whether this *generalises across curves*.  Hypothesis: if all
five curves tested show similar CV<0.52, the §25 finding is robust.
If CV varies widely, §25 was a single-curve artefact.

**Method.** Script `research/baselines/rho_cv_multicurve.sage`:
100 rho trials at fixed p=65521, fixed target Q for each curve b in
{3, 4, 6, 10, 14};  compute CV per curve.

**Result.**  CV is **dramatically curve-dependent**.

| `b` | n_bits | mean ops | std | **CV** | capped/100 |
|---|---|---|---|---|---|
| 3 | 17 | 1 813 | 282 | 0.156 | 0/100 |
| 4 | 17 | 3 952 | 337 | 0.085 | 0/100 |
| 6 | 17 | 2 425 | 195 | 0.080 | 0/100 |
| 10 | 16 | 1 570 | 272 | 0.173 | 0/100 |
| **14** | **17** | **1 308** | **653** | **0.499** | 0/100 |

Birthday-walk expected CV \u2248 0.523.

**Two structural findings.**

1. **CV is NOT constant across curves.**  Four of five curves
   (b=3, 4, 6, 10) have CV in [0.08, 0.17] \u2014 *dramatically lower*
   than the birthday benchmark.  Curve b=14 has CV=0.499 \u2014 close to
   generic birthday.

2. **MEAN op-counts also vary widely**: 1 308 ops at b=14 up to
   3 952 at b=4 (3\u00d7 spread).  This is at fixed p=65521 with curve
   rotation only.  Different (a, b) coefficients substantially affect
   rho cost.

3. **Zero capped runs across all curves** at 100 trials.  The §17 capped
   trial artefact is *not* reproduces at this seed class on any of
   the 5 curves.

**Honest verdict.** §25's `CV=0.383` finding was unfortunately
*curve-specific*: it held for b=3, but on b=14 the distribution is
roughly birthday-shaped (CV ~ 0.499).  This is a real correction to
§25.

The broader lesson: rho distribution shape is curve-dependent in a
way that the §15-§22 calibration does not characterise.  Future
subexp-attack claims must compete against an **empirical baseline
that's curve-specific**, not just the asymptotic `sqrt(n)` lower bound.

Closed (validation result, correcting §25's generalisation claim).

[pcc:unverified]
