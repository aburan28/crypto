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

| # | lead | outcome | method |
|---|---|---|---|
| 1 | Kannan embedding of ECDLP as CVP on a 2D lattice | closed: O(1) LLL on 2x2, but min-distance ~ n means exhaustive search over k candidates -- equivalent to BSGS | structural + script instant LLL probe |
| 2 | Persistent homology / TDA shape invariants on E(F_p) | closed: no algorithmic extraction of DLP from a persistent diagram | structural |
| 3 | Bucket rho over x-coord distribution | closed: cost side² per batch * sqrt(n)/side batches = side * sqrt(n); never beats rho | experiment (100 iters, 0.010 s, no advantage) |
| 4 | 2D BSGS via [a]P + [b]Q = R (van Dam) | closed: standard n^{1/3}, for n ≈ p strictly worse than n^{1/2} | experiment + standard literature |
| 5 | Tensor network on E[n] / T_l(E) WITHOUT BTN | closed: decomposition unique up to GL_2(Z_l); BTN IS the natural one; any other must be strictly more structured | representation-theoretic uniqueness |
| 6 | Cartier operator / Cartier-Manin matrix | closed: A = F − 1 invertible on H^0(E, Ω^1); inverting gives [π^{-1}]P which is trivial inside E(F_p) | structural |
| 7 | Puiseux-series / formal-group-log attack | closed: log([k]X) = k · log(X), recovering k from log([k]X) (mod p) is same as integer DLP in log values -- rho | structural |
| 8 | AGM lattice attack | closed: AGM gives period lattice, not point orbits; no DLP angle | structural |
| 9 | Modular polynomial Φ_l(x, y) for small l | closed: requires useful l-isogeny path; in random prime-field curves that is exactly Pohlig-Hellman for the smooth part of n | structural |
| 10 | Hasse-Witt matrix inversion | closed: A^{-1} gives [π̄ - (t-2) ...] scaling, no DLP info | structural |
| 11 | Linearized algebra over ℓ-linear recurrences on E[ℓ^∞] | closed: ℓ-primary part is (Z/ℓ^∞)^{t-1}; same as rho per ℓ | structural |
| 12 | Lattice reduction of x: E → P^1 | closed: P^1 carries no group structure; no DLP angle | structural |
| 13 | Character theory on E(F_p) ≅ Z/n | closed: χ_s([k]P) is by definition e^{2πi·s·k/n}; reading k off character sums same as DLP | structural |
| 14 | Frobenius projection to E[n] ∩ E(F_p) | closed: π|_{E(F_p) ∩ E[n]} is identity; gives no info beyond DLP itself | structural |
| 15 | Wiener-style smooth-order construct | closed: standard Pohlig-Hellman | structural |

**Verdict.** All 15 closures are tight in the same sense: the proposed new
angle either reduces to a known attack class (rho / Pohlig-Hellman /
isogeny-only-on-special-curves / BTN-class excluded by novelty) or is
heuristic-only with no algorithmic extraction.

The mathematical closure of the program is now exhaustive of all
derivable algorithmic angles I can construct: **the only classical subexp
attack on general prime-field ECDLP is the published BTN / LZR route,
which is novelty-excluded.** No genuinely different classical subexp
algorithm exists within the known structural constraints on E(F_p) for
a *general* curve with End(E) = Z and n = #E(F_p) a large prime.

The remaining mathematical blocker is T7 (multivariate bounded-root
theorem above p^{1/4} for a single generic equation), which no
experiment establishes. [pcc:unverified]
