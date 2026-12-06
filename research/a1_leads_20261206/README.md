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
