# Smoothness representations for `E(F_p)`: what a representation can and cannot do

> **REVISION 2 (2026-12-10). The central claim of revision 1 is withdrawn.**
> Theorem 5 (the k-SUM barrier) and Corollary 5.1 are wrong as stated; Theorems
> 1-4 are correct only in narrower scopes than the text gives them; and the
> screen's power was overstated. Read [`ERRATA.md`](ERRATA.md) first. The
> *measurements* stand; the inferences drawn from them in revision 1 do not.
> The text below is revision 1, marked inline, kept so the error is visible.
> Revision 2.1 adds replication and a power analysis in
> [`REPLICATION.md`](REPLICATION.md).


**Status:** position note with four proofs, one conditional barrier, one
measured screen, and thirteen leads with pre-stated close conditions. Fourth
batch in the lane opened by `research/prime_field_smoothness_leads_20261209/`
(PR #7585). No attack, no performance claim, no `PCC-*` record. Every number
below is `[pcc:unverified]` until a signed verdict exists.
**Date:** 2026-12-10.
**Branch:** `opencode/smoothness-representation-leads-20261210`.
**Companions:** `research/cm_smoothness_20261204/` (PR #6900, the CM
class-index measurement), `research/decomposition_envelope_20261209/`
(PR #7594, the exact envelope), `research/notes/ecdlp-general/RESEARCH_REPRESENTATION_STRUCTURE.md`
(the category-change framework), and the out-of-repo lead atlas
(`knowledge/leads/ecdlp/`, 163 leads) whose IDs are cited as `LEAD-*`.

## 0. Verdict

The question "find a representation that reveals smoothness between elliptic
curve points" has a sharper answer than a survey: **at the parameters where
index calculus would need it, the representation cannot be small, cannot be
homomorphic, and cannot be multiplicative.** Four short theorems say why, and
they are not independent restatements — together they pin the only place where
work can pay. A fifth, conditional result then prices that place: the remaining
tester is a `k`-SUM instance, and `k`-SUM does not bend.

1. **Homomorphic labels are worthless or perfect.** If a smoothness test is a
   function of a group homomorphism, the homomorphism is injective, so the
   label is as large as the group (Theorem 1). This *derives* the measured
   `cm_smoothness` screening rule rather than assuming it: the CM class index
   is a ring homomorphism, hence must be the discrete logarithm, which is
   exactly what PR #6900 measured in 25/25 trials.
2. **The factor base has no additive structure to exploit.** The x-interval
   factor base is nearly Sidon: the doubling quotient is `0.97-0.98` at
   `p = 10^5` to `2 x 10^5` (`[pcc:unverified]`), so there is no Freiman
   homomorphism to a low-rank lattice. Measured across five families
   (interval, AP in `x`, multiplicative subgroup, Dickson image, random), every
   one has `kappa >= 0.966`; the *exponent*-defined base `{[i]G}` alone has
   `kappa = 0.084`, and building it requires the discrete logarithm
   (Corollary 5.1). This also explains why the earlier additive-energy scan saw
   ratio `1.00` against random: the statistic was right, and the structure is
   genuinely absent.
3. **There is no multiplicative coordinate on a curve.** `Hom(E, G_m) = 0`,
   and the only multiplicative exposure is a pairing into `mu_N`, which needs
   `N | p^k - 1`. Prime-field curves publish no such datum. So the
   `F_p^*`-style smoothness test — the thing that makes index calculus work —
   has no curve analogue at cryptographic parameters.
4. **A certificate cannot be shorter than the witness.** Any label that
   decides membership and lets you recover a decomposition carries
   `Omega(log N)` bits, and the only cheaply verifiable such certificate is the
   tuple itself. Compression and witness recovery cannot both be had.
5. **The remaining tester is meet-in-the-middle-bound.** Decomposition is
   `m`-SUM on the factor base, so under the k-SUM conjecture `T_D >=
   B^(ceil(m/2) - o(1))`, and the charged pipeline is at least
   `N^(1/2 - o(1))` at every arity — never below rho (Theorem 5). The `F_p^*` sieve escapes this
   because its tester is integer factorization; Theorem 3 says the curve has no
   such structure. The two theorems are the two halves of one explanation.

The positive content is the operational target that replaces the search for a
representation: to reach `sqrt(N)` at arity `m` you need a *tester*, not a
label, with cost at most

```text
T_D  <=  N^((m-2)/(2m)) / m!        (section 1.3).
```

At `m = 3` that is `sqrt(B)/6`; the meet-in-the-middle decoder is `B^2`, a gap
of `6 B^(3/2)`. Theorem 5 says that gap cannot be closed without refuting the
k-SUM conjecture or finding a factor base with genuine additive structure.
The screen in section 6 is the first instrument reading on whether any cheap
label closes the gap in the other direction, and the reading is negative: the
best cheap label carries `0.3%` of the available information, and a homomorphic
image of the true logarithm carries zero on 21 of 22 label-instance pairs
(`[pcc:unverified]`).

Thirteen surviving leads are in [`LEADS.md`](LEADS.md). None of them asks for
a representation; each asks for a *tester* or a *transport*, and each states
the number that closes it.

### 0.1 Relation to the third lead batch (PR #7585)

`research/prime_field_smoothness_leads_20261209/` proposed 12 leads and two
obstructions. This batch is complementary, and the differences are deliberate:

| | third batch (PR #7585) | this batch |
|:--|:--|:--|
| object | 12 *encoders* and solver mechanisms (dual tangents, split cubics, jets, DRAT, MaxSAT, Gröbner walk, witness slices, FFT screen, zeta tables, LSH, MUS, carry intervals) | the *cost target* a decoder must hit, plus the label information question |
| obstruction 1 | a homomorphism from prime cyclic `G` to a *torsion-free* group is zero | Theorem 1 covers **every abelian target**, including `Z/q` |
| obstruction 2 | a selector without a cheap section is not a solution | Theorem 4 turns this into a length bound on the label |
| new | - | Theorems 2 (Freiman/Sidon) and 3 (`Hom(E,G_m)=0`), Corollary 1.2 (compression budget), the MI screen, and a measured `kappa` |
| status | all 12 `designed, not run` | four proofs, one conditional barrier, one screen run on three instances, 13 leads `designed, not run` |

Theorem 1 strictly generalizes the third batch's torsion-free obstruction:
`k mod q` is a homomorphism to a torsion group, and it is exactly what the
screen tests. Two of my leads overlap a third-batch lead and are named as such
in `LEADS.md`: L9 (large-prime residual yield) is adjacent to
`LEAD-SMOOTH-maxsat-partial-relations`, and L7 (measured `d_reg` at the
operational arity) is adjacent to `LEAD-SMOOTH-groebner-walk`. Neither is a
duplicate: L9 prices the residual *graph*, L7 measures the degree sequence,
and both name the third-batch lead they would feed.

## 1. Setup, and the benchmark a representation must hit

### 1.1 Objects

`E/F_p` is a nonsingular short Weierstrass curve with `N = #E(F_p)` prime and
`G = <G> = E(F_p)`. A factor base is `V subseteq G` with `B = |V| = p^alpha`;
the standard choice is `alpha = 1/m` at arity `m`. The smooth set is

```text
S_m = { P_1 + ... + P_m : P_i in V },      delta_m = |S_m| / N.
```

For `B = p^(1/m)` the counting heuristic gives `|S_m| ~ B^m / m! = N / m!`,
so `delta_3 ~ 1/6` and `delta_4 ~ 1/24`: at the parameters index calculus
actually uses, **the smooth set has constant density**. This single fact
drives most of what follows.

### 1.2 What a "representation" is

A smoothness representation is a pair `(lambda, D)`:

- `lambda : G -> L`, the *label*, computed in `T_lambda` time;
- `D : L -> {0,1} x (witness or bottom)`, the *decoder*, cost `T_D` per query,
  returning either a decomposition `(P_1,...,P_m)` with `sum = Q`, or "not
  smooth".

The representation is *sound* if `D(lambda(Q))` accepts exactly when
`Q in S_m` and, on acceptance, returns a correct witness. A label with no
sound decoder is a statistic, not a representation. The distinction matters
and section 5 makes it exact.

### 1.3 The benchmark, and why the generic decoder is meet-in-the-middle

Relation collection picks random `Q = aG + bQ_target` and tests it. With
success probability `delta_m` and `B` relations needed, the charged total is

```text
T_total  ~  B * T_D / delta_m  =  m! * N * T_D / B^(m-1).
```

Requiring `T_total < sqrt(N)` gives

```text
T_D  <  B^(m-1) / (m! sqrt(N))  =  N^((m-2)/(2m)) / m!.
```

The decoder in the denominator is a `k`-SUM problem: given `V` of size `B` and
a target, find `m` elements summing to it. The honest generic cost is therefore
**not** enumeration `B^(m-1)` but meet-in-the-middle, `B^(ceil(m/2))`:
`m = 3` is 3SUM and costs `B^2`; `m = 4` is 4SUM and costs `B^2` (two pair
tables). We use that column.

| `m` | `B = N^(1/m)` | generic `T_D` | required `T_D` | gap | `T_total` at generic |
|--:|:--|:--|:--|:--|:--|
| 3 | `N^(1/3)` | `B^2 = N^(2/3)` | `N^(1/6)/6` | `6 N^(1/2)` | `6 N` |
| 4 | `N^(1/4)` | `B^2 = N^(1/2)` | `N^(1/4)/24` | `24 N^(1/4)` | `24 N^(3/4)` |
| 5 | `N^(1/5)` | `B^3 = N^(3/5)` | `N^(3/10)/120` | `120 N^(3/10)` | `120 N^(4/5)` |
| 6 | `N^(1/6)` | `B^3 = N^(1/2)` | `N^(1/3)/720` | `720 N^(1/6)` | `720 N^(2/3)` |

Two readings, and the second is the important one.

- **The gap is `m! N^((2 ceil(m/2) - m + 2)/(2m))`**, which decreases with `m`
  and never vanishes: `N^(1/2)`, `N^(1/4)`, `N^(3/10)`, `N^(1/6)`. The decoder
  must come in below enumeration by a *growing* power of `N`, which is the
  precise sense in which a representation would have to behave like a sieve.
- **Even a perfect meet-in-the-middle decoder leaves `T_total >= N^(2/3)`**
  (best column, `m = 6`), i.e. a factor `N^(1/6)` above rho. So the classical
  pipeline does not merely fail to gain — at every arity it lands *above*
  `sqrt(N)`. Section 5 makes that quantitative: it is the k-SUM barrier.

A representation that merely *labels* cannot pay this bill; only one whose
`T_D` is below the column can. Sections 2-5 show that no label-based route
can, so the useful question is the decoder itself.

## 2. Theorem 1: a sound homomorphic label is injective

**Theorem 1 (scope narrowed in revision 2, ERRATA E3).** Let `lambda : G -> L`
be a group homomorphism to an abelian group, and suppose the indicator
`1_{S_m}` factors *exactly* through `lambda` (i.e. the test reads only
`lambda(Q)` and is never wrong). Then `lambda` is injective. This is a
statement about **exact deciders**: a lossy homomorphic *filter* that is only
usually right is not excluded, and filters are what relation collection
actually uses.

*Proof.* Suppose `ker lambda != 0` and pick `r in ker lambda`, `r != 0`.
Translation by `r` preserves `lambda`. Since `G` has prime order `N`, the
nonempty proper subset `S_m` is not translation-invariant: `S_m + r != S_m`.
Choose `P` in the symmetric difference; then `1_{S_m}(P) != 1_{S_m}(P+r)` while
`lambda(P) = lambda(P+r)`, so the indicator does not factor through `lambda`.
Contradiction. `[]`

Two corollaries, both already in the record.

**Corollary 1.1 (`cm_smoothness` explained).** In PR #6900 the CM class index
`nu : O -> Z/N`, `nu(a + b pi) = a + b mod N`, is a ring homomorphism, hence a
group homomorphism on `E(F_p)`, and it is *constant on a class*. It therefore
cannot be a lossy smoothness label: by Theorem 1 it must be injective, and
indeed `nu(P) = log_G(P)`. That is why the measurement found the class oracle
to be "the answer" — 25/25 two-query recoveries — and why it is not a
foundation for relation collection. The theorem predicts the empirical rule
instead of restating it.

**Corollary 1.2 (compression budget).** A sound homomorphic label satisfies
`|L| >= N`, so a homomorphic exposure compresses by a factor of exactly 1.
The information-theoretic budget at `B = p^(1/m)` is only `m!` in any case
(`|S_m| = N/m!`), so even a *non*-homomorphic label may compress by at most
`m!` before it is unsound. At the operational parameters the representation is
allowed to be smaller than the group by a constant factor only, **not by a
polynomial one.** This is the precise sense in which "a compact encoding of
smoothness" is impossible.

Corollary 1.2 is worth stating against intuition: the label does not need to
be *big* (the information in "is `Q` smooth" is `H(1/m!) ≈ 0.65` bits at
`m = 3`), but it does need to be *injective on `S_m`*, and a label that is a
homomorphism is injective on all of `G`. Size and soundness pull in opposite
directions, and at `m = 3` the entire budget is 6-to-1.

## 3. Theorem 2: no additive structure, hence no lattice representation

**Theorem 2 (Freiman route is closed by the factor base).** If
`|V + V| <= (2 - eps) |V|` then `V` is contained in a proper generalized
arithmetic progression (Freiman's `3k - 4` theorem, applied in the
torsion-free setting; over prime-order `F_p` there are no coset exceptions),
and the GAP coordinates give a homomorphism on `V + V` that Theorem 1 forces
to be injective. The x-interval factor base does not satisfy the hypothesis.

The measurable statistic is the *doubling quotient*

```text
kappa(V) = |V + V| / C(B+1, 2)  in (0, 1],
```

which is `1` for a Sidon-like set (every unordered pair sum distinct) and
`O(1/B)` for an interval. Measured with both signs at `B = round(p^(1/3))` (`[pcc:unverified]`):

| `p` | `\|V\|` | `\|V + V\|` (with identity) | `C(\|V\|+1, 2)` | `kappa` |
|--:|--:|--:|--:|--:|
| 100003 | 48 | 1141 | 1176 | 0.970 |
| 131071 | 54 | 1459 | 1485 | 0.983 |
| 199999 | 58 | 1683 | 1711 | 0.984 |

The set is nearly Sidon at every size, and `kappa` rises towards 1 as `p`
grows. **Revision 2 (ERRATA E4):** this rules out Freiman-type linearization of
the *group* sumset and nothing more. It does **not** rule out lattice
representations in general — PR #6900 already exhibits one (the CM order)
carrying a Dickman-shaped smoothness statistic. Revision 1 claimed the
stronger conclusion here; that was wrong.

### 3.1 What the doubling quotient separates (first reading)

`screen/doubling.py` measures `kappa` across the families the repository
actually uses, plus two controls, at `p = 100003`, `B = 46`
(`[pcc:unverified]`; `screen/doubling_results.json`):

| family | `\|V\|` | `\|V+V\|` | `C(\|V\|+1,2)` | `kappa` |
|:--|--:|--:|--:|--:|
| `x_interval` (`1 <= x <= B`) | 48 | 1141 | 1176 | 0.970 |
| `x_ap` (arithmetic progression in `x`) | 48 | 1141 | 1176 | 0.970 |
| `x_mu` (`x in mu_42`) | 26 | 339 | 351 | 0.966 |
| `x_dickson` (`x = D_5(t)`) | 48 | 1147 | 1176 | 0.975 |
| `x_random` (the null) | 46 | 1049 | 1081 | 0.970 |
| `log_interval` (`V = {[i]G : 1 <= i <= B}`) | 46 | 91 | 1081 | **0.084** |

The table separates the families cleanly, and the last row is the positive
control: `|V+V| = 91 = 2B - 1` exactly, because `[1,B]G + [1,B]G = [2,2B]G`.
The instrument works.

Two consequences, and the second is the point of the whole note.

- **Structure in `x` does not become structure in the group.** Even an
  arithmetic progression in `x`, and even a multiplicative subgroup in `x`,
  have `kappa >= 0.966`. The group law scrambles the coordinate. This is the
  measured face of Theorem 3, and it explains why the Lucas/`mu_d` machinery
  eliminates exactly one variable and then stops.
- **The only Freiman-structured factor base is the one defined in the
  exponent**, and building it *is* the discrete logarithm. See Corollary 5.1.

This is consistent with, and sharper than, the earlier additive-energy scan
(`IDEA-20261109-b8d3b0`, ratio `0.995-1.007` against random in
`research/prime_ic_lead_heatmap_20261114/`): energy measures the four-sum
collision count, doubling measures the Freiman rank. Both are flat, for the
same reason. The doubling statement is the one that connects to a theorem.

**Why this is not a lower bound.** Theorem 2 rules out *linear* and
*lattice* representations built from additive structure. It says nothing about
a non-additive label, which is why section 6 is an experiment rather than a
corollary.

## 4. Theorem 3: no multiplicative coordinate exists

The reason smoothness testing works in `F_p^*` is structural, not statistical:
the group law of `F_p^*` *is* multiplication, so an element's prime
factorization is both a group-compatible invariant and a smoothness
certificate. On a curve the group law is addition, and there is no
multiplicative coordinate:

**Theorem 3.** `Hom(E, G_m) = 0` for an elliptic curve over a field, and
`Hom(E, Z) = 0`. The only multiplicative exposures of `E[N]` are pairings
`e_N : E[N] x E[N] -> mu_N`, computable over `F_{p^k}` exactly when
`k` is a multiple of `ord_N(p)`, i.e. `N | p^k - 1`.

*Proof.* A morphism from a complete variety to an affine variety is constant,
and `E` is complete while `G_m` is affine; so `Hom(E, G_m) = 0`. For the second,
`E(k)` is divisible (multiplication by `n` is surjective, `char k` not dividing
`n`) while `Z` has no nontrivial divisible subgroup, so `Hom(E, Z) = 0`. The
pairing statement is the standard Weil-pairing rationality criterion. `[]`

Three consequences, each matching a measured thread:

- **`F_p^*` has the structure and curves do not.** The number-field-sieve
  smoothness test is a factorization in a ring that the group law respects.
  No coordinate ring of `E` carries a group-compatible factorization, so there
  is no curve analogue of "sieving an interval for small prime factors".
- **MOV is the exception that exhibits the rule.** It is the only multiplicative
  exposure, and it is licensed by `N | p^k - 1`. At prime-field cryptographic
  parameters `k` is astronomically large, which is why the transfer is closed
  (`LEAD-TRF-mov-small-embedding-degree`, `LEAD-TRF-curve-parameter-transfer-audits`).
- **Anomalous curves get additivity, not multiplicativity.** `#E = p` licenses
  the `p`-adic elliptic logarithm into `(Z_p, +)`, where the discrete log is
  division. That is the additive analogue of Theorem 3, and it is why SSSA is
  polynomial only at trace 1.

**Revision 2 (ERRATA E5): Theorem 3 is a remark, not an obstruction.**
Smoothness testing is not a group homomorphism — in `F_p^*` the test factors
the representative integer, which is not a homomorphism either — so
`Hom(E,G_m) = 0` does not explain why sieving works there and not here. The
distinction that matters is the presentation of the decomposition system.

*Revision 1 text, which overstates the theorem's role:* Theorem 3 is the
load-bearing statement for this whole note. The user's
question — a representation "capable of revealing smoothness" — presupposes an
ambient arithmetic where smoothness is definable. On a prime-field curve there
is none, and the four known transfers each supply one only under a licensing
datum that a deployed curve does not have. `RESEARCH_REPRESENTATION_STRUCTURE.md`
states the general pattern (R1-R5); Theorem 3 is its `G_m`-shaped
instantiation for *smoothness* specifically, as opposed to DL-solving structure
in general.

## 5. Theorem 4: the label-decode gap

**Theorem 4 (scope narrowed in revision 2, ERRATA E6).** Let `(lambda, D)` be a
sound smoothness representation that recovers a witness *in full*. A hint that
shrinks the search without determining the witness is not covered. Then `|L| >= |S_m| / rho`, where `rho` is the largest
number of witnesses sharing a label, and the label carries at least
`log2(|S_m|) - log2(rho) >= log2(N) - log2(m!)` bits. In particular a
constant-size label cannot recover a witness, and the only label that both
decides membership and supports cheap recovery is (up to the `m!` fold) the
witness tuple itself.

*Proof.* `D` must map distinct labels to distinct witness sets; if two
witnesses share a label and `D` returns one, it is wrong on the other, so
soundness forces `rho = 1` or an explicit multiplicity record. The
pigeonhole bound on `|L|` follows. `[]`

The theorem's content is the *negative* direction: it closes the
"certificate-carrier" family (a short label plus a short proof that the point
is smooth) that appears in the atlas as
`LEAD-EXO-invertible-hint-subset`. A certificate that lets `D` recover a
decomposition must name it, and naming it costs `log N` bits; the only
`polylog`-time verifier of a decomposition is the group-law check, which
requires the tuple. So the certificate is the witness, and there is no
compression to be had on the *witness* side either. This is the same shape as
Corollary 1.2, from the recovery side rather than the decision side.

**What Theorem 4 does not close.** A representation that only *decides*
(`S_m` membership), with witness recovery done by a separate cheaper
procedure, is not covered. That is exactly the "tester" of section 1.3, and it
is the only surviving target.

## 5.5 [WITHDRAWN] Theorem 5 (conditional): the tester is a k-SUM

> **Withdrawn in revision 2 (ERRATA E1).** The k-SUM conjecture is worst-case,
> Sidon-ness does not imply hardness (`{2^i}` is Sidon and 3SUM on it is
> trivial), and the same argument would rule out Gaudry–Diem, which works. The
> generic-oracle floor is already `LEAD-ICE-generic-oracle-arity-cost-floor`;
> the algebraic case belongs to the Macaulay-rank model of
> `RESEARCH_ALGEBRAIC_IC_LOWER_BOUND.md`. Kept below only as a record of the
> error.

Section 1.3 prices the tester but does not say what its floor is. The floor is
a fine-grained conjecture, and stating it turns "no known decoder is fast
enough" into "no decoder is fast enough unless a well-studied conjecture
fails".

**Setup.** For a set `V` in an abelian group of order `N`, `k`-SUM is: given
`Q`, find `(v_1,...,v_k) in V^k` with `sum v_i = Q`. The `m`-decomposition
problem is exactly `m`-SUM on `V`. The meet-in-the-middle algorithm costs
`B^(ceil(m/2))` time and memory: pair up the summands, build the table of
`B^(ceil(m/2))` half-sums, and match. Enumeration is `B^(m-1)`; MITM is what
the literature actually uses.

**k-SUM conjecture.** For a set of size `B` in a universe of size at least
`B^(2+delta)`, no algorithm decides `k`-SUM in `B^(ceil(k/2) - eps)` time for any
`eps > 0` (any fixed `k >= 3`). This is the standard fine-grained assumption
behind the hardness of 3SUM and its relatives; it is stated over the integers,
and the group version is at least as plausible because the only algebraic
shortcut, FFT convolution, costs `O(N log N) = O(B^m log B)`, which is above
`B^(ceil(m/2))` for every `m >= 3`.

**Theorem 5 (conditional).** Assume the k-SUM conjecture. If `kappa(V) >= 1 -
o(1)` (V is near-Sidon, so no sum collisions to exploit), then every
decomposition decoder has

```text
T_D  >=  B^(ceil(m/2) - o(1)),
T_total  >=  m! * N^(1 - (floor(m/2) - 1)/m - o(1))  >=  N^(1/2 - o(1)).
```

*Proof sketch.* The reduction is the identity: an `m`-decomposition oracle is
an `m`-SUM oracle on `V`. Near-Sidon-ness removes the only known sub-MITM
shortcuts, which are collision- and structure-based (an interval has maximal
collisions and is handled by sieving; a Sidon set has none). Substituting
`B = N^(1/m)` into section 1.3 gives the second line, whose exponent is
`1, 3/4, 4/5, 2/3, 5/8, ...` for `m = 3, 4, 5, 6, 8`. It decreases to `1/2`
only as `m -> infinity`, where the `m!` factor diverges. Hence `T_total >=
N^(1/2 - o(1))` at every finite arity. `[]`

| `m` | `T_total` floor under Theorem 5 | vs `sqrt(N)` |
|--:|:--|:--|
| 3 | `6 N` | `6 N^(1/2)` worse |
| 4 | `24 N^(3/4)` | `24 N^(1/4)` worse |
| 6 | `720 N^(2/3)` | `720 N^(1/6)` worse |
| `-> inf` | `m! N^(1/2)` | `m!` worse |

Three consequences.

- **Index calculus on a prime-order curve cannot reach rho** under the k-SUM
  conjecture: every arity lands at or above `N^(1/2 - o(1))`, and the best family
  approaches `sqrt(N)` only with an `m!` penalty. This is a *conditional
  lower bound on the classical pipeline*, not a hardness result for ECDLP
  (a non-index-calculus algorithm is not covered).
- **It explains the `F_p^*` contrast.** There the tester is integer
  factorization of a `p`-bit number, which is sublinear by sieving — not a
  k-SUM over a large universe. Theorem 3 says the curve has no ring structure
  to run such a sieve in. The two theorems are the two halves of one
  explanation.
- **The measurement in section 3 is the hypothesis test.** `kappa = 0.97-0.98`
  is what licenses "near-Sidon", and a factor base with `kappa <= 0.5` would
  void Theorem 5 (and is lead L4). So the conjecture is not applied blind: it
  is applied to a measured near-worst-case instance.

**Status.** Conditional and heuristic. The k-SUM conjecture is not a theorem;
the group version could fail via an algebraic algorithm not yet found; and a
structured factor base could void the Sidon hypothesis. What the theorem does
establish is the shape of the obstruction: the decoder is a k-SUM, so any
representation that would help must either undercut meet-in-the-middle on a
near-Sidon set (refuting the conjecture) or make the set genuinely structured
(contradicting the measurement).

> **Corollary 5.1 is withdrawn too (ERRATA E2):** subfield subspace bases,
> Frobenius-orbit bases, and subgroup cosets are all constructible and
> structured without any logarithm.

**[WITHDRAWN] Corollary 5.1 (the representation you would need is the logarithm).** The
doubling quotient separates the factor-base families measured in section 3.1
into exactly two classes: every family defined by a condition on `x` — the
interval, an arithmetic progression in `x`, a multiplicative subgroup, a
Dickson image, and the random null — has `kappa ∈ [0.966, 0.975]`, while the
family defined by a condition on the *exponent*, `V = {[i]G}`, has
`kappa = 0.084`. The structured family is the only one Theorem 5 does not
cover, and constructing it requires `log_G`. So a smoothness representation
that works by giving the factor base additive structure is equivalent to
knowing the discrete logarithm. `[pcc:unverified]` for the numbers; the
implication is the definition of `log_interval`.

The honest scope of Corollary 5.1 is one instance and five families. It is
stated as a corollary because the exponent-defined family is structurally
special for a trivial reason: its elements are consecutive multiples of `G`, so
its sumset is another interval of the same kind. Any family with that property
is, by construction, a family of known-log points. L4 replicates the table at
three instances and both arities before the corollary is treated as more than
a reading.

## 6. The screen: does any cheap label carry smoothness information?

### 6.1 Instrument

`screen/screen.py` measures `I(lambda ; 1_{S_3})` in bits on prime-order toy
curves at `p = 100003`, `131071`, `199999`, with the factor base
`V = { points with 1 <= x <= round(p^(1/3)) }` (both signs) and arity 3.
Estimator: plug-in mutual information with the Miller-Madow correction, over
the whole group (subsampled to `1.2 x 10^5` points where needed), against a
permutation null of 120 shuffles. Two planted controls calibrate it: a perfect
copy of the indicator, and copies with 10% and 25% label noise.

Labels tested, each computable in `O(polylog p)` from the coordinates:

- coordinate cells: `floor(k x / p)` for `k in {2,4,8,16,32}`;
- residues: `x mod q` for nine small `q`, and the low 4 and 8 bits of `x`;
- character statistics: `chi(x - c)` for five small `c`, and a 4-term
  additive-character sum binned to 16 cells;
- homomorphic references: `k mod q` and `floor(k k / N)` for the true discrete
  log `k` (these are the labels Theorem 1 forbids as *tests*; they are included
  to show what a homomorphic label would do if it did not have to be the
  log).

### 6.2 Reading

| quantity | `p = 100003` | `p = 131071` | `p = 199999` |
|:--|--:|--:|--:|
| `B` / `\|V\|` | 46 / 48 | 51 / 54 | 58 / 58 |
| `delta_3 = \|S_3\|/N` | 0.166 | 0.185 | 0.153 |
| information ceiling `H(delta_3)` | 0.648 | 0.691 | 0.618 |
| planted controls (0 / 10% / 25% noise) | 0.648 / 0.312 / 0.107 | 0.691 / 0.335 / 0.116 | 0.616 / 0.289 / 0.097 |
| best cheap label (`x mod 256`) | 0.00192 | 0.00198 | 0.00091 |
| best cheap label, % of ceiling | 0.30% | 0.29% | 0.15% |
| homomorphic `log mod q`, `q ∈ {2,3,5,7}` | 0.0 | 0.0 | 0.0, 0.0, 0.0, 0.0003 |

All values `[pcc:unverified]`; see `screen/results.json` for every label on all
three instances. The estimator reproduces the planted controls to three
decimals, so the near-zero readings are a property of the labels, not of the
estimator.

Three readings, kept separate.

- **No coordinate statistic sees smoothness at any useful scale.** Every cheap
  label is at or below `0.3%` of the ceiling. The one *stable* exceedance is
  `x mod 256`: `0.0019`, `0.0020`, `0.0009` bits on the three instances, above
  the permutation `p99` on all three (`[pcc:unverified]`). It replicates, so it
  is a real small-`2`-adic effect rather than estimator noise — but at `0.3%`
  of the ceiling a decoder built on it gains a factor of about `1.003`, which
  is not a decoder.
- **A homomorphic image of the true logarithm carries nothing.** For
  `q ∈ {2,3,5,7}`, `I(k mod q ; 1_{S_3})` is `0.0000` bits on 21 of 22
  label-instance pairs (the exception, `k mod 7` at `p = 199999`, is `0.0003`
  bits, consistent with a 1% false-positive rate over `4 x 3` tests). This is
  the empirical face of Theorem 1: the smooth set is equidistributed across
  the fibers of every homomorphic image, so even *given the discrete
  logarithm*, a homomorphic projection throws away all of it. The obstruction
  is structural, not a search failure.
- **The ceiling itself is the useful number.** `0.65` bits is all the
  information there is at `m = 3`; a perfect smoothness test would leak
  exactly that. The screen therefore also rules out the strong form of the
  ML hope: even an ideal learned statistic would sit at `0.65` bits, and the
  question is never the statistic but the decoder that turns it into a
  witness.

### 6.3 Domain restriction (stated before the numbers)

The instrument only has power when `delta` is a constant. At `m = 2` with
`B = p^(1/3)`, `delta = p^(-1/3)` and the ceiling `H(delta) ≈ delta log(1/delta)`
is below any feasible estimator's noise floor; a null reading there would be
uninformative, and the screen says so in advance. The usable window is
`m = 3` at `B = p^(1/3)` (and `m = 4` at `B = p^(1/4)`), which is exactly the
window section 1.3 cares about. This is recorded as a limitation, not a
result.

### 6.4 The last escape: conditional information

Theorem 1 forbids a homomorphic label *alone*. The one structural escape is a
double exposure: a homomorphic label `Y` that is uninformative alone but
informative *given* a cheap label `Z`. `screen/conditional.py` measures
`I(1_{S_3} ; Y | Z)` on `p = 100003`, `6 x 10^4` sampled points, for
`5 x 4 = 20` pairs (`Y` in `{k mod 2,3,5,7, floor(16k/N)}`, `Z` in
`{x mod 256, floor(32x/p), 4-term character sum, x mod 16}`), with a null that
permutes `Y` *within each `Z` stratum* so `P(Y|Z)` is preserved. That null is
the right one: the plug-in estimator is biased when the `Y x Z` table is
sparse, and the observed raw values (up to `0.058` bits) are dominated by that
bias — they scale with `alpha_Y`, not with any signal.

| reading | value |
|:--|--:|
| pairs above the stratum-preserving null `p99` | `1 / 20` |
| the one exceedance (`k mod 3` given `floor(32x/p)`) | `0.00193` vs `0.00174` |
| all others | at or below the null `p99` |

`[pcc:unverified]`; `screen/conditional_results.json`. One exceedance in 20
tests at a 1% threshold, and it is 11% above the band — that is the false
positive rate, not a finding. **Revision 2 (ERRATA E7): the correct reading is
"no conditional signal above about `0.06` bits was detected on one instance".**
The null `p99` reaches `0.06` bits for the 16-cell homomorphic label, so the
test has no power below that. Revision 1's "the double exposure carries
nothing" overstates a low-power null.

## 7. What survives

**Revision 2: read `ERRATA.md` for what actually survives.** The correct open
question is the solving-degree slope of the descended system
(`RESEARCH_ALGEBRAIC_IC_LOWER_BOUND.md` section 5, bar `c < (m-1)/2`), not the
k-SUM barrier and not the label question. Revision 1 text follows.


The four theorems close: compact labels (Cor. 1.2), homomorphic labels
(Thm 1), lattice/linear representations (Thm 2), multiplicative/sieve
representations (Thm 3), and certificate-carrier labels (Thm 4). Theorem 5 then
bounds the surviving object: a tester is an `m`-SUM instance, so it cannot undercut
meet-in-the-middle without refuting a standard conjecture. What is left is one
object and one question:

> a *smoothness tester* `tau : G -> {0,1}` with `T_D` below
> `N^((m-2)/(2m))/m!`, whose acceptance is certified by a group-law check —
> equivalently, a sub-meet-in-the-middle algorithm for `m`-SUM on a near-Sidon
> factor base.

[`LEADS.md`](LEADS.md) lists thirteen leads aimed at that object or at a
transport that manufactures a licensing datum. Each carries an experiment
(instance, tool, seeds) and a numeric close condition. The four with the
highest expected information per unit cost are L1 (decoder benchmark ladder),
L6 (formal-group equidistribution), L10 (model/isogeny transport of the
decoder), and L13 (the powered ML null); L2 and L4 now carry first readings
(both negative) and only need replication to close.

### 7.1 Atlas cross-check

Checked against the 163-lead atlas (`knowledge/leads/ecdlp/`, reviewed
2026-10-30) before writing, so this note advances threads rather than filing
duplicates.

| disposition | atlas leads |
|:--|:--|
| **advanced** by a lead here | `LEAD-ICE-charged-toy-ic-exponent-vs-rho`, `LEAD-ICE-decomposition-probability-audit`, `LEAD-ICE-chained-semaev-dreg-vs-semiregular`, `LEAD-ICE-descent-closure-degree-at-scale`, `LEAD-ICE-curve-presentation-invariance`, `LEAD-EXO-curve-model-representation`, `LEAD-EXO-padic-jet-canonical-lift`, `LEAD-EXO-split-jacobian-projection`, `LEAD-EXO-ml-learned-models`, `LEAD-ICP-algebraic-membership-factor-base`, `LEAD-ICP-residual-partial-relations`, `LEAD-ICB-factor-base-subspace-choice`, `LEAD-ICB-large-prime-variants`, `LEAD-STR-class-representative-ic-selection`, `LEAD-STR-level-structure-torsor`, `LEAD-TRF-padic-canonical-section`, `LEAD-TRF-same-field-genus-g-embedding` |
| **closed by a theorem here** | `LEAD-EXO-invertible-hint-subset` (Theorem 4: the hint must be the witness); `LEAD-EXO-augmented-oracle-ggm` is narrowed, not closed (L2 is the surviving formulation); `LEAD-ICP-representation-subset-sum` (already closed; Corollary 1.2 gives it the quantitative form) |
| **not touched** | `LEAD-TRF-kernel-of-reduction-lemma`, `LEAD-EXO-global-lift-height`, `LEAD-TRF-global-lift-small-height` (these use a *lift* to a global field, so Theorem 3 does not apply; L5/L6 only price one sub-family), `LEAD-STR-class-group-ecdlp-bridge`, and the whole `ic-binary` family, where the factor base is a subfield subspace and Theorem 3's `G_m` statement is replaced by Weil descent |

## 8. Falsification targets

This note's verdict is overturned by any one of:

- **F1.** A sound smoothness label with `|L| < N/m!` on a prime-order curve at
  cryptographic `p`, i.e. a violation of Corollary 1.2 by a *non*-homomorphic
  map.
- **F2.** A factor base with `kappa(V) <= 0.5` at `B = p^(1/3)` on three
  independent curves, i.e. genuine Freiman structure where Theorem 2 says
  there is none.
- **F3.** A tester with `T_D <= B^(m-1)/(m! sqrt(N))` on a `>= 40`-bit
  subgroup, charged end to end, reproduced on two seeds.
- **F4.** An algebraic-group homomorphism `E -> H` with `H` multiplicative,
  for a prime-field curve without a small-embedding-degree licence — a direct
  contradiction of Theorem 3.
- **F5.** A label with `I(lambda ; 1_{S_3}) >= 0.05` bits (8% of the ceiling)
  that is `O(polylog p)`-computable, on all three screen instances.
- **F6.** A decoder for `m`-SUM on a near-Sidon set of size `B` in time
  `B^(ceil(m/2) - eps)`, i.e. a refutation of the k-SUM conjecture as applied
  here. This would not by itself give an attack, but it would void Theorem 5
  and reopen the whole decoder programme.

F5 is the one the screen was built to test and the cheapest to re-run. F6 is
the one that matters most, because it is the only route to a *positive*
result in this lane.

## 9. Reproduction

```sh
cd research/smoothness_representation_leads_20261210/screen
python3 screen.py            # ~6 minutes, writes results.json
python3 screen.py --quick    # one instance, ~2 minutes
python3 conditional.py       # ~20 seconds, writes conditional_results.json
python3 doubling.py          # ~4 seconds, writes doubling_results.json
```

Standard library only; every seed is `SHA256("smoothness-screen-20261210/<instance>/v1")`,
so reruns are byte-identical. Curve search, point counting, factor-base
construction, the smooth set, the doubling quotient, and the mutual-information
estimator are all in the one file, so a reviewer can re-derive every number in
section 6 without this note. `conditional.py` imports `screen.py`, so the
instance, factor base and indicator are the same objects, not re-implemented.

## 10. What this note does not claim

- No attack, no performance claim, no security statement about any deployed curve.
- Theorems 1-4 are elementary; their value is that they *unify* four measured
  negatives (`cm_smoothness`, the flat energy scan, the envelope obstruction,
  the certificate route) under one criterion, and that they convert the
  open question into a cost target. Theorem 5 is conditional on the k-SUM
  conjecture and is labelled as such; it is not a hardness result for ECDLP,
  and it says nothing about algorithms outside the index-calculus pipeline.
- The screen is three toy instances. It is a screen, not a census, and section
  6.3 states where it has no power.
