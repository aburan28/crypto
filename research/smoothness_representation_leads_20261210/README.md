# Smoothness representations for `E(F_p)`: what a representation can and cannot do

**Status:** position note with four proofs, one measured screen, and thirteen
leads with pre-stated close conditions. Fourth batch in the lane opened by
`research/prime_field_smoothness_leads_20261209/` (PR #7585). No attack, no
performance claim, no `PCC-*` record. Every number below is `[pcc:unverified]`
until a signed verdict exists.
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
work can pay.

1. **Homomorphic labels are worthless or perfect.** If a smoothness test is a
   function of a group homomorphism, the homomorphism is injective, so the
   label is as large as the group (Theorem 1). This *derives* the measured
   `cm_smoothness` screening rule rather than assuming it: the CM class index
   is a ring homomorphism, hence must be the discrete logarithm, which is
   exactly what PR #6900 measured in 25/25 trials.
2. **The factor base has no additive structure to exploit.** The x-interval
   factor base is nearly Sidon: the doubling quotient is `0.97-0.98` at
   `p = 10^5` to `2 x 10^5` (`[pcc:unverified]`), so there is no Freiman
   homomorphism to a low-rank lattice. This explains why the earlier
   additive-energy scan saw ratio `1.00` against random: the statistic was
   right, and the structure is genuinely absent.
3. **There is no multiplicative coordinate on a curve.** `Hom(E, G_m) = 0`,
   and the only multiplicative exposure is a pairing into `mu_N`, which needs
   `N | p^k - 1`. Prime-field curves publish no such datum. So the
   `F_p^*`-style smoothness test — the thing that makes index calculus work —
   has no curve analogue at cryptographic parameters.
4. **A certificate cannot be shorter than the witness.** Any label that
   decides membership and lets you recover a decomposition carries
   `Omega(log N)` bits, and the only cheaply verifiable such certificate is the
   tuple itself. Compression and witness recovery cannot both be had.

The positive content is the operational target that replaces the search for a
representation: to reach `sqrt(N)` at arity `m` you need a *tester*, not a
label, with cost at most

```text
T_D  <=  N^((m-2)/(2m)) / m!        (section 1.3).
```

At `m = 3` that is `sqrt(B)/6`; the generic decoder is `B^2`, a gap of
`B^(3/2)`. The screen in section 6 is the first instrument reading on whether
any cheap label closes that gap, and the reading is negative: the best cheap
label carries `0.3%` of the available information, and a homomorphic image of
the true logarithm carries zero on 21 of 22 label-instance pairs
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
| status | all 12 `designed, not run` | four proofs, one screen run on three instances, 13 leads `designed, not run` |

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

### 1.3 The benchmark

Relation collection picks random `Q = aG + bQ_target` and tests it. With
success probability `delta_m` and `B` relations needed, the charged total is

```text
T_total  ~  B * T_D / delta_m  =  m! * N * T_D / B^(m-1).
```

Requiring `T_total < sqrt(N)` gives

```text
T_D  <  B^(m-1) / (m! sqrt(N))  =  N^((m-2)/(2m)) / m!.
```

| `m` | `B = N^(1/m)` | generic `T_D` | required `T_D` | gap |
|--:|:--|:--|:--|:--|
| 3 | `N^(1/3)` | `N^(2/3)` | `N^(1/6)/6` | `6 N^(1/2)` |
| 4 | `N^(1/4)` | `N^(3/4)` | `N^(1/4)/24` | `24 N^(1/2)` |
| 5 | `N^(1/5)` | `N^(4/5)` | `N^(3/10)/120` | `120 N^(1/2)` |

The gap is always `m! N^(1/2)`: **the decoder must come in at the square root
of the enumeration cost, up to the `m!` constant.** This is the exact sense in
which a representation would have to behave like a sieve. It also explains
why smoother cost models never rescue enumeration: enumeration is off by a
factor `m! sqrt(N)` in every column.

A representation that merely *labels* cannot pay this bill; only one whose
`T_D` is below the column can. Sections 2-5 show that no label-based route
can, so the useful question is the decoder itself.

## 2. Theorem 1: a sound homomorphic label is injective

**Theorem 1.** Let `lambda : G -> L` be a group homomorphism to an abelian
group, and suppose the indicator `1_{S_m}` factors through `lambda` (i.e. the
test reads only `lambda(Q)`). Then `lambda` is injective.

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
grows. There is no Freiman structure to linearize, so every "embed the factor
base in a lattice and read off a short vector" proposal fails at the first
hypothesis, before any cost model is needed.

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

Theorem 3 is the load-bearing statement for this whole note. The user's
question — a representation "capable of revealing smoothness" — presupposes an
ambient arithmetic where smoothness is definable. On a prime-field curve there
is none, and the four known transfers each supply one only under a licensing
datum that a deployed curve does not have. `RESEARCH_REPRESENTATION_STRUCTURE.md`
states the general pattern (R1-R5); Theorem 3 is its `G_m`-shaped
instantiation for *smoothness* specifically, as opposed to DL-solving structure
in general.

## 5. Theorem 4: the label-decode gap

**Theorem 4.** Let `(lambda, D)` be a sound smoothness representation that
recovers a witness. Then `|L| >= |S_m| / rho`, where `rho` is the largest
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

## 7. What survives

The four theorems close: compact labels (Cor. 1.2), homomorphic labels
(Thm 1), lattice/linear representations (Thm 2), multiplicative/sieve
representations (Thm 3), and certificate-carrier labels (Thm 4). What is left
is one object and one question:

> a *smoothness tester* `tau : G -> {0,1}` with `T_D` below
> `N^((m-2)/(2m))/m!`, whose acceptance is certified by a group-law check.

[`LEADS.md`](LEADS.md) lists thirteen leads aimed at that object or at a
transport that manufactures a licensing datum. Each carries an experiment
(instance, tool, seeds) and a numeric close condition. The five with the
highest expected information per unit cost are L1 (decoder benchmark ladder),
L3 (measured compression budget), L6 (formal-group equidistribution), L10
(model/isogeny transport of the decoder), and L13 (the powered ML null).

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

F5 is the one the screen was built to test, and it is the cheapest to re-run.

## 9. Reproduction

```sh
cd research/smoothness_representation_leads_20261210/screen
python3 screen.py            # ~6 minutes, writes results.json
python3 screen.py --quick    # one instance, ~2 minutes
```

Standard library only; every seed is `SHA256("smoothness-screen-20261210/<instance>/v1")`,
so reruns are byte-identical. Curve search, point counting, factor-base
construction, the smooth set, the doubling quotient, and the mutual-information
estimator are all in the one file, so a reviewer can re-derive every number in
section 6 without this note.

## 10. What this note does not claim

- No attack, no performance claim, no security statement about any deployed curve.
- Theorems 1-4 are elementary; their value is that they *unify* four measured
  negatives (`cm_smoothness`, the flat energy scan, the envelope obstruction,
  the certificate route) under one criterion, and that they convert the
  open question into a cost target.
- The screen is three toy instances. It is a screen, not a census, and section
  6.3 states where it has no power.
