# Large-prime and sumset-lifting audit

Date: 2026-12-14
Status: conditional mathematics plus synthetic correctness controls; [pcc:unverified]

## Scope and claim boundary

This directory audits three mechanisms related to the arbitrary-bound
prime-field ECDLP work:

1. one-large-prime relation collection, including its actual storage cost;
2. gauge-aware recovery and rejection of generic target-only collision rows;
3. direct full-relation generation by lifting a large summand into a stored
   two-sum of factor-base points.

No new ECDLP exponent, practical P-256 or Curve25519 attack, validated cold
cube-root algorithm, or literature-wide novelty claim is made. Asymptotic
statements are conditional on the decomposition, coverage, occupancy, rank,
and linear-algebra assumptions below. Experiments use only a synthetic
prime-order curve of order 9839.

The earlier inline toy experiment using modulus 4969 is withdrawn. Arithmetic
modulo 4969 was not arithmetic modulo the order of the stated curve. None of
its rank or recovery values is evidence for this report.

## 1. Conditional one-large-prime balance

Let the factor base have size `B = p^beta`, and let the permitted large
summands form a label set of size `L = p^lambda`. A raw relation has the form

```text
R = aG + bQ = P_1 + ... + P_(m-1) + L,
```

where the `P_i` belong to the factor base. Heuristic decomposition probability
is

```text
gamma_1 = min(1, B^(m-1) L / p).
```

A birthday calculation over large labels requires approximately

```text
R_1 = Theta~(sqrt(B L))
```

raw relations to obtain `Theta(B)` colliding labels. If one decomposition and
witness-extraction attempt costs `F`, the naive accounted cost is

```text
T = O~((R_1 / gamma_1) F + R_1 + B^2),
M = O~(R_1 + B).
```

Balancing `R_1` against sparse linear algebra gives

```text
beta   = 1/(m+2),
lambda = 3/(m+2),
R_1    = B^2,
T      = p^(2/(m+2)+o(1)).
```

This assumes a `p^o(1)` decomposition/witness engine and the usual occupancy
and rank heuristics. Naive raw-relation storage is `B^2`, not `B`. At `m = 4`,
formal `p^(1/3+o(1))` time therefore also has `p^(1/3+o(1))` raw storage. The
corresponding full-small-summand balance has factor-base space `p^(1/6+o(1))`.

The exponent set is not new:

```text
{2/(m+2) : m >= 2} = {2/r : r >= 4}.
```

It is contained in the existing Kaarelson family. The possible tradeoff is a
lower Semaev degree: total arity `m` here uses `S_(m+1)`, with per-variable
degree `2^(m-1)`, whereas the same formal exponent with only small summands
uses `S_(m+2)`, of per-variable degree `2^m`.

In a restricted partitioned-collision model with `N` samples, batch storage
`M`, and only within-batch collisions retained, obtaining `B` collisions
requires approximately `N M >= B L`. At the optimum `B L = B^4`; reducing `M`
from `B^2` to `B` raises `N` to about `B^3`. This is not a lower bound against
every collision algorithm.

## 2. Generic target collisions are not factor-base relations

Subtracting two raw relations with the same large label gives

```text
Delta(a) G + Delta(b) Q = sum_i Delta(c_i) P_i.
```

If every `Delta(c_i)` is zero, both records have the same small witness and
the same large label, hence the same point `R`. They are two representations
of that point as `aG + bQ`. A nonzero row of this type satisfies

```text
Delta(a) + Delta(b) x = 0,
```

and recovers `x = -Delta(a)/Delta(b)` whenever `Delta(b)` is nonzero.

Such rows are useful, but arise from generic target collisions. They must not
be counted as nontrivial large-prime index-calculus relations.

At the one-large-prime optimum, `R_1 = B^2` and `p = B^(m+2)`. The expected
number of generic duplicate-`R` pairs is heuristically

```text
Theta(R_1^2 / p) = Theta(B^(2-m)).
```

Thus these rows do not drive the asymptotic optimum for `m > 2`. At the other
extreme `L = p`, approximately `sqrt(B p)` samples produce `B` generic target
collisions; target recovery there is not evidence for factor-base rank.

## 3. The collision-row gauge and an anchor

For a one-large-prime collision row, the small-coefficient differences sum to
zero. Consequently, shifting every factor-base logarithm by the same constant
leaves every collision equation unchanged. In homogeneous nullspace form,

```text
u = (0, 0, 1, ..., 1)
```

is always in the kernel, in addition to the true solution direction
`(1, x, log(P_1), ..., log(P_k))`.

With `k` factor-base points and `k+2` columns `(1, x, logs)`, collision-only
rank is therefore at most `k`, not `k+1`. Rank `k` can still determine the
target uniquely even though factor-base logarithms retain one gauge degree of
freedom. Recovery must test nullspace ratios, not demand nullity one.

A full relation whose small coefficients do not sum to zero removes this
gauge. In particular, one ordinary non-cancelled `m`-small-summand relation
has coefficient sum `m`, nonzero modulo the group order for fixed `m < N`.
Adding it as an anchor can raise rank to `k+1` and recover reusable factor-base
logarithms as well as the target.

At the optimum, full-relation probability is heuristically `1/B^2`, so `B^2`
attempts give constant expected anchor yield. Constant oversampling controls
the retry probability without changing the displayed exponent.

## 4. Direct sumset lifting

Let `F` be the factor base and `sF` its `s`-fold sumset. Store every
materialized `L in sF` together with one representation

```text
L = P_m + ... + P_(m+s-1),     P_j in F.
```

Instead of colliding on `L`, search directly for

```text
R = P_1 + ... + P_(m-1) + L,    L in sF.
```

Substituting the stored representation produces a full relation with
`m+s-1` small terms. No large-prime birthday collision, large-label occupancy
assumption, or collision-row gauge is involved.

The heuristic success probability is

```text
gamma_s = min(1, B^(m+s-1) / p).
```

For `s >= 2`, explicit materialization gives conditional cost

```text
T = O~(B^s + F_s p / B^(m+s-2) + B^2),
M = O~(B^s + B),
```

where `F_s` is per-attempt sumset-membership/witness cost. Balancing gives

```text
p = B^(m+2s-2),
T = B^s = p^(s/(m+2s-2)).
```

For `s = 2`, preprocessing, relation collection, and sparse linear algebra
all cost `B^2`, yielding

```text
T = M = B^2 = p^(2/(m+2))
```

while using only `S_(m+1)` and avoiding birthday occupancy and rank
assumptions. This is an equivalent resource balance, not a new exponent.

Moreover, for `m,s >= 2`,

```text
s/(m+2s-2) - 2/(m+2)
  = (m-2)(s-2) / ((m+2s-2)(m+2)).
```

Hence no materialized `s > 2` improves the `s = 2` exponent when `m > 2`.
The useful open problem is an implicit or batched two-sum membership/witness
data structure with `p^o(1)` amortized query cost and subquadratic cold
preprocessing/storage at this balance. No such structure is established here.

A naive per-query scan costs `B`, and materializing all pair sums costs
`Theta(B^2)` outputs. A near-linear-time, subquadratic-memory batched 2SUM
membership structure over the elliptic group would be the decisive new
computer-algebra component.

## 5. Corrected synthetic controls

Run:

```sh
python3 large_prime_experiments.py --summary --output results.json
```

Omit `--summary` to retain every run-level record. The committed JSON contains
all grid cells and aggregate statistics; the script performs the same per-run
assertions in either mode.

The script enumerates the curve, verifies its order and primality, verifies
generator order, checks every reported linear relation against actual curve
logarithms, separates generic rows from nontrivial rows, computes exact ranks
over the prime group order, and verifies recovered targets.

Instance:

```text
field p       = 10007
curve         = y^2 = x^3 + 4x + 29
group order N = 9839 (prime)
factor base   = 8 points with x <= 9
attempts      = 600 per repetition
repetitions   = 5 per cell
```

Witness rules are uniform, lexicographic (`lex`), and minimum-large
(`minlarge`). Values below are means over five runs. `Pairs` counts colliding
large labels; `generic` counts zero-small-coefficient target-only rows.
`Recovery` uses all rows, while `nontrivial recovery` discards generic rows.

| L | Rule | Rank | Nontrivial rank | Pairs | Generic | Recovery | Nontrivial recovery |
|---:|---|---:|---:|---:|---:|---:|---:|
| 512 | uniform | 8 | 8 | 279.2 | 7.6 | 5/5 | 5/5 |
| 512 | lex | 8 | 8 | 263.8 | 11.4 | 5/5 | 5/5 |
| 512 | minlarge | 8 | 8 | 325.6 | 9.6 | 5/5 | 5/5 |
| 1024 | uniform | 8 | 8 | 169.4 | 4.6 | 5/5 | 5/5 |
| 1024 | lex | 8 | 8 | 201.2 | 16.0 | 5/5 | 5/5 |
| 1024 | minlarge | 8 | 8 | 347.6 | 12.2 | 5/5 | 5/5 |
| 2048 | uniform | 8 | 8 | 103.0 | 2.6 | 5/5 | 5/5 |
| 2048 | lex | 8 | 8 | 100.2 | 15.6 | 5/5 | 5/5 |
| 2048 | minlarge | 8 | 8 | 362.6 | 13.8 | 5/5 | 5/5 |
| 4096 | uniform | 8 | 8 | 42.6 | 0.8 | 5/5 | 5/5 |
| 4096 | lex | 7 | 7 | 51.2 | 18.2 | 5/5 | 5/5 |
| 4096 | minlarge | 8 | 8 | 343.8 | 12.4 | 5/5 | 5/5 |
| 10007 | uniform | 8 | 8 | 16.8 | 0.4 | 5/5 | 5/5 |
| 10007 | lex | 1 | 0 | 17.8 | 17.4 | 5/5 | 0/5 |
| 10007 | minlarge | 8 | 8 | 362.0 | 17.2 | 5/5 | 5/5 |

The unbounded lexicographic cell is the key negative control: it recovers the
target through generic target-only collisions, not nontrivial factor-base
relations. Rank eight elsewhere is the maximum meaningful collision-only rank
after accounting for the gauge, not a failed rank nine test.

The script also appends one independently generated, verified
three-small-summand full relation as a gauge anchor. In all 66 runs whose
nontrivial collision rank was eight, the anchored matrix had rank nine,
nullity one, and correct target recovery. In all five unbounded lexicographic
runs, nontrivial rank stayed zero before the anchor and became one after it,
with nontrivial recovery `0/5`; the anchor does not manufacture missing
factor-base relations.

For two-sum lifting, the table has 32 distinct non-infinity points and 32
stored pair representations. Four inverse pairs summing to infinity are
excluded. Direct-relation controls are:

| Rule | Mean successful rows / 600 | Mean rank | Target recovery |
|---|---:|---:|---:|
| lex | 15.2 | 9 | 5/5 |
| uniform | 17.0 | 9 | 5/5 |

These are correctness and rank controls only. Brute-force witness enumeration
is deliberately not an asymptotic decomposition algorithm.

## 6. Count-guided and label-guided witness selection

Given exact prefix counts for encoded witnesses, choose a uniform random rank
in `[0,W)` and descend by comparing that rank with each branch count. This
samples uniformly over encoded witnesses with polynomially many counting calls
and without materializing all witnesses.

Uniform witnesses need not induce uniform large labels: labels with many
representations are oversampled. A stronger proposed adapter has two levels:

1. count and sample distinct large labels uniformly;
2. sample a uniform witness within the chosen label.

This would align selection with the occupancy model, but exact distinct-label
counting is not supplied by the current arbitrary-bound witness counter. It is
a new counting obligation, not a completed adapter.

## 7. Existing work and adjacent leads

Repository search found earlier large-prime evaluators and Semaev sumset
heuristics, including `large_prime_eval.py` and `sumset_eval.py`. This report
does not claim that large primes, pair-sum tables, or sumset filtering are new.
Its scoped additions are the direct full-row lifting balance, exact
materialized-`s` optimality identity, and corrected generic-row/gauge
accounting. A literature-wide novelty search remains open.

Adjacent leads retain their boundaries:

- Kedlaya-Umans Theorem 5.1 supports arbitrary-characteristic RAM evaluation
  arithmetic, not relation coverage, witness extraction, dynamic arity, or
  cold ECDLP preprocessing.
- The structured-generic-group extension remains a lower-bound/modeling
  result; it does not supply a decomposition engine.
- The current HLP cross-cover gluing equation is dependent and has only
  `O(B^2/p)` simultaneous-smallness candidates; it remains closed in that
  formulation.
- Double large primes reproduce the same exponent with worse cycle length,
  filtering, and sparsity, so they are not a priority merely for the exponent.

## 8. Validation and remaining gates

Completed locally:

- Python syntax compilation;
- deterministic byte-for-byte replay of `results.json`;
- curve-order, primality, generator-order, and factor-base assertions;
- validity assertions for every retained row;
- exact target checks for every reported recovery;
- separate overall, nontrivial-factor-row, and anchored recovery reporting;
- explicit rank-eight to rank-nine anchor controls and a degenerate negative
  control.

Still required before any stronger claim:

1. Implement the arbitrary-bound counting/search network and its TM2 cost
   accounting; compile and axiom-check the Lean module with a real toolchain.
2. Prove or falsify asymptotic decomposition coverage, large-label occupancy,
   nontrivial rank, and sparse linear-algebra bounds.
3. Build or reject the implicit/batched two-sum membership engine with full
   cold preprocessing and memory accounting.
4. Test distinct-label count-guided sampling rather than inferring label
   uniformity from witness uniformity.
5. Review primary literature and existing repository implementations in a
   full checkout; repository search alone is not a novelty certificate.

The PR remains draft and unmerged. No PCC claim is minted.
