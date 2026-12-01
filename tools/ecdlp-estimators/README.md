# ecdlp-estimators

ECDLP hardness estimation in the style of
[CryptographicEstimators](https://github.com/Crypto-TII/CryptographicEstimators)
(Esser, Verbel, Zweydinger, Bellini, NIST PQC seminar, Nov. 2023), set in this
repository's units: the basic operation is one group addition (GAE,
`docs/ic/FRAMEWORK.md` §2), the basic element is one point, and the headline is
`S = GAE / sqrt(r)`.

Every number this tool prints is an **unverified desk estimate**. It is not a
measurement, a validated row or a leaderboard entry, and it never replaces a
matched rho run.

## What was taken from CryptographicEstimators

| CE idea | here |
|:--|:--|
| Problem defines the basic op / element and their bit conversion | `ECDLPProblem`: GAE and points; `to_bitcomplexity_time/memory` (field mults per GAE × (log2 q)²) |
| One class per algorithm, optimal parameters found by enumeration | `BaseAlgorithm.optimize()`; `set_parameter_ranges`, `fix_parameter` |
| Hardness = fastest known algorithm | `ECDLPEstimator.fastest_algorithm()`, `table()` |
| Optimisation under a memory bound | `memory_bound=` (log2 points) on the problem |
| Memory-access cost f(M) = const / log / √ / ∛ or custom, T ≤ C ≤ T·f(M) | `memory_access=0..3` or a callable |

Two extensions, both listed by the deck as future work or forced by this repo:

- **Phase-level memory access.** CE charges f(M) on every operation (the upper
  bound). Algorithms here split work into `Phase`s that say how many operations
  touch the large memory, so rho pays √M only on distinguished-point stores
  and stays at ~2^30.3 at 61 bits under the √M model, while BSGS rises to 2^45.8.
- **§5a band.** Native, non-group work (lookups, Gröbner row ops, sparse
  multiply-adds) is priced at `native_gae`; `band()` re-runs at 0, 0.1 and 1
  GAE and `stable_order()` ranks two arms only where the order holds across the
  band (AGENTS.md §5a).

## Algorithms

- `PollardRho`: √(πr / 2|Aut|), distinguished-point parameter. Koblitz `|Aut| = 2n`.
- `BSGS`: baby/giant split, trades time for memory under a bound.
- `PrimeFieldIC`: summation-polynomial IC over F_p with a pluggable
  decomposition oracle `(m, log2 B, log2 r) -> (GAE, native ops, table)`.
  `ksum_oracle` is generic k-SUM (the m = 4 pair-spectrum scan); `polylog_oracle`
  is the hypothetical engine the p^(2/5) goal needs. `returns_all` switches the
  X1 convention (one attempt yields all decompositions of its residual).
- `BinaryWeilDescentIC`: Semaev/Weil descent over F_{2^n}, factor base from an
  ℓ-dim subspace, chained system N = mℓ + (m−2)n with n quadratic + (m−2)n
  cubic equations (LEAD-07), hybrid guessing of k variables, Gröbner step at a
  degree from the semi-regular Hilbert series (`hilbert.py`), a fixed integer
  (e.g. the F4 degree 4 the repo measures), or a callable.
- `oracle_budget(log2_r, m, target)`: the largest per-residual oracle cost for
  which m-term IC meets a target, i.e. "how fast must the engine be?".

## Cross-checks against committed desk results (tests)

`python3 -m unittest discover -s tests` (stdlib only, ~4 s):

- semi-regular degree 7 for N = 25, 10 quadratic + 10 cubic (LEAD-07 §1);
- prime IC, k-SUM, m = 4: exponent 2/3 (REPORT.md X34 measured slope 0.667);
- prime IC, polylog oracle, m = 4: exponent 2/5 (REPORT.md §2);
- X1 per-attempt budgets 0, 1/5, 2/5, 2/5, 2/5 for m = 4..8 (REPORT.md §2);
- Koblitz rho for ECC2K-130 ≈ 2^60.8 additions.

At p = 2^31 − 1 the m = 4 k-SUM model gives IC/rho ≈ 2^8.69, against the
measured 428× ≈ 2^8.74 (REPORT.md X5, `[pcc:unverified]`); that agreement is
not a test and not evidence for either number.

## Use

```sh
cd tools/ecdlp-estimators
python3 -m ecdlp_estimators --prime-bits 61 --band
python3 -m ecdlp_estimators --prime-bits 128 --oracle polylog --memory-bound 40
python3 -m ecdlp_estimators --binary 131 --koblitz --log2-r 129 --dreg 4 --bits
python3 -m ecdlp_estimators --prime-bits 31 --json
```

```python
from ecdlp_estimators import ECDLPEstimator, ECDLPProblem, oracle_budget
est = ECDLPEstimator(ECDLPProblem(61), memory_access=2)
print(est.table())
oracle_budget(256, 5, 0.4 * 256, returns_all=True)  # ≈ 0.17·256: an m = 5 engine must answer in ~B
```

## Limits

Generic models only: the probability B^m/(m! r), semi-regularity, dense
Gröbner at C(N, ≤D)^ω and Wiedemann linear algebra are assumptions, and the
repo's own F4 measurements already contradict semi-regularity (degree 4 against
7–8). No GHS/cover transfers, no Frobenius-stable factor bases, no quantum
costs. Adding an algorithm means one `ECDLPAlgorithm` subclass registered in
`ECDLPEstimator.algorithms`.
