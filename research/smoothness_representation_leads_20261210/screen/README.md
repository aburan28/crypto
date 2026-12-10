# Label-informativeness screen

Measures `I(lambda ; 1_{S_3})` — the mutual information between a cheap label
of a point and whether the point is a sum of three factor-base elements — on
prime-order toy curves.

## Run

```sh
python3 screen.py            # three instances, ~5 minutes, writes results.json
python3 screen.py --quick    # one instance, ~2 minutes
python3 conditional.py       # ~20 seconds, writes conditional_results.json
python3 doubling.py          # ~4 seconds, writes doubling_results.json
```

Standard library only (`math`, `random`, `hashlib`, `json`). No Sage, no
network, no database. `conditional.py` and `doubling.py` import `screen.py` for
the instance, factor base, smooth set, log table and label battery, so the
scripts cannot drift apart.

## Instances

`p ∈ {100003, 131071, 199999}`. For each `p` the curve coefficients `(a, b)`
are drawn from `random.Random(int(SHA256("smoothness-screen-20261210/<name>/v1")[:8]))`
until `#E(F_p)` is prime (Miller-Rabin); the generator is the first affine
point on the curve. Factor base: every affine point with
`1 <= x <= round(p^(1/3))`, both signs. Arity `m = 3`.

`results.json` records `p, a, b, n, B, |V|, |S_3|, delta, count_law, doubling`,
the planted controls, and per-label `{alpha, mi_bits, null_mean, null_p99,
exceeds_null}`. `doubling_results.json` records, per factor-base family,
`{family, size, sumset, cap, kappa}`.

## Estimator

Plug-in mutual information in bits with the Miller-Madow correction, against a
permutation null of 120 shuffles of the indicator. Two planted controls (a
perfect copy of the indicator and 10%/25% label-noise copies) calibrate it; the
perfect copy reproduces `H(delta)` to three decimals, so the near-zero readings
are a property of the labels.

## Domain

The instrument has power only when `delta = |S_3|/N` is a constant, i.e. at
`m = 3, B = p^(1/3)` (and `m = 4, B = p^(1/4)`). For smaller density the
ceiling `H(delta) ≈ delta log(1/delta)` falls below the estimator's noise
floor and a null reading would be uninformative.

## Not a claim

These are toy instances, not a census, and nothing here is a `PCC-*` record.
Every number in the parent note's section 6 is `[pcc:unverified]` until a
signed verdict exists.
