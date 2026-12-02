---
title: "P-192 degree-311 local qualification"
date: "2026-11-29"
geometry: margin=22mm
fontsize: 10pt
---

The corrected local P-192 run returned `all_controls_passed` and exit 0.
Original, paired and Frobenius-trace evaluation agreed in both coordinates
at O and [1,2,3,5,8,13]G. This qualifies the frozen implementation controls;
it is neither an independent implementation proof nor a timing comparison.
Round-72 extraction remains open. [pcc:unverified]

## Attempts, repair and provenance

The owner instructed “Run it locally” after the unavailable S3 checkpoint
credentials were reported. `LOCAL_RUN_AMENDMENT.md` records the local
exception. Both attempts used one native process on the shared workspace,
no cloud spend, TERM at 119 seconds and KILL one second later. Neither S3
custody nor benchmark isolation was claimed.

| Attempt | Result | Interpretation |
|---|---|---|
| `local-20261129T1951Z` | Exit 1, source-generator guard | Failed; no accepted map |
| `local-20261129T1954Z` | Exit 0, all controls passed | Corrected P-192 qualification |

The first source coefficient had an extra C in its ending `C146BC9B1`.
It was 49 hex digits and exceeded p; conversion to the field reduced it and
changed the curve. The standard 48-digit coefficient ends `C146B9B1`.
OpenSSL 3.5.7's native `prime192v1` explicit output is retained in
`openssl-prime192v1.txt`. The corrected main rejects noncanonical parameters
before conversion. A new native regression checks the generator equation
with base-integer arithmetic and rejects the original bad coefficient;
all three existing toy tests and the new test pass. Release build passes.

The corrected source was published before execution at commit
`3ac0027f71586e3156b7c9f0a1ee3b104054bfb3`; implementation lineage is
[PR #5666](https://github.com/isogeny-labs/crypto/pull/5666), with initial
local protocol in [PR #5678](https://github.com/isogeny-labs/crypto/pull/5678).
Each `runs/` directory retains the native JSON, stdout/stderr, exit status,
UTC boundaries, host description and source/output SHA-256 manifests.
The full successful JSON contains the kernel generator, all 310 nonzero
kernel points, source/target coefficients, fixture images and counter intervals.

## Explicit constructed map

The source is standard P-192 in the short-Weierstrass model recorded in
`REPORT.md`. The field constructor rejected c=1 through 7 and accepted
$\mathbb F_p[Z]/(Z^5-Z-8)$. The first two lift candidates were nonsquares;
$x=Z+2$ supplied the accepted projected kernel generator. Its checked order
is 311 and its Frobenius eigenvalue is 6. The representation has 155 sign
pairs and 31 Frobenius representatives. [pcc:unverified]

The computed target over the same p is $y^2=x^3+a'x+b'$, with

```
a' = 4679462306466533085595554053439449673050831262480649301724
b' = 4583243917422882878560161125735743877775646924939169702010
```

The executable checked source and target nonsingularity, exact kernel order,
Frobenius orbit correspondence and coverage, base-field descent, all seven
full-point fixtures, kernel killing, sign, additivity on G/2G/3G, independent
codomain coefficient sums, and rejection of the wrong eigenvalue, extension
input to the trace evaluator, and a mutated output. Its pole checks have
155 distinct double poles with nonzero leading coefficients; the recorded
x-map numerator degree is 311 with no cancellation. No general symbolic
identity certificate is asserted. [pcc:unverified]

## Recorded operation counts

For each of the six nonzero fixtures the evaluation count vectors agree.
The table and chart show the G row. Counts include each method's source-point
guard, and exclude separately recorded input generation and setup.

| Method | Fp5 multiplies | Fp5 inverses | Frobenius calls | Base multiplies |
|---|---:|---:|---:|---:|
| Original Vélu | 2484 | 310 | 1240 | 104586 |
| Paired rational | 1710 | 155 | 620 | 66640 |
| Frobenius trace | 346 | 31 | 132 | 13644 |

![Native counters for one complete-point evaluation at G. Source: local-20261129T1954Z/result.json; counters are nested and must not be added across panels.](local-operation-counts.png){width=92%}

These are nested abstract counters: inversion and Frobenius include internal
multiplication counts, and base counts overlap extension counts. They cannot
be summed or read as runtime ratios. Field trials, kernel projection, kernel
enumeration, map preparation and validation remain separate in the raw JSON;
failed construction candidates are retained. Physical time, allocation peak,
base additions/reductions and integer-exponentiation internals remain unpriced.
The raw UTC boundaries describe the run, not an isolated timing benchmark.

The next measurement must freeze a matched native evaluation benchmark with
setup amortization and memory costs before using this map in a walk. These
local controls supply an explicit evaluator; they do not establish a cheap
return map, a 10-point walk quotient, or an optimal trigger frequency.
