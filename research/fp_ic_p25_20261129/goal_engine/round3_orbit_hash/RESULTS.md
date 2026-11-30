# Orbit-label additive-hash result

Source commit `fc6641dfdfaa6b9c0887919ef56105c6a3a82bcb` completed the
frozen public panel. All results are development evidence `[pcc:unverified]`.

## Observed result

The checker accepted all 2,240 histograms and all eight pair-stream replays.
Neither j = 0 quotient label passed a candidate gate. On the confirmation
panel, both used 1,023 of 1,024 defect bins to cover 99.9% of observations and
had fitted support slope `0.999859043`. The dlog-only positive control used two
bins and had slope zero.

| arm | confirmation median support slope | median `K_999/1024` | largest confirmation z |
| --- | ---: | ---: | ---: |
| raw x-coordinate | 0.999859043 | 0.999023438 | 3.025 |
| quotient `X = x^3` | 0.999859043 | 0.999023438 | 4.451 |
| quotient `u = y^2` | 0.999859043 | 0.999023438 | 3.635 |
| integer multiplier 3 | 0.999859043 | 0.999023438 | 3.217 |
| integer multiplier 12 | 0.999859043 | 0.999023438 | 4.378 |
| random-label control | 0.999859043 | 0.999023438 | 2.817 |
| dlog positive control | 0.000000000 | 0.001953125 | 2,259,460 |

No fixed quotient cell reached z = 6 in three confirmation replicates. Both
quotient arms had zero of four replicate support passes and no separation from
the multiplier controls. The finite support exponent is 0.999859 above the
ideal zero-support exponent. Within this hash family, a complete filter must
retain essentially every bucket, so the pair-table query remains one probe per
entry, `D^1`. This closes the frozen hash family. It does not rule out other
coordinate functions or a different data structure.

## Correctness and accounting

The producer enumerated the complete order-1,047,379 subgroup and checked the
curve equation, `[r]G = O`, `X = u-b`, all six automorphism images, all
1,600,000 sampled group-law triples, and both multiplier homomorphisms. The
checker independently counted the full curve, checked the generator order,
regenerated all pair streams, and recomputed every retained statistic.

The run charged 1,047,379 subgroup-table additions, 33,600,000 coordinate
label lookups, 1,344,000,000 hash evaluations, and 448,000,000 defect updates.
Materializing the multiplier controls directly would add 9,600,000 and
19,200,000 group operations for multipliers 3 and 12. The isolated one-core
process exited zero in 13.429 seconds and used 166,048 KiB maximum RSS. The
isolation record marked it uncontended. Wall time is a diagnostic for this
shared executor and is not an end-to-end solver comparison.

Changing the retained raw digest caused the checker to exit nonzero at its
first evidence-binding assertion. The unmodified evidence reproduced the
committed summary and report.

## Requirement status

| requirement | status | evidence |
| --- | --- | --- |
| Quotient-label screen | verified complete | 640 quotient histograms across both panels |
| Multiplier comparison | verified complete | paired multiplier-3 and multiplier-12 rows |
| Correctness gates | verified complete | producer gates plus independent curve and stream replay |
| Miss-inclusive work | verified complete | every accepted pair contributes to every frozen cell |
| Reproducibility | verified complete | source and manifest pins, compressed raw rows, checksums, checker |
| Sublinear decomposition engine | open | this filter retained essentially every bucket |

## Replay

Verify retained file digests from `evidence/` with

```sh
sha256sum -c EVIDENCE_SHA256SUMS
```

For a full checker replay, copy `evidence/` to a writable directory, decompress
`raw.jsonl.gz` as `raw.jsonl`, and run

```sh
python3 check.py /path/to/writable-evidence
```

The producer command and environment are in `evidence/meta.json`. The raw
uncompressed digest remains bound by `evidence/SHA256SUMS`.

## Sources

- Timothy M. Chan and Moshe Lewenstein, [Clustered Integer 3SUM via Additive
  Combinatorics](https://arxiv.org/abs/1502.05204).
- Barak Shani, [On the Bit Security of Elliptic Curve
  Diffie--Hellman](https://eprint.iacr.org/2016/1189.pdf).
- Round 2 Q1 and the earlier P2 additive-hook experiment in this repository.
