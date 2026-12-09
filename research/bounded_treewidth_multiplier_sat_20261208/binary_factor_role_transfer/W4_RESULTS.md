# Width-four semantic-role transfer result

Verdict: **RESOURCE_REGRESSION_STOP**. The semantic rewrite transfers cleanly
to the untouched width-four holdout and substantially improves structural
work, arithmetic, table entries, and canonical rank. It nevertheless violates
the frozen componentwise resource gate because peak live payload grows by
31.26%. Width five therefore remains closed.

## Exact structural result

| Audit | Baseline | Candidate | Candidate change |
|---|---:|---:|---:|
| min-fill champion width | 12 | 12 | 0 |
| min-fill champion operations | 72,542 | 57,640 | -14,902 (-20.542582%) |
| min-degree champion width | 13 | 13 | 0 |
| min-degree champion operations | 132,542 | 119,640 | -12,902 (-9.734273%) |
| pooled champion operations | 72,542 | 57,640 | -14,902 (-20.542582%) |
| strict edges | 168 | 168 | 0 |
| strict maximum degree | 4 | 4 | 0 |
| live nonconstant gates | 40 | 41 | +1 |

Both registered heuristic arms improve at unchanged champion width. Every one
of the 4,096 restarts in each arm produces a distinct order.

## Exact resource result

| Resource | Baseline | Candidate | Candidate change |
|---|---:|---:|---:|
| final exact count | 256 | 256 | 0 |
| scalar additions | 71,582 | 56,684 | -14,898 |
| scalar multiplications | 117,815 | 91,618 | -26,197 |
| maximum coefficient bits | 9 | 9 | 0 |
| peak live table entries | 6,920 | 6,343 | -577 |
| peak live payload bits | 4,680 | 6,143 | **+1,463 (+31.260684%)** |
| maximum canonical separator rank | 18 | 13 | -5 |
| best balanced rank at width-attaining steps | 2 | 2 | 0 |

The candidate has fewer live table entries but a larger exact bit payload at
its peak. This is the registered memory/precision invariant, not a timing
proxy, and it is load-bearing: the sole regression is sufficient to stop.
No rank audit was censored.

## Controls and independent replay

- Both authorized calls exit zero. Their baseline, candidate, mutation,
  report and stdout bytes are identical; both stderr files are empty.
- All 256 multiplication inputs pass, the local role truth table has zero
  failures, and the outer-AND mutation is caught at packed assignment 20.
- The old runner reproduces all exact/static baseline fields, the complete
  order, and canonical digest. Its derived baseline `f64` log2 display differs
  by `3.552713678800501e-15`; this non-exact display drift is recorded rather
  than treated as an exact-field mismatch. The candidate replay is fully equal.
- The merged pre-call receipt is SHA-256
  `9600b4f795e97ffd8b97b3b242bc26eae1a0fc348a46bffb37e33ae8b6264178`.

Structurally, the observed w3→w4 absolute and relative improvements move in
the desired direction. The frozen scaling gate is still unavailable because
it requires every width to `ADVANCE`; w4 does not. No w5 receipt or call is
permitted, and no family or complete index-calculus claim follows.

The canonical machine summary is `W4_SUMMARY.json`; complete order histograms,
rank certificates, and exact resource traces are retained in both reports.
Runs are local and evidence is stored in Git. S3 was not used.
[pcc:unverified]
