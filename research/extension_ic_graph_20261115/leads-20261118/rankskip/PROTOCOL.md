# rankskip: refuse a rank check that cannot succeed (frozen protocol)

Lane `rankskip`, 2026-12-03. The commit that first adds `SOURCES.sha256` at
this path freezes this protocol, before any measured data. Every result will be
[pcc:unverified].

## 1. Lead and evidence before the freeze

The ladder (round 7, `../ladder/runs/`) measured linear algebra growing as
l^0.423 (95% 0.367–0.481), the only phase above l^(1/3). At p = 1511, failed
rank checks are 40.2% of linear algebra. Each one runs three randomized
Lanczos attempts (about 8e11 bitops) and stops without a certificate. Fitting
only each target's successful check gives 0.369 [pcc:unverified, post hoc].

A development copy logged the matrix at every check of two p1511 targets
(t0018: 5 checks; t0022: 2) [pcc:unverified, discarded]:
- every failing check had a column with no entry;
- every successful check had none.

**Why the refusal is sound.** A check succeeds only with a certificate of rank
columns − 1. The relation matrix is homogeneous: the vector of discrete logs of
the factor base is in its kernel. If column c has no entry, the unit vector e_c
is in the kernel as well. The log vector is not a multiple of e_c, because the
factor base has hundreds of elements with nonzero logs. So the kernel has
dimension at least 2, the rank is at most columns − 2, and no Lanczos attempt
can certify columns − 1. A refused check would have failed.

The research-kb tool was not reachable from this container, so no
knowledge-base receipt is recorded. This makes no novelty claim: removing
empty columns before sparse linear algebra is standard practice.

## 2. The change (`build/patch_rankskip.py`, active only with `RANKSKIP=1`)

Before each rank check, the tracker scans the matrix's entries and marks the
occupied columns. That is charged as one word operation per stored entry plus
one per column. If any column is empty, no Lanczos attempt is made. The
checkpoint is recorded with method `structural-precheck`, no kernel, no
certificate and a refusal. Everything else is as after a failed check:
- the next check is due after 16 more rows;
- the checkpoint count, which seeds later checks, advances by one.

So the collection, every later check and every output are unchanged. Only the
refused checks' records and the linear-algebra cost change. Without
`RANKSKIP=1` the patched binary is the ladder binary.

## 3. Design

- **Targets:** the 96 rows of the ladder run (p = 383, 661, 1009, 1511 × 24),
  with the same public inputs (checked against the committed `public_sha256`)
  and the same collect seeds (ladder nonce, role `ladder-collect`).
- **Arm A:** the ladder run's committed results and raw outputs. The raw list
  `RAW.sha256.part*` must hash to `RAW.sha256.sha256`, and every arm-A output
  file used must check against it. Arm A is not re-run.
- **Arm B:** `rankskip_prepare` (built by `build/build.sh`: the ladder build
  plus `patch_rankskip.py`) with the ladder flags plus `RANKSKIP=1`. It runs
  in the ladder's row order, one process at a time.
- t0018 and t0022 at p = 1511 were development targets. They are kept,
  because they are ladder rows and the analysis is paired.

## 4. Gates (any failure means STOP; no verdict)

- **PC0:** on the first two ladder rows, the rankskip binary without
  `RANKSKIP` gives `dexact.jsonl` and `quotient.json` identical to arm A, and
  a summary equal to A's in full apart from wall-clock fields.
- **IDENTITY:** on every row, B's `dexact.jsonl` and `quotient.json` are
  identical to A's. B's summary equals A's once `phases`, `rank_checks` and
  wall-clock fields are removed.
- **RANK-SOUND:** on every row, the two arms have the same checkpoint schedule
  (`b_count` list). Every check B refused has no certificate in A, and B's
  refusal carries no kernel. Every check B did not refuse has a result equal to
  A's apart from wall-clock fields.
- Every B row exits 0.

## 5. Endpoints and decision rule (`analyze.py`)

Paired by (p, index). A stratified paired bootstrap resamples targets within
each size, with the same draw for both arms (20,000 resamples, seed 20261210).

- **Primary: `R_linear_algebra@1511`** = Σ LA(B) / Σ LA(A) at p = 1511.
  MATERIAL-REDUCTION if U < 0.8; else REDUCES if U < 1.0; else INCREASES if
  L > 1.0; else INCONCLUSIVE.
- **Secondary:**
  - `alpha_linear_algebra_B`, its `@top` and `~norm` forms, each classed
    against 1/3 and 1/2;
  - `delta_alpha_linear_algebra` = α_A − α_B;
  - `R_linear_algebra` at the other sizes (expected 1 plus the scan cost);
  - `R_front` and `R_total` per size, and the α of front and total in each
    arm;
  - refusals and A failures per size;
  - per-size distance of B's total to the rho model, priced at bits(p) as in
    ladder amendment 1 (registered and Karatsuba). This is the distance
    remaining, not a ranking (§5a).
- **Prediction made before the data** (from the ladder's committed per-check
  costs and the dev logs): `R_linear_algebra@1511` about 0.60;
  `alpha_linear_algebra_B` about 0.37 (interval CONSISTENT with 1/3);
  `delta_alpha` about 0.05; R_LA at the other sizes 1.000. This assumes every
  failed check has an empty column. If some do not, they run as before and
  R_LA@1511 comes out higher. The verdict comes from the rule, not from this
  prediction.

## 6. Pre-freeze checks

On p1511 t0018 (dev build, sequential A/B; discarded) [pcc:unverified]:
- `dexact.jsonl` and `quotient.json` were identical;
- the summary was equal outside phases and rank_checks;
- all 4 failing checks were refused and the 5th check was equal;
- linear algebra went from 3.736e12 to 2.920e11 (scan cost 33,264 words per
  refused check).

The dev arm A equals the ladder's raw outputs for that row. The analysis was
exercised on synthetic arm-B rows: arm A's α reproduces the ladder's 0.423
(0.367–0.481).

**Smoke test.** The runner ran from a scratch copy with the SOURCES check off,
on four rows: the first two ladder rows and p1511 t0018 and t0022. It did not
run the analysis. PC0, IDENTITY and RANK-SOUND passed. Refusals equalled arm
A's failed checks (4 of 4 and 1 of 1) [pcc:unverified, discarded].

## 7. Commands

```
S1=<l1c1-cost run-1 scratch> SL=<ladder run scratch> S=<empty dir> bash run.sh
```

Local only, build at `-j 1`, no paid compute and no network use.
