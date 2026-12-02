# invtab: an inverse table in the line sieve (frozen protocol)

Lane `invtab`, 2026-12-02. This protocol is frozen by the commit that adds
`SOURCES.sha256`, before any measured data. Every result will be [pcc:unverified].

## 1. Lead and evidence before the freeze

The frobsplit run (`../frobsplit/runs/`) cut relation collection to 0.911 of
the relroots configuration [pcc:unverified]. In the t0000 development profile
(`o3_sieve_line`, relroots configuration; the sieve is unchanged by frobsplit),
the line sieve costs 528e9 counted bitops over 77,027 lines, about 38% of the
post-frobsplit relations cost [pcc:unverified]. Its primitives:

| Primitive | Count | Share of sieve bitops |
|---|---:|---:|
| F_p products (M = 1230) | 2.45e8 | 57% |
| F_p additions (A = 130) | 1.20e9 | 30% |
| Word operations (64) | 1.09e9 | 13% |

Per line that is about 3,180 products for about 530 factor-base steps, so
about 6 products per base step. Three of them are the Montgomery batch
inversion of `2a`, where `F(x, s) = a s² − Re s + c`. About 6,050 of the
14,190 words per line are the quadratic-pair wrapper's copy and scan of all
`p` counters to find the `s` whose count reached 5.

The research-kb tool was not reachable from this container (`scripts/research-kb`
found no executable), so no knowledge-base receipt is recorded. This protocol
makes no novelty claim; an inverse table over a small prime field is standard.

## 2. The change (`build/patch_invtab.py`, active only with `INVTAB=1`)

1. **Inverse table.** `1/(2a)` is read from a table `t[y] = (2y)^{-1}` over
   `F_p` instead of being computed by a batch inversion per 256 base steps.
   - The table is built once per run (per thread and `p`) by one batch
     inversion. It is charged at build: `3(p − 1)` products, `2(p − 1)` additions and one inversion
     through the counted `mm`/`inv_mod`, and 2 words per stored entry.
   - Each read is charged 2 words (index and load). That is the same charge
     the sieve already makes for its other per-`x` shared-array reads.
   - The `2a` addition is no longer needed, since the table is indexed by `a`.
   - The rare linear case (`a = 0`) is unchanged.
2. **Hits without the counter copy.** The quadratic-pair sieve wrappers take
   the `s` whose count reached 5 from the sieve's own threshold list (the
   sieve already keeps one for its `m`), instead of copying all `p` counters
   and scanning them (the `6p`-word charge). The `k` hits are sorted ascending,
   charged `k²` words, which is the order the scan produced.

**Why the outputs should be identical.** The table holds the same field
elements as the batch inversion, so every `s`, every counter bump and every
recorded root pair are the same. The base steps are processed in the same
order within each flush. A counter reaches 5 exactly once in a line, so the
threshold list holds each hit once, and sorting gives the scan's ascending
order. Without `INVTAB=1` the patched binary runs the frobsplit code exactly.

**Scaling note.** The table has `p` entries. The sieve already keeps `p`-entry
arrays per run (`in_base`, `sqrt`, `rho`, the counters) and visits every
`x ∈ F_p` per line, so the table does not change the sieve's memory or time
class. Its value comes from the cost model's price of a product (1230) against
a word read (64). The native CPU ratio is reported as an indicative check that
the saving is not an artefact of that price ratio alone.

## 3. Design

- **Targets:** the 128 measured targets of l1c1-cost run 1, with the same
  public inputs and collect seeds, checked against run 1's `RAW.sha256`. t0000
  was the development target, as in relroots and frobsplit.
- **Arm A:** the frobsplit binary `frobsplit_prepare` with
  `RELROOTS=1 FROBSPLIT=1`. Its hash is checked against
  `../frobsplit/runs/build.out`.
- **Arm B:** `invtab_prepare` with `RELROOTS=1 FROBSPLIT=1 INVTAB=1`. It is
  built by `build/build.sh`: frobsplit's build plus `patch_invtab.py`.
- **Order:** A then B at even positions, and B then A at odd positions. One
  process runs at a time on the local shared host.

## 4. Gates (any failure means STOP; no verdict)

- **IDENTITY (KILL-CORRECTNESS):** on every target, every output file of B
  except `pipeline.summary.json` is byte-identical to A's. B's summary equals
  A's once `phases`, `rank_checks` and the wall field are removed.
- **PC1:** two checks on arm A.
  - A's summary equals run 1's committed-hash summary once `phases`,
    `rank_checks` and every key ending in `wall_ns` are removed.
  - A's relations, front and descent costs equal the frobsplit run's committed
    arm B values in `../frobsplit/runs/results.tsv`.
- **PC0:** on the first 2 targets, the patched binary with
  `RELROOTS=1 FROBSPLIT=1` and without `INVTAB` gives outputs and phase costs
  identical to A's.

## 5. Endpoints and decision rule (`analyze.py`)

Ratios are ratios of sums over targets, with a paired cluster bootstrap 95%
interval (20,000 resamples, seed 20261203).

- **Primary: `R_relations`** = Σ relations(B) / Σ relations(A), in counted bitop/v1.
  - MATERIAL-REDUCTION if U < 0.8;
  - else REDUCES if U < 1.0;
  - else INCREASES if L > 1.0;
  - else INCONCLUSIVE.
- **Secondary:**
  - `R_front`: all phases except descent, B over A;
  - `E2E_with_l1c1_descent`: (front + run 1's counted `C_l1c1`), B over A;
  - `R_relations_vs_frozen_pipeline`: relations of B over the relroots run's arm A (the frozen pipeline);
  - `E2E_vs_original_baseline`: (front_B + `C_l1c1`) over (frozen front + `C_base`);
  - `CPU_prepare_indicative`: user+sys time, B over A. Indicative only, on a non-isolated host.
- **Prediction made before the data**, from t0000 alone (n = 1): `R_relations`
  of about 0.876. About 0.10 of the saving is the inverse table and about 0.02
  the counter copy. The verdict comes from the rule, not from this prediction.

## 6. Pre-freeze smoke test

Before the freeze, the runner was exercised on t0000 only, from a scratch copy
with the SOURCES check disabled and the target count set to 1. It covered the
build, the gates and the extraction. Its data is discarded, and t0000 is
remeasured in the frozen run.

- All three gates passed on t0000. The analysis step stopped at its 128-target
  assertion, as expected for a one-target smoke test.
- After the smoke build, only comments in `patch_invtab.py` changed: the
  wording of the table-build charge.

## 7. Commands

```
S1=<l1c1-cost run-1 scratch> SF=<frobsplit run scratch> S=<empty dir> bash run.sh
```

`run.sh` checks `SOURCES.sha256`, the arm A binary hash, the generator and the
run-1 input hashes. It then builds arm B, runs the arms, checks the gates and
runs `analyze.py`.
