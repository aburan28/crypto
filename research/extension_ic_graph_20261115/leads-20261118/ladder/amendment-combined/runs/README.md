# ladder run (combined recipe): result

Every number here is a producer result, [pcc:unverified]. No pcc claim is
registered. Nothing here is a validated row, a solve claim or a ranking against
rho. The reading and the cube-root status are in `REPORT.md`.

- Frozen protocol: `../AMENDMENT.md` (frozen 2026-12-08 before any combined-
  recipe ladder measurement exists), extending `../../PROTOCOL.md` (frozen
  2026-12-03) and `../../amendment-1/AMENDMENT.md` (rho priced at each size's
  width; the `<phase>~norm` sensitivity exponent).
- `sources.check`: every file in `../SOURCES.sha256` checked OK (the frozen
  protocol, the frozen analyzers, the instrument patch, the build script, the
  runner and the re-extraction).
- Nonce: drand round 6694948, no fallback (`nonce.txt`) — the identical targets
  to the original ladder.
- Hardware: local non-isolated container, one ladder process at a time. Other
  local runs shared the host, so CPU times are indicative only. No paid
  compute.
- Instrument: `arm_ladder_combined` (hashes in `build_record.json`), the
  combined tree (frozen chainB + patch_w8.py + patch_sharedbfast.py) + the
  frozen ladder patch (`../../build/patch_ladder.py`'s two substitutions on the
  w8 bin copy), flags STICK=1 W8=1 SHAREDBFAST=1, the FROZEN build (no
  `--features counted`). Generator: pinned-source rebuild (`gen_provenance.txt`).

## Controls

| Control | Result |
|---|---|
| PC: at p = 1009, the ladder binary reproduces the combined run's X arm (cb-run3/out/t0000) on every phase bitop, b_count, rank, and the dexact + quotient bytes | pass (`pc-control.txt`, `controls.kv`) |
| Rows | 96 of 96 run. Every target exited 0 and reached rank at every size; there were no failures. |

## Data

| File | What it is |
|---|---|
| `results.tsv` | the 96 ladder rows (p / index / l / public sha / exit / ready / b_count / rank / cpu / per-phase counted bitops), re-extracted from the valid run outputs (see Deviations) |
| `results.buggy-extraction.tsv` | the first extraction, misaligned by the runner's `phases()` paren bug — preserved, not rewritten |
| `analysis.json` | the frozen `analyze.py` bitop-primary fit (exponents, CIs, per-size, distance to rho) |
| `analysis_a1.json` | amendment 1's `analyze_a1.py` width-normalized fit (the `~norm` sensitivity exponents, per-size width-priced rho) |
| `build_record.json` | the instrument build: toolchain, base tree, binary + patched-source hashes |
| `nonce.txt`, `gen_provenance.txt` | the drand nonce and the generator provenance |
| `pc-control.txt` | the PC control field-by-field (ladder binary vs the combined run's t0000 X arm) |
| `RAW.sha256.part00..01` + `.sha256` | the raw run tree manifest (log/ + out/); `cat` the parts in order, the result hashes to `.sha256` |
| `REPORT.md` + `REPORT.pdf` + `fig1..3` | the report, the PDF (report text + figures), and the figures (exponent fit, phase scaling, LA share + rho distance) |

The figures describe 96 preparation runs over a degree-six extension-field family. The phase chart plots mean counted bit operations against mean subgroup order. The rho panel gives lower bounds on the fully charged cost ratio under the specified rho pricing models. The full cost ranking remains unresolved. [Corrected report](REPORT.md)

To rebuild the seven figure and PDF downloads from this directory, run

```sh
python3 ../../../lineage-map/report/make_ladder_combined_figures.py analysis.json analysis_a1.json .
```

## Deviations and gaps

1. **The extraction bug.** The runner's `phases()` (copied from `../../run.sh`)
   had a dropped close paren, so `str()` took three args and threw; the phase
   fields came out empty and the cpu value leaked into the b_count column,
   misaligning every row (the first analysis counted all 96 as failures). The
   96 prepare runs themselves completed and their `pipeline.summary.json` /
   `.time` / `public.json` outputs are valid. Fixed the runner's `phases()`;
   re-extracted `results.tsv` from the valid run outputs with `../reextract_results.py`
   (the runner's exact logic, checked field for field); re-ran both analyses.
   The buggy extraction is preserved at `results.buggy-extraction.tsv`.
2. Raw outputs are LOCAL in ephemeral scratch (no AWS/S3 on this lane), so
   there is no S3 custody and no `bench.record/v1`; the manifest above is the
   custody record. The public targets are regenerable from `nonce.txt` + the
   generator.
3. The descent measured is the prepare driver's base descent, not the L1+C1
   descent.
4. CPU times are indicative: the host was shared.
5. PR #7392 (the round-opened PR: amendment + instrument + runner) was merged
   by the owner at the round-opened head; the record + verdict + the runner fix
   land via this follow-up PR.
