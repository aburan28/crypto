# Mechanism-verification record — smoke run of 2026-12-07

**Class: mechanism verification, not the frozen run record.** The frozen run
(`run.sh` unmodified, fresh OUT) follows separately; its record lands under
`../frozen-*`.

## What happened

The 2-target smoke runner (a sed'd copy of `run.sh`: post-loop count check
set to 2, analysis step removed, LANE pinned to the repo lane) accidentally
executed the **full 128-target cohort**: the sed changed only the check after
the loop, so all 128 targets ran the three arms (A = frozen chain binary,
B = chain+F-acc+STICK patch without STICK env, C = B with STICK=1) in the
rotating order, with every gate:

- **PC1**: arm A's counted phase costs reproduce `../../qsplit/runs/results.tsv`
  (committed arm-B row: relations, front, descent, LA, public_sha256) on
  **128/128 targets** — the reconstructed inputs, the seed derivation and the
  rebuilt chain binary reproduce the frozen record cohort-wide.
- **PC0**: arm B outputs byte-identical to arm A (`dexact.jsonl`,
  `quotient.json`; non-cost summaries and rank_checks equal).
- **IDENTITY / RANK**: arm C outputs byte-identical to arm B; rank_checks
  equal (wall-stripped) — the STICK screen preserves every output byte on
  128/128 targets.
- The runner stopped only at its (smoke-sedded) count check, before writing
  controls.kv/analysis.json; `results.tsv` (128 rows, 22 columns) is
  complete.

## Dev-scale preview (analysis_preview.json)

Computed by `../../exec_analyze.rs` (std-only Rust, overflow checks on) on
this run's `results.tsv` + `../../l1c1-cost/runs/targets.tsv`, bootstrap
seed 20261217 (the frozen seed):

- R_relations = 0.932477 [0.931611, 0.933384] → REDUCES (inside the frozen
  pre-data prediction band 0.93–0.98, at its lower edge)
- R_front = 0.938635; R_pipeline = 0.972126 [0.970113, 0.973967];
  E2E_with_l1c1_descent = 0.957245 [0.955846, 0.958681]
- F-acc: inc_delta sum = +4,715,698,335,990 (the incidence charge the frozen
  callers dropped; ~3.5% of the cohort's relations phase) — accounting class,
  no gain claimed.
- C1: stick_delta sum = −9,025,013,888,972.

These are dev-scale numbers on a mechanism-verification run; the frozen run's
analysis.json carries the verdict of record. All values `[pcc:unverified]`.

## Provenance

- Host: AMD Ryzen Threadripper PRO 9975WX (32 cores / 64 threads), one run
  process at a time, no isolation (wall/cpu indicative only), local, no paid
  compute, no network.
- Toolchain: rustc 1.98.0 (88d9e12ae 2026-08-18), `--offline --locked`.
- Binaries (this run's build): arm_a_prepare sha256
  `2c1c2bea8a4a3b288f17adc3b50a6631319e153ee5a81e497997ff040e6b4487`,
  arm_bc_prepare sha256
  `5d24a54d6969e4cae431726bc4f4f9430bb77192fd270f09b9fec61474dd9897`.
- Patched sources: chainA jv_sieve.rs
  `7c24046ffddc301004824bc23aa1de7ac15041ab02085d8ed55bd5fd14330020`;
  chainB jv_sieve.rs
  `88d014528f0727dc877e64c4879c983e977be0c379fa84af0c4c75cfd0852365`.
- Patches: patch_facc.py
  `c4bee580c3d9bf1db8a0ee82ebdb7e672bb0aee879091a7d2bbe15825a6df805`,
  patch_stick.py
  `5c45646f4fe28b04eefbb49b6972b7c5c4dc9f8edc5b43c0689391f0c549f7c5`.
- Inputs: `$S1` reconstructed by `../../reconstruct_s1.sh` (128/128 matching
  `targets.tsv` and `RAW.sha256.part*`; nonce
  `9819c501e60563e8bff39df4877afb6aca04b152578cc1366e25a398cd11a791`).
- Raw tree: 484 MB under the run host's scratch
  (`/home/adamburan/work/scratch-cuberoot/smoke-out`, local-only custody —
  no S3 from this environment, the goal-4 blocker); `RAW_MANIFEST.sha256`
  lists every per-target output file by SHA-256.

## results.tsv columns

0 i; 1-6 A: rel, front, desc, la, wall_ns, cpu_s; 7-12 B: same; 13-18 C:
same; 19 public_sha256; 20 inc_delta = rel_B − rel_A (F-acc); 21 stick_delta
= rel_C − rel_B (C1 effect).
