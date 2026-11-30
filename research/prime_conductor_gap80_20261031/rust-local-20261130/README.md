# Local Rust execution with Git checkpoints

The owner answered Yes on2026-11-30 to using Git checkpoints instead of S3 for
this conductor task and enabling auto-merge of PR #5788. That PR has merged.
This is a task-scoped storage exception to AGENTS.md section704; it does not
authorize other lanes or relax mathematical checks. No S3 upload is asserted.

The original acceptance criterion is a minimum80-bit prime ratio of ordinary
endomorphism conductors, actually evaluated quotient/non-kernel images and
matched endpoint ECDLP measurements. The recovered40-bit candidate is intermediate.

## Frozen execution sequence

Use the previously built O3 Rust constructor and qualification runner, exact
source/lock/native hashes and restored PARI oracle bytes. `launch.sh` runs only
the supplied public synthetic inputs. Thin shell orchestration calls Rust and
PARI; no Python research code is introduced. Raw directories are fresh under
`/workspace/recovery-tools/conductor-local-runs/`.

1. `bash launch.sh qualify a`: unchanged Rust qualifier,18 complete cases,
   470 input observations on fields11/71,8 expected rejections. Require exit0
   and exact summary counts. Timeout120seconds/12GiB. No performance inference.
2. Archive/commit/push the entire raw directory, then `bash launch.sh source a`:
   unchanged Rust receipt serializer and independent PARI checker; primality,
   counts, ordinary CM source, exact kernel and subgroup, three target laws,
   independent probe and non-CM-stable kernel. Require exit0, empty stderr,
   PASS, nonempty certificate and probe. Timeout120seconds/512MB GP stack/12GiB.
3. Archive/commit/push the source result. Only after both preceding stages pass,
   attempt the original40-bit `main.txt` with twist2, window/block1000000,
   projective batch64; timeout900seconds/12GiB. Native evaluator's lock applies.
   No other build or heavy work may overlap. A complete quotient, exact coverage
   and three images are required before independent target/dual checks.

Every launch requires a clean repository and an exact remote copy of HEAD,
records commit, executable/source/input hashes and host identity before calls,
and refuses an existing output. Preserve failed stages and timeouts. Freeze
each stage's actual command before executing it; no numerical timing claim
is admitted from these correctness/capacity stages. The full ECDLP runner and
32-target/six-round paired protocol remain open. No new PCC IDs are minted.

## Custody and resumption

After every stage, preserve all raw files in one whole naturally compressed
archive, verify extracted hashes and exact canonical repack, commit/push its
digest, exit and scoped interpretation before starting the next stage. Do not
split large data to fit Git policy. Existing frozen archives stay unchanged.
The unrelated tracked root `.resume/RESUME.md` is preserved. This README and
the dated session log are this task's durable Git handoff; the gate records
the actual published commit. No experiment is described as complete from a
checkpoint, build or candidate parameter alone.

Sources and prior results: retained rust-runtime-20261129/README.md source
review, rust-evaluator-20261119/PROTOCOL.md, rust-cm40-20261129/check-candidate.gp
and check-main.gp. The same CM family and production evaluator are reused.
KB remains unavailable; no novelty or world-record claim is made.

## Qualification result

Fresh execution qualify-a passes18 complete cases/470 point observations and
8 expected rejections on fields11/71. Raw child exits, commands, source/host
checkpoint and exact oracle checks are in the whole9380-byte qualify-a.tar.xz,
SHA2569ca5b31ecebfc10bf9d7b703e0fb100d8644262e5bee0c1e2402340a27e.
All extracted hashes and exact canonical repack pass. This is correctness
qualification of the replacement native runtime, without a timing claim.
[pcc:unverified]

The first packaging manifest incorrectly included itself and failed its own
checksum. That9384-byte packaging attempt and failed extraction receipt are
retained separately; no numerical call was repeated. The corrected manifest
excludes only itself and retains every original raw file. [pcc:unverified]

## Independent source result and next call

Fresh source-a exits0 with empty stderr and PASS for all declared checks,
including the independent probe and non-CM-stable descending kernel. Whole
archive4260bytes SHA2565566d7cce95a37b6f767424d666738bef4b403c94b90c353839dc960b2bf795e
passes all extracted hashes and canonical repack. This certifies the supplied
source-side checks, not an evaluated target. [pcc:unverified]

`bash main.sh a` is the next frozen command. It pins the successful source/probe
and qualification bytes, then calls the unchanged Rust evaluator on main.txt
under the originally declared900second/12GiB limits. No heavy job may overlap.
Output and diagnostics are preserved regardless of exit. Internal benchmark
lock is retained; this is a capacity/correctness attempt with no admitted native
timing comparison. Complete output triggers independent target and dual checks,
not automatic acceptance of a crossing or80-bit result.
