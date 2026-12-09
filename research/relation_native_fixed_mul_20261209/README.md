# Guarded native multiplication: helper checked, full application unqualified

The default-off `relation-native-fixed-mul` option is implemented at source
`bde7c1d14971a1c74ed0ab848cfb10b6df16e5ca`. Producer contexts pass 97 existing
tests with the option disabled and 101 with it enabled, including 3,145,728
deterministic eligibility/residue checks. Both genuine complete-Root build
attempts crossed the fixed physical-memory cap and were stopped. Full Root,
native, caller and separate entry qualification were therefore **not run**.
No speedup is measured or admitted; the original 15× goal remains open.
[pcc:unverified]

The pure helper returns `Some` only for bounded M31/p53 operands, and `None`
for every unsupported/out-of-range input, including modulus zero. The Root
wrapper retains its original multiplication charge before the new branch and
its original generic fallback. Removing the optional additions restores the
four pre-existing production files byte-for-byte to the strongest qualified
control, `f7d4e5ae90c2afc8ff74fa1f482d6466c7bac9fd`; its evidence and receipt
remain `8ea59704281b5a8fb4657797a8ec86311062ec4b` and
`2c36d3f4182fbef4296327181c233d3dc0ac7a4d`. The new helper does not change
the producer's existing private arithmetic. [pcc:unverified]

## Requirements and actual evidence

| Requirement | Status and evidence |
|---|---|
| Original parameters and controls | Preserved: PLAN.json; both fixed fields, n=3/4/6, seed7 LAST-star, no new selection seeds |
| Maintained Rust helper | Unit checked: raw/unit-{off,on}.stdout, UNIT_SOURCE.sha256, PRODUCTION_DELTA.json |
| Actual baseline native diagnosis | Source/static only: BASELINE_STATIC.json, CALL_PATH.json, raw/baseline-real-native-mulmod.asm |
| Genuine complete Root code | Resource-refused: BUILD_OUTCOME.json and root512-build/BUILD_OUTCOME.json |
| Cold resource remedy | Initial diagnostic passed; post-copy precondition failed, so no cold compiler started |
| Residency diagnosis | Real file test passed; inventory report hit 128 MiB cap; truncated bytes and first 12 complete prefix records retained |
| Native, auditors, 2,344 old literal files, caller/entry gates | Not attempted for this option; complete codegen prerequisite failed |
| Original proof/failure/closed-degree/PQ/scalar gates | Preserved as requirements and historical evidence, no new pass inferred |
| Full application 15×, strongest controls, A/A | Open; no comparative clocks while canonical condition remains pending |
| PR/publication | PR #7567; unsigned evidence only, no qualification by later main union |

All numerical work uses CPU0 and one numerical thread, with zero new cloud
compute. Root AS12 GiB/physical14 GiB/file1 GiB/growth6 GiB/free-floor1 GiB/900s
caps stay fixed. Both build captures match opt0/LTOoff, dependenciesCG16,
Root non-libtest/default features false, Root native-fixed+p53, producer
native-fixed+p53 and checker no features. CG256 and CG512 each leave 48 partial
objects plus metadata, hash-pinned in their separate PARTIAL_CODEGEN records.
Neither is linked or qualifies anything. The monitor observed 15,190,167,552
and 15,315,013,632 bytes respectively against the same 15,032,385,536-byte
physical cap. These are individual refusal samples, not replicated peaks or
application runtime measurements. [pcc:unverified]

## Flow and interpretation

Two producer unit contexts were planned, attempted and completed. Two separate
full Root profiles were attempted and resource-refused. The conditional cold
context was excluded by its own frozen prebuild rule. Subsequent native,
caller, semantic-refusal and six separate entry attempts were planned but not
attempted because the complete-codegen gate failed. Prepared helper scripts
remain prospective. Link-preparation refusal checks are recorded separately
and cannot count as those application checks. No review-run record is known.
[pcc:unverified]

The first read-only own-file cache-advice diagnostic reduced resident memory
from 5,203,263,488 to 3,049,115,648 bytes and met its preregistered condition.
After a fresh dependency copy the second diagnostic reached 3,719,348,224
bytes, above the frozen 3 GiB initial threshold, closing that context without
a compiler launch. The different CG512 partition also failed under the
unchanged physical cap. These outcomes neither prove an arithmetic defect
nor justify another unchanged retry or a higher cap. [pcc:unverified]

Next hypotheses concern reducing repeated owned certification work while
retaining every proof and failure check. They require a new prospective plan,
an actual source-path audit and all full-application qualification gates.
Neither helper arithmetic nor static assembly establishes the original 15×
acceptance criterion. Intrinsic degree/regularity, actual curve P/Q labels,
scalar recovery, optimized/default Root, historical images/profiles and global
qualification remain outside this result. [pcc:unverified]

## Reproduction and custody

Plans, commands, captured compiler argv, source manifests and outcomes stay
loose because they are named gate inputs. New raw logs, full advice records
and the exact truncated residency report are in `generated-evidence.tar.xz`,
indexed by `DATA_INDEX.jsonl.gz` with literal SHA-256, size and mode. They also
remain at their original local paths. Partial compiler objects and caches
remain in their original experiment targets, separately hash-pinned; they
are not reconstructed or linked. [pcc:unverified]

```sh
cd research/relation_native_fixed_mul_20261209
sha256sum -c generated-evidence.tar.xz.sha256
python3 verify-archive.py
tar -xJf generated-evidence.tar.xz
```

`package-evidence.py` deterministically packs existing raw files and verifies
every member against the original bytes and modes. Python only handles
metadata/custody and rendering; experiments and arithmetic tests are Rust.
Full source guards must be checked from the exact executed checkout, not a
later merged tree. Future build/native/caller scripts must not be invoked on
this failed context. No generic Cargo/optimized/global pass is claimed.
[pcc:unverified]

Read [report.pdf](report.pdf) and its [recorded resource graph](resources.svg).
No speed or curve fact changes: the IC scoreboard, progress timeline,
curve diagrams and performance-gains plots are left unchanged. There is no
new benchmark or ecdb-imported fact. Literature is the existing bounded
maintained-source review and HAC §14.3.4/Algorithm14.47 special-modulus
reduction reference; KB unavailable, no novelty claim. Conductor/checkpoint/S3
waived by the user; Git storage is authorized. [pcc:unverified]

A combined formatting check found only long metadata-output macro formatting
in the two frozen diagnostic sources. Its failure and exact diff remain in
raw/final-rustfmt.*; those executed source bytes are preserved. The maintained
production helper passes its separate scoped rustfmt check. The failed check
is not reported as a global formatting pass. [pcc:unverified]
