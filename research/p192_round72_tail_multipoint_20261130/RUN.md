# Local four-arm run record

The frozen matrix completed all eight correctness commands, the native
comparison and the timing command with exit status zero. Fresh-source replay
then matched all eight result files. Five deliberately corrupted copies were
rejected. The full scope/journal checker passed 8,704 records. These outcomes
are preserved in the raw and qualification archives.

Source: `f531d4c60a799f3671647ef37cd618f18655ef24`, published and blob-verified
before calls. Entry point: `run-local.sh`; benchmark record
`20261130T0447Z-p192-round72-tail-multipoint`. Each command used a 120 s deadline,
2 GiB virtual-memory cap and CPU0 isolation. Inputs are deterministic fixed
fixtures or exhaustive tiny curves, without PRNG sampling or invented seeds.
The caller used `tools/benchrec.py run`; Python wrappers recorded metadata
only. Cryptographic work, comparisons, timings, replay and mutations are native.

The four arms are explicit/direct, paired/direct, explicit/FLINT and
paired/FLINT. The comparison found 8,916 equal result pairs and 5,944 equal
same-tail surface fingerprints; 2,158 old primitive ledgers were unchanged.
Each arm retains 398 complete-CM and 398 target-only-CM controls. All complete
CM solver ledgers match their corresponding untransformed ledgers.

![Recorded query costs and CM counts](query-costs.svg)

Timing uses nine rotating/reversing rounds with two replicas and two fixed
targets per normalized batch. F211 CPU ratios for arms 1/2/3 are
1.064828/0.708033/0.716906 (sqrt) and 1.310574/0.694322/0.607389 (cubic).
P192 baseline CPU/wall A/A differences are both 0.0503, above the fixed 0.05
limit; its comparisons are unadmitted and no unchanged repeat was made.
Raw ranges, calibration, setup costs and all samples remain in timing.json.

Host: Xeon Platinum 8573C, Linux 6.18.57, five visible CPUs. Timing was
uncontended by the local wrapper, with 0.03 s other-process CPU. PSI was
unavailable, visibility partial, and no L2 admission claimed. An unrelated
resident Rust build was SIGSTOP paused through measurement/replay and resumed
at 04:53:16.995279016Z. Pause/memory receipts are retained.

Failures retained: initial missing FLINT headers; sparse root-test prerequisites;
an aborted near-memory-limit Rust build; metadata CLI-option/key errors;
P192 A/A rejection; all five intentional mutation rejections. The single-job
root Rust check remains in flight at report preparation. Native diagnostic
and supplementary builds have zero warnings. There is no claimed S3 admission.

The full-CM conversion count is recorded separately (1,590 per arm). The
target-only control's omitted conversion counter is supplied as source-derived
accounting (396 per arm), not rewritten into raw data. Direct-reference
arithmetic is shared; no independent arithmetic replication is claimed.

See [RESULTS.md](RESULTS.md) for interpretation and [README.md](README.md) for
archives, hashes, exact commands and the continuing full-order obligation.
