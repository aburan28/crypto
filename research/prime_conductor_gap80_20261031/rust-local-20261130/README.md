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

Update 04:49Z: dual-check-a passes all three normalized compositions, exact
chosen prime subgroup/cofactor checks and inverse transfer. The whole archive
passes extracted hashes and exact repack. conductor40-certificate.json is an
additive summary linking the completed main/probe/dual evidence. Prime End
conductors1 and841409508619 establish the40-bit ratio; no80-bit result follows.
Endpoint ECDLP and scalar measurements remain the next empirical task.
[pcc:unverified]

Original80 retry protocol: original80-run.sh source a fresh independent source
validation on the exact original202-bit field/80-bit prime/33 signed points;
the map stage requires its successful output. Then run the qualified
inverse-first evaluator and four-thread primitive bridge with unchanged33
points, scale1, max-window500000000000, block64, batch64,60seconds/12GiB.
This materially changed evaluator justifies a new bounded attempt. Preserve
timeouts and all progress, never infer an evaluated crossing from the source
certificate. Source validation120seconds/512MB PARI stack/12GiB; no heavy job
overlaps either stage. original80-inputs.sha256 freezes the exact inputs.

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

## Main-a outcome and four-thread amendment

Main-a reaches its900second cap, exit124, empty stdout/stderr and no quotient
or image receipt. Raw4060byte archive SHA256f3233cd291b1493c7eba9f778c89494ab1bdd0bbccdb47db009329afbe7c0f6b
passes all extracted hashes and exact canonical repack. Memory samples are
roughly1.7GiB at the larger observations; the process stays active on one CPU.
These are L0 capacity diagnostics, not endpoint timings. [pcc:unverified]

The selected remedy requests four FLINT threads via a tiny primitive-wrapper
variant; all Rust constructor arithmetic, candidate values, three-point input,
window/block/batch,900second cap and12GiB bound remain fixed. First run
`bash launch.sh qualify4 a`, with the complete unchanged18/470/8 matrix. Only
if that passes and its exact summary is checkpointed may
`bash main.sh b threads4` run. Permit one such changed-configuration large
attempt. No four-thread scaling or completion is assumed. No builds/heavy
jobs may overlap it; no native timing advantage is admitted from this test.

The separately built thread-report executable returns4, and all shared-library
relocations resolve. First build used ordinary include directories and failed
on upstream unused-parameter warnings; retained that command/stdout/stderr.
The successful recipe marks external headers as system headers and retains
-Wall/-Wextra/-Werror for this wrapper. No scientific call was involved.
[pcc:unverified]

Sources: [FLINT thread support](https://flintlib.org/doc/thread_support/index.html),
installed2.9.0 flint.h and fmpz_mod_poly.h, and exact upstream
[v2.9 invmod](https://github.com/flintlib/flint/blob/v2.9.0/fmpz_mod_poly/invmod.c)/
[gcdinv](https://github.com/flintlib/flint/blob/v2.9.0/fmpz_mod_poly/gcdinv.c).
The current documentation has an LLM-content notice; installed headers, builds
and the direct getter independently confirm the configuration API here.
The source already uses half-GCD for large inversions through xgcd, so no
quadratic-inverse defect or unimplemented fast-inverse shortcut is asserted.

Four-thread qualify4-a passes the same18/470/8 reference/rejection panel,
exit0 and empty stderr. Its summary bytes equal the original qualification.
The whole raw archive and extraction/repack receipts are retained as
qualify4-a.*; exact success receipt hashes are frozen in
parallel-prerequisites.sha256 before main-b. This establishes correctness on
the panel, not observed parallel scaling. [pcc:unverified]

## Main-b outcome and inverse-first Rust amendment

Main-b also reaches900seconds, exit124, empty stdout/stderr and no quotient or
images. Its whole4396-byte raw archive SHA256fa9587fb927fd6e5305eb6ccc86aac068bc617a63642b51ca725776fd1a9066b
passes all extracted hashes and exact canonical repack. Four threads and CPU
use above one core are observed; no complete-run speedup is established.
[pcc:unverified]

The next implementation change is in Rust Norm::evaluate: try the checked
polynomial inverse first. Its successful result already establishes
coprimality. On failure, compute the GCD to retain the original distinction
between a kernel collision and an unexpected inverse failure. All prime,
point, coverage and output checks remain. Expose actual inverse attempts and
separate GCD checks in norm_backend; these are API-call units, not bit costs.
The native primitive backend and the three-point candidate input stay fixed.

Optional CONDUCTOR_ISOGENY_PROGRESS names a fresh phase JSONL file. Diagnostics
contain phase/rectangle/target indices, no admitted timing measurements, and
are absent by default. An existing file is refused. The norm phase includes
finishing its accumulated jet product; it is not a pure inverse timer.

The new binary is built separately; the old executables and pre-call manifests
remain unchanged. pre-run-inverse.sha256 binds the new source/binary and the
retained independent-reference identities. git-custody.sh's explicit inverse
mode uses that manifest, keeping the original checkpoint gate intact for
historical replays at their original revisions.

Before the next large call, run these stages and checkpoint each complete raw
directory in Git, including failures:

1. `bash inverse-run.sh qualify a`: unchanged copied18/470/8 qualifier against
   the new evaluator and previously qualified four-thread primitive library;
  120seconds/12GiB. Require all old reference/rejection checks.
2. `bash inverse-run.sh control26 a`: actual retained33555419-degree33-point
   input,300seconds/12GiB. Require full mathematical output equality to the
   immutable signed-v2 reference, exact33-image count, one inverse attempt per
   log-norm call and zero separate GCD checks. The Rust comparator is separate;
   prior independent PARI validation supplies reference provenance, not a newly
   executed PARI check. Also require complete phase diagnostics.
3. Only after those pass and their exact hashes are published,
   `bash inverse-run.sh main a`: unchanged40-bit three-point input,
   twist2/window1000000/block1000000/batch64,1800second/12GiB cap, four-thread
   primitive configuration. One attempt under this changed implementation and
   separately declared larger construction budget. Earlier900second runs stay
   censored; heterogeneous budgets cannot establish an implementation speedup. [pcc:unverified]

No build, audit or other heavy job overlaps a large call. Complete output still
requires independent target and dual checks. The original80-bit crossing and
matched endpoint ECDLP remain open. No new PCC ID or causal speed claim follows
from this amendment. [pcc:unverified]

Inverse-first qualify-a passes the complete18/470/8 matrix, exit0 and empty
stderr. The whole raw archive inverse-qualify-a.tar.xz and all extraction/repack
receipts are preserved. Its exact summary/exit hashes in
inverse-qualification.sha256 are mandatory for the next26-bit regression.
No complete larger crossing or runtime advantage is inferred. [pcc:unverified]

Inverse-control26-a completes and its separate comparator passes: all33 images
and the quotient equal the retained independently checked reference, with34
inverse attempts and0 separate GCD checks. The earlier implementation performs
a separate GCD before each norm query; no wall-time ratio is inferred here.
The whole raw archive, full progress, counter summary and extraction/repack
receipts are preserved as inverse-control26-a.*. These are new regression data
for the retained26-bit crossing, not a new larger crossing. [pcc:unverified]

Successful control result/exit/comparison/progress hashes are now frozen in
inverse-prerequisites.sha256. The next actual command is
`bash inverse-run.sh main a`, with the predeclared1800second/12GiB construction
budget, three frozen40-bit input points and four-thread primitive configuration.
Output and last completed phase remain evidence even if construction is capped.

## Complete40-bit main output; independent checks pending

Inverse-main-a completes with exit0, empty stderr, three finite point images
and exact coverage420704754309 kernel pairs. Output coefficient pair is
[1896780906403926781868166,1728119272763427117157599] over the original82-bit
field. Four norm inverse attempts and0 separate GCD checks are recorded.
The phase trace reaches map-complete; boundaries03:32:27Z–03:48:08Z span941
seconds including stage checks/native evaluation/output, an L0 construction
diagnostic. No solver runtime or speed ratio follows. Whole raw archive and
canonical extraction/repack receipts are preserved as inverse-main-a.*.
[pcc:unverified]

Publish the complete output before running `bash verify-main.sh a`, which
serializes through the unchanged Rust helper and independently checks source/
target counts, chosen q-order, three scalar-image identities and the End-order
conductor inference. Construction output alone is not yet that independent
certificate. All original80-bit and matched-ECDLP obligations remain open.

Prepared next stages are code only and have not run. `endpoint-run.sh` supports
probe-map, probe-check, dual-map and dual-check, with label a. Before probe-map,
freeze main-verified.sha256 containing the successful main check, full audit
vector, source certificate/probe input and constructed result. Before dual-map,
freeze dual-prerequisites.sha256 containing the successful probe audit, exact
ell-order kernel certificate and generated three-point dual input. Gate refuses
missing prerequisites. Each native map gets1800seconds/12GiB; independent PARI
checks get120seconds/512MB stack/12GiB. Checkpoint every complete raw stage
before the next. No unrelated build/audit/heavy work overlaps a native call. [pcc:unverified]

Probe uses the independently selected auxiliary R, same kernel and twist1;
check its actual quotient equals the main target untwisted by2 and its image
has exact ell-order. The checker then creates the dual input from that image
and all three actual main images. Dual uses twist2. Check normalized double
quotient coefficients ell^4*a,ell^6*b and each normalized composition [ell]P,
then inverse transfer modulo the separately chosen32-bit q. Retain the ambient
cofactor N/q; do not substitute N=q as in the old26-bit case.

Independent verify-main-a exits0 with empty stderr and PASS: fresh endpoint
counts, all three point/scalar identities and exact chosen prime q-order;
ordinary Dpi=-19*ell^2, maximal source and nonmaximal target establish End
conductors1 and841409508619 by ordinary-order theory. This is a40-bit prime
ratio and exceeds the retained26-bit example; it is not the80-bit goal or a
formal proof. The complete raw verifier archive and extraction/repack receipts
are preserved. Probe/dual and matched endpoint runtimes remain open.
[pcc:unverified]

Successful main-check outputs, audit vector, actual constructed result and
independent source certificate/probe input are frozen in main-verified.sha256.
Next: `bash endpoint-run.sh probe-map a`. Publish its complete output before
`bash endpoint-run.sh probe-check a`; no independent audit overlaps that map. [pcc:unverified]

Probe-map-a completes, exit0, empty stderr and finite image of the independently
selected auxiliary point. Boundaries03:52:53Z–04:00:30Z span457seconds, an L0
construction diagnostic. Whole probe-map-a archive and extraction/repack
receipts are retained; the independent probe check remains the next step.
No ECDLP runtime or speed ratio is inferred. [pcc:unverified]

Probe-check-a passes, exit0 and empty stderr: exact auxiliary quotient under
the same twist, fresh auxiliary point count, exact independently selected
probe input and nonzero ell-order image. It constructs the dual input from
that checked image and all three actual main images. Whole raw archive and
extraction/repack receipts are preserved; dual-prerequisites.sha256 freezes
the successful check, kernel certificate and generated input before dual-map-a.
No dual composition has yet been evaluated. [pcc:unverified]

Dual-map-a completes, exit0 and empty stderr, all three actual main-image inputs
and three finite dual outputs. Boundaries04:09:35Z–04:25:07Z span932seconds,
an L0 constructor diagnostic only. Whole raw archive and extraction/repack
receipts are preserved as dual-map-a.*. Normalized compositions and inverse
transfer remain pending until `bash endpoint-run.sh dual-check a` passes.
[pcc:unverified]

Original80-source-a independently passes: fresh source cardinality, ordinary
maximal CM source, exact80-bit-prime kernel, all33 nonzero chosen subgroup
points, and non-CM-stable kernel using a Weil-pairing witness. This supports
the descending candidate; the explicit80-bit quotient/images still require
the map stage. Raw source archive/extraction/exact repack retained.
[pcc:unverified]

Original80-map-a reaches the declared60second cap (exit124) during kernel
rectangle processing; no quotient/result file was produced. The complete
progress stream and raw output are preserved with extraction/exact repack.
Original80-bit evaluated crossing remains open. This cap supplies no proof
that a larger construction is impossible. [pcc:unverified]

Focused endpoint protocol (rust-bench-20261130): release Rust1.100, locked
Cargo dependencies, unchanged production Mont4/group law, negation rho and
cold BSGS selected by AST without changing function bodies. Build source
snapshots are retained. The disabled primality-only telemetry hook is a
facade; input validation is outside solver timing and PARI certifies inputs.
The added IC arm is classical random-x/cofactor-projected factor-base signed
two-sum relations and incremental modular Gaussian elimination, not a Semaev
oracle or a new asymptotic result. Cold setup/search/verification and misses
are included; sampler square roots have explicit semantic counters, no
bit-operation price or universal complete-cost claim.

Before benchmarking require all40 nonzero targets on p223,r41 to recover with
all3 methods, plus160 scalar outputs, and independent PARI replay of recoveries,
relations and ranks. Main fixture has32 distinct seeded public scalars with
answers stored separately from coordinate-only solver inputs, same targets
across maximal/nonmaximal endpoints and a u=2 source isomorphism control.
One warmup and6 measured rounds, rotating model order, same solver seeds,
A/A two identical calls per method/round with all nonclock outputs equal.
Seven scalar values1,2,3,17,65537,1073741823,r-1, each batch64 repeats.
IC B32,10000 trials, all exhausted attempts retained. Qualifier B8,10000 trials.
Main3600seconds/12GiB, qualifier300seconds, replay300seconds/512MB PARI stack.
Run serially with production benchmark lock/preflight and placement attempt;
record before/after conditions. All wall values remain L0 unadmitted because
PMU/frequency/IPC controls are not established. Analyze main measured rounds
separately from warmup/A/A. No conductor-causal or high-fidelity wall conclusion.
Known-scalar fixture preparation is excluded and supplies no online unknown-
target isogeny-transfer measurement. All actual map setup diagnostics remain
separate. Larger fields/additional endpoint pairs remain future work.
[pcc:unverified]

Completed endpoint-bench-a:32 fixed distinct targets on maximal E, actual
nonmaximal C and a source coordinate-isomorphism control, one warmup and6
measured rounds. All6762 raw rows retained;1372 recovered scalars (repeated
queries, including warmup/A-A),4704 scalar-batch outputs and686 IC calls pass
independent PARI replay,6181 checks. Scalar batches execute301056 total
multiplications. All measured rho/BSGS calls recover; bounded IC exhausts
its10000-trial cap on the32-bit subgroup, while all40 finite-control targets
solve with each method. Counts match across models for scalar arithmetic.
Whole endpoint-bench-a.tar.xz is215348bytes and passes extraction/exact repack.
This is owner-authorized Git custody; no local S3 upload is asserted.
[pcc:unverified]

[Native statistical summary and full identities](../reports/run-20261130T0457Z/RESULTS.md)
and [inspected PDF](../reports/run-20261130T0457Z/report.pdf) distinguish measured
rounds from warmup/A-A, native counters from unpriced work and L0 clocks from
admitted comparisons. Main E/C rho medians109.988/108.357ms and BSGS175.526/
178.842ms are diagnostic only. PSI is unavailable and PMU/frequency/IPC admission
is unestablished. The bench record closes invalid for wall admission; native
execution/replay pass. The companion crossing certificate predates this panel;
its pending-ECDLP flag is historical. Current panel completion is recorded in
completed.json and the native analysis summary beside the report. Original80-bit
crossing, additional-field panels and high-fidelity wall measurements stay open.
[pcc:unverified]
