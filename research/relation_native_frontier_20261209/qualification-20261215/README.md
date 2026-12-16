# Ordered frontier: complete native and caller correctness checks

The explicit ordered-frontier option passes the complete retained native
matrices and 1,296 actual application calls, with full worker and parent proof
replays, 7,776 semantic refusals and six separately executed entry refusals.
All 2,344 prior native files match in paths, bytes and modes. These are
correctness results; no application speed has been measured. [pcc:unverified]

The mathematical source is `3d58bd7d64a2f8a0e45d80184556806ae0502a25`,
executed at checkpoint `d65e418bfa355e53551a0edcffa3d4ce363e2c07`.
The immutable original baseline is `496897f9464939dc9e6b5d882a8921044bc8d452`;
the strongest qualified correctness control remains
`f7d4e5ae90c2afc8ff74fa1f482d6466c7bac9fd`.
The externally merged PR #7569 contained the same six production blobs and
only the earlier unit evidence. This continuation supplies new execution
evidence without importing newer main code into the executed checkout.
[SOURCE_CHECKPOINT.json](SOURCE_CHECKPOINT.json) and
[QUALIFICATION.json](QUALIFICATION.json) bind the scope. [pcc:unverified]

## What changed and what ran

Root's default-off `relation-native-ordered-frontier` feature replaces repeated
leading-key scans with an ordered container, using Root's original Grevlex
comparator. Arithmetic, first-divisor selection, zero entries, counters and
all cap/overflow/deadline checks remain. Unsupported contexts retain Tree.
The feature forwards `native-ordered-frontier` and `p53-fold` to the producer;
native-fixed arithmetic stays off. See the
[container](../../../crates/certified-relations/src/native_frontier.rs),
[Root adapter](../../../src/cryptanalysis/f4_fp/reuse/ordered_frontier.rs),
[source delta](../PRODUCTION_DELTA.json) and original [plan](../PLAN.json).

The fixed workload remains p=2147483647 and 9007199254740881, n=3,4,6,
seed7 LAST-star, CPU0 and one numerical thread. No new instance, capacity,
selection seed or raised cap was used. Conductor/checkpoint/S3 were waived
by the user. Git evidence storage uses the PR's `large-file-ok` exception.

| Check | Actual result | Evidence |
| --- | --- | --- |
| Complete Root and four harness metadata-only check | Exit 0; metadata only | [Validation](../metadata-check/VALIDATION.json) |
| New full Root codegen | 256 fresh ELF objects; 261,081,058-byte metadata | [Object catalogue](ARCHIVE_INPUTS.json) |
| Ordinary Cargo archive | Exit 101: CGU162 mapping ENOMEM | [Outcome](full-codegen/BUILD_OUTCOME.json) |
| Four complete-object GNU native builds | All exit 0 | [Commands](GNU_COMMANDS_V2.json), raw logs |
| Native matrices | 36 original; 108 pairgraph pairs; 216 Tree/Heap pairs; 216 Tree/Heap/Lazy triples | Four native stdout logs and audit JSONs |
| Independent frozen Tree auditors | Four exit 0 | [Original](original-AUDIT.json), [pairgraph](pairgraph-AUDIT.json), [Heap](heap-AUDIT.json), [Lazy](lazy-AUDIT.json) |
| Prior native file custody | 2,344 exact path/byte/mode matches | [Custody](NATIVE_LITERAL_CUSTODY.json) |
| Parent and caller units | 13 parent; 9 caller tests pass | Raw `parent-unit-v4` and `caller-*-unit-run` logs |
| Full transport/API/proof calls | 1,296 complete; 1,296 parent replays; 7,776 semantic mutations rejected | Archived caller `summary.json` and stdout |
| Real bare/forged entry attempts | Six specific refusals; empty stdout; no output files | [Entry results](ENTRY_REFUSALS.json) |

All source, fixed-input and executable pre/post guards pass. The separately
frozen caller images preserve the entire catalogue and all seven historical
image hashes. Historical images/profiles are not newly executed or qualified.
The worker Tree and additional parent Tree checks remain. The parent records
post-call structural identities only; those counts are not runtime or cost
ratios. The four reused Tree auditors are separate Rust replay executables,
not independently hosted or signed validation. [pcc:unverified]

## Resource context and retained failures

The December9 failed prebuild gate remains false. The managed environment
restarted before this continuation; actual initial resident memory was much
lower. No prior boot ID was retained, so no comparison of kernel boot IDs is
claimed. A distinct preregistered admission reverified all 2,312 dependency
files (990,184,632 bytes), with distinct inodes and no Root/checker/producer
artifacts. Read-only cache advice reduced resident bytes from 3,723,558,912
to 1,112,006,656 with zero errors; the unchanged reduction and maximum-memory
conditions passed. [Admission](full-codegen/PREBUILD_GATE.json) and
[cache reverification](full-codegen/STAGED_CACHE_REVERIFIED.json) retain the
literal evidence. This does not retroactively pass the old context.

Root retains AS12GiB/physical14GiB/file1GiB/growth6GiB/free1GiB/900s,
CG256/depsCG16/opt0/LTOoff/non-libtest/default-features=false. All actual
Root, checker and producer compiler captures match. Ordinary Cargo failed
only at archive packing, after all fresh objects and full metadata existed.
The established GNU route links the complete object set with a byte-exact
metadata interface; there is no partial-object splice, source extraction,
fingerprint spoof, cap increase or Root retry. This is not an ordinary Cargo
pass or an optimized/default/global qualification. [pcc:unverified]

The frozen native runner retained an old dynamic output prefix. Its
`test ! -e` checks prove the four output directories were freshly created;
their records come from the new frozen frontier images. The first custody
precheck refused the absent expected prefix before byte comparison. The
[explicit mapping correction](NATIVE_OUTPUT_PATH_CORRECTION.json) then
permitted all literal comparisons. The runner and outputs were not rewritten
or numerically rerun to hide the path error. [pcc:unverified]

Parent v1 failed on dependency depth; v2 failed on a shared include; v3
failed on a transitive historical include. A failed source-freeze step
incorrectly allowed the v2 build to proceed: that ordering error is retained,
and no preguard is claimed for it. V4 uses exact pinned transitive include
blobs, passes all 4,744 source guards, and builds/tests successfully.
[Include closure](PARENT_INCLUDE_CLOSURE.json), versioned adapters and all
stderr/exit records remain. The prospective Python caller-build helper was
not run; the new shell orchestrator compiled and ran the caller binaries.
Existing warnings, old fixed-multiply CG256/CG512 refusals, failed advice,
unsupported CoW and earlier packaging corrections remain historical evidence.

## Requested objective and remaining experiment

| Requirement | Status |
| --- | --- |
| Integrate the ordered certification frontier into genuine Rust Root | Verified in the stated feature/profile/workload |
| Preserve all original arms, proofs, failures and strongest controls | Verified in the executed native/caller scope |
| Trace relation effects on degree and regularity | Prior degree-space traces retained; this change does not reduce degree |
| Use geometric P/Q labels to recover an actual logarithm | Open; old scalar37 abstract fixtures are not actual curve labels |
| Establish 15× full application-call speedup | Open; zero comparative timing observations |

The prior closed-degree-space results retain all 4/6/10 cubics at D=2/3/4
in both fields. Ordered storage supplies no new intrinsic-degree, regularity
or relation-pruning result. A comparator callback diagnostic in the original
unit report is not a complete reducer or application cost measurement.

The next performance experiment must retain the strongest matched controls,
all six systems, adjacent A/A controls, the full agreed application boundary
and all proof/failure/degree/PQ/scalar obligations. Freeze the comparison
protocol before collecting performance observations. A fresh access check
found the canonical skill still VLT1 encrypted, despite the repository being
reachable; see [access recheck](CANONICAL_ACCESS_RECHECK.json). No approval is
inferred from repository visibility, and the existing protocol question is
not repeated. Original 15× remains active and unachieved.

## Evidence and reproducibility

`generated-evidence.tar.xz` contains the complete new raw logs/resource
records, new native outputs, complete caller tree and fixed reference inputs.
`ARCHIVE_GENERATED.json` indexes every original path, archive member,
SHA-256, size and mode, all read back after packing. Check the adjacent
checksum, extract with `tar -xJf generated-evidence.tar.xz`, then verify the
index before reuse. The separately published `pre-codegen-evidence.tar.xz`
and the original unit archive are unchanged. Source plans, guards, compiler
argv, object/image hashes, corrections and result bindings stay loose because
verification refers to those exact paths. Machine artifacts remain separately
hash-pinned in the workspace, not embedded in the raw archive.

The [visual report](reports/run-20261215/report.pdf) and its editable source
show execution scope, not speed. No performance benchmark or leaderboard row
is added: no new speed, scalar or intrinsic-degree observation exists.
The scoreboard, IC progress timeline and study-local historical figures
therefore retain their old values. [pcc:unverified]

Sources reviewed: the original plan/source delta; the actual Root comparator
and reducer; the pinned producer, independent checker, parent roster and
supervisor; the strongest-control [report](../../relation_p53_production_20261209/README.md);
and earlier ordered-container unit results. HAC §14.3.4/Algorithm14.47
supplies the existing special-form arithmetic background, not a new claim
here. Shared research-KB tools were unavailable; these primary records were
the bounded fallback. No novelty claim or new PCC ID is made.

Run report: Codex; model/version/effort unavailable. Inherited session
`6af6748e-da88-8191-927f-52496460701c` and runhash
`rh1-6e6ad1b2c428bb21` are provenance only. Unsigned producer evidence.
