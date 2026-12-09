The p53 producer reduction is now an explicit, default-off production option.
Enable `p53-fold` in `certified-relations`, or the forwarding Root feature
`relation-p53-fold`. Both producer states and the feature-on complete Root,
native and caller path pass the scoped correctness checks below. No measured
speedup or 15× admission is established. [pcc:unverified]

Production source is `f7d4e5ae90c2afc8ff74fa1f482d6466c7bac9fd`, based on
qualified library `de2965bbe8a6cd934d8998815400f23bafc66565` and immutable
baseline `496897f9464939dc9e6b5d882a8921044bc8d452`. The production delta is
two feature declarations, one gated block in the original generic `mul` branch,
and a separate primitive test module. Removing these additions restores the
old bytes. M31 code, the generic arbitrary-u64 fallback, the existing product
charge, default features and all inherited tests are preserved. Native and
checker acceptance code is unchanged. See
[PRODUCTION_DELTA.json](PRODUCTION_DELTA.json). [pcc:unverified]

The guarded p53 reduction is the previously tested whole-crate prototype from
PR #7563: for p=2^53−111 and a,b≤2^53−1, two bounded folds and one subtraction
replace the runtime general remainder. Other operands retain the old fallback.
This is standard special-form reduction from HAC14.3.4/Algorithm14.47, not a
new mathematical result. The earlier fixed-checker fold variant remains parked;
LLVM already strength-reduced its constant-prime remainder.

Each production producer feature state passes 97 units, including 93 inherited
tests, four new primitive tests and 3,145,728 deterministic actual mul/reference
comparisons. Each also executes 324 complete constructors: frozen old producer,
previous whole-crate prototype and current production across 108 retained
configurations. Complete proof bytes, constructor diagnostics and all three
operation counters agree. All 360 old wire bindings then pass all 13 retained
checker paths: 4,680 complete positive and 32,760 exact-diagnostic negative
replays per state. Basis/Stats fields and frozen native bases agree.
[PRODUCER_off.json](PRODUCER_off.json) and [PRODUCER_on.json](PRODUCER_on.json)
retain every record. Repeated encodings are not independent instances.
[pcc:unverified]

The actual complete Root compiler emits all 256 fresh ELF objects and full
260,999,952-byte metadata. Actual compiler argv confirms opt0/RootCG256/
depsCG16/LTOoff, Root default features false with only `relation-p53-fold`,
producer only `p53-fold`, checker no features, and a non-libtest Root. The
4,625-path source guard and all declared resource checks pass. Ordinary Cargo
still exits 101 when archive packing cannot map CGU187; that failure remains.
The established GNU route links the complete genuine object set, with a
byte-exact metadata interface. It does not convert the ordinary Cargo failure
into a pass. [BUILD_OUTCOME.json](BUILD_OUTCOME.json),
[ARCHIVE_INPUTS.json](ARCHIVE_INPUTS.json), compiler records and
[GNU_COMMANDS_V2.json](GNU_COMMANDS_V2.json) retain the evidence.
[pcc:unverified]

All four real native workers pass their complete old matrices: 36 original
cases, 108 pairgraph pairs, 216 Tree/Heap pairs and 216 Tree/Heap/Lazy triples.
All old mutation/refusal checks and four separately executed frozen full-Tree
auditors remain. All 2,344 old native files and modes match literally:
181/433/865/865 files by lane, including complete proof/basis/Stats/diagnostics.
The four auditors are reused byte-exact qualified images, not newly compiled
or promoted profiles. [NATIVE_LITERAL_CUSTODY.json](NATIVE_LITERAL_CUSTODY.json)
records byte custody; semantic results are from the Rust harnesses/auditors.
[pcc:unverified]

Three source-matched callers and nine caller unit executions pass, as do the
13 current parent/shared-roster tests. Actual qualification completes 1,296
API/native/serialization/transport/proof calls and 1,296 full parent replays,
rejecting 7,776 semantic mutations plus six bare/forged entry attempts. The
extra worker Tree and parent Tree checks are retained. The new source
namespace/pins bind the genuine source checkpoint, while all seven historical
image SHA values and the entire old catalogue remain unchanged. Historical
images/profiles and the old 59-parent-test context are not newly executed or
qualified here. Callers still refuse before real clocks/files when qualification
arguments or forged profile/approval declarations are invalid.
[ENTRY_CORRECTION.json](ENTRY_CORRECTION.json) retains an ordering mistake:
an early uncommitted summary included the six real entry checks before they
ran separately. Their actual Rust-harness results are now retained in
[ENTRY_REFUSALS.json](ENTRY_REFUSALS.json); original summary preimages remain.
[CALLER_QUALIFICATION.json](CALLER_QUALIFICATION.json) and
[ROOT_QUALIFICATION.json](ROOT_QUALIFICATION.json) record scope.
[pcc:unverified]

All records use the original six seed7 LAST-star systems at p=2147483647,
9007199254740881 and n=3,4,6. No new problem-selection seed or cloud compute;
CPU0/thread1 throughout. Producer stages retain AS2GiB/file128MiB/600s. Root
retains AS12GiB/physical14GiB/file1GiB/growth6GiB/free≥1GiB/900s. The cache
copies only literal dependencies with distinct inodes and excludes Root,
checker and producer outputs/fingerprints. No old target writes, Root retry,
source extraction, fingerprint substitution or cap increase. All source/input/
image pre/post guards pass. The known 17-directory direct-dependency link fix
was applied prospectively and every native/caller compile passed first attempt.
Existing library/unused-dependency warnings and all prior failure contexts stay.
[pcc:unverified]

The raw producer/build/native/caller outputs, resource records, paired artifacts,
native outputs, complete caller tree and all 1,080 old input/proof/basis files
are retained in `generated-evidence.tar.xz`, with SHA256 and literal byte/mode
index. Extract using `tar -xJf generated-evidence.tar.xz` and check the index
before reuse. All source, object and executable hashes are separate; genuine
Root objects, metadata, dependencies and frozen images remain in the workspace.
The [one-page report](report.pdf) accompanies the packet.

This qualifies the option's correctness in the stated source/profile contexts.
It does not qualify ordinary Cargo archive packing, a new default Root context,
optimized/historical profiles, the whole Root unit suite, global gates,
independently signed performance, intrinsic solving degree/regularity or actual
ECDLP scalar recovery. Every old control/key/source/failure and complete proof/
failure/closed-degree-space/augmented-PQ/scalar gate remains. No component,
count or code-size ratio substitutes for application speed. Comparative clocks
stay disabled while the canonical condition is pending; no repeated question.
Conductor/checkpoint/S3 waived; user-authorized Git storage uses the documented
`large-file-ok` exception. Unsigned producer evidence. [pcc:unverified]

Original 15× remains active and unachieved. Next inspect the remaining common
native/replay costs against the strongest retained controls.
