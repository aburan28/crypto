Lazy Heap replay reduces modular reductions in identity accumulation from
731,280 to 156,240 across the fixed 360 proof records. All 731,280 coefficient
products are still computed. The 87,720 groups that cancel to zero are included
in the reduction count. Heap entries grow from 48 to 64 bytes. These are actual
structural counts from the instrumented checker, with no runtime ratio or
frozen cost-model credit. [pcc:unverified]

The candidate accumulates raw coefficient products in u128 while merging equal
monomials, then reduces once per group. Both supported primes are below 2^53;
the unchanged local identity budget allows at most 1,000,000 products, so a raw
sum is below 2^126. Checked addition remains a defensive guard. Coefficients,
products, standardness checks, work charges and proof obligations are retained.
This changes neither the input polynomials nor a degree/regularity invariant.

[PLAN.json](PLAN.json) predates implementation and execution.
[OUTCOME.json](OUTCOME.json) records 1,800 complete positive replays: production
Tree/Heap, copied Tree/Heap and copied lazy Heap on each of 360 records. Basis,
every Stats field and the previously qualified native basis match. Seven
mutations per record yield 2,520 cases and 12,600 refusals with identical
diagnostics across all five paths. Source and input guards pass before/after.
All records are repeated encodings/kernel paths of six seed7 LAST-star systems,
at p=2147483647,9007199254740881 and n=3,4,6. [pcc:unverified]

The current candidate is `candidate-v2/`; `v2/Cargo.toml` builds the probe using
that candidate. [CODE_PRESERVATION.json](CODE_PRESERVATION.json) binds byte-exact
original Tree/Heap accumulation and complete verify/wire bodies. The complete
lazy verifier differs only in its name/signature and arithmetic type. The
original copied candidate remains frozen; its non-test implementation is
byte-exact with candidate-v2. Qualified production
`496897f9464939dc9e6b5d882a8921044bc8d452` is unedited.

Twenty inherited unit tests and four new tests pass. New tests cover wide raw
products/cancellation and actual zero-group counts on both fields, the local
product limit before accumulation, global/cofactor limits and refusal ordering,
byte caps and unsupported fields. This is complete checker qualification on
the stated corpus, not a new producer/native/application execution. Old native
and separate-auditor evidence remains at its original source scope.

Failures are retained. The initial offline run stopped before compilation
because serde_json1.0.154 was missing; `cargo fetch --locked` fetched that exact
version without lock changes. V2units passed23/24: the new budget test generated
4,096 distinct terms instead of5,000 and stayed below the limit. A versioned
test-only correction uses five base8digits and asserts the intended cardinality.
Original source, logs and manifests remain; no algorithm or gate was relaxed.
[RUN_CORRECTION.json](RUN_CORRECTION.json) and
[TEST_CORRECTION.json](TEST_CORRECTION.json) describe both corrections.

Sources checked: production `packed::combination_heap`, the prior heap replay
README/OUTCOME/driver, production native manifests and pruningV2 outcome.
The old 144-record trace counts 292,512 products and 27,408 final nonzero map
entries; it did not count cancelling groups. Closed-space pruning retained all
4/6/10 original cubics, so it supplied no subset shortcut. KB unavailable: MCP
absent and repository wrapper reports missing executable. Official
[Rust u128 documentation](https://doc.rust-lang.org/std/primitive.u128.html) is
captured under raw. External delayed-reduction literature was not exhaustively
surveyed; this uses standard deferred modular arithmetic and makes no novelty
claim.

Run from repository root after restoring `inputs-raw.tar.xz` with
`tar -xJf inputs-raw.tar.xz` in this directory. Verify its SHA256 sidecar and
`SOURCE_V3.sha256`/`INPUTS.sha256`, then inspect the versioned run scripts before
using a fresh output directory. Recorded `run-v3.sh` deliberately refuses an
existing unit exit file. It pins CPU0, one numerical thread, opt0, LTOoff,
jobs1, AS2GiB/file128MiB/600s per stage, locked/offline dependencies and zero new
cloud compute. Unit lock uses inherited serde_json1.0.154; probe/control lock
uses inherited1.0.151. Both registry entry sets are unchanged.

[report.pdf](report.pdf) and [modular-reductions.svg](modular-reductions.svg)
show the recorded scope. All full-call controls, arm keys, source evidence and
proof/failure/closed-degree-space/augmented-PQ/scalar gates remain. No comparative
clocks, new selection seeds, root build, optimized profile, whole-suite/global
benchmark pass or original15× qualification. The canonical condition remains
pending; Conductor/checkpoint/S3 are waived. Evidence is unsigned producer
evidence, without independent-host execution or signature.

Next: qualify a full production integration and matched callers, including
every inherited native/mutation/separate-auditor/byte gate. Treat the larger
heap entries and instrument overhead as unresolved costs. Original15× still
requires authorized repeated full-boundary comparisons against the strongest
matched controls on all six fixed systems, with A/A and every gate. Existing
performance graphs are unchanged because no performance measurement was made.
