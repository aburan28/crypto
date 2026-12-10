The full production library failed to compile in the declared mixed optimized
profile. Cargo exits 101; rustc aborts after allocations of 10,304 and 176 bytes
failed. No root object files or complete root metadata were produced. This is a
build-feasibility result, with no runtime or speed qualification. [pcc:unverified]

Immutable production source is `496897f9464939dc9e6b5d882a8921044bc8d452`.
[PLAN.json](PLAN.json) fixes root opt3/CG1024, both algebra crates opt3, other
dependencies opt0, LTO off and one job. CPU0, one numerical thread and zero new
cloud compute apply. This mixed profile is distinct from an all-dependency
optimized or canonical seven-worker performance profile.

[OUTCOME.json](OUTCOME.json), [BUILD_OUTCOME_V2.json](BUILD_OUTCOME_V2.json),
[COMPILER-root.json](COMPILER-root.json) and the complete [stderr](raw/v2-build.stderr)
record the actual failure. AS10GiB, physical stop14GiB, file1GiB, target1.5GiB,
free-space floor1GiB and command900s stayed fixed. The supervisor did not refuse;
the sampled and final resource checks passed. Discrete samples do not establish
continuous peaks or the precise compiler phase responsible for allocation
failure. No alternate archive, worker or runtime proof was qualified.

The initial command was refused before compilation: Cargo cannot specify
features for a package outside the harness workspace. Its command, exit101 and
logs remain. [SETUP_CORRECTION.json](SETUP_CORRECTION.json) switches to the known
harness `test --tests --no-run` route, with root as a non-test dependency and
default features disabled. No tests ran. There was one genuine CG1024 compiler
attempt, with no retry or cap increase. The v2 command JSON's source_manifest
field still says SOURCE.sha256; actual pre/post guards in build-v2.py execute
SOURCE_V2.sha256. Both immutable records are retained.

Source guards passed before and after both commands. The dependency cache was
copied to a separate target without root outputs or shared mutable inodes;
[CACHE_COPY.json](CACHE_COPY.json) records the check. An early inspection saw a 4,096-byte metadata temporary; it was absent from
the later saved artifact inventory. Only the dependency file was copied.
[ARTIFACT_CORRECTION.json](ARTIFACT_CORRECTION.json) records this distinction;
no library or complete metadata is available. Unchanged native test sources
are included for provenance, not reported as executed or passed.

Sources checked: the five old plans and final outcome in
`research/relation_optimized_build_20261127/`, summarized with hashes in
[PRIOR_CONTEXTS.json](PRIOR_CONTEXTS.json). They used root CG16/256, another
source revision, all dependencies optimized and a tmpfs target. Their failures
remain separate; this result does not establish that every optimized context
will fail. KB unavailable in this runtime; prior-work review used those exact
repository records. No novelty claim is made.

[report.pdf](report.pdf) and [build-path.svg](build-path.svg) show the recorded
build path. Existing performance graphs are unchanged because no performance
observation was collected. All previous controls, source/evidence, failures,
fixed six seed7 LAST-star systems, and proof/failure/closed-degree-space/
augmented-PQ/scalar gates remain. Original15× stays active; canonical timing
condition remains pending, with no repeated question or comparative clocks.
Conductor/checkpoint/S3 are waived. Evidence is unsigned producer evidence.

Next: retain this failure without another same-context build. Review existing
algorithmic cost evidence before selecting a new discriminating no-clock test.
Any 15× qualification still requires authorized repeated full application-call
comparisons against the strongest matched controls on all six systems, with
A/A and every gate retained.
