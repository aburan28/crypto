# Post-hoc Rust tensor-loop instruction counts by case

This diagnostic splits the 20 inputs from the earlier tensor loop-order
screen and profiles each separately. The aggregate outcome and inputs were
already inspected, so these are post-hoc observations, not a new holdout.
The purpose is to see whether an aggregate hides a contrary result in any
field/width cell. One input per cell cannot characterize a workload
distribution.

For each original fixture, in its original order, the Rust orchestrator
writes a single-line TSV and runs the identical release binary under
Callgrind 3.26.0 for the baseline, candidate and baseline repeat. Each process
checks complete output equality, runs one precheck and ten calls per arm, and
emits per-call basis digests. The orchestrator requires the original fixture,
reference and binary hashes, the original per-case point count and basis
digest, every trial and arm, the expected Callgrind event and function, and
identical baseline A/A counts. It retains each input, profile, CSV and log.
Any missing data, mismatch or failed process invalidates the run.

The fixture SHA-256 is
`f524523846a82d694c4f9b743924353fc869b8fc48f9531eb4a198f4e13c48ff`,
the original reference SHA-256 is
`dbcb7f43adf6252045f0766ce20dc97e4f3f6395ec1061278fbdfbbeb1fa885e`,
and the benchmark binary SHA-256 is
`97b3fdd5817b69db9e7022f5ff887c48cddf76cc03fc626fb8545b93e1b39387`.
The orchestrator source SHA-256 is
`d925d1dacc1cb2d442018f0c0bec6748c791dfad2459eb067ab125ee0928bd86`,
and the initial orchestrator binary SHA-256 is
`d20b0b1f3190609be1db3ae9e88a68fa79fb8041055fb068ec1b586d50d2571a`.
The benchmark binary links a hash-pinned prebuilt helper library whose complete source
revision was not independently pinned. A clean source build and separate
review remain necessary.

The function-inclusive instruction counts exclude input creation and the
rest of any solve. Separate processes can change allocation history, so sums
of the case profiles need not equal the prior single-process aggregate.
Instruction counts are not wall-time results; clock fields from a contended
host must not be used for timing comparisons. No claim follows about larger
grids or different hardware.

The orchestrator takes six arguments: fixture TSV, original `verify.csv`,
absolute benchmark binary path, Valgrind executable, `VALGRIND_LIB` directory,
and a run directory. It creates a new `cases/` directory there. Run it under
the repository benchmark recorder, preserve every raw file and all failures,
and publish the record, report and graph with the result. It does not replace
an independent signed replay.
