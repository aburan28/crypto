# Local Rust timing protocol for tensor loop order

This protocol is frozen before any admitted wall-clock run. It compares the
same-crate baseline and reordered tensor contractions from the instruction
screen, on its fixed 20-system S4 panel. The panel has already been inspected
for instruction counts, so timing it is not a fresh holdout. Results apply
only to this binary, panel and host class; neither full-query behavior nor
other grid sizes are implied. The two functions are sibling modules but may
still differ in code generation or placement. Their shared prebuilt helper
library is hash-pinned; its complete source revision was not independently
pinned. A clean source build and separate review remain necessary.

Run baseline A/A, then paired baseline/candidate, then baseline A/A again.
Each process compares complete basis outputs. Trial 0 is warmup; trials 1–9
are paired and alternate order. The Rust analyzer's `--axis` mode verifies
fixture, reference and binary pins, isolation records, seed and basis digests,
and all sample rows. For each system it reports each arm's median and minimum,
the median paired candidate/baseline ratio, and the minimum and maximum of the
18 individual A/A ratios. A paired median inside that observed range is
inconclusive. This descriptive range is not a confidence interval and does
not establish statistical significance outside it. Do not aggregate different
fields or widths into a general claim.

The required fixture SHA-256 is
`f524523846a82d694c4f9b743924353fc869b8fc48f9531eb4a198f4e13c48ff`,
the reference `verify.csv` SHA-256 is
`dbcb7f43adf6252045f0766ce20dc97e4f3f6395ec1061278fbdfbbeb1fa885e`,
and the benchmark binary SHA-256 is
`97b3fdd5817b69db9e7022f5ff887c48cddf76cc03fc626fb8545b93e1b39387`.
The reference is in the instruction-screen evidence PR #7223; use it only
once that evidence is available on the checked-out revision. A changed binary
or inputs require a new protocol and analysis profile.

Build and test the analyzer before beginning. Create a fresh benchmark record
and a unique run directory. `RECORD` below must be set to the exact path printed
by `benchrec.py init`. Preserve a failed or contended attempt as an invalid
record and start a separate record for a later attempt; do not retry inside or
append to this run. The CPU pair is fixed to this local machine's SMT siblings.
No build, test, or unrelated work should overlap an admitted timed command.

```sh
cargo build --release --example split_domain_timing_analysis
cargo test --release --example split_domain_timing_analysis

BIN=/home/adamburan/runs/summation-groebner-20261207/rust-loop/axis-bench
FIXTURE=research/summation_split_axis_20261207/fixtures.tsv
REFERENCE=research/summation_split_axis_20261207/reports/run-20261207T2305Z/verify.csv
RUN_DIR=research/summation_split_axis_timing_20261207/reports/REPLACE_WITH_UNIQUE_RUN_ID
mkdir -p "$RUN_DIR"
BENCHREC_ISOLATION=local-isolated python3 tools/benchrec.py init --slug split-domain-axis-wall --problem kernel:split-domain-s4-axis-wall
# Set RECORD to the exact newly created record path before continuing.
RECORD=benchmarks/records/REPLACE_WITH_NEW_RECORD.json

set -euo pipefail
sha256sum "$BIN" | cut -d ' ' -f 1 > "$RUN_DIR/binary-before.sha256"
test "$(cat "$RUN_DIR/binary-before.sha256")" = 97b3fdd5817b69db9e7022f5ff887c48cddf76cc03fc626fb8545b93e1b39387

python3 tools/benchrec.py run "$RECORD" -- python3 tools/isolated_bench.py run --cpus 20,52 --settle 3 --max-other-cpu 0.1 --max-psi 5 --out "$RUN_DIR/before.isolation.jsonl" --label before -- env RAYON_NUM_THREADS=1 "$BIN" --aa "$FIXTURE" > "$RUN_DIR/before.csv" 2> "$RUN_DIR/before.log"
python3 tools/benchrec.py run "$RECORD" -- python3 tools/isolated_bench.py run --cpus 20,52 --settle 3 --max-other-cpu 0.1 --max-psi 5 --out "$RUN_DIR/ab.isolation.jsonl" --label ab -- env RAYON_NUM_THREADS=1 "$BIN" 9 "$FIXTURE" > "$RUN_DIR/ab.csv" 2> "$RUN_DIR/ab.log"
python3 tools/benchrec.py run "$RECORD" -- python3 tools/isolated_bench.py run --cpus 20,52 --settle 3 --max-other-cpu 0.1 --max-psi 5 --out "$RUN_DIR/after.isolation.jsonl" --label after -- env RAYON_NUM_THREADS=1 "$BIN" --aa "$FIXTURE" > "$RUN_DIR/after.csv" 2> "$RUN_DIR/after.log"

sha256sum "$BIN" | cut -d ' ' -f 1 > "$RUN_DIR/binary-after.sha256"
target/release/examples/split_domain_timing_analysis --axis "$FIXTURE" "$REFERENCE" "$RUN_DIR" > "$RUN_DIR/analysis.csv"
```

Record each command, raw file, input and binary hash in the benchmark record,
then close it under the repository's reporting and validation rules. The
analyzer rejects failed, contended or malformed evidence; it is a
producer-written calculation, not an independent signed replay. Synthetic test
fixtures and isolation records exercise its validation but are not measured
results.
