# Frozen local timing protocol for the Rust split-domain panel

This protocol is prepared before an admitted wall-clock run. It uses the
20-case confirmation fixture and the already-built release benchmark binary
from the instruction-count study. The fixture has already been inspected for
instruction counts, so a timing replay is not a fresh holdout. A result is
limited to this fixed panel, binary, compilation arrangement, and host class.
The frozen baseline is compiled in the example crate and the candidate in the
library crate; inlining and placement can affect their comparison.

Use one baseline-against-baseline run, one baseline-against-candidate run,
then one more baseline-against-baseline run. Each command checks full basis
equality on every call and emits trial 0 as warmup plus nine paired trials.
The Rust analyzer drops warmups, checks every seed, output digest and sample,
and reports for each case the per-arm median and minimum, the median paired
candidate/baseline ratio, and the minimum and maximum of the 18 observed A/A
ratios from both controls. A paired median within that observed A/A range is
inconclusive. The range is a descriptive control, not a confidence interval or
a guarantee that a difference outside it is statistically significant. Do not
average across different fields or domain widths to imply a general speedup.

The analyzer refuses missing or changed inputs, the reference digest list or
binary; missing, failed or contended isolation records; unexpected commands or
sample labels; different CPU reservations or host metadata; an unmovable user
thread on the reserved cores; and load or PSI beyond the limits below. It
rechecks the numeric load limits rather than relying only on the recorded
`contended` flag. Its output is a calculation over producer-supplied evidence,
not a signed replay or independent review. Keep the raw data and obtain the
repository's required review before citing a result.

The pinned fixture SHA-256 is
`b2a3266f5fd866ae0a6e1452f7810c5944e882c24940ea120b0d44ddfbbb4012`,
the saved verification CSV SHA-256 is
`24ec3c767e5c76fc183df1ea7295da24c5b74159e48005a0b16378c7fae4eef4`,
and the release binary SHA-256 is
`0823a1e66bd84e16c94551f713c16ed53d81b244028fae3fec9dd16ff073e305`.
The binary was built from the version identified in the prior confirmation
record. A different binary needs its own frozen plan and must not be analyzed
as this experiment.

Prepare the Rust analyzer and create a new `benchrec` record before the run.
The following assumes a clean host, a fresh run directory, and that `RECORD`
names the file printed by `benchrec.py init`. Preserve failed attempts as
invalid records; do not retry or append to any of these files under the same
record. The commands use the local host's sibling CPUs 20 and 52. Do not run
builds, tests, or unrelated work concurrently with an admitted timed command.

```sh
cargo build --release --example split_domain_timing_analysis
cargo test --release --example split_domain_timing_analysis

BIN=/home/adamburan/work/crypto-ic-perf/target/release/examples/split_domain_matched_bench
FIXTURE=research/summation_split_groebner_20261207/native-benchmark/confirmation.tsv
REFERENCE=research/summation_split_groebner_20261207/reports/run-20261207T2207Z-callgrind-confirmation/verify.csv
RUN_DIR=research/summation_split_timing_20261207/reports/REPLACE_WITH_UNIQUE_RUN_ID
mkdir -p "$RUN_DIR"
BENCHREC_ISOLATION=local-isolated python3 tools/benchrec.py init --slug split-domain-s4-wall --problem kernel:split-domain-s4-wall
# Set RECORD to the exact newly created record path before continuing.
RECORD=benchmarks/records/REPLACE_WITH_NEW_RECORD.json

set -euo pipefail
sha256sum "$BIN" | cut -d ' ' -f 1 > "$RUN_DIR/binary-before.sha256"
test "$(cat "$RUN_DIR/binary-before.sha256")" = 0823a1e66bd84e16c94551f713c16ed53d81b244028fae3fec9dd16ff073e305

python3 tools/benchrec.py run "$RECORD" -- python3 tools/isolated_bench.py run --cpus 20,52 --settle 3 --max-other-cpu 0.1 --max-psi 5 --out "$RUN_DIR/before.isolation.jsonl" --label before -- env RAYON_NUM_THREADS=1 "$BIN" --aa "$FIXTURE" > "$RUN_DIR/before.csv" 2> "$RUN_DIR/before.log"
python3 tools/benchrec.py run "$RECORD" -- python3 tools/isolated_bench.py run --cpus 20,52 --settle 3 --max-other-cpu 0.1 --max-psi 5 --out "$RUN_DIR/ab.isolation.jsonl" --label ab -- env RAYON_NUM_THREADS=1 "$BIN" 9 "$FIXTURE" > "$RUN_DIR/ab.csv" 2> "$RUN_DIR/ab.log"
python3 tools/benchrec.py run "$RECORD" -- python3 tools/isolated_bench.py run --cpus 20,52 --settle 3 --max-other-cpu 0.1 --max-psi 5 --out "$RUN_DIR/after.isolation.jsonl" --label after -- env RAYON_NUM_THREADS=1 "$BIN" --aa "$FIXTURE" > "$RUN_DIR/after.csv" 2> "$RUN_DIR/after.log"

sha256sum "$BIN" | cut -d ' ' -f 1 > "$RUN_DIR/binary-after.sha256"
target/release/examples/split_domain_timing_analysis "$FIXTURE" "$REFERENCE" "$RUN_DIR" > "$RUN_DIR/analysis.csv"
```

Record every raw file, command, source hash, fixture and binary hash in the
benchmark record, and close it under the applicable repository reporting and
validation rules. A refused analysis or failed isolation run is evidence of a
failed or invalid attempt, not a measurement. The supplied tests use synthetic
fixtures and synthetic isolation records and make no timing claim.
