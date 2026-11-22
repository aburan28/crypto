# ARM64 host database validation

The host database optimization passed all 17 build/correctness commands,
including the compiler receipt, two ordinary builds, two sanitizer builds,
the corresponding four complete traces, six truncated-file cases, and two
cross-load directions. The 4,096-record snapshots match byte for byte.
Both reference and optimized ASan/UBSan checks exited zero with empty stderr.
The trace also fills a single bucket to 65,535 records, rejects its next
insertion, clears/reuses the database, and checks all 256 shift counts for
the portable host helpers.

`receipt.json` retains the 47 original commands and results: the 17 checks
above and 30 alternating exploratory diagnostic runs. The protocol and
native test source hashes are in that receipt. The source digests identify
the exact reference and candidate translation units.

Median local phase durations across five repetitions, in milliseconds:

| Records | Reference: 16 counts | Optimized: 16 counts | Reference clear | Optimized clear |
|---:|---:|---:|---:|---:|
| 256 | 76.562 | below timer resolution | 7.320 | 0.017 |
| 4,096 | 72.148 | 0.000042 | 8.110 | 0.076 |
| 65,536 | 75.963 | below timer resolution | 9.893 | 5.756 |

Insertion medians are retained too: at 4,096 records they were 0.615 ms
for the reference and 0.893 ms for the optimized build. The other two local
cells favored the optimized build; this panel therefore preserves both
directions. Raw zero count readings indicate clock quantization and remain
in the original receipt. They are not zero-cost measurements.

Environment: AppleClang on physical ARM64 macOS; one process at a time.
These are exploratory host component diagnostics on an ordinary host.
The full solver's x86-64 CUDA build and device correctness panel remain
pending, and `end_to_end_speedup` is null.

`upstream-restoration.json` records reversal of both patches and verification
of every original upstream file's byte hash. The configured `runpod` and
`runpod-isolated-blush-stork` SSH endpoints refused connections; `awsspot`
timed out during its SSH banner exchange. No remote workload was launched.
