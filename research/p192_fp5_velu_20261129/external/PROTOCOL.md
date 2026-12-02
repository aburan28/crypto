# Matched degree-311 evaluator matrix — frozen 2026-11-30

Continue the owner's authorized local benchmark goal. Public standard P-192,
known-answer fixtures, same already qualified degree-311 map. Tracking #5768;
prior GMP replay #5751 and external PARI correctness #5760. Publish source,
protocol and copied qualifier/library hashes before the measured call.

## Requirement and finite matrix

This stage benchmarks all seven currently implemented map paths:
Rust direct Vélu, sign-paired Vélu, Frobenius trace, base-field Taylor-jet
polynomial; GMP direct Vélu and three-polynomial rational evaluation; and
PARI 2.19.1 ellisogenyapply. Four affine-addition reference implementations
use Rust BigUint, GMP, PARI and OpenSSL on the source curve with fixed
addend [17]G. The 40-point panel includes doubling and an infinity result.

Three workloads reuse one point (fixture index 0), the original six positive
fixture points, and all 40 signed fixtures (28 from the polynomial record,
12 from GMP replay). All points and expected signed outputs are pinned by
input hashes. This is input-reuse variation at fixed degree 311, not a degree
scaling experiment or evidence about an asymptotic exponent.

The matrix has 33 family/workload cells, two identical arms A/B per family,
22 arms, 594 measured batches and 66 warm-up batches. No family is dropped
because it is slower or fails a timing control. External comparisons still
missing are listed in REQUIREMENTS.md and must not be called measured.

## Matched query boundary

Each call accepts an already imported canonical native point, validates the
source point, evaluates the map (or adds the fixed point), validates the
output curve, and returns fixed canonical full-point bytes. A nonzero output
is the 49-byte uncompressed form: byte 4 and two 24-byte big-endian integers.
Infinity is byte zero followed by 48 zero bytes, a fixed-size harness record.

All native arithmetic allocation and output encoding are inside timing.
Input parsing/import, reusable map construction and expected-output checks
are outside. The last output for every fixture is checked after every batch;
source and target membership guards run on every call. GMP's existing map
already checks the target; wrappers supply equivalent semantics for the
other implementations without removing their original checks. Any redundant
checks and existing Rust operation counters remain part of those APIs.
PARI and GMP use their own arithmetic and integer encoders. One FFI transition
per C++ batch is charged, not one per point. Rust returns owned point values
before encoding; PARI uses its stack and releases temporaries after encoding.

The exact old arithmetic modules are unchanged. This new boundary includes
output guards and encoding; it must not be multiplied by historical ratios
from narrower intervals. CPU is Linux CLOCK_THREAD_CPUTIME_ID and wall uses
the monotonic native clock, both around identical batches in one process.

## Setup and validation

Record separately: JSON import, fixed-field validation/Frobenius preparation,
Rust kernel enumeration and map preparation from the supplied generator,
D construction/descent, rational certificate checks, native GMP field/kernel/
D/N/M construction and validation, PARI source/D import and rational-map
construction, all backend fixture/addition contexts, and full qualification.

These are one observed combined-harness setup, not repeated cold-start
measurements or a claim that one constructor's input contract matches
another's. PARI construction starts from D; the cost of obtaining D is
separately visible and must be charged when starting from a kernel generator.
Kernel-generator discovery is not repeated: the supplied frozen generator
is an input. No setup is described as free.

Before source freeze, existing native tests plus new bridge controls must
pass. New controls include the complete F7 affine-addition table, the explicit
F7 degree-three map, 12 rational points/144 ordered pairs in the native
libraries, and encoding boundaries at 0/255/256, 64-bit and 192-bit limbs.
The measured process repeats native controls, checks every D/N/M coefficient
against the frozen certificate, and verifies all 40 signed outputs in all
seven map families plus all four addition outputs before timing.

Counts from the unchanged Rust evaluator implementations are retained for
every qualification point. Wrapper guards/encoding and GMP/PARI/OpenSSL
internals are not expanded by those counters. They are partial operation
ledgers; timings charge the actual work. RSS/HWM observations are process
measurements, not E4 per-walk state or hardware bandwidth measurements.

## Schedule, controls and admission

Minimum calls per batch, in family order:

| Family | Minimum calls |
|---|---:|
| Rust direct / paired / trace / polynomial | 4 / 8 / 16 / 128 |
| GMP direct / rational | 8 / 512 |
| PARI map | 512 |
| Rust / GMP / PARI / OpenSSL affine addition | 1024 / 4096 / 4096 / 4096 |

A batch performs ceil(minimum/input-count) complete ordered sweeps. Exactly
one warm-up batch per arm/workload precedes nine rounds. Workload order
rotates by round; the 22-arm order rotates by round and workload position,
and reverses for odd round+position. The native runner writes and flushes
an incremental record after every batch, preserving partial work on failure.

For each family/workload/clock, frozen A/A criteria require median A/B in
[0.90,1.10] and every paired ratio in [0.75,1.25]. A comparison is admissible
only when its two families' controls pass for that workload and clock and
all correctness checks pass. Wall results additionally require an
uncontended isolation receipt. Unrelated failed families do not become wins
or get omitted; publish all raw values and their failed status.

The primary external comparison is instrumented Rust polynomial / PARI,
computed as the median of nine per-round ratios. Values above one mean PARI
is faster. Report all six internal map / PARI comparisons, both clocks,
median/min/max and every A/A ratio. This is a descriptive study: no winner
is assumed and no early stop depends on observed ranking.

The native runner also records map/addition ratios and ceil(K/epsilon) for
epsilon 0.10 and 0.01. This is only a derived one-map-every-m-additions
incremental-overhead model, conditional on passing controls. Setup, carrier
updates, return maps, routing, storage and mixing remain excluded. It does
not optimize m, a distinguished-point frequency, or an ECDLP walk.

## Resources, custody and stopping rules

Use the existing isolated_bench wrapper on CPU0, settle 2 seconds,
max-other-cpu 0.10 and max-PSI 5.0, cooperative lock; one native thread,
2-GiB virtual memory, 256-MiB PARI stack, 240-second outer process limit.
Do not run builds/tests or start other work on this host during timing.
The larger cap covers the expanded 33-cell matrix; it does not amend any
older frozen run. Local partial host observability remains explicit.

Execute once after source publication through a new benchrec record. At
most two admission attempts; a second is allowed only after evidence that
an observed contention condition changed. Do not rerun unchanged to erase
failed timing controls. An implementation defect needs its retained failure,
explicit amendment and a new run/record. Exit 0 means output checks completed;
it never overrides timing admission. Stop at the frozen limit on timeout.

Default artifacts: external/runs/local-20261130-a. Separate build, pre-call
and post-call manifests bind source, protocol, inputs, copied native executable,
copied bridge library, PARI/GMP/OpenSSL libraries and parser version. Preserve
all raw samples, host/isolation, output hashes, stdout/stderr and exit status.
Raw paths required by manifests and exporters remain loose in Git. Continue
the recorded local/Git-custody exception; no S3 upload or L2 admission is
asserted without evidence. Prior AWS InvalidAccessKeyId does not establish
a current upload. Publish reports, plots/PDF, benchmark copy, progress and
component dashboard with the exact admission status.

## Sources and remaining external coverage

Reviewed the existing protocols/source and official PARI isogeny documentation
and released implementation, Sage standard/square-root Vélu documentation,
and Magma IsogenyFromKernel. Links and availability are in REQUIREMENTS.md.
The research KB wrapper has no executable. These are standard map formulas;
no novelty or globally fastest-tool claim. PARI 2.19.1, GMP 6.3.0, OpenSSL
3.5.7 and Rust 1.100.1 are pinned in build/host receipts. All crypto, batch
loops, timers, ratios and controls are native. Python is limited to existing
repository metadata, isolation and reporting utilities. No Round-72 change.
