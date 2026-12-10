# Complete the original selected graph locally

Pre-execution protocol, 2026-12-09; tracking PR #7487. The owner explicitly
requests local execution and no AWS. This replaces the earlier backend and
checkpoint destination, preserving the original inputs and scientific scope.

## Required workload and evidence

| Requirement | Workload / evidence |
| --- | --- |
| Selected volcano | Original rational degree-two component: 46 curves, 90 directed maps, five levels |
| Generators and targets | Ten original generators and ten original targets each: 4,600 cases |
| Rho and BSGS | Preserve the original matched 4,600-case corpora, source and independent checks |
| Polynomial IC / regularity | Preserve the original 14,720 systems, measured failures, relation yields and regularity certificates |
| Recovery extension | Run native unknown-log relation collection, rank/log recovery and target decomposition on every case |
| Accounting | Retain phase counters/time/RSS, orders, relation trials/rank/yield, all failures and separate per-target replay |
| Report | Per-curve min/max/mean and multilevel heatmaps; label method, interval, denominator and missing values |

These are the same public synthetic parameters, including p=72057980207847001
and prime subgroup order r=18014494963342201. Do not generate replacement
targets or import historical rho/BSGS answers or original base-sampling logs.
The unavailable older local private archive is not reconstructed from prose.
This execution is a new, separately identified attempt.

Restore both answer-free archives from GitHub history commit
dfd1ed1543e2e057db9dde175a9499386aae5c1f. Their SHA-256 values are
3f97b13b6a8d6e433cd01bf77024795f5fc2bb5fd91781e57a1eb03149676909
and 313f442acb1fc7edf4f4a6de0c638c329fdc9688791131c6249917c4928a31eb.
Exact extracted fixture/base hashes must match the original pilot provenance:
980d931ce1a804684b160bdab9b213b87688ab9100f0cdf1cd14c390e809acb8
and d34148573407d0c52220affc8d738b7e48de9b24ff62c61fde532a662d7266b7.
The native preparer checks every original P/Q/base membership/r-torsion
equation, ten-by-ten indexing and exact pilot binding before exporting groups.
Original certified parameter/cardinality provenance is retained separately.

## Algorithm, random streams and controls

Reuse the frozen C++ arithmetic, bounded-coefficient table and elimination.
Within each curve/generator, construct one radius-12 six-plus-six table,
collect fresh unknown-log relations to rank twelve, check all twelve base-log
equations, then decompose and recover each of its ten targets independently.
For each target, first try Q directly. If the coefficient box misses, try at
most seven independently streamed nonzero offsets Q+uP; recover the original
logarithm by subtracting u modulo r and check the original Q. Retain every
failed probe and its full cost. Eight is an algorithmic probe limit fixed
before outcomes, not an infrastructure retry policy. The coefficient box,
curve, generator, original target and base stay unchanged. Exhausting all
eight probes remains an unsuccessful target. The new group configuration
states this descent policy; the original single-target pilot config is intact.
Duplicate left representations and all unsuccessful/dependent probes remain.
This is generic MITM decomposition within the IC relation/linear-algebra
pipeline; it does not add an algebraic Gröbner solver or a new regularity value.

Use a fresh 256-bit OS-entropy master seed. Freeze its exact private file before
outcomes, retain it in the owner-only Library archive, and publish its SHA-256
commitment c99c7aad58c91baec26824bb6b5d4e66773fdf7a8238469b0f1b0aae52f0b677.
The seed file is 64 lowercase hexadecimal characters followed by one newline.
Decode it to 32 key bytes. Derive the group key with HMAC-SHA256 over UTF-8
`volcano.local.20261209/group/v1`, one NUL byte and generator index as u64
big endian. Curve ID is deliberately excluded: streams are paired across
corresponding generators on isogenous curves. This is intentional reuse.

For each logical scope, start a separate u64 counter at zero. A random word is
the first eight bytes, interpreted little endian, of HMAC-SHA256(group key,
UTF-8 scope || NUL || u64-big-endian counter). Scopes are `setup_scalar:T`,
`setup_choice:T` for one-based setup trial T, `target_choice:K:D` and
`target_offset:K:D` for target key K and one-based descent probe D. Use the
frozen unbiased rejection rule, retaining every word,
counter, bound, threshold and acceptance decision. Logical streams depend on
neither worker count nor scheduling. OpenSSL 3.5.7 supplies HMAC-SHA256.
The original input-generation and independently selected rho streams stay frozen.

Controls before original-size allocation: unchanged development tests; RFC4231
HMAC-SHA256 test case one; all 138 nonzero targets of the existing order-139
control; two identical seeded runs with equal semantic setup/target journals;
forced-blinded-first controls using the same complete finite target set;
separate affine checking of every target; and actual group-wrapper failure
followed by a valid group, proving later planned work is retained. Controls use
an explicitly known all-zero test seed, separate from the experiment seed.

## Resources, outcomes and measurements

Use this local host's 16-GiB memory/four-CPU cgroup; the collector is single
threaded and one group runs at a time. Keep the frozen 12-GiB application table
cap and impose a 14-GiB address-space limit. The native group deadline is
3,600 seconds including construction; outer timeout is 3,720 seconds with
30-second termination grace. No automatic infrastructure retries. The whole initial queue
has a 172,800-second budget and admits a group only with 3,750 seconds left.
The mechanical command has a 172,860-second protective timeout.

Visit curves 0 through 45, generators 0 through 9, keys 0 through 9. A failed
group or target is retained and does not exclude later planned groups. A
source/input mismatch blocks launch. OOM, timeout, insufficient rank, absent
decomposition, producer rejection and independent replay failure remain
distinct. Unattempted targets have missing measurements, never zeros. Success
requires actual scalar recovery and a successful separate equation/rank/log
replay for all 4,600 cases; merely finishing the queue is not that outcome.

Record setup once per generator and each target separately. Report actual
group totals, observed per-target intervals, and full-setup accounting
`setup + target` separately from any explicitly amortized accounting. The
latter are accounting intervals, not independent cold-process timing samples.
Min/max/mean across each curve's 100 cases must state the chosen interval.
Paired transported inputs/streams are not independent yield samples.
Multiplication/squaring are disjoint; inversion overlaps its executed work.
Keep field, scalar-field, group-call and hash-probe counts in their own units.
Clock/counter measurements are producer instrumentation, not checked by the
equation verifier. This non-isolated descriptive study makes no A/B, fastest
implementation, intrinsic-hardness or benchmark-admission claim.

## Custody, execution and continuation

Build and test before copying the executables to `private/runtime/`; pin their
hashes in a write-once pre-call manifest. The group replay adapter retains the
existing separate affine/Euclidean arithmetic and elimination, adding explicit
translation/probe checks; its source and executable are pinned independently.
The original verifier remains unchanged. The director compiles the exact local card;
the mechanical executor receives its prompt verbatim and runs the canonical
task-card tool. The reasoning tier interprets the outputs. Native programs do
the research work; shell scripts provide only thin transport and archiving.

Save all records under ignored `private/`, with private modes. Every group
gets all journals, entropy words, equations/answers, source/input/binary pins,
outer status/time and separate replay. Pack each finished group into a hash-
checked archive without discarding failures. Back up archives to the owner's
private Library Page, whose access was checked owner-only, in addition to local
files. Save returned persistent references and hashes; public Git receives only
scalar-free summaries and source. No AWS, S3 marker, memory serialization or
CRIU resume is claimed. A reset can restart only unfinished work from retained
inputs/streams; it is not a continuation of an in-memory table or its clock.

The restored-input/development/seed archive is backed up privately. Its exact
destination, file reference and integrity receipt remain in private custody.
Freeze and back up the final source/runtime/card archive before dispatch.
Retain controls and failure receipts. Preserve the original frozen evidence.

Prior work checked: existing pilot protocol, controlled source/checker and
provenance, original graph studies and current seed policy; KB MCP absent and
the repository wrapper reports no executable. Verified-tooling and report-
evidence skills route existing quantities to this committed native backend and
prior certificates. No novelty claim or new PCC identifier is planned. [pcc:unverified]
