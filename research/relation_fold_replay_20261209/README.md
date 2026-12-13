The handwritten fixed-prime folds pass the stated arithmetic and complete
certificate checks, but the proposed division-removal mechanism is absent in
the matched static diagnostic: LLVM already lowers constant-prime `%` without
a general remainder-library call at opt0. The handwritten entrypoints are
larger. This is not a runtime slowdown finding; the fixed-checker variant is
parked without production integration. [pcc:unverified]

[PLAN.json](PLAN.json) predates implementation and the main test run.
[OUTCOME.json](OUTCOME.json) records all360 frozen proof records through13 full
checker paths: the nine previous controls plus four folded Tree/Heap/Lazy
paths. All4,680 complete positive replays and32,760 exact-diagnostic negative
replays pass, with identical basis, every Stats field and previously qualified
native basis. All25 inherited unit tests and four new primitive tests pass;
the deterministic limb/complement sweep performs2,097,152 comparisons with
ordinary remainder. Power/product boundaries and maximum lazy accumulator
values are included. Source/input/image guards pass. [pcc:unverified]

The candidate copies the complete checker from qualified source
`de2965bbe8a6cd934d8998815400f23bafc66565`. Only four coefficient/group-sum
remainder expressions change; validation order, budgets, work charges,
canonicality, membership, reduced monic basis, standard S-pairs and schema stay
unchanged. [CONTROL_PRESERVATION.json](CONTROL_PRESERVATION.json) checks inverse
substitution against the original token stream. Production, native, caller and
old study sources remain untouched. All records use the original six seed7
LAST-star systems at p=2147483647,9007199254740881 and n=3,4,6; repeated encodings
are not independent new instances. No new problem-selection seed or PRNG.

The reduction supports every u128 input. For M31, four folds leave a value below
2·p. For p=2^53−111, two folds leave a value below2·p. One subtraction then
canonicalizes. Checked maximum-stage bounds and differential tests guard those
conditions, including raw lazy sums. Other internal const moduli retain the
old remainder fallback; the public APIs still reject unsupported primes.

[STATIC_CODEGEN.json](STATIC_CODEGEN.json) records the matched exported opt0
diagnostic, not a whole-root profile:

| Fixed-prime entry | Ordinary remainder bytes | Handwritten fold bytes | General remainder call |
|---|---:|---:|---|
| M31 |157|343|absent in both|
| p53 |229|309|absent in both|

The first object has no undefined symbols, call instructions or division
instructions in those four entrypoints. Code bytes and instructions do not
measure throughput, cache effects or application speed. No performance or
cost-model ratio follows.

A separate versioned diagnostic follows the runtime-modulus case seen in the
unchanged producer/native arithmetic. Its ordinary reference has a
`__umodti3` relocation; the guarded dispatcher retains that call in its generic
fallback, while the two fixed-prime branches use the folds. This identifies a
different candidate location, not a production or runtime result. The producer
already has guarded M31 folding; its p53 and native generic paths need their
own matched tests, accounting and source/profile qualification before promotion.

[DIAGNOSTIC_ORDERING.json](DIAGNOSTIC_ORDERING.json) retains a process error:
an asynchronous fetch delayed writing PLAN_V2 while the next tool generated
the v2 object. The pre-codegen hash file therefore contains the two actual
source hashes but omits the then-missing plan. The partial manifest is retained;
post-source coverage is separately named. No prospective PLAN_V2 file coverage
is claimed, and no numeric result, code, cap or old object was rewritten.

Sources checked: producer `certified-relations::mul` (existing M31 guard),
native `f4_fp::mulmod`, packed checker's four remainder expressions, prior full
source/caller arithmetic ledger and [HAC chapter14](https://cacr.uwaterloo.ca/hac/about/chap14.pdf)
§14.3.4, Algorithm14.47, Fact14.50 and Note14.51. The textbook describes reduction
for special-form moduli; it supplies no timing claim for this implementation.
KB unavailable: MCP absent and wrapper missing executable. The bounded source
review makes no novelty or repository-wide not-tried claim. Primary-document
URLs/hashes are published; the local PDF/text reference snapshots are retained
outside the generated-result archive.

`run.sh` uses Rust math, both inherited exact registry locks, opt0/LTOoff,
CPU0/thread1/AS2GiB/file128MiB/600s per stage, zero new cloud compute. It refuses
existing exit records. `generated-raw-inputs.tar.xz` retains all generated raw
results, diagnostics and old input/proof/basis files; its SHA256 and literal
byte/mode index accompany it. Source/manifests/object/disassembly and the
[one-page report](report.pdf) accompany the packet.

No new root/native/caller build or optimized/historical/performance/global
qualification. Qualified libraryde296, immutable baseline496897 and all prior
controls/keys/source/failures/proof/closed-degree-space/augmented-PQ/scalar gates
remain. No solving-degree, regularity or scalar recovery claim. Comparative
clocks remain disabled while the canonical condition is pending; no repeated
question. Conductor/checkpoint/S3 waived. Unsigned producer evidence.

Original15× remains active. Next review the runtime-modulus producer/native
path with full operand semantics and existing operation charges retained;
fixed-checker folds are not selected on the unsupported premise.
