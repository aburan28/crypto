# Resume: crypto @ codex/m61-m8-filter-saturation-20261204

This is the archived, secret-free copy of the prepared local checkpoint
note. Before a future formal run, copy it to `.resume/RESUME.md`, update
the state and commands for that session, then pass `scripts/checkpoint.sh
push` and `scripts/checkpoint.sh gate`. The original local checkpoint
transport failed before any formal run.

<!-- Written for a fresh session with none of this conversation. A reader must
     be able to continue the work from this file and the checkpoint alone.
     Replace every placeholder line below; keep it current as the work moves. -->

## Goal
Audit the finite supply of fixed Dickson-filtered signed eight-column
relations on E40/F8191 and correct the M61 partition projection. This is a
scoped obstruction, not an ECDLP speed claim.

## Lead / hypothesis
The previous coordinate-filter report multiplied a per-partition relation
mean by arbitrarily many partitions. Each distinct signed m8 row has at most
70 directed four-subsets, so a fixed T_K has a finite global eligible-row
set. Exact enumeration of those 70 subsets in the complete toy census
tests this ceiling. Source reports are in
research/m61_dickson_m8_census_20261204/ and
research/m61_dickson_m8_coordinate_filter_20261204/.

## Spec
research/m61_dickson_m8_filter_saturation_20261204/PROTOCOL.md was frozen
with the native producer in local commit feb0f944dd. Complete E40/F8191
census gzip SHA-256 is 30a16f03dc25ea1a4e28b9c28eea9a65263a85b81f41f047886f56aa246693a1;
decompressed JSON is 8aaa84d1abc6d8082348c9a62902377468d95e01661f1e0560af022b3d214cd1.
K=[64,128,256,512,1024,2048], 18 fixed partition seeds 0..17,
all 70 directed subsets per census row. Parent opened tracking PR #6772,
externally merged at tracking-only head; analytic result PR #6783 merged
with the model correction and blocked-run package.

## State
Producer source/protocol committed as feb0f944dd; cargo check, release build,
self-check passed. Independent verifier was committed as 38c8070539 and its
lockfile as f196549a9f; its release self-check passed. Native scratch census
diagnostic is preserved under
research/m61_dickson_m8_filter_saturation_20261204/scratch/: source 30a46ae5e96028ce66d4024d3cf327c6f83b63b8da04da9976636f675f883731,
binary 945f58f9fa662a78f9e4567db40c3065b72ec7e52caf38da4a6d57793955de0d,
stdout 6b7a152dbb7e54ecba79ada1a9e3fa00c7cb50cd260408cdecaaf9b26d8de5f4.
It found 6506 four-subset hits and 1378 distinct eligible rows at K512,
versus 25 distinct rows in the 18 prior partitions. Label this scratch result
SCRATCH-UNCERTIFIED until independent repository verification. The formal
producer has NOT run. `scripts/checkpoint.sh push` and `gate` both exited 1:
no AWS profile, upload token, or token file; outputs are preserved in the
scratch directory. No runs in flight.
The analytic correction, source-linked visual, PDF and legacy report
correction were committed in beaf347e52; they do not claim the blocked
formal toy verdict. Analytic result PR #6783 followed tracking-only #6772.

## Next steps
1. In /workspace/isogeny-labs-crypto-m8-saturation, obtain an authorized
   checkpoint transport in a future session; restore this note to
   `.resume/RESUME.md`, update it, then pass `scripts/checkpoint.sh push`
   and `scripts/checkpoint.sh gate` before a fresh source-frozen call.
2. Once transport works, decompress the pinned census, create distinct
   build/pre-call/post-call manifests, copied 0555 verifier qualifier,
   benchrec, and run one capped producer followed by verifier and a
   sign-mutation refusal, all as PROTOCOL.md states.
3. Replace the scratch toy table with independently verified exact output,
   update the run report and visual as needed, and close the benchmark record.

## Runs in flight
None. The scratch native diagnostic completed before this formal protocol.

## Stop and success conditions
Formal cap: 10 s wall and 512 MiB address space per child call, one
scientific producer. Success requires exact independent 70-subset row-ID
equality and all aggregates, copied-verifier self-check, mutation refusal,
source/input hashes unchanged, valid checkpoint gate and benchrec. A failed
checkpoint gate prevents launching. No positive extractor/solver conclusion
is permitted from this supply audit.

## Open questions
Can checkpoint transport be supplied and can an implicit coordinate-input
zero extractor avoid Θ(B⁴) joins while paying setup, witnesses, rank and
target descent? These remain open.
