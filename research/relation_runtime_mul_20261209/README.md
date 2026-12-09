The guarded p53 producer candidate passes the complete scoped comparison. In
the actual executed probe image, its guarded arithmetic branch bypasses
`__umodti3`; the unchanged reference reaches that helper for p53. This supports
the proposed mechanism in this opt0 context. No runtime improvement has been
measured, and original 15× remains unachieved. [pcc:unverified]

The candidate is a complete copy of qualified source
`de2965bbe8a6cd934d8998815400f23bafc66565`'s `certified-relations` crate. One
guarded branch is added to its private `mul`; existing M31 code, the arbitrary
u64/generic remainder fallback, the pre-dispatch product charge and every
inherited test remain byte-identical. Other source and fixture files are exact
copies. The package and its local lock entry are renamed; a separate test module
is added. [CONTROL_PRESERVATION.json](CONTROL_PRESERVATION.json) records the
literal inverse-insertion check. Production and all prior studies are unchanged.

For p=2^53−111 and a,b≤2^53−1, x=a·b<2^106. The first reduction computes
`low53(x) + 111*high53(x)` in u64, bounded by 112·(2^53−1)<2^60. The second
fold is at most `(2^53−1)+111·111`, below 2p; one subtraction canonicalizes it.
Operands outside that guard use the original u128 remainder. Checked maximum
stage bounds, boundary values, fallback/p0 behavior and operation charges are
tested. This is standard special-form reduction, not a new mathematical claim;
see the official HAC14.3.4 reference in [LITERATURE.json](LITERATURE.json).

All 97 producer tests pass: 93 inherited tests and four new arithmetic tests.
The deterministic 16-bit limb sweep performs 3,145,728 comparisons of the actual
`mul` with ordinary remainder, including arbitrary and canonical operands at
four limb positions and four moduli. It introduces no PRNG or new problem
selection seed. Existing inherited test seeds are retained. [pcc:unverified]

[OUTCOME.json](OUTCOME.json) records 216 actual complete constructor calls,
pairing the unchanged producer with the candidate on 108 configurations: six
systems × six retained forms × three retained frontier kernels. Proof bytes,
all constructor diagnostics and all three field-operation counters agree.
Every one of the 360 old original/pairgraph/heap wire bindings matches the
fresh candidate bytes. The same bytes then pass all 13 retained full checker
paths: 4,680 positive replays and 32,760 exact-diagnostic refusals for 2,520
mutations. Every basis/Stats field and frozen native basis agrees. This does
not newly execute the native/root checks that originally supplied those basis
pins. Repeated forms/encodings are not independent new instances.
[pcc:unverified]

The two real producer `mul` functions are inspected in the actual hash-pinned
probe executable, with counting enabled in both. The reference calls through
GOT 8e5dc0; its ELF relative relocation points to 8bd100, the actual `__umodti3`
symbol. The candidate retains that generic fallback but its guarded p53 branch
uses shifts/multiplies/adds and optional subtraction, then returns without
entering the fallback. The existing counter call still precedes dispatch; the
entire operation is not call-free. [STATIC_SYMBOLS.json](STATIC_SYMBOLS.json)
and [STATIC_BRANCHES.json](STATIC_BRANCHES.json) retain addresses, hashes and
scope. The reference/candidate functions occupy 251/439 bytes; code size is not
throughput and supplies no speed or cost-model ratio. [pcc:unverified]

[PLAN.json](PLAN.json) precedes implementation and the run. Pre-code
[PLAN_STATIC_V2.json](PLAN_STATIC_V2.json) refined the diagnostic to use real
complete-crate libraries rather than an extracted or mirrored function. Those
rlibs were not present at the inspected output path, so post-run
[PLAN_STATIC_V3.json](PLAN_STATIC_V3.json) explicitly records using the two real
functions already linked into the executed image. No new codegen, source
change or numerical rerun followed that carrier correction; its cause is not
inferred and no prospective V3 claim is made.

[PREFLIGHT_ERRORS.json](PREFLIGHT_ERRORS.json) retains the initial format/item
ordering error and offline lock-generation drift. The latter was caught before
the source manifest existed, and the runner refused before numerical stages.
The unexecuted generated lock remains in raw evidence. Execution uses the exact
prior registry versions/checksums, with only local package entries added.
Unit/probe lock contexts remain distinct as before. The brief executor
disconnect was handled by checking what actually landed before continuing.

`run.sh` uses CPU0/thread1, opt0/CG16/LTOoff, jobs1, AS2GiB/file128MiB/600s per
stage and zero new cloud compute. Source/input/executable pre/post guards pass.
All records use p=2147483647,9007199254740881, n=3,4,6, seed7 LAST-star.
The full generated raw outputs and paired artifacts, plus all 1080 old input/
proof/basis files, are in `generated-evidence.tar.xz` with a SHA256 and literal
byte/mode index. Extract with `tar -xJf generated-evidence.tar.xz`; compare the
index and hashes before reuse. The executed image remains separately hash-pinned
in the workspace. [pcc:unverified]

The [one-page report](report.pdf) and source accompany the packet. Scoped
formatting/prose/parity/metadata checks are reported separately from numerical
results. No new production/root/native/caller, optimized/historical-profile,
global, intrinsic degree, regularity or scalar-recovery qualification. All old
controls/keys/source/failures/proof/failure/closed-degree-space/augmented-PQ/
scalar gates remain. The prior fixed-checker fold variant stays parked;
qualified library de296 and immutable baseline 496897 keep their earlier scope.

Next, qualify this supported producer mechanism through an explicit production
option and the complete native/caller path, retaining the strongest matched
control. Comparative clocks remain disabled while the canonical condition is
pending; no repeated question or substituted component ratio. Conductor/
checkpoint/S3 waived; user-authorized Git evidence uses the documented
`large-file-ok` storage exception. Unsigned producer evidence, not independent
attestation. [pcc:unverified]
