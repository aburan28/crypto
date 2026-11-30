# Full33-point batched norm control

Both native strategies reproduce every mathematical field and all33 point
images of the prior independently PARI-checked degree33555419 result over
p=5629830687772387. Both also pass the frozen18-map/470-point/8-rejection
qualification separately; the batch panel exercises nonunit-product fallback
in14 retained output fixtures. These are finite controls, not an80-bit result.
[pcc:unverified]

| Native strategy | Inverse calls | Extra batch modular products | Denominator reductions | Constructor process seconds (L0) | User CPU seconds | System CPU seconds |
|---|---:|---:|---:|---:|---:|---:|
| Individual |34|0|0|8.207|7.967|0.178|
| Batch |1|99|34|6.597|6.329|0.217|

One observation per strategy, fixed individual-then-batch order, same compiled
Rust binary/library,33 signed points, twist2, max-window/block4096 and
projective batch64. Each constructor has300seconds/12GiB. Setup, input checks,
complete map assembly and process output are included; independent-reference
comparison follows each native process and is excluded from its process time.
All failures/fallbacks, added remainder/multiplication work and prefix/jet
storage remain charged to execution. Different primitives have different
costs:34→1 inversions is not a34x whole-constructor speed claim.
[pcc:unverified]

Both modes have zero nonunit fallback/GCD checks on this full control. The
fallback branch is separately covered by the finite qualifier; it preserves
kernel collisions and rejects unexplained product-inverse failure. The ring
Fp[X]/h is not assumed irreducible. Production arithmetic is Rust/Mont4 plus
unchanged FLINT2.9 primitives; same-binary individual and batch strategies
are selected by CONDUCTOR_NORM_STRATEGY. No Python arithmetic implementation.

Clocks are L0 diagnostic observations. Host admission, A/A timing controls,
PMU/frequency/IPC and repeated timing distributions are not established;
this record closes invalid for wall admission. Native correctness/replay
controls pass. No conductor-causal, end-to-end ECDLP, full bit-work or world
record claim. The full26-bit reference was independently checked in a prior
run; this particular comparison is an exact regression, not fresh full-case
PARI replay. Fresh PARI checks occur in both frozen qualifier panels.
[pcc:unverified]

[Figure](control.svg) · [PDF](report.pdf) · [protocol/source](../../rust-batch-norm-20261130/README.md)
· [whole raw control](../../rust-batch-norm-20261130/control26-a.tar.xz).
The editable plotting source reads native comparison JSON and Bash process
times without computing new measurements. Extraction manifests and exact
repack receipts accompany all raw archives; Git custody is owner-authorized,
no S3 upload asserted locally. Source execution commitc617e9cd25; binary
59b84c51cf83808d2eea8754827df9a86c2807af809eb5893b9cd2fa13936137.

The original minimum80-bit evaluated crossing remains open. The qualified
changed binary is next applied to the exact original202-bit field/80-bit
prime/33-point input at the declared60second/12GiB bounds. This control does
not replace that workload. Source/implementation details and literature:
Bernstein et al., OpenSSLNTRU (USENIX Security2022), section2.2;
[paper](https://www.usenix.org/system/files/sec22-bernstein.pdf);
src/bin/ecbench/isogeny_eval.rs and isogeny_eval/flint.rs. KB executable
unavailable, recorded in the protocol. Canonical IC/End-gap leaderboards
remain unchanged because this control constructs the already retained pair.
[pcc:unverified]
