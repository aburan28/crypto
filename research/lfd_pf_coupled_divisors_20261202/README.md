# Coupled residual divisors over prime fields

Status: **v2 benchmark instrument implemented; the native-L2 dispatch stopped
before scientific launch, and a separately preregistered local-L0 diagnostic
completed with zero relations from every arm but failed exact source custody**.
The local result is source-drifted L0 evidence, not a frozen-gate execution.
[pcc:unverified]

## Question

For `E/Fp: y^2=x^3-3x+b`, can four jointly constructed functions whose
internal effective divisors cancel reduce total cost per independent verified
five-point relation by at least 20% against the fastest matched chained or
balanced S3, direct-function, or degree-one baseline at each of three field
sizes? Every setup, miss, slice retry, timeout, recovery, verification, and
failed child counts. Relations are replayed on the curve and ranked modulo the
prime subgroup order `N`. [pcc:unverified]

The lead is not admitted to S59 until it clears the frozen gate without
censoring. No end-to-end DLP improvement is claimed. [pcc:unverified]

## Sources checked

The research-KB wrapper was queried for the mechanism, its negative form,
Nagao/function-first decompositions, and the minor identity. It returned
`no executable found`, so no KB source IDs are available. The fallback review
read:

- `research/ic_candidate_tournament_20260915/campaign_20260916/DECOMPOSITION-SURVEY.md`;
- `src/cryptanalysis/glv_gaudry.rs::function_first_system`, a function-first
  `L(4O)` precedent over `Fp3`, not a matched `E/Fp` baseline;
- `research/extension_ic_graph_20261115/LEAD_ANCHORED_QUADRATIC_DESCENT.md`,
  including its Joux--Vitse primary-source receipt and the warning that `U`
  without oriented `V` is insufficient;
- `src/cryptanalysis/ic_framework/pkm_semaev.rs` and the frozen
  chained/balanced projective F4 studies;
- `research/s59_f4_storage_20261201/`, the authoritative S59 F4 replay.

No novelty claim is made.

## Structural audit

Write a degree-two divisor as `u=x^2+u1*x+u0`, `v=v1*x+v0`. The curve
condition contributes the two remainders of `v^2-F mod u`; each incident
function contributes the two oriented remainders of `a+bv mod u`.

Exact pole orders force `deg(a)<=3, deg(b)<=1, a3=1` in `L(6O)` and
`deg(a)<=2, deg(b)<=1, b1=1` in `L(5O)`. The normalized degree-two system
has 34 variables and 30 displayed equations, but generic Jacobian rank 29 on a
valid boundary relation. Its expected dimension is five: one free internal
Picard-class point and one representative dimension in each of the four
`Sym^2(E) -> Pic^2(E)` fibers. The instrument therefore uses five
target-blind generic slices and charges every failed slice.

The degree-one control uses poles `(4,3,4,3)`. Its normalized system has 18
variables, generic rank 17, and one free Picard-class dimension, so it uses one
slice.

For `Dij=ai*bj-aj*bi`, oriented incidences imply
`U|D12, V|D14, W|D23, Z|D34`. These divisibilities are redundant. The proposed
`D12*D34-D13*D24+D14*D23=0` is the universal Pluecker identity for four pairs
`(ai,bi)` and expands identically to zero. It contributes no algebraic
constraint. Minor divisibility alone also loses the `y` orientation and is
not a valid cancellation certificate.

## Implemented experiment

`src/cryptanalysis/coupled_divisors_bench.rs` and
`examples/lfd_pf_coupled_divisors.rs` implement six matched arms, a natural
chained-S3 A/A replicate, deterministic targets and schedules, fresh-process
attempts, durable JSONL, exact witness verification, signed relation replay,
rank modulo `N`, same-input msolve export, and independent raw reconstruction.

Witness recovery enforces normalized nonzero functions, Mumford curve
membership, oriented incidences, correct boundary vanishing, exact signed
replay, pairwise-distinct boundary/target x-support, squarefree internal
divisors, and pairwise-disjoint internal and boundary support. This
prospectively restricts inference to an open dense locus; it does not silently
claim multiplicity correctness on collisions.

The fixed panel has three nonsingular `b` values at each of `p=127`, `769`,
and `12289`, with factor-base sizes 5, 5, and 7. Each curve has eight natural
and eight planted positive-control targets. All arms share the same 250 ms and
F4 resource envelope, with at most three charged slices for the sliced arms.

The measured Job is built from an exact source commit and a later frozen
metadata commit, checkpointed through GitHub OIDC, run once on an L2-isolated
`m8a.2xlarge` Pod, and independently admitted from manifest, Job/Pod, image,
binary, protocol, and raw hashes. The workflow retains partial output and has
zero experiment retries.

## Decision and current evidence

The earlier negative structural result remains useful: the minor identity does
not reduce dimension, and the degree-two presentation must pay for five
slices. It is not a measured cost/rank result.

The frozen workflow was dispatched exactly once as
[run 46973945733](https://github.com/isogeny-labs/crypto/actions/runs/46973945733)
at metadata revision `5f3cf13496c9dec5f7d5c4c26f532c412cd19b77`.
Contracts passed and the exact Rust 1.99.1 static instrument bundle built. The
experiment job then verified the repository's immutable OIDC subject
`repo:isogeny-labs@347052081/crypto@1221029056:ref:refs/heads/main`, but AWS
rejected `sts:AssumeRoleWithWebIdentity` for the configured trigger role.
This occurred before checkpoint, budget or pool admission, image publication,
request construction, or Job launch. Therefore no Pod ran, no experimental
AWS compute spend was incurred, and there are zero natural target rows. The
hosted contracts, build, and pre-launch jobs still consumed 2,480 seconds in
total; their monetary cost is not exposed. The retained pre-launch record is
`results/prelaunch.json`. [pcc:unverified]

The frozen zero-retry rule forbids treating another dispatch as an automatic
retry. S59 was not attempted.

### Local L0 diagnostic

Because AWS was unavailable, `LOCAL-DIAGNOSTIC.md` prospectively froze one
local-only run before data. It intended to reuse the v2 instrument, all targets,
schedules, seeds, caps, retries, accounting, replay, and analysis, changing only
the GNU build target, CPU-0 affinity, and measurement class
`local-isolated-l0`. Its final preregistration SHA-256 is
`cea9412ba6cee7b95c6586d975377881c1b07deff09cf332610950c6fb64d380`.

A post-run source audit found that the build command compiled checkout
`60778cee781e9797d589cff8e07f8140018b93e3` while embedding the intended
instrument string `ea4004e1315fbad4264fcea2e5f89f181d0bb074`. The example,
coupled-divisor module, and lockfile were byte-identical, but the shared
`f4_fp.rs` and `glv_invariant_base.rs` solver files included intervening commit
`86eb305cd4` (root-RNG accounting observers). That change intends to preserve
outputs, but it adds calls on the `solve_visit` root path and can affect
timeout-bound wall behavior. Exact frozen source identity is therefore false.
`source-custody.json` records both revisions and file hashes. The raw verifier
checks the embedded identity and deterministic stream; it does not independently
prove which source tree produced the binary. [pcc:unverified]

The panel ran once, from `2026-12-02T23:54:08Z` to `23:57:36Z`, and exited
zero after 207.755 seconds. It retained 1,800 rows: 864 primary natural-target
attempts, 864 planted-control attempts, and 72 chained-S3 A/A attempts. All
1,296 divisor-system attempts stopped at the 100,000,000-entry symbolic
workspace admission cap; all 504 direct/S3 attempts timed out at 250 ms. No
child failed, no relation was emitted, and rank modulo `N` remained zero.
Independent reconstruction verified all 936 target-arm cells and recomputed
all 1,800 rank decisions from the raw stream. [pcc:unverified]

The analyser's primary natural-target accounting is below. `D1`, `D2`, and
`D2+M` denote degree-one, degree-two, and degree-two with explicit minors.
`Matrix` is the maximum observed `rows x columns / nonzeros`; a dash means the
attempt timed out before recording a Macaulay event. Charged seconds include
every retry and process wall interval under the frozen accounting rule.

| p | arm | attempts | terminal result | charged s | counted field work | max degree | matrix | peak MiB |
|---:|:--|---:|:--|---:|---:|---:|:--|---:|
| 127 | D1 | 72 | 72 resource stops | 2.105 | 15,191,657 | 4 | 506x1470 / 9,021 | 7.84 |
| 127 | D2 | 72 | 72 resource stops | 6.780 | 96,599,256 | 3 | 1045x3130 / 27,579 | 17.96 |
| 127 | D2+M | 72 | 72 resource stops | 6.775 | 96,422,924 | 3 | 1144x3229 / 26,359 | 18.06 |
| 127 | direct | 24 | 24 timeouts | 6.194 | 353,867 | 0 | - | 9.47 |
| 127 | S3 balanced | 24 | 24 timeouts | 6.165 | 42,075,488 | 8 | 119x264 / 4,580 | 7.70 |
| 127 | S3 chain | 24 | 24 timeouts | 6.195 | 103,853,994 | 8 | 462x522 / 66,941 | 10.82 |
| 769 | D1 | 72 | 72 resource stops | 1.586 | 15,206,584 | 4 | 506x1470 / 9,021 | 7.84 |
| 769 | D2 | 72 | 72 resource stops | 4.705 | 96,833,802 | 3 | 1144x3229 / 26,407 | 18.05 |
| 769 | D2+M | 72 | 72 resource stops | 5.017 | 97,076,806 | 3 | 1144x3229 / 26,407 | 18.10 |
| 769 | direct | 24 | 24 timeouts | 6.144 | 431,434 | 0 | - | 9.46 |
| 769 | S3 balanced | 24 | 24 timeouts | 6.111 | 50,258,023 | 0 | - | 7.84 |
| 769 | S3 chain | 24 | 24 timeouts | 6.062 | 41,400 | 0 | - | 4.09 |
| 12289 | D1 | 72 | 72 resource stops | 1.753 | 15,218,352 | 4 | 506x1470 / 9,021 | 7.84 |
| 12289 | D2 | 72 | 72 resource stops | 5.088 | 97,204,872 | 3 | 1045x3130 / 26,409 | 18.07 |
| 12289 | D2+M | 72 | 72 resource stops | 5.242 | 97,255,628 | 3 | 1045x3130 / 27,873 | 18.14 |
| 12289 | direct | 24 | 24 timeouts | 6.159 | 439,802 | 0 | - | 9.09 |
| 12289 | S3 balanced | 24 | 24 timeouts | 6.183 | 57,729,548 | 0 | - | 7.46 |
| 12289 | S3 chain | 24 | 24 timeouts | 6.113 | 90,720 | 0 | - | 4.09 |

Allocated preprocessing totals per natural arm were 16.120 microseconds at
`p=127`, 16.952 microseconds at `p=769`, and 317.312 microseconds at
`p=12289`. Candidate-level witness verification rejected 18/24/24 direct
candidates, 49/0/0 balanced-S3 candidates, and 143/0/0 chained-S3 candidates
at the three sizes; these were charged, but none became a relation. Divisor
arms reached their resource stop before visiting a solution.

Within the actual source-drifted binary, the counted-work obstruction is stable
across sizes. D2 consumed
6.36x--6.39x the D1 field work on the same natural targets; D2+M consumed
6.35x--6.39x. Their descriptive charged-wall totals were 2.90x--3.22x D1.
Adding the explicit minor equations changed D2 field work by only
-0.18% to +0.25%, consistent with their structural redundancy. Absolute wall
totals do not scale monotonically with `p` because every cell terminates at a
fixed cap, so no field-size exponent is inferred. The A/A control had 72 pairs,
median replica/original cost ratio 0.999990 and p95 1.006175.

Cold local preparation is reported separately: the unavailable-musl attempt
used 44.915 seconds, the interrupted GNU build was observed for about 1,766
seconds and produced no binary, and the successful warm-cache GNU release build
used 2,925.218 seconds. Build peak memory is unavailable because GNU `time` was
not installed. The measured children peaked at 18.58 MiB.

The raw records' `rustc_version` field reports the runtime default compiler
(`1.100.1`) because the frozen runner invokes `rustc` when the benchmark starts.
The compiler that actually built the binary was Rust `1.99.1`, as recorded by
`rustc-version.txt`, the `cargo +1.99.1` build command, and the successful build
log. The binary SHA-256 is
`54a4afce8aa64634c76ccfb7fc00673a880115c0da805a9089ab23bc72c5db0e`.
This provenance-label defect and the more serious source-custody failure are
disclosed rather than repaired post-data.

### Decision

No arm produced an independent relation, so cost per independent relation,
the fastest complete baseline, candidate/baseline ratios, and bootstrap upper
bounds are all undefined. On the retained raw stream the analyser returns both
candidate gates false, `engineering_gate=fail`, `native_l2_admission=false`,
and `s59=not-eligible`. Those gate fields have no frozen-protocol standing after
the source mismatch, and local wall data could not satisfy the native-L2 or
same-input external-solver requirements in any case. [pcc:unverified]

This narrows rather than closes the lead. The actual binary did not demonstrate
the required 20% reduction, used about 6.4 times D1's counted field work before
its cap, and gained nothing from explicit minors. The exact frozen-instrument
gate remains unexecuted, and the data do not prove that every alternative
elimination or slicing strategy fails. No post-outcome rerun is made. Any
revival needs corrected source binding and a new preregistration; changing caps
or selecting easier targets would not be a continuation of this test. No S59
or end-to-end DLP run is justified. [pcc:unverified]

## Validation status

Protocol validation, Rust formatting, the fixed-run contract tests, JSON gate
assertions, manifest verification, gzip integrity, raw reconstruction, and
`git diff --check` pass. The frozen-instrument module's earlier focused run
passed all eight coupled-divisor tests. A fresh current-main focused test build
was attempted after report generation, but the monolithic lib test binary
filled the workspace filesystem and failed before test execution; it is not
reported as a pass. The generated debug cache was removed, while the release
benchmark binary and all evidence were retained.

## Reproduction

```bash
python3 ../crypto-autoresearcher/tools/experiment_protocol.py validate \
  research/lfd_pf_coupled_divisors_20261202/protocol.json
rustfmt --edition 2021 --check \
  examples/lfd_pf_coupled_divisors.rs \
  src/cryptanalysis/coupled_divisors_bench.rs
cargo +1.99.1 check --locked --example lfd_pf_coupled_divisors
cargo +1.99.1 test --locked --lib cryptanalysis::coupled_divisors_bench
bash taskq/deploy/eks-karpenter/lfd-pf-coupled-divisors/test-run.sh
```

The exact native-L2 command vectors remain frozen in `protocol.json`. The local
diagnostic used the following separately preregistered commands:

```bash
CARGO_BUILD_JOBS=1 RUSTFLAGS='-C target-cpu=x86-64' \
  LFD_SOURCE_COMMIT=ea4004e1315fbad4264fcea2e5f89f181d0bb074 \
  cargo +1.99.1 build --locked --release --no-default-features \
  --target x86_64-unknown-linux-gnu \
  --example lfd_pf_coupled_divisors

taskset --cpu-list 0 \
  target/x86_64-unknown-linux-gnu/release/examples/lfd_pf_coupled_divisors \
  run \
  --protocol research/lfd_pf_coupled_divisors_20261202/protocol.json \
  --out research/lfd_pf_coupled_divisors_20261202/local-l0-20261202/panel.raw.jsonl \
  --run-id local-l0-20261202T223118Z --panel pilot \
  --targets-per-kind 8 --slice-retries 3 --timeout-ms 250 \
  --max-degree 8 --max-pairs 100000 --max-symbolic-monomials 250000 \
  --max-matrix-entries 100000000 --measurement-class local-isolated-l0

target/x86_64-unknown-linux-gnu/release/examples/lfd_pf_coupled_divisors \
  verify-raw \
  --input research/lfd_pf_coupled_divisors_20261202/local-l0-20261202/panel.raw.jsonl \
  --out research/lfd_pf_coupled_divisors_20261202/local-l0-20261202/raw-verification.json \
  --protocol research/lfd_pf_coupled_divisors_20261202/protocol.json

target/x86_64-unknown-linux-gnu/release/examples/lfd_pf_coupled_divisors \
  analyse \
  --input research/lfd_pf_coupled_divisors_20261202/local-l0-20261202/panel.raw.jsonl \
  --out research/lfd_pf_coupled_divisors_20261202/local-l0-20261202/summary.json \
  --protocol research/lfd_pf_coupled_divisors_20261202/protocol.json \
  --bootstrap-repetitions 2000
```

`local-l0-20261202/SHA256SUMS` binds the compressed raw data, failures,
build/run receipts, inventory, source-custody audit, replay, and summary. The
uncompressed JSONL is recovered with `gzip -dc panel.raw.jsonl.gz`; its SHA-256
must equal the value in `raw-verification.json`. The native workflow was not
redispatched.
