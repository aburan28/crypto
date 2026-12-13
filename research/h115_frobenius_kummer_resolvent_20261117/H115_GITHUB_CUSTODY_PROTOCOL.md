# H115 GitHub-custody successor protocol

Protocol ID: `H115-FROBENIUS-KUMMER-GITHUB-CUSTODY-001`

Status: frozen before workflow implementation and before any H115 candidate
score, selected predicate, decoder result, or scientific timing is observed.
This is a custody successor to the blocked Isolab/EKS execution policy in
`PROTOCOL.md`; it does not amend that protocol or reinterpret its blocker.

## Question and unchanged scientific object

Run the already frozen H115 Frobenius--Kummer producer once and determine
whether one unchanged member of its 648-predicate family is exact on all 15
generator rows and whether its scalar-blind radix-six decoder recovers all 366
nonidentity targets. The five curves, generator multipliers, 54 public
channels, residue permutations, controls, acceptance rule, operation counters,
and cost interpretation are exactly those in `PROTOCOL.md` and
`PROTOCOL.json`.

The mathematical mechanism remains

```text
(V-1)(pi-1)=[r],
```

with explicit enumeration of the `r`-element fiber `c0(Q)+ker(V-1)`. A finite
toy success is not a generic ECDLP algorithm. The committed implementation
uses `Theta(r)` fiber terms per target; a subexponential conclusion would still
require a proved uniform `r^{o(1)}` construction for the chosen moment,
extension and kernel costs included.

## Frozen inputs

- producer repository: `isogeny-labs/crypto`;
- producer source commit:
  `6d8def547359e858e00377dddf6c688c1f1e254a`;
- `h115_producer.rs` SHA-256:
  `f0644129c8d7c0161cbddac3283f94453983d25b6f6cdeaf327b170c1fc579bd`;
- `h115_field.rs` SHA-256:
  `577015b44fae9828b9bddf1b2afc0403e4f44d732b3a01325f42253f0982cc82`;
- `h115_sha256.rs` SHA-256:
  `4d508fe8fed91c71e0150446c53f024ff97fa8a9519d812a672ea59ef2329786`;
- `PROTOCOL.json` SHA-256:
  `c8412d94f3e6cc928c13c93572a8796cea3a983b5fcd4e6b043a75bc5b1a2363`;
- `CURVES.json` SHA-256:
  `babd2556951ecfcaee66a5c6966364ca136bf1f62fb0a51511f391768255d295`;
- verifier repository: `isogeny-labs/cryptanalysis`;
- verifier source commit: `ed206d8d`;
- verifier path:
  `experiments/h115-frobenius-kummer-resolvent-20261118/h115_verify.py`;
- verifier SHA-256:
  `e625542931d0b8b6b6b753ce19b495a03b9640c7f1cdb6ba06b3d7d9196e1a37`;
- Rust toolchain: `1.100.0`;
- Python verifier: the hosted runner's Python 3, standard library only.

Every byte listed above is checked before build or execution. A mismatch stops
the workflow without invoking the scoring path.

## Custody amendment

The original policy required checkpointed Isolab EKS Spot execution with a USD
1.00 cap, 1,800-second deadline, and zero retries. The retained read-only
telemetry from run `48186947051` proves that the configured role exists but
GitHub OIDC is denied at `sts:AssumeRoleWithWebIdentity`; budget reads were
skipped, launch was not admitted, and no AWS compute started.

This separately named successor replaces only the transport and compute
custodian:

- a manual, `main`-only GitHub Actions workflow;
- no AWS credentials, web-identity token, checkpoint, image, or EKS Job;
- one producer `--run` invocation, with no scientific retry or second producer
  replay;
- a 1,800-second producer-job deadline;
- complete raw JSONL, stdout, stderr, source/build identities, SHA-256 manifests,
  verifier output, mutation receipts, and replay-verifier receipt retained as
  GitHub artifacts for 30 days.

Changing custody does not change the frozen predicates, cohort, labels,
controls, or acceptance rule. Timing is transport diagnostic only and is not
compared across custodians.

## Build and execution

The build job checks out the exact producer commit, downloads the exact merged
verifier source, verifies all frozen hashes, compiles with

```text
rustc +1.100.0 --edition=2021 -O -D warnings h115_producer.rs
```

and runs only the producer and verifier self-tests. The scientific job then
runs exactly

```text
./h115_producer --run h115.jsonl --inputs source/research/h115_frobenius_kummer_resolvent_20261117
```

once. It records the start, finish, exit status, evidence digest and byte count
even on failure. If the producer does not exit zero inside 1,800 seconds, its
output is incomplete/censored and is not scored.

## Independent verification and copied-packet controls

The verifier job consumes the retained build and the sole producer output. It
first checks both manifests and then runs the bound verifier normally. It must
report the exact global score, exact-ID intersection, decoder counts, moment
terms and raw digest reconstructed independently from the JSONL.

Eight copied packets are then mutated one at a time:

1. an extension-polynomial coefficient;
2. the recorded `(pi-1)` kernel generator (Frobenius-image witness);
3. the target scalar identifying one candidate fiber, with its public label
   changed consistently so rejection cannot be only a label mismatch;
4. one moment coordinate;
5. one scalar label;
6. one reported predicate ID;
7. the raw-data digest;
8. the summary record count.

For mutations 1--6 the copy's raw SHA-256 and byte count are recomputed before
verification, so transport-integrity rejection cannot substitute for semantic
rejection. Mutations 7--8 intentionally test the two integrity fields. Every
mutated copy must make the verifier exit nonzero. Mutation files themselves are
not retained; the mutation kind, input/output SHA-256, exit status and bounded
stderr digest are retained.

A separate replay job runs the same frozen verifier a second time on the same
unchanged producer bytes and requires byte-identical normalized verifier JSON.
It does not invoke the producer.

## Frozen controls and decision rule

The producer must retain and the verifier must independently recompute:

- eight seeded random non-eigen lines on the first two curves;
- the rational-line null control;
- eight histogram-matched label shuffles on the first two curves;
- five `lambda=2` coordinate isomorphisms with normalized-channel transport;
- raw-only and normalized-only ablations;
- the forbidden-oracle positive decoder, ineligible for candidate selection;
- all structural curve, torsion, Frobenius, fiber and base-field checks.

The candidate survives this toy panel only if the same predicate ID is exact
on all 15 rows and the scalar-blind decoder verifies all 366 targets. An empty
intersection is a clean null for this exact family. Any source, structure,
manifest, verifier, mutation, count or replay mismatch invalidates/censors the
run instead of becoming a scientific result.

## Stop rule and interpretation

Dispatch exactly once from the merged custody workflow. Never refit a
predicate, alter a channel, replace a failed control, or issue a scientific
retry. Import every terminal artifact, including an incomplete one.

The Lean theorem `h115_conditional_end_to_end_certificate` remains conditional:
finite exactness, implementation agreement and subexponential total cost are
premises. This experiment can discharge only its finite exactness and
implementation-agreement premises. It cannot discharge the subexponential
cost premise because the frozen producer explicitly enumerates `Theta(r)`
fiber elements.

## Prior-art and research-record boundary

The mathematical prior-art screen remains `PRIOR_ART.md`; this custody
successor asserts no new mathematical novelty. Repository knowledge-base
helper `scripts/research-kb` was unavailable in the current checkout, so the
refresh used the merged H115 source/verifier records, repository search, exact
GitHub revision inspection, and broad arXiv searches. No exact match was found
for the frozen 648-predicate finite experiment; that negative search is not a
novelty proof. The later characteristic-two global-field
Cassels--Tate/Verschiebung result arXiv:2611.27040 is outside this finite-field
scalar-digit setting.
