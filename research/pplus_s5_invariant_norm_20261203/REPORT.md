# S5 invariant norm: an exact quadratic stop for explicit pair state

Date: 2026-12-03. Branch:
`codex/pplus-s5-invariant-norm-20261203`. Draft PR: #6698.
Standing: `[pcc:unverified]`.

## Outcome

The frozen decision rule returns

```text
EXPLICIT_INVARIANT_NORM_THETA2_STOP
```

The swap symmetry cuts the ordered Dickson-pair space from `n^2` coordinates
to exactly `U(n)=n(n+1)/2`, but `U(2n)+n=4U(n)`. Thus explicit invariant
coordinates and explicit unordered-factor emission remain `Theta(n^2)`.
This is a rigorous rejection of those two representations, not the requested
speedup and not a universal lower bound. No Prime31 target process was
authorized after the structural gate stopped. `[pcc:unverified]`

![Admission boundary](invariant-flow.svg)

![Measured exact count ratios](evidence-local/final/invariant-growth.svg)

The upper curve approaches four rather than a fixed factor below four. The
lower curve approaches `1/2`, showing that the swap quotient saves a constant
factor but not an exponent.

## What was proved and checked

| Obligation | Evidence-backed result |
|---|---|
| fixed-subspace basis | diagonal plus symmetric off-diagonal tensors form a basis; [`PROOF.md`](PROOF.md) |
| exact count | `U(n)=n(n+1)/2`; readable proof and independent Rust checks |
| all-`n` arithmetic | recurrence, doubling identity, and bounds; Lean proof gate |
| native producer | nine deterministic rows; [`producer.tsv`](evidence-local/final/producer.tsv) |
| independent verifier | recurrence and streamed-index controls agree; [`verifier.txt`](evidence-local/final/verifier.txt) |
| forbidden mechanisms | pair tensor, root grid, S3 oracle, and cross-target cache are zero |
| corruption control | altered `n=16` count rejected; verifier exits 1 with no receipt |
| clean replay | rebuilt binaries and both outputs are byte-identical |
| resource contract | all admitted commands pass the frozen cap receipts |

The native verifier enumerates bounded index predicates as a control, but
retains no pairs and its work is not attributed to the candidate. The producer
computes only checked closed forms. The verifier result is:

```text
rows=9
recurrence_match=1
streamed_index_match=1
doubling_identity_match=1
quadratic_sandwich_match=1
pair_state_retained=0
class_a_b_gate=EXPLICIT_INVARIANT_NORM_THETA2_STOP
```

The Lean proof gate reported `PASS 5 thm 0 trusted`. Its largest individual
process used 989,204,480 bytes, below the frozen 1,073,741,824-byte cap. The
narrowed axiom auditor passed its complete positive and negative self-test
suite; its largest individual process used 990,633,984 bytes.
`[pcc:unverified]`

## Reproducibility and controls

The source was committed and pushed before execution at
`b45388a4a8d8a8ab7c5e121bf194874f61e7a8c3`. Rust was `1.100.0`; Lean was
`4.34.1`. After an executor rotation erased ephemeral files, the exact pushed
commit was freshly cloned and the complete certificate was regenerated. The
clean Cargo target rebuilt in 25.46 seconds with largest individual-process
RSS 283,975,680 bytes. Time and RSS are cap observations, not performance
evidence.

The first and clean-replay binaries have identical digests:

```text
producer  475878c38836bd69ba5989a66f5a9edaa042eae0ea0697ae654ae065e6d37d7c
verifier  5a0ddebbef0c98ef55370536611c3348c7192cd49dec4ff9afc18171c51acbcd
```

The two producer transcripts share digest
`10bc3edcf326b98b095270697a2205eeb7749dd43a8210a5a93542a48b40f202`;
the two verifier receipts share digest
`d6aba64446b783fbcfea0fcca12efee64a29798fc730385c29b274f0bf4849f7`.
The corruption verifier exits 1 and creates no acceptance receipt.

The first restored-host test attempt failed before testing because the sparse
checkout omitted a tracked upstream identity-certificate JSON fixture. The
failed receipt is retained. Materializing that fixture without changing source
then produced 30 passing release tests in `cargo-test-v2.typescript`.

[`RUNBOOK.md`](RUNBOOK.md) gives exact replay commands and
[`SOURCE_SHA256SUMS`](SOURCE_SHA256SUMS) binds result-generating source.

## Identity certificate, seeds, and zero knowledge

There is no zero-knowledge proof:

```text
zkp=0
seed_manifest=null
```

All algebra, inputs, transcripts, and checks are public. The deterministic
algorithm uses no random seed. The separate `identity.certificate/v1` object
uses public issuer seed `20261203` for 32 checks and public checker seed
`20261204` for 64 additional checks of

```text
(2n)(2n+1) + 2n = 4n(n+1)
```

over the certificate field. These are transparent certificate-sampling seeds,
not hidden algorithm randomness and not ZK. The checker reports
`false_accept_log2=-5760`; the exact all-`n` Lean theorem is the stronger
symbolic check. Certificate ID: `IDC1hec54a8f32af46ae9`.
`[pcc:unverified]`

## Amadori and PKM/Semaev assessment

The Amadori--Pintore--Sala and Petit--Kosters--Messeng approaches motivate
structured prime-field summation-polynomial systems, Weil restriction, and
factor-base choices. They do not supply the missing operation here: an exact,
empty-inclusive query against the target-specialized Dickson/S5 pair spectrum
with subquadratic state and work in the Dickson side length. A low-degree
input system or compact polynomial description does not itself bound the cost
of finding a zero or recovering a witness. `[pcc:unverified]`

Fast special-resultant and modular-composition papers improve arithmetic as a
function of a quotient's represented degree. Applying them generically to the
pair quotient sets that degree to `N=n^2`; near-linear-in-`N` is still
quadratic in `n`. This is a parameter boundary, not a lower bound against
extra structure special to Dickson polynomials and target-specialized S5.
`[pcc:unverified]`

## Algorithmic consequence

The next lead must bypass one-state-per-unordered-pair semantics. The best
current candidate is a **non-enumerative Dickson transfer circuit**:

1. derive a recurrence in Dickson depth for the target-specialized cyclic
   resultant or norm, without forming the pair quotient;
2. make its state and ordinary-field operation recurrence explicit;
3. require a fixed eventual doubling factor below four for state and work;
4. include exact zero decision, planted-witness recovery, and a checkable miss;
5. only then run cold independent Prime31 targets.

Block-Krylov on the existing multiplication operator is not this lead: the
prior study measured full `n^2` block rank and the same `U(n)` trace spectrum.
Moving directly to `m=7` only compounds an uncompressed S5 kernel. An `m=7`
protocol becomes justified after the S5 transfer kernel demonstrates the
strict subquadratic recurrence.

## Scope

This result closes only general explicit coordinates in
`(A_n tensor A_n)^swap`, explicit unordered-factor enumeration, and generic
quotient algorithms charged in their full represented dimension. It does not
close cyclic resultants, transfer matrices, renormalized Dickson recurrences,
or arbitrary arithmetic circuits. It makes no ECDLP runtime, security, or
“big speedup” claim. Every conclusion remains `[pcc:unverified]`.

## Evidence index

- Frozen admission rule: [`PROTOCOL.md`](PROTOCOL.md)
- Human proof: [`PROOF.md`](PROOF.md)
- Formal scope map: [`PROOF_MAP.md`](PROOF_MAP.md)
- Primary native evidence: [`evidence-local/final/`](evidence-local/final/)
- Clean replay: [`evidence-local/replay/`](evidence-local/replay/)
- Lean receipts: [`evidence-local/attempt-02/`](evidence-local/attempt-02/)
- Exact commands: [`RUNBOOK.md`](RUNBOOK.md)

## References

- Amadori, Pintore, and Sala, *On the discrete logarithm problem for
  prime-field elliptic curves*.
- Petit, Kosters, and Messeng, *Algebraic approaches for the Elliptic Curve
  Discrete Logarithm Problem over prime fields*.
- Bostan, Flajolet, Salvy, and Schost, *Fast Computation of Special
  Resultants*. `[pcc:unverified]`
- Poteaux and Schost, *Modular composition modulo triangular sets and
  applications*.
- Kedlaya and Umans, *Fast Modular Composition in any Characteristic*.
- Neiger, Salvy, Schost, and Villard, *Faster Modular Composition*.
