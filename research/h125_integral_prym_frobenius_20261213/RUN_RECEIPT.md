# H125 structural-run receipt

Protocol: `H125-INTEGRAL-PRYM-FROBENIUS-001`. All result statements in this
receipt are `[pcc:unverified]`.

## Frozen boundary and execution

The protocol, algebra note, deterministic panel and panel selector were frozen
in commit `cbdc955538` before the feature scan. The scan used the first frozen
curve only, because its negation-discrimination gate failed and the protocol
required an immediate stop before labels.

The exact producer source retained with the result has SHA-256
`467d0654bbe6013be6ff0af71c596af4c546318fae06179c19c17dfbecd548aa`.
It was compiled with `rustc 1.100.0 (0ef1bc386 2026-11-09)` and warnings
denied. The source was not committed before the first local outcome, so this is
not represented as a source-commit-bound IsoLab execution. The protocol and
input panel were commit-bound, and the retained source subsequently reproduced
the two output streams byte for byte.

The repository's `isolab-eks` skill was not exposed in this runtime. The
bounded structural diagnostic therefore ran on the shared cloud executor,
without a timing or performance claim. No EKS job, benchmark record, or
matched-rho result is implied. Conductor's local check also returned a socket
permission error at `localhost:8080`; the already reserved H125 paths were not
expanded.

## Commands and expected refusal

```text
rustc --edition=2021 -D warnings -O h125_structural_producer.rs -o /tmp/h125-structural-producer
/tmp/h125-structural-producer --selftest
/tmp/h125-structural-producer --scan evidence/features.tsv evidence/costs.tsv evidence/summary.json
```

The scan exited `1` with the retained stderr:

```text
structural admission failed: h125-fp157-a1-b4-r151 exact=16 reduced=5 distinguished=0
```

`evidence/summary.json` was not created. There is no label stream or scorer.
The two intentionally partial streams are:

```text
features.tsv  34dc92157cbbb6c62c63f1b9cd2ab8aca81fcc6db33846423bd5f6f36816b9e1
costs.tsv     7a2914545fdaadc219f3ba0c06eee60492088ad2020d6d878fc7667fea8ef44a
```

## Independent reconstruction and replay

The separately coded verifier source is retained beside the producer with
SHA-256
`bdf67741977a55339670e26cb7662521d07c0e10323de03c63154b0c1755f3e9`.
Its self-test, full-stream verification and six-case mutation test pass with
warnings denied.
It re-enumerates all affine points, reconstructs the count, trace, symmetric
and reduced-feature identities, aligns both streams, and aggregates all 16
semantic cost columns instead of trusting the producer's summary.

An immediate producer replay again exited at the same gate, created no summary,
and produced byte-identical `features.tsv` and `costs.tsv` streams. From the
evidence directory, `sha256sum -c MANIFEST.sha256` passes for the two streams,
exit code and stderr.

## Formal receipt

Lean 4.34.1 at commit `5045d0056413266e57c625dcd7c365b10e377c52`
compiled `lean/H125IntegralPrymFrobenius.lean` against mathlib
`d13f23b723b8a846827a245b89c10fc7d3f11612`. The source SHA-256 is
`c8d9ead1b9d8152b83435861da88e5103689db99abcdc20b4524df8b215dda10`.
The output contains no `sorryAx` or trusted native decision. The
`lean-instance-gate` skill was not exposed before this edit; the proof is
therefore recorded as a direct, scoped arithmetic formalization rather than an
instance of a newly identified crypto-lean structure.

See `lean/PROOF_RECEIPT.txt` for the axiom printout and `PROOF_MAP.md` for the
exact report-to-declaration boundary.
