# K-163 degree-45,641 endpoint/native cost study

This directory preregisters the next falsifiable step after the explicit
forward/dual certificate in
`research/k163_degree45641_admission_20261130/`: compare arithmetic on NIST
sect163k1 with arithmetic on its explicit degree-45,641 endpoint. No private
target or `KEY` is used. No timing or new mathematical producer run has been
performed in this lane because `scripts/checkpoint.sh gate` currently has no
upload credential.

The source now distinguishes three questions that a conductor gap alone does
not answer:

1. Does the same Lopez--Dahab ladder cost differently on the source and
   endpoint?
2. Does the endpoint retain, lose, or replace sect163k1's cheap tau/Frobenius
   scalar route?
3. After construction, forward transfer, recovery and verification are
   charged, is any destination-side arithmetic effect still useful?

The first two questions are implemented as deterministic native Rust arms in
`src/cryptanalysis/k163_endpoint_cost.rs`. The third remains blocked on the
checkpointed forward/dual fixture and per-phase map ledger. Even a positive
scalar-arithmetic result would not establish faster unknown-scalar recovery or
a weak curve.

## Frozen files

- `PROTOCOL.md`: workload, controls, cost boundary and inference rules.
- `ASSESSMENT.json`: typed transfer-obligation state.
- `scalar-panel.json`: public scalar and interleaving schedule fixed before
  outcomes; SHA-256
  `092a80a95a89c7ee360dff7889780c86632e07e4dbf84d2f2d9fd095f16f56cb`.
- `REQUIREMENTS.md`: requirement-to-evidence matrix.

The expensive fixture is intentionally absent. Once the checkpoint gate is
available, produce it without overwriting prior evidence:

```sh
cargo run --release --locked --bin k163_endpoint_cost -- prepare \
  > NEW_OUTPUT_DIR/endpoint-fixture.json
```

Then the deterministic, non-timing check is:

```sh
cargo run --release --locked --bin k163_endpoint_cost -- check \
  NEW_OUTPUT_DIR/endpoint-fixture.json \
  research/k163_degree45641_endpoint_cost_20261130/scalar-panel.json \
  > NEW_OUTPUT_DIR/count-check.json
```

Those commands become run-authorized only after the repository checkpoint and
execution-routing gates pass. A future timed command must additionally run
through `tools/benchrec.py` and `tools/isolated_bench.py`; it must not reuse
the deterministic count check as wall-time evidence.

## Current status

| Component | State |
|---|---|
| degree-45,641 forward/dual existence and correctness | observed in merged predecessor evidence |
| endpoint generator fixture producer | implemented, unrun in this lane |
| source LD / identity-null / tau-NAF / endpoint LD arms | implemented, compile validation pending |
| arbitrary-width tau-NAF | implemented with small-scalar equivalence test |
| public scalar and arm schedule | frozen |
| paired field-operation census | unrun |
| isolated paired wall measurements | unrun and gate-blocked |
| per-phase forward/dual map cost | not yet implemented in this lane |
| destination ECDLP comparison | out of this arithmetic study |
| weak-curve assertion | none |

## Sources checked

- SEC 2 v2.0, section 3.1, for sect163k1 parameters:
  <https://www.secg.org/sec2-v2.pdf>.
- J. A. Solinas, *Efficient Arithmetic on Koblitz Curves*, Designs, Codes and
  Cryptography 19 (2000), for tau-adic NAF.
- J. Lopez and R. Dahab, *Fast Multiplication on Elliptic Curves over
  GF(2^m) without Precomputation* (1999), for the projective binary ladder.
- Koshelev--Sanso, ePrint 2024/1985, for the relevance of explicitly costed
  isogeny-loop and moderate-CM arithmetic; it does not predict this endpoint's
  cost: <https://eprint.iacr.org/2024/1985>.
- Repository rules `docs/endomorphism-rules.md` and
  `docs/experiment-seeds.md`, plus the source-exact predecessor certificate.

The shared research KB was unavailable (`scripts/research-kb status`: no
executable found), so this lane makes no novelty claim.
