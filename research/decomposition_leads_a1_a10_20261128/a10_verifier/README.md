# A10 canonical-IR verifier skeleton

Status: correctness infrastructure only. It does not invoke, time, rank, or
compare a solver. Every emitted report says `pcc: unverified`.

## Contract

`finite-field-polynomial-ir.schema.json` defines
`a10.finite-field-polynomial-ir/v1`. The independent checker additionally
enforces invariants that JSON Schema cannot express economically:

- an odd prime modulus;
- unique, name-sorted variables;
- normalized coefficients, fixed-length power vectors, unique monomials, and
  polynomial/term canonical ordering;
- exact SHA-256 and byte-length binding to the source polynomial bytes;
- explicit quadratization links; and
- a fixed arm list and mandatory identical-IR-byte/UNSAT-replay rules.

Every solver result binds the raw IR file's SHA-256. Therefore `f4-native`,
`msolve`, `mutantxl`, `cdcl-t-fp`, and `minrank` must consume the same bytes,
not separately generated systems. An exporter may change the IR only by
creating a new digest and a new paired experiment input.

For `SAT`, the verifier re-evaluates every polynomial, checks every
quadratization link, and replays the requested elliptic-curve sum. A `minrank`
arm must additionally supply `z=(1,x)` and `X`; the checker binds `z` to the
model, checks every entry `X_ij=z_i*z_j mod p`, and checks all 2-by-2 minors.

For `UNSAT`, a status word is never enough. Admission requires all three
external byte artifacts:

1. the proof;
2. a replay receipt bound to the IR and proof digests with verdict `PASS`; and
3. the independent checker binary/source bytes whose digest the receipt binds.

If any is absent, the verdict is `NOT_ADMITTED`. QF_FF `unsat`, an unchecked
CDCL theory conflict log, or an msolve exit status must therefore remain
`UNKNOWN`/`NOT_ADMITTED` until an independently replayable proof route exists.
This skeleton binds a replay receipt; it does not grant that checker PCC
standing.

## Synthetic fixture

The positive fixture uses the nonsingular curve
`y^2 = x^3 + 2*x + 2` over `F_17`, with `P=(0,6)` and `P+P=(9,1)`. It also
binds the auxiliary link `q=x1*x2` and a rank-one MinRank matrix. The mutation
manifest independently changes:

- one source byte;
- one model coordinate;
- one quadratization-link value;
- one rank-one matrix entry;
- one otherwise valid curve point so the group relation fails; and
- the result's IR-byte digest.

The separate UNSAT fixture deliberately has no proof and must be
`NOT_ADMITTED`.

Run the deterministic tests from the crypto repository root:

```bash
python3 -m unittest \
  research/decomposition_leads_a1_a10_20261128/a10_verifier/test_verifier.py
```

Run the positive CLI fixture:

```bash
python3 research/decomposition_leads_a1_a10_20261128/a10_verifier/verifier.py \
  --ir research/decomposition_leads_a1_a10_20261128/a10_verifier/fixtures/ir-positive.json \
  --source research/decomposition_leads_a1_a10_20261128/a10_verifier/fixtures/source.polys \
  --result research/decomposition_leads_a1_a10_20261128/a10_verifier/fixtures/result-minrank-sat.json
```

This infrastructure does not release the A10 benchmark gate. A3/A4 must first
finish and classify their frozen degree-law cells.
