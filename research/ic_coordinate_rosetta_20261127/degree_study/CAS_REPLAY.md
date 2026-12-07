# Coordinate-degree external CAS replay preparation

**Status:** input exporter implemented; no native F4 or external CAS run in
this continuation. `[pcc:unverified]`

This note is a sibling of the frozen protocol. It does not amend
[`PROTOCOL.md`](PROTOCOL.md), change an arm, or create a solving-degree
observation. The frozen `degree-study` command remains checkpoint-gated.

## Solver-free export

The registered [`gb_cas_export`](../../../examples/gb_cas_export.rs) tool has
an input-only coordinate mode:

```text
cargo run --release --example gb_cas_export -- \
  coordinate <new-output-directory> <full-exporter-source-commit>
```

The output directory must not already contain any requested file. For every
frozen arm, the command writes:

| suffix | content |
| --- | --- |
| `.input.json` | canonical modulus, grevlex variable order, and polynomial terms |
| `.ms` | msolve input |
| `.sing` | Singular `std` replay that emits the reduced basis between markers |
| `.magma` | Magma `GroebnerBasis` replay that emits the basis between markers |
| `.m4gb` | M4GB input with indexed variables |

`manifest.json` binds each file by SHA-256 and records the protocol hash,
frozen instrument commit, exporter commit, exporter-source hash,
coordinate-system-source hash, expected outcome, input dimensions, and the
canonical input hash. The Montgomery A/A arm must name
`montgomery-u-semaev` as its byte-identical input predecessor. The manifest
also records `native_solver_invoked=false` and
`external_solver_invoked=false`; those fields are evidence boundaries, not
pending measurements.

The exporter obtains all equations from
`cryptanalysis::ic_coordinate_degree::degree_cas_systems`. That function and
its parity test share the same private `matched_systems` constructor used by
the frozen study, and do not call `f4_fp::f4`.

## Independent replay gate

Input export alone is not an external replay and cannot support a solver-cost
claim. After the repository checkpoint gate is available, the retained
workflow is:

1. run the frozen native panel exactly as stated in `PROTOCOL.md`;
2. export the nine inputs from the reviewed exporter commit into a new
   directory and verify every manifest digest;
3. run at least msolve and Singular on every input under pinned tool versions,
   retaining stdout, stderr, exit status, commands, and tool hashes;
4. reduce each emitted basis under the same grevlex convention and check ideal
   equality and reduced-basis equality against a checkpoint-admitted native
   basis export; and
5. only then reduce the native and external records into solving-degree or
   solver-cost wording.

The frozen native JSON records basis dimensions but not its basis terms.
Therefore step 4 still needs a checkpoint-admitted native basis export or an
equivalent exact equality certificate. Comparing only basis size, maximum
degree, or unit-ideal status is not equality and does not discharge this gate.

## Scope

The systems are the deterministic order-251 subgroup fixture over
`F_1019`. They prepare replay for Montgomery `u`, the A/A and unsatisfiable
controls, short-Weierstrass `x`, Montgomery affine-with-slope, square-free and
raw-norm quotient `w`, twisted-Edwards `y`, and the Edwards bilinear tree.
They do not measure production Curve25519, relation collection, complete
index-calculus cost, Coppersmith lifting, or an ECDLP advantage.

## Sources checked

The shared research-KB MCP was not exposed and `scripts/research-kb status`
returned `no executable found`. The bounded fallback was:

- `crypto-autoresearcher:knowledge/leads/ecdlp/exotic/LEAD-EXO-curve-model-representation.yaml`
  — kept model effects scoped to constants and preserved the isogeny caveat;
- `crypto-autoresearcher:knowledge/leads/ecdlp/ic-engine/LEAD-ICE-prime-field-semaev-solving-degree.yaml`
  — prevented a toy replay from being presented as a prime-field scaling law;
- `crypto-autoresearcher:knowledge/leads/ecdlp/ic-engine/LEAD-ICE-descent-closure-degree-at-scale.yaml`
  — kept closure-degree evidence distinct from this prime-field fixture;
- [`LEAD-CKM19-NATIVE-PARITY.md`](../LEAD-CKM19-NATIVE-PARITY.md) and Cheng,
  Kodera and Miyaji, DOI
  [`10.1587/transfun.E102.A.1061`](https://doi.org/10.1587/transfun.E102.A.1061)
  — preserved the already-recorded literature scope and independent-replay
  requirement; and
- workspace `verified-tooling` registry, current trunk fallback — selected
  `f4_fp` and `examples/gb_cas_export.rs` rather than a new scratch CAS path.
  `[pcc:unverified]`

No KB miss is used as an absence or novelty claim. `[pcc:unverified]`
