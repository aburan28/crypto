# Closure run: the decomposition envelope under the frozen protocol

**Status**: measured run of `PROTOCOL.md`; **negative closure for this protocol**
at `m = 2` and `m = 3`, with an exact identity and a degree law. `[pcc:unverified]`

- Runner: `examples/decomposition_envelope_closure.rs` (in the main crate; reuses
  the verified `cryptanalysis::semaev_prime_poly` evaluator, so no new Semaev
  code was written).
- Receipt: `envelope_closure_receipt.json` (`sha256
  b02bd187d725cc0417f2f07e60de3fea7a4b5548116d0f7a903043f495580fe7`); console
  log `envelope_closure_run.log`.
- Figure: `envelope_closure.svg`, `envelope_closure.png` (150 dpi, rendered from
  the same source).
- Streams: `SHA256("decomposition-envelope-20261209/base/v1")`,
  `…/target/v1`; the receipt records both 64-bit seeds.
- Reproduction:

```sh
cargo run --release --example decomposition_envelope_closure \
  -- --json-out research/decomposition_envelope_20261209/envelope_closure_receipt.json
```

A second run reproduced the receipt bit for bit.

## What was measured

`E_A` is the witness envelope in the first label, `Π_witnesses (T - x_1)`.
`E_B` is the elimination object, built from the closed form

```text
E_B(T) = Π_{(v_2..v_m) ∈ V^{m-1}} S_{m+1}(T, v_2..v_m; w),
```

which is exactly `Res_{x_2..x_m}(S_{m+1}(T,·;w), g(x_2), .., g(x_m))` for the
monic base polynomial `g`.  It is built by a balanced product tree and never
enumerates a witness.  `R` is the matched root-finding oracle: for each base
label `v`, solve `S_3(v, X; w) = 0` for `X` and test membership in `V`
(including the linear degenerate case `v² + w² = 0`).

### Growing sizes (planted present targets)

| m | p | \|V\| | witnesses | deg E_B | deg E_B/\|V\|^{m−1} | ops A | ops B | ops R |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 8,191 | 32 | 2 | 64 | 2.00 | 1,030 | 2,463 | 1,088 |
| 2 | 131,071 | 64 | 2 | 128 | 2.00 | 4,102 | 9,151 | 2,688 |
| 2 | 524,287 | 128 | 2 | 256 | 2.00 | 16,390 | 34,943 | 5,888 |
| 3 | 8,191 | 32 | 36 | 4,096 | 4.00 | 34,100 | 8,427,519 | 1,088 |
| 3 | 131,071 | 64 | 24 | 16,384 | 4.00 | 262,744 | 134,406,143 | 2,688 |
| 3 | 524,287 | 128 | 48 | 65,536 | 4.00 | 2,099,504 | 2,148,368,383 | 5,888 |

Normalised construction cost `ops B / |V|^{2(m−1)}` is `2.13–2.41` at `m = 2`
and `8.00–8.04` at `m = 3` across all cells, i.e.

```text
ops B = Θ(|V|^{2(m-1)})   with schoolbook multiplication,
deg E_B = 2·|V|^{m-1}     (m = 2),   4·|V|^{m-1}   (m = 3).
```

The oracle runs at `34·|V|`, `42·|V|`, `46·|V|` counted operations (the
`log p` sqrt per label), so the arm-B/arm-R ratio is `2.26`, `3.40`, `5.94`
at `m = 2` and `7.7e3`, `5.0e4`, `3.6e5` at `m = 3`.

## Two structural facts, checked exactly

1. **Restriction identity (22/22 cells).** For every base label `v`, the
   multiplicity of `v` as a root of `E_B` is at least its witness multiplicity,
   and never less.  Where the two differ the excess is a double root of a
   factor `S_3(·, x_j; w)` (the witness replay counts that pair once).  So
   `E_A | E_B` and `E_B / E_A` has no root in `V`: the elimination object
   carries every witness and no spurious root *on the base*.
2. **Spurious roots off the base.** `deg E_B = 2|V|^{m-1}` while the witness
   count is far smaller (e.g. 2 witnesses against degree 64).  The remaining
   roots of `E_B` lie outside `V` and carry no relation.  The envelope is
   therefore not the witness object: it is the witness object times a large
   extraneous factor that must be filtered against `V`, i.e. by a membership
   test per root — which is the oracle again.

`E_A = E_B` holds as an equality only on the cells where no factor has a
double root among the base labels; the receipt records `arms_equal` per cell
and the division above is the invariant that holds everywhere.

## Controls and anomalies

- **Witness replay.** Every `m = 2` witness was replayed with x-coordinate curve
  arithmetic over the sign combinations and verified (0 failures on all 11
  `m = 2` cells).  All 63 `m = 3` failures occur **exactly** on tuples with a
  repeated `x` (the receipt's `failed_repeated_x` equals `failed` in every such
  cell): those are the resultant's diagonal components, which satisfy the
  x-only predicate without a well-defined ordered point triple.
- **2-torsion exclusion (found in this run).** `S_3(u, v, v)` vanishes
  identically in `u` when `v` is a 2-torsion x-coordinate.  A base containing
  one therefore collapses the iterated-resultant product to the zero
  polynomial; the first runs at `p = 13, 31` returned `deg E_B = 0` for this
  reason.  The runner now excludes 2-torsion x from every base and asserts the
  exclusion.  This is a property of the representation, not of the field.
- **Random targets.** Targets are drawn on the curve (a `p = 8191` cell had
  witnessed the earlier off-curve construction: 31/130 witnesses had no point
  to replay).

## Verdict against the protocol's closure conditions

Kill criterion hit: *"the resultant arm reproduces the incumbent at no lower
cost"*.  Arm B is exact on the base — every witness is present — but

- its construction costs `Θ(|V|^{2(m-1)})` against the oracle's `Θ(|V| log p)`
  (`m = 2`) and a `2+2` meet-in-the-middle `Θ(|V|²)` (`m = 3`), and
- its degree `2|V|^{m-1}` already exceeds the incumbent's relation-set size for
  `m ≥ 3` (and, for `m ≥ 4`, exceeds a `2+2` MITM's `Θ(|V|²)` work by
  `|V|^{m-2}` even with ideal multiplication).

So the decomposition envelope, as the protocol defines it, is **enabling
mathematics with no cost advantage**: it is an exact representation of the
witness set whose size is governed by the tuple count, not by the number of
relations.  Nothing here refutes a different envelope algorithm; it closes this
protocol at these arities.

## What is not claimed

No relation-yield, rank, smoothness or end-to-end ECDLP claim.  No matched-rho
comparison (a component-only protocol).  The identity is arithmetic and the
costs are counted operations plus a wall note in the log; wall time is not a
result.
