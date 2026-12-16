# Exact tensor counting as a point-decomposition oracle against the Gröbner engine, at toy sizes

Run 2026-12-15 (UTC) under [PROTOCOL.md](PROTOCOL.md), written before the run.
Instrument `examples/prime_tensor_decomp_oracle.rs`; raw records in
[`runs/`](runs/) (`SHA256SUMS` covers every record; `binary.sha256` names the
two builds). Branch `opencode/prime-field-tensor-decomposition-oracle-20261214`,
PR #8327. Every number is `[pcc:unverified]`. No `PCC-*` id is minted. This is
a measurement of two solvers on toy instances, not an attack, and it supports
no statement about any size that was not measured.

## Table

Same instances, same answer definition (reference = exhaustive enumeration of
`FB^m`, on the frozen fixture curve `v² = u³ + 5u² + u` over `F_1019`).
"Agree" = equals the reference. Costs are in each method's own counted unit;
wall time is a practicality note (one thread, AMD Threadripper PRO 9975WX).

| instance | m | FB | reference: system / verified / signed | Gröbner `f4_fp`: solutions, agree, F_p multiplies, solving degree, wall ms | tensor `t1` (same equations): count, agree, assignments visited, meter steps, wall ms | tensor `t2` (group law with signs): signed count, agree | exact elimination `w1` / `w2` |
|:--|--:|--:|:--|:--|:--|:--|:--|
| `F2` (frozen `weierstrass-x-semaev`) | 2 | 2 | 2 / 2 / 2 | 2, yes, 112, 3, 21 | 2, yes, 3,070, 2,454,205, 704 | no output in 1,200 s | no plan within 4·10⁹ steps (rank 16 and 20) |
| `L4` | 2 | 4 | 4 / 4 / 4 | 4, yes, 1,278, 4, 3 | 4, yes, 5,116, 11,445,255, 20,185 | no output in 1,200 s | same |
| `L4o` | 2 | 4 | 0 / 0 / 0 | 0, yes, 1,384, 2, 10 | 0, yes, 5,116, 11,434,948, 2,898 | no output in 1,200 s | same (rank 20 not run) |
| `L8` | 2 | 8 | 12 / 12 / 12 | 12, yes, 29,026, 6, 455 | 12, yes, 9,208, 48,384,248, 82,716 | no output in 1,200 s | same |
| `L8o` | 2 | 8 | 0 / 0 / 0 | 0, yes, 8,220, 2, 24 | 0, yes, 9,208, 48,334,973, 48,107 | no output in 1,200 s | same |
| `L16` | 2 | 16 | 28 / 28 / 28 | 28, yes, 1,119, 0, 30 | 28, yes, 17,392, 197,714,599, 200,467 | no output in 1,200 s | same |
| `L16o` | 2 | 16 | 0 / 0 / 0 | 0, yes, 1,263, 0, 46 | 0, yes, 17,392, 197,514,425, 333,490 | no output in 1,200 s | same |
| `M3L4` | 3 | 4 | 19 / 19 / 19 | 19, yes, 163,455, 5, 314 | not encoded (`S₄` gadget absent) | no output in 1,200 s | not encoded / no plan within 4·10⁹ steps |
| `M3L4o` | 3 | 4 | 0 / 0 / 0 | 0, yes, 139,272, 2, 6 | not encoded | no output in 1,200 s | not encoded / no plan |
| `M3L8` | 3 | 8 | 128 / 128 / 151 | 128, yes, 21,679,049, 9, 2,220 | not encoded | no output in 1,200 s | not encoded / no plan |
| `M3L8o` | 3 | 8 | 0 / 0 / 0 | 0, yes, 6,841,368, 2, 75 | not encoded | no output in 1,200 s | not encoded / no plan |

Machine-generated from the raw records: [`table.md`](table.md)
(`prime_tensor_decomp_oracle --table runs`). For `M3L8` the reference counts
128 system solutions and 151 signed tuples: some tuples admit several sign
vectors.

## Encoding and its check

No new encoding was written. The tensor networks are compositions of gadgets
the `hashed-ecdl-tensor` crate already defines (`Encoder::input_word`,
`modular_subtract`/`modular_multiply`, `zero_test`, `less_than`,
`semaev_s3_zero`, `input_point`, `point_add`, `assert_point_equal`, `finish`):

- `t1` is the Gröbner system itself as a Boolean network: two 10-bit words,
  `x_i < p`, `∏_{r∈FB}(x_i − r) = 0`, `S₃(x_1, x_2, x_T) = 0`.
- `t2` is the decomposition with signs: two or three free curve points with
  abscissae in `FB`, added with `point_add`, required to equal `Q`.

Checks, all passing (`runs/selftest.json`, `runs/*.t1.json`):

1. `--selftest`: `[9]G`, `[27]G`, `[36]G` recomputed from the fixture
   generator equal the published fixture coordinates; `[9]G + [27]G = [36]G`;
   `[251]G = O`; `S₃` vanishes on the planted relation and on 1,521 sums of
   subgroup points checked against the group law.
2. On `F2` the frozen repository system `weierstrass-x-semaev` is asserted
   equal, term for term, to the system rebuilt by the instrument.
3. `t1` equals the brute-force count on all seven `m = 2` instances, with
   and without solutions; its decoded witness verifies on the curve on every
   instance that has one (`witness_verified: true`).
4. `gb` equals the brute-force count on all eleven instances.

`t2` produced no count, so its encoding is checked only by construction
against the same gadgets; this is recorded as unchecked.

## What the comparison shows at the measured sizes

- **Answers.** Where both ran, the Gröbner engine and the tensor counter
  return the reference count on every instance. The tensor count is a correct
  oracle for the same equations at `m = 2`, `FB ≤ 16`, `p = 1019`.
- **Cost, in each unit.** The Gröbner engine used 112 to 21.7 million `F_p`
  multiplications; the tensor counter visited 3,070 to 17,392 free
  assignments and charged 2.5 million to 198 million meter steps. The units
  are not convertible, so no ratio is given.
- **Wall time (practicality note).** The Gröbner engine finished every
  instance in at most 2.2 s. `t1` took 0.7 s at `FB = 2` and 200–333 s at
  `FB = 16` on the same host and thread count.
- **`t2`.** The signed group-law encoding gave no count within 1,200 s on any
  instance, including `FB = 2`, `m = 2`: with 40 or 60 free input bits and
  rejection only after a full point is read, the built-in functional backend
  prunes too late.
- **Exact elimination (`w1`, `w2`).** `width::plan` did not finish on any
  network (18,764 to 90,683 edges) under rank policy 16 or 20: the greedy
  planner itself exhausted the 4·10⁹-step budget after 57–194 s. No
  elimination count exists for these networks under this policy.

At these sizes the Gröbner engine is the faster oracle on every instance
measured, and neither tensor backend is a competitor to it.

## Not attempted, and why

- `t1` for `m = 3`: the crate has no `S₄` gadget, and writing one would be a
  new encoding rather than a composition of existing ones.
- A `t2` encoding with compressed points (`input_point_compressed`), which
  would halve its free bits: outside the protocol as written.
- Direct enumeration over all network edges (`2^edges`): infeasible by
  construction.
- m ≥ 4, `FB > 16`, other primes, Pollard rho, external Gröbner tools, any
  extrapolation.
- `cargo test --release --lib` was not run on the main crate (the library is
  unchanged; the example has no test module and was checked by `--selftest`
  and by agreement with brute force).

## Evidence

- `PROTOCOL.md` (committed before the run, commit `e5269a891c`), `runs/inputs.jsonl`
  (instance parameters and SHA-256 of each polynomial system),
  `runs/binary.sha256`, `runs/HOST.txt`, `runs/exits.txt` (every non-zero exit:
  all eleven `t2` runs stopped at 1,200 s), `runs/SHA256SUMS`.
- Measurement binary `09ec680b00a1…`; the `L4o` records after its `gb` run and
  the table were produced by `e82d3c231525…`, which differs only by the added
  `--table` mode.

## Next step

Encode the summands by factor-base index and sign (`log₂|FB| + 1` free bits
per summand, point decoded by a table gadget) so that `t2` has 6–20 free bits
instead of 40–60, check it against brute force, and measure it beside the
Gröbner engine on the same instances.
