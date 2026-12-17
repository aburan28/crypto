# Report: index-and-sign tensor encoding as a decomposition oracle, beside the Gröbner engine (toy sizes)

Written 2026-12-16 (UTC), after the runs. Branch
`opencode/prime-field-tensor-index-sign-20261214`, PR #8350. Protocol:
`PROTOCOL.md` in this directory. Instrument: `examples/prime_tensor_index_sign.rs`.
Every number here is `[pcc:unverified]`; no `PCC-*` id is minted. Raw records
are in `runs/` (`<instance>.<method>.json`, one JSON line per process).

## Result in one paragraph

With each summand given by a factor-base index and a sign bit, the tensor
counter returns the reference signed count on every one of the eleven PR #8327
instances for the binary-index encoding (`ix`), and on nine of eleven for the
one-hot encoding (`oh`). The coordinate encoding `t2` of PR #8327 gave no
count within 1,200 s on any instance. So the leaner free input does change
the picture at these sizes: the built-in backend now finishes. It does not
make the tensor counter competitive: the recorded Gröbner engine `f4_fp` is
faster in wall time on every instance: the `ix` wall time divided by the
recorded `f4_fp` wall time ranges from 5 (`L8`) to about 7,800 (`M3L4o`).
The two were not interleaved and the tensor runs were contended. Nothing is claimed for sizes that were not measured.

## Sources checked

As recorded in `PROTOCOL.md`: PR #8327 (`REPORT.md`, `PROTOCOL.md`, `runs/`),
the crate's public `Encoder` gadgets and `Counter`, and the research KB
(revision `d47bbc4827ae4884b5df841f6110b2f2`, three queries, no prior
measurement of this encoding found; a gap in the index, not proof of absence).
The Gröbner records were copied from `origin/main`
(`research/prime_field_tensor_decomposition_oracle_20261214/runs/<id>.gb.json`,
PR #8327 merged as `1edaf3a4c6`); the SHA-256 of each copy is in
`runs/GB_SOURCE_SHA256`.

## Encoding checks (before the timed runs)

Record: `runs/selftest.json`, exit status 0.

1. Fixture: `[9]G = (x, 848)`, `[27]G = (x, 660)`, `[36]G = (x, 192)` in
   short-Weierstrass coordinates equal the published ones,
   `[9]G + [27]G = [36]G`, `[251]G = O`, and `S_3` vanishes on the relation.
2. Lookup: for both encodings, every table row and both signs of every
   instance (328 `(row, sign)` pairs), a network of one summand whose
   looked-up point must equal the row's coordinates with the chosen sign has
   count 1, and its witness decodes to that `(index, sign)`.
3. The known relation as an instance, both encodings: with both indices and
   signs pinned to `[9]G + [27]G`, the network admits exactly that assignment
   (count 2 beside one free bit pair, which is the only free input).
4. Agreement with brute force, in process, for `F2`, `L4`, `L4o`, `M3L4`,
   `M3L4o` with both encodings (count equal, witness checked on the curve
   where the reference is nonzero); for the other six instances by the
   per-instance records of the next section.

## Runs

One thread, one process per (instance, method), each through `exp compute`
on a CPU of the experiments pool, `timeout 1200`, meter limit 4·10⁹ steps.
Four to eight processes ran at the same time on separate CPUs and the host
was under memory pressure from other work, so the wall times below are
practicality notes with that contention. The Gröbner figures were measured
on 2026-12-15 on this host with one thread and not interleaved with these
runs. Units: the tensor counter's meter steps and functional assignments;
the Gröbner engine's `F_p` multiplications. The units are not convertible and
no ratio of counts is given.

Wall time is `total_ms` of the process (build, count and witness).

| instance | m | FB | reference (brute): signed / distinct | Gröbner `f4_fp` (PR #8327): solutions / verified tuples, F_p mult., wall | `ix`: signed count, = reference, free bits, edges, meter steps, wall | `oh`: same | distinct tuples: reference, `ixd`, `ixc` |
|:--|--:|--:|:--|:--|:--|:--|:--|
| `F2` | 2 | 2 | 2 / 2 | 2 / 2, 112, 14 ms | 2, yes (witness verified), 4, 36,548, 303,718, 0.38 s | 2, yes (witness verified), 6, 36,556, 320,762, 0.29 s | 2, 2 (complete, tuples verified, blocked count 0), 2 (complete, signed sum 2) |
| `L4` | 2 | 4 | 4 / 4 | 4 / 4, 1,278, 1 ms | 4, yes (witness verified), 6, 37,806, 792,382, 2.17 s | 4, yes (witness verified), 10, 37,814, 1,023,110, 2.45 s | 4, 4 (complete, tuples verified, blocked count 0), 4 (complete, signed sum 4) |
| `L4o` | 2 | 4 | 0 / 0 | 0 / 0, 1,384, 4 ms | 0, yes (no witness, reference 0), 6, 37,806, 767,904, 0.85 s | 0, yes (no witness, reference 0), 10, 37,814, 998,632, 3.01 s | 0, 0 (complete, tuples verified, blocked count 0), 0 (complete, signed sum 0) |
| `L8` | 2 | 8 | 12 / 12 | 12 / 12, 29,026, 453 ms | 12, yes (witness verified), 8, 40,140, 2,895,692, 2.33 s | 12, yes (witness verified), 18, 40,172, 14,037,724, 8.19 s | 12, 12 (complete, tuples verified, blocked count 0), 12 (complete, signed sum 12) |
| `L8o` | 2 | 8 | 0 / 0 | 0 / 0, 8,220, 17 ms | 0, yes (no witness, reference 0), 8, 40,140, 2,813,408, 8.85 s | 0, yes (no witness, reference 0), 18, 40,172, 13,955,224, 6.22 s | 0, 0 (complete, tuples verified, blocked count 0), 0 (complete, signed sum 0) |
| `L16` | 2 | 16 | 28 / 28 | 28 / 28, 1,119, 17 ms | 28, yes (witness verified), 10, 41,288, 11,372,394, 19.60 s | meter limit of 4·10⁹ steps reached, no count, 34, 41,512, 4,000,000,001, 665.68 s | 28, 28 (complete, tuples verified, blocked count 0), 28 (complete, signed sum 28) |
| `L16o` | 2 | 16 | 0 / 0 | 0 / 0, 1,263, 14 ms | 0, yes (no witness, reference 0), 10, 41,288, 11,169,544, 21.27 s | no count: no output before the 1,200 s limit, –, –, –, >1,200 s | 0, 0 (complete, tuples verified, blocked count 0), 0 (complete, signed sum 0) |
| `M3L4` | 3 | 4 | 19 / 19 | 19 / 19, 163,455, 309 ms | 19, yes (witness verified), 9, 63,734, 8,528,325, 8.51 s | 19, yes (witness verified), 15, 63,746, 12,439,087, 29.66 s | 19, 19 (complete, tuples verified, blocked count 0), 19 (complete, signed sum 19) |
| `M3L4o` | 3 | 4 | 0 / 0 | 0 / 0, 139,272, 4 ms | 0, yes (no witness, reference 0), 9, 63,734, 8,341,203, 31.21 s | 0, yes (no witness, reference 0), 15, 63,746, 12,251,965, 19.88 s | 0, 0 (complete, tuples verified, blocked count 0), 0 (complete, signed sum 0) |
| `M3L8` | 3 | 8 | 151 / 128 | 128 / 128, 21,679,049, 2206 ms | 151, yes (witness verified), 12, 67,235, 71,172,972, 169.98 s | 151, yes (witness verified), 27, 67,283, 436,573,389, 393.27 s | 128, no output before the 1,200 s limit, 128 (complete, signed sum 151) |
| `M3L8o` | 3 | 8 | 0 / 0 | 0 / 0, 6,841,368, 68 ms | 0, yes (no witness, reference 0), 12, 67,235, 69,520,587, 209.02 s | 0, yes (no witness, reference 0), 27, 67,283, 434,916,927, 1035.63 s | 0, 0 (complete, tuples verified, blocked count 0), 0 (complete, signed sum 0) |


## Reading the table

- **Answer.** `ix` equals the reference signed count on all eleven
  instances and `oh` on nine. On `M3L8` both give 151, the reference, where
  the Gröbner engine records 128 solutions: that engine counts `x`-only
  tuples (128 distinct), the signed count is 151, and the distinct-tuple
  listings below give 128 for both.
- **`oh` where it did not finish.** `L16`: the meter limit of 4·10⁹ steps was
  reached after 666 s with 1,267,083 of 2³⁴ assignments visited, so no count.
  `L16o`: no output before the 1,200 s limit. These are its results.
- **Distinct tuples.** `ixd` (binary index, a witness found, its index
  vector blocked, repeated) listed every reference tuple on the ten
  instances where it returned, each checked on the curve, and the network
  with all listed tuples blocked then counts 0; on `M3L8` (128 tuples) it
  was killed at the 1,200 s limit before printing a record
  (`runs/M3L8.ixd.TIMEOUT.txt`). `ixc` (every index vector pinned in the
  network and its sign vectors counted) reproduced the reference tuple lists
  exactly on all eleven instances and its per-tuple counts sum to the
  reference signed count. `ixc` does not depend on the witness search.
- **Cost against the Gröbner engine.** The recorded `f4_fp` wall time is
  between 14 ms (`F2`) and 2.2 s (`M3L8`). `ix` takes between 0.4 s and
  3.5 min. The leaner encoding removes the non-termination of `t2` at these
  sizes and leaves the Gröbner engine the faster oracle on every instance.
- **Why `ix` is still slow.** The counter enumerates the free input
  assignments (16 to 4,096 here) and evaluates the whole network on each: the
  network has 36,548 to 67,235 edges, most of them in the curve additions,
  the table lookups and the word assembly, not in the free input.

## Deviations from the protocol

- **Word assembly.** The crate has no public constructor that builds a
  multi-bit word from bits. Each looked-up coordinate is assembled from its
  ten bits with public gadgets (`integer_add` to weight a bit, `modular_add`
  under the field modulus to add, exact because every partial sum is below
  `p`). The protocol's lookup row described the bits only; this step is
  additional and adds edges.
- **Lookup check.** A network with every input pinned has no free input and
  the counter returns 0 for it, so check 2 leaves the index and sign free and
  requires the looked-up point to equal the row's coordinates (count 1,
  witness decoded). Check 3 counts beside one free bit pair.
- **Check 4 in process** covers five small instances; the per-instance runs
  cover all eleven.
- **`ixc`** was added after the blocking listing (`ixd`) proved incomplete
  in its first build (see the session log); it is listed in the table as an
  independent check.
- **Listing deadline.** `ixd` stops adding tuples at the 1,200 s deadline.

## Not attempted

`m ≥ 4`, `FB` above 16, other primes, exact variable elimination
(`width::plan`), a rerun of the Gröbner engine, any comparison with Pollard
rho or an external Gröbner tool, any extrapolation, and an uncontended
rerun of the wall times.

## Reproduction

```sh
cargo run --release --example prime_tensor_index_sign -- --selftest
cargo run --release --example prime_tensor_index_sign -- --instance M3L8 --method ix
cargo run --release --example prime_tensor_index_sign -- --instance M3L8 --method ixc
cargo run --release --example prime_tensor_index_sign -- --table research/prime_field_tensor_index_sign_20261214/runs
```
