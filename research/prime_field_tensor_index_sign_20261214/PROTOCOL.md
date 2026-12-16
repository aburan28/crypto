# Protocol: index-and-sign tensor encoding as a decomposition oracle, beside the Gröbner engine (toy sizes)

Written 2026-12-15 (UTC) before any timed run. Branch
`opencode/prime-field-tensor-index-sign-20261214`, draft PR #8350. Conductor
task T-865. Instrument: `examples/prime_tensor_index_sign.rs`. Every number
below is `[pcc:unverified]`; no `PCC-*` id is minted.

This is the next step proposed by PR #8327
(`research/prime_field_tensor_decomposition_oracle_20261214/REPORT.md`).

## Question

On the PR #8327 point-decomposition instances, does a tensor encoding in which
each summand is written as a factor-base index and a sign bit (a table lookup
supplies the coordinates) return the reference answer, and what does it cost
beside the Gröbner engine `f4_fp`? PR #8327's coordinate encoding (`t2`) gave
no count within 1,200 s on any instance. The question is whether the leaner
free input changes that at the measured sizes. Nothing is claimed for sizes
that were not measured.

## Sources checked

- PR #8327 (`REPORT.md`, `PROTOCOL.md`, `runs/`, on branch
  `opencode/prime-field-tensor-decomposition-oracle-20261214`, head
  `6125e3f40d` when read): instances, answer definition, Gröbner figures and
  the proposed next step. All are taken from there unchanged.
- Repository: `docs/hashed-ecdl.md` and
  `crates/hashed-ecdl-tensor/src/{encoding,network,contraction}.rs` (the
  public `Encoder` gadgets `input_word`, `constant`, `pad`, `assert_equal`,
  `not`, `and`, `or`, `integer_add`, `less_than`, `point_add`,
  `assert_point_equal`, `constant_point`, `mark_interface`, `finish`;
  `Counter::count`, `Counter::witness`). No crate source is edited.
- KB (revision `d47bbc4827ae4884b5df841f6110b2f2`, refreshed 2026-11-20,
  `ready`, `hybrid_current=false`), queries: the mechanism ("tensor network
  counting point decomposition factor base index one-hot encoding"), its
  negative form ("index-and-sign encoding summands tensor contraction
  decomposition oracle no speedup") and the crate name. The hits
  (`source:8ff05bcd23839f359eab3eb61042d37a`, a source index;
  `source:c64fba0cf62e1a2a6f8857a72d30ab17`, the native hashed ECDL audit;
  `source:292a4a43a6b9a268efa5131d2ce21443`, a session-log entry on
  meet-in-the-middle lookup tables) record no measurement of an index-and-sign
  tensor encoding on prime-field decomposition instances. That is a gap in
  the index, not proof of absence.

## Instances

The eleven instances of PR #8327, unchanged, on the public frozen fixture
`curve25519-shaped-fp1019-a5-r251-v1` (`v² = u³ + 5u² + u` over `F_1019`,
order-251 subgroup, generator `(328, 796)`), in its short-Weierstrass form.
`FB` is a list of curve points `[i]G`, `i = 1..v`, except `F2`, whose `FB` is
`[9]G, [27]G`.

| id | m | FB | target |
|:--|--:|:--|:--|
| `F2` | 2 | `[9]G`, `[27]G` | `[36]G` |
| `L4`, `L8`, `L16` | 2 | `x([i]G)`, `i = 1..v`, `v = 4, 8, 16` | planted `P_1 + P_2` |
| `L4o`, `L8o`, `L16o` | 2 | same | `[100]G` |
| `M3L4`, `M3L8` | 3 | `x([i]G)`, `v = 4, 8` | planted `P_1 + P_2 + P_3` |
| `M3L4o`, `M3L8o` | 3 | same | `[100]G` |

The instrument prints each instance's factor-base coordinates and target in
every record (`fb`, `target`); `runs/inputs.jsonl` holds them.

**Seeds.** No random input is used and no method draws randomness: every
instance is fixed by the table and public constants. No new seed is needed
and no seed manifest is required under `docs/experiment-seeds.md`.

## Answer definition (that of PR #8327)

A *signed tuple* is a pair `((j_1..j_m), (ε_1..ε_m))` with
`Σ ε_i P_{j_i} = Q`. A *tuple* is an index vector for which some sign vector
works. `brute` enumerates every index vector and every sign vector and is the
reference: it gives the number of signed tuples, the number of tuples and the
list of tuples.

## Encoding

For each summand the network has free input bits for an index and one sign
bit. A table lookup maps the index to the coordinates of the factor-base
point; the sign bit selects `y` or `−y`; `Encoder::point_add` adds the
summands; the sum is asserted equal to the constant target point. The count
of the network is the number of signed tuples. Two index representations:

| method | index | free bits per summand | lookup |
|:--|:--|:--|:--|
| `ix` | binary, `⌈log₂ v⌉` bits, constrained below `v` when `v` is not a power of two | `⌈log₂ v⌉ + 1` (2 to 5) | one AND of index literals (or their negations) per table row; each coordinate bit is the OR of the rows that set it |
| `oh` | one-hot, `v` bits constrained to exactly one (their integer sum is 1) | `v + 1` (3 to 17) | each coordinate bit is the OR of the rows that set it |

Both are compositions of the crate's public gadgets; `Encoder::and` folds a
constant operand, so a table bit that is 0 removes its row from an OR and a
table bit that is 1 leaves the row's selector. No new gadget was needed.

Counted unit, as in PR #8327: meter steps, functional assignments visited,
pruned blocks, and the backend used; the number of network edges is reported
beside them. The Gröbner engine's unit is `F_p` multiplications; the units
are not convertible and no ratio is given. Wall time is a practicality note.

`ixd` lists the distinct tuples of an instance by blocking: it finds a
witness, excludes its index vector, and repeats until the network has none.
It reports the number of tuples, whether the listing completed, and whether
every listed tuple was checked on the curve. Its count is compared with the
reference list and with the solution count the Gröbner engine recorded.

## Gröbner figures

The Gröbner engine is not run again. Its figures are the PR #8327 records
(`runs/<id>.gb.json` on that branch), copied into `runs/` as
`<id>.gb.json` with the SHA-256 of each source file in `GB_SOURCE_SHA256`.
They were measured on this host with one thread under the same 1,200 s limit
on 2026-12-15, hours before this run and not interleaved with it.

## Conditions

One thread (`RAYON_NUM_THREADS=1`), one process per (instance, method), each
through `exp compute` on one CPU of the experiments pool, 20 minutes wall per
process (`timeout 1200`); a process that hits the limit or a resource limit
keeps its partial output and that is its result. Meter limit 4·10⁹ steps, as
in PR #8327.

## Encoding check (before any timed run)

1. Fixture: `[9]G`, `[27]G`, `[36]G` equal the published coordinates and
   `[9]G + [27]G = [36]G`; `[251]G = O`.
2. The lookup on its own, in both encodings: for every table row and sign of
   every instance, the network with that index and sign pinned equal to
   constants is counted and must have count 1 with the looked-up point equal
   to the row's coordinates with the chosen sign.
3. The known relation `[9]G + [27]G = [36]G` as an instance: with both
   indices and signs pinned to it, the network has count 1.
4. `ix` and `oh` equal the reference signed count on every instance, and the
   witness each decodes is checked on the curve.

A failed check stops the measurement until it is fixed.

## Outcomes and what they would mean (at these sizes only)

- Both encodings equal the reference on every instance: the index-and-sign
  encoding is a correct oracle for signed tuples at `m ≤ 3`, `FB ≤ 16`,
  `p = 1019`; the cost comparison stands as measured.
- An encoding differs from the reference, or a witness fails on the curve:
  encoding defect; no cost statement is made for it until fixed.
- An encoding returns no count within 1,200 s on an instance: that is its
  result for that instance. If that holds at every `FB`, the leaner free
  input did not make the built-in backend finish at these sizes.
- An encoding finishes where `t2` did not, and slower than the recorded
  Gröbner wall time on every instance it finishes: the encoding is now
  usable and the Gröbner engine remains the faster oracle at these sizes.
- An encoding is faster in wall time than the recorded Gröbner figure on an
  instance: reported for that instance, beside the fact that the two were not
  interleaved, and without extension to other sizes.

Not attempted: `m ≥ 4`, `FB` above 16, other primes, exact variable
elimination (`width::plan`), a rerun of the Gröbner engine, any comparison
with Pollard rho or an external Gröbner tool, any extrapolation.
