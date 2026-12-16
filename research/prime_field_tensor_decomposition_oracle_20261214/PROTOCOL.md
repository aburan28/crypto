# Protocol: exact tensor counting as a point-decomposition oracle against the Gröbner engine (toy sizes)

Written 2026-12-15 (UTC) before any timed run. Branch
`opencode/prime-field-tensor-decomposition-oracle-20261214`, draft PR #8327.
Instrument: `examples/prime_tensor_decomp_oracle.rs`. Every number below is
`[pcc:unverified]`; no `PCC-*` id is minted.

## Question

On the same small prime-field point-decomposition instances, do the repository's
Gröbner engine (`cryptanalysis::f4_fp`) and the repository's exact tensor
counting (`cryptanalysis::hashed_ecdl::tensor`, the `hashed-ecdl-tensor`
crate) return the same answer, and what does each cost in its own counted
unit? The purpose is to learn whether exact contraction is a competitor at
these sizes. Nothing here is an attack, and nothing is claimed for sizes that
were not measured.

## Sources checked

- Repository: `docs/hashed-ecdl.md` (crate API: `Encoder`, `Counter::count`,
  backends `Direct`/`Functional`/`Recursive`); `crates/hashed-ecdl-tensor/src/{network,encoding,contraction,width,treewidth}.rs`
  (`width::plan`/`width::count` is bounded exact variable elimination with
  cutset conditioning); `src/cryptanalysis/f4_fp.rs` (degree-bounded F4 and
  substitution, `SolveReport::field_ops`); `src/cryptanalysis/ic_coordinate_degree.rs`
  and `research/ic_coordinate_rosetta_20261127/degree_study/` (the frozen
  fixture and its F4 degree study); `research/notes/index-calculus/RESEARCH_SEMAEV_DECOMPOSITION.md`
  (binary-curve note: no prime-field Gröbner record, not used as an instance
  source); `research/prime_field_msolve_crosscheck_20261214/` (this week's
  msolve cross-check: its frozen `fp_20261011` systems are random dense
  systems, not point-decomposition instances, so they are not used here).
- KB (revision `d47bbc4827ae4884b5df841f6110b2f2`, refreshed 2026-11-20, ready,
  `hybrid_current=false`): `source:744e839fd8bcaa9e43fb58b4abb2cdd7`
  `crypto-autoresearcher:knowledge/literature/KN-LIT-034.md` ("Fast counting
  with tensor networks": counting as contraction, treewidth/bond rank as the
  resource; the note itself says the full paper was not read) - informs the
  choice to report the elimination rank of each network next to its count;
  `source:ec1a01421b8dd0ee16615f52d5382f79`
  `crypto-autoresearcher:knowledge/leads/ecdlp/exotic/LEAD-EXO-holant-decomposition-count-network.yaml`
  ("proposals, predicted falsifiers, nothing measured" at evidence level
  `none`) - this run is the first measurement it asks for, at toy size;
  `source:84c3b19320482d9d1f80927f3e2edb39`
  `crypto-autoresearcher:knowledge/techniques/KN-TECH-013.md` (tensor-train
  contraction for counting). Queries: the mechanism, its negative form, the
  application and the crate name. No hit records a measured
  contraction-versus-Gröbner comparison on prime-field decomposition
  instances; that is a gap in the index, not proof of absence.

## Instances

All on the public frozen fixture `curve25519-shaped-fp1019-a5-r251-v1`
(`v² = u³ + 5u² + u` over `F_1019`, order-251 subgroup, generator
`(328,796)`), in its short-Weierstrass form exactly as
`ic_coordinate_degree::short_weierstrass_system` builds it. An instance is
`(m, FB, x_T)`; `FB` is a list of abscissae, `Q` the subgroup point with
abscissa `x_T` and smaller ordinate.

| id | m | FB | target | origin |
|:--|--:|:--|:--|:--|
| `F2` | 2 | the fixture's two factor points `[9]G`, `[27]G` | `[36]G` | frozen repository system `weierstrass-x-semaev` (2 variables, 3 equations), degree-study protocol `e43dc87d…` |
| `L4`, `L8`, `L16` | 2 | `x([i]G)`, `i = 1..v`, `v = 4, 8, 16` | planted: `P_1 + P_2` | new, deterministic |
| `L4o`, `L8o`, `L16o` | 2 | same | `[100]G` (not built from FB points) | new, deterministic |
| `M3L4`, `M3L8` | 3 | `x([i]G)`, `v = 4, 8` | planted: `P_1 + P_2 + P_3` | new, deterministic |
| `M3L4o`, `M3L8o` | 3 | same | `[100]G` | new, deterministic |

The new instances are frozen by this table and by the SHA-256 of their
polynomial systems, printed by `--list` and stored in `inputs.jsonl`.

**Seeds.** No random input is used: every instance is fixed by the table and
public constants, and no method draws randomness (the F4 substitution uses its
fixed root split stream). No seed manifest is required under
`docs/experiment-seeds.md`; nothing is sampled.

## Answer definition (identical for both methods)

- *System solutions*: the ordered tuples `(x_1..x_m) ∈ FB^m` with
  `S_{m+1}(x_1..x_m, x_T) = 0` over `F_1019` (`S` from
  `semaev_prime_poly`, matching the frozen system's own expansion).
- *Verified tuples*: system solutions for which signs `ε_i ∈ {±1}` exist with
  `Σ ε_i P_i = Q`, `P_i` the curve point of abscissa `x_i`.
- *Signed tuples*: the pairs (tuple, sign vector) that satisfy the sum.

`brute` enumerates `FB^m` and gives all three numbers; it is the reference.
A method *agrees* when its answer equals the reference on the numbers it
claims.

## Methods and counted units

| method | what runs | counted unit |
|:--|:--|:--|
| `gb` | `f4_fp::solve` on `F(x_i) = 0`, `S_{m+1}(·, x_T) = 0`, Grevlex, degree bound 16 | `field_ops` (F_p multiplications in row reduction), solving degree, largest matrix |
| `t1` (m = 2 only) | the same equations as a `hashed-ecdl-tensor` network (`Encoder::semaev_s3_zero`, membership product, canonical range), `Counter::count` with the built-in backend | meter steps, functional assignments visited, pruned blocks; backend reported |
| `t2` | the group law with signs (`Encoder::input_point`, membership, `point_add`, `assert_point_equal`), `Counter::count` | same |
| `w1`, `w2` | bounded exact variable elimination (`width::plan`, `width::count`) of the `t1`/`t2` networks, rank policy 16 then 20, at most 16 cut bits | plan rank, cut bits, meter steps; a plan that does not fit is the result |

`Direct` enumeration of all network edges is not attempted: the networks have
hundreds of edges and the backend visits `2^edges` assignments.

`gb` reports system solutions and verified tuples; `t1` reports system
solutions; `t2` and `w2` report signed tuples; `w1` reports system solutions.
Each tensor method also decodes one witness and verifies it on the curve.

## Conditions

One thread (`RAYON_NUM_THREADS=1`), one process per (instance, method), each
through `exp compute`, 20 minutes wall per process (`timeout 1200`); a process
that hits the limit or a resource limit keeps its partial output and that is
its result. Same host for both methods. Wall time is a practicality note.

## Encoding check (before any timed run)

1. `--selftest`: `[9]G`, `[27]G`, `[36]G` recomputed from the generator equal
   the fixture coordinates; `[9]G + [27]G = [36]G`; `[251]G = O`; `S_3`
   vanishes on the planted relation and on every sum of two subgroup points
   in a 39 × 39 grid checked against the group law.
2. The frozen `weierstrass-x-semaev` system must equal the rebuilt system
   term for term (asserted in `gb` on `F2`).
3. `t1` on every m = 2 instance and `t2` on every instance must equal the
   brute-force count. A mismatch invalidates the comparison and is reported.

## Outcomes and what they would mean (at these sizes only)

- Counts agree everywhere: the tensor encoding is a correct oracle; the cost
  comparison stands as measured.
- A tensor count differs from brute force: encoding defect; no cost statement
  is made until it is fixed and the check passes.
- `w1`/`w2` fit rank 16 or 20: report elimination cost next to the functional
  backend. They do not fit: exact elimination of these networks is not
  available under the policy, which is itself the finding for this encoding.
- `gb` finishes with fewer counted operations and less wall time than the
  tensor counter on every instance: at these sizes the Gröbner engine is the
  competitor to beat and contraction is not one. The reverse where it occurs
  is reported where it occurs, without extension to other sizes.

Not attempted: m ≥ 4, FB above 16, primes other than 1019, any comparison
with Pollard rho, any external Gröbner tool, any extrapolation.
