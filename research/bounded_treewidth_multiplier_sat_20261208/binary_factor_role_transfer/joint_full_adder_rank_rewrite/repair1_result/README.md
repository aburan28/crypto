# BTMS1 joint full-adder proof-repair result

Verdict: **`ORDER_GADGET_CORPUS_EXHAUSTED`**. The repaired proof boundary
passes, the SAT and independently typed native censuses agree exactly, and the
complete frozen `K=1..5` corpus contains 39 canonical five-gate full-adder
pairs. None passes the compatibility screen at both disclosed widths, so no
candidate reaches deep ordering, resource or rank promotion. `[pcc:unverified]`

## Complete bounded census

| Gate count | SAT pairs | Native pairs | Final proof mode |
|---:|---:|---:|---|
| 1 | 0 | 0 | self-certifying input |
| 2 | 0 | 0 | proof-dependent |
| 3 | 0 | 0 | proof-dependent |
| 4 | 0 | 0 | proof-dependent |
| 5 | 39 | 39 | proof-dependent |

Both censuses produce aggregate digest
`80985fa8131e250c339c86e39421d05e98d5291eca6a05dc0523c7707427432d`.
SAT blocks 180 raw topological serializations; native canonical augmentation
examines 3,508,023 extensions. The planted full adder is present in both
corpora, both reject the final-AND mutation, and the selector-blocker mutation
is detected.

## Repaired proof control

The independent sentinel reproduces proof-dependent mode, rejected empty
proof, rejected line 182 and accepted line 183 before any new CaDiCaL call.
The `K=1` terminal CNF then enters the repaired self-certifying mode: empty and
full proofs are accepted and the exact unit-propagation marker appears once.
The `K=2..5` terminal CNFs retain adjacent rejected/accepted prefix boundaries
at 43/44, 144/145, 1215/1216 and 10562/10563. Every cell is admitted.

## Structural screen

| Operand width | Frozen baseline | Candidate range | Compatibility passes |
|---:|---|---|---:|
| 3 | width 8, 6,482 ops | all width 8; 6,336–7,728 ops | 0 / 39 |
| 4 | width 13, 101,006 ops | widths 12/13/14: 3/34/2; 93,724–199,820 ops | 1 / 39 |

The compatibility gate requires both MinFill and MinDegree champions to be no
worse than the frozen baseline and the pooled strict tuple to be smaller, at
both widths. Every pair fails width three; therefore the one width-four pass
is not an all-width survivor. There are zero compatibility, deep, non-rank or
fully qualified survivors and no champion.

Both frozen anchors replay: all 64 width-three and 256 width-four
multiplications pass, baseline and sum-only predecessor hashes match, and the
outer-AND and planted-final-AND mutations are detected at both widths. No
secret signs, indices, pair tables, half tables or relation records enter the
run.

## Two-call custody and raw artifacts

The exact receipt-bound runner exits zero twice. Each call creates 749 files
and 34,360,902 file bytes. Relative trees, outer stdout and outer stderr are
byte-identical; both stderr captures are empty. Each 748-entry internal
manifest was replayed against every named file before packing.

The 1,502-file, 68,723,608-byte two-call tree is stored losslessly in
[`runs.tar.xz`](runs.tar.xz), SHA-256
`f12a2b7461560988237df20b66bca2d390bfbc55763c18cf86e1e07f3f3309e3`,
1,892,244 bytes. It was packed with GNU tar 1.35 and xz 5.8.1, level 6,
single-threaded, using the repository's normalized owner, mode, path-order and
mtime recipe. Extraction matches the loose tree and a second pack is
byte-identical.

```sh
cd research/bounded_treewidth_multiplier_sat_20261208/binary_factor_role_transfer/joint_full_adder_rank_rewrite/repair1_result
sha256sum -c runs.tar.xz.sha256
xz -t runs.tar.xz
tar -xJf runs.tar.xz
```

The primary and repeat report hashes are both
`69281db4d4b47956047dfdcdff96a4209ce4fe7409136675263784f7009d7058`;
their manifest hashes are both
`13efd40a6b1645a352d9c7e007f2bc2d60e388f922d545c3cc77bd817e660324`.
Machine-readable custody and control values are in
[`SUMMARY.json`](SUMMARY.json).

## Claim boundary and next lead

This exhausts only the exact frozen two-output XOR2/AND2/OR2 DAG grammar
through five gates and its disclosed width-three/four compatibility screen. It
does not exhaust Boolean tensor rewrites generally, open width five, establish
a family invariant or alter the complete index-calculus cost model.
`[pcc:unverified]`

The next best prime-field lead is the support-selector SAT oracle: generate
the exact EC-sum predicate from a typed canonical IR, compare the selector
bit-circuit backend against the RR9 coefficient tower and generic MITM, and
admit held-out scaling only after exhaustive tiny equivalence, mutation
controls, witness replay and fully charged extraction costs.
