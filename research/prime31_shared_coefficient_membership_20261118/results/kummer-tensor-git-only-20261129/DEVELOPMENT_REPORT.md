# Prime31 exact Kummer tensor/DD development report

Status: development ladder complete; held-out topology and orders frozen before
B12. All measurements and conclusions are `[pcc:unverified]`. This study is
Git-only and does not use S3.

## Outcome

The exact Kummer-state formulation is correct on the frozen controls and gives
a stable stage-level constant factor over generic signed affine 4+4 MITM. It
does **not** show a better exponent on B2, B3, B4, B6, or B8.

- Direct Kummer messages use almost exactly one half of the generic affine
  retained bytes and one half of the fair root probes.
- Tensor construction uses 0.424--0.472 times the additions charged across the
  two generic affine halves.
- Four-slot support and selected execution grow with local exponents near four.
- Every tested DD order evaluates the complete prefix tree. At alphabet size
  `q=2B`, transitions are exactly `q + q^2 + q^3 + q^4`; all observed affine
  collisions occur at the terminal layer and cannot reduce compiler work.
- The B8 topology rewrite changes the best split but not the exponent.

This is not an index-calculus speedup claim. The held-out ladder is required to
decide the frozen structural and constant-factor gates.

## Development evidence

| B | four-slot Kummer entries | pair probes | selected probes | support exp. | pair exp. | DD transitions/half | DD exp. | tensor/generic bytes | tensor/generic additions |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 113 / 113 | 144 | 257 | -- | -- | 340 | -- | 0.5022 | 0.4235 |
| 3 | 604 / 604 | 684 | 1,288 | 4.1340 | 3.8429 | 1,554 | 3.7479 | 0.5004 | 0.4402 |
| 4 | 1,961 / 1,961 | 2,112 | 4,073 | 4.0935 | 3.9190 | 4,680 | 3.8322 | 0.5001 | 0.4513 |
| 6 | 10,153 / 10,153 | 10,512 | 20,665 | 4.0554 | 3.9581 | 22,620 | 3.8858 | 0.5000 | 0.4647 |
| 8 | 32,768 / 32,365 | 33,024 | 65,389 | 4.0298 | 3.9791 | 69,904 | 3.9220 | 0.5000 | 0.4724 |

The largest development support occupies only `3.05181e-5` of the
1,073,723,416 Kummer classes, so field saturation does not explain the observed
growth. Exact internal-message sizes, `entries/B^k`, counter widths, search
costs, memory ratios, and evidence hashes are in `development-metrics-v1.json`.

Cold topology search is also near quartic: adjacent search-probe exponents are
3.8322, 3.8820, 3.9165, and 3.9414. At B8 the search charges 1,206,016 pair
probes before the 65,389-probe selected execution.

## Correctness controls

The immutable implementation passed 28 release tests and strict clippy before
measurement. Development evidence then passed all of the following:

- natural and planted tensor construction produce identical target-independent
  supports at every size;
- every generic affine support projects exactly to the Kummer support;
- all 24 DD orders per half agree with complete `(2B)^4` enumeration;
- natural B2/B3/B4/B6 negatives agree across candidate and generic controls;
- natural B8 and every planted target produce independently replayed witnesses;
- no secret witness, pair table, or half table enters candidate construction.

B8 generic query code reports the left support even though the selected right
support is slightly smaller. Raw evidence is unchanged; fair comparison uses
the minimum of the two independently enumerated affine support sizes.

## Frozen held-out choice

The unique B8 topology winner is
`(((0,1),(2,7)),((3,4),(5,6)))`, four probes ahead of the runner-up. Its frozen
score tuple `(B8,B6,B4)` is `(65389,20665,4073)`. All orders tie at B8 and in
the required B6 tiebreak, so canonical DD orders `[0,1,2,7]` and `[3,4,5,6]`
are frozen.

The machine-readable binding is
`amendment-kummer-tensor-holdout-v1.json`. Held-out B12/B16/B31 will execute
only this topology and these orders. No held-out input or support was inspected
before this amendment.

## Decision boundary

The explicit sparse tensor/ordered-DD lead is exhausted only if neither frozen
held-out gate passes. If a gate passes, the next obligation is an independent
replay followed by a complete relation-collection and sparse-linear-algebra
cost model. A small relation predicate or a stage-level constant factor alone
does not establish a prime-field index-calculus improvement.
