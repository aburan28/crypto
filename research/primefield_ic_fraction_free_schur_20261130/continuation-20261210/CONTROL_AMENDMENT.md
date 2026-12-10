# Protocol 018 chart-0 random-control attribution amendment

Frozen: 2026-12-10T16:34:32Z, before either new control invocation.
Status: `[pcc:unverified]`.

## Purpose and inherited evidence

The frozen candidate is not retried or replaced. The December 7 custody record
already fixes candidate A as exit 124 after 900.09 seconds with no scientific
JSON and candidate B as an interrupted execution session with no terminal
resource record. `CHART0_CLOSEOUT.json` therefore remains
`chart0_git_local_incomplete`.

This amendment executes only the two previously unopened, realized-support-
matched random controls. Its purpose is attribution: determine whether the
same symbolic construction and lexicographic solver also hit the 900-second
wall on the frozen random pencil. It cannot repair the incomplete candidate
pair or advance the full Protocol 018 panel.

## Frozen inputs and order

- Source commit: `986935b92d8ac310806b1a2ab10214da41163050`.
- Cell/chart: `p=31,n=5,fresh`, chart 0.
- Arm: `--random-control`; candidate execution is forbidden here.
- Replicates: random A, then random B, without early stopping.
- Limit per producer: 900 wall seconds, 4 GiB virtual address space, one
  Python solver process.
- Python 3.12.14, SymPy 1.14.0, `/usr/bin/timeout` SHA-256
  `6ca1891dfc0b05d7680770c2884c0391b92467c7bb6500a5c84677e6481739f1`.
- Producer/verifier hashes remain exactly those in `SOURCE_CHART0.json`.
- Runtime and sampled process-tree RSS are external receipts and never enter
  canonical scientific JSON.

If a producer emits complete JSON, run the frozen independent verifier and its
mutations under the same 900-second/4-GiB envelope. Missing or partial JSON is
not passed to the verifier.

## Decisions

- `RANDOM_CONTROL_COMPLETE`: A and B complete, are byte-identical, and both
  independent verification/mutation runs pass.
- `RANDOM_CONTROL_TIMEOUT`: at least one random replicate exits 124 with no
  complete scientific JSON. This supports only a bounded generic-solver-wall
  observation, not a lower bound.
- `RANDOM_CONTROL_INVALID`: source mismatch, A/B mismatch, mutation acceptance,
  malformed completed JSON, support mismatch, or wrapper custody failure.

No outcome establishes scalar recovery, subexponential complexity, a complete
ECDLP algorithm, or a mathematical impossibility result.

## Environment interruption note

An earlier November 30 candidate-A process on the predecessor Cloud workspace
was last observed at 334 seconds, 99.8% CPU, 122,224 KiB RSS, and zero-byte
stdout/stderr. That workspace was replaced before a terminal record existed.
It is not a timeout, replicate, or scientific result. The later December 7
candidate A receipt is the only terminal candidate-A evidence used here.
