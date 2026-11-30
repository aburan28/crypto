# Round72 paired tails and FLINT row evaluation

Local engineering diagnostic outside the admitted IC table.
[Study](../../research/p192_round72_tail_multipoint_20261130/README.md),
[complete results](../../research/p192_round72_tail_multipoint_20261130/RESULTS.md),
[results PDF](RESULTS.pdf), [run PDF](RUN.pdf),
[protocol](../../research/p192_round72_tail_multipoint_20261130/PROTOCOL.md).

F211 CPU ratios to explicit-tail/direct evaluation:

| Variant | sqrt layout | cubic layout |
|---|---:|---:|
| Paired tail / direct | 1.064827641 | 1.310573927 |
| Explicit tail / FLINT rows | 0.708033128 | 0.694321675 |
| Paired tail / FLINT rows | 0.716905771 | 0.607389344 |

Lower is better. These are native-recorded medians of normalized batches,
nine rounds with two replicas and two fixed targets per repetition. All F211
A/A conditions pass; P192 timing fails baseline A/A and is retained only in
the report. No unchanged retry or relaxed cutoff. All 398 full-CM solver
ledgers match per arm; transport costs remain separate. [pcc:unverified]

8,916 cross-arm result comparisons, 5,944 surface-fingerprint comparisons,
2,158 unchanged predecessor ledgers and 8,704 ordered journals pass. Fresh
native replay matches all eight result files; five deliberately modified
copies are rejected. Shared arithmetic is not independent arithmetic
replication. Raw and qualification archives plus hashes are linked in the
study README. [pcc:unverified]

Instrumented queries include setup, conversion, destruction, guards,
recovery, verification and JSON construction. Fixture/reference/four-arm
qualification setup is recorded separately. The complete computation is
included in timing, while FLINT/GMP internal arithmetic is opaque in the
logical counter ledger. Local Xeon Platinum 8573C/CPU0, partial host
visibility, no L2 admission. The resident Rust compiler was paused during
the native window. Local/Git custody; no S3 admission. [pcc:unverified]

External complete-extractor comparison: not run; this compares four native
component variants. No fastest-implementation, one-target ECDLP price,
matched-rho or full-order P192 extraction claim. The row backend is not KU
MME. Full-order extraction remains open. [pcc:unverified]

![Recorded costs and CM controls](query-costs.svg)

[Presentation-only plot source](../../research/p192_round72_tail_multipoint_20261130/plot_results.py).
