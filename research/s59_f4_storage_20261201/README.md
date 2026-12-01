
## Candidate executable correctness

The release candidate was exercised on the archived S59 case, both
depth-four development cases, and the P-521 control with one Rayon worker.
The switches-off, borrow, support-only, and combined configurations
completed all 32 target attempts. In each configuration each planted input
gave one signed verified relation and each random input gave zero. Relation
keys, oracle results, solver step counts, maximum columns and nonzero
entries, and field multiply-add counts matched within every case. Every
reported signed relation also passed an independent integer group addition.
The [correctness records](candidate-correctness.jsonl) identify the tested
binary. This pass uses one candidate executable for all configurations and
qualifies correctness only. The held-out seeds remain reserved for the
frozen-baseline comparison.
