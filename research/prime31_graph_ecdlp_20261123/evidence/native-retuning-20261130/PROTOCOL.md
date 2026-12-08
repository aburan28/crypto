# Native Prime31 graph retuning development protocol

The historical arithmetic, public B677 fixture and optimized graph collector
are reused. Replay the 8-lane archived collector out of its graph seed-panel
closure with the frozen lock. Its exact source matches collector revision
`ca2cab3b1c2fe113639657e9aac2eb558ab7eaf7`. Replay the current pre-change
collector with the same arithmetic and fixture before testing the variant.
Both historical replays use `40 12345678 4`; the published normalized digest
starts `a3f1e8a9`. This is a correctness gate.

Compare total support sizes 677, 900, 1050, 1200 and 1500. Every arm keeps the
same 168 large-prime Y7 points and the same order of the original hybrid
fixture. Append canonical affine points in increasing x from zero, skipping
occupied x and zero ordinates. All appended points are regular columns. This
defines a nested enlarged support, without an assertion that its auxiliary
selector structure is unchanged. Charge generation, setup, collection, replay,
rank and verification on each cold solve. Use the lever-8 collector and one
thread with the 40-query cap. Retain unsuccessful cells. One thread avoids
discarded speculative queries in the multicore producer's work ledger.

Use ten frozen target and residual seeds, with common targets and residual
coefficient streams across support sizes. The runner turns target seeds into
public points. The solver accepts only coordinates and residual seed. Rotate
the five support arms by replicate and place one historical, matched RhoV3 v5
and v6 process in the same rotation. Alternate the rho policy order by walk
seed parity as in the existing wrapper. Repeat replicate-zero B677 and rho
as A/A. Compare component work and cold process wall. The v5/v6 wrapper runs
both policies per process, so retain each policy's own internal wall time
and describe the process wall as a combined diagnostic.

Check exact public-point recovery, every signed relation and residual
coordinate independently from the retained JSON. Check common residual
prefixes across B, complete pair scans and the existing B677 normalized
digest through both the legacy and new entry points. Preserve raw stdout,
stderr, seeds, build source hashes, process exits and budgets. This is shared
host development work. S3 and promoted isolation checks are separate.
