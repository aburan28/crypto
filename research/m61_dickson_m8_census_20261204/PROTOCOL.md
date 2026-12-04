# Frozen plan: exact m8 Dickson relation census on one E40 toy field

Date: 2026-12-04 UTC. This protocol precedes the native scientific call.
It is a scoped follow-up to the [four-column y-chart](../m61_dickson_y_matrix_20261204/REPORT.md)
and the separately developing m5 study. No `PCC-*` claim, ECDLP solver,
matched-rho speed claim, or fast m8 extractor is proposed.

**Pre-run amendment at 04:17 UTC:** the first committed version fixed
`p=131071,B=32`. Before any scientific census, a native Rust input-sizing
probe (no residual or relation enumeration; source SHA-256
`7ca315ecb2c6ad6b3e3981f45e9ce9af0afdff8f46888844e70a6a19a8864951`)
found only 11 lifted columns and a uniform-sum expectation of 0.322 rows
for that input. `p=131071,B=64` has 38 lifted columns but needs about
1.18 million explicit four-sum entries and has about 95,555 expected rows,
which risks the fixed caps. The amended **single scientific input** is
`p=8191,B=32`: 18 lifted columns, 48,960 expected four-sum entries and
about 1,396 expected rows. Its group order `8024=8·17·59` has a small
largest prime subgroup (`r=59`), so rank is a small-subgroup control. The
initial p131071/B32 registration remains in Git history; it was never run.

## Question and fixed inputs

On `E/Fp: y²=x³−3x+40`, fix `p=8191` and dyadic `B=32`. Form the
distinct rational x-columns among the roots of `D_B(x)=0`. For each x,
choose the smaller rational ordinate as the canonical base point; include
both signs except when `y=0`, whose two signs are the same point and are
counted once. The producer constructs roots from a deterministic norm-one
torus Cayley seed (least successful `u≥2`); the verifier enumerates all
`x∈Fp` and evaluates `D_B(x)` directly. Both check the curve equation,
root count, unique columns and y lifts.

Count `N=#E(Fp)` exactly by all x values. Factor N by deterministic trial
division and let `r` be its largest prime divisor and `h=N/r`. Scan
affine curve points in increasing x, then smaller y, and choose the first
`G=[h]P` with `G≠O`, `[r]G=O`, and `±G` outside the signed base. The
fixed nonzero **known-log** residual is `R=G` (log 1 relative to G),
given to the relation search only by its coordinates. If no such G
exists, or fewer than eight distinct base columns lift, stop with an
explicit ineligible result; do not substitute a field, base or target.

The exact relation universe consists of all choices of eight distinct
base x-columns and one allowed sign per column whose elliptic point sum
is R. A row is its sorted eight `(column_index,sign)` pairs. For a
full-group relation, project by h to the r-torsion and record the sparse
row over `F_r`. Measure column coverage and rank over `F_r`; if the
projected base points cannot all be expressed in `<G>`, label that
separate subgroup obstruction rather than inventing logs. `R=G≠O`
avoids the forced homogeneous-row rank defect of an identity residual.

## Reference enumeration and exactness

Build the **explicit** signed four-column table, one entry per four
distinct columns and sign assignment, keyed by the full affine point
sum (including infinity). For every table entry A, look up all entries
with sum `R−A`, reject overlapping columns, and deduplicate the sorted
eight-label row. Count every table entry, complement lookup, matched
pair, overlap rejection and duplicate. Check the 70 ordered 4+4
partitions per accepted eight-row as a completeness invariant, and
independently replay every accepted row by group addition. A zero-row
result is a certified miss only within this fixed finite universe after
the table, partition invariant and independent verifier pass.

For each accepted row, interpolate the unique normalized section in
`L(9O)` through the eight signed leaves and `−R`:

`F(x,y)=A_4(x)+y(x³+u x²+v x+w)`.

The 9 point evaluations form 9 linear equations in the other 8
coefficients. Solve over `Fp`, require consistency and rank 8, replay
all 9 zeros, and record the histogram of `u`, distinct u count and
largest bin. Independently check that
`[f(x)(x³+u x²+v x+w)²−A_4(x)²]/(x−r_R)` is a monic octic whose eight
leaf x values are roots and which divides `D_B(x)`. The verifier uses
separate point arithmetic, root generation, section interpolation and
rank code, and compares the complete sorted row set and counts.

Producer and verifier shall expose native `self-check` controls on the
fixed `p=8191,B=16` E40 toy: curve law/identity/negation, deterministic
root and point enumeration, one planted signed distinct-column row
formed from the first eight sorted rational columns with positive
canonical signs and their computed sum, and deliberate one-field
mutations of a saved row, residual, section coefficient and rank. A separately copied
immutable qualifier is run before the census and its binary hash,
exit and raw output are recorded. Keep distinct build, pre-call and
post-call manifests; refuse replacement of a pre-call manifest.

## Limits, cost ledger and outcomes

One source-frozen local run, one Rust thread, a new empty evidence
directory, per-child `RLIMIT_AS=536870912` bytes (512 MiB), 120 s
producer wall and 120 s independent verifier wall. Record each process
wall/CPU/peak RSS, exit and stdout/stderr hashes. A timeout, allocation
failure, malformed output, failed self-check, incomplete row replay,
failed section check or verifier disagreement is **undetermined**, not a
zero-row census. Do not raise a cap or rerun after seeing the outcome;
new source/caps need a new labelled attempt.

The ledger separates field additions, multiplications, inversions,
group additions, root/base construction, exact group-order census,
four-sum table generation and storage, complement searches, matching,
deduplication, section interpolation, rank and independent replay.
Report the exact signed eight-tuple universe and the uniform-sum
model `λ₈ = signed_eight_tuples/N`, alongside observed rows. A single
residual cannot establish a yield distribution or coefficient
uniformity; a histogram only tests this one finite slice. The explicit
4+4 table has `Θ(L⁴)` entries and is solely a truth reference. It
cannot meet the sought `Õ(B²)` cold multi-output extraction cost.

If the census completes, compare observed rows/coverage/rank and the
u histogram with the model at this toy input; state how many more
independent rows would be needed if rank is short. If it is censored,
retain the raw partial record and name the phase and resource that
failed. In either case the missing algorithmic obligation remains a
target-guided, miss-inclusive extractor returning `Ω(B)` independent
m8 rows in `Õ(B²)` total **including setup** and an arbitrary-target
descent at the same cost; finite tuple density alone is not that
extractor. A valid cold ECDLP cost would also need sparse linear
algebra, subgroup/cofactor handling, rank, witness verification and a
matched-rho comparison.

Relevant sources checked: [m4 y-chart protocol](../m61_dickson_y_matrix_20261204/PROTOCOL.md),
[root-spectrum report](../m61_root_spectrum_20261203/REPORT.md),
[six-sum grid report](../m61_five_sum_grid_20261129/REPORT.md),
[Semaev 2004](https://eprint.iacr.org/2004/031.pdf), and
[Petit–Kosters–Messeng 2016](https://christophe.petit.web.ulb.be/files/16PKC_primeECDLP.pdf).
The repository research KB is unavailable in this sparse runtime; no
literature-absence or novelty conclusion follows.
