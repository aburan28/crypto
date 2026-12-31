# Row 8 phase 2: a faster group law at the genera that matter, measured, and
# the repricing it implies [pcc:unverified]

Study `research/rho_audit_row8_20261231`, part II. Phase 1's protocol
(`PROTOCOL.md`), seeds (`seeds.json`) and freeze (`FROZEN.sha256`) are left
byte-identical; this file is the phase-2 preregistration and is frozen in
`FROZEN_PHASE2.sha256` before the measurement that feeds a verdict.

## 0. Why there is a phase 2

Phase 1 priced one Cantor group operation at the row-8 cells and bounded what
any faster group law in a bounded family could recover (`B`, the larger of two
accounting floors). Under the frozen rule of `PROTOCOL.md` §7 one at-risk cell
returned **can still flip** (g = 6, p = 31: `E(B) = 1.010`) and one missed it
by a hair (g = 8, p = 17: `E(B) = 0.981`). [pcc:unverified] Both readings rest
on Floor B, which *credits* a hypothetical law with deleting the whole
reduction loop; no such law was run. The lesson of PR #29 is that an estimate
is not a result in either direction, so phase 2 replaces the credit with a
measurement: a faster group law is written at the genera that matter, checked
against Cantor for exact identity, measured on the same walk, and the row is
repriced at the **measured** factor.

## 1. The law (frozen description)

`NagaoJ`, a new module `src/cryptanalysis/genus_ladder_nagao.rs` in the
instrumented worktree, additive to the crate: no existing file changes
behaviour, and the default path stays Cantor (control C5).

`NagaoJ` is the genus-generic form of the scheme `FastJ` implements at genus 3
and 4 (module header: Cantor 1987; Nagao 2000, genus > 2 divisor arithmetic by
polynomial remainder sequences; Harley, Lange, Pelzl-Wollinger-Guajardo-Paar
for the explicit low-genus forms):

1. **No extended gcd.** `s` with `s u1 = v2 - v1 (mod u2)` is obtained by
   solving the `g x g` linear system whose columns are `x^j u1 mod u2`, by
   division-free Gaussian elimination with row pivoting and a projective back
   substitution, so the solve costs one inversion of the pivot product.
2. **One reduction step folded into the composition.** Instead of forming
   `u = u1 u2` of degree `2g` and reducing from there, the law forms
   `u' = (s (s u1 + 2 v1) - k) / u2` of degree `2g - 2` directly, with
   `k = (f - v1^2)/u1` entering through its top two coefficients only, and
   `v' = -(v1 + s u1) mod u'`.
3. **A cheap reduction loop.** The remaining steps `u <- (f - v^2)/u`,
   `v <- -v mod u` compute only those coefficients of `f - v^2` that the exact
   quotient needs, where Cantor's `reduce` forms the whole product and runs a
   full `divrem`.
4. **Degenerate inputs are delegated to `JCurve::cantor`** (identity operand,
   a divisor of degree below `g`, `u1 = u2`, `v1 = v2`, a vanishing pivot, a
   vanishing leading coefficient, any off-pattern degree). Their field work is
   tallied separately as fallback work.

Genus 5 and above is where `FastJ` stops (`FastJ::new` rejects it) because one
folded reduction step no longer suffices; `NagaoJ` iterates step 3 instead and
so is defined at every genus the crate supports. [pcc:unverified]

## 2. Correctness first (control C1, non-negotiable)

C1 **IDENTITY**: `NagaoJ::add(a, b)` must return **exactly** `JCurve::cantor(a, b)`
-- the same `deg`, the same `u`, the same `v` -- on

- 20000 random pairs per (g, p) over the phase-2 grid, drawn as generic
  elements `[k] D0` (the phase-1 ADDENDUM-1 construction), and
- a degenerate battery at every genus of the grid and at p in {11, 31, 8209}:
  identity + D, D + identity, D + (-D), D + D (doubling), divisors of degree
  below `g`, pairs sharing one point of support, pairs sharing all support,
  and `[k] D0 + [m] D0` for small `k, m`. [pcc:unverified]

A single mismatch halts phase 2: no factor, no repricing, no verdict. The
count of mismatches is reported whatever it is.

C2 **WALK EQUALITY**: on each measured cell the law arm walks the identical
r-adding walk from the identical start divisor and the identical jump table as
the Cantor arm, and the SHA-256 of the sequence of divisor fingerprints
(`JCurve::key_of`) must be equal for the two arms. An unequal fingerprint
halts phase 2 for that cell.

C3 **ANCHOR**: at g = 3 and g = 4, where `FastJ` exists, the measured
`NagaoJ` factor is reported beside the measured `FastJ` factor. The generic
law is not expected to beat the hand-written explicit law; if it does by more
than 25% at either genus, phase 2 reports the anchor as failed and treats the
`NagaoJ` numbers as suspect rather than as a measurement. [pcc:unverified]

C4 **BOUND CONSISTENCY**: phase 1's bound `B(g, p)` is an upper bound on what
a faster law in the family recovers, so `F_measured(g, p) <= B(g, p)` must
hold at every cell. [pcc:unverified] If it does not, `RESULTS.md` reports phase 1's bound as
**refuted at that cell** and the repricing there is read at `F_measured` only.

C5 **DEFAULT PATH UNTOUCHED**: the Cantor arm of phase 2 reproduces phase 1's
`profile.jsonl` per-operation counts **exactly** (identical seeds, identical
walk), and the new module is additive. A difference halts phase 2.

C6 **UNIT TEST**: the module carries a `#[test]` that runs the C1 battery at
genus 3, 6 and 8 at p = 31. Phase 1 recorded control IC0 as blocked (the
crate's lib-test build is killed for lack of memory on this host); if
`cargo test` is still blocked, the same test body is run as a standalone
binary and that substitution is recorded in `ADDENDUM.md`, not scored as a
passed `cargo test`.

## 3. Grid, seeds and mix

The phase-1 grid, seed panel and walk mix are reused unchanged
(`seeds.json`), so the Cantor arm is comparable row for row:

| g | p |
|--:|:--|
| 6 | 31, 53, 101, 211 |
| 7 | 17, 31, 53 |
| 8 | 11, 17, 31 |
| 10 | 11, 13 |
| 3, 4 (anchor) | 31, 8209 |

Three curves per cell from base seeds 3, 13, 64; 20000 generic additions per
curve; jump table and start divisor as `[k_i] D0`. `seeds_phase2.json` records
the one new logical stream (the identity-control pairs) and nothing else.

## 4. The measured factor (frozen definition)

For a cell, with `M_C`, `I_C` the Cantor arm's multiplications and inversions
per group operation and `M_N`, `I_N` the law arm's **total** counted
multiplications and inversions per group operation, fallback work included,

`F_measured = (M_C + 10 I_C) / (M_N + 10 I_N)`.

Fallback work is inside the factor because a walk that must fall back is what
a lab would actually run. The fast-path-only factor, the fallback rate and a
batched-inversion sensitivity (all inversions but one removed) are reported
beside it as sensitivities, never as the headline. [pcc:unverified]

## 5. Repricing and the decision rule (frozen before the repricing)

Repricing is `PROTOCOL.md` §7 unchanged: with `c = cantor_mul + 10 cantor_inv`
and `o` the arm's other counted work, a law faster by `F` moves the recorded
ratio `E` to `E(F) = E (c + F o) / (c + o)`, read on the same retained raw
rows (`P1/main`, `P1/supp`, erratum E3b's curve-27 certificate).
[pcc:unverified]

Per at-risk cell, in `AUDIT.md`'s terms:

- **REVERSED** -- `E(F_measured) >= 1`: repriced against a rho reference that
  uses the measured faster law, the cell's index-calculus arm is no longer
  below rho. [pcc:unverified]
- **SURVIVES** -- `E(F_measured) < 1` **and** `E(B) < 1`: neither the measured
  law nor any law in the bounded family brings the cell to its matched rho.
- **UNRESOLVED** -- `E(F_measured) < 1 <= E(B)`: the law that exists does not
  flip the cell and the bound does not exclude one that would.

Row 8's verdict: **REVERSED** if any at-risk cell is REVERSED; **SURVIVES** if
every at-risk cell SURVIVES; **UNRESOLVED** otherwise, naming the cells.
`g = 10, p = 11` is carried as a cell withdrawn by row 8's own erratum E3b and
is reported, not scored.

## 6. Price-convention sensitivity (frozen)

Every per-cell reading is reported under both conventions of row 8's own
measurement contract:

- `FPM_1 = cantor_mul + 10 cantor_inv + rel_mul + la_mul` (the recorded
  convention, and the one AUDIT.md's at-risk list is written in), and
- `FPM_g2 = cantor_mul + 10 cantor_inv + rel_mul + g^2 la_mul`, the "LA at
  g^2" column of `research/ic_genus2_16_speedup_20261117/P1/RESULTS.md`, which
  prices one linear-algebra product modulo `r ~ p^g` at `g^2` field products.

Both are computed from the same retained raw rows by the same code path, and
`RESULTS.md` says at which cells the two conventions disagree about whether
the cell is below rho at all, and at which cells they disagree about the
verdict after repricing. [pcc:unverified]

## 7. Execution and records

The measurement runs through
`python3 tools/benchrec.py run benchmarks/records/<phase-2 record>.json
research/rho_audit_row8_20261231/launch_phase2.sh`, on the same host (shared
4-vCPU container, at most 2 threads, `taskset -c 2,3`). Wall time is secondary
and unverified; counted units carry every verdict. Every command is appended
to `commands.jsonl`. Any change after the freeze is written in `ADDENDUM.md`
with its reason, and `RESULTS.md` repeats §8 verbatim.

Bootstrap or resampling streams, if any are used, are keyed by SHA-256 of a
documented string built from the frozen seed; Python's salted `hash()` is not
used anywhere.

## 8. What phase 2 does not settle (frozen, before the data)

- `NagaoJ` is **one** law, not the family. A measurement of it bounds nothing
  from below: a better law may exist, which is exactly what phase 1's bound
  `B` is for. The two readings are reported side by side at every cell.
- Nothing here is validated: one producer, no replay certificate, no
  independent validator report, no `VALIDATION.json`. Every number is
  `[pcc:unverified]`.
- The repricing keeps the index-calculus arm's non-group-law work fixed and
  divides only group-law work by `F`, which is generous to a flip.
- Schoolbook polynomial arithmetic throughout, as in phase 1: Karatsuba, FFT
  and fast Euclidean methods are outside both the law and the bound.
- No re-ranking of row 8 in the GAE band of AGENTS.md §5a is attempted.
