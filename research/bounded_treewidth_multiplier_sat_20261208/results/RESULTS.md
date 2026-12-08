# BTMS1 one-bit control results

Run: 2026-12-08, exact source `b016e6afc585a632c21766fece4ae10aeedc9993`

These are finite encoder controls, not a multiplier-family or index-calculus
result.

## `w=1, k=2`: admitted SAT control

CaDiCaL returned SAT on the initial complete four-assignment set. The native
decoder recovered the sole live gate as the one-bit product, replayed all four
inputs, rebuilt the actual shared graph at width 2, lowered it through ordinary
edges and equality trees at strict width 2, and round-tripped `BTNIR001`.

Key custody facts:

- formula: 126 variables, 686 clauses,
  SHA-256 `be764cbf69eb19bcea89ccf383de3aeef9ae125cc92e64ac17c583427cda99be`;
- seed: 690,983,050 from the frozen training domain;
- solver diagnostics: 66 conflicts, 133 decisions, 935 propagations, 3.01 MB
  reported peak RSS; command wall receipt 19 ms;
- canonical digest:
  `f004565ac8dc6d9c0e525a33713f576ec45caaf3219b4a56253b1bdc8d1285fe`.

Status: **SAT, exhaustive replay passed**. `[pcc:unverified]`

## `w=1, k=1`: invalid control attempt, not admitted as UNSAT

CaDiCaL returned UNSAT for the 106-variable, 656-clause formula and emitted a
2,903-byte textual proof. Frozen `drat-trim` accepted the complete proof. It
rejected the 25% and 50% prefixes, but accepted the 2,901-byte prefix that
removed the final empty-clause line. Its own report shows that the shorter
147-lemma prefix already derives a conflict; the full proof has 148 lemmas, so
the removed suffix is redundant.

The runner correctly stopped before writing `cell.json`. Under the frozen
control wording this attempt is **INVALID_CONTROL**, not an admitted UNSAT
cell. The complete proof verification remains a retained observation, not a
promoted minimum-width result. `[pcc:unverified]`

The repair must be additive and precommitted: replace suffix truncation with an
essential-prefix or checked-core mutation that cannot target a redundant proof
suffix, then apply it to this preserved proof without rerunning CaDiCaL. No
larger cell opens until that verifier control is resolved.

## Proof-control v2: invalid adapter attempt

Exact repair source `7b4627aebbf9436507d5184e01f0b9bedca49681` was
committed and published before the first repaired checker call. Its zero-line
prefix produced the explicit verdict `s NOT VERIFIED`, but the adapter
incorrectly required exit 0 for both positive and negative verdicts; frozen
`drat-trim` uses exit 1 for the latter. The command stopped before checking the
full proof. This is retained as **INVALID_CONTROL**, not as evidence against
the proof or boundary method. CaDiCaL was not rerun. `[pcc:unverified]`

## Proof-control v3: admitted preserved UNSAT result

Exact v3 source `e0fc30b78483075bf20d02be0a590886ed7bd4c6` and release
runner SHA-256 `d35d9b9e...3ed859` were published before reuse. On the unchanged
formula and proof, all ten retained checker calls returned one of the two
frozen adapter verdicts. The zero-line prefix and every tested prefix through
line 182 were explicitly `NOT VERIFIED`; line 183 was the first accepted
complete-line boundary. The adjacent evidence is:

- 182 lines / 2,879 bytes: exit 1, `s NOT VERIFIED`;
- 183 lines / 2,884 bytes: exit 0, `s VERIFIED`; and
- 187 lines / 2,903 bytes: exit 0, `s VERIFIED`.

Status: **UNSAT admitted under amendment 002**, with no CaDiCaL rerun.
Together with the exhaustively replayed `w=1,k=2` SAT witness, this establishes
that the exact minimum shared width of the frozen one-bit BTMS1 cell is 2.
This remains only a finite encoder control. `[pcc:unverified]`

## `w=2, k=2`: censored timeout

The frozen lower endpoint emitted a 1,819-variable/31,341-clause formula with
SHA-256 `a550be3d...6acc2`. CaDiCaL reached the 120-second command wall and the
runner recorded exit 124 after 2,075,579 conflicts, 6,475,819 decisions and
113,661,483 propagations; reported peak RSS was 31.62 MB.

Status: **TIMEOUT_OR_RESOURCE**, never UNSAT. The shared-width bracket remains
open, and the protocol blocks `w=3` and held-out `w=4`. The same-width `k=8`
upper endpoint remains part of the frozen endpoint pair. `[pcc:unverified]`

The timeout left a 560,312,198-byte partial DRAT stream. It is not a proof and
was not passed to the checker. For exact Git-only custody it is stored as a
72,904,103-byte Zstandard artifact plus a hash/restore receipt; streaming
decompression reproduced raw SHA-256 `cf8a5413...bcee` exactly.

## `w=2, k=8`: SAT endpoint, first model rejected

CEGIS added the six missing assignments `3,7,12,11,14,13` in that order. The
seventh solver call produced a circuit that replayed all 16 input pairs,
round-tripped canonical IR digest `cd2386b4...4ab6`, reconstructed at actual
shared width 7 and had exact strict width 6 (matching lower bound 6).

The registered shift/add control was then materialized and replayed under the
same exact runner. It has shared width 4 and strict width 5, with 38 strict
edges, eight live gates and `log2` table work 9.9687. The synthesized model has
46 strict edges, ten live gates and `log2` work 11.0182—about 2.07 times the
table operations.

Status: **SAT endpoint; first model rejected by the frozen structural score**.
This is not yet the final representation decision because the protocol allows
up to 16 fully correct models at the admitted shared width. The current runner
returns after the first model, so that predeclared enumeration remains an
implementation gap to close before the lane is exhausted. `[pcc:unverified]`

## `w=2, k=4`: 14-model partial enumeration

Exact remote source `5e5a3ddbfb182294c5503f3074ea2b5f3ae88123`, source tree
`170788e1...1a8d` and runner SHA-256 `a1262089...7853` were published before
the call. Every formula contained all 16 multiplication assignments. Fourteen
distinct complete circuits were blocked and retained before the host
filesystem filled while creating the model-14 directory; model 14's solver was
never called.

Model 7 is the partial best. It preserves strict width 5 and 38 edges while
reducing `log2` table work from the control's 9.9686667932 to 9.9571020416,
about 0.7984% fewer exact table operations. Its canonical digest is
`4ae6adc9...96e6`.

Status: **CENSORED_HOST_STORAGE after 14/16 models**. The tiny finite win is
real within the completed sample, but the bounded search is not yet complete
and still cannot support scaling or index-calculus claims. Resume may verify
and import models 0–13, then call only the untouched frozen seeds 14 and 15;
none of the completed solver calls may be rerun. `[pcc:unverified]`

## Width-two resume-prefix qualification

The amendment-004 native dry verifier completed without invoking CaDiCaL or
`drat-trim`. It reconstructed every formula and variable manifest byte for
byte, required each retained SAT assignment to satisfy its reconstructed
formula, reproduced every candidate byte, exhaustively replayed all 16 input
pairs, reconstructed every strict network, reproduced each unique 44-literal
complete-circuit blocker, and hash-checked all 14 compressed traces. It also
confirmed that the prior campaign contains no model-14 or model-15 directory.

The qualification exposed and bounded one legacy reporting defect: identical
strict structures can serialize `log2` of the same operation count one ULP
apart because factor arities were accumulated in hash iteration order. All
non-floating strict fields remained equal. The repaired comparator now uses
the exact integer operation count. Model 7 and model 11 each cost exactly 994
table operations; model 7 remains preferred because it has 38 rather than 40
strict edges. The registered control costs exactly 1,002 operations, so model
7 saves exactly 8/1,002 = 0.7984031936% at unchanged strict width 5.

The reconstructed model-14 formula has 2,539 variables, 37,183 clauses and
SHA-256 `77b37a60...fc586`. The complete qualification is retained as
`w2-k4-resume-prefix-qualification.json` (SHA-256
`a627bce5...ccb07`). Status: **resume prefix admitted; zero new solver calls
made**. `[pcc:unverified]`

## `w=2, k=4`: terminal 16-model enumeration

Exact pre-call source `c82a5f4174b6e8b423856855d8c79d2c035ca49d`
and release runner SHA-256 `9ff69997...7c16` were published before the only
resume invocation. Its native prefix verifier imported models 0 through 13,
then made exactly the two untouched calls with seed fields `[2,4,0,14]` and
`[2,4,0,15]`. Both returned SAT. The campaign stopped at the frozen 16-model
limit with status `MODEL_LIMIT`.

Model 14 is the terminal finite best under the preregistered lexicographic
score. Exhaustive replay covers all 16 input assignments and independent
separate-process lowering reproduced the strict report byte for byte. Against
the registered control it changes:

| quantity | control | model 14 | delta |
|---|---:|---:|---:|
| strict width | 5 | 4 | -1 |
| exact table operations | 1,002 | 826 | -176 (-17.5649%) |
| strict edges | 38 | 40 | +2 |
| maximum degree | 4 | 4 | 0 |
| live nonconstant gates | 8 | 10 | +2 |

Model 14's canonical digest is `828e5418...799a`; its solver wall receipt is
34,286 ms. Model 15 also replays exactly but scores worse at strict width 6,
1,318 operations and 40 edges. Both 44-literal complete-circuit blockers are
all-negative and independently validated.

The two new SAT traces passed `zstd -t`, and streaming decompression reproduced
their original byte counts and SHA-256 digests before the redundant raw copies
were removed. `TRACE_CUSTODY.json` records both representations. The complete
terminal receipt is `w2-k4-enumeration-resume/TERMINAL_RESULT.json`; the frozen
enumeration summary has SHA-256 `4985bd92...a396`.

A direct circuit read finds a potentially useful carry identity in model 14,
but also two semantic identity buffers (`MAJ(x,x,x)` and `OR(x,x)`). Therefore
the observed width drop is not yet evidence of a reusable topology. A
normalization control must remove those buffers and rescore the exact function
before any successor family experiment.

Status: **finite structural observation at the model limit**. The original
`w=2,k=2` timeout remains censored and, under the frozen gates, still blocks
`w=3` and held-out `w=4`. There is no multiplier-family, scaling,
index-calculus or complete-cost claim. `[pcc:unverified]`

## Semantic-normalization falsification

The committed successor transform processed the registered control and all 16
retained circuits without invoking SAT. Exhaustive equivalence and two
separate runner replays pass for all 17 outputs.

The fair normalized comparison reverses the model-14 interpretation. The
control moves from width 5 / 1,002 operations to width 4 / 558 operations;
model 14 moves from width 4 / 826 operations to width 4 / 566 operations.
Model 14 therefore loses by eight operations at equal width and equal edge,
degree and live-gate counts. Verdict: **NORMALIZATION STOP**.

Models 5 and 7 independently expose a seven-gate carry-elision core at width
4, 500 operations, 30 edges and maximum degree 3. It saves 10.3943% exact
table work versus the normalized control but does not reduce width, so it is
classified **OPERATION-ONLY** and requires a separate recurring-family test.
Full receipts and the complete 17-row panel are in
`normalization/SUMMARY.json` and `normalization/RESULTS.md`.
`[pcc:unverified]`

## Carry-alias recurrence stop

The deterministic whole-function audit reproduced the width-two positive
control—one exact alias, seven live gates and 500 operations—then evaluated
every signal on all 64 width-three assignments. Width three has zero
nonconstant aliases; its transformed circuit is identical to the normalized
baseline at width 8 and 6,482 operations.

Verdict: **WIDTH_TWO_ONLY_STOP**. Widths four and five remained unopened under
the precommitted recurrence gate. The seven-gate circuit is not a recurring
schoolbook family. Full evidence is in `carry_alias/SUMMARY.json` and
`carry_alias/RESULTS.md`. `[pcc:unverified]`

## Guarded high-carry factorization stop

The next deterministic successor proved and exhaustively checked the final
column guard `x AND d => h`, then replaced `MAJ(x,h,d)` by
`h AND (x OR d)`. Width two normalizes back to the same network. At width
three, the candidate remains at strict width 8, lower bound 6, 87 edges and
degree 4, but exact work rises from 6,482 to 6,484 and live gates from 21 to
22.

Verdict: **REGRESSION_STOP**. The rewrite is exact but not a tensor-cost
improvement. Widths four and five remained unopened. Full evidence and the
visual report are in `high_carry_factorization/`. `[pcc:unverified]`

## Global binary-factorization discovery

The 163-network canonical panel exhausted all declared XOR3 associations and
two binary-MAJ topology classes under the four-slot budget. Every network is
exact and remains at strict width 8. Nineteen X-only candidates improve exact
work; no binary-MAJ candidate does.

The unique best is `X0=BC_A`, which associates partial and incoming carry
before the accumulated bit at the first live ternary sum. It lowers exact table
operations from 6,482 to 6,268 (3.30145%) at unchanged lower bound 6, 87 edges
and degree 4, while adding one live gate.

Verdict: **BETTER_DISCOVERY**. The complete repeat and independent replay pass,
but widths four and five remain unopened. Full evidence is in
`binary_factorization_panel/`. `[pcc:unverified]`
