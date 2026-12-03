= Parallel EC experiment follow-up
<parallel-ec-experiment-follow-up>
Date: 2026-11-24. Scope: the #link("IDEAS.md")[100 source proposals] and
their #link("README.md")[item-by-item assessment], with the owner\'s
selected target `E(F_p)`. Three parallel workstreams examined items
1--34, 35--67, and 68--100. This report separates mathematical screens,
historical records, executed bounded EC checks, and proposals lacking an
executable point-relation construction. The controls share scripts and do
not constitute 100 independent experiments. Full-cost studies need separate frozen
workloads.

Publication status (2026-11-27): PR #5165 merged on 2026-11-26 with the earlier
audit and controls. The later second-curve and natural-matrix follow-ups were
copied from the local staged batch onto a successor branch. Their new PCC claim
files and divergent ledger extension were excluded under the current
coordinate-input and unverified-debt gates. Linked source, raw outputs,
failures, and receipts are unsigned producer evidence. References below to
the original draft PR describe its historical state when runs were frozen.

#box(image("PROGRESS.svg", alt: "First-pass status diagram: mechanism counterexamples, existing baselines, and initial direct decomposition diagnostic."))

== Direct mathematical checks
<direct-mathematical-checks>
These are #strong[derived counterexamples to the literal proposed
mechanism], not impossibility theorems for every variant.

#figure(
  align(center)[#table(
    columns: 3,
    align: (right,auto,auto,),
    table.header([Item], [Check], [Consequence],),
    table.hline(),
    [26], [A subfield of `F_p` has cardinality `p^d` for a divisor `d`
    of `1`\; the only choice is `d=1`.], [A proper-subfield sieve cannot
    run inside `F_p` itself. An extension and norm need a separate
    costed construction.],
    [35], [Let three edge rows on a triangle be
    `A = [[1,1,0],[0,1,1],[1,0,1]]`. The underlying graph has a
    one-cycle, while `det(A)=2`, so `A` has full rank modulo
    `5`.], [Topological cycle detection alone does not identify a
    modular row dependency. A coefficient-preserving cycle-to-row map is
    required.],
    [46], [In `F_23^×`, `2^11 = 1` and `13^11 = 1`, while neither base
    is `1`\; since `11` is prime, each element has order `11`.
    Multiplication by either element permutes the 22 nonzero field
    elements in two 11-cycles, giving the same spectrum. With integer
    smoothness bound `B=3`, canonical representatives `2` and `13` have
    different smoothness.], [Phase information from the multiplication
    operator\'s spectrum cannot alone decide representative
    `B`-smoothness. A separate factorization predicate is needed.],
    [80], [The binary order-two de Bruijn cycle `0011` has length-two
    windows `00, 01, 11, 10`, interpreted as `0,1,3,2`. Reduction modulo
    `3` yields `0,1,0,2`.], [Window uniqueness does not imply distinct
    field residues. A candidate-map injectivity proof is needed before
    claiming nonredundant coverage.],
    [83], [The one-entry matrix `[2]` has rank one over the reals and
    rank zero over `F_2`.], [Real SVD cannot certify finite-field rank
    without an exact modular reconstruction step.],
  )]
  , kind: table
  )

The \#35 check also shows why the repository\'s
#strong[coefficient-aware] large-prime cycle filtering matters: the
graph topology alone omits row coefficients and the subgroup modulus.
These arithmetic checks are short enough to replay directly from the
displayed values. They are not general algebraic identity claims or
performance measurements.

== Historical evidence checked against proposed work
<historical-evidence-checked-against-proposed-work>
#figure(
  align(center)[#table(
    columns: 3,
    align: (auto,auto,auto,),
    table.header([Items], [Existing record and bounded reading], [Next
      discriminating step],),
    table.hline(),
    [24], [The
    #link("../../docs/ic/ECDLP_RESEARCH_TECHNIQUES.md")[technique inventory]
    reports dense `S4`/`S5` construction and a 40-bit diagnostic with
    125/125 and 6561/6561 nonzero coefficients;
    #link("https://github.com/isogeny-labs/crypto-autoresearcher/blob/main/knowledge/open-problems/KN-OPEN-004.md")[KN-OPEN-004]
    already poses the sparse-support question. A bounded exact GP
    diagnostic below found a special-coordinate support reduction on a
    prime-order curve.], [Freeze a matched elimination and
    relation-collection protocol before any performance claim. Test
    whether the support reduction survives coordinate changes and lowers
    exact solver cost, then check independent relation rank.],
    [53--60], [The
    #link("../../benchmarks/records/20261112T2313Z-ic-gpu-cards.json")[A100 kernel record]
    reports SpMV 0.008175 → 0.0005398 s, `n=5`, equal CPU digests. The
    #link("../../benchmarks/records/20261115T2002Z-ic-gpu-rootfind-la-r3.json")[complete-solve record]
    reports a 39-bit, factor-base-size-4096 GPU solve 1.541 → 0.305 s,
    `n=6`, with a 0.0866 s matched rho reference. Both records are
    historical and `[pcc:unverified]`\; the former is a kernel result,
    the latter is a complete solver result on its recorded workload. The
    complete candidate time is about 3.52 times that
    reference.], [Profile the actual limiting stage in a current, frozen
    run, then compare exact GPU queue, arithmetic, and memory-layout
    variants with the same input and transfer accounting. No new GPU run
    was made here.],
    [75--76, 84], [The
    #link("../../docs/ic/ECDLP_RESEARCH_TECHNIQUES.md")[technique inventory]
    identifies an existing coefficient-aware multi-large-prime
    hypergraph filter, CADO-style filtering, and block Wiedemann. The
    #link("https://github.com/isogeny-labs/workspace/pull/59")[graph-theory study]
    reports that structured Gauss changed little in its tested prime
    cells, where linear algebra was 0.03--0.14% of recorded total GAE
    `[pcc:unverified]`.], [Replay current verified partial-relation
    streams through the existing filter and a proposed separator/rank
    variant, retaining source-row witnesses, modular rank, target
    column, and complete cost.],
    [96--97], [The
    #link("https://github.com/isogeny-labs/workspace/pull/59")[graph-theory study]
    reports a 24-repeat frozen base-size sweep on prime 16-bit and
    18-bit instances. Its recorded `S` for `m=2` is 13.460 at base size
    16 versus 19.620 at size 40, and 12.839 at size 32 versus 20.389 at
    size 63 `[pcc:unverified]`. These are #strong[fixed-base]
    comparisons; they do not test a dynamic controller or target
    descent.], [Compare a predeclared online resizing policy with the
    best frozen base on held-out, time-ordered relation streams,
    including tuning, setup, rank, solve, and target descent. No
    suitable interval trace was found in the selected study for \#97.],
  )]
  , kind: table
  )

The observed GPU ratios and frozen-base values belong to their source
workloads. We made no new performance measurement and did not transfer
those numbers to a different curve or hardware. The
#link("../../docs/perf/20261112-ic-gpu-audit.md")[GPU audit] and the
source records contain the original methods and limits.

== \#24 exact support diagnostic
<24-exact-support-diagnostic>
The committed #link("S4_SUPPORT_GP.gp")[PARI/GP source] and
#link("S4_SUPPORT_GP.txt")[raw output] use GP 2.17.3 on arm64. The
source computes the standard short-Weierstrass `S3`, takes
`Res_t(S3(x,y,t), S3(t,w,z))` modulo 1009, and enumerates every
coefficient in the degree-four box. The fixed `z` values are listed in
the source; no random seed or timing is involved. The wrapper separately
checks group cardinality, primality, and the order of the point with
`x=0`.

Reproduce with `gp -q < S4_SUPPORT_GP.gp`\; compare stdout byte-for-byte
with `S4_SUPPORT_GP.txt` and reject any GP `***` error line. This source
and raw output are a structural diagnostic, not a frozen performance
protocol.

#strong[Native corroboration protocol, frozen before invocation.] Run
the existing `semaev_prime_structure` example from the checked-out
commit with Rust 1.99.1,
`--p 1009 --a 1 --b 14 --m 3 --zs 3 --lines 0 --seed 20261124`. Its
three seeded `z` values are not selected by hand. Accept only parseable
JSON rows with `p=1009`, `m=3`, and `support_max=125`\; independently
recompute their support counts with GP before interpreting agreement.
Record the command, toolchain, exact rows, and any build failure. Do not
use elapsed time from this local correctness check as a benchmark. The
tracked `panel.json` dependency was materialized from `isogeny/main`
after a first sparse-checkout build could not find it; its bytes were
not edited. The final release build succeeded and the committed
#link("S4_SUPPORT_RUST.txt")[native output] has `z=750,620,320`, each
with `125/125` support and nonzero box corners. The GP source was
extended to check those exact returned values independently; its output
agrees on all three counts. `--lines 0` means this run did not test
irreducibility. The example printed a short execution time, which is
excluded from cost comparisons.

#figure(
  align(center)[#table(
    columns: 5,
    align: (auto,right,right,right,auto,),
    table.header([Curve over `F_1009`], [Fixed `z`], [Nonzero
      coefficients / 125], [Nonzero box corners / 8], [`#E`\; order of
      point at `x=0`],),
    table.hline(),
    [`y²=x³+2x+3`], [7, 17, 29], [125 each], [8 each], [1068; 267],
    [`y²=x³+2x+3`], [0], [88], [4], [1068; 267],
    [`y²=x³+3`], [0], [37], [1], [948; 3],
    [`y²=x³+2x`], [0], [35], [4], [980; 2],
    [`y²=x³+x+14`], [0], [88], [4], [#strong[1013 prime; 1013]],
    [`y²=x³+x+14`], [7], [125], [8], [1013 prime; 1013],
    [`y²=x³+x+14`], [320, 620, 750], [125 each], [8 each], [1013 prime;
    1013],
  )]
  , kind: table
  )

#box(image("S4_SUPPORT.svg", alt: "Exact nonzero coefficient counts for the fixed S4 specializations."))

The last pair shows that a special-coordinate support reduction occurs
even when the whole curve group is prime-order. All specialized
resultants in this panel retain degree four in each free variable. This
is a #strong[structural component observation]: fewer nonzero
coefficients need not imply lower elimination degree, lower
decomposition time, more independent rows, or lower full solve cost. The
40-bit inventory result and this 1009-field panel have different curves
and specializations. The original Rust example was attempted first but
could not compile on this merged checkout because
`research/ecbench_phased_panel_20261117/panel.json` was missing; the GP
calculation supplies an independent bounded diagnostic, not a Rust
performance comparison. An initial version of the GP script also had a
multiline `for` parse error after printing support rows; the point-order
block was rewritten as a function and the final raw output was
regenerated without GP error lines.

== Target-domain boundary for the requested EC scope
<target-domain-boundary-for-the-requested-ec-scope>
The owner selected discrete logarithms in `E(F_p)` as the target for
this pursuit. Many source proposals describe multiplicative smoothness
in `F_p^×`\; those screens are assessments of the attachment\'s literal
premise, not EC point-relation results. For the \#24 diagnostic curve
over `F_1009`, the exact group count recorded in `S4_SUPPORT_GP.txt` is
prime `1013`, while `|F_1009^×|=1008` and `gcd(1008,1013)=1`. Every
group homomorphism between these two particular finite groups is
therefore trivial, because its image order divides both group orders. A
proposal using multiplicative relations needs a separate, explicit
construction that yields checked point relations for this EC target.
This arithmetic boundary is specific to the diagnostic curve and does
not rule out other constructions on other curves. `[pcc:unverified]`

== Second parallel pass: exact checks and execution boundaries
<second-parallel-pass-exact-checks-and-execution-boundaries>
Each of the #link("WORKSTREAM_001_034.md")[1--34],
#link("WORKSTREAM_35_67.md")[35--67], and
#link("WORKSTREAM_68_100.md")[68--100] workstreams now has one
item-specific outcome or missing construction per proposal. These are
bounded producer analyses `[pcc:unverified]`\; an item with a stated
gate has not thereby been experimentally validated.

#figure(
  align(center)[#table(
    columns: 3,
    align: (auto,auto,auto,),
    table.header([Workstream], [New bounded result], [Execution
      boundary],),
    table.hline(),
    [1--34], [Derived exact gates for the direct EC translations,
    including trivial valuations on `F_p^×` (\#1), the absence of
    exceptional divisors when blowing up a smooth point of `P¹` (\#4),
    and the character-evaluation circularity on a prime-order EC
    subgroup (\#11). A matched \#24 protocol fixes the prime-order curve
    `y²=x³+x+14` over `F_1009`, on-curve `z=0` and `z=320`, one
    16-coordinate factor base, and all 16³ ordered triples per
    target.], [The required S3 checkpoint upload returned HTTP 403 with
    `InvalidAccessKeyId` on token and profile paths. The \#24
    decomposition/rank/cost comparison was not launched.],
    [35--67], [The same triangle support gives rank 3 or 2 over `F_5`
    depending on coefficients (\#35--39). The point `P=(0,425)` on the
    diagnostic EC doubles to `Q=(991,641)`, so a direct group check
    accepts `Q−2P=O` and rejects `Q−P=O` (\#61--62). Abstract quantum
    and matrix checks specify missing exact EC output maps; historical
    A100 numbers remain tied to their source workloads.], [No matching
    GPU or specialized hardware was available for a fresh device
    comparison. Scratch Python outputs were excluded under the
    repository\'s native-language rule; the displayed arithmetic is
    hand-checkable.],
    [68--100], [A coefficient-aware three-row example cancels all
    large-prime columns while retaining source rank 3 and only one
    completed small row (\#75--76); two additional independent small
    rows are needed to pin its target. The prior fixed-base sweep gives
    controls for \#96, not an adaptive result.], [Selected historical
    records lack locally accessible immutable partial relation rows, and
    the native filter test build stopped on missing sparse-checkout
    fixtures. The aggregate base-size CSV has no interval-order trace
    for \#97.],
  )]
  , kind: table
  )

The 35--67 and 68--100 small matrices are algebraic controls, not
recorded EC relation streams. The \#61--62 point identity is an EC group
check; it does not establish a new collector. No new benchmark timing or
full-cost comparison is claimed from this pass.

== Coverage of all 100 items
<coverage-of-all-100-items>
Every numbered item remains in the
#link("README.md")[assessment ledger], with its stated decisive check.
The three parallel workstreams refined those checks by range: 1--34
require a relation-preserving construction or a costed sieve comparison;
35--67 require exact modular output or an exactly checked relation
predicate before hardware or learning cost can be compared; 68--100
require exact rank/coverage or a sound map from proposed representations
to point relations. The five arithmetic counterexamples above close only
their #strong[literal premises]. The source-list, ledger, and this
report together distinguish `screened`, `historical evidence inspected`,
`diagnostic completed`, and `future experiment` statuses. No result is
silently promoted by a screen.

== Next controlled batch
<next-controlled-batch>
=== Executed bounded native runs and admission status
<executed-bounded-native-runs-and-admission-status>
Following the request to execute experiments, three distinct public-EC
checks were frozen and launched in parallel. \#24 uses
#link("S4_MATCHED_REPORT.md")[PARI/GP source and report] for `z=0`
versus `z=320` on `E/F_1009`\; \#35--39 use a
#link("EC_GRAPH_RANK_PROTOCOL.md")[same-support rank protocol] with six
checked point equations; \#75/\#76/\#84 use a
#link("WS68_FILTER_PROTOCOL.md")[native Rust filter protocol] on
`E/F_17`. The raw receipts, corrected source revisions, and independent
verification artifacts are linked from those records. All results below
are producer claims `[pcc:unverified]` pending the repository\'s signed
verification process.

The required `scripts/checkpoint.sh gate` returned HTTP 403, and all
three configured AWS profiles failed identity checks. After this was
disclosed, the owner explicitly authorized these bounded local runs
without the S3 checkpoint. Each protocol records that exception. The
first GP attempts for \#24 and \#35--39 failed because multiline
top-level input did not parse; their stdout, stderr, exit files and
original sources are preserved. A separately amended V2 GP source for
each kept the mathematical inputs and acceptance checks fixed, and the
V2 stderr files are empty. The first Rust compile attempt failed on an
inferred crate name containing a dot; the second added an explicit crate
name without changing the source. These failed attempts remain part of
the record.

#figure(
  align(center)[#table(
    columns: 3,
    align: (auto,auto,auto,),
    table.header([Item(s)], [Bounded outcome], [Interpretation limit],),
    table.hline(),
    [24], [On the same prime-order `E/F_1009` and 16-point base, exact
    `S4` zero checks agreed with signed EC sums for all 4096 triples at
    each target. At `z=0`, 24 triples yielded 24 signed rows of rank
    4/17; at `z=320`, 33 yielded 33 rows of rank 6/17. Support was
    88/125 versus 125/125, while the pair-specialized Horner proxy was
    16,320 versus 16,352 multiplications and 15,728 versus 16,320
    additions. #link("S4_MATCHED_V2_STDOUT.txt")[Raw V2 output] and a
    #link("EC_S4_V2_INDEPENDENT.stdout.txt")[distinct row/rank verifier]
    agree on the emitted rows and ranks.], [The 29.6% support reduction
    corresponded to only about 0.20% fewer proxy multiplications and
    3.63% fewer proxy additions. Resultant construction and
    specialization, wall time, and full collection cost were not
    measured. The two target identities differ, so their yield and rank
    differences cannot be attributed to support alone.],
    [35--39], [Two matrices with identical triangle support had ranks 3
    and 2 modulo the EC subgroup order 1013. All six row equations held
    for the recorded EC points.
    #link("EC_GRAPH_RANK_GP_V2.stdout.txt")[GP V2 output] and a
    #link("WS68_EC_GRAPH_V2_VERIFY.stdout")[distinct native verifier]
    agree.], [This falsifies support-only rank inference on these
    planted matrices; it does not measure a relation collector,
    topology-guided filter, or complete solve.],
    [75/76/84], [A native exact control on `E/F_17` checked three
    partial EC point rows, coefficient-aware cancellation to one small
    row, source rank 3, small rank 3 only after two additional known
    rows, target log 12, and a disjoint block of rank 2.
    #link("WS68_FILTER_REPLAY.attempt2.stdout")[Native stdout] and a
    separate read-only point/rank audit agree.], [The rows and two unit
    equations are planted with known logs. This measures exactness and
    target coverage in a fixed control, not naturally collected relation
    yield, filter speed, or scale.],
  )]
  , kind: table
  )

==== Independent readback
<independent-readback>
The \#24 #link("EC_S4_V2_INDEPENDENT.md")[independent verifier] checked
all 57 emitted point rows and recomputed both ranks; it did not
independently enumerate `S4` zeros or support counts. Separate checks
reproduced the six \#35--39 point rows and the \#75/\#76/\#84 fixed rows
and hashes. None is a signed PCC verdict.

+ Restore valid checkpoint credentials for subsequent experiments. For
  \#24, freeze a comparison that separates target identity and resultant
  construction cost from coefficient support; the present two-target
  arithmetic proxy does not isolate those effects.
+ Obtain one immutable set of independently checked EC full and partial
  relations for \#75/\#76/\#84, including source-row witnesses and
  target column; then freeze a matched filter replay. Stop if source-row
  combinations or target-column recovery fail.
+ Obtain time-ordered relation and descent traces, then freeze the
  \#96/\#97 policy panel against the best fixed controls. Include
  tuning, setup, rank, solve, and artifact budgets.
+ Profile a current exact GPU end-to-end run before allocating
  \#54/\#55/\#57 engineering, since the historical kernel and
  complete-solve records identify different boundaries.

These bounded passes are incomplete relative to experimental pursuit of
all 100 proposals. Many descriptions need a defined EC point-relation
mechanism before an executable experiment exists; their exact missing
obligations are retained in the assessment ledger and the three
workstream reports.

== Resumed parallel local runs — 2026-11-24

The owner reversed the earlier stop and the three `E(F_p)` workstreams resumed in parallel. The latest checkpoint gate stopped before upload because `.resume/RESUME.md` is absent in this sparse checkout; the earlier HTTP 403 remains a distinct failure. The user's prior explicit local bypass and renewed run instruction admit these bounded public-curve checks. Unsigned claims `PCC-20261125-ae7fe0`, `PCC-20261125-7814bd`, and `PCC-20261125-b190d1` pin the raw output by workstream; the results remain producer evidence `[pcc:unverified]`.

#table(
  columns: (auto, 1fr),
  table.header([Items], [Executed control and limit]),
  [6, 16, 21, 29], [A #link("EC_LEADS_001_034_PROTOCOL.md")[GP run] found that `x+1` loses 240 of 506 liftable abscissae on the fixed curve, checked a valid CM automorphism, and showed coordinate product/sum is not point addition. A four-block schedule selected on four targets had 31 held-out hits versus 27 for fixed block 1; no RL or full-cost claim.],
  [27, 31], [A #link("EC_CLASSIFIER_001_034_PROTOCOL.md")[native held-out control] found 28 exact hits from a bit-feature nearest neighbor versus 31 for a simpler trained block choice. The threshold classifier had TP 5, FP 3, FN 4, TN 4; its false-negative cells contained 33 valid relation hits. No neural model was trained.],
  [35, 36, 39, 40, 42, 45, 47], [The #link("EC_LEADS_35_47_PROTOCOL.md")[graph/oracle/tensor run] checked EC-row graph components, ideal oracle probabilities, exact row transforms and sparse tensor cut ranks. A #link("EC_LEADS_42_61_PROTOCOL.md")[separate guarded run] computed rational rank 1 versus rank 0 modulo 1013 for `[1013]`. No device, circuit or full solver was measured.],
  [55, 61, 62], [The guarded run checked the INT8-to-INT32 worst-case dot cap of 33,025 terms and accepted all 57 original EC rows while rejecting all 57 one-coefficient changes. No GPU or private-witness proof was measured.],
  [68, 75, 76, 77, 79, 80, 82, 83, 84, 88, 89, 93, 98, 100], [The earlier #link("WS68_FILTER_PROTOCOL.md")[filter control] and new #link("WS68_SUPPORT_RANK.stdout")[support/rank], #link("WS68_STRUCTURAL.stdout")[structural], and #link("WS68_WINDOW_CG.stdout")[window/CG] outputs checked small exact EC rows and representation failures. These mostly use planted relations, not a natural collector or performance run.],
  [96], [The #link("WS68_BASE_POLICY.stdout")[unanchored first panel] preserved 24 cells censored at 512 trials because no known-log anchor pinned targets. The #link("WS68_BASE_POLICY_V2.stdout")[anchored correction] pinned and scalar-checked all 24 cells. Expansion beat the better fixed size in counted group additions on 0/8 targets and tied on one. Full setup, elimination, wall time and descent were not priced.],
)

Together with #24 above, executed controls touch 32 numbered proposals across shared scripts. #97 was not tested: the generated stream has no sieve intervals, interval action or interval cost. The #link("PROGRESS.md")[full report] links frozen sources, raw outputs, failures, hashes and the item-specific missing constructions for the other proposals. Compiled executables remain local with hashes in their post-call receipts after the artifact store returned HTTP 403 on earlier binary objects.

== Item-by-item audit and further bounded controls

The new #link("EC_ITEMS_001_034_MATRIX.md")[1--34], #link("EC_LEADS_35_67_EVIDENCE.md")[35--67], and #link("WS68_100_EVIDENCE_MATRIX.md")[68--100] evidence matrices have exactly 100 distinct numbered rows. Each separates the original mechanism from an executed EC check, partial control, literal obstruction, or missing construction. Their primary labels are 2 bounded original-mechanism executions, 32 partial controls, 16 literal-premise screens, and 50 descriptions without a runnable EC construction or matching input. These are producer classifications `[pcc:unverified]`, not 100 executions of the named methods.

#table(
  columns: (auto, 1fr),
  table.header([Item], [New observation and boundary]),
  [14], [A #link("EC_VORONOI_014_PROTOCOL.md")[matched-budget index-space Voronoi adaptation] selected 764 triples per arm. At `z=0`, boundary versus fixed hash had 0/0 versus 2/2 hits/rank; at `z=320`, 12/2 versus 3/2. Target dependence prevents a stable-bias claim; S4 wall time was not measured.],
  [16], [A #link("EC_ISOGENY_016_PROTOCOL.md")[nonidentity 2-isogeny] on supersingular `E/F_1019` preserved tested point addition and kernel cosets. The image-abscissa product 390 differed from the image sum abscissa 687. No path collector was tested.],
  [43, 44, 48], [An #link("EC_SIGN_ENERGY_PROTOCOL.md")[exact EC sign-energy check] marked 2 of 16 candidates. The Boolean indicator had multilinear degree 3; six nonmatching masks had no better one-bit neighbor. No VQE, device or annealing trajectory was run.],
  [73], [A #link("WS68_RS_RECORD.post-call.json")[nonsystematic RS(6,4) record-repair run] recovered six prechecked EC rows from two erasures and separately one error, then rechecked group identities. Storage was 6 symbols/row versus 4 raw; decoder field cost remains unpriced. The frozen source comment calling the code systematic is corrected in the receipt.],
  [98], [With supplied `log(P_0)=1`, a #link("WS68_KNOWNLOG_SUBSTITUTE.post-call.json")[native substitution] kept six EC identities and target coverage while each matrix fell from 6 to 4 nonzeros with rank 2. Blind deletion invalidated four rows. Known-log acquisition and full costs remain unpriced.],
)

Unsigned execution claims `PCC-20261125-9d087f`, `PCC-20261125-50a713`, `PCC-20261125-b31d12`, `PCC-20261125-df4a41`, and `PCC-20261125-be5ecf` pin the new raw outputs; results remain `[pcc:unverified]`. The active goal remains open for proposals whose original EC mechanism, input, cost boundary or hardware has not been exercised. The next substantive work needs an immutable natural EC relation stream for filtering and an actual time-ordered interval action for #97.

== Further parallel bounded runs

Three additional local public-EC experiments were frozen and run in parallel. Their source, raw outputs, failed attempts, hashes, and limits are linked from the #link("PROGRESS.md")[full report]. Unsigned claims `PCC-20261125-34ff7d`, `PCC-20261125-c35277`, and `PCC-20261125-e6787f` pin their producer outputs; all remain `[pcc:unverified]`.

#table(
  columns: (auto, 1fr),
  table.header([Item], [Result and boundary]),
  [24], [A #link("S4_SAME_TARGET_PROTOCOL.md")[same-target S4 comparison] constructed generic then `Z=0` and direct `Z=0` resultants on identical 4096 triples. Four ABBA passes agreed on 24 signed rows and rank 4/17. Generic total CPU was 74/84 ms, direct 74/74 ms. Setup and validation are charged within this component; the timing does not establish a gain or full solver cost.],
  [48], [A #link("EC_ANNEAL48_PROTOCOL.md")[four-spin EC annealing run] found 90/128 capped successes with 1083 EC evaluations versus uniform 116/128 with 926. The first GP source failed parsing and is preserved; a separate one-quote V2 repair ran. This result concerns only the fixed energy and schedule.],
  [97], [A #link("WS68_INTERVAL_POLICY.post-call.json")[scalar-interval policy control] pinned all 24 arms on eight targets. Fixed8/fixed32/PID totaled 2104/2200/2114 counted group additions; PID beat the better fixed arm on 2/8. Scalar intervals are not a genuine sieve interval, and modular elimination and wall time remain unpriced.],
)

The 100-row matrices now have 3 bounded original-mechanism executions, 32 partial controls, 16 literal-premise screens, and 49 entries lacking a runnable EC construction or matching input. No full same-target index-calculus pipeline has been completed in this batch; the goal and draft PR remain open.

== Further EC controls

Unsigned claims `PCC-20261125-f05501`, `PCC-20261125-cf3bcc`, and `PCC-20261125-31b457` pin further public-curve producer records. The #96 raw output is held as eight exact per-target shards with a matching full-stream SHA-256; all results remain `[pcc:unverified]`.

#table(
  columns: (auto, 1fr),
  table.header([Item], [Observation and boundary]),
  [6], [A #link("EC_AUTOMORPHISM_006_PROTOCOL.md")[finite order-three EC automorphism quotient] reconstructed the same 153 exact signed witnesses and full/projected ranks 12/4 as full enumeration. Candidate-sum additions fell 27,648 to 9,216, but target comparisons remained 13,824, orbit setup added 5 ms and collection wall times were 25 versus 24 ms with unequal validation work. The initial common automorphism search was outside the timer; this does not execute full `PGL_2`.],
  [48], [A #link("EC_ANNEAL48_REPL_PROTOCOL.md")[two-curve annealing replication] had 74 versus 81 capped hits on `E/F_1009` and 46 versus 81 on `E/F_1019`, annealing versus uniform. EC evaluations were 1345 versus 1279 and 1528 versus 1279. Both targets were planted, and the second group order was composite.],
  [96], [A #link("WS68_YIELD_BASE_CUSTODY.md")[yield-triggered B8-to-B16 policy] pinned all 24 arms on eight fixed streams, expanding five times. Counted group additions were 23,774 feedback versus 28,130 B8 and 16,519 B16. Feedback tied the better fixed choice on two targets and lost on six; the streams were already used in V2, and elimination and wall costs are unpriced.],
)

The item matrices still contain 100 rows with primary labels 3 bounded original mechanisms, 32 partial controls, 16 literal-premise screens and 49 missing runnable EC constructions or matching inputs. The goal and draft PR remain open.

== Complete bounded target solve and natural EC relations

Three more public `E(F_p)` runs are preserved under unsigned execution claims `PCC-20261125-d8d145`, `PCC-20261125-a735ef`, and `PCC-20261125-921c05`. They remain `[pcc:unverified]`.

#table(
  columns: (auto, 1fr),
  table.header([Item], [Observation and limit]),
  [24], [A #link("EC_S4_PIPELINE_024_PROTOCOL.md")[frozen S4 relation pipeline] on one public prime-order `E/F_1009` target built 17 independent exact rows, solved all 16 base logs and `log_G(Q)=906`, and passed an independent accepted-row replay. Same-target Floyd rho also checked 906. The relation arm charged 415 ms CPU/692 ms wall and 458,752 candidate-sum additions; rho used 23 iterations and 70 initial/walk additions, reporting 1 ms wall at timer resolution. This one fixed instance favors rho in counted work; timing does not support a stable ratio or scaling claim.],
  [39], [A #link("EC_GRAPH_SOLVER_V2_PROTOCOL.md")[matched active-column graph filter] rechecked 57 EC witnesses. For the two-component base matrix, grouping reduced elimination from 192 to 108 multiply/add operations and 212 to 106 pivot scans. In the one-component matrix the matched arms were identical. Graph setup and target-column coupling prevent a full-cost or full-solve conclusion; no spectral clustering ran.],
  [75/76/84], [A #link("WS68_NATURAL_PARTIAL.post-call.json")[natural partial collector] made 512 `aG+bQ` probes, collecting 17 full, 68 one-large and 67 two-large rows. Exact elimination produced 136 complete rows, while full-only made 17. Both arms reached base/augmented ranks 8/9 and checked validation scalar 701; an independent verifier rechecked all 169 source identities. Extra partial rows supplied no rank gain here. Graph-cycle and block-Krylov follow-ups appear below; partitioned block Lanczos remains open.],
)

The item audit still has 100 rows with 3 bounded original mechanisms, 32 partial controls, 16 literal-premise screens and 49 missing runnable EC constructions or inputs. This first #24 same-target run is complete for its fixed small public curve; a second-curve replication follows below. The broader 100-item goal and draft PR remain open.

== Second-curve replication and natural-matrix solver checks

These bounded public `E(F_p)` runs have distinct frozen sources and raw receipts. All remain `[pcc:unverified]`.

#table(
  columns: (auto, 1fr),
  table.header([Item], [Observation and boundary]),
  [24], [A #link("EC_S4_REPLICATION_024_PROTOCOL.md")[second-curve S4 pipeline] on prime-order `E/F_1019`, with fixed `G=(0,64)` and `Q=(38,245)`, built 17 independent rows from 11 resultants and 45,056 S4 evaluations. It recovered `log_G(Q)=316`; a separate accepted-row qualifier checked all 17 signed point/S4 rows and logs. Matched rho checked 316 in seven iterations and 22 additions. Relation cold work was 600 ms CPU and 637 ms wall with 720,896 candidate-sum additions; rho was below integer-millisecond timer resolution. The counted work favors rho on this fixed curve; no timing ratio or scaling claim follows.],
  [27], [A #link("EC_GNN_027_PROTOCOL.md")[one-hop typed EC message-passing model] trained on exact F1009 relation labels and ranked candidates for disjoint F1019. At equal 65,536 held-out exact checks, it found 51 relations, coverage 4/8 and rank 9/24, versus untrained static block 1's 61, 7/8 and rank 22/24. Training paid 262,144 label comparisons and 1,044 updates; inference scored 262,144 held-out candidates. A #link("EC_GNN_027_VERIFY_PROTOCOL.md")[separate scalar replay] checked emitted IDs' labels and rank: the model missed 172 of 223 exact hits and 13 rank dimensions. It is a bounded one-hop EC adaptation, not the proposal's shared-prime-factor graph.],
  [29], [A #link("EC_PLANNER_029_PROTOCOL.md")[reward-driven EC planner] trained on `E/F_1009` and transferred to disjoint `E/F_1019`. Its feedback choices found 54 exact witnesses, target coverage 7/8 and rank 20/24 at 65,536 held-out signed patterns. Fixed training-best gave 54/rank 21, free static block 1 gave 61/rank 22, and a seeded control gave 64/rank 22. The adaptive policy also paid 262,144 training patterns. Independent scalar replay checked selected rewards and ranks. This finite-state bandit lost to static here; deep RL and an actual sieve interval were not run.],
  [39/76], [A #link("EC_GRAPH_CYCLE_V4_PROTOCOL.md")[natural graph-cycle filter] checked 152 source EC rows. Ordinary/component/cycle arms yielded 136/136/126 complete rows; all retained rank 8/9 and scalar 701. Cycle closure cost 6,682 modular additions, 13,364 multiplications and 257 inversions versus ordinary filtering's 4,862/5,278/16. The graph had one component, and the cycle arm lost ten complete rows. Failed V1--V3 attempts remain preserved. This is not spectral clustering.],
  [40], [A #link("EC_GROVER_040_PROTOCOL.md")[classical abstract-oracle Grover simulation] checked all 16 exact signed EC point sums and marked masks 5 and 14. At two iterations simulated success was 0.9453125, matching the closed form, versus 0.2416667 for two classical queries without replacement. Two logical phase oracles, four abstract predicate computations including uncomputation, and 64 classical branch evaluations were counted. No reversible EC gate synthesis, quantum hardware or practical resource advantage follows.],
  [47], [A #link("EC_TENSOR_047_PROTOCOL.md")[four-core exact F1013 tensor train] used nine coefficient-independent rows from a natural EC relation matrix, preserving rank 8/9 and target scalar 701. The padded 16-by-16 matrix reshaped as a 4-way tensor had bond ranks [1,3,9,4,1], reconstructed all 256 entries, and stored 280 field elements versus 256 padded dense entries. One frozen-vector contraction used 364 modular adds and multiplications each versus direct 81 each, plus factorization and row selection. This reshape gave no compression or contraction gain; no tensor kernel solver ran.],
  [76], [An #link("EC_MATROID_076_PROTOCOL.md")[online linear-matroid special case] retained 25 verified source rows and dropped 127, then yielded nine complete rows with rank 8/9 and checked scalar 701. Retain/filter/rank used 16,770 modular additions, 18,278 multiplications and 58 inversions versus ordinary filter/rank 21,502/22,360/33. Candidate generation and point-operation costs are external; no unverified non-relation was dropped early.],
  [84], [A #link("WS68_BLOCK_SOLVER.post-call.json")[three-lane block-Krylov projection] independently rebuilt 136 complete EC rows, selected a full-rank 9-by-9 core and recovered scalar 701 under both block and Gaussian arms, checked on all completed rows. The block arm used 15 sparse matvecs and 330 nonzero visits plus projection work, exceeding direct Gaussian field work on this instance. This is not block Lanczos diagonalization or partitioning; single-call wall diagnostics are insufficient for a speed claim.],
  [93], [A #link("WS68_PAIRING_093/PROTOCOL.md")[public MOV-style pairing transfer] used supersingular `E/F_43` with subgroup order 11 and embedding degree 2. A nontrivial Weil pairing into `F_(43^2)^×` and extension-field log returned scalar 7 for fixed `G=(31,18)`, `H=(13,24)`; direct point verification passed. Matched rho also recovered 7 after 15 EC transitions, and an independent curve enumeration found the unique scalar. This established special case does not implement a general varying-field cascade; millisecond clocks and black-box pairing/log internals prevent a scaling claim.],
  [96], [A #link("WS68_YIELD_HELDOUT.post-call.json")[held-out yield-feedback panel] applied the frozen rule of expanding B8 to B16 at trial 64 if fewer than two hits were found, on eight new F1009 target streams in 24 fresh-process arms. Fixed B8/B16/feedback pinned 7/8, 8/8 and 7/8 targets; B8 and feedback were censored at target 887. Feedback expanded once. Its group-add totals were 30,364 versus fixed B8 30,393 and B16 17,982, with zero strict per-target wins, one tie and seven losses against the better fixed arm. A separate verifier checked all 24 points, streams, hits, ranks and pin states. Base y tests and modular rank costs are separate; one-shot microsecond clocks do not establish a unified full-cost winner.],
)

The later batch is pending publication on a successor branch; it was not part of merged PR #5165. Earlier classification counts above describe their historical checkpoints. The current counts follow.

== 2026-11-27 completion pass and ranked directions

The three item matrices contain exactly 100 unique rows with no broken local links. Current primary dispositions are *4 bounded original-mechanism stages, 32 partial EC controls, 16 literal-premise screens, and 48 descriptions missing a runnable EC construction or matching input*. Rows #6, #16 and #21 combine a screen with a narrower executed control and are counted once under partial controls. This is proposal-level disposition, not 100 executions or an impossibility theorem. All new observations remain `[pcc:unverified]`; no new PCC claim or ledger entry was carried onto the successor branch.

#table(
  columns: (auto, 1fr),
  table.header([Item], [New evidence and limit]),
  [24], [An #link("EC_S4_FULLGRID_VERIFY_024_PROTOCOL.md")[independent verifier] checked all 45,056 second-curve `S4` triples and 360,448 signed EC patterns against the same 11 target points. All 364 zero triples and 411 signed witnesses matched the producer. Root recompiled and matched the exact stdout hash. This closes one fixed-grid replay gap, without changing the prior rho cost comparison.],
  [39], [A #link("EC_SPECTRAL_039_V3_PROTOCOL.md")[Fiedler partition] on 136 exact EC relations kept rank 9 and target 701 under spectral, fixed and seeded column orders. Cuts were 39/39/31; modular solve additions were 3440/3840/4100 and multiplications 3530/3930/4190. All 39 spectral crossing rows carried the target, preventing independent block solves. Graph construction and eigensolve add setup cost.],
  [68], [#link("WS68_LDPC_068/PROTOCOL.md")[Exact singleton message passing] assigned all nine unknowns and checked target 701 on both full-only and partial-filter matrices, each rank 8/9. Full-only peeling cost 113 adds/122 muls/9 invs, versus 627/636/9 after partial filtering. It is a peeling control, not probabilistic LDPC belief propagation; collection and filtering remain separate.],
  [13], [The existing #link("https://github.com/isogeny-labs/crypto/blob/c1f7a4ee411f653a90de83d4c8707c34352f3a8c/research/chained_prime_transfer_20261111/V3.md")[chained transfer] has explicit same-field EC/Jacobian maps and 16/16 checked small-curve solve certificates. The #link("https://github.com/isogeny-labs/crypto/blob/c1f7a4ee411f653a90de83d4c8707c34352f3a8c/research/cover_pushforward_20261112/PUSHFORWARD.md")[tested split fibres] project to `[2]R=R+R` or zero target image. The matrix now records the actual transfer while leaving a useful non-fibre slice open.],
)

A #link("WS68_PARTIAL_PANEL_075_076/PROTOCOL.md")[four-target #75/#76 panel] compared matched 512-probe full-only and partial-filter streams on disjoint public `E(F_1009)` targets. Full-only versus partial ranks were 8/9 versus 8/9 on three targets and 7/8 versus 8/9 on one. Both arms pinned 4/4 targets. Independent replay rebuilt every stream/table and checked all accepted/completed EC identities; root reproduced all four verifier outputs. Charged group additions were 63,980 full-only and 96,863 partial, with 174,589 modular multiplications in partial filtering; matched rho used 532 group additions. The extra base rank did not change target coverage at this cap, and one curve/seed cannot establish scaling. A failed verifier compile attempt remains preserved.

The highest-impact next direction is #24's exact relation-generation cost on a larger frozen public prime-order curve panel, with cold setup, all accepted/rejected grid cells, target solve and same-target rho. Second is #13's non-fibre Jacobian slice: prove projected relations among distinct EC points and charge cover/map/linear-algebra costs. Third is #75/#76/#84 natural partial-relation processing, with #39 and #68 as downstream controls; advance it when extra rank changes target coverage or full cold cost on larger disjoint streams. #6 valid automorphism orbits and #53--#57 hardware remain conditional cost tracks. The #27/#29/#96/#97 adaptive arms need a pre-oracle feature and a positive held-out full-cost result before further expansion. `[pcc:unverified]`


== 2026-11-28 larger-curve continuation

The frozen #link("EC_S4_LARGER_024/PROTOCOL.md")[two-curve S4 panel] used public prime-order E/F10007 and E/F20011 groups of orders 10039 and 20089. Its primary relation arms were censored by the predeclared phase-0 rank gate at 15/16 and 12/16. They evaluated 282,624 and 479,232 S4 cells with cold wall readings of 4,913 and 8,248 ms. Matched same-target rho used 139 and 364 counted group additions; its 0/1 ms wall readings are at timer resolution. A separate #link("EC_S4_LARGER_024/VERIFY_PROTOCOL.md")[native replay] checked all 761,856 cells and 6,094,848 signed point patterns, all rows/ranks and rho outputs. Its later combined-rank diagnostic verified target logs 5123 and 8806, without changing the primary censored status. Root recompiled and matched its raw stdout. `[pcc:unverified]`

The #link("WS68_LP_SCALE_075_076_084/PROTOCOL.md")[larger partial-relation panel] used public prime-order E/F4001, four target coordinates, three independent coefficient streams, and 768 matched probes in each of 12 cases. Full-only pinned 10/12; exact partial filtering pinned 12/12. Cases 2 and 6 remain censored full-only. Matched rho pinned 12/12. Charged group additions were 329,929 full-only, 373,579 partial and 4,500 rho; partial filtering added 79,885 modular multiplications. An independent verifier reconstructed all 9,216 candidate records, exact EC rows, ranks and target outputs; root matched all 12 verifier stdout files. This is a bounded two-case coverage gain at higher counted work. It supplies exact matrices for #84, without executing block Lanczos. `[pcc:unverified]`

The #link("EC_JACOBIAN_COSET_013_PROTOCOL.md")[frozen #13 complementary-coset slice] on a public order-109 subgroup over F211 produced 72 accepted non-fibre signed EC relations from 128 candidate pairs and no whole fibres. Its preconstructed natural base had 84 columns; base and target-augmented ranks were 42 and 43. Independent GP replay checked all 72 point identities and a four-row certificate from trials 12, 51, 55, 70 giving `Q=8G`; root matched its raw output exactly. But the same source stream had a direct point collision at trial 26 that already yields `Q=8G`, so target recovery is not an advantage attributable to the Jacobian slice on this small group. Slice cold wall was 1,891,459 ns and matched rho wall 51,625 ns in one diagnostic run with unlike internal operations. Failed launcher and GP parse attempts remain preserved. `[pcc:unverified]`

The highest-impact next direction is a larger #13 panel with candidate cap below the generic source-collision threshold, requiring non-fibre relations to pin the target before direct collision with all cover/map and solve cost charged. #75/#76 follows with a larger independent curve panel to test the two-case coverage gain and unified cold cost. #24 requires a new frozen relation-generation or rank-stop variant that reaches full base rank under cap. #84 block Lanczos remains unexecuted on the new exact matrices.

== 2026-11-28 collision control and independent replication

These follow-ups keep the 100-row primary disposition counts unchanged. Their raw results and limits remain local producer evidence `[pcc:unverified]`.

#table(
  columns: (auto, 1fr),
  table.header([Item], [Measured result and boundary]),
  [13], [A #link("EC_JACOBIAN_COSET_013_P1619_PROTOCOL.md")[capped order-401 coset slice] fixed 12 candidates below the approximately 25-draw generic birthday scale. It found five independently checked non-fibre rows, zero direct source collisions, and equal base/augmented rank 5 on a 376-column natural base. No relation target certificate formed under the cap. Root reproduced the independent GP output; single-run cold slice and rho readings were 1,670,916 and 88,667 ns. The proposed linear-section algorithm remains unexecuted.],
  [24], [A #link("EC_S4_RANKSTOP_024/PROTOCOL.md")[frozen rank-stop redesign] raised only the phase-0 cap to 256. On the same E/F10007 and E/F20011 curves, both arms stopped at base rank 16 and reached augmented rank 17, point-verifying target logs 5123 and 8806. Root reproduced a native replay of 765,952 S4 cells, 6,127,616 signed patterns, 34 retained rows and matched rho. Relation work used 5,177,344/7,077,888 counted signed-sum EC additions versus rho 139/364; rank admission did not close the operation gap.],
  [75/76], [An #link("WS68_LP_INDEPENDENT_075_076_084/PROTOCOL.md")[independent E/F10007 panel] used 12 matched cases with 768 probes each. Full-only pinned 6/12 and exact partial filtering pinned 12/12; all six full-only censored arms remain recorded. Root reproduced 12 independent verifier outputs that checked the 9,216 candidate streams and point/rank/target identities. Listed EC additions were 364,114/408,198/4,854 for full-only/partial/rho, plus 79,921 partial-filter modular multiplications. The pre-call receipt records a compile-before-JSON path deviation, with no case run before that receipt. Exact #84 matrices are available, without a block-Lanczos run.],
)

The #link("WS68_LP_INDEPENDENT_075_076_084/summary.stdout")[independent panel's per-case counters] expose a producer cost floor for its fixed independent-coefficient schedule. Each 768-probe stream cost 29,592--29,762 counted EC additions to generate `aG+bQ`, versus 191--585 for matched same-target rho. Candidate generation alone was 50.6--155.8 times rho per cold case; across 12 separately charged cases it was 356,200 versus 4,854 additions. This is not a wall-time ratio or a lower bound on a different producer. Filter, matrix or base-size changes that keep the same probe generator cannot erase this work. `[pcc:unverified]`

The first priority is now #75/#76: test a cheaper exact candidate generator while retaining the target-coverage effect observed on two disjoint prime-order curves, then charge a held-out complete cold panel. Second is #13: find a natural slice and base whose target rank rises before any direct source collision under a frozen cap. Third is #24: improve exact relation yield and cost after rank admission, with full charged comparison to same-target rho. #84 and hardware adaptations require a larger measured bottleneck before their component savings can affect a complete target result. `[pcc:unverified]`

== 2026-11-28 signed-x rank and exact matrix solver controls

The #link("EC_JACOBIAN_SIGNED_X_013_P1619_PROTOCOL.md")[#13 signed-x coset follow-up] gives an exact target-pivot criterion: for base-incidence matrix A and target column t, some edge-weight vector y must satisfy `y^T A=0` and `y^T t≠0`. Its fresh 20-candidate F1619/order-401 stream had zero direct source collisions, seven checked non-fibre relations and 14 distinct signed-x vertices. Those seven edges were independent, so base and augmented ranks were both seven and no relation target certificate formed under the cap. Independent GP checked all sources and equations; root matched its stdout. The original linear-section method remains unexecuted. `[pcc:unverified]`

The #link("EC_TENSOR_SOLVE_047/V2_PROTOCOL.md")[#47 exact tensor-train Krylov follow-up] first preserved a censored singular fixed Krylov matrix, then used a separately frozen rank-aware degree-eight closure on the identical natural F1009 matrix. The exact solution matched dense Gaussian, all 136 completed original equations and nine EC point checks. Root replayed the deterministic output and independently checked the source and completed equations. The tensor stored 280 field elements versus 81 original matrix entries; ten contractions cost 3,640 modular additions and multiplications each, against Gaussian's 200 additions and 290 multiplications. This is an inhomogeneous solve, not the proposal's nullspace extraction. `[pcc:unverified]`

The #link("WS68_BLOCK_LANCZOS_084/PROTOCOL.md")[#84 four-lane finite-field block solver] succeeded on the fixed first natural E/F10007 partial matrix, 12 by 12 with 33 nonzeros. It used seven sparse products, 924 coefficient visits, 4,988 modular additions and 4,892 multiplications; same-matrix Gaussian used 149 additions and 239 multiplications. A separate native certifier reconstructed all 768 candidates, 48 source and 26 completed point relations, matrix and target 3773. Root matched its certificate and all non-timing solver fields. The original block-diagonal partition and communication reduction were not executed. Candidate generation alone cost 29,762 EC additions versus same-target rho 191. `[pcc:unverified]`

The next #13 test needs a coefficient-compatible signed-x cycle with nonzero target dot product before a direct source collision. #75/#76's candidate-generation cost remains the first complete-cost obstacle; the #47/#84 matrix controls do not change that ranking.

=== #13 original-section construction check

The attached #13 wording leaves the Jacobian embedding, section equations and target-labelled sampler unspecified. A #link("EC_JACOBIAN_LINEAR_SECTION_013_PROTOCOL.md")[frozen natural Mumford section] tested `u1−2x0u0=0` on the certified F1619 cover. For each generic rational split divisor in this section, its two original curve x-coordinates sum to zero; since `C:y²=F(x²)`, the ordinates agree or are opposite. Every divisor is therefore a whole fibre of one of the two elliptic quotients. Exhaustive native enumeration found 808 split root pairs, 385 supporting rational places, and 1,540 valid divisors: 770 fibres of each quotient and zero non-fibre cases. Independent GP enumeration reproduced all counts and quotient classifications; root matched its output. This closes the specified section, not all projective sections. A different proposal must define its equations and a sound target-label map. `[pcc:unverified]`

=== #75/#76 exact walk producer

The #link("EC_WALK_PRODUCER_075_076/PROTOCOL.md")[frozen four-target walk panel] changed candidate generation on the natural E/F1009 collector. Four coordinate targets and three seeds each had fresh 768-probe walk and independent-coefficient processes. Full-only and partial filtering shared the ordered stream within each producer. A cold eight-step table plus walk updates cost 974--1,011 counted EC additions per case, versus 22,104--22,314 for independent multiplication of every `aG+bQ`. The walk and independent arms had 2,745/2,733 duplicate probes and 2,407/2,421 partial source rows across 12 pairs. All 48 filter arms reached base/augmented rank 8/9 and checked their target scalar. A separately authored native verifier rebuilt 18,432 candidate identities, source and completed EC rows, ranks and rho; root checked the receipt hashes, recompiled the verifier, and matched all 24 stdout/stderr pairs exactly. `[pcc:unverified]`

This removes the earlier fixed-producer cost floor on this small curve, but collection still dominates. Target 0/seed 0 charged 5,911 source-verification and 7,843 completed-row replay EC additions in its walk partial arm, plus setup and field work, against 174 same-target rho additions. The producer arms visit different points, and all filter arms pin, so this panel alone does not measure a partial-filter target-coverage gain. The next high-impact experiment is a held-out larger-curve cold walk-plus-partial panel with every stage charged. `[pcc:unverified]`

=== #84 coefficient-preserving separator

The #link("WS68_SEPARATOR_084/PROTOCOL.md")[predeclared 12-case natural graph screen] selected case 0. Its checked E/F10007 partial matrix was 12 by 12 with 33 nonzeros. Removing only target Q left the primal graph connected; removing Q and base column 1 gave local components of sizes 3, 5 and 2. A modular local elimination passed two residual rows through a two-variable Schur interface, back-substituted, and checked all 26 original EC equations and target 3773. On the same matrix, the separator solve used 79 additions/138 multiplications/12 inversions, Gaussian 149/239/12, and the prior four-lane block recurrence 4,988/4,892/12. A certifier regenerated 768 candidates, 48 source rows, 26 completed EC identities, matrix, separator support and target point; root recompiled both programs, matched all non-timing solver fields and certifier stdout, and checked raw hashes. `[pcc:unverified]`

This executes the partitioned algebraic component of #84, with a small-matrix modular-operation saving. The 12-case graph rank screen itself used 30,911 additions/31,987 multiplications/185 inversions; case 0's screen used 2,550/2,652/22 and matrix selection another 2,206/4,070/224. Inherited candidate generation alone cost 29,762 EC additions versus matched rho 191. No distributed communication or complete target cost gain was measured. `[pcc:unverified]`

=== #10 and #18 literal EC screens

Two additional descriptions have #link("EC_COHOMOLOGY_BRAID_010_018/PROTOCOL.md")[frozen analytic screens]. For #10, Lang's theorem gives `H¹(F_q,A)=0` for the natural finite-field auxiliary EC torsor; the exhaustive F5/F25 control found 9/27 points and equal three-point Frobenius-difference image and trace kernel. A global-field auxiliary torsor with a sound return to signed EC relations remains unspecified. For #18, every homomorphism from a braid group to abelian EC points factors through generator exponent sum. The F5 control checked all 81 ordered image pairs and found that precisely the nine equal-image pairs obeyed the B3 relation. A nonhomomorphic encoding remains unspecified. Root reproduced GP stdout exactly. `[pcc:unverified]`

The *current* 100-row primary dispositions are 4 bounded original-mechanism stages, 32 partial EC controls, 18 analytic screens and 46 descriptions without a runnable EC construction or matching input. Earlier counts above are dated checkpoints. All rows have an audit disposition; this does not mean 100 original algorithms were run. `[pcc:unverified]`

=== Same-stream collision baseline for #75/#76

A #link("EC_WALK_COLLISION_AUDIT_075_076/PROTOCOL.md")[frozen 24-arm collision audit] replayed every E/F1009 walk and independent-coefficient stream and relation-prefix ranks. The first repeated point in each stream had a nonzero `b` difference and supplied an EC-checked scalar from its exact `(a,b)` witnesses. First usable collision indices were 5--93 for walks and 10--50 for independent streams. Direct collision preceded the full-only relation target pin in 23/24 arms; against the partial-filter pin it was earlier in 15, tied in 4, and later in 5. For target 0/seed 0/walk, point `(857,49)` repeated at trials 6 and 17 and gave scalar 157, while both relation arms first pinned at trial 76. Root recompiled the audit and matched raw stdout/stderr exactly. `[pcc:unverified]`

This same-stream comparator limits attribution of small-curve target pins to #75/#76 relations. The original producer counters omit collision-hash and inversion costs, so this audit is not a cost crossover. The larger E/F4001 and E/F10007 panels need the same baseline before their coverage differences can be interpreted as a target-solving benefit. `[pcc:unverified]`

=== Larger-panel collision replay and current ranking

The #link("EC_COLLISION_REPLAY_4001_10007/V4_PROTOCOL.md")[frozen E/F4001 and E/F10007 replay] checked all 24 earlier ordered streams, every 768 `P=aG+bQ` record, source and completed EC identities, prefix ranks and target points. Each stream's first repeated point had an invertible coefficient difference and directly verified its target scalar. First collision trials were 24--154 on E/F4001 and 39--219 on E/F10007. Direct collision preceded the partial-filter target certificate in 23/24 cases and tied in one; it never followed. It preceded 15 of 16 full-only relation certificates and tied one; eight full-only arms remained relation-censored despite direct certificates. Root checked all 48 input hashes, independently verified the first scalars with affine EC arithmetic, recompiled both V4 programs and matched stdout exactly. Failed V1/V2 compiles and the V3 infinity-parser run remain preserved. `[pcc:unverified]`

The earlier 10/12 to 12/12 and 6/12 to 12/12 changes are relation-filter coverage only. They do not improve target coverage over direct collision on the same streams. The collector did not charge a collision hash and inversion, so a priced comparison remains. The walk's candidate-generation reduction is a valid component result under the same collision qualification. `[pcc:unverified]`

The highest-impact next direction is #75/#76 below the direct-collision scale: freeze a larger prime-order E/Fp group and cap where same-stream collisions are rare, compare full-only and partial processing on identical exact streams with a collision-hash arm, and charge every cold stage and censored arm. Second is #13: specify a different section and sound target labels, then produce a coefficient-compatible non-fibre signed-x cycle with nonzero target dot product before source collision. Third is #24: replace expensive relation generation with a justified exact yield/cost improvement and matched rho on held-out curves. #84's small separator saving matters only if larger natural matrices amortize graph screening and relation collection. The other 46 descriptions still lack an original runnable EC map, algorithm, input or device; the 100-row audit records their missing requirements. `[pcc:unverified]`

== 2026-11-28 next parallel EC experiments

These follow-ups retain the 100-row primary counts: 4 bounded original stages, 32 partial controls, 18 analytic screens and 46 missing runnable constructions. Earlier rankings above are dated checkpoints. New observations remain `[pcc:unverified]`.

#table(
  columns: (auto, 1fr),
  table.header([Item], [Result and limit]),
  [24], [A #link("WS68_S4_PAIRS_024/PROTOCOL.md")[signed-pair lookup collector] reproduced the original S4 rank-stop rows, per-target counts, rank transitions and target solutions on E/F10007 and E/F20011. It charged 1,024 pair-table EC additions per curve, 2,528/3,456 target subtractions and 324/264 witness-check additions: 3,876/4,744 total, against the prior 5,177,344/7,077,888 signed-sum additions. Independent Rust replay checked 765,952 S4 cells, 6,127,616 signed patterns and 34 accepted rows; root matched its output and reproduced 223 deterministic GP target/row/solution records. Same-target rho used 139/364 additions, with target construction and map/field work additional. One-run clocks do not establish a stable crossover.],
  [75/76], [A #link("EC_BELOW_COLLISION_075_076/PROTOCOL.md")[frozen 32-probe E/F4001 panel] ran four targets, three fresh seeds and walk/independent producers. One of 24 streams had a usable direct collision. All 48 full-only/partial relation arms were target-censored, with maximum augmented rank 3/9; rho pinned all 24. The independent verifier rebuilt all 768 candidates and exact EC rows, rank, collision and rho; root matched its 24 outputs. The fixed F8/L16 collector's 59 partial source rows were insufficient for target rank at this cap.],
  [13], [For the #link("EC_JACOBIAN_TWO_TORSION_013/PROTOCOL.md")[rational two-torsion complement], the two quotient 2-torsion points pull back to the same nonidentity Mumford class `u=[605,1], v=[]`. Thus every rational split divisor in that coset is a whole E1 fibre. A direct cover-map audit checked `φ1*(R)+φ2*(B)=φ1*(R+T)` on all 401 subgroup points; root reran it from source in the complete worktree. The 16-candidate control had eight nonsplit and eight whole-fibre outcomes, zero non-fibre rows and zero source collisions. This closes the specified torsion family, not non-torsion complements.],
)

The first next direction is #24's complete relation-cost crossover: charge pair-map construction/probes, target generation, group/field work, rank/solve and censored arms on larger held-out prime-order curves against same-target rho. The pair collector still used 13--28 times rho's counted EC additions on the two fixed groups. Second is a new #75/#76 factor-base design that predicts enough *completed independent* relations below the direct-collision scale; repeating the same table at a longer cap restores collisions. Third is a #13 non-torsion slice with exact target labels and a non-fibre cycle before source collision. #84 remains conditional on larger matrix costs. `[pcc:unverified]`

=== Parallel follow-up results and revised priorities

The #link("WS68_S4_PAIRS_HELDOUT_024/PROTOCOL.md")[held-out #24 signed-pair panel] selected the first eligible public prime-order E/F40009 curve, order 39,901, before relation yield was known. Its 204-target run reached base/final rank 16/17 and checked scalar 24,046. Pair setup, lookups and witness checks cost 1,024 + 6,528 + 324 = 7,876 EC additions, versus 469 for same-target rho. Target construction, field work and rank/solve are extra. Independent Rust replay checked 835,584 S4 cells, 6,684,672 signed patterns and 162 witnesses. The old exhaustive arm's 13,369,344 signed-sum additions are derived for this stream; that arm was not run. Three GP input-scan failures and reconstructed byte-matched sources are disclosed. `[pcc:unverified]`

The #link("EC_PROSPECTIVE_LP_075_076/PROTOCOL.md")[prospective #75/#76 panel] used E/F10007, order 10,039, six 64-probe streams and an F1/L128 base. Six producer and six independent replay processes passed. Five partial arms were target-censored. The sole target row combined the same point at trials 11 and 46, matching the first usable direct-point collision and checked scalar 5,123. Pair-table setup alone cost 8,385 additions versus rho's 235. No independent pre-collision graph-cycle target certificate appeared. `[pcc:unverified]`

The #link("EC_JACOBIAN_NONTWO_013/PROTOCOL.md")[non-two-torsion #13 complement] on the certified F1619 cover yielded ten non-fibre signed rows and a checked scalar 375 at trial 14. Independent replay identified source trials 10 and 14 as negatives. Their two-row signed-x identity yields `8R_i=-8R_j`, hence `R_i=-R_j` in the order-401 subgroup. The scalar is therefore available from the generic signed source collision at the same trial. Cold slice and matched rho clocks were 1.690 and 0.108 ms in one run. `[pcc:unverified]`

The #link("EC_ISING_KERNEL_052/PROTOCOL.md")[#52 exact modular-kernel QUBO] encodes two checked EC rows over F11 as a 27-bit quadratic energy. Exactly one of 3,872 feasible states has zero energy and gives the point-checked kernel `[9,5,1]`; independent GP replay checked all states. Across 64 frozen seeds and cap 256, constrained Metropolis hit 13 times in 14,094 evaluations; uniform valid-state sampling hit three times in 15,926. Same-matrix direct elimination needs one inversion. A failed first GP verifier and frozen parser repair are retained. This bounded stage gives no large sparse or complete-cost advantage. `[pcc:unverified]`

The current 100-row dispositions are *5* bounded original stages, *32* partial EC controls, *18* analytic screens and *45* descriptions lacking a runnable EC construction or matching input. Every row has an audit disposition and falsifier; earlier counts are dated checkpoints. `[pcc:unverified]`

The highest-impact next directions are: (1) #24 exact relation generation below the held-out 7,876-versus-469 cold addition gap, with full setup, target, field, rank and failed-arm accounting; (2) #75/#76 a coefficient-compatible partial cycle before direct collision on an identical charged stream; (3) #13 a target-labelled non-fibre section whose certificate precedes both whole-fibre and signed-source collision controls; and (4) #52/#84 only on larger natural EC matrices where solving is a measured bottleneck. `[pcc:unverified]`

The #link("EC_EMBEDDING_BOUNDARY_093/PROTOCOL.md")[#93 exact pairing embedding-degree screen] recounted public F43, F10007 and F40009 EC group orders. Minimal degrees `ord_r(p)` are 2, 3,346 and 9,975, with respective multiplicative-field representation sizes 11, 44,465 and 152,499 bits. Independent GP cardinality/order checks matched direct Python point counts and modular-order proofs. The first GP parser failure printed a misleading sentinel and was rejected; a separately frozen V2 passed. These are necessary sizes for multiplicative pairing transfer, not a general lower bound for extension-field EC algorithms. #93 remains below the relation-generation priorities. `[pcc:unverified]`

The #link("ec_auto6_cold_20261128/RESULT.md")[#6 finite EC automorphism replication] used a first-eligible E/F2017 order-691 subgroup. A valid order-three quotient and identical-base enumeration produced the same 48 checked signed witnesses, exact 13,824-bit mask and ranks 8/4; root reran the independent scalar qualifier. Candidate-sum additions fell from 27,648 to 9,216, but target comparisons stayed 13,824. One cold GP run measured common setup plus collection at 31 ms for enumeration and 35 ms for the quotient after orbit setup. Failed launcher custody and asymmetric V1 timing are preserved. This narrower component does not instantiate full PGL2 or alter target-solving priorities. `[pcc:unverified]`

The #link("EC_REVERSIBLE_040/PROTOCOL.md")[#40 reversible EC predicate circuit] uses coordinate-order codes on E/F1009. Twelve compiled point translations match EC addition on all 1,013 valid codes, 11 invalid codes stay fixed, and 16 masks mark only 5 and 14 with clean work registers. Root reran the independent verifier for an unoptimized 4,123,186 Toffoli gates and 24 logical qubits per Boolean predicate call, after 12,156 classical compilation EC additions and full-group enumeration. This finite nonuniform construction cannot treat the earlier ideal Grover oracle as free; it is no lower bound on other arithmetic circuits or hardware. `[pcc:unverified]`

The #link("WS68_ENTROPY_BASE_100/RECEIPT.md")[#100 precollection entropy proxy] picked a different 16-point base on E/F40009, Q=(69,12205). Both arms reached rank 17 and checked scalar 4,100; entropy selection used 185 target probes and 7,268 collector EC additions versus 208 and 8,004 for fixed first-16. Selection added 4,096 EC additions, 4,096 inverse API calls and 123,488 map operations, making at least 11,364 versus 8,004 cold EC additions; matched rho used 1,000. Root matched both independent native verifier outputs, including 1,609,728 S4 cells. The first scorer's vector-negation error and corrected V2 are preserved. This partial point-base proxy does not establish matrix-independence or full-cost gain. `[pcc:unverified]`

The primary disposition counts remain 5 bounded original stages, 32 partial controls, 18 analytic screens and 45 missing EC constructions or inputs. Relation generation and pre-collision independent target certificates remain the top priorities. `[pcc:unverified]`

=== Further literal isogeny-path boundary

The #link("ec_iso16_character_20261128/RESULT.md")[#16 coordinate-character screen] proves that on an odd-order EC subgroup, a nonzero abscissa after any injective isogeny path cannot be a nontrivial multiplicative character: EC negation preserves x but a character sends the inverse point to the inverse value, and odd order forces value one. On a fixed F1019 order-17 subgroup, the literal two-input product law failed for all 240 eligible nonzero-sum ordered pairs. A codomain-only GP replay matched all 16 image abscissae and 240 failures; root matched its stdout. A specified higher-arity identity or pairing remains outside this result. Primary counts are unchanged. `[pcc:unverified]`

The #link("WS68_PRUNE_098/RECEIPT.md")[#98 mid-flight EC point-base pruning gate] dropped the most-used base column after 64 public E/F40009 probes, discarded rows containing it, rebuilt B15 and continued the identical target stream. The selected column occurred in six of ten independent rows, so rank fell 10 to 4. The pruned arm was censored at 321 probes with base/augmented rank 11/14; the unchanged B16 control reached 16/17 and checked scalar 4,100 after 208. Charged EC additions were 12,060 prune, 8,004 control and 1,000 same-target rho, with scalar multiplications separate. Root matched both native independent verifiers covering checkpoint/discard, rows/ranks and 1,981,487 S4 cells. A first verifier compile failure is retained. This falsifies the declared no-loss pruning rule on this stream; reversible elimination or paid known-log substitution are different mechanisms. `[pcc:unverified]`

The #link("EC_INT8_055/PROTOCOL.md")[#55 exact byte-limb block matvec] used a naturally collected E/F1009 relation matrix with 152 source rows, 136 completed checked rows, 321 nonzeros, augmented rank nine and point-checked target coordinate 701. Four unsigned-byte/s32 dot passes matched all 1,088 direct modular block outputs; root reran the independent native verifier. Maximum accumulator 129,708 was below the rigorous 32-term bound 2,080,800. A padded nominal tensor tile would issue 147,456 byte MAC lanes versus 2,568 sparse scalar MACs; packed matrix 2,448 bytes expands to 9,216 padded bytes. One CPU process measured 4 µs direct sparse matvec and 33 µs byte emulation, excluding original candidate generation. V1 format compile failure and V2 repair remain preserved. This exact CPU arithmetic control does not measure CUDA or complete-solver gain. `[pcc:unverified]`

The #link("ec_cm8_divisibility_20261128/RESULT.md")[#8 CM module-divisibility screen] tests a natural filter on the public order-79 subgroup of E/F1009. The order-three endomorphism acts as `[55]`, so any principal CM action `a+bω` acts as scalar `a+55b mod79`: its image is all 79 points when nonzero and only infinity when zero. A frozen control checked `1−ω` (norm three, scalar 25) admitting all 78 nonidentity candidates and `24+ω` (norm 553, scalar zero) admitting none. Independent modular-scalar replay and root rerun agreed; V1 parser failure and V2 repair are preserved. This subgroup predicate cannot selectively filter relation candidates. The original number-field lift and return map remain unspecified, so #8 stays a partial control. `[pcc:unverified]`

The #link("ec_planner29_rank_20261128/RESULT.md")[#29 rank-reward online planner] trained on E/F1009 and tested a frozen first-eligible disjoint E/F1031 order-1061 curve. Online choices were block four for all eight held-out targets, identical to fixed training-best; both had 75 exact hits, 8/8 coverage and rank 23/24. Free static block one had 55 hits but the same rank and coverage. The trained policy paid 327,680 candidate patterns including training versus 65,536 for static. Root matched an independent scalar-congruence replay of labels, choices and ranks. This finite-state adaptation had no online choice change or rank benefit and does not execute the original deep-RL sieve-interval mechanism. `[pcc:unverified]`

The #link("WS68_LDPC_DEPENDENCY_068/RECEIPT.md")[#68 exact Tanner dependency gate] used the same natural E/F1009 matrices for degree-one peeling plus Gaussian and direct coefficient-preserving Gaussian. On 18 full-only rows, peeling removed one row, produced the same checked weight-five dependency and saved one inversion and seven multiplications before 315 coefficient scans. On 137 partial-filter rows, it removed none and produced the same weight-four dependency with identical 38 additions, 77 multiplications and six inversions. Root matched native independent replay of 152 source point relations, 136 completed rows, 370 witness terms, target 701 and matched rho. Collection charged at least 15,881/25,027 EC additions in full/partial arms versus rho's 139. This exact 2-core control does not execute probabilistic LDPC belief propagation or give a full-cost improvement. `[pcc:unverified]`

The #link("EC_TENSOR_NULL_047/PROTOCOL.md")[#47 tensor-train nullspace audit] used the same checked 152 source/136 complete E/F1009 rows. A separately frozen V2 found kernel `e7` of a selected rank-eight 9x9 matrix; independent replay and root rerun agreed. Every selected entry in column seven was zero, making the kernel structurally immediate. TT storage was 252 field elements versus 81 original entries; factorization cost 624/960/15 modular additions/multiplications/inversions and contractions 3,360 additions plus 3,360 multiplications, versus Gaussian 162/234/8. The initial compile and verifier parser failures remain preserved. A post-hoc V3 nonzero-column guard stopped on another zero column before factorization. A discriminating test needs predeclared costed natural-row selection covering all nine columns and a dependent ninth row; this remains a partial control. `[pcc:unverified]`

The #link("EC_TENSOR_NULL_047/V4_RESULT.md")[#47 V4 successor] froze a deterministic full-support selector before compilation. On the previously observed 136 complete rows it chose a natural rank-eight 9x9 matrix with all nine columns supported and a dependent ninth row. Exact TT Krylov from the second fixed start found kernel `[37,998,456,475,655,658,853,735,1]`, matching direct Gaussian. Independent replay checked all 152 source and 136 complete EC identities, selection, rank and kernel. Selection alone cost 175,344 modular additions, 299,884 multiplications and 4,790 inversions, versus direct Gaussian 261/333/8 on that matrix; factorization added 512/848/15 and contractions 6,384/6,384. This clears the V2/V3 zero-column confounder on the fixed observed stream but gives no held-out or end-to-end cost advantage. The first default-edition compile failure and amendment are preserved. `[pcc:unverified]`

The #link("ec_s4_orbit24_20261128/RESULT.md")[#24 exact S4 orbit quotient] ran ordered-grid and permutation/sign-quotient single-target pipelines on public E/F1031 with identical 16-point base and coordinate-only Q. Both accepted the same 17 rows, reached rank 17 and checked scalar 463. A separately frozen qualifier compared complete distinct relation-row sets at all nine relation targets; root reran it and matched the retained output hash. Quotienting reduced S4 evaluations 36,864 to 7,344 and candidate-sum additions 589,824 to 58,752. Whole cold CPU/wall readings were 463/471 to 58/59 ms, one fixed-order pair. Same-target rho used 28 iterations and 84 walk additions, with timing at millisecond resolution. This is an exact relation-generator component reduction, still far above rho's counted group work on this instance. The current #24 priority is to reduce remaining candidate and field costs while retaining checked rank and a complete cold cost case. `[pcc:unverified]`

The #link("WS68_GRAPH_CYCLE_075_076/RECEIPT.md")[#75/#76 coefficient-compatible graph panel] froze public E/F1009, one small plus 32 large base points, coordinate-selected Q and four 512-candidate paired streams. Exact modular large-column elimination checked graph dependencies rather than treating every topological cycle as a relation. Graph first-pin indices were 7/40/32/15; an identically streamed sign-canonical direct-point collision hash pinned at 7/21/3/15. No stream had an earlier graph certificate. The graph's 561-addition pair setup alone exceeded matched same-target rho's 157 additions; graph cold addition lower bounds through its first pin were 803/1,724/1,548/1,034. Root recompiled and reran the independent verifier on all four raw cases; each passed candidate, edge, rank, witness, hash and rho checks. A first root replay from the repository top failed because the verifier expects case files in its own directory; rerunning there passed without changing source. The panel narrows the F1/L32 graph-cycle mechanism and leaves other geometries open. `[pcc:unverified]`

The #link("EC_JACOBIAN_CYCLE_013_P6421/PROTOCOL.md")[#13 larger-subgroup non-fibre panel] froze a fixed complementary coset on the certified F6421 cover and 64 target-labelled source pairs in an order-3191 subgroup. It produced 35 split non-fibre rows and 29 nonsplit cases, with zero whole fibres and zero signed-source collisions. The observed relation graph had 69 vertices; base and target-augmented ranks were both 35, so this stream supplied no target-column certificate before its cap. Matched same-target rho checked scalar 997 in 934 reported group operations. The independent GP verifier checked all 64 source points and 35 projected EC identities and reproduced ranks 35/35; root reran it and matched the retained stdout hash. Genus-two reduction remains producer checked rather than independently replayed here. This construction separates non-fibre row production from direct source collisions, while the target-bearing cycle remains the missing step. The initial sparse-checkout compile failure and local checkpoint bypass are retained. `[pcc:unverified]`

== Updated highest-impact directions after the parallel panels

+ *#24 exact relation generation.* The quotient removes 90% of candidate-sum additions on one checked stream while preserving every distinct row, but its 58,752 additions remain 699.4 times rho's 84 walk additions on that instance. The next generator must reduce candidate and field costs while preserving rank on a fresh held-out curve, with setup, target construction, solve and failed arms charged. `[pcc:unverified]`
+ *#13 target-bearing Jacobian cycle.* The F6421 panel supplies genuine non-fibre rows before any source collision. A prospective section or pair schedule must yield a coefficient-aware target-column pivot before the signed-source collision threshold, with independent divisor reduction and cover-map replay. `[pcc:unverified]`
+ *#75/#76 partial-relation geometry.* The F1/L32 graph has exact dependencies, but never pins before the direct collision hash and already loses on pair setup. A new base/large-point geometry needs a precomputed prediction of an earlier coefficient-compatible cycle and a setup cost below the matched control. `[pcc:unverified]`
+ *#52/#47/#84 solve-stage methods.* Measure on a naturally collected matrix large enough that exact solve dominates collection; report TT/Ising/separator overhead and direct finite-field elimination on identical rows. The current #47 full-support matrix selector costs far more than its direct solve. `[pcc:unverified]`

The 100 individually indexed primary dispositions remain 5 bounded original-mechanism stages, 32 partial EC controls, 18 analytic screens and 45 descriptions without a runnable EC construction or matching input. These new panels deepen existing rows and do not make the uninstantiated 45 experiments complete. `[pcc:unverified]`

== 2026-11-28 coined walk, residue slices and MCMC continuation

The #link("EC_QUANTUM_WALK_041/PROTOCOL.md")[#41 coined-walk panel] used a 16-mask signed EC relation graph. Root reran the independent exact GP replay. At frozen steps 2/4/8, marked probabilities were 1/2, 13/32 and 403/2048, versus checked classical-walk 11/32, 127/256 and 22943/32768. The classical simulator made 624 EC additions at step 12. A scalable EC graph, coherent circuit and target certificate are still absent. #41 is now a partial EC control. `[pcc:unverified]`

The #link("WS68_RESIDUE_SLICES_094/RECEIPT.md")[#94 coordinate-residue panel] matched direct and nested lookup on all 208 probes, 162 exact witnesses, ranks 16/17 and scalar 4100. Both arms charged 8004 collection EC additions; the nested arm added 30,592 residue operations and 104,277 bucket scans. Root recompiled and matched both independent native EC replays and the filter-counter replay. Its equality filter acts only after pair-table and residual-point construction; #94 is a partial EC control. `[pcc:unverified]`

The #link("WS68_MCMC_099/RECEIPT.md")[#99 eight-seed Metropolis panel] predicted stationary table hits 649/12309 against uniform 45/1013, yet observed 184 versus 207 exact hits per 4096 paid proposals, Metropolis versus always-accept. Both pinned 7/8 arms with different censoring. Listed full-cap EC additions were 4895/4918 across eight fresh arms, plus a 1,018,081-y-test census per fresh arm; matched rho used 151 additions per arm. Independent native replay checked all 8192 proposals and 16 streams. This is a bounded original-mechanism stage with no cold-cost or coverage gain. `[pcc:unverified]`

The 100 primary dispositions are now *6 bounded original-mechanism stages, 34 partial EC controls, 18 analytic screens and 42 descriptions missing a runnable EC construction or matching input*. Every numbered idea has a disposition; the 42 missing-construction entries are not experimental completions. The local checkpoint gate exits 2 for missing `.resume/RESUME.md`; the user authorized the bounded public local bypass. `[pcc:unverified]`

=== Highest-impact next directions after the continuation

+ *#24 exact relation generation.* Preserve checked S4 quotient rows and rank while reducing the remaining 58,752 candidate-sum additions toward same-target rho's 84 on the fixed E/F1031 instance; repeat on a held-out curve with complete cold costs. `[pcc:unverified]`
+ *#13 target-bearing Jacobian cycle.* Convert non-fibre F6421 rows to a target-column pivot before a direct signed-source collision, independently replaying divisor reduction and charging cover/map cost. The observed ranks remain 35/35. `[pcc:unverified]`
+ *#75/#76 partial-relation geometry.* Predict a coefficient-compatible cycle earlier than the identical-stream direct-point collision and charge pair setup; the tested F1/L32 graph has no earlier certificate. `[pcc:unverified]`
+ *#99 inexpensive EC potential.* Revisit only if prelookup scoring improves exact relations and target-rank yield per paid proposal on held-out curves after score construction and rejection are charged. #41's coherent-circuit prerequisite and #94's post-table filter place them behind the relation-generation directions. `[pcc:unverified]`
