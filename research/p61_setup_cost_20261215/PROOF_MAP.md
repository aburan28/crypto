# Proof map for cold setup and online cost

In [#8407](../p61_interval_population_20261215/Population.lean) an accepted law and its correspondence to the raw models are hypotheses. The [last-coordinate theorem](../p61_last_coordinate_20261215/PopulationLink.lean) still expects them as inputs. This study constructs a law and retains the supplied rates at each occurrence. The proof establishes an implication for abstract process costs. [pcc:unverified]

The shared knowledge base executable was unavailable. The [earlier inventory](../p61_interval_expectation_20261215/PROOF_MAP.md) records the CryptoLean review. The proof uses Mathlib's numbering of a finite type, equivalence between affine points with infinity and points of a Weierstrass curve, the two possible signs of a square root, and finite cardinality bounds. The [source hashes](sources.sha256) include the repository inputs and the upstream manifest. [pcc:unverified]

| Source | Result | Evidence and limits |
|---|---|---|
| [Parity](Parity.lean) | evenCard, integral | A fixed-point-free involution exchanges the earlier and later elements in each pair. A binary extra label gives a natural row count. |
| [OrderSize](OrderSize.lean) | order, targetCap, orderCap | Removing infinity gives exactly the chosen affine type. Two ordinates per argument give a crude order cap independent of Hasse. |
| [Preparation](Preparation.lean) | Matched, retain, prepare | Drop precisely zero weights. Each retained position has the prescribed rows, hit, matrix and exit rates. The denominator stays fixed on all suffixes. |
| [ChargesSplit](ChargesSplit.lean) | split | Separate failed draws, successful draws with witness cost, matrix trials and verifications. Their sums include repeat visits. |
| [Families](Families.lean) | construct, phases, population | The two Hasse estimates imply positive weight through the earlier mass bound. The split of fees holds for any prices. The population result additionally requires local splitting and size bounds. |
| [Synthesis](Synthesis.lean) | joint | Fix the counting machine and its clock, then the price parameters. One constant works uniformly over admissible tables, rates and fields. |
| [SetupChecks](SetupChecks.lean) | counts, amounts, missingRetries, droppedCopy | Exact evaluations in the kernel on a retained distribution. No sampling or field assumptions enter this check. |
| [Rust control](checks.rs) | first_step, solve, formula | Solve the transient linear equations from the raw proposals, check residuals in every row and compare to a separate formula. Use checked integer arithmetic. |

## Interfaces a reviewer should check

The [family](../p61_word_energy_20261215/Assemble.lean) requires characteristic different from two, a nonzero constant coefficient, no rational cubic root, nonzero labels and the stated size and table data. The [table](../p61_word_energy_20261215/Model.lean) requires coverage of its restricted outputs. Equality of the declared targets and actual successful queries would require additional evidence. The [splitting record](../p61_last_coordinate_20261215/Slots.lean) includes the group equalities, fidelity on the last letter, local expansion and separation from permanent slots. The [written derivation](../p61_last_coordinate_20261215/DERIVATION.md) treats special geometric data under stronger hypotheses. [pcc:unverified]

The [process](../p61_interval_flow_20261215/Flow.lean) defines its mean as the limit of finite expected charges. Its setup state excludes the initial fee. The theorem adds that fee once. In the adaptive prefix result the matrix success rate can increase at a trial. Acceptance, hit and verification rates remain fixed. No individual trajectory has a proved time limit here. Successful and unsuccessful draws both pay the base fee. Drawing infinity can cost less than the allowance for a full framed query. [pcc:unverified]

The [price assumptions](../p61_interval_population_20261215/Charges.lean) allow setup tests linear in the label count up to logarithmic factors. The one-time, matrix and verification allowances are quadratic up to logarithmic factors. Draw and witness prices each admit a dominating list of short frames. That list may be empty. Even zero prices satisfy these hypotheses. Neither an implementation nor a lower bound on its costs follows. [pcc:unverified]

The [clock](../p61_interval_rate_20261215/FamilyRate.lean) is shared through the time function. It has no input-output link to these arbitrary tables. The [upstream diagnostic](../p61_interval_rate_20261215/dependencies.log) flags an admission in the challenge statement. The [axiom audit](audit.log) inspects the transitive dependencies of the local theorems, including the joint theorem. The [kernel log](kernel.log) lists the local modules replayed. An upstream warning about the challenge is expected. [pcc:unverified]

The [replay](replay.sh) requires the checked-in directory layout and pinned public packages. Run it from the study directory after preparing the Mathlib cache as described in the [report](REPORT.md). For a PDF rebuild, [render.sh](render.sh) uses Pandoc, pdfLaTeX with txfonts, Inkscape and ImageMagick. The figure is a rounded view of the first row of [checks.csv](checks.csv). [pcc:unverified]
