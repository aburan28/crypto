# Prime-field ECDLP lead inventory and measurements

The November manifest and December directory contain **188 distinct record IDs**. The December experiments cover primes from 101 to 149. None records an end-to-end S59 discrete-log computation or measures how its total work scales with subgroup order. [pcc:unverified]

## November sweep

The manifest lists 173 IDs, including 13 IDs that were renamed or merged between earlier inventories. The directory's 189 top-level entries include supporting files and a figures directory. Adding December's 15 distinct IDs gives 188 records across these two collections. This count allows related hypotheses and repeated datasets. [November manifest](../lead_sweep_20261110/leads.json) · [Sweep report](../lead_sweep_20261110/SWEEP_REPORT.md)

The November report classifies 98 results as consistent with the prediction, 28 as falsified, 42 as inconclusive, and 5 as not run. Of the 42 inconclusive results, 30 had a failed control. For 82 entries, the authors judged that the toy experiment did not address the sub-square-root question. These are dispositions of individual experiments. [November results](../lead_sweep_20261110/SWEEP_REPORT.md)

## December measurements

The table preserves the closure labels in the individual reports. Eleven are negative, three positive, and one inconclusive. Thirteen reports contain 20 rows each across the primes 101, 103, 107, 109, and 113. The hypergraph report has 15 rows on those primes. The entropy report has 50 rows spanning ten primes through 149. [pcc:unverified]

| Lead and report | Recorded closure | Observable in the saved rows |
|---|---|---|
| [Tropical degeneration](leads/LEAD-NEW-tropical-degeneration/RESULT.md) | NEGATIVE | Shared j series |
| [Modular forms and Galois relations](leads/LEAD-NEW-modular-galois-relations/RESULT.md) | NEGATIVE | 0 of 20 rows flagged an extra relation |
| [Iwasawa theory and Euler systems](leads/LEAD-NEW-iwasawa-euler-systems/RESULT.md) | NEGATIVE | 0 of 20 rows flagged an algebraic relation |
| [Matroid point configurations](leads/LEAD-NEW-matroid-point-config/RESULT.md) | NEGATIVE | All 20 configurations had 8 points. Pearson correlation is undefined |
| [Hypergraph decomposition](leads/LEAD-NEW-hypergraph-decomp/RESULT.md) | POSITIVE (weak) | Mean degree ratio 0.5146 and mean component ratio 1.0000 across 15 rows |
| [Algebraic topology and cohomology](leads/LEAD-NEW-algebraic-topology-cohomology/RESULT.md) | NEGATIVE | Shared j series |
| [p-adic Hodge theory](leads/LEAD-NEW-p-adic-hodge-perfectoid/RESULT.md) | POSITIVE | Discriminant-expression residue vs. point-count proxy, correlation −0.3426 |
| [Derived and motivic invariants](leads/LEAD-NEW-derived-ag-motivic/RESULT.md) | NEGATIVE | Shared j series |
| [Quantum-inspired tensor networks](leads/LEAD-NEW-quantum-inspired-tensor/RESULT.md) | NEGATIVE | Shared j series |
| [Information-theoretic entropy](leads/LEAD-NEW-info-theoretic-entropy/RESULT.md) | NEGATIVE | Correlation −0.0872 across 50 rows |
| [Arithmetic dynamics](leads/LEAD-NEW-arithmetic-dynamics-general/RESULT.md) | INCONCLUSIVE | Affine points with y = 0 vs. point-count proxy, correlation 0.2717 |
| [Diophantine approximation](leads/LEAD-NEW-diophantine-approx-general/RESULT.md) | POSITIVE | 12 of 20 curves had a new coordinate pair. Mean 66.3 new pairs per curve |
| [Model theory](leads/LEAD-NEW-model-theory-ominimal/RESULT.md) | NEGATIVE | Shared j series |
| [Noncommutative geometry](leads/LEAD-NEW-noncommutative-geometry/RESULT.md) | NEGATIVE | Shared j series |
| [Homotopy theory](leads/LEAD-NEW-homotopy-tmf/RESULT.md) | NEGATIVE | Shared j series |

### What the correlations measure

Each of the seven rows marked **Shared j series** uses the same 20 ordered curves and the same 20 predictor values. Each value is the least nonnegative residue of the curve's j-invariant. Their common response, labelled `ecdlp_difficulty`, equals `sqrt(pi * n_points / 2)`, where `n_points` counts affine points and omits the point at infinity. This produces one Pearson correlation of −0.0844364 repeated under seven names. The response contains no measured solver time. [Tropical producer](leads/LEAD-NEW-tropical-degeneration/run.py) · [Stored values](leads/LEAD-NEW-tropical-degeneration/closure_result.json)

The p-adic record uses the same response and the residue of `4*a**3 + 27*b**2` as predictor. Its runner applies an absolute-correlation threshold to obtain its positive label. In the matroid record all configurations have the same size and hence the same response. Its runner writes zero when a variance vanishes. [p-adic producer](leads/LEAD-NEW-p-adic-hodge-perfectoid/run.py) · [Matroid producer](leads/LEAD-NEW-matroid-point-config/run.py)

The Diophantine record counts unordered pairs of affine points whose x-coordinates pass a quadratic test and fail a linear test. Across 20 curves it records 1,326 such pairs, or **66.3 pairs per curve**. A separate count gives **12/20 curves (60%)** with at least one pair. Neither statistic measures the rank of group relations or the cost of solving a discrete logarithm. [Individual report and field-by-field explanation](leads/LEAD-NEW-diophantine-approx-general/RESULT.md)

The experiment plans and their reported outcomes can be compared directly. A label in this table applies to the observable that the runner computed. [Experiment matrix](CLOSURE_EXPERIMENTS.md) · [Intake and protocols](README.md)
