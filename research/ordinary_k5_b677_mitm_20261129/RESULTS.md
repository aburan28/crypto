# Five-term MITM control on an ordinary 31-bit prime-field curve

2026-11-29. Public coordinate-only [`b677.json`](../primefield_ic_e2e_20261129/b677.json). The primary [`PROTOCOL.md`](PROTOCOL.md) and post-run [`SUCCESSOR_PROTOCOL.md`](SUCCESSOR_PROTOCOL.md) were committed **before** their respective producer sources and executions. The successor changed only the query cap from 5,000 to 10,000 and ran in a fresh process. This is a conventional, fully charged meet-in-the-middle stand-in for a five-term relation oracle, not Kaarelson's formal `p^{o(1)}` engine. No `PCC-*` or matched-rho speedup is claimed.

![Cumulative relation rows and signed-column rank, with the primary cap and successor recovery](YIELD.png)

The plot is derived from the retained transcripts by [`yield_plot.py`](yield_plot.py); an editable [`SVG`](YIELD.svg) is also supplied. The first 5,000 queries and 32 rows are identical between the primary and successor streams. The dashed line marks the preregistered primary cap; the dotted line marks the later, separately frozen successor solve.

## Curve and relation source

The target curve is `y²=x³+847514846x+2087444724` over `F_2147483647`, with prime order `q=2147446831`, trace `36817`, nonzero discriminant `1898976287`, and `j=2145262698`. It is ordinary; `j` excludes exceptional automorphisms; the embedding degree relative to `q` exceeds 128. Both public points pass `qP=O`, and Hasse plus `q>4sqrt(p)` certifies the full order. The generator x-coordinate is outside the five-term factor base, so the p101 control's generator-column shortcut is absent. No extension field or target scalar is an input.

The exact bound `x<ceil(p^(1/5))=74` gives 70 signed base points but only 35 x-columns after known `P,-P` identities are quotiented. The producer built **all 343,000 ordered triples**, stored 333,200 generic/nonzero triples at 57,190 distinct group sums, and precomputed 4,900 ordered pair sums. For every public `R=alpha G+beta Q`, it probed every pair against the triple table, checked candidate five-tuples for the generic partial-sum rule, and admitted the lexicographically least valid witness. The independent verifier rebuilt the triple stream and checked its SHA-256 `ac3338a1fee35937f343406b2830ac1270d995e0effd1cd372329e488bc5ea73`.

## Frozen outcomes and complete costs

| Charged field | Primary, 5,000-query cap | Post-run same-seed successor |
| --- | ---: | ---: |
| Stop | null at cap | recovered `d=987654321` |
| Public queries / successful rows | 5,000 / 32 | 5,909 / 36 |
| Signed x-column rank / dependencies | 32 / 0 | 35 / 1 |
| Pair probes / candidate five-tuples checked | 24,500,000 / 3,246 | 28,954,100 / 3,726 |
| Group additions / scalar calls | 25,976,120 / 10,002 | 30,514,167 / 11,821 |
| Cold build wall | 2.557 s | 2.608 s |
| Complete cold wall / CPU | 55.145 / 55.071 s | 62.873 / 62.753 s |
| Peak RSS | 50,712 KiB | 50,740 KiB |
| Independent replay | [`PASS`](VERDICT.json) | [`PASS`](VERDICT_SUCCESSOR.json) |

The primary run's 32 rows are independent in 35 columns, so its null is the correct capped result. The post-run successor retained the same seed and relation rule, reached 36 rows at query 5,909 and found a modular left dependency with target tags `(1998830607,1864941014)` modulo `q`. Its target coefficient is invertible, and both producer and independent verifier checked `[-A/B]G=Q`, obtaining `987654321`. Both verifiers replayed every public query, distinct-point filter, lex witness, signed row and table hash on the unmodified producer outputs. The primary and successor result SHA-256s are `6581e59063a2a924356cd2e7dd424022dc0a74b20df1695e099b67fea4d5b4ff` and `b9e00ab5d1b0712271a0c424d86eb5e2c8585dbbe99b9802b97b11c03f42a608`; all file hashes are in [`SHA256SUMS`](SHA256SUMS).

## What the result says about speed

The successor is a complete, replayed **31-bit ordinary prime-field ECDLP solve**, but the relation source dominates. It spent 28.95 million pair probes to obtain 36 rows, a measured rate of `36/5909=0.00609`; raw ordered tuple count was misleading because 333,200 generic triples collapsed to 57,190 distinct sums and 4,900 ordered pairs to 2,451 distinct sums. The 5,000-query primary rate was `32/5000=0.0064`. These are fixed-seed observations, not a proved coverage law.

The existing [same-curve optimized rho diagnostic](../prime31_graph_ecdlp_20261123/evidence/beat-rho-diagnostic-20261128/README.md) reports 45,177 counted additions in a successful run. The successor's 30.51 million producer additions are about **675 times** that count. Its Python wall time and the earlier Rust rho wall time are not a matched implementation or host comparison, so no wall ratio is asserted. Even with a constant relation-success fraction, this MITM source costs order `B³` setup plus `B²` probes per query for `B=Theta(p^(1/5))` and order `B` required rows: order `p^(3/5)` total, above rho's `p^(1/2)`. The paper's proposed `p^(2/5+o(1))` route requires a different, much cheaper decomposition oracle. Faster graph or matrix reduction alone cannot erase this measured source cost.

The earlier [four-summand graph collector](../prime31_graph_ecdlp_20261123/native/mitm_four_fast.rs) provides a separate same-curve control. Its fixture has 677 available abscissae, including 509 base and 168 extra columns. It probes all `4*C(677,2)=915,304` signed pair entries per target, exactly accounting for the [reported](../prime31_graph_ecdlp_20261123/evidence/beat-rho-diagnostic-20261128/README.md) 10,068,344 probe additions over 11 targets. Under an illustrative uniform-sum model, the expected number of distinct-index signed four-term witnesses per target is `16*C(677,4)/2147446831=64.638`; the fixed run reported `707/11=64.273`. This close single-run agreement is not a coverage proof. It shows that the recorded high raw yield is consistent with the base's combinatorial size, while this implementation still sweeps every pair for every target. If a growing family retained a constant useful fraction of those rows and needed order `B` rows, this same exhaustive collector would cost order `max(B²,p/B)`, minimized at order `p^(2/3)` for `B=Theta(p^(1/3))`; these assumptions do not bound a different relation source.

The recorded **cold build alone** used 1,014,408 additions, about 22.45 times the 45,177 additions in that complete rho diagnostic solve. This is an admission check for the measured table implementation, not a lower bound for every possible oracle. The repository's [`indexed-s3`](../../src/cryptanalysis/ic_framework/indexed_resultant.rs) prepares a quadratic pair-root index but its `decompose` still scans three base points per query; [`semaev_prime_poly.rs`](../../src/cryptanalysis/semaev_prime_poly.rs) can evaluate `S5` but evaluation alone does not extract a five-point decomposition. The native [`pkm-semaev`](../../src/cryptanalysis/ic_framework/pkm_semaev.rs) projective S3 chain accepts `m=5`; its frozen [m=4..7 cold panel](../projective_chain_f4_20261128/RESULTS_V1.md) reported every completed F4 call censored at degree cap 5, with exact outcomes supplied by exhaustive fallback. The separate [balanced m=4 F4 panel](../projective_balanced_f4_20261129/RESULTS.md) censored every `t=3` solver call under its frozen limits. None of those source paths supplies a measured, uncensored B677 five-term relation collector. A viable replacement must charge its own cold setup, failed queries, witness extraction and rank completion against the same ordinary prime-field target.
