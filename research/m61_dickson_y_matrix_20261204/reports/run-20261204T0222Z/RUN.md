# Global Dickson y-chart native run, 2026-12-04 02:22 UTC

The [frozen protocol](../../PROTOCOL.md) scheduled 13 public coordinate-input
queries on E40 toy curves with `B=4,8,16`. The single local
[run receipt](../../evidence/native_panel_local_20261204T0222Z/panel_summary.json)
closed as `verified_with_censors`: **four complete verdicts and nine
censors**. The p367/B4 planted target yielded one independently replayed
four-distinct-column relation; its absent target yielded a certified miss.
The two larger-prime B4 absent targets were complete geometric refusals with
fewer than four rational columns. All five B8 producer processes aborted on
allocation under the 2 GiB address-space limit. This prevented both B16
search pairs from passing their preregistered B8 admission gate; four B16
construction-only records are censors, not coordinate verdicts.

![Recorded lifted input terms, partial F4 row-reduction multiplication equivalents and exact 2+2 hash-probe controls for the 13 frozen cells. Colors show verdict and censor status.](../../figures/search-costs.png){width=95%}

[Editable plot source](../../figures/plot_costs.py) ·
[SVG graph](../../figures/search-costs.svg) ·
[Plotted data and source hashes](../../figures/search-costs.data.json) ·
[Independent analysis](../../evidence/native_panel_local_20261204T0222Z/analysis.json) ·
[Producer](../../producer/src/main.rs) ·
[Verifier](../../verifier/verify.rs)

## Run identity and envelope

The source-frozen panel began at `2026-12-04T02:22:27.862213Z` and ended at
`02:29:53.484880Z`, in the protocol's fixed fixture order. Its source head
was `0336352d9b455526820b4edf4743a483f3cb123a`. The producer binary
SHA-256 was
`f002de5d0a188515d2deefb2a21da37d885e1053cf67ffe88202d1cde0e634cf`;
the independent verifier binary SHA-256 was
`f683356df75c2f4743e16700b975a29ff51a39a8e8918fdce6033fed779e6fd5`.
The [raw directory](../../evidence/native_panel_local_20261204T0222Z/)
preserves each child command, stdout, stderr, JSON/TSV when produced,
process exit, wall/CPU/RSS receipt, controls, gates, and verifier streams.

Each producer child had a 2,147,483,648-byte `RLIMIT_AS`, a 120-second
B4/B8 or 180-second B16 wall cap, and one Rust/Rayon/OpenMP thread. The
shared local cloud host exposed five logical AMD EPYC 9V74 CPUs, Linux
6.18.64 and Rust 1.100.0. These process timings are diagnostics on this
host, with no CPU pinning or calibrated matched-rho experiment. The EKS
default route and live budget readback were unavailable for this attempt.

## Cell outcomes

| Cell | Coordinate result | Recorded lifted input terms | Partial F4 row-mul equivalents | Process wall / peak RSS |
| --- | --- | ---: | ---: | ---: |
| p367/B4 planted | Complete: one replayed relation | 669 | 2,181,830,911 | 0.834 s / 143,424 KiB |
| p367/B4 absent | Complete: certified miss | 669 | 2,179,827,850 | 0.607 s / 143,336 KiB |
| p8191/B4 absent | Complete: geometric refusal | — | — | 0.023 s / 13,440 KiB |
| p131071/B4 absent | Complete: geometric refusal | — | — | 0.022 s / 13,440 KiB |
| p8191/B8 planted | Censored: allocation abort | — | — | 100.595 s / 2,087,504 KiB |
| p8191/B8 absent | Censored: allocation abort | — | — | 99.715 s / 2,087,496 KiB |
| p8191/B8 legacy planted | Censored: allocation abort | — | — | 105.348 s / 2,087,556 KiB |
| p131071/B8 planted | Censored: allocation abort | — | — | 67.835 s / 2,085,996 KiB |
| p131071/B8 absent | Censored: allocation abort | — | — | 68.673 s / 2,085,892 KiB |
| p8191/B16 planted | Censored: construction only | 1,891 | — | 0.024 s / 13,516 KiB |
| p8191/B16 absent | Censored: construction only | 1,691 | — | 0.024 s / 13,656 KiB |
| p131071/B16 planted | Censored: construction only | 1,891 | — | 0.023 s / 13,540 KiB |
| p131071/B16 absent | Censored: construction only | 1,271 | — | 0.043 s / 13,548 KiB |

The five B8 children exited `-6`, each raw stderr containing `memory
allocation of ... bytes failed`; they produced no case JSON/TSV and did not
reach the 120-second wall cap. Their internal allocation site, circuit term
counts and F4 counters are unknown. No absence claim follows from them.
Both B8 planted/miss pair gates were false, although the saved partial
verifier checks passed. B16 therefore constructed the lifted equations but
did not invoke F4 or yield a coordinate verdict. All four B16 constructions
had 19 variables, 20 equations and input degree 11; their term counts are
shown above. **The B16 construction-only path omitted the supplied-section
given-triple diagnostics required by protocol §3.** Its
`candidate_count=0, all_accepted=true` fields are vacuous and cannot stand
for those controls. This is a recorded protocol deviation and an immediate
follow-up task.

The p367/B4 lifted systems had 11 variables, 12 degree-11 equations and
669 input terms each. Their recorded F4 row counters are about 2.18 billion
equivalents. That counter omits construction, preprocessing, root selection,
candidate filtering and recovery, and is not a full query cost. Their
`solving_degree=5` is only a solver diagnostic: input and reached degree
were both 11. The p367 planted case recorded eight deterministic root-split
attempts and no exhaustive fallback y-tests. The fixed splitter still has
an `O(p)` worst-case fallback.

The plotted 2+2 control reports exact hash probes on the same 13 cells, in
its own unit. On the p367/B4 pair it recorded 24 probes per cell; its
[baseline receipts](../../../m61_dickson_quartic_solver_20261203/evidence/baseline_panel/)
give 816 table-plus-query Fp multiplications per cell. Those counters do
not cover the same phases as F4 row equivalents, so no total speed ratio
can be read from the figure. The figure's per-cell copied counts and the
two input SHA-256 hashes are in its `.data.json` companion.

## Independent checks and cost conclusion

The eight fixed geometry controls passed. Independent verification passed
the controls, the complete panel replay and both partial B8 pair checks.
Four one-field mutations of target x, verdict, x-discriminant and witness x
were rejected for substantive mismatches. The analyzer's
`verified_with_censors` status preserves those successes alongside the
nine incomplete cells; it does not complete those queries.

The [results report](../../REPORT.md) states the full cost ledger. A
coordinate-input index-calculus query requires a witness **or certified
miss** for every residual, with all unsuccessful search, recovery, setup,
rank and descent work charged. This run demonstrates the supplied-section
geometry and one B4 relation/miss pair, then reaches a memory censor at
B8. It provides no `B^o(1)` complete search bound, no measured relation
yield, rank or descent, and no matched-rho advantage. The negative result
is specific to the frozen lifted F4 implementation and cap; the compact
quotient evaluator and other search representations remain open.
