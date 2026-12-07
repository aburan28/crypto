# Rust Dickson y-chart coordinate panel, 2026-12-04 03:38 UTC

This is the second, separately labelled attempt under the [frozen
protocol](../../PROTOCOL.md). The first panel was scheduled and analyzed
by Python; its [raw receipts](../../evidence/native_panel_local_20261204T0222Z/)
remain historical diagnostics. This attempt used a Rust runner, Rust
producer, independently implemented Rust verifier, and Rust receipt
analyzer. It kept the exact 13 toy coordinate inputs, eight controls,
order, 2 GiB producer address-space cap, 120/180 s producer wall caps,
B8-to-B16 gate, and four one-field mutations.

The [panel summary](../../evidence/native_panel_rust_20261204T0338Z/panel_summary.json)
and [independent analysis](../../evidence/native_panel_rust_20261204T0338Z/analysis.json)
both report `verified_with_censors`: **four complete coordinate decisions,
five external B8 censors, and four gated B16 construction-only censors**.
This status means the schedule and replay completed; nine coordinate
queries did not. No B8 allocation failure is a certified miss.

![Native Rust receipt chart of all 13 coordinate statuses and local process diagnostics.](../../figures/native-panel-status.png){width=97%}

[Editable native SVG](../../figures/native-panel-status.svg) ·
[Rust chart generator](../../figures/native_chart/src/main.rs) ·
[Rust panel/analyzer](../../native_panel/src/main.rs) ·
[producer](../../producer/src/main.rs) ·
[verifier](../../verifier/verify.rs)

## Frozen identity and custody

The native runner's source head was `7303c37d540cd77792fa048beec78d246219b36e`.
It ran from `2026-12-04T03:38:36.382661603+00:00` to
`03:46:06.636614617+00:00`. Release binary SHA-256:

| Binary or source | SHA-256 |
| --- | --- |
| Rust panel runner and analyzer executable | `48f0aa353f4f0c9ef9d7aa1328ce4ecd08eed778e70088cccddc623b80d740f3` |
| Frozen Rust panel source composite | `a4b646c99edc049c486cd01d0be5f7932e6eb215b0c93adcf9d8cb5b1b77ceab` |
| Rust producer executable | `f002de5d0a188515d2deefb2a21da37d885e1053cf67ffe88202d1cde0e634cf` |
| Copied Rust verifier qualifier executable | `f683356df75c2f4743e16700b975a29ff51a39a8e8918fdce6033fed779e6fd5` |
| Rust analyzer output | `34d44f2d08f5b9528ce5e14ac855af9a14a448c6e3ff8d0cecb3e01093b00be2` |

The new [build, pre-call, and post-call manifests](../../evidence/native_panel_rust_20261204T0338Z/custody/)
have separate names, create-new/read-only custody, source and binary
hashes, and the final summary hash. The copied verifier qualifier was
read-only and executable (`0555`); its hash was checked before and after
each verifier call. The fixed verifier controls were the first external
call. The 4.65 MB qualifier binary remains local and is not in the Git
archive; the manifests pin its SHA-256 and the checked verifier source.
A fresh-machine replay must rebuild and requalify that executable.

The shared local Cloud host exposed five AMD EPYC 9V74 vCPUs without CPU
pinning. Each producer child had `RLIMIT_AS=2,147,483,648` bytes and one
Rayon/OpenMP thread. EKS admission and matched-rho calibration were not
available for this local attempt. Wall and RSS are process diagnostics,
not asymptotic costs.

## All scheduled coordinate cells

| Cell | Native coordinate outcome | Lifted terms | F4 row-reduction mul equivalents, partial | Child wall / peak RSS |
| --- | --- | ---: | ---: | ---: |
| p367/B4 planted | complete relation, one independently replayed witness | 669 | 2,181,830,911 | 0.725 s / 143,360 KiB |
| p367/B4 absent | complete certified miss | 669 | 2,179,827,850 | 0.624 s / 143,276 KiB |
| p8191/B4 absent | complete geometric refusal, two rational columns | — | — | 0.021 s / 4,904 KiB |
| p131071/B4 absent | complete geometric refusal, three rational columns | — | — | 0.021 s / 4,904 KiB |
| p8191/B8 planted | external allocation censor, exit `-6` | — | — | 106.696 s / 2,087,744 KiB |
| p8191/B8 absent | external allocation censor, exit `-6` | — | — | 105.307 s / 2,087,536 KiB |
| p8191/B8 legacy planted | external allocation censor, exit `-6` | — | — | 102.103 s / 2,087,672 KiB |
| p131071/B8 planted | external allocation censor, exit `-6` | — | — | 65.488 s / 2,086,004 KiB |
| p131071/B8 absent | external allocation censor, exit `-6` | — | — | 67.505 s / 2,085,872 KiB |
| p8191/B16 planted | gated construction only; no coordinate verdict | 1,891 | — | 0.021 s / 5,040 KiB |
| p8191/B16 absent | gated construction only; no coordinate verdict | 1,691 | — | 0.021 s / 5,040 KiB |
| p131071/B16 planted | gated construction only; no coordinate verdict | 1,891 | — | 0.021 s / 5,084 KiB |
| p131071/B16 absent | gated construction only; no coordinate verdict | 1,271 | — | 0.021 s / 5,084 KiB |

Each B8 stderr names a failed allocation. The children exited before
their 120 s wall caps but near the producer address-space limit; no
producer JSON/TSV was emitted. The runner retained the raw process
streams and selected synthetic `undetermined` TSVs with explicit
`producer_process_failure` reasons. The exact allocation site and B8
lifted circuit terms are unknown. Both B8 partial replays passed, but
their planted/miss pairs were incomplete, so neither B16 F4 search was
admitted. The four B16 constructions have 19 variables, 20 equations
and input degree 11. They did **not** run the supplied-section
given-triple diagnostic promised in protocol §3; vacuous
`candidate_count=0, all_accepted=true` fields are not a passed control.

## Independent checks and cost interpretation

Eight producer controls and independent verifier fixed controls passed.
The verifier read all eight producer control files, both B8 pairs, and
all 13 selected case TSVs. It rejected four one-field mutations of the
target x, verdict, x-discriminant and witness x. The Rust analyzer
checked process receipts, raw hashes, source/qualifier custody, fixed
commands/caps, case identities, censor totals, gate decisions, and the
mutations before writing the v2 analysis.

The p367/B4 lifted systems recorded 11 variables, 12 equations of
input degree 11 and 669 terms each. Their F4 counters cover **row
reduction multiplication equivalents only**. The older expanded-x
same-cell systems recorded 919 and 915 row-reduction equivalents with
25 expanded terms; the exact 2+2 baseline counted 1,105 and 1,030
full Fp multiplications, respectively. These units and phases are
different, so they do not form an end-to-end speed ratio. The native
repeat preserves the earlier algebraic/censor conclusion while giving
it a compliant Rust experiment path.

For `L≈B/2` rational base columns and curve order `N`, the uniform-sum
heuristic gives `λ≈16 binom(L,4)/N` tuples per residual and about
`L/λ≈12N/B³` collection queries, including failures. Cold one-target
ECDLP cost must also include base setup, full witness or certified-miss
work per coordinate query, rank/sparse linear algebra, and arbitrary
target descent. At `B≈N^(1/5)`, a `B^o(1)` **complete** four-column
query would be needed for the `N^(2/5+o(1))` balance. This lifted F4
implementation did not establish that law and was memory-censored at
B8. The result closes only this frozen arm under its cap, not compact
circuits or other search methods. No PCC ID, complete ECDLP solver,
relation yield/rank observation, or matched-rho advantage follows.
