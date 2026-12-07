# ECDLP structure/symmetry leads: seven-lead chase, red-team corrected verdicts (2026-12-02)

Source map: workspace `docs/ic-thesaurus/structure-generic.md`, "Open leads in this section".
Each lead was chased by one agent in its own directory, then reviewed by an
independent adversarial red-team agent. The **corrected verdict** below is the
reviewer's, not the producer's, wherever they differ. Raw chase and review
records: `chase_and_review.json` (verbatim workflow output).

Every number here is **[pcc:unverified]**: no pcc claim has been minted, and
the protocols were frozen only by file mtimes within one session (each reviewer
flagged this). research-kb was unavailable to every agent; no KB receipt exists.

| # | Lead (thesaurus row) | Directory | Producer | **Corrected** | Why |
|---|---|---|---|---|---|
| 1 | T23 SGGM δ-census (row 1) | `research/sggm_delta_census_20261202` | KILLED | **KILLED** | The flag 1/δ > √r is implied by measured IC/rho on all 107 Table-B rows, so it has no kill power beyond the IC/rho column. Reviewer: with Thm 3.2's constants the threshold is ≥ √(2q), so 0/131 arms are robustly flagged. Porting the "exact ceiling" into `sggm_census` (producer's next action) would add a **false** in-model kill for the f2m18 board leader. Do not port. Python script is a cross-check only (no-Python rule); `src/bin/sggm_census.rs` is the tool of record. |
| 2 | special-j solving degree (row 4) | `research/special_j_solving_degree_20261202` | ALIVE | **NARROWED** | Pre-registered panel: 0/348 degree differences. The j=0 D=6 vs 7 gap at m=4, t=3 is post hoc (Amendment 1), one deterministic cell, cost-neutral (F4 0.989×). Open: J1728/generic F4 falls 0.973 → 0.929 → 0.896 for m=3,4,5 at t=2 (below the 0.9 trigger at m=5), but j=1728 has #Aut=4, so matched rho gains √2 that the Kummer base cannot take. Next: PROTOCOL_NEXT.md on a larger host, plus a planted m=4, t=3 control and an msolve cross-check. |
| 3 | small-CM non-unit endomorphism (row 11) | `research/small_cm_nonunit_endo_20261202` | KILLED | **KILLED** (scope narrowed) | r divides N(α^k − 1), which is at most (n^{k/2}+1)², so ord(λ) ≥ 257 (n=2) and ≥ 163 (n=3) at 256-bit r. 0 violations in an exhaustive p < 2^20 enumeration. Reviewer: the fold *beyond Aut* needs the unit-lift lemma (r divides N(α^j − ζ)). Prime equality families do exist at cryptographic size (D=−3, k=163, 259-bit), but their canonicalisation cost is not priced in the §5a band. The total is 6.9M instances, not the stated 7.2M. |
| 4 | class-group/CM bridge (row 9) | `research/class_group_bridge_lemma_20261202` | KILLED | **NARROWED** | The simulation Lemma S holds: label-only oracles (Cl(O) action, vectorization, Hecke on labels) are free and leak nothing; pointed vectorization is equivalent to ECDLP (ray class group, Lemma C). The lead's own exit criterion needs an independent review, which has not been done. Characteristic-0/Heegner lifts and representation-level CM uses are still open. Prior art: Arpin–Castryck–Komada Eriksen–Lorenzon–Vercauteren, ePrint 2024/1172. "Small-degree" Cor. S2 uses degree √\|D\|: not small, unpriced. |
| 5 | transport oracle re-pricing R6.8 (row 3) | `research/transport_oracle_reprice_20261202` | NARROWED | **NARROWED** | The sub-1 union/plain ratios (0.305–0.436) are a base-size artefact. Against a no-oracle base of the same size and image condition, the ratio is 0.992–1.023 (m=2), inside the A/A band. Lemma A (exact lifting) is proved and simulated. Reviewer: in 6/8 cells the ℓ=3 "transport" is an endomorphism of E, not an isogeny to another curve; only the 6r curve tests real transport. The open item is the joint algebraic mixed-oracle clause. |
| 6 | ISO-YIELD density control (row 6) | `research/iso_yield_density_control_20261202` | KILLED | **KILLED** (k=20 toy, m=2) | At matched on-curve count c, tower coverage equals random coverage (pooled Z −0.79; reviewer's CI at t=5 is 0.974 [0.923, 1.026]). The positive control is detected at half strength. Seed screening is the binomial tail of c plus the pairs law, about 1.54× (reviewer recomputation), not the quoted 1.77×. It is a constant-factor seed rule, not structure. Not extended to m ≥ 3 or larger k. |
| 7 | genus-3 (2,2,2) lead review | `research/g3_222_lead_review_20261202` | NARROWED | **NARROWED** | Type-(3,5) Jacobians have no rational Lagrangian in J[2], about 7/22 of prime-order genus-3 hyperelliptic Jacobians (census 0.329 [0.309, 0.350]). Coverage is therefore about 0.51, not 0.758, and the Smith comparison is 0% → ~51% of prime-order curves. The crux P2 (evaluating Φ on points) is still unconstructed. Reviewer: gate G3 as written can be passed by any homomorphism, including a brute-force DLP fake; it needs a non-cyclic or larger instance. Owned by its own session (ACTIVE P2): review only. |

## Ranked outcome

1. **Genus-3 (2,2,2) is the only exponent-level lead left** (exponent 4/3 → 1 if P2 is built), now at about 51% coverage. It is owned elsewhere.
2. **special-j (j=1728 cost trend)** and **transport mixed-oracle** are the open constant-factor or algebraic questions. Each has a concrete next test.
3. **class-group bridge**: the generic-model closure is drafted, but needs its declared independent review before the atlas entry moves to closed_obstructed.
4. **Closed:** the δ-census as a kill instrument, small-CM non-unit folds at cryptographic r, and ISO-YIELD tower structure (at the toy).

None of these is an improvement row. No leaderboard or `benchmarks/` change.
