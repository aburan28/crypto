# Execution of the five additional prime-field ECDLP leads

**Started:** 2026-12-10  
**Tracking:** PR #7617, Conductor T-135  
**Scope:** public benchmark, published challenge, toy and synthetic instances only.  
**Status:** protocol and native implementation; no experiment outcome yet.

This study executes the five lanes ranked in
`research/prime_field_new_leads_20261210/REPORT.md`:

1. split-graph shared-branch triangular extraction;
2. prime-field GAG chain/tree/monolithic presentation comparison;
3. isogeny-transported relation production with native controls;
4. automorphism-equivariant PKM with exact vacuity and rank guards;
5. selected generalized-Jacobian sections and a separate global surface-lift obligation.

`PROTOCOL.md` freezes the common accounting and per-lane decision rules. `seed-manifest.json` implements `isogeny-labs/experiment-seeds/v1`. Raw measurements, reports, visuals and replay records will be added only after the corresponding committed protocol and EKS admission.

The historical GAG run-001 was over `F_(p^3)` and is not a prime-field control. The split-graph source's 26 original extraction-capped systems remain censored historical cells; the new extractor is evaluated in a new run and never rewrites that record.

All experimental results from this study are `[pcc:unverified]` unless a separately signed PCC standing is named. No PCC identifier is minted by this protocol.
