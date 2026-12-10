# Execution of the five additional prime-field ECDLP leads

**Started:** 2026-12-10  
**Tracking:** PR #7617 and merged source PR #7620, Conductor T-135; continuation result PR to be bound on the next commit.

**Scope:** public benchmark, published challenge, toy and synthetic instances only.

**Status:** native development controls implemented; no EKS experiment outcome yet.

This study executes the five lanes ranked in
`research/prime_field_new_leads_20261210/REPORT.md`:

1. split-graph shared-branch triangular extraction;
2. prime-field GAG chain/tree/monolithic presentation comparison;
3. isogeny-transported relation production with native controls;
4. automorphism-equivariant PKM with exact vacuity and rank guards;
5. selected generalized-Jacobian sections and a separate global surface-lift obligation.

`PROTOCOL.md` freezes the common accounting and per-lane decision rules. `seed-manifest.json` implements `isogeny-labs/experiment-seeds/v1`. Raw measurements, reports, visuals and replay records will be added only after the corresponding committed protocol and EKS admission.

The historical GAG run-001 was over `F_(p^3)` and is not a prime-field control. The split-graph source's 26 original extraction-capped systems remain censored historical cells; the new extractor is evaluated in a new run and never rewrites that record.

## Development checks (not experiment outcomes)

```sh
cargo test --example prime_lead_section --example prime_lead_gag \
  --example prime_lead_pkm --example prime_lead_transport
cargo run --example prime_lead_gag -- preflight /tmp/gag-preflight
cargo run --example prime_lead_section -- /tmp/section-small.json
cargo run --example prime_lead_section -- --s59 \
  research/prime_field_new_leads_execution_20261210/derived-seeds.jsonl \
  /tmp/section-s59-smoke.json 1
cargo run --example prime_lead_transport -- /tmp/transport.json
cargo run --example prime_lead_pkm -- /tmp/pkm.json
PATH=/path/to/pinned-msolve:$PATH cargo run --example prime_lead_gag -- \
  selftest /tmp/gag-selftest
```

The pinned msolve source revision is
`3672113ee2c696a2ac9c637636e0f7214f500ba1`. The full GAG `run` and S59
`--s59` commands without a case limit are reserved for the admitted EKS payload.
Lane 5b is documented in
`problems/elliptic-surface-scalar-compatible-global-lift.md`; it has no height
run before an explicit scalar-compatible construction exists.

All development and experimental results from this study are
`[pcc:unverified]` unless a separately signed PCC standing is named. No PCC
identifier is minted by this protocol.
