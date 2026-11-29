# H116 chiral second-lift Frobenius-cycle parity source gate

Protocol `H116-CHIRAL-SECOND-LIFT-FROBENIUS-CYCLE-PARITY-001`, the degree-8
second-lift polynomial, deterministic distinct/equal-degree factorization,
residue-field square lift, lossless 15-bit cycle-count encoding per fiber,
all 240 single-bit/complement rules, inherited controls, within-curve shuffle
statistic, sources and launch manifest were frozen before evaluating any
second-lift feature against a scalar label.

```text
204c32e367554208f4149c98a1dba38e1699172c62cbc9e9b2950f4e59f9b02c  CHIRAL_SECOND_LIFT_FROBENIUS_CYCLE_PARITY_PROTOCOL.md
9c4a60a4d5c60824ebeb8b773922575dd536835a54ce0d88ebd79189b18b301b  CHIRAL_SECOND_LIFT_FROBENIUS_CYCLE_PARITY_LAUNCH.json
7606bda1c676bd1e9641d2063585d7cab2f232b7ef50cc96c34d2edf239f6730  h116_chiral_branch_residual_parity.rs
e5f508ffb20586f500b0c54c8f6529a6157893a339f9dc42cdd5356c689ecdc8  h116_producer.rs
577015b44fae9828b9bddf1b2afc0403e4f44d732b3a01325f42253f0982cc82  h116_field.rs
2bafe271f1b2f6e6eb1a100f672f81e2b16bbe30b6db29ac579c0740dfe9eddf  ../../src/hash/sha256.rs
```

Pre-run build gate:

```text
h116 chiral branch residual parity selftest: pass rules=512 resultant_rules=812 trace_rules=243 invariant_rules=512 kummer_rules=512 orbit_rules=600 second_lift_rules=240
3c9f0a1c52901b7e078e2a11e3836994fdbdde7f8d1995ee4af3b09bf6d6fe50  /tmp/h116_chiral_second_lift_frobenius_cycle_parity
```

The source compiled with pinned Rust 1.100.0 under
`--edition=2021 -O -D warnings`.  No target second-lift tuple, selected
feature or shuffle score existed when this gate was written.  The first
permissible scored run is from the first pushed commit containing these exact
bytes.
