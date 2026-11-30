# H116 chiral parent-child Frobenius lift-tree source gate

Protocol `H116-CHIRAL-PARENT-CHILD-FROBENIUS-LIFT-TREE-001`, the canonical
two-slot parent-orbit profile, all 288 parent-decorated features, all 576
bit/complement rules, the 240-rule flat control, algebraic controls, common
within-curve shuffle calibration, sources and launch manifest were frozen
before evaluating any lift-tree feature against a scalar label.

```text
58e0f03aef2fc2964213a0110c3961ffff497d42b4a173bccc67cb6afb1ef293  CHIRAL_PARENT_CHILD_FROBENIUS_LIFT_TREE_PROTOCOL.md
9375091d0ccd3c3ab302a1acba0cffa2bf390afd7bf5c6455dec861226550fcb  CHIRAL_PARENT_CHILD_FROBENIUS_LIFT_TREE_LAUNCH.json
674bbf55476b18b8444daccd3639262303355e454735a3a9c5915370781145b8  h116_chiral_branch_residual_parity.rs
e5f508ffb20586f500b0c54c8f6529a6157893a339f9dc42cdd5356c689ecdc8  h116_producer.rs
577015b44fae9828b9bddf1b2afc0403e4f44d732b3a01325f42253f0982cc82  h116_field.rs
2bafe271f1b2f6e6eb1a100f672f81e2b16bbe30b6db29ac579c0740dfe9eddf  ../../src/hash/sha256.rs
```

Pre-run build gate:

```text
rustc 1.100.0 (0ef1bc386 2026-11-09)
h116 chiral branch residual parity selftest: pass rules=512 resultant_rules=812 trace_rules=243 invariant_rules=512 kummer_rules=512 orbit_rules=600 second_lift_rules=240 lift_tree_rules=576 lift_tree_models=296
8b7c56b5460e74e524ffae2c128b5e1538234a2d63d56f948aca08060bf454d5  /tmp/h116_chiral_parent_child_frobenius_lift_tree
```

The source compiled under `--edition=2021 -O -D warnings`.  No target
parent-profile tuple, selected feature, candidate score or shuffle maximum
existed when this gate was written.  The first permissible scored run is from
the first pushed commit containing these exact bytes.
