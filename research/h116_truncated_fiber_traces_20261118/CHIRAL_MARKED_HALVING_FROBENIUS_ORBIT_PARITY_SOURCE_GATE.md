# H116 chiral marked-halving Frobenius-orbit parity source gate

Protocol `H116-CHIRAL-MARKED-HALVING-FROBENIUS-ORBIT-PARITY-002`, ordered
source/dual halving fibers, complete Frobenius cycle types, three frozen
predicates per fiber, all 600 single/pair-xor rules, binary recursion,
inherited branch/resultant/genus-one/marked-isogeny controls, independent
degree-four permutation and character classifications, shuffle statistic,
sources and launch manifest were frozen before evaluating any orbit predicate
against a scalar label.  The preserved `-001` run was interrupted during
extension-field controls before rule construction or label scoring; `-002`
caches one deterministic nonresidue per curve without changing any observable
or rule.

```text
a1bfc89063f0df2c5bc8ce9755689750208b4b1703b65e844ab1a1f29e5b9f61  CHIRAL_MARKED_HALVING_FROBENIUS_ORBIT_PARITY_PROTOCOL.md
f9d358bd26d1de6aeacd2b916fce852825604b56a8da36f495c3426672a55344  CHIRAL_MARKED_HALVING_FROBENIUS_ORBIT_PARITY_LAUNCH.json
3d6c5130e2b09a20544d736cc265c7b700ba66967593be4612de68d18f1d107c  CHIRAL_MARKED_HALVING_FROBENIUS_ORBIT_PARITY_PERFORMANCE_PREFLIGHT.md
8682d2e7003215b9f9f43213888b64ee2f75d521639660faf7be883231d3d042  h116_chiral_branch_residual_parity.rs
e5f508ffb20586f500b0c54c8f6529a6157893a339f9dc42cdd5356c689ecdc8  h116_producer.rs
577015b44fae9828b9bddf1b2afc0403e4f44d732b3a01325f42253f0982cc82  h116_field.rs
2bafe271f1b2f6e6eb1a100f672f81e2b16bbe30b6db29ac579c0740dfe9eddf  ../../src/hash/sha256.rs
```

Pre-run build gate:

```text
h116 chiral branch residual parity selftest: pass rules=512 resultant_rules=812 trace_rules=243 invariant_rules=512 kummer_rules=512 orbit_rules=600
2513602e99cf8cd919186fea78b56cba638dbd4966e8edcc7e985c894be90173  /tmp/h116_chiral_marked_halving_frobenius_orbit_parity
```

The source compiled with pinned Rust 1.100.0 under
`--edition=2021 -O -D warnings`.  No target orbit tuple, selected predicates
or shuffle score existed when this corrected gate was written.  The first
permissible scored run is from the first pushed commit containing these exact
bytes.
