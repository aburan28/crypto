# Complete-RCB selector source

This Rust crate is the solver-free implementation lane for the prospective
complete-RCB selector experiment. It imports the historical typed relation,
panel generator and unchanged baseline API, while parsing the two exact EFD
programs embedded in the repository catalogue.

Implemented in this checkpoint:

- exact program and record SHA-256 verification with byte-identical program
  re-emission;
- deterministic enumeration and hashing of all 429 leaf-order-preserving
  eight-input trees;
- one parsed instruction stream shared by native and future Boolean backends;
- native homogeneous projective evaluation and independent affine replay;
- the frozen SHA-256 child-seed derivation and SplitMix64 schedule; and
- exhaustive/sampled native control entry points that invoke no SAT solver.

The first source preflight exposed a protocol fixture defect. The original curve
`y^2 = x^3 + 2x + 3` has order 32 over F31 and order 106 over F127, with
rational two-torsion in both fields. The pinned RCB program maps
`infinity + (10,0)` over F31 to the invalid all-zero projective triple. The
unit suite preserves this counterexample as a required negative control. The
merged add-only amendment is consumed from its exact JSON and TSV artifacts:
the runner verifies both pinned artifact hashes, independently replays all 49
point-count/factorization rows, checks agreement with `protocol.json`, and then
runs the pair and topology controls on the deterministic prime-order F31/F127
replacement curves.

Source-only checks:

```sh
cargo test --manifest-path research/prime31_rcb_selector_sat_20261208/native/Cargo.toml --locked
cargo run --manifest-path research/prime31_rcb_selector_sat_20261208/native/Cargo.toml --locked -- verify-pins
cargo run --manifest-path research/prime31_rcb_selector_sat_20261208/native/Cargo.toml --locked -- dry-run-native
```

`dry-run-native` runs the exact amendment replay, exhaustive F31/F127 curve-pair
checks, exhaustive F31 B1 assignments, and bounded B2 smoke controls.
`full-native-controls` additionally runs every F31 B2 assignment and all 4,096
frozen F127 samples through all 429 topologies. No command in this crate
launches a candidate solver.

The first successful amended dry-run output and local execution receipt are
tracked under `artifacts/`; they report zero candidate-solver invocations and
no external artifact storage.

The solver-free `static-b4-sequential` command first regenerates the historical
B4 relation, CNF and XNF byte-for-byte from their pinned source, then lowers the
same relation through the sequential parsed-RCB network. Its first committed
report clears the frozen 70% size ceiling at 63.9681% of baseline variables and
64.4542% of baseline ordinary clauses. This is only the size sub-gate;
structural development/holdout checks remain pending. [pcc:unverified]
