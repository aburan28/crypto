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

The first source preflight exposed a protocol fixture defect. The frozen curve
`y^2 = x^3 + 2x + 3` has order 32 over F31 and order 106 over F127, with
rational two-torsion in both fields. The pinned RCB program maps
`infinity + (10,0)` over F31 to the invalid all-zero projective triple. The
unit suite preserves this counterexample and separately checks the formula on
the deterministic prime-order replacement curve over F31. Experimental dry
runs remain blocked until an add-only protocol amendment replaces the
inadmissible fixtures.

Source-only checks:

```sh
cargo test --manifest-path research/prime31_rcb_selector_sat_20261208/native/Cargo.toml --locked
cargo run --manifest-path research/prime31_rcb_selector_sat_20261208/native/Cargo.toml --locked -- verify-pins
```

`dry-run-native` and `full-native-controls` intentionally fail at the frozen
fixture preflight in this checkpoint. No command in this crate launches a
candidate solver.
