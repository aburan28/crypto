# Native post-run design probe

This crate reproduces the input-sizing decision and the Wagner bucket
counterexample without invoking the frozen producer, verifier or census. It
is a post-run check, separate from the source-frozen scientific panel.

```sh
cargo test --offline --manifest-path research/m61_dickson_m8_census_20261204/design_probe/Cargo.toml
cargo run --release --offline --locked --manifest-path research/m61_dickson_m8_census_20261204/design_probe/Cargo.toml -- sizing
cargo run --release --offline --locked --manifest-path research/m61_dickson_m8_census_20261204/design_probe/Cargo.toml -- wagner
```

`sizing` scans all field x-values, tests the Dickson recurrence and curve
lift, and computes signed tuple counts from the generating polynomial
`∏(1+sᵢz)`. It does not enumerate relations. It returns 11/38/18 lifted
columns for `(p,B)=(131071,32)/(131071,64)/(8191,32)`, respectively,
and the four- and eight-tuple sizes in its JSON receipt.

`wagner` recomputes the two toy points and their elliptic sum, then compares
the x-coordinate low six bits. It also checks the stated M61 group-order
factorization and the subgroup scalar wrap modulo `4096²`. These are exact
counterexamples to those two bucket proposals; they are not a lower bound
against every possible implicit coordinate filter.

Each CLI receipt includes the SHA-256 of
`src/main.rs || NUL || Cargo.toml || NUL || Cargo.lock`. The binary embeds
those three source files and refuses to run if the on-disk bytes change
after compilation.
