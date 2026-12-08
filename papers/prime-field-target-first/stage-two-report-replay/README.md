# Independent stage-two integer replay

This standalone Rust program reads the retained `stage-two-audit` output.
For each 25-dimensional lattice record, it checks `transformation * input =
reduced` and computes the transformation determinant by fraction-free
Bareiss elimination with checked exact divisions. It requires determinant
`+1` or `-1`. It uses no solver-crate code. [pcc:unverified]

The parser checks the fixed fixture identities and ordered case keys,
rejects duplicate lattice records, and independently recounts the final
summary fields. Complete mode requires all 48 cases and a terminal summary.
Partial mode is an explicitly incomplete live-run diagnostic.
[pcc:unverified]

```sh
cargo test --release --locked
cargo clippy --release --all-targets --locked -- -D warnings
cargo run --release --locked -- ../rational-height-rust/stage-two.txt
# During an unfinished run only:
cargo run --release --locked -- --partial ../rational-height-rust/stage-two.txt
```

This replay validates the exported integer matrix identity, unimodularity,
case custody and summary consistency. It does not independently prove
reducedness, module membership, strict polynomial norms, resultants,
point recovery, short-vector completeness, a complete cost ledger, or an
asymptotic speedup. Those remain distinct obligations of the native
qualifier and mathematical arguments. [pcc:unverified]

[Pre-call source and executable hashes](replayer-precall.txt) pin the copied
replayer before its final complete-report qualification. Validation of an
unfinished report is labeled partial and does not replace that final call.
