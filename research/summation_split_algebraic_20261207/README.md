# Rust split-domain algebraic replay

This producer-written checker supplements the earlier paired replay; it does
not constitute an independent review or a signed replay. It uses the same
20 public S4 inputs and the saved full-basis digests from the
[confirmation run](../summation_split_groebner_20261207/reports/run-20261207T2207Z-callgrind-confirmation/).
The inputs and outputs have already been inspected and are not a fresh
performance holdout. `[pcc:unverified]`

For each returned basis, the checker uses separately implemented Rust
polynomial arithmetic to check monicity, reducedness, every S-pair via
Buchberger's criterion, and reduction of the original polynomial and each
domain membership polynomial. It exhaustively evaluates the input over the
explicit product of the domains and checks that the reported point count
matches and every returned polynomial vanishes at every input zero. The
solver refuses non-prime fields and non-distinct domain roots. Under these
conditions the split-domain ideal is radical; the vanishing check gives one
ideal inclusion, while the input reductions give the other. The solver's
ordered full-basis digest must match the recorded digest before any of these
checks. `[pcc:unverified]`

The local replay produced [20 output rows](output.csv). A negative control
changed a non-leading coefficient in the first basis and was rejected when
the input polynomial failed to reduce to zero; its diagnostic is retained in
[mutation.log](mutation.log). The checker and the experiment were written by
the producer, and the mutation demonstrates only this one corruption case.
`[pcc:unverified]`

From the repository root, on a machine with the Rust build dependencies:

```sh
cargo build --release --example split_domain_algebraic_check
cargo test --release --example split_domain_algebraic_check
target/release/examples/split_domain_algebraic_check \
  research/summation_split_groebner_20261207/native-benchmark/confirmation.tsv \
  research/summation_split_groebner_20261207/reports/run-20261207T2207Z-callgrind-confirmation/verify.csv

# This negative control should exit nonzero.
SUMMATION_CHECK_MUTATE=1 target/release/examples/split_domain_algebraic_check \
  research/summation_split_groebner_20261207/native-benchmark/confirmation.tsv \
  research/summation_split_groebner_20261207/reports/run-20261207T2207Z-callgrind-confirmation/verify.csv
```

The recorded replay used `rustc 1.100.1` with `-C opt-level=3` and
`-C overflow-checks=yes`, linking a prebuilt production library. Source
SHA-256: `55c5691f457dc5592b2efa642ea0bb5869215a66f2a7a1befc3db1394730cbb6`.
Library SHA-256: `ad35fa4cc0a5e1bd31bf2a3759ef57cf3261c4bdbcb1a5c049b50d52c634f22a`.
Binary SHA-256: `2bf15d7618cc3113290f5fc15705cd09e3c42aaa94f6b5676f93a5d5398524d1`.
The prebuilt library's source revision was not independently pinned; matching
the original per-basis digests ties the checked outputs to the confirmation
record, not the complete library build. A clean source build and separate
review remain useful follow-ups. No timing conclusion follows from this check.
