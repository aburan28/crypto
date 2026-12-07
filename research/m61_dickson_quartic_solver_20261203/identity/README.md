# Finite-field polynomial identity certificates

`issue` emits two `identity.certificate/v1` records over `F_(2^61−1)` and
`verify` replays each certificate with 64 additional checker-seed points
using the repository's checker. This is a separate point stream, not a
separate implementation. The statements are the unconditional polynomial
factorization used in the quartic specialization and the `B=16` instance
of the Dickson coefficient expansion. A one-coefficient mutation of the
second identity must be refused during issuance.

```sh
cargo run --release --locked --offline \
  --manifest-path research/m61_dickson_quartic_solver_20261203/identity/Cargo.toml \
  -- issue research/m61_dickson_quartic_solver_20261203/identity/evidence
cargo run --release --locked --offline \
  --manifest-path research/m61_dickson_quartic_solver_20261203/identity/Cargo.toml \
  -- verify research/m61_dickson_quartic_solver_20261203/identity/evidence
```

The specialization identity has ID `IDC1h6e33dca0f7ccd041`; the finite
`D16` expansion has ID `IDC1h34550abd9fd83f61`. The first has syntactic
degree at most five and the second at most 16. Both were issued at 32
derived points and replayed at 64 extra points. The saved issuer output
also records rejection of the `D16` identity with its constant increased
by one.

The records evaluate fixed polynomial statements at deterministic points;
they neither prove the general all-dyadic-`B` support bound nor certify a
four-sum solver. That bound remains supported by the written proof in the
study report. No Lean proof was produced in this environment.
