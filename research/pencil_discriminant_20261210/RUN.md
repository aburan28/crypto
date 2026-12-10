# Running the native pencil-discriminant harness

## Build and tests

From `native/pencil-discriminant/`:

```sh
cargo test --release
```

The tests cover prime-field validation, resultant common-root controls,
singular/smooth cubic discriminants, polynomial gcd/interpolation, pencil
membership, basis covariance, curve group law and the bounded fixture.

## Frozen cases

`../seed-manifest.json` fixes the public cases before outcomes:

```sh
cargo run --release -- --p 127 --seed 20261210 --max-points 32
cargo run --release -- --p 8191 --seed 20261211 --max-points 32
```

The harness prints one JSON object per case.  It records curve identity, net
rank, discriminant degrees, covariance and malformed controls, point-spectrum
collisions, coordinate-artifact gcd pairs, common-frame shared factors, exact
relation candidates and verified relations.  Operation counters are reported
separately; no wall-clock or cross-unit ratio is inferred.

## Acceptance and stop conditions

- A control failure makes the case inconclusive.
- Shared factors count only after the represented singular cubics agree up to
  projective scale; raw gcd matches in unrelated pencil coordinates are
  coordinate artifacts.
- A relation counts only when the exact curve sum `Q+R+P=O` passes.
- A shared factor with no exact relation inverse supports the protocol's
  negative shared-factor-inverse outcome at that case's scope.
- A candidate relation without the full charged cost comparison remains a
  candidate, not a positive closure.

No production target, private key or cryptographic-scale claim is used.
