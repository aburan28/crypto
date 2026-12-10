# Native pencil-discriminant harness

Dependency-free Rust 2021 implementation of the protocol in `../../PROTOCOL.md`.

## Components

- `field.rs`: validated prime fields and source-defined SplitMix64.
- `poly.rs`: exact dense polynomial arithmetic, interpolation, gcd and roots.
- `linalg.rs`: determinant, RREF, nullspace and matrix/vector operations.
- `cubic.rs`: plane cubics, partial derivatives, Jacobian and the Sylvester
  determinant resultant for three ternary quadratics.
- `net.rs`: general-position checks, net construction and point-selected pencils.
- `curve.rs`: short-Weierstrass membership and exact group arithmetic.
- `experiment.rs`: discriminant interpolation, covariance, common-frame shared
  factors, candidate relation recovery and JSON reporting.

The discriminant is the resultant of the cubic's three partial derivatives.  The
implementation uses the 6x6 Sylvester determinant divided by 512.  It detects
singular cubics exactly; no floating-point arithmetic is used.

## Commands

```sh
cargo test --release
cargo run --release -- --p 127 --seed 20261210 --max-points 32
```

See `../../RUN.md` and `../../seed-manifest.json` for the frozen experiment
contract.  Toy execution supplies no performance or cryptographic-scale claim.
