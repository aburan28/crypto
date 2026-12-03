# Interval hint decoder

This dependency-free Rust crate implements the two-dimensional shared-lattice
decoder on toy prime-field elliptic curves. It performs exact integer Gauss
reduction, separates the two hint lists before rounding, and divides the
residual coordinates between the two sides of a group match.

Run the finite controls with Rust 1.85 or newer.

```sh
cargo test
cargo run --release -- self-check
cargo run --release -- audit
cargo run --release -- solve 42 35
```

The command-line fixture is the curve `y² = x³ + 6x + 9` over F_101, with
generator `(0,3)` of order 83. `solve` receives the target coordinates.
The example target `(42,35)` has scalar 37. The library accepts validated
curves whose field modulus and prime subgroup
order fit in 32 bits. Its arithmetic uses `u128` intermediates.

The fixed test guard reads `x([34]P)` and reports a cyclic interval of length
17 starting eight positions before that value modulo 83. It receives the point
and public parameters. The exhaustive audit alone knows the scalar and scores
each hint. The fixed guard yields 82 positive results and 17 true hints among
the 83 control points.

`audit` visits every scalar for each of 42 public coordinate-guard settings
on three curves over F_101, F_509, and F_1009.
The two families use either `x([m]P)` or the integer difference
`x([m]P) - x(P)` as their center, reduced modulo the subgroup order.
The catalog includes multipliers that grow with the group order.
It prints the true count and the uniform reference `accepted × length / order`
as an exact rational number. These finite counts provide a search control.
A general-curve yield guarantee remains open.

The decoder stops at explicit query, round, and list-size budgets. Success
requires checking the recovered scalar against the target. Failure retains
the work counters. Every rejected probe and failed round contributes to the
totals. The counters record logical scalar-multiplication calls, additions,
lattice iterations, list entries, lookups, and verifications. Field operations,
elapsed time, and curve-constructor validation are separate costs.
Small subgroups that can have rank-two rational torsion use exact subgroup
enumeration during point validation. The peak table counter counts distinct
keys. The side-size budget also bounds the requested hash-table reservation.

The implementation uses two hint blocks. The manuscript's higher-dimensional
decoder remains a mathematical reduction. A proof of a sub-rho algorithm
still requires a sufficiently cheap guard with the stated yield and interval
concentration. This crate establishes finite correctness for the implemented
decoder and guard.

The sampler uses seeded SplitMix64 and rejection sampling for reproducible
finite controls. The finite results do not establish an asymptotic sampling
or performance guarantee. Retained output is in self-check.txt and
guard-audit.txt.
