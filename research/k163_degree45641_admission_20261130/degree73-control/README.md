# Independent degree-73 forward/dual control

This standalone crate is the small positive/negative control for the K-163
degree-45,641 admission lane. It does not link the repository's field, point,
division-polynomial, or Vélu implementation.

It reads the public archived GF(2^37) degree-73 forward kernel and then:

1. rebuilds `psi_73` with a disjoint `u64` binary-field backend;
2. derives the normalized dual kernel from the resultant of the complementary
   torsion factor and the forward x-map fibre;
3. checks the monic degree-36 dual divides the endpoint `psi_73` and returns
   the endpoint to `b = 1`;
4. checks both signed compositions equal multiplication by 73 on eight
   deterministic prime-subgroup points;
5. checks seven adjacent homomorphism pairs and a known scalar; and
6. rejects all eight forward images on the mutated wrong-`b=1` endpoint.

Run from the repository root:

```text
cargo run --release --locked --manifest-path research/k163_degree45641_admission_20261130/degree73-control/Cargo.toml
```

The frozen output is
`evidence/degree73-independent-forward-dual.json`. The SHA-256 commitment is
over the canonical JSON array of low-to-high, fixed-width hexadecimal dual
kernel coefficients.

This is a control result at GF(2^37), not an independent replay of the K-163
degree-45,641 construction and not evidence that either endpoint has an ECDLP
advantage. [pcc:unverified]
