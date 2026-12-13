# `hecdlp_cosset_level4_20261210`

Native crate: Cosset–Robert level-4 Riemann (4) affine DiffAdd on
Example 4.4, then Appendix A.4 over `F_{p^6}` on named isotropic models.

Follow-up to PR #7663. `[pcc:unverified]`. Toy primes only.

```
cargo test --release --lib
cargo clippy --release --all-targets -- -D warnings
cargo run --release -- --out .
```

H-ctrl is false. H-magma is false. H-img is attempted false. The missing
step is named: AVIsogenies Magma replay of Example 4.4 `2.zP` (Magma
absent) or complete Mumford-to-level-4 theta (A.4 `Y_{l,m}`) over
`F_{p^6}`.
