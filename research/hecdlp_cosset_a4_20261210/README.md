# `hecdlp_cosset_a4_20261210`

Native crate: Cosset–Robert Appendix A.4 Van Wamelen `Y_{l,m}` from
Mumford of Example 4.4, then over `F_{p^6}` on named isotropic models.

Follow-up to PR #7664. `[pcc:unverified]`. Toy primes only.

```
cargo test --release --lib
cargo clippy --release --all-targets -- -D warnings
cargo run --release -- --out .
```

H-ylm holds. H-ctrl is false (`n_p_hits=0`). H-magma is false. H-img is
attempted false. The missing step is named: A.4 `Y_{l,m}` identities
hold; no 16-tuple even-projects to published `P` (`f_A`/Thomae
numbering), or AVIsogenies Magma replay of Example 4.4 `2.zP`.
