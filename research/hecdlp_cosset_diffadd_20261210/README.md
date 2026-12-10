# `hecdlp_cosset_diffadd_20261210`

Native crate: Cosset–Robert Riemann (4) affine DiffAdd on Example 4.4,
then Appendix A.4 over `F_{p^6}` on named isotropic models.

Follow-up to PR #7660. `[pcc:unverified]`. Toy primes only.

```
cargo test --release --lib
cargo clippy --release --all-targets -- -D warnings
cargo run --release -- --out .
```

H-ctrl is false. H-img is attempted false. The missing step is named:
a DiffAdd whose affine output on Example 4.4 is `λ1^4(100:23:71:98)`
(the Hadamard-product form and the char-2 Riemann (4) linear system
are not that map), then Appendix A.4 over `F_{p^6}`.
