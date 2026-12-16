# `hecdlp_cosset_thomae_20261210`

Native crate: Thomae fourth-root theta constants of a Rosenhain model
of Cosset–Robert Example 4.4, then Appendix A.4 over `F_{p^6}` on
named isotropic models.

Follow-up to PR #7666. `[pcc:unverified]`. Toy primes only.

```
cargo test --release --lib
cargo clippy --release --all-targets -- -D warnings
cargo run --release -- --out .
```

H-ylm holds. H-rosenhain holds (`n_rosenhain=59392`). H-thomae is
false (`n_null_hits=0`). H-ctrl is false. H-magma is false. H-img is
attempted false. The missing step is named: Thomae Rosenhain inverse
holds; no 16-tuple squares match `fundamental_squares` of the
published null (`n_need_fp4=128` named, not implemented); or an
AVIsogenies Magma replay of Example 4.4 `2.zP`.
