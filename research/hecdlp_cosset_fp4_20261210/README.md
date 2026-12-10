# `hecdlp_cosset_fp4_20261210`

Native crate: Thomae fourth roots in `F_{p^4}` of Cosset–Robert
Example 4.4 Rosenhain models that were not quadratic residues in
`F_{p²}`, then Appendix A.4 over `F_{p^6}` on named isotropic models.

Follow-up to PR #7669. `[pcc:unverified]`. Toy primes only.

```
cargo test --release --lib
cargo clippy --release --all-targets -- -D warnings
cargo run --release -- --out .
```

H-ylm holds. H-fp4 holds (`n_fp4=128`, `n_need_fp8=0`). H-rosenhain
holds (`n_rosenhain=92160`). H-thomae is false (`n_null_hits=0`).
H-ctrl is false. H-magma is false. H-img is attempted false. The
missing step is named: Thomae `F_{p^4}` Rosenhain inverse holds; no
16-tuple squares match `fundamental_squares` of the published null;
or an AVIsogenies Magma replay of Example 4.4 `2.zP`.
