# `hecdlp_cosset_recon_a4_20261210`

Native crate: Appendix A.4 on a reconstructed Thomae 16-tuple of
Cosset–Robert Example 4.4, without a Dupont match to the published
level-2 null.

Follow-up to PR #7670. `[pcc:unverified]`. Toy primes only.

```
cargo test --release --lib
cargo clippy --release --all-targets -- -D warnings
cargo run --release -- --out .
```

H-ylm holds. H-fp4 holds (`n_fp4=128`, `n_need_fp8=0`). H-rosenhain
holds (`n_rosenhain=92160`). H-recon holds (`n_recon=32`). H-thomae
is false (`n_null_hits=0`). H-ctrl is false (`n_p_hits=0`,
`n_double_hits=0`). H-magma is false. H-img is attempted false. The
missing step is named: reconstructed Thomae 16-tuples handed to A.4;
none even-project to published `P` (cap 32); or an AVIsogenies Magma
replay of Example 4.4 `2.zP`.
