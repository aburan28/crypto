# Prime31 pair-incremental CryptoMiniSat B2 control

This control uses the exact target-parametric formula, target panel, four arms,
180-second query cap, 100-million-conflict request, one thread, independent B2
truth enumeration, and 8-GiB address-space cap frozen in the pair-incremental
protocol. It does not reopen the rejected native arm or any size above B2.

The launcher requires its source commit to equal local `HEAD` and upstream,
requires a clean candidate/verifier/protocol, and checks the frozen
CryptoMiniSat runner SHA-256 from
`toolchain/pair-cms-build-receipt-20261130.json`. It invokes the checkpoint gate
and records the expected no-upload result under the user's explicit
Git-only/no-S3 instruction.

```bash
commit=$(git rev-parse HEAD)
research/prime31_shared_coefficient_membership_20261118/run-kummer-pair-cms-b2-v1.sh "$commit"
```

No same-row retry, seed change, option tuning, target replacement, or cap raise
is admitted. A planted `unknown` stops that arm. Preserve raw reports,
verification files, and GNU Time records under
`results/kummer-pair-incremental-git-only-20261130/b2-cms/`.
