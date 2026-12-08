# H116 GitHub artifact custody executable-mode erratum

This pre-result erratum applies only to the transport in protocol
`H116-CHIRAL-FROBENIUS-AFFINE-TORSOR-GITHUB-CUSTODY-002`.

The first manual dispatch, GitHub run `46354855265`, passed the frozen contract,
exact source build, both modulus-2 self-tests and internal build hashes.  After
the result job downloaded build artifact `15348310789` (GitHub digest
`sha256:aec107746b136ddbc2de2299e1c98ff2ef6527a3cf4b6d9921e7ad98f524c07a`),
every file hash passed.  The next command attempted the Rust producer's
modulus-2 self-test and failed with exit 126, `Permission denied`, because
GitHub Artifact transport did not retain executable mode bits.  The two
producer `--run` commands and independent verifier `--verify` command were
never reached; the replay job was skipped. [pcc:unverified]

The only repair is:

```text
after sha256sum -c build.sha256:
  chmod 0555 h116-affine-torsor independent-verifier.py
```

The result and separate replay jobs both apply this repair after validating
the downloaded bytes.  File contents and SHA-256 values do not change.  The
producer source, independent-verifier source, exact source revision, group,
observable, controls, primary statistic, decision rule, artifact retention and
claim boundary remain unchanged.

No modulus-4 result existed when this erratum was filed.  The next permissible
attempt is one manual `main` dispatch after a merged workflow contains this
exact erratum hash and the post-hash mode repair in both jobs.
