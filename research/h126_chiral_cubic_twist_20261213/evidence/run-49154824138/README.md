# H126 custody preflight failure: run 49154824138

GitHub Actions run `49154824138` dispatched merged source
`52f5bfb34bf31c6ee3a54f9a173e7edca857812a` on `main` at
2026-12-13T19:41:40Z. `[pcc:unverified]`

The `build` job succeeded and retained artifact `16693093629`,
`h126-phase-build-49154824138-1`, with ZIP SHA-256
`6fd1f380f80a881e1f775b180d422fb5ea9c7f98dfe462f0bbc6cc50fee7f02a`.
The archive contains the three static binaries, source closure, protocol,
input, build record, hashes, and three passing self-test receipts.

The `experiment` job then stopped in `Record exact GitHub OIDC subject`. The
signed claims were retained as artifact `16693795589`,
`h126-phase-evidence-49154824138-1`, with ZIP SHA-256
`0e89b2178badc4de9effa44d52dea5be72d793157ebaede276beec21b9395e56`.
The claim file has SHA-256
`bfa0e9f314865a5093869f29fa9d33cc49da7452e42b11bb1e66cb3fbd14fa42`.

The preflight expected an invented subject string containing the numeric
owner and repository IDs. GitHub supplied its documented subject
`repo:isogeny-labs/crypto:ref:refs/heads/main`; the numeric IDs were separately
present and correct as `repository_owner_id=347052081` and
`repository_id=1221029056`. The amendment requires all three signed claims
without changing scientific bytes.

No AWS credential step, source checkpoint, budget or pool admission, image
publication, EKS request, worker, producer, verifier, replay, mutation, or
panel observation occurred. Therefore this is a zero-scientific-attempt
preflight failure, not the protocol's single allowed EKS Spot attempt. No
candidate or control result exists and no replacement was fitted.

The retained claim object is copied in `oidc-claims.json`. Run and artifact
metadata are frozen in `run.json`.
