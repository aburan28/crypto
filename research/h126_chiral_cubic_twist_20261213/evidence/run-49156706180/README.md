# H126 AWS-role custody failure: run 49156706180

GitHub Actions run `49156706180` selected frozen scientific source
`51e5cdf742fd88cd1586bc17f959414864bc8e25`; its workflow revision was
`08b75d9df8121b96180209133489cc80839f87e6`. `[pcc:unverified]`

The static build job succeeded and retained artifact `16694325653`, ZIP
SHA-256 `c8ee9fb077709f2e1f709db2ea63755af1bc04b674c5d4902e3771a5b60b7b06`.
The experiment job accepted the exact signed OIDC claims, then the configured
AWS action returned `Not authorized to perform sts:AssumeRoleWithWebIdentity`.
Evidence artifact `16694207570` has ZIP SHA-256
`ccd0def4ad3d3b8cc1b043d8ead131ae1d6e4d8176fd8cb9b0b3b5ae5fc3a494`;
its claim file has SHA-256
`98a780f119495d4bd430a902ed5bf09eb1594ec33e0bfa27c8cf277d87635513`.

No AWS credentials were obtained. No source checkpoint, budget or pool
admission, image publication, EKS request, worker, producer, verifier,
mutation, or panel observation occurred. This is a second zero-scientific-
attempt preflight failure, not a result and not an ambiguous launch. It was
not rerun.
