# H123 source qualification

The coordinate-only Hasse-jet producer, independently structured verifier,
semantic mutator and conditional Lean parity theorem are frozen by
`SOURCE_MANIFEST.json`. This qualification generated no scalar-labelled H123
panel outcome. [pcc:unverified]

The Rust programs were formatted and compiled with Rust 1.100.0, edition 2021,
`-O -D warnings`. Their synthetic self-tests passed. The producer checks its
exact bivariate coefficient vector against direct univariate evaluation on its
synthetic curve; the verifier independently repeats that algebra with signed
field arithmetic and reversed loop nesting; the mutator supplies seven
rebound semantic corruptions.

`H123HasseJets.lean` is registered in the existing H116--H123 Mathlib project
at Lean 4.34.1 / Mathlib revision
`d13f23b723b8a846827a245b89c10fc7d3f11612`. Kernel checking reports only
`propext`, `Classical.choice` and `Quot.sound` for all five printed theorem
dependencies. There is no `sorry`, `admit` or user axiom.

The IsoLab command contract self-test passed with two synthetic producer
executions, two verifier executions, byte-equality checks, all seven mutation
refusals and recursive artifact hashing. The post-merge dispatch is frozen to
one ordinary EKS Spot command job with 2 vCPU, 4 GiB, 1,800 seconds, no retry
and a USD 2 attempt ceiling. The trusted workflow performs publication,
budget and live-pool admission, digest-pinned image construction, S3 payload
verification and off-pod replay. A failed build, admission, launch, transfer,
pod or verification remains a failed custody attempt and is not data.

## Reproduction commands

```sh
rustfmt --check research/h123_hasse_gauss_manin_20261213/h123_hasse_jets{,_verify,_mutate}.rs
rustc --edition=2021 -O -D warnings research/h123_hasse_gauss_manin_20261213/h123_hasse_jets.rs -o /tmp/h123-producer
rustc --edition=2021 -O -D warnings research/h123_hasse_gauss_manin_20261213/h123_hasse_jets_verify.rs -o /tmp/h123-verifier
rustc --edition=2021 -O -D warnings research/h123_hasse_gauss_manin_20261213/h123_hasse_jets_mutate.rs -o /tmp/h123-mutator
/tmp/h123-producer --self-test
/tmp/h123-verifier --self-test
/tmp/h123-mutator --self-test
taskq/deploy/eks-karpenter/h123-hasse-jets/test-run.sh
(cd research/h116_truncated_fiber_traces_20261118/lean && lake env lean H123HasseJets.lean)
```

Do not replace the self-test inputs in these commands with the frozen panel
before the source commit is merged and the registered custody dispatch begins.
