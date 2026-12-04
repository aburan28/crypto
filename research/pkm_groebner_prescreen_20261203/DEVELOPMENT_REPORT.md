# Exact `m=2` PKM prescreen — development result

**Study:** `pkm-groebner-prescreen-20261203-v1`  
**Source:** `c73413262eda09319be37c0eb3ade233f0848a5d`  
**Run:** [GitHub Actions 47032483190](https://github.com/isogeny-labs/crypto/actions/runs/47032483190)  
**Status:** development passed; the frozen confirmation panel is admitted.

The exact scan rejected 113 of 129 targets in each candidate arm. It therefore
reduced actual F4 calls from 129 to 16 per arm without changing the 16 retained
relations, matrix rank, recovered scalar 2261, or ordinary positive-system
solving degree 5.

| Counted metric | Reference | Candidate | Candidate/reference | Reduction |
|---|---:|---:|---:|---:|
| F4 multiply-adds | 1,025,272,458 | 131,327,584 | 0.128090 | 7.80698× |
| Complete `total_gae` | 65,130,972.605 | 11,636,946.607 | 0.178670 | 5.59691× |

Both balanced candidate arms included all prescreen wall in measured solver
GAE. The development gate required correctness plus F4 work at most half the
reference; both passed. This permits, but does not prejudge, the frozen
three-seed/two-pair confirmation panel.

The Actions log is the immutable raw-output custody channel: it contains the
source and binary hashes, `/usr/bin/time -v` output, full unrounded JSON, and
exit status 0. The retained artifact is
`pkm-prescreen-development-47032483190-1`. The structured audit extract is
[`DEVELOPMENT_RESULT.json`](DEVELOPMENT_RESULT.json).

The observed 5.16-second process wall is diagnostic only. No wall-speed claim
is made because the frozen isolation, five-round interleaving, and A/A control
were not run. This result is also not a lower positive-system Gröbner solving
degree, larger-field, asymptotic, fastest-external, or rho claim.
