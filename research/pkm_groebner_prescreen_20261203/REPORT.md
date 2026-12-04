# Exact `m=2` PKM prescreen — confirmed result

**Study:** `pkm-groebner-prescreen-20261203-v1`  
**Source:** `4d88dc11e936294bee5605b636c4989b243a53e0`  
**Confirmation:** [GitHub Actions 47040307996](https://github.com/isogeny-labs/crypto/actions/runs/47040307996)  
**Status:** frozen confirmation passed; drastic complete-pipeline qualifier met.

## Result

The exact quadratic scan rejected 1,320 of 1,488 candidate queries before F4.
Across the three frozen 13-bit degree-32 fixtures and two balanced pairs per
fixture, the candidate retained identical verified recovery while reducing
complete counted GAE to 0.161866× the reference, a **6.17795× speedup**. Actual
F4 multiply-adds fell to 0.116721×, an **8.56742× reduction**.

| Seed | F4 candidate/reference | Complete GAE candidate/reference | Complete speedup |
|---:|---:|---:|---:|
| 20261185 | 0.128090 | 0.171252 | 5.83935× |
| 20261221 | 0.190214 | 0.256393 | 3.90026× |
| 20261276 | 0.081539 | 0.117763 | 8.49161× |
| **Combined** | **0.116721** | **0.161866** | **6.17795×** |

Every fixture remained below the frozen 0.5 complete-GAE ceiling, and the
combined ratio remained below the 0.25 drastic threshold. Actual F4 calls fell
from 1,488 to 168 and F4 multiply-adds from 5,912,699,644 to 690,137,960.

All twelve candidate arms recovered and verified scalar 2261. Reference and
candidate arms matched target count, relation count, matrix rows and rank.
They retained 18 factor-base abscissae, 10 variables, 11 equations, degree
vector `[4,2,2,2,2,2,2,2,2,2,2]`, and ordinary positive-system solving degree
5. Complete GAE includes factor-base construction, oracle setup, every exact
prescreen, all failed targets, F4, matrix work, recovery, and verification.

## Scope and custody

This qualifies a drastic complete-pipeline improvement for the selected
13-bit, degree-32, exact `m=2` negative-target filter. It does not lower the
positive systems' solving degree, establish a larger-field or asymptotic
result, compare against the fastest external solver, or establish a rho
crossover. The process wall observations are diagnostic only because the
separate isolation/interleaving/A-A wall protocol was not run.

The immutable Actions log contains the source revision, Cargo and executable
hashes, full raw JSON for every seed, `/usr/bin/time -v` output, aggregate, and
exit statuses. Artifact `pkm-prescreen-confirmation-47040307996-1` has SHA-256
`fe47e8d102fdd7d1cc7d92615a502ff8f8c045b981fa441216346d6b25535958`.
The machine-readable audit extract is
[`CONFIRMATION_RESULT.json`](CONFIRMATION_RESULT.json). The censored first
attempt is retained separately in
[`CONFIRMATION_ATTEMPT_1.json`](CONFIRMATION_ATTEMPT_1.json).
