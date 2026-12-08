# Quartic codomain order check at p = 53 to 97: validation report

Role: validator agent (report text relayed and written to disk by the producer session). Date 2026-12-05. Branch `claude/g3-nc-u-quartic-1796498611250`, PR #6952. Every number is `[pcc:unverified]`: one session, one implementation of the builder, no second reader. Public toy parameters only (the 1000 census curves, 53 <= p <= 97). Location note: this crate sits at the repository root (`validation/quartic-codomain/`), not under the study directory, because its scripts, source hashes and run provenance reference that path; the study README points here.

## 1. Disposition

**validated, for the sampled kernels, for the codomain Jacobian's characteristic polynomial only.** For 600 census kernels (30 per prime per label, ten primes, 517 distinct curves) the plane quartic X over F_p built by this crate has `P_X = P_J` on 300 of 300 kernels with census label jac (+1) and `P_X = P_J(-T)` on 300 of 300 kernels with label twist (-1). Mismatches 0, build failures 0, gate failures 0, uninformative kernels (`P_J = P_J(-T)`) 0. The rerun is byte-identical on 13 of 13 files. `[pcc:unverified]`

Scope limit kept: codomain order only. No isogeny was evaluated on any point or divisor; the crate has no map from J(C) to Jac(X); nothing was transferred. The lab's builder (theta-null values from the branch points, Riemann's quartic, Galois descent) needed no such step.

## 2. Result

| p | p mod 4 | jac n | jac pass | twist n | twist pass | mismatch |
|--:|--:|--:|--:|--:|--:|--:|
| 53 | 1 | 30 | 30 | 30 | 30 | 0 |
| 59 | 3 | 30 | 30 | 30 | 30 | 0 |
| 61 | 1 | 30 | 30 | 30 | 30 | 0 |
| 67 | 3 | 30 | 30 | 30 | 30 | 0 |
| 71 | 3 | 30 | 30 | 30 | 30 | 0 |
| 73 | 1 | 30 | 30 | 30 | 30 | 0 |
| 79 | 3 | 30 | 30 | 30 | 30 | 0 |
| 83 | 3 | 30 | 30 | 30 | 30 | 0 |
| 89 | 1 | 30 | 30 | 30 | 30 | 0 |
| 97 | 1 | 30 | 30 | 30 | 30 | 0 |
| all | | 300 | 300 | 300 | 300 | 0 |

The census holds 977 jac, 996 twist and 27 degenerate kernels; the sample is 300 of 977, 300 of 996 and none of the 27. At the five primes with p = 3 mod 4 the label carries the factor chi_p(-1) = -1, and all 300 sampled labels there agree with the point count (150 of 150 and 150 of 150). With zero mismatches the exact two-sided 95% upper bound on a per-kernel label error rate is 0.0061 over 600 kernels (kernels of one curve are not independent, so the bound is indicative). `#Jac(X)(F_p) = P_X(1)` equals the label's prediction on 600 of 600 kernels. `[pcc:unverified]`

## 3. Controls

Self-tests: 68 passed, 0 failed. Known-answer arm at p = 47: 39 of 39 recorded builds reproduced, 311 of 311 recorded quartics (p = 17 to 47) give the recorded N and `P_X`. Swap labels: 0 of 600 informative kernels pass under the opposite label. Perturbed quartic: 0 of 600 reproduce `P_J` or `P_J(-T)`. Every kernel is also rebuilt with fresh random streams, the second sigma and `t' = t + 1` (or `t + 2`): same N1, N2, N3 on 600 of 600. An independent Python/numpy checker (no shared code) recomputes `P_J`, N1, N2 and the classification from raw counts with 0 findings; its mutation test shows it catches a changed coefficient, a flipped label and a changed N3. Byte-identical rerun: 13 of 13. Binary sha256 `33b9a08d176e25d7a5d14b9440b98fceb28d689542a23a1bb155455b48e24fb1`; design frozen in `536f07d73f` before the run. `[pcc:unverified]`

## 4. Shared-specification caveat and what was not checked

Common-mode with the lab and the census: the theta product table, Jacobi derivative table, Riemann relation table, kernel S = 001000, the sigma relabelling, the even model, the stable-key order defining kernel index L, and Riemann's quartic. A mistake in any of these that still gives an F_p quartic with `P_X` in {`P_J`, `P_J(-T)`} would not be seen. Independent here: the Rust code and the measured outcome (a point count that never reads the label).

Not checked: smoothness of each quartic over the algebraic closure; that Jac(X) is the quotient by the intended kernel and not another isogenous variety (red-team R11; `P_X = P_J` is necessary, not sufficient); N3 by a second implementation; the 1400 unsampled kernels and the 27 degenerate kernels; curves outside the irreducible-septic prime-order population; primes above 97; anything about the map on points. `[pcc:unverified]`

## 5. Relation to the red-team findings

R4: an explicit-quartic detector now exists for 53 <= p <= 97 on a 30 percent sample, and the labels pass it on 600 of 600. R5: the `kappa_p = chi_p(-1)` convention is supported at the five sampled p = 3 mod 4 primes (the opposite convention would fail on all 300 there); nothing derives it and nothing is said above p = 97. R7: this tests a consequence of the labels, not the `val` values (that is `validation/sl-replay/`). R11 unchanged. `[pcc:unverified]`

## 6. Disclosures

The sample was extended from the three primary primes to all ten census primes in the design written before the run. `Cargo.lock` was committed 12 seconds after the design commit because the repository ignore rule drops it; no source changed. Pre-freeze runs touched no census kernel at p >= 53. No resume checkpoint or benchmark record was made (validation computation, no timing claim). Large files are not committed; the largest committed result file is 43,716 bytes.
