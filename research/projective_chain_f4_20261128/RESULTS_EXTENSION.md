# Post-panel projective F4 degree and rank extension

Producer result, 2026-11-29. This was selected after the degree-5 panel and is
not an independent holdout. [pcc:unverified]

The extension ran from source `36575e555c28f2eefe2c0a754681bb98e4f2fa17`;
binary hashes and the original panel checksum are in
`evidence/extension-20261129-v1/manifest.tsv`. All 64 processes exited 0.
The raw `SHA256SUMS` verified, and a complete rerun in
`evidence/extension-20261129-replay/` reproduced the 64 case outputs after
removing timing/RSS fields: zero non-timing mismatches; flow and rank JSON
were byte-identical. The replay's own hashes verified.

| Degree screen, `p=769,m=4` | `t=2` | `t=3` |
|---|---:|---:|
| Attempts | 16 | 16 |
| Uncensored F4 calls | 14 | 0 |
| Solver-censored calls | 2 | 16 |
| Group-law mismatches | 0 | 0 |

At `t=2`, both arms refuted the fixed negative target at degree 6 without
grid work. The positive cancellation target needed degree 8 for an uncensored
F4 call; positive extraction still used separately charged grid work. Degrees
10 and 12 repeated the degree-8 solver-operation counts. On the paired
degree-8 cancellation case, projective F4 took 74,596,480 elimination
multiply-adds and 48,733 extraction-grid field multiplications; affine chain
took 62,461,246 and 25,042 respectively. On the negative target the F4 counts
were 49,120,618 projective versus 48,366,964 affine. This small panel shows no
projective solver-work advantage. The observed maxima do not bound wider
parameters or censored cases.

The rank extension added 32 fresh `p=769,t=3,m=4` known-scalar targets. Fourteen
of those had verified relations. Across all 64 rank targets, the separate
group-law/row replay verified 27 relations, 5 independent rows over the 5 base
columns, and 22 dependent rows. The first 32 targets remained at rank 4/5.
Every new rank attempt was F4-censored and relied on the oracle's fallback,
so full base-column rank here does not establish sufficient F4-generated
relations or a subpolynomial point-decomposition cost.

The original cold boundary still applies: each target and arm had its own
process, factor base and prepared system, with one CPU, 4 GiB address-space
limit and 30-second deadline. Timings are local diagnostics. The data do not
identify a smoother auxiliary curve map, prove an asymptotic cost, or complete
the intended no-preprocessing PDP result. The `t=3` F4 censoring reason needs
a narrower diagnostic of the solver's bound flags before changing another
limit.
