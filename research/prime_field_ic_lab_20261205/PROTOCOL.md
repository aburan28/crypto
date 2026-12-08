# Protocol: prime-field index-calculus panel

Frozen 2026-12-05, before any run added to this repository. This is a
negative-results protocol: it fixes the reference, the gate, and the cost model
so that failures are comparable and not re-labelled after the fact.

## Hypothesis

On prime-order toy curves, no executable candidate implemented here has a
fitted cost exponent below Pollard rho's 0.5 across at least four sizes with
verified logarithms. The candidates are pair-table MITM, 3-sum k-sum, and [pcc:unverified]
Semaev S₃ exhaustive root search; the reference is Pollard rho on the same
generated curve.

## Frozen inputs

- Curve generator: `--gen-j0 BITS` searches `p = 7 mod 12` near `2^BITS`,
  writes `4p = A² + 3B²`, accepts only prime `N = p + 1 ± A`, then validates
  `p` prime, non-singular, `G` on curve, `[N]G = O`, `N` prime.
- Panel: 20, 22, 24, 26 bits for MITM/k-sum/Semaev; 20–44 for rho; 20–32 for
  BSGS. Each row records the generated `p`, `n`, `b`, and generator.
- Counters: group additions for the algebra; one unit per field multiplication
  in linear algebra; one declared unit per quadratic root attempt in the
  Semaev arm.
- Reference: the rho rows in `RESULTS.md`, fitted on the same generator.

## Gate

A win requires all of: [pcc:unverified]

1. fitted `alpha < 0.5` over at least four sizes;
2. every reported row verifies the known scalar (`rho_mismatch = 0`); [pcc:unverified]
3. an independent rerun reproduces the fit.

Anything else is a negative or a censored row. A solver timeout is recorded as
a wall, not as a result.

## Stop conditions

Stop when a candidate meets the gate, or when every candidate in scope has been
measured or ruled out. Novel objects outside the scope are recorded in
`SUBEXP_STATUS.md` with their own measured obstruction.

## Cost accounting

For a candidate, `work` is the sum of the declared operations in its row and
`s = work / sqrt(n)`. The fit is `log2 s = (alpha - 1/2) log2 n + c`; hence
`alpha` is the cost exponent in `n`. The rho reference uses the same `s`
normalization on the same generated curves.

## Caveats

- Counted operations, not wall time; no isolated-host claim.
- The generator produces CM `j=0` curves, not generic curves. The obstruction
  in `GL_OBSTRUCTION.md` is specific to the 20-bit curve used there.
- The 2026 hashed-base/BTN construction is outside this protocol and is
  discussed only as literature in `SUBEXP_STATUS.md`.
