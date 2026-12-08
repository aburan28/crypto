# Compact Dickson residue-chain result

Date: 2026-12-08 UTC

Frozen source head used by the run: `f1a3bda5110e9a0e58c63885c46f317203ee77a8`

Outcome: **representation rejection for the registered auxiliary-state,
grevlex F4 implementation**

## Result

The compact quotient-residue representation preserved the exact B8 behavior
and made the B16 input system much smaller, but it did not make either frozen
B16 query complete. Both B16 calls crossed the unchanged 8,000,000
matrix-entry limit during F4 symbolic workspace. Under Section 5 of the
[protocol](PROTOCOL.md), this rejects this state-variable/grevlex
implementation of H-compact.

This is a finite implementation result. It does not rule out other auxiliary
chains, variable orders, Boolean encodings, SAT/XOR solvers, or hybrid
elimination. It supplies no prime-field index-calculus exponent, rank,
descent, linear-algebra, or matched-rho result.

## Registered gate outcomes

| Gate/cell | Candidate outcome | Independent reference and replay |
| --- | --- | --- |
| G0 `p8191/B8` planted | relation, complete | exact 2+3 truth matched; section and EC sum replay passed |
| G0 `p8191/B8` absent | miss, complete | exact 2+3 truth matched |
| G1 `p8191/B16` planted | censored: `matrix_entries` | exact 2+3 relation truth passed |
| G1 `p8191/B16` absent | censored: `matrix_entries` | exact 2+3 miss truth passed |
| G2 `p131071/B16` pair | not launched | previous gate incomplete |
| G3 `p131071/B32` pair | not launched | previous gate incomplete |

All four launched receipts passed the independent source digest, public
Dickson census, compact-state, direct remainder, section, distinct-column,
curve, and group-sum checks. Post-call source and binary custody was unchanged;
there were zero replay rejections.

## B16 representation comparison

The comparison below uses the same public inputs and unchanged limits. The
expanded values are immutable receipts from the parent study. Counts through
system construction are exact; F4 multiplication counts cover row reduction
only.

| Quantity | Compact planted | Expanded planted | Compact absent | Expanded absent |
| --- | ---: | ---: | ---: | ---: |
| variables | 9 | 4 | 9 | 4 |
| equations | 10 | 5 | 10 | 5 |
| input degree | 10 | 24 | 10 | 24 |
| normalized input terms | 1,480 | 8,914 | 1,478 | 8,913 |
| builder products | 3,686 | 311,023 | 3,686 | 310,047 |
| largest builder polynomial | 325 terms | 2,366 terms | 325 terms | 2,366 terms |
| F4 degree reached | 10 | 26 | 10 | 26 |
| F4 solving degree | 8 | 25 | 8 | 25 |
| maximum reported rows | 243 | 117 | 243 | 117 |
| maximum reported columns | 1,544 | 5,480 | 1,544 | 5,480 |
| partial row-reduction multiplications | 15,644,248 | 26,063,326 | 15,595,955 | 25,833,111 |
| first frozen refusal | 8,011,756 matrix entries | 254,589 symbolic monomials | 8,011,756 matrix entries | 254,094 symbolic monomials |

The compact system therefore reduced degree, term count, builder products,
and the reported row-reduction subset. It also introduced five state
variables, and F4 materialized a symbolic workspace just beyond the matrix
cap in both cells. Because the two arms stopped at different resource guards
and neither exposes complete F4 work, their partial multiplication values are
not a total-cost comparison.

## Interpretation and next lead

The observed blocker is now specific: low-degree residue assignments avoid
the expanded degree-24 input but create a nine-variable degree-10 system whose
F4 symbolic matrix reaches the frozen entry cap before a verdict. Raising that
cap or tuning the observed order would be a post-outcome parameter change, so
this lane stops here.

The next materially different lead is the user's proposed SAT/Boolean route:
encode five distinct support selectors and signs, compute the exact selected
elliptic-curve sum with a field-arithmetic circuit, and compare SAT/CDCL/XOR
work with the exact 2+3 frontier. Its first experiment should use coordinate-
only B8/B16 controls, exhaustive toy equivalence, decoded-witness replay, and
no planted indices or signs in the solver input. This result motivates that
change of representation; it does not predict that SAT will scale.

## Evidence and reproduction

- [Paired post-call manifest](evidence/native_residue_chain_20261208T0030Z/post_call_manifest.json)
- [B16 planted compact receipt](evidence/native_residue_chain_20261208T0030Z/candidate/qe4d900da4efbbcef/receipt.json)
- [B16 absent compact receipt](evidence/native_residue_chain_20261208T0030Z/candidate/q22e238b6a760bdee/receipt.json)
- [Parent expanded post-call manifest](../m61_dickson_m5_20261204/evidence/native_paired_20261204T0347Z/post_call_manifest.json)
- [Benchmark record](../../benchmarks/records/20261208T0029Z-m61-dickson-m5-residue-chain.json)
- [Solver](solver/src/main.rs) and [bounded runner/qualifier](runner/src/main.rs)

The single registered invocation was:

```text
m61-dickson-m5-residue-chain-runner \
  m61-dickson-m5-solver \
  m5-residue-chain-baseline \
  research/m61_dickson_m5_residue_chain_20261207/evidence/native_residue_chain_20261208T0030Z
```

The runner enforced one thread, a 2 GiB address-space cap, 120-second B8/B16
wall caps, immutable source/binary hashes, alternating arm order, and no
retries. The complete invocation took 5.33 seconds on a shared host; wall time
is diagnostic only. All 51 benchmark-record raw hashes and all 50 runner
pre-manifest hashes were checked against the Git artifacts. The owner waived
S3 for this continuation, so `uploaded=false` is intentional.
