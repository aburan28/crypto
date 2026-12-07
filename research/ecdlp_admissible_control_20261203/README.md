# ECDLP control with admissible finite retry parameters

This native correctness control uses y²=x³+3 over F199, group order 211 and generator(1,2), from `research/isogeny_torsion_fibers_20261012/paired_round/curves.json`. Exact enumeration checks those facts. This is a public toy instance, not an operational target.

## Results

The three-point decomposition uses B=6, twelve canonical label slots, slack 8, shifts in[0,96), and 704 draws. The strong numerical order condition 16B≤N holds. Four affine factor-base points give64 ordered triples,32 generic triples and12 nonzero covered points. Coverage is exactly 12/211, making 2(2B+8)≤(12/211)704. All 44,521 point-addition pairs agree with the validation-only cyclic index calculation. Genericity matches `ECDLP.L40.Generic`: every proper nonempty partial sum is nonidentity and its x-coordinate differs from that of the next point.

The planted collector recovered every one of 210 nonzero target scalars, using 217 rounds in total and at most 2 rounds for any target. Every retained row, inverse, projected relation and final point equation is checked. Corrupted inverse and invalid-input controls reject; a forced zero-shift singular first trial is rejected and a later trial recovers. Expected scalars are held only by the test harness; `solve` receives target coordinates.

## What this establishes

These are finite native checks of numerical premises and a complete toy collection/elimination/recovery path. They are not a Lean instantiation, a universal Python-to-Lean refinement, or an asymptotic result. The oracle exhaustively enumerates toy factor-base triples and builds a witness dictionary. Scalar tables are constructed anew inside each single-target solve. Neither substitutes for the production decomposition engine. The deterministic pseudorandom stream is not a proof of IID sampling, and the observed round counts are not a probability estimate. Diagnostic counters omit instruction, allocation, bit and serialization work; there is no matched-rho comparison or complete runtime claim.

The positive interval coverage uses x=1,...,B−1. The native source oracle uses x=0,...,B−1; x=0 has no affine points on this curve, so both bases coincide here. Ascending canonical labels select the lexicographically first big-endian x/sign witness. The production arity-schedule and asymptotic canonical-coverage hypotheses are not asserted; coverage is checked directly for this finite instance.

## Reproduce

From the repository root, copy both scripts to a fresh directory and run them there by absolute path while keeping the repository as the working directory. Each writes its JSON beside the copied script and refuses to overwrite an existing result. Only Python's standard library is required. Frozen outputs live in `evidence/`; script and source SHA-256 hashes are included in the receipts.

Next: independently replay the generic-decomposition and matrix certificates in Lean, replace the exhaustive toy oracle by the actual encoded production driver, and reconcile a complete cost ledger. The earlier F17 control and its archived outputs remain unchanged.
