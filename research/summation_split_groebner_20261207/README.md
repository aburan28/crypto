# Split-domain summation polynomial experiment

This experimental Sage/Singular solver constructs a reduced lexicographic basis for a polynomial together with univariate squarefree membership polynomials whose roots are explicitly known. It evaluates the polynomial over the Cartesian product using modular tensor contractions, then interpolates the reduced lex basis of the resulting points. It is limited to a grid of at most 200,000 points and primes small enough for its checked signed 64-bit arithmetic. Enumeration scales with the product of domain sizes. The solver is an experimental stage, not a general F4 replacement.

The fixture file is generated from `plan.json` by `fixtures.py`. Seeds and generator hashes appear in `fixture-hashes.txt`. SageMath 10.10, Singular 4.4.1 and NumPy 2.5.5 were used. The saved local measurements are scratch evidence, not independently certified benchmark records. The old timed run includes timeouts and has an uncontrolled overlap with another process. Setup and fixture generation are excluded from timed regions. No end-to-end ECDLP inference is supported.

To reproduce from this directory with Sage available on PATH:

```sh
export OPENBLAS_NUM_THREADS=1
python fixtures.py
python test_candidates.py
python test_integration.py
python bench.py --split holdout --methods std,grid-tensor,grid-shape --repeats 3 --timeout 2 --seeds 20001 20002 20005 20006 20009 20010 20015 20016 > holdout-replay.jsonl
python summary.py holdout-replay.jsonl --baseline std
```

The benchmark exits nonzero for timeouts, errors or mismatches. The JSONL retains warmups and each individual trial. `round-2-grid.jsonl` and `holdout.jsonl` are the local comparison records. The solver assumes its first input polynomial and domains correspond exactly to the caller's intended ideal. It does not derive or validate membership constraints from arbitrary input ideals.

The existing `scripts/ic_semaev_msolve.py` experiment accepts the opt-in
`SEMAEV_GB_BACKEND=split-grid` environment variable. Set `SAGE_PYTHON` to a
Python executable with Sage installed (the default is `python` on PATH). The
backend returns the complete reduced lex basis in sparse coefficient form and
counts the grid solutions. Its reported wall time includes worker startup and
basis construction. Existing callers default to msolve.
