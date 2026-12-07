# Split-domain summation polynomial experiment

This experimental Sage/Singular solver constructs a reduced lexicographic basis for a polynomial together with univariate squarefree membership polynomials whose roots are explicitly known. It evaluates the polynomial over the Cartesian product using modular tensor contractions, then interpolates the reduced lex basis of the resulting points. It is limited to a grid of at most 200,000 points and primes small enough for its checked signed 64-bit arithmetic. Enumeration scales with the product of domain sizes. The solver is an experimental stage, not a general F4 replacement.

The fixture file is generated from `plan.json` by `fixtures.py`. Seeds and generator hashes appear in `fixture-hashes.txt`. SageMath 10.10, Singular 4.4.1 and NumPy 2.5.5 were used. The saved local measurements are scratch evidence, not independently certified benchmark records. The old timed run includes timeouts and has an uncontrolled overlap with another process. Setup and fixture generation are excluded from timed regions. No end-to-end ECDLP inference is supported.

To reproduce from this directory with Sage available on PATH:

```sh
export OPENBLAS_NUM_THREADS=1
python fixtures.py
python test_candidates.py
python bench.py --split holdout --methods std,grid-tensor,grid-shape --repeats 3 --timeout 2 --seeds 20001 20002 20005 20006 20009 20010 20015 20016 > holdout-replay.jsonl
python summary.py holdout-replay.jsonl --baseline std
```

The benchmark exits nonzero for timeouts, errors or mismatches. The JSONL retains warmups and each individual trial. `round-2-grid.jsonl` and `holdout.jsonl` are the local comparison records. The solver assumes its first input polynomial and domains correspond exactly to the caller's intended ideal. It does not derive or validate membership constraints from arbitrary input ideals.

## Native modular arithmetic investigation

The native split-domain implementation in `src/cryptanalysis/f4_fp/split_domain`
uses a modulus below 2^32. The next experiment compares its existing u128
modular multiplication with u64 multiplication and bounded accumulation in
its tensor contractions. The bound must be checked before accumulating and
must preserve the fallback for larger fields. Compare complete reduced lex
bases and refusal behavior on matching inputs, including a prime near 2^32.

The exploratory input manifest is the frozen `plan.json` and its fixture
hashes in `fixture-hashes.txt`. Earlier local exploratory timing is
contended and is not a performance result. Any reported timing needs an
isolated, paired Rust baseline and candidate with recorded inputs and host.

The native paired runner is `examples/split_domain_matched_bench.rs`. Its
`native-benchmark/baseline.rs` is the unmodified split-domain implementation
from commit `2053d28d7827529b3d6cb12ae86d7a76d915609a` (SHA-256
`f9d1de4430c499dd5721a3cad23ee40dee8a0fc8b18f768d8f4e44bdd4bb6e43`). Both
arms use the same crate helpers, input data, solver limits and Cargo profile.
The 20 checked-in S4 instances use y²=x³+x+1 over the five primes 4099,
8191, 65519, 2147483647 and 4294967291, with domain sizes 4, 6, 8 and 11.
`native-benchmark/generate.rs` deterministically generates the inputs from
SplitMix64 seed `0x0765432100000000 + 100*field_index + width_index`; it
checks a nondegenerate planted curve sum for every case. The resulting
`fixtures.tsv` SHA-256 is
`7ddfd91f13c1402190eb772b62e186d1b56b44815b1e5e7064a06660c9662c18`.
These inputs have been used for correctness screening and are not a blind
performance holdout.

The runner verifies full basis equality before timing and after every timed
solve. It emits a SHA-256 digest of each basis and point count. Trial 0 is a
warmup; subsequent trials are paired with alternating order. Input creation,
process startup, validation and digesting lie outside the timed solver
boundary. Report their costs separately if making a cold end-to-end claim.
Use `cargo run --release --example split_domain_matched_bench -- --verify-only`
to check outputs without a timing run. For timing, build the release example
and launch it through `tools/benchrec.py run` and `tools/isolated_bench.py`
with a reserved CPU and its SMT sibling. Retain the record, every trial,
isolation evidence and any failures; the README's exploratory timings do
not satisfy that protocol.
An optional second argument supplies another fixture TSV in the same format;
its SHA-256 is printed to stderr. For example, `--verify-only path/to/file.tsv`
checks another frozen corpus without taking timings. The fixture source must
be retained and identified separately when using this option.
The frozen baseline is compiled as part of the benchmark example, while the
candidate is compiled in the library crate. This preserves both source bodies
and shared helpers, but cross-crate inlining and code placement can differ.
A release A/A check and separately built revisions are needed to quantify
that compilation-boundary effect before treating a timing as a general gain.
The runner also prints a per-case count of source-level remainder operations
in tensor contractions. These counts exclude input preparation, interpolation
and compiler effects. They describe arithmetic work and are not wall-time or
end-to-end speedup measurements.
The `--aa` argument compares two calls to the same baseline for nine paired
trials. It characterizes timing noise for that binary; it does not quantify
the separate compilation-boundary effect.

### Fresh confirmation protocol

Before the confirmation outcomes, `native-benchmark/confirmation-seeds.tsv`
was frozen with SHA-256
`b486f11c8680a88557bed38ca29cd1b55b4e4c11eae915c3eb40f943e745a75f`.
It lists the complete 20-cell panel and full SHA-256 derivations. Each seed is
an unsigned big-endian interpretation of the first eight hash bytes. The hash
input is the ASCII string, without a trailing newline,
`split-domain-s4-confirm-v1|master=8f6c2ad14b7309e5|prime=P|width=W|replicate=0|stream=fixture`,
where P and W are the decimal manifest fields. SplitMix64 uses the standard
increment and mixing constants in `generate.rs`, with one independent keyed
seed per cell. Both solver arms receive the identical generated TSV.

The Rust generator accepts this manifest as its first argument. Freeze and
hash the generated TSV before running either arm. The release binary for the
initial confirmation is SHA-256
`0823a1e66bd84e16c94551f713c16ed53d81b244028fae3fec9dd16ff073e305`.
It uses the frozen baseline and candidate in the paired runner, with one
precheck and ten calls per arm per cell. Compare complete basis outputs on
every call. For instruction counts, run Valgrind Callgrind 3.26.0 twice with
function collection toggled on the baseline and candidate basis functions,
and repeat the baseline for an A/A check. Retain the binary hash, raw outputs,
fixture hash and all errors. A mismatch or failed arm invalidates the
comparison. The outcome is the aggregate basis-call instruction count on this
specified toy panel; it is not an end-to-end ECDLP or wall-time speedup.
A claim of lower wall time additionally needs the isolated timing protocol.

The confirmation fixture generator at this protocol revision has SHA-256
`915f38dab242d1ad3bd0aad32ec9fb144298051505df271c41f15628e815a884`.
Its frozen `native-benchmark/confirmation.tsv` has SHA-256
`b2a3266f5fd866ae0a6e1452f7810c5944e882c24940ea120b0d44ddfbbb4012`.

The [confirmation run](reports/run-20261207T2207Z-callgrind-confirmation/)
retains raw profiles, full-result digests and a Rust verifier. Across 220
basis calls per arm, the baseline, candidate and baseline repeat recorded
100,754,454, 73,631,571 and 100,754,454 instructions respectively. Candidate
instructions were 26.92% lower for these fixed inputs. The compilation
boundary caveat above applies; this producer-checked result has not received
independent review or a signed replay. The host was busy, so the retained
clock fields do not support a wall-time claim. `[pcc:unverified]`

To recheck the saved run using Rust, from the repository root:

```sh
rustc --edition=2021 -O research/summation_split_groebner_20261207/reports/run-20261207T2207Z-callgrind-confirmation/verify.rs -o /tmp/summation-ir-verify
/tmp/summation-ir-verify research/summation_split_groebner_20261207/reports/run-20261207T2207Z-callgrind-confirmation research/summation_split_groebner_20261207/native-benchmark/confirmation.tsv
```
