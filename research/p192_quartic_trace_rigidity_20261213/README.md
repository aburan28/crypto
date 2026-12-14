# P-192 quartic trace rigidity

[Report](REPORT.md) · [Typeset report](REPORT.pdf) · [Protocol](PROTOCOL.md) · [Integer certificate](evidence/signed.txt)

The published product cycles have a component-by-component cancellation
certificate. A pair of smooth cubics on the control quartic shows why
the same conclusion needs hypotheses. These local checks concern
published mathematical fixtures and exact polynomial identities.
[DERIVED-UNCERTIFIED] [SCRATCH-UNCERTIFIED] [pcc:unverified]

## Reproduce

Start at the repository root in a full checkout with Bash, GNU coreutils,
GNU time, sed, gzip, tar, Rust, C++17, GMP, OpenSSL headers and Node.
See [versions](evidence/environment.txt). No RNG or external service is
used during the checks. The history must include these exact commits.

| Source | Revision |
|---|---|
| [#7702](https://github.com/isogeny-labs/crypto/pull/7702) | `9f6534992b6ac61c4855916848c33c189d390259` |
| [#8056](https://github.com/isogeny-labs/crypto/pull/8056) | `7ab753a30fd330b4305d16c89b462ced71896adc` |
| Prior inputs consumed by #8056 | `b60f6d4fe49d709f153460eda03435d6127140da` |
| Predictions before checks | `871bbb101804a55ba6650f494674daad9fa171ca` |
| Clean core | `8cd7d56ac4dd22ae8845d2ace34d72b5624e8562` |
| Clean signed replay after identity correction | `30538bdcf54046055b550bb5048de66d9ea86aa6` |
| Smooth-pair supplement and Lean | `d65e1badad08153ffe32ddd7de1028ccde87254d` |

Fetch the pull ref if the second revision is absent. Check its exact
hash if the branch has changed. The verifier reads that revision directly.

```bash
git fetch origin refs/pull/8056/head
study=research/p192_quartic_trace_rigidity_20261213
out=$(mktemp -d)
export GNU_TIME=${GNU_TIME:-/usr/bin/time}
"$GNU_TIME" -v -o "$out/compile.cost" rustc --edition 2021 -D warnings "$study/verify.rs" -o "$out/verify"
"$GNU_TIME" -v -o "$out/all.cost" "$out/verify" all "$out/all"
cmp "$out/all/signed.txt" "$study/evidence/signed.txt"
sha256sum -c "$study/inputs.sha256"
(cd "$study" && sha256sum -c MANIFEST.sha256)
```

Use a fresh output directory per invocation. The `core` mode verifies
the immutable historical rows, replays kernel membership and heights,
generates the vertical principal divisors, checks them in the quartic
Jacobian and over P-192, then verifies the composition and specialization.
The `cycles` mode reconstructs the frozen archived rows and verifies the
integer certificate. For a fast replay supply a third argument to
`cycles` or `all`, the absolute directory containing the five previously
generated files `first.json` and `verified-{0,256,512,768}.jsonl`.
The archived script checks [nine input hashes](evidence/cycle-inputs.sha256)
and [three output hashes](evidence/expected.sha256) either way. No
closed P-192 schedule was extended. The captured initial replay used
no cache, the clean replay reused the checked files.

## Inspect the evidence

* [signed.cpp](signed.cpp) extends the archived native typed JSON reader
  with GMP rational elimination and OpenSSL point addition. It reads the
  complete, hash-bound #8056 directory and never imports its rank code.
  The verified integer basis uses the first occurrence of each unordered
  product, in published panel order. In [signed.txt](evidence/signed.txt)
  each entry is an index followed by its signed coefficient. The four
  pivot lists follow the four input layers. The edge rows are indexed
  from zero. Each kernel row uses those edge indices. Multiplying it by
  the edge list gives the zero vector over the integers. This certificate
  is sufficient to check cancellation for every additive image of the
  components. [Pooled summary](evidence/pooled.json).
* The [full composition](evidence/composition.json), [reference](evidence/reference.json),
  [transfer panel](evidence/transfer.json), [KM stages](evidence/km-stages.json)
  and [separate checks](evidence/transfer-check.json) are raw outputs.
  Fresh kernel, degree and height JSON files match the committed
  [kernel](../nist_cover_three_tests_20261116/evidence/actual-kernel-v1/result.json),
  [polarization](../nist_cover_three_tests_20261116/evidence/degree-polarization-v1/result.json)
  and [height](../nist_cover_three_tests_20261116/evidence/height-rank-v1/result.json)
  files byte for byte. The large intermediate files regenerate locally.
  [Recorded hashes](evidence/outputs.sha256) cover original files including
  volatile clocks. Compare mathematical fields across hosts. The three
  Rust test transcripts in Git omit the harness's final empty line.
  No store upload is claimed.
* [Original tests](evidence/identities.txt) precede the extra smooth pair.
  The [final test output](evidence/extra.txt) contains the graphs, divisors,
  signs, private factors and all three fields. `h` and `y` are polynomials
  in ascending coefficient order, specifying the ideal $(h(x),y-f(x))$.
  The finite coefficient order is $1,-1,i,-i$. The coefficient at infinity
  is fixed by degree. [The test source](identities.rs) also checks exact
  classes via jet matrices without using the congruence criterion to
  decide principality.

### Cost and failure log

[Attempts](evidence/attempts.txt), [clean core](evidence/core-cost.txt)
and [clean cycles](evidence/cycles-cost.txt) use GNU time columns
`stage wall_s user_s system_s max_rss_KiB exit`. A signal line overrides
the trailing exit field. The two clean runs used detached sparse worktrees
with exactly the relevant source trees. Their wrappers include input
validation and builds. The clean setup subtotal adds the two checkouts,
sparse setup, timed worktree creation and compilation of the verifier.
Standalone attempts, primary generation, cached validation, tests and CI
have different scopes. Only the timed stages in the report enter its
totals. There is no throughput or scaling estimate.

* Two root-wide archive preparations stalled during partial-clone fetches
  and were stopped. The replay uses the small #8056 subtree directly.
* Supplying the generic parent study to the kernel checker failed the
  target pool equation. Extraction of the pinned kernel-3 archive
  fixed the model mismatch. All final runs use that archive.
* [The first uniqueness check](evidence/private-failure.txt) failed at
  support 11 in characteristic 13. Commit
  `0a76892705810afd2bd80f59c70934138c737805` retains that assertion.
  The final check retains the three overlaps and verifies the second layer.
* The first native signed replay exited on the zero anchor. The corrected
  code verifies its identity, index and sign. Neither input was changed.
* The repository checkpoint upload service was unavailable. Work stayed
  within frozen replays and explicit mathematical correctness tests.
  No new sampling job ran. No external operator has replicated this audit.

## Proof map

[Trace.lean](Trace.lean) uses only Lean core and Std v4.35.0, commit
`eb6cafb7290e8bd5f2937522d8d804f58f02bafc`. The shared gate reference
is `aburan28/crypto-lean@74f8e91395ec7dddc457f858b7aca9b34fe1a7a4`.
Run the repository's pinned gate from the root on the tracked file.

```bash
bash tools/lean/proof-gate.sh --out "$out/lean" "$study/Trace.lean"
```

The [build](evidence/build.log) and [audit](evidence/audit.log) record
the axioms. The standalone lean4checker executable was unavailable.

| Result | Declaration in QuarticTrace | Scope |
|---|---|---|
| Zero tail | vanish | arbitrary integer-weighted list |
| Component criterion | private_trace, fixed_trace | any list admitting successive unit witnesses, all residual sums zero |
| Signed branch image | branch_image | four integer coefficients given the deck congruences |
| Composite algebra | composite | given additive pushforward, projection and polarization identities |
| Gonality, deck character, explicit geometry, determinant and Rosati arguments | written in REPORT.md | open formalization of curve and Jacobian constructions and their link to retained coordinates |

See [Milne, Abelian Varieties](https://www.jmilne.org/math/CourseNotes/AV.pdf)
for the Jacobian and polarization background and the [model proof](../nist_cover_three_tests_20261116/POLARIZED_QUOTIENT.md)
for the particular conventions. The unsigned draft [assessment](assessment.json)
keeps subgroup preservation separate from computational performance.

## Render the report

From this directory with Graphviz, Pandoc and XeLaTeX installed, run

```bash
dot -Tsvg trace.dot -o trace.svg
dot -Tpdf trace.dot -o trace.pdf
sed 's/(trace.svg)/(trace.pdf)/' REPORT.md | pandoc --from=markdown+tex_math_dollars --pdf-engine=xelatex -V geometry:margin=19mm -V papersize:a4 -V fontsize=11pt -V linestretch=1.06 -V colorlinks=true -V urlcolor=teal -V mainfont="Latin Modern Roman" -V monofont="Latin Modern Mono" -o REPORT.pdf
```
