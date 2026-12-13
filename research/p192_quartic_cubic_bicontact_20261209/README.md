# P-192 cubic bicontact relation lead

This prospective successor changes the nonlinear section family from conics
to cubics while keeping the residual divisor degree at four. Double contact at
two degree-two places is matched against simple incidence at four degree-two
places: both give eight base-field constraints on ten cubic coefficients.

Run the zero-source algebra control:

```bash
build_dir=$(mktemp -d /tmp/p192-cubic-bicontact.XXXXXX)
g++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic \
  research/p192_quartic_cubic_bicontact_20261209/cubic_bicontact_control.cpp \
  -o "$build_dir/control"
"$build_dir/control" --self-test > "$build_dir/result.json"
cmp "$build_dir/result.json" \
  research/p192_quartic_cubic_bicontact_20261209/expected-control.json
```

The control enumerates a synthetic smooth-quartic place universe and validates
only the constraint/contact geometry. `PROTOCOL.md` freezes the future P-192
relation, transport, replay and cost obligations. No target input is read and
no scientific relation result is present. [pcc:unverified]

The source-qualified producer and separately implemented checker can be built
and replayed without target inputs:

```bash
out=$(mktemp -u /tmp/p192-cubic-bicontact-controls.XXXXXX)
research/p192_quartic_cubic_bicontact_20261209/build-controls.sh "$out"
```

`cubic_producer.cpp` reuses the retained Khuri--Makdisi and back-map substrate
but implements the ten-term cubic constraints, exact degree-12 elimination,
degree-four residual recovery, projective cubic singularity test and
`D_N-3H_ref` relation path. `cubic_checker.cpp` uses separate polynomial,
pair-field, sparse-elimination and OpenSSL code. Both scientific entry points
fail closed unless the census contains at least four degree-two places. These
sources still make no P-192 yield, rank or cost claim until an admitted run.
[pcc:unverified]

Given the frozen accepted construction and a separately admitted 225-fiber
census with at least four degree-two places, the complete scientific replay is:

```bash
research/p192_quartic_cubic_bicontact_20261209/run.sh \
  accepted-result.json census-result.json /absolute/new/output-directory
```

The wrapper snapshots every source and input, charges strict builds and all
three controls, independently replays the census, runs both 4,096-member arms,
reconstructs every admitted relation in the checker, verifies the four public
`B F = [6]` companion cases, repeats the producer byte-for-byte and emits both
whole-run and scientific-stage cost summaries. `ACCEPTANCE.md` distinguishes
that future scientific evidence from the retained measured conic baseline.
[pcc:unverified]

The first admitted run is now retained in `evidence/local-20261210-v1` and
summarized by `REPORT.md` and `RESULTS.json`. It found 1,757 independently
replayed bicontact relations versus 1,719 in the matched control, but zero
nullity and an empty 2-core in both arms. The measured family therefore passes
the arithmetic acceptance checks but is not useful under the frozen dependency
rule. [pcc:unverified]
