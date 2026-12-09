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
