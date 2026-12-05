# Native contract validation receipt

Status: producer-side contract validation only; no experiment was launched and
no performance observation was made `[pcc:unverified]`.

## Commands and outcomes

```text
cargo test --manifest-path research/ghs_frontier_3_7_20261119/ws5_matched_ghs/Cargo.toml
3 passed; 0 failed

cargo run --quiet --manifest-path research/ghs_frontier_3_7_20261119/ws5_matched_ghs/Cargo.toml --bin ghs-m3-validate -- selftest
GHS M3 native validator self-test PASS

cargo run --quiet --manifest-path research/ghs_frontier_3_7_20261119/ws5_matched_ghs/Cargo.toml --bin ghs-m3-validate -- protocol protocol.json request_templates.json
{"calibrations":33,"diagnostic_runs":27,"grid_sizes":11,"launch_ready":false,"primary_runs":141,"status":"contract_valid"}

cargo run --quiet --manifest-path research/ghs_frontier_3_7_20261119/ws5_matched_ghs/Cargo.toml --bin ghs-m3-validate -- contract protocol.json measurement_contract.json ../../..
{"calibration_cells":"33","launch_ready":"false","method_id":"rho.ghs_plane_strong_v2","source_files":"11"}

cargo run --quiet --manifest-path research/ghs_frontier_3_7_20261119/ws5_matched_ghs/Cargo.toml --bin ghs-m3-validate -- preflight measurement_contract.json operator_preflight.template.json
exit 2: refused because operator/source/binary/runner/image/time receipts are absent

cargo run --quiet --manifest-path research/ghs_frontier_3_7_20261119/ws5_matched_ghs/Cargo.toml --bin ghs-m3-analyze -- selftest
GHS M3 native analysis self-test PASS
```

The native tamper matrix rejected changes to the first grid q, the composed
primary arm, the USD 5 ceiling, and the unbound request template's
`launch_ready` flag. It also rejects changing the absent runner to present or
claiming that the command bridge can earn L2 without a prospective protocol
change. The measurement-contract validator additionally verified every byte of
the 11-file producer closure. The result validator requires positive raw
kernel medians, exact ratios, 600 triples, kernel/receipt hashes, and the same
calibration binding for IC and rho. The analyzer refused `protocol.json` as an
analysis input with exit 2 and wrote no output.

## Source hashes at validation

```text
44edc2c54627130d57bac89baa28ed50f99e732e37512d78e62f9ee68338d8ce  protocol.json
e639258139f278f98903890e3e731cceda52370603e292be7f77f205f8108592  request_templates.json
5a53130b70ab17ce00e27714446cde8ebd787665feb89b785d24f9b95f6eed81  measurement_contract.json
f28d7e780262181100a064beb7cd72b55df811be15e5861b3d1dcdb5e63eb3ad  operator_preflight.template.json
fe71f1ebc61ef4bb32a7e20515cab6b16f1e7348d871f9afe1a387cc602a9429  src/lib.rs
35cd4c7282116a9f4046bc0a2651f39e535a86d27a483bf48a19bc3abdb38c76  src/bin/validate.rs
fc3e6d03a6cf886b315329249b092c4813e72a56c366ec3ac575aff23abc3bd7  src/bin/analyze.rs
61eda62e45db6dc6c772e3cbe374123462da5aba0d0e8296bed0a197b56efacb  ../../../src/cryptanalysis/ecbench/measurement.rs
0d125e9cbd8dad2f84b4aa5112619391c5385ba482fc45dba18032364f609417  ../../../src/cryptanalysis/ecbench/runner.rs
```

These hashes identify this uncommitted validation pass. The parent integration
must rerun the checks and regenerate the hashes after any edit or source-bound
commit. They are not image, binary, execution, replay, or independent-validation
receipts.

## Remaining gates

- An executable split runner that emits all required cold and online phase
  fields; the V2 record and its exact source closure are now bound.
- Final source revision, binary, runner image, protocol, and request bindings.
- Live budget, checkpoint, all-tenant pool, quota, and Git-custody admission.
- The four split executions and sealed historical archive readback.
- Complete result-manifest acceptance, independent raw-record recomputation,
  replay, PCC standing, and publication regeneration.

