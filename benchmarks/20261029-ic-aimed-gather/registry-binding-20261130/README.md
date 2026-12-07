# Current-registry custody binding - 2026-11-30

Successor of `registry-binding-20261127`. The 2026-11-30 registry refresh (`cf9d99e8c6`, "Refresh standards registry join") changed `docs/curves/registry.json` to SHA-256 `57bb99abf09a4e7b3f4cba00eac88cbca7524123c0bc0426d98b92a396f41885` (33,873 rows). That broke the gate's raw-data pin for this row (CI `gate`: `test_gate_passes_on_the_committed_tree`).

**Checker.** The checker is the 2026-11-27 checker with only the checked date and predecessor text updated. It compares the target record (`icv1-f2m53-tm56619371-dac20a85`) between the original registry (`ddaba2819f`) and the current one, exactly except for the provenance `sources` lists, and asserts the content-addressed `curve_uid` is equal. The result is PASS:

- 211 other raw pins are verified;
- exactly one binding (the registry) is revalidated;
- the successor equals the original report once that one pin is restored.

**Numeric fidelity.** `check_numeric_fidelity.py` confirms every inherited scientific JSON value equals the original report under exact decimal parsing, and `test_numeric_fidelity.py` passes 7/7.

**Scope.** This is input custody only: no benchmark, scalar replay or timing measurement was executed. `previous-manifest.json` retains the exact earlier `VALIDATION.json`. All original reports and earlier binding directories remain unchanged. [pcc:unverified]

Reproduce with the original registry bytes from Git:

    git show ddaba2819f4ee96139c4145fbed905db1c1db46e:docs/curves/registry.json > ORIGINAL_REGISTRY
    cargo run --release --manifest-path benchmarks/20261029-ic-aimed-gather/registry-binding-20261130/Cargo.toml -- ORIGINAL_REGISTRY docs/curves/registry.json benchmarks/20261029-ic-aimed-gather/validator-report.json benchmarks/20261029-ic-aimed-gather benchmarks/20261029-ic-aimed-gather/registry-binding-20261130/validator-report.json benchmarks/20261029-ic-aimed-gather/registry-binding-20261130/source-equivalence.json
