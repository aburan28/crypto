# Current-registry custody binding - 2026-12-12

Successor of `registry-binding-20261203`. The 2026-12-11 registry changes (the crypto mirror sync restoring the S56 record `icv1-fp56-tm132906245-e876a6ea`, lost from crypto `main` in the 2026-11-23 merge; paired with cryptanalysis#2626) changed `docs/curves/registry.json` to SHA-256 `4d05f2a381fac7f4e9a79ab2f42257410af0e4c62414498c973f9a381ab5c2f9` (33945 rows). That broke the gate's raw-data pin for this row (CI `gate`: `test_gate_passes_on_the_committed_tree`, red on this PR).

**Checker.** The checker is the 2026-12-03 checker with only the checked date and predecessor text updated. It compares the target record (`icv1-f2m53-tm56619371-dac20a85`) between the original registry (`ddaba2819f`) and the current one, exactly except for the provenance `sources` lists, and asserts the content-addressed `curve_uid` is equal. The result is PASS:

- 211 other raw pins are verified;
- exactly one binding (the registry) is revalidated;
- all scientific fields are unchanged.

**Numeric fidelity.** `check_numeric_fidelity.py` confirms every inherited scientific JSON value equals the original report under exact decimal parsing, and `test_numeric_fidelity.py` passes 7/7.

**Scope.** This is input custody only: no benchmark, scalar replay or timing measurement was executed. `previous-manifest.json` retains the exact earlier `VALIDATION.json`. All original reports and earlier binding directories remain unchanged. [pcc:unverified]

Reproduce with the original registry bytes from Git:

    git show ddaba2819f4ee96139c4145fbed905db1c1db46e:docs/curves/registry.json > ORIGINAL_REGISTRY
    cargo run --release --manifest-path benchmarks/20261029-ic-aimed-gather/registry-binding-20261212/Cargo.toml -- ORIGINAL_REGISTRY docs/curves/registry.json benchmarks/20261029-ic-aimed-gather/validator-report.json benchmarks/20261029-ic-aimed-gather benchmarks/20261029-ic-aimed-gather/registry-binding-20261212/validator-report.json benchmarks/20261029-ic-aimed-gather/registry-binding-20261212/source-equivalence.json
