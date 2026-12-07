# Current-registry custody binding - 2026-12-03

Successor of `registry-binding-20261130`. The 2026-12-02 registry changes (`7e7363d125` "curves: catalogue Ethereum BN254 as eip-197/alt_bn128" and `6573325296` "curves: register 34 slug-cited curves, retire 72 legacy names, align registry generators") changed `docs/curves/registry.json` to SHA-256 `d8a449f88032529bf852b24920ed105398f8eb274c1aca0b0436a45fed89abe9` (33944 rows). That broke the gate's raw-data pin for this row (CI `gate`: `test_gate_passes_on_the_committed_tree`, red on main since then).

**Checker.** The checker is the 2026-11-30 checker with only the checked date and predecessor text updated. It compares the target record (`icv1-f2m53-tm56619371-dac20a85`) between the original registry (`ddaba2819f`) and the current one, exactly except for the provenance `sources` lists, and asserts the content-addressed `curve_uid` is equal. The result is PASS:

- 211 other raw pins are verified;
- exactly one binding (the registry) is revalidated;
- all scientific fields are unchanged.

**Numeric fidelity.** `check_numeric_fidelity.py` confirms every inherited scientific JSON value equals the original report under exact decimal parsing, and `test_numeric_fidelity.py` passes 7/7.

**Scope.** This is input custody only: no benchmark, scalar replay or timing measurement was executed. `previous-manifest.json` retains the exact earlier `VALIDATION.json`. All original reports and earlier binding directories remain unchanged. [pcc:unverified]

Reproduce with the original registry bytes from Git:

    git show ddaba2819f4ee96139c4145fbed905db1c1db46e:docs/curves/registry.json > ORIGINAL_REGISTRY
    cargo run --release --manifest-path benchmarks/20261029-ic-aimed-gather/registry-binding-20261203/Cargo.toml -- ORIGINAL_REGISTRY docs/curves/registry.json benchmarks/20261029-ic-aimed-gather/validator-report.json benchmarks/20261029-ic-aimed-gather benchmarks/20261029-ic-aimed-gather/registry-binding-20261203/validator-report.json benchmarks/20261029-ic-aimed-gather/registry-binding-20261203/source-equivalence.json
