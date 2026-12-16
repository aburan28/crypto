# Replay the existing P-224 opposite-sign controls

This is a bounded verification extension to the completed168original-model
replay, using32opposite-sign observations already recorded in the same old
study. It adds no curves up to elliptic isomorphism, fitting, point counts,
random inputs or historical labels. It is not the60000curve baseline.

`CASES.tsv` pins four candidates, their prime, original model coefficient,
its literal negative, and the old eight expected cover degrees. A negative
coefficient is intentionally passed and bound exactly by the unchanged
native packet checker; it represents p-b modulo the field. Do not replace
those predictions after a mismatch or edit the historical observations.

Rust1.85.1std-only launcher:

    rustc --edition 2021 -D warnings --test launch.rs -o tests
    ./tests
    rustc --edition 2021 -D warnings -O launch.rs -o launch
    ./launch CASES.tsv ABSOLUTE_NATIVE_DIRECTORY ABSOLUTE_NEW_OUTPUT_DIRECTORY

The native directory must contain `reconstruct` and `check` compiled from
the retained unchanged sources, with GMP/GMPXX. Their original compile
commands are in source/build-*.execution.json, and binary identities are
in NATIVE-IDENTITIES.sha256. Review/rebuild source rather than fetching
unbound binaries. The new output directory must not exist. The launcher
requires the standard taskset, timeout and prlimit utilities and records
exact argv,stdout,stderr,status and per-process resource receipts. It stops
on the first failing/mismatching/timeout case and supplies no automatic retry.

The first launcher build had a mismatched closing delimiter; source/log/exit
are retained under build001. The next failed with an unused import under
warnings-as-errors, retained under build002. Corrected source/tests/build
are under build003. No native case ran under either failed build.

Model sensitivity is not elliptic isomorphism sensitivity: since p=1mod4,
E_b and E_-b are isomorphic under (x,y)->(-x,i*y), i²=-1. The fixed genus2/3
cover family chooses coordinates/branch points; its numeric score need not
be invariant under that isomorphism. The already recorded classification
robustness under the two signs is a separate check, not a historical cause.
No DLP weakness or independent signed proof is asserted.
