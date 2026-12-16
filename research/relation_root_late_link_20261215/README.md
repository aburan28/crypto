# Whole-library late-link capability review

The question is whether the installed compiler can emit complete-library bitcode with LLVM pre-link optimization deferred, then optimize through the standard final linker. This is a compiler fixture, not production qualification or a speed result.

`PRIMARY_REVIEW_V1.json` pins the primary documentation and compiler implementation. Linker-plugin LTO alone still selects a pre-link optimization pipeline. The proposed combination uses opt3 (avoiding opt0 `optnone`) plus `no-prepopulate-passes`; the pinned LLVM wrapper still adds canonicalization and summary writing. The bundled linker reports the same LLVM23.1.5. Actual behavior remains to be checked. The old opt3 CG1024 allocation failure is a closed prior context, never a retry target.

`PLAN_V1.json`, `COMMANDS_V1.json` and `SOURCE_V1.sha256` freeze the complete synthetic library, caller and Rust verifier before execution. The harness checks all archive members, complete pre-link IR, an opt0 negative control, final linking, eight edge-case outputs and actual final assembly. No source is extracted to fabricate a library. Malformed-container tests check refusal behavior. All commands, logs and outputs will remain literal; a failed probe is a failed probe.

The native-only resource supervisor cannot qualify a Root build. Whole-production build admission, matched controls, all proof/failure/degree/PQ/scalar checks and the pending canonical timing condition remain separate. CPU0/one thread, no new capacity or seeds, zero comparison clocks. Original15× remains active and unachieved.
