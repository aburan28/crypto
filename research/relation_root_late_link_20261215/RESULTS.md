# Deferred whole-library optimization: checked compiler mechanism

Two complete synthetic library contexts now pass standard final linking with the installed LLVM23.1.5. Each archive contains two bitcode codegen members plus metadata. Both functions and a loop occur in the pre-link IR. The linked caller passes eight fixed edge-case checks; the identity function becomes `mov; ret`, and the unused function disappears. No comparison clock was collected.

| Context | Library frontend | Final linker | Actual outcome |
| --- | --- | --- | --- |
| V1, source8a30ec58b3 | opt3/no-prepopulate/plugin | Not reached | Failed unsupported opt0-marker assertion; all output retained |
| V2, source33b5c61b6a | Reuses complete V1 opt3 bitcode | Standard LLD O3, one thread | Link, eight outputs, two-instruction identity pass |
| V3, source06a2476959 | Fresh opt0, assertions/overflow checks off, no-prepopulate/plugin | Same standard LLD O3 | Same checks pass |

The failure changed the hypothesis. In this pinned Rust compiler, global opt0 does not imply the LLVM `optnone` function attribute: `attributes.rs` adds that attribute for an explicit `DoNotOptimize` directive. V1's marker expectation was incorrect. V2 preserves the failed test and all23 predecessor files, then executes the previously unreached link without recompiling the library. V3 tests a distinct opt0 frontend with release assertions/overflow checks off. Six parser/header refusal tests passed in V1; their parser implementation remains unchanged.

This suggests compiling **all** production code to opt0 bitcode and allowing the standard linker to optimize the reachable computation. It may reduce the need for the failed opt3 frontend/whole-library optimization route. Root feasibility remains untested: the fixture contains two functions, not the production library. The existing256-object diagnostic context explicitly used `embed-bitcode=no`, and the selected object has no embedded LLVM bitcode section. The bounded archive-path search found no candidate at those paths; the search scope is limited to the listed paths. No existing Root object was extracted or spliced.

A production trial requires a complete immutable496897 source closure, complete compatible dependencies, an explicitly admitted bounded profile and compiler budget, then full matched control/candidate application calls and all proof/failure/degree/PQ/scalar gates. Later-main unions and abde diagnostic source remain separate. The current Root3GiB prelaunch condition is not admitted; no build is hidden behind the native-only supervisor. No monic-normalization fast path has been implemented. Prior opt3 CG1024 remains a closed failed context.

All commands used CPU0/one LLVM and linker thread, the frozen native-only supervisor and original resource bounds. `RESOURCE_REVIEW_V1.json` reports actual child exits separately from supervisor exits and retains the V1 exit1. These are unsigned direct Codex observations, not an independent host or model-tier attestation. The timing protocol condition remains pending; original15× remains active and unachieved.

The public `custody-v2/INDEX.json` contains all-version source/runtime, full IR/bitcode/metadata, all executable images, primary downloads and the frozen supervisor: 360 literal archive files, 38350255 logical bytes, 3772332 compressed bytes, 77 parts. A fresh restore checks every byte and mode. The complete 32315575-byte wide ELF section dump is preserved losslessly as a nested xz metadata file, separately decompressed and compared exactly. The first archive attempt refused the unchanged internal64MiB logical bound before writing; its empty local directory is retained. No experimental value, source or runtime file was filtered.
