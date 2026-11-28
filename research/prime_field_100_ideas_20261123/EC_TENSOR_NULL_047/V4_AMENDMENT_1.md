# V4 compiler edition amendment

Frozen after the first compile failed and before any V4 execution. The first `rustc -O` invocation used Rust 2015 edition by default. The carried source contains an array `into_iter()` in a dormant historical function, which yields references in that edition and caused E0308. Preserve `v4_compile.stdout/.stderr/.exit`; the failed binary did not run.

Recompile the exact source hash in `V4_PROTOCOL.md` once with `rustc --edition=2021 -O`, preserving distinct `v4_compile_2021.*` files. This changes edition semantics only. If it succeeds, run the unchanged V4 binary once as specified. Treat further compilation failures as separate amendments.
