# H124 portable timing amendment

Predecessor source gate: commit `c542602163fcfb786c2cae847cafab6657dd5556`.

The predecessor invocation passed every native source fixture and the Lean
audit, then refused before generating a target row because `/usr/bin/time` is
absent. This amendment changes no protocol, panel, seed, producer, verifier,
scorer, mutator or Lean source. It replaces only that unavailable timing
dependency with a repository-owned wrapper using `time.perf_counter_ns()` and
`resource.getrusage(RUSAGE_CHILDREN)`.

```text
3281013cbf880d757588f8a01724d3f7e8bc4a99661a925a6e9d93697479bbcb  h124_time.py
b2f4b6dfdf3107916d8adec3b54fd716ceb9e1080796aee88fea603a077d1dc1  run_h124.sh
```

`python3 -m py_compile`, Bash syntax, a producer-selftest timing receipt and
JSON assertions for zero exit, positive wall time and positive RSS all pass.
Every predecessor-bound scientific hash remains unchanged. After this
amendment is pushed, exactly one successor full invocation is admitted.
