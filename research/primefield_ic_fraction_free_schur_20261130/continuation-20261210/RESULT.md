# Protocol 018 chart-0 random-control attribution result

Decision: `RANDOM_CONTROL_TIMEOUT` (`[pcc:unverified]`).

Both previously unopened realized-support-matched random controls were executed
under the frozen source and 900-second/4-GiB envelope. Neither emitted a byte of
scientific JSON or stderr, so neither was passed to the independent verifier.

| Replicate | Exit | Wall seconds | Peak sampled process-tree RSS | stdout/stderr |
|---|---:|---:|---:|---:|
| random A | 124 | 900.054 | 290,564 KiB | 0 / 0 bytes |
| random B | 124 | 900.044 | 290,740 KiB | 0 / 0 bytes |

The wall-time difference is 0.010 seconds and the sampled RSS difference is
176 KiB. The empty raw streams have matching SHA-256 values, but they are not
scientific outputs and do not satisfy the protocol's byte-identical JSON gate.

The inherited curve-derived candidate A also exited 124 after 900.09 seconds
without JSON. Its 256,600 KiB GNU-time maximum RSS is not directly compared to
the new 100 ms sampled process-tree peaks. The bounded attribution is therefore
only: with this source, chart, solver, and resource envelope, the wall occurs on
both the curve-derived instance and the frozen matched random instance. It is
not uniquely candidate-side.

This does not repair the interrupted candidate B replicate, advance chart 0 or
the full Protocol 018 panel, show that either ideal has no solutions, establish
a generic solver lower bound, recover a scalar, or yield a subexponential ECDLP
algorithm. A future lead must change the preregistered solver construction or
mathematical representation under a new protocol; these frozen arms may not be
silently retried or refitted.
