# Degree-311 base-x and carrier coordinate results

All three fixed native modes and fresh O2 comparisons passed; all eight altered
result controls rejected. The actual R_6S uses base-field core arithmetic with
full signed-y scaling and both guards. Five transported carrier points satisfy
the coordinate scalar/matrix square and signed distinctness.

- [Results and exact cost boundaries](RESULTS.md) · [PDF](RESULTS.pdf)
- [Run and reproduction](RUN.md) · [PDF](RUN.pdf)
- [Frozen protocol](PROTOCOL.md) · [source report](SOURCE.pdf)
- [Raw outputs and archive hashes](publication/RESULT_INPUTS.sha256)
- [Draft typed assessment](assessment.json)

Original source: PR6084, commit63eae45c7f211ffd5de9607f3f8784da5af8098e.
There is no admitted timing ratio. Kernel discovery and uninstrumented internals
remain unpriced. Full-order scalar extraction, a cheap mu action and a same-curve
return remain open. The next evaluator obligation is a guarded jet-based variant.
