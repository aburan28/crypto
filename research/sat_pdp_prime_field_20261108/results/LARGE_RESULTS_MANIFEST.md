# Large result files: manifest

Six raw result files exceed the 64 KiB data-file limit (AGENTS.md section 13) and are not in the head tree. Their bytes are in this repository's history at the import commit `7dfde66972` (history is not rewritten), and in isogeny-labs/isogeny-labs at `e103ef97514feb5a4574a14a3b79dd110264734c` under `experiments/sat-pdp/`. They were not moved to the artifact store because this session's AWS key is not valid for it and the `artifact-autofix` workflow fails at startup; a session with store access can `python3 tools/artifacts/artifacts.py push` them from the extraction below.

Extract one file:

```sh
git show 7dfde66972:research/sat_pdp_prime_field_20261108/results/propagator.jsonl > results/propagator.jsonl
```

| file | SHA-256 | bytes | lines | used by |
|---|---|---|---|---|
| `results/algfb.jsonl` | `847f0af7ea9e55d6220a9a89a3b8a25b4f1e85639dff97cfb32d2cee35ce7b9c` | 118,571 | 235 | `results/ALGFB.md`, README section on the algebraic factor base |
| `results/edwards.jsonl` | `3f008a99083a2efc135a0a90365765f0d869ec5f90492e2a345e7f5e1ff0d91f` | 134,330 | 272 | `results/EDWARDS.md`, README section on Edwards torsion symmetry |
| `results/informative.jsonl` | `30e41f09a96ea4f542013507f8c6664539852441dba45fbaa811b68cfbb219dc` | 65,750 | 204 | first scoring of the feature batteries (superseded by `informative_v2.jsonl`) |
| `results/informative_v2.jsonl` | `3920020250e0edbba18d7aeac29fd994dbbf1859f278da53550a4c11e14f9b7b` | 81,511 | 250 | `results/INFORMATIVE.md`, README sections on the informative-structure search |
| `results/propagator.jsonl` | `ed1462bd340c2c387ddf3f00848e90ca6cb20a061e7e9c75df2ebcd16dedf8c4` | 885,936 | 1,421 | `results/PROPAGATOR.md`, README section on the group-law propagator |
| `results/twolevel.jsonl` | `6cadf6bd283452f3fad19bb2b7ac30dadf6f76ac178ecb7cce92088accaee1e4` | 86,420 | 184 | `results/TWOLEVEL.md`, README section on bounded witnesses |
