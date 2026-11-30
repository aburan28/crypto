# Native Round72 coordinate extractor

[Results](RESULTS.md) · [PDF](RESULTS.pdf) · [Prospective protocol](PROTOCOL.md)
· [Replay transport correction](QUALIFICATION.md)

The complete finite controls and fixed P192 prefix tests pass. Full CM transport
on F211 preserves the witnesses and all recorded solver counts. The source
snapshot and raw results are immutable; reproduction uses a fresh output path.

From the repository root, with g++, GMP, OpenSSL and nlohmann/json installed
(edit the include path only in a separate local build wrapper if needed):

```sh
bash research/p192_round72_extractor_20261130/build.sh
bash research/p192_round72_extractor_20261130/build.sh \
  research/p192_round72_extractor_20261130/build/diagnostic -O2
g++ -std=c++20 -O2 -I/workspace/.p192-replay-deps \
  research/p192_round72_extractor_20261130/evidence.cpp \
  -lgmpxx -lgmp -lcrypto \
  -o research/p192_round72_extractor_20261130/build/evidence
bash research/p192_round72_extractor_20261130/qualify.sh \
  research/p192_round72_extractor_20261130/runs/local-20261130-a \
  /tmp/round72-fresh-replay
```

The fixture output is deterministic; fresh O2/O3 output must agree byte for byte.
Native `--check` has the inherited 4 MiB input cap; use the lossless compact
transport for the complete pretty small result, as `qualify.sh` does for its
negative controls. The original size-limit failure remains in `qualification/`.

For arbitrary supplied point coordinates within the bounded interface:

```sh
research/p192_round72_extractor_20261130/build/extractor --solve input.json output.json
```

The input object requires decimal strings `p,r,a,b,D,alpha,beta,coverage,width`
and points `G,Q,P,U`. Field coordinates are either base-field decimal strings
or arrays `[constant,z_coefficient]` for z²=D. Infinity is `null`. The solver has no secret
scalar parameter. Coverage is at most 4096
and width at most 64. The caller supplies prime parameters; the CLI performs
probable-prime checks, irreducibility, point/subgroup, shift and label guards.
Historical fixtures use exact integer-token import and never binary floats.

The first run's copied qualifier and dependencies are recorded by
`FROZEN_INPUTS.sha256`; those original absolute dependency hashes may differ
on another system. Report new environment hashes instead of changing the
historical manifest. See PROTOCOL.md for the original run bounds and ledger
units. The candidate has classical sparse evaluation, not a KU backend.
