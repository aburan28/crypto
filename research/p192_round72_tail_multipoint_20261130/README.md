# Round72 paired tails and row multipoint

Native C++20/GMP/FLINT four-arm implementation and prospective local study.
The source checkpoint is [SOURCE.md](SOURCE.md) / [SOURCE.pdf](SOURCE.pdf);
the exact scope, controls, cost boundary and failure rules are in
[PROTOCOL.md](PROTOCOL.md). The complete local matrix, fresh-source replay and
five mutation checks passed. [RESULTS.md](RESULTS.md) / [RESULTS.pdf](RESULTS.pdf)
report the admitted F211 comparisons and the rejected P192 timing comparison.

Arms: 0 explicit/direct, 1 paired/direct, 2 explicit/FLINT, 3 paired/FLINT.
All use the same coordinate-only input boundary. Direct versus FLINT arms
with the same tail mode must produce the same surface-value fingerprint;
all four must produce the same scalar and signed witnesses.

Build/run from the repository root on the recorded Linux x86-64 environment:

```sh
bash research/p192_round72_tail_multipoint_20261130/build.sh
# Independent CLI query; input keys match the predecessor README:
research/p192_round72_tail_multipoint_20261130/build/extractor --solve INPUT.json OUTPUT.json 3
# After source publication and under a newly opened bench record:
python3 tools/benchrec.py run RECORD -- bash research/p192_round72_tail_multipoint_20261130/run-local.sh
# Fresh-source diagnostic and native exact replay:
bash research/p192_round72_tail_multipoint_20261130/build.sh research/p192_round72_tail_multipoint_20261130/build/diagnostic -O2
bash research/p192_round72_tail_multipoint_20261130/qualify.sh
# Supplementary scope/journal checks and three additional mutation controls:
g++ -O2 -std=c++20 -I/workspace/.p192-replay-deps research/p192_round72_tail_multipoint_20261130/scope_check.cpp -lcrypto -o research/p192_round72_tail_multipoint_20261130/build/scope_check
bash research/p192_round72_tail_multipoint_20261130/qualify-extra.sh
```

Raw trees are retained in [the run archive](publication/local-20261130-a.tar.gz)
and [qualification archive](publication/qualification.tar.gz). Extract from
the repository root with `tar -xzf ARCHIVE`; paths are repository-relative.
Validate archive and summary bytes with `sha256sum -c
research/p192_round72_tail_multipoint_20261130/publication/RESULT_INPUTS.sha256`.
The exact [native comparison](publication/AUDIT.json), [timing record](publication/timing.json)
and [supplementary scope check](publication/SCOPE.json) are also directly readable.
The archives include every original result, journal, manifest, resource receipt
and retained mutation failure. Extraction restores the paths required by replay.

The separately frozen qualifier is stored as
[publication/qualifier.gz](publication/qualifier.gz); reconstruction instructions
are in [publication/CUSTODY.txt](publication/CUSTODY.txt). `run-local.sh` refuses
an existing output directory and validates the complete frozen hash manifest.
All commands must use the frozen protocol and actual authorization; the command
examples do not assert S3 or isolation admission on another machine.

Dependencies: g++14.2, GMP6.3.0, OpenSSL3.5.7, nlohmann JSON3.11.3 single header
at `/workspace/.p192-replay-deps/nlohmann/json.hpp` (SHA256
9bea4c8066ef4a1c206b2be5a36302f8926f7fdc6087af5d20b417d0cf103ea6).
Header source: <https://github.com/nlohmann/json/releases/tag/v3.11.3>.
FLINT packages are Debian `libflint-dev_3.1.3-2_amd64.deb` and
`libflint19_3.1.3-2_amd64.deb` under
<https://deb.debian.org/debian/pool/main/f/flint/>. SHA256 respectively
484b6507b41a1669c8d58562eb53afeeb3955dbdf8e47d3ba4ba63aa14109928 and
81ac3b20d8a1f125100c84b10b3825a9344080575f88769b553dfe5b008b9e4a.
Extract with `dpkg-deb -x` into `/workspace/.p192-flint-deps/root`, or set
`P192_FLINT_DEPS` to that extraction root when compiling. MPFR headers are
from `libmpfr-dev_4.2.2-1_amd64.deb`, SHA256
43cbe73a48cce65232ad5d4219a67dfdd0974f45aa88d381ae051d64052b996a;
runtime MPFR and GMP are system dependencies. The package version and its
3.1.0 header version are intentionally distinguished in the protocol.

The shared GMP replay source and old native evidence mutator remain in their
predecessor directories. No old result/source file is changed. Research scripts
and verifiers are native; Python is used only for repository metadata wrappers
and presentation. KU implementation, independent arithmetic replication and
full-order P192 extraction remain separate open obligations.

Repository-wide validation is separate from the completed native study. The
one-job release library build finished after 66m 23s and started 8,531 tests;
the attempt ended by SIGKILL with 52 observed failures and no final test summary. The timestamped
[partial log receipt](development/cargo-test-07-snapshot/receipt.json) is not a
complete run. The later [termination receipt](development/cargo-test-07-termination.json) binds the full retained attempt logs; the cause of SIGKILL is unknown. An isolated diagnostic reproduces the unchanged curve-traits
catalog/input digest mismatch at `src/cryptanalysis/curve_traits/query.rs:195`;
its [stderr](development/cargo-catalog-diagnostic.stderr) is retained. The
artifact migration CI job also failed with `InvalidAccessKeyId`;
[exact CI failure](publication/ci-artifact-migrate-failure.txt). Neither failure
is treated as a passed check or changes the native experiment's admission.
