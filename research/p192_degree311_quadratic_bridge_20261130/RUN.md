# Local quadratic bridge qualification

Run `local-20261130-a`, record `20261130T0635Z-p192-degree311-quadratic-bridge`.
The frozen source and qualifier were published and their bytes verified before
complete execution. `benchrec run` called `run-local.sh`; both `--toy` and
`--p192` exited zero. Each process was pinned to CPU0 with a 120-second
limit and 2-GiB virtual-memory ceiling. No dedicated occupancy monitor was
used; resource times are descriptive only.

The toy process enumerated all 2,401 affine coordinate pairs and found the
48 curve points including infinity. Direct Velu and signed outputs agreed;
two finite kernel poles were correctly classified. The P192 process passed
all 23 named checks, including the actual quadratic shift, 28 saved rational
signed fixtures and six signed translation indices.

`qualify.sh` built a fresh O2 diagnostic and native structural checker without
warnings. Both full result files matched after only the declared resource
fields were removed. Four changed copies failed as expected; their exact
stderr and exit codes are retained. All frozen hashes still matched.
No scientific failure was erased or retried. The earlier four-point development
run and its warning-free build are separate retained development records.

Native whole-process observations:

| Mode | CPU ns | Wall ns | Peak RSS KiB |
|---|---:|---:|---:|
| Complete toy | 17,837,882 | 17,840,572 | 5,236 |
| P192 qualification | 388,547,626 | 388,569,186 | 6,928 |

The preceding repository-wide Rust attempt had already ended by SIGKILL;
its failure logs remain in the preceding study. It did not complete as a
passed test suite. No root test result is substituted for this native replay.
The full Rust/S3 limitations remain separate from the bridge's finite result.

Reproduction: reconstruct `build/qualifier` from the published gzip, verify
`FROZEN_INPUTS.sha256`, then use a newly opened run record and fresh output
paths for an explicitly authorized new run. To inspect this completed run,
extract the preserved archives and check `RESULT_INPUTS.sha256`; do not
silently overwrite or repeat its scientific command. See README/PROTOCOL.
