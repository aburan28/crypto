# Native report custody mutation

A scratch copy of `native_paired_20261204T0347Z` was made at
`/tmp/m5-native-paired-tamper`. One byte `x` was appended to
`candidate/qde2bbb2c6b078cbb/receipt.json` in that scratch copy.
The unchanged native control directory and modified paired copy were passed
to the source-frozen `m5-native-report` binary, with a new output path.
It returned exit code 1 before creating output and emitted the exact
raw-hash refusal in [tamper.stderr](tamper.stderr), SHA-256
`fa6f5e06fe0fe26bac0313fd042089b2ba6d5c6f6ae8183667de427ba7e72851`.
No committed raw receipt was edited. The scratch copy is not a scientific
measurement or an alternative panel.
