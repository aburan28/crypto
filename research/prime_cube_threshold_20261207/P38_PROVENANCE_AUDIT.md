# 38-bit sweep provenance audit

On 2026-12-09 03:09 UTC, all five SHA-256 entries in the existing
`six_p38_sweep_manifest.json` matched their local files. They cover the
frozen protocol, candidate source and executable, base replay verifier, and
sweep runner. The manifest was written before the run and does not include
the later raw or summary receipts, the sweep-specific verifier, or the affine
arithmetic helper imported by the base verifier. A match establishes byte
consistency with that manifest; it does not independently establish when the
files were created or prove the binary was compiled from the named source.

The following hashes are a **later snapshot** of files that were not covered
by that manifest:

| File | SHA-256 |
| --- | --- |
| `six_p38_sweep_raw.json` | `8d9338343b1adb29d5163f48ff20cb7da7fd5f5fe7ac08d60bd7c4d6eac6f299` |
| `six_p38_sweep_summary.json` | `7ebe6b8e423939238064ecd824e5b6e6e4d381f67302cb2279895b077cdeeb05` |
| `verify_six_p38_sweep.py` | `9cec6d30d3c15e019661da9a98d954db5d794644b8c5d525b213992a1356b9a8` |
| `../prime_field_leads_20261207/verify_and_summarize.py` | `42fa90352c794f918dbf3577288cbfa22a0c43b2fdc3e577eb84e2c517c8195b` |

These hashes support future comparisons with the current bytes. They cannot
retroactively authenticate the historical run or replace independent receipt
replay. The summary can be rewritten by its verifier; preserve a copy before
rerunning. No conclusion about performance or a cube-root threshold follows
from matching hashes.
