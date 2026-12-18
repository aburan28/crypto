# Transfer catalog provenance, December 17, 2026

The odd catalog at [`aee83dcb67c`](https://github.com/isogeny-labs/crypto/tree/aee83dcb67c7676a1df20f464176e76f2108e0b9/docs/curves)
contains two inconsistent descriptions of its sources. The binary receipt matches
its recorded producer, but the later checkout contains different Cargo files.
The [machine-readable report](report.json) gives the full IDs, file lengths,
expected and observed SHA-256 values and all mismatched paths.

## Evidence

| Snapshot | Odd files and digest at named producer | Odd digest at snapshot | Odd rows differing from snapshot | Workflow hash and size | Binary files and digest at named producer |
| --- | --- | --- | --- | --- | --- |
| Parent `6b3239984c9` | Match | Differ | Module and both Cargo files | Match | Match |
| Change `99ed7e831d1` | Differ | Match | Both Cargo files | Differ | Match |
| Earlier main `e68c8b9ad9e` | Differ | Match | Both Cargo files | Differ | Match |
| [#8349](https://github.com/isogeny-labs/crypto/pull/8349) at `111f23620dc` | Match | Match | None | Match | Match |
| December 17 main `aee83dcb67c` | Differ | Differ | Module and both Cargo files | Differ | Match |

[Commit `99ed7e831d1`](https://github.com/isogeny-labs/crypto/commit/99ed7e831d12c38ec1180f5541c53f1bd41c26d5)
kept the producer ID `13a26504db9` while changing the recorded
`src/cryptanalysis/mod.rs` length from 20,549 to 20,749 bytes, that file's
hash and the combined digest. The recorded Cargo file entries still matched
the producer. The combined digest matched the checkout at that time, despite
those two inconsistent file entries. The odd catalog still occupied 26,139,014
bytes. Its SHA-256 differed from the workflow pin. Updating the pin alone
would leave the producer discrepancy unresolved.

For the binary catalog, all 21 source entries match producer `5829623030e`.
Only `Cargo.toml` and `Cargo.lock` differ from those entries at each of the
four main-line snapshots. Both files match on the #8349 snapshot. The odd
source check covers 33 paths and compares the referenced Lean file separately.

[PR #8526](https://github.com/isogeny-labs/crypto/pull/8526) at `082e3a8c4f0`
and its base `4213958cfb5` have identical Git objects for all 47 distinct
inputs checked. This includes the binary source receipt in addition to the
46 files in the original comparison. The [hosted certificate job](https://github.com/isogeny-labs/crypto/actions/runs/49996993672/job/154114039931)
passed 9 of 10 source tests. The binary checkout digest was `87906b734221…`
and the producer digest was `a4a171e550b1…`. The job stopped at that assertion.
Three inputs subsequently changed on main before `aee83dcb67c`, as listed in
`pr8526.subsequent_changes_on_main`.

For each catalog separately, all five snapshots have the same parsed JSON
after removing the top-level `producer` object. The payload fingerprints use
UTF-8 JSON with sorted keys, compact separators and no final newline. They are
separate from the raw catalog hashes. The odd summary marks 850 of 1,126 named
records supported. This audit does not run arithmetic, check a proof, attest
a build, or change the scope of the saved claims.

## Replay

Use Python 3.9 or newer and Git from the repository root. The tests use only
synthetic metadata. Historical replay needs the Git objects listed in
[the script](audit.py) and the producer commits named by the catalogs. A
shallow main-only clone may also need the two PR histories.

```sh
git fetch --no-tags origin refs/pull/8349/head refs/pull/8526/head
cd docs/audits/2026-12-17-transfer-catalog
python3 -B -m unittest -v test_audit
python3 -B audit.py --check
python3 -B audit.py --revision aee83dcb67c7676a1df20f464176e76f2108e0b9
python3 -B audit.py --revision 111f23620dc3b898b8c330955e8db1bf95dc3fd0
```

| Mode | Exit 0 | Exit 1 | Exit 2 |
| --- | --- | --- | --- |
| No arguments | Writes historical report to stdout | — | Could not read or interpret inputs |
| `--check` | Reproduces the saved report, including failures | Report differs | Could not read or interpret inputs |
| `--revision` | Both producers and snapshot comparisons match, including the receipt and workflow checks | At least one comparison differs | Invalid or unavailable input |

The last two commands above should return **1** and **0**, respectively.
For an unavailable object, fetch the missing history before drawing conclusions.
Use `--check` for regression testing and `--revision` to evaluate a single
snapshot. The existing source and release checks remain in force.

## Method and limits

Git supplies the blobs with replacement refs disabled. Each source list has
a fixed count and an independent SHA-256 pin on its ordered paths joined by
LF, with no trailing LF. The baseline lists are the parent odd manifest and
the binary source receipt at the same revision. The combined hash prefixes
each path and file body with its own unsigned 64-bit big-endian byte length.
The diagnostic checks file lengths and hashes separately, binds the binary
receipt to its catalog and verifier, and checks the odd proof file's bytes
at the named producer. It reads the literal odd catalog size and SHA-256
pins from the workflow. Changed schemas, path lists or workflow syntax
require a new review before this comparison can be applied.

Preserve the historical records. A new catalog publication needs an identified
producer, internally consistent file rows and digest, matching workflow pins
and separate release and review checks. [Mirror documentation](https://github.com/isogeny-labs/cryptanalysis/pull/2985)
tracks the distinction between package receipts and mirror file hashes.
