# Local execution amendment — 2026-11-29

Owner instruction after the checkpoint blocker was reported: **“Run it locally.”**
This authorizes one bounded execution of the frozen public P-192 qualification
in the shared workspace, without the unavailable S3 checkpoint upload and EKS
route. Custody is the published source/protocol plus committed local artifacts
and subsequent GitHub publication. This does not claim S3 or isolated benchmark
admission. The arithmetic inputs and acceptance checks in PROTOCOL.md are unchanged.

Use the already-built, source-matched release binary, one native process, no
cloud spend, no unchanged retries. The wrapper sends TERM after 119 seconds
and KILL one second later, retaining the original 120-second outer limit.
It creates a fresh result directory and retains stdout, stderr, return status,
UTC start/end, host description, source identity and output hashes. A timeout,
panic, missing JSON, or non-success JSON is not a qualified result.

Frozen launch from repository root:

```sh
bash research/p192_fp5_velu_20261129/run_local.sh runs/local-20261129T1951Z
```

Release binary SHA-256:
`ab84709fee0f58002345ecc2916a860c15b4f747bb749798cb3606f54ee0fca6`.
Library SHA-256:
`31258bdb5d4637cd00b535be29bab2f6db42ab3211b9ff9a2f93689ffe1f2f59`.
Main SHA-256:
`f0d693c4aabdbb1a1785234eda45f77f05b17fb3021c79d475b589351da4c34f`.
The source was published in merged PR #5666. No wall-time comparison or
attack-level speed claim follows from this qualification run.

## Corrected attempt, frozen after the initial failure

The first attempt `runs/local-20261129T1951Z` exited 1 at the source-generator
guard. The pinned b string had 49 hex digits and an extra C before its final
9B1. OpenSSL 3.5.7's native `prime192v1` parameter output confirms the standard
48-digit value `64210519E59C80E70FA7E9AB72243049FEB8DEECC146B9B1`.
Its output is retained in `openssl-prime192v1.txt`. This repairs the intended
standard-curve input; it does not change the selected curve to accommodate a
result. The first failure and its original input hashes remain immutable.

The corrected main now rejects noncanonical parameter encodings before field
construction and separates off-curve from order failures. A new native test
checks the generator equation using base integer arithmetic, its standard
coordinates, and rejection of the original bad coefficient. All four unit
tests and the optimized build pass.

One materially corrected attempt, with the same limits and acceptance checks:

```sh
bash research/p192_fp5_velu_20261129/run_local.sh runs/local-20261129T1954Z
```

Corrected binary SHA-256:
`0c68529ef2dfb8c4f0cf78b90cbffd4db686c06fbc2b390036af177f4ceeb924`.
Corrected main SHA-256:
`711ae8b05186715aa3b3ed7db80d542410dc26fb9b1a3fdcfb2d127bd6753b88`.
Library and lockfile are unchanged. No unchanged retry is allowed.
