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
