# PCC validation and verification across the lab repositories, 2026-12-12

Run by a Claude Code session at the owner's request, on the owner's own
repositories. Scope: the three repositories that carry `tools/pcc/pcc.py` —
`isogeny-labs/crypto`, `isogeny-labs/cryptanalysis`,
`isogeny-labs/crypto-autoresearcher`. Nothing was changed in those
repositories by the run; every command below is read-only.

Commits audited (fresh clones of `main`, 2026-12-13T01:37Z):

| repository | commit |
|---|---|
| crypto | `3b15781891b273e9c2a229dbba8618ae21cba76f` |
| cryptanalysis | `697043a4f188946fcfa040ebffc1be0cc4df1c3b` |
| crypto-autoresearcher | `1db3dd72f7e91505ea118dcc4483b2552d3a317e` |

Every statement in this report is `[pcc:unverified]` in the lab's sense: it is
this session's reading of command output, not a signed verdict.

## Headline

The mechanical half of the contract is sound. The signed half has never run.

- The sabotage canary passes 70/70 classes in both readable repositories, the
  hash chain holds end to end in both, and `tools/pcc/pcc.py` is byte-identical
  across them under the shared-code lock. `[pcc:unverified]`
- Across the two readable ledgers (1,879 and 3,668 entries) there is **not one
  `verdict` entry**. No claim in any repository has a signed verdict, so every
  claim's standing is `unverified` or `failed`; none is `verified`.
  `[pcc:unverified]`
- `crypto-autoresearcher` could not be audited: its `tools/pcc/pcc.py`,
  `pcc/keyring.json` and `pcc/ledger.jsonl` are AES-256-SIV vault ciphertext in
  Git (`VLT1` magic), and the unlock key is the repository secret `KEY`, which
  an agent session cannot read.

## What was run

Per repository, the steps of `.github/workflows/pcc-gate.yml`, locally:

```
python3 tools/pcc/pcc.py canary
python3 tools/pcc/pcc.py ledger verify
python3 tools/pcc/test_pcc.py
python3 tools/pcc/pcc.py verify-all --json
python3 tools/pcc/pcc.py standing-by-type --json
python3 tools/check_lab_parity.py
```

`verify-all` was run with the Lean toolchain off `PATH`, which is what the
`gate` job does (only the `sign` job installs elan). A first attempt with
elan on `PATH` was abandoned: it begins a `lake build` per theorem claim over
190+ Lean projects and cannot finish in a session.

Two local-environment notes, not findings about the repositories: the canary
and the unit tests fail 12 classes and 2 tests when `TMPDIR` is a symlinked
path (macOS `/var` → `/private/var`), because proof paths then look like they
escape the repository. With `TMPDIR` set to a real path both are clean. CI on
Linux does not hit this.

## Results

### Gate steps

| step | crypto | cryptanalysis | crypto-autoresearcher |
|---|---|---|---|
| canary | 70/70 | 70/70 | blocked (ciphertext) |
| `ledger verify` | 1,879 entries, chain ok | 3,668 entries, chain ok | blocked |
| `test_pcc.py` | 49 tests ok | 49 tests ok | blocked |
| `check_lab_parity.py` | ok, 21 files | ok, 21 files | blocked |

### `verify-all`

| repository | claims | pass | fail | not_covered |
|---|---|---|---|---|
| crypto | 4,611 | 1 | 393 | 4,217 |
| cryptanalysis | 1,771 | 1 | 124 | 1,646 |

`not_covered` dominates for one reason: `pcc/keyring.json` lists a `ci-main`
verifier key and an **empty** `trusted_verifiers` array in both repositories,
so every attestation and validator report comes back `artifact: unsigned;
independence needs a keyring signature` — 11,998 such notes in crypto, 24,795
in cryptanalysis. A further 1,613 and 349 proofs are Lean theorem bindings
that the Python-only gate does not kernel-check.

### Failures by cause

| cause | crypto | cryptanalysis |
|---|---|---|
| proof file missing from the tree | 46 | 46 |
| proof file does not hash to its pin | 29 | 49 |
| proof schema wrong or incomplete | 97 | 2 |
| validator report absent, empty or not `pass` | 35 | 5 |
| proof path escapes the repository | 18 | 0 |
| other | 168 | 22 |

The hash-mismatch set is the one that matters for integrity: a pinned
evidence file whose content no longer matches the digest recorded in the
claim. 78 claims across the two repositories are in that state. They are
listed in the appendix.

Of the 67 missing proof paths in cryptanalysis, 30 are storage-backed and
would be pulled from `s3://setec-astronomy-artifacts` by the gate's "Pull
storage-backed PCC claim inputs" step; the other 37, and all 61 in crypto,
are absent from the repository and from the store manifest.

### Standings

```
crypto         data: 2877 unverified | interpretive: 1559 unverified
               literature: 24 unverified | untyped: 151 failed
cryptanalysis  data: 1389 unverified | interpretive: 379 unverified
               literature: 3 unverified
```

The 151 `untyped` claims in crypto are rejected at schema level — `rejected
missing-type payload, exact hash retained; ineligible as evidence` — which
`ledger verify` reports on every run.

## Why nothing is signed

`pcc.py standing` grants a standing other than `unverified` only from a
ledger `verdict` entry that is signed by a keyring key and whose
`claim_sha256` still matches the claim. The signing path is
`pcc-gate.yml`'s `sign` job, and it is not operating:

- **cryptanalysis** and **crypto-autoresearcher** have no `PCC_SIGNING_KEY`
  secret at all (their Actions secrets are `ARTIFACTS_AWS_ACCESS_KEY_ID`,
  `ARTIFACTS_AWS_SECRET_ACCESS_KEY`, `KEY`). The job prints
  `PCC_SIGNING_KEY is not set; no verdicts signed` and exits 0, so the check
  is green while nothing is signed.
- **crypto** has the secret, created 2026-12-11T23:20:01Z — the day before
  this audit. The job has run since, but the last commit touching
  `pcc/claims/` on main is 2026-12-03, and the job signs only claims whose
  files the push changed; so every run since the key was added reports
  `no claims in scope for this run; nothing to sign`.
- `PCC_KEYRING_SHA256` is set only in crypto (created 2026-12-11T23:20:26Z,
  matching `pcc/keyring.json`). In the other two the owner's pin is absent.
  That direction is fail-closed — without a pin, `ledger verify --base`
  refuses any keyring change rather than accepting one — so it blocks a
  keyring update, it does not admit a forged one.

The practical consequence is visible in the prose. `lint-prose` requires a
cited claim to have standing `verified`, which no claim can currently have,
so the corpus is written almost entirely in escape tags: 225,230
`[pcc:unverified]` tags against 167 `[pcc:PCC-…]` citations in crypto, and
22,527 against 2 in cryptanalysis. The three most-cited IDs in crypto
(`PCC-20261124-0a02aa`, `PCC-20261123-2033f1`, `PCC-20261123-d83c36`) all
stand `unverified`, so each of those citations is a lint failure wherever the
strict linter runs.

Separately, the cryptanalysis `ARTIFACTS_AWS_*` pair is still invalid — the
condition `pcc/README.md` records for 2026-12-06. A local
`aws sts get-caller-identity` with the ambient credentials returns
`InvalidClientTokenId`, and the gate's S3 pull cannot succeed until the owner
rotates the key as that README sets out.

## What the owner has to do

Only the first three need owner credentials; the rest is ordinary repair work.

1. Create `PCC_SIGNING_KEY` in cryptanalysis and crypto-autoresearcher
   (`pcc keygen`), add each public key to that repository's
   `pcc/keyring.json` as `ci-main`, and set `PCC_KEYRING_SHA256` to the new
   file's digest in both.
2. Rotate the `ARTIFACTS_AWS_*` pair per `cryptanalysis/pcc/README.md`.
3. Decide whether the `sign` job should backfill. As written it signs only
   claims a push touched, so 6,382 existing claims will never be signed by it.
   A `workflow_dispatch` loop over a bounded batch, or a scheduled backfill,
   is what would move standings off `unverified`.
4. Populate `trusted_verifiers`, or accept that every attestation and
   validator report stays `not_covered` and that attestation-only claims can
   never reach a passing verdict.
5. Repair or withdraw the 78 pin-mismatched claims and the 98 whose proof
   files are missing and not storage-backed.
6. Repair the 151 untyped claims in crypto, which `ledger verify` names on
   every run.

## Appendix: claims whose pinned evidence no longer matches

crypto (29): PCC-20261109-0750ed, PCC-20261115-036f3f, PCC-20261115-553a04,
PCC-20261115-62470f, PCC-20261115-7b2f58, PCC-20261115-81f437,
PCC-20261115-9134a9, PCC-20261115-f4f9b8, PCC-20261116-18ade2,
PCC-20261116-1d67ff, PCC-20261116-421bad, PCC-20261116-582327,
PCC-20261116-8e1cab, PCC-20261116-9211ba, PCC-20261116-993bd2,
PCC-20261116-aeea67, PCC-20261116-b203ad, PCC-20261116-b55dd4,
PCC-20261116-e1998c, PCC-20261116-f09c88, PCC-20261116-f276fb,
PCC-20261118-3ca541, PCC-20261118-c0f327, PCC-20261118-c121f7,
PCC-20261118-d6aa39, PCC-20261119-157913, PCC-20261119-77c30f,
PCC-20261123-023d90, PCC-20261124-c193f2

cryptanalysis (49): PCC-20261113-1c9040, PCC-20261113-2bbe22,
PCC-20261113-d4f874, PCC-20261114-19e7cd, PCC-20261114-d33ccd,
PCC-20261115-18e6cf, PCC-20261115-b1f07d, PCC-20261115-d3a769,
PCC-20261115-f4fe0c, PCC-20261116-ef9da9, PCC-20261119-557206,
PCC-20261119-763b89, PCC-20261119-de90e5, PCC-20261119-e03654,
PCC-20261119-f9077b, PCC-20261123-038476, PCC-20261123-0a204c,
PCC-20261123-0c5096, PCC-20261123-154f09, PCC-20261123-18ade7,
PCC-20261123-1f8f24, PCC-20261123-27b383, PCC-20261123-28506a,
PCC-20261123-301308, PCC-20261123-37b587, PCC-20261123-3836ed,
PCC-20261123-4435b4, PCC-20261123-57ad5b, PCC-20261123-600ba9,
PCC-20261123-658887, PCC-20261123-6aa109, PCC-20261123-72ce02,
PCC-20261123-74b74c, PCC-20261123-81f833, PCC-20261123-962b7b,
PCC-20261123-98f990, PCC-20261123-d63ed2, PCC-20261123-d6b5be,
PCC-20261123-e611fb, PCC-20261123-e90f07, PCC-20261124-447636,
PCC-20261124-4d7e88, PCC-20261124-547bf5, PCC-20261124-5baa60,
PCC-20261124-716b99, PCC-20261124-80ad70, PCC-20261124-aa31ba,
PCC-20261124-d3ea4a, PCC-20261124-eb70be

Counts and per-proof-kind breakdowns:
`pcc-verification-summary-20261212.json`, beside this file.
