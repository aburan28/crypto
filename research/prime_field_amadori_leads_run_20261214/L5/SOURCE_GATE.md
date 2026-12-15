# EXP-AMO-L5 — source-extraction gate record

Outcome: **not runnable as specified**. The gate of
`EXP-AMO-L5-PROTOCOL.md` ("must pass before any call") did not pass, so no
block construction, coverage computation or parameter check was implemented
or run. No formula was inferred from an abstract. `[pcc:unverified]` for
every statement about the sources below.

## What the gate requires

1. Read in full `workspace:docs/notes/eprint-2026-3020-audit/README.md`,
   `stage1_exact.py`, `check_constants.py` and their committed outputs;
   verify the audited copy hash
   `a3dce4f9939394d74dc1b273408d09c3e47586bb0a80fb0264a0d5a990fc1023`.
   Read the full 2026/3145 text if accessible; otherwise record the access
   failure as a source gap.
2. Extract the Stage-I definitions with page/line citations, including
   Saroha's corrected parameter ranges.
3. Freeze `experiments/EXP-AMO-L5-PARAMS.json` and commit it before running.

## What was done (2026-12-15T00:58Z–01:12Z UTC, host `wrx90`)

| step | result |
|:--|:--|
| `README.md` of the workspace audit | read in full (fetched with `gh api` from `isogeny-labs/workspace`, directory `docs/notes/eprint-2026-3020-audit`) |
| `stage1_exact.py`, `check_constants.py`, `out_stage1_exact.txt`, `out_check_constants.txt` | fetched; `stage1_exact.py` read in full (176 lines) |
| audited copy of 2026/3020 (sha256 `a3dce4f9…c1023`) | **not available**: the audit's own README says the PDF was a user upload and that the ePrint download returned a Cloudflare challenge; the workspace repository holds no PDF (tree listing has only the scripts and outputs) |
| `https://eprint.iacr.org/2026/3020.pdf` | HTTP **403**, `text/html`, 5064 bytes, title "Just a moment..." (Cloudflare challenge); returned bytes sha256 `75a22ca2030bb348fdbe305ea86e03ee0317a7f43e1708e5381da6194e3e1804` |
| `https://eprint.iacr.org/2026/3145.pdf` | HTTP **403**, `text/html`, 5069 bytes, Cloudflare challenge; returned bytes sha256 `e6afc2853e4f86f5f65027991fd9f633632487376837cdc7893da04fb6e6b52c` |
| landing pages `/2026/3020`, `/2026/3145` | HTTP 200; metadata only (title, authors, abstract) |

Commands:

```sh
curl -s -L -A "Mozilla/5.0" -o 3020.pdf -w "%{http_code} %{content_type} %{size_download}\n" https://eprint.iacr.org/2026/3020.pdf
curl -s -L -A "Mozilla/5.0" -o 3145.pdf -w "%{http_code} %{content_type} %{size_download}\n" https://eprint.iacr.org/2026/3145.pdf
sha256sum 3020.pdf 3145.pdf
gh api repos/isogeny-labs/workspace/contents/docs/notes/eprint-2026-3020-audit -q '.[].name'
gh api "repos/isogeny-labs/workspace/git/trees/main?recursive=1" -q '.tree[].path' | grep -E '3020|3145'
```

## Exact gaps (nothing was invented to fill them)

- **G1.** The full text of ePrint 2026/3145 (Saroha) cannot be obtained from
  this host (HTTP 403). Saroha's corrected parameter inequality and the
  first admissible bit size (procedure step 4, prediction clause 3) therefore
  have no source.
- **G2.** The paper text of ePrint 2026/3020 itself cannot be obtained, and
  the audited copy named by hash in the protocol is not on this machine or in
  the workspace repository. The gate's hash verification cannot be done and
  the page/line citations the gate requires for every extracted definition
  cannot be given.
- **G3.** The workspace audit's `stage1_exact.py` does contain an exact
  executable Stage-I model (affine-interval membership `(α·x+β) mod p < T`
  with a parity split for curve points, potential
  `Φ = (g_ord·C + 64·(W−μ)²)/μ²`, bit-by-bit conditional expectations), but
  the protocol forbids implementing from the audit script alone ("Do not
  implement from the abstract or from this protocol alone"; the definitions
  must carry page/line citations) and its toy regime sets `T` by hand, so it
  gives no canonical `(b,m,n,T)` choice for `C12,C16,C20`.
- **G4.** Consequently `EXP-AMO-L5-PARAMS.json` was not written.

## Protocol decision rule that applies

"Source gap (not a negative): full 2026/3145 text or an exact Stage-I
definition cannot be obtained; stop before implementing or substitute no
invented formula." The L5 row is therefore recorded as *not runnable as
specified (source gap)*; the prediction is neither confirmed, weakened nor
refuted.

## What would unblock it

A copy of the two PDFs reachable from this host (or placed in the workspace
audit directory under `sources/` with their sha256), after which the
extraction with page/line citations and the parameter manifest can be
frozen before any run.
