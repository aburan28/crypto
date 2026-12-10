# Sources — cross-lane PR and lead assessment, December 9–10 2026

This file carries the research-kb receipt, every cited PR/path, and the `gh`
verification log for [REPORT.md](REPORT.md). No new measurements were run.

## Sources checked (KB)

Research-kb receipt (recorded for this assessment):

- **revision:** `d47bbc4827ae4884b5df841f6110b2f2`
- **last_refresh:** `2026-11-20T01:04:31Z`
- **hybrid_current:** `false` (lexical BM25 only; the optional semantic index is
  not built)
- **Status:** STALE for December records — last refresh is 2026-11-20, which
  predates essentially all of the December work this assessment covers.
  Committed files take precedence. The KB was used only as a prior-art /
  negative-result pointer, never as the source of a December number.

Queries run against the KB (results are relevance, not truth; a miss is not
proof of absence):

| query | hits |
| --- | --- |
| `PUBLICATION_BLOCKED` | 0 hits |
| `genus-10 elliptic quotient 2-isogeny descent` | `source:75af80f0...`, `source:bbfbeae4...` |
| `summation polynomial first fall degree regularity` | `source:9b9d632e...` = KN-OPEN-002, `source:d845dc09...` = KN-LIT-024, `source:c6e5cf16...` = KN-LIT-005, `source:b7dad3cb...` = KN-LIT-7604, `source:461b6791...` = KN-LIT-7607 |

The `PUBLICATION_BLOCKED` 0-hit result is consistent with §B.3's open
provenance question: the owner-quoted lead was not found in the KB either.

The KB is structurally stale on this host (see REPORT.md §C.4): the served
catalog is local (`kbserve.py` pid 8159 → `/srv/research-kb/data/catalog.sqlite`,
910 MB, deployed 2026-12-06, read-only), the refresh CLI is not installed here,
the source roots point at the owner's Mac (`/Volumes/SSD990-2/...`) which is
not mounted or reachable, and the launchd daily job has not run since
2026-11-20. Refresh requires owner action on the Mac.

## Cited PRs (all verified via `gh`, see log below)

### isogeny-labs/crypto

| PR | state at re-verification (2026-12-10T05:46–05:54Z) | mergedAt | substance (as cited in REPORT.md) |
| --- | --- | --- | --- |
| #7603 | MERGED | 2026-12-10T04:42:34Z | episode for #7594 |
| #7609 | MERGED | 2026-12-10T04:44:24Z | assess additional prime-field ECDLP leads — 5 ranked lanes |
| #7611 | MERGED | 2026-12-10T04:59:35Z | pencil-discriminant toy protocol (dev p=127 NEGATIVE, holdout p=8191 inconclusive) |
| #7612 | MERGED | 2026-12-10T04:56:39Z | ecdb datasets panel close-out (merged without ci-green-at-merge) |
| #7613 | MERGED | 2026-12-10T04:53:28Z | smoothness-representation leads + no-go lemmas |
| #7565 | MERGED | 2026-12-10T04:42:38Z | cube-root goal 3: LA profiling (Markowitz fallback 97% of LA word-ops at p1511) |
| #7569 | MERGED | 2026-12-10T04:44:28Z | ordered frontier for native certification |
| #7571 | MERGED | 2026-12-10T04:45:13Z | genus-3 P2 toy gate ROUND 2 (increments 1–3, 43/43 tests) |
| #7617 | MERGED | 2026-12-10T05:00:17Z | lead discriminators executed |
| #7619 | MERGED | 2026-12-10T05:07:42Z | Richelot (2,2)-walk in split genus-2 classes (H-walk FALSE) |
| #7620 | MERGED (post-snapshot) | 2026-12-10T05:19:47Z | run additional prime-field ECDLP lead discriminators |
| #7621 | MERGED (post-snapshot) | 2026-12-10T05:19:03Z | autonomy episode for #7619 |
| #7622 | MERGED (post-snapshot) | 2026-12-10T05:17:30Z | Iteration 12 toy rank-saturation (D_sol 5/10/>12) |
| #5091 | OPEN (non-draft) | — | APS relation collection; native-ledger merge hold since Nov 23 |
| #6978 | MERGED | 2026-12-06T01:43:57Z | p+1 smoothness; changedFiles=0, additions=0, deletions=0 |
| #7628 | MERGED | 2026-12-10 | smoothness-representation content re-land (after #7613 merged with only the ACTIVE.md commit) |

### isogeny-labs/cryptanalysis

| PR | state | mergedAt | substance |
| --- | --- | --- | --- |
| #2559 | MERGED | 2026-12-10T04:35:25Z | extend xedni point lifting into verified EC relations (base main) — stack parent |
| #2561 | MERGED | 2026-12-10T04:53:12Z | rank-controlled Xedni relation lifting (base `opencode/xedni-lift-relations-20261209`, merge commit `612eff2d4f`) |
| #2566 | MERGED (post-snapshot) | 2026-12-10T05:17:41Z | attribute the 1/d! line to Nagao 2013/548; wire suite store pulls |

### isogeny-labs/ml-cryptanalysis

| PR | state | mergedAt | substance |
| --- | --- | --- | --- |
| #499 | MERGED (post-snapshot) | 2026-12-10T05:17:49Z | ML-S3-GENERAL-SHARPNESS: F64 shared-definition batch 01 receipt |

### isogeny-labs/workspace

| PR | state | substance |
| --- | --- | --- |
| #471 | OPEN (ready) | refutes D(m,2)=m+2 at m≥5; SWU-orbit-symmetric lead cheaply killed |
| #483 | OPEN (ready) | 432/432 cold E2E IC-vs-IC solves over 13..25 bits; lead atlas; 2 OPEN BINDING UMBRELLAS |
| #482 | OPEN (draft) | exotic smoothness sources; Õ(r^{3/4}) scaling, 1.94e12× norm collapse at 44 bits [pcc:unverified] |
| #485 | OPEN (draft) | accepted-coset solver audit; archived records bound nothing for m=4,6 |
| #477 | OPEN (draft) | heartbeat blocker: p+1 smoothness gate unmet (crypto #6978) |
| #470 | OPEN (draft) | pkm-tower D(8,3) owner-funded resolution, $150 cap, $0 spent |
| #474 | OPEN (draft) | lattice-hsm (LHSM-1) RTL simulation harness vs golden model |

### isogeny-labs/abelian-smoothness-prime-20261207

| PR | state | substance |
| --- | --- | --- |
| #1 | OPEN (draft) | Conjugation-NFS on T₂(F_p); CM census point-count smoothness FAILS at 256-bit |
| #2 | OPEN (ready) | CM smoothness table correction; 21/765 exact smooth vs 5/765 at u=3 |

### aburan28/envelope-simulator

| PR | state | substance |
| --- | --- | --- |
| #1 | OPEN (ready) | ECDLP/HECDLP scaffolds + secp256k1 proven facts |

### isogeny-labs/pqscan, isogeny-labs/pqcheck

| PR | state | substance |
| --- | --- | --- |
| pqscan #38 | OPEN (draft) | ci: review pull requests with cicheck on Fireworks |
| pqcheck #2 | OPEN (draft) | ci: review pull requests with cicheck on Fireworks |

## Cited repository paths

- `research/prime_field_lead_assessment_20261208/` — the renderer pattern this
  study's `render_report.py` follows (verified present).
- `src/cryptanalysis/pdp_split_fp.rs` — the pinned goal's point-splitting
  decomposition systems (verified present).
- `research/p256_isogeny_multigraph_64k_20261006/MANIFEST.json` — the only
  literal `publication_blocked` in the crypto tracked tree (verified present).
- `research/prime_field_smoothness_leads_20261209/` — the Dec-9 smoothness
  lead batch committed in crypto (PR #7585); nearest committed resolution of
  the `runs/ecdlp_smoothness_lead_assessment_20261209/REPORT.md` citation.
- `research/smoothness_representation_leads_20261210/` — the #7613/#7628
  representation note (four no-go theorems + screen).
- `cryptanalysis:research/gj_section_smoothness_20261209/REPORT.md` — the
  org-wide nearest neighbour for the unresolved citation (GitHub code search).
- `research/lead-streaming-harvest`, `lead-thue-chain`, `lead-exact-biclique`,
  `lead-rank-singlesolve-ext` — the earlier Dec-4 campaign branches cited in
  §B.2.

## gh verification log

Commands run from this worktree on 2026-12-10 (UTC), `gh` authenticated as
`aburan28`. Each PR was queried with
`gh pr view <n> --repo <owner/repo> --json number,title,state,isDraft,mergedAt,...`.

- **crypto merged window:** #7603 04:42:34Z, #7565 04:42:38Z, #7609 04:44:24Z,
  #7569 04:44:28Z, #7571 04:45:13Z, #7613 04:53:28Z, #7612 04:56:39Z, #7611
  04:59:35Z, #7617 05:00:17Z, #7619 05:07:42Z — all `MERGED`, all inside the
  stated 04:42–05:07 UTC window.
- **crypto open:** #5091 `OPEN`, `isDraft=false`.
- **crypto #6978:** `MERGED` 2026-12-06T01:43:57Z; `changedFiles=0`,
  `additions=0`, `deletions=0`. `git ls-tree -r --name-only origin/main | grep
  pplus1_smoothness_fp_ic` → no match (path absent on main).
- **post-snapshot merges:** #7620 05:19:47Z, #7621 05:19:03Z, #7622 05:17:30Z
  (all `MERGED`); cryptanalysis #2566 05:17:41Z, ml-cryptanalysis #499
  05:17:49Z (all `MERGED`).
- **cryptanalysis #2561:** `MERGED` 04:53:12Z, `mergeCommit=612eff2d4f`,
  `baseRefName=opencode/xedni-lift-relations-20261209` (i.e. #2559's head
  branch); #2559 `MERGED` 04:35:25Z base `main`. The source content listed
  #2561 as open/draft — recorded as an internal inconsistency (REPORT.md §0
  item 4).
- **workspace:** #471/#483 `OPEN` non-draft; #482/#485/#477/#470/#474 `OPEN`
  draft — all match the source content.
- **abelian-smoothness-prime-20261207:** #1 `OPEN` draft, #2 `OPEN`
  non-draft — match.
- **envelope-simulator #1:** `OPEN` non-draft — match.
- **pqscan #38 / pqcheck #2:** both `OPEN` draft, titles "ci: review pull
  requests with cicheck on Fireworks" — match.
- **publication_blocked:** `grep -rli publication_blocked` over the tracked
  tree → only `research/p256_isogeny_multigraph_64k_20261006/MANIFEST.json`;
  `git grep -l PUBLICATION_BLOCKED origin/main` → no match. Org-wide
  `gh search/code` for `ecdlp_smoothness_lead_assessment_20261209` → 0 exact
  matches (nearest fuzzy hit: cryptanalysis
  `research/gj_section_smoothness_20261209/REPORT.md`).

### Discrepancies found in the source content (corrections applied in REPORT.md)

1. crypto #7620/#7621/#7622 were open at the 05:10 UTC snapshot but merged
   05:17–05:19 UTC; recorded as post-snapshot merges.
2. cryptanalysis #2561 was already `MERGED` (04:53:12Z) — before the stated
   ~05:10 snapshot — yet listed under "open at assessment"; recorded.
3. cryptanalysis #2566 and ml-cryptanalysis #499 merged 05:17 UTC, just after
   the snapshot; recorded as post-snapshot merges.
4. The citation `runs/ecdlp_smoothness_lead_assessment_20261209/REPORT.md`
   does not resolve in any tracked tree; retained verbatim with a resolution
   caveat (REPORT.md §B.1, this file).