# Cross-lane PR and lead assessment, December 9–10 2026

**Assessment date:** 2026-12-10 (UTC). PR inventory verified via `gh` on 2026-12-10 around 05:10 UTC (parent-session snapshot); re-verified against `gh` by this session at 2026-12-10T05:46–05:54 UTC.
**Assessment base:** `isogeny-labs/crypto` `origin/main` at `2705d7a2dd` (merge of PR #7628), the point this branch was cut from.
**Standing:** synthesis/assessment only. No new experiment, theorem, PCC claim, benchmark row, leaderboard row, or scoreboard update is supplied. No new `PCC-*` id is minted. Every lab number quoted from another PR, run, or note remains that producer's assertion and is tagged `[pcc:unverified]` here unless a signed PCC standing is named.
**Companions:** [SOURCES.md](SOURCES.md) carries the research-kb receipt and every cited PR/path plus the verification log. [LEAD_MAP.svg](LEAD_MAP.svg) is the one explanatory diagram (three clusters converging on the decomposition-oracle bottleneck, with measured wins and open umbrellas). [REPORT.pdf](REPORT.pdf) is the report plus the diagram in one document. [README.md](README.md) is the rebuild instructions.

---

## 0. Verification of this assessment

The parent-session content for this assessment was checked against `gh` before committing, per the standing rule that every PR number/state claim is verified and anything stale is corrected. The verification log, with exact commands and observed states, is in [SOURCES.md](SOURCES.md) §"gh verification log". Summary of what was confirmed and what changed since the 05:10 UTC snapshot:

**Confirmed as stated** (states observed at 2026-12-10T05:46–05:54 UTC):

- The ten merged `isogeny-labs/crypto` PRs (#7603, #7609, #7611, #7612, #7613, #7565, #7569, #7571, #7617, #7619) are all `MERGED`, with `mergedAt` timestamps inside the stated Dec-10 04:42–05:07 UTC window (earliest #7603 04:42:34Z, latest #7619 05:07:42Z).
- crypto #5091 is `OPEN`, non-draft, "APS relation collection: partials, recursive joins, shared targets and learned p…".
- crypto #6978 is `MERGED` at 2026-12-06T01:43:57Z with `changedFiles=0`, `additions=0`, `deletions=0`, and `research/pplus1_smoothness_fp_ic_20261206/` is absent from `origin/main` — the "merged EMPTY" claim is confirmed.
- cryptanalysis #2559 is `MERGED` (04:35:25Z, base `main`) — the stack parent of #2561.
- workspace #471 (`OPEN`, ready), #483 (`OPEN`, ready), #482 (`draft`), #485 (`draft`), #477 (`draft`), #470 (`draft`), #474 (`draft`); abelian-smoothness-prime-20261207 #1 (`draft`) and #2 (`OPEN`, ready); aburan28/envelope-simulator #1 (`OPEN`, ready); isogeny-labs/pqscan #38 and isogeny-labs/pqcheck #2 (both `draft`, titles "ci: review pull requests with cicheck on Fireworks").
- `research/p256_isogeny_multigraph_64k_20261006/MANIFEST.json` exists and contains the literal string `publication_blocked`; it is the only case-insensitive `publication_blocked` match in the crypto tracked tree, and no uppercase `PUBLICATION_BLOCKED` occurs anywhere tracked on `origin/main` — consistent with the provenance question in §B.3.
- `src/cryptanalysis/pdp_split_fp.rs` and `research/prime_field_lead_assessment_20261208/` exist.

**Corrections / state changes since the 05:10 UTC snapshot** (recorded, not silently applied):

1. crypto #7620 ("Run additional prime-field ECDLP lead discriminators") — listed open/draft; now `MERGED` 2026-12-10T05:19:47Z.
2. crypto #7621 ("Record autonomy episode for merged PR #7619") — listed ready/dirty; now `MERGED` 2026-12-10T05:19:03Z.
3. crypto #7622 ("Iteration 12: toy rank-saturation measurement (partial alpha>0 evidence)") — listed ready/blocked; now `MERGED` 2026-12-10T05:17:30Z.
4. cryptanalysis #2561 ("Test rank-controlled curves for Xedni relation lifting") — listed under "open at assessment" as draft/stacked on #2559; in fact `MERGED` 2026-12-10T04:53:12Z (merge commit `612eff2d4f`, base `opencode/xedni-lift-relations-20261209`, i.e. #2559's head branch). This is an internal inconsistency in the source content: #2561 merged inside the 04:42–05:07 window yet was listed as open, and it had merged before the stated ~05:10 snapshot.
5. cryptanalysis #2566 ("research: attribute the 1/d! line to Nagao 2013/548 and wire suite store pulls") — listed open; now `MERGED` 2026-12-10T05:17:41Z (after the snapshot, so open at snapshot time).
6. ml-cryptanalysis #499 ("ML-S3-GENERAL-SHARPNESS: F64 shared-definition batch 01 receipt") — listed open; now `MERGED` 2026-12-10T05:17:49Z (after the snapshot).
7. The citation `runs/ecdlp_smoothness_lead_assessment_20261209/REPORT.md` does not resolve in the crypto or workspace tracked trees (org-wide code search returns no exact match). The Dec-9 smoothness assessment committed in crypto is `research/prime_field_smoothness_leads_20261209/` (PR #7585), with the representation follow-up `research/smoothness_representation_leads_20261210/` (PR #7613, content re-landed as #7628); the org-wide nearest neighbour is `cryptanalysis:research/gj_section_smoothness_20261209/REPORT.md`. The original citation is retained verbatim in §B.1 and the resolution caveat is recorded in SOURCES.md.

The practical effect of items 1–6 is that the "open at assessment" set has largely drained: of the PRs listed open at the snapshot, #7620/#7621/#7622/#2566/#499 merged within about ten minutes of it, and #2561 had already merged. The assessment below is therefore written as a snapshot assessment with the post-snapshot merges noted, so the lead-cluster analysis (which is about the work, not the PR bookkeeping) stands on its own.

---

## A. PR inventory assessment

*Merged during Dec 10 04:42–05:07 UTC (`isogeny-labs/crypto`), with each PR's substance as reported by its body/diff (all lab numbers `[pcc:unverified]`):*

- **#7603** — episode record for #7594 (autonomy episode; bookkeeping).
- **#7609** — assess additional prime-field ECDLP leads. Five ranked lanes: split-graph triangular/FGLM, GAG presentation, isogeny-transported relation production, automorphism-equivariant PKM, generalized-Jacobian sections + height/lattice lifting. Reconciles the 15-lead and 12-lead Dec-9 batches.
- **#7611** — pencil-discriminant toy protocol: development `p=127` NEGATIVE for the shared-factor relation inverse, holdout `p=8191` inconclusive, 0 exact relations — positive closure not established.
- **#7612** — ecdb datasets panel close-out; merged without ci-green-at-merge (checks still running at merge).
- **#7613** — smoothness-representation leads + no-go lemmas: homomorphic compression loses the witness; a representation must be injective on the relevant sumset or carry a certificate. (Content re-landed as #7628 after #7613 merged at 04:53 with only the `ACTIVE.md` commit — see the session-log entry at 05:31:48Z.)
- **#7565** — cube-root goal 3: LA profiling refutes the W8-retries hypothesis — Markowitz fallback is 97% of LA word-ops at `p1511`; next: fallback counts at `p383/661/1009`.
- **#7569** — ordered frontier for native certification.
- **#7571** — genus-3 P2 toy gate ROUND 2: increments 1–3 landed — native P1-chain reproduction, `J(C)(F₄₇)` group law + kernel, `Jac(X)(F₄₇)` group law, order 90523, planted-pair recoveries; increment 4a `F_{p^28}` tower + frozen theta tables; 43/43 tests.
- **#7617** — lead discriminators executed.
- **#7619** — Richelot (2,2)-walk in split genus-2 classes, toy primes `p=5,7,11,13`: H-walk FALSE — the first step usually dies on "no `F_p`-rational quadratic splitting of `f`"; 13/80 even-sextics at `p=11` had a `Δ=0` kernel.

*Open at assessment time (with post-snapshot state from §0):*

- crypto **#7620** — draft, DIRTY — lead discriminators execution. *Post-snapshot: merged 05:19:47Z.*
- crypto **#7621** — ready, DIRTY — episode for #7619. *Post-snapshot: merged 05:19:03Z.*
- crypto **#7622** — ready, BLOCKED — Iteration 12 toy rank-saturation: `D_sol` 5/10/>12 at `t=2/3/4` on `f_elim`; naive x-only S₃ candidate failed zero test on 200 triples over `F₁₇`; `b≠0` normalization unidentified. *Post-snapshot: merged 05:17:30Z.*
- crypto **#5091** — ready, UNKNOWN — APS relation collection, open since Nov 23 under an explicit "KEEP AUTO-MERGE OFF / DO NOT MERGE" native-ledger hold; stale, needs owner decision. *Still open at re-verification.*
- cryptanalysis **#2561** — draft, stacked on #2559 — rank-controlled Xedni relation lifting: does higher Mordell–Weil rank increase lift availability or reduce certified relation yield? *Post-snapshot: merged 04:53:12Z (see §0 item 4).*
- cryptanalysis **#2566** — 1/d! ledger attribution to Nagao 2013/548. *Post-snapshot: merged 05:17:41Z.*
- ml-cryptanalysis **#499** — F64 shared-definition batch receipt. *Post-snapshot: merged 05:17:49Z.*
- workspace **#471** — ready — refutes `D(m,2)=m+2` at `m≥5` via pigeonhole-hang diagnosis; `D(4,3)=7==null7`; SWU-orbit-symmetric bit-identical to plain-smallx-symmetric at 112 solves — that lead is cheaply killed.
- workspace **#483** — ready — 432/432 cold E2E IC-vs-IC solves verified over 13..25 bits; lead atlas: of 155 `LEAD-*` records, 97 out-of-scope, 54 foreclosed, 2 composable umbrellas, 2 OPEN BINDING UMBRELLAS: pkm-tower `m≥8` and small-height-lift Theorem X.
- workspace **#482** — draft — exotic smoothness sources, claims `Õ(r^{3/4})` scaling and `1.94e12×` norm collapse at 44 bits, all `[pcc:unverified]`.
- workspace **#485** — draft — accepted-coset solver audit found an evidence obstruction: archived records bound nothing for `m=4,6`.
- workspace **#477** — draft — heartbeat blocker: `p+1` smoothness gate unmet.
- workspace **#470** — draft — pkm-tower `D(8,3)` owner-funded resolution, $150 cap, $0 spent, launch package ready.
- workspace **#474** — draft — lattice-hsm RTL.
- abelian-smoothness-prime-20261207 **#1** — draft — Conjugation-NFS on `T₂(F_p)`: smoothness in the 2-dimensional lattice-pair relation set; CM census: point-count smoothness FAILS at 256-bit, 0 hits at `u=4 B=2^64` — the "make `#E(F_p)` smooth" program is dead at crypto scale.
- abelian-smoothness-prime-20261207 **#2** — ready — CM smoothness table correction: sample-rate reversal, 21/765 exact smooth vs 5/765 original flags at `u=3`; Wilson intervals recomputed.
- aburan28/envelope-simulator **#1** — ECDLP/HECDLP scaffolds + secp256k1 proven facts.
- pqscan **#38** / pqcheck **#2** — CI cicheck review plumbing.

---

## B. Lead-cluster assessments

### B.1 Smoothness cluster

Sources: workspace #482/#483, the abelian-smoothness-prime repo, crypto #7613, and `runs/ecdlp_smoothness_lead_assessment_20261209/REPORT.md` *(citation retained as given; this exact path does not resolve in the tracked trees — see SOURCES.md; the committed Dec-9 assessment in crypto is `research/prime_field_smoothness_leads_20261209/`, PR #7585, with the representation follow-up `research/smoothness_representation_leads_20261210/`, PR #7613/#7628)*.

The Dec-9 assessment of the three proposed smoothness leads — two-puncture UFD with Miller-unit valuation Φ_G; generalized-Jacobian Rosenlicht sections τ_d with S_d/Dickman–Buchstab smoothness and the `o(r^{1−d/2})` 1D canonical-section cardinality obstruction; Deuring/Frobenius-kernel 4D fractional lattices — found **NONE** has a verified construction-specific smoothness result. The `1/d!` figure is a fixed-degree large-field limit, not a Dickman probability. `[pcc:unverified]`

Ordering given by that assessment: UFD first (clearest verified structure: the class group of the coordinate ring of `U = E − {O, G}` is `E(F_q)/<G>`, UFD iff G generates; the isogeny norm identity was verified exhaustively on 10,201 toy pairs), GJ second, lattice third. `[pcc:unverified]`

Key negative: point-count smoothness fails at 256-bit (abelian-smoothness-prime #1: CM census point-count smoothness FAILS at 256-bit, 0 hits at `u=4 B=2^64`; the "make `#E(F_p)` smooth" program is dead at crypto scale). `[pcc:unverified]`

Key open: a representation of smoothness between EC points, with the #7613 no-go lemmas as constraints. The #7613/#7628 representation note sharpens this into four no-go theorems and a measured screen, and replaces "find a representation" with the operational target `T_D ≤ N^((m−2)/(2m))/m!` (see `research/smoothness_representation_leads_20261210/README.md`). `[pcc:unverified]`

### B.2 Summation-polynomial cluster

- **KN-OPEN-002** is open: prime-field DReg/FFD growth of summation systems is the measurable open question.
- **KN-LIT-7604**: Weil descent of S₃ over ordinary binary curves has FFD=2 via a structural group morphism — and notes the morphism CAN speed up relation generation. NOT implemented in any lane.
- **KN-LIT-7607**: last-fall-degree machinery; the FFD assumption is unsafe in general.
- **KN-LIT-024**: FFD = m²−m+1, improving m²+1; supports the FFD picture but not the FFD≈DReg heuristic.
- Semaev cubic-Boolean splitting claim `2^(c√(n ln n))`, `c≈1.69`, whose "several FIPS binary curves fall faster than Pollard" conclusion does not hold under the weaker assumption (revision).

The current pinned goal (DReg=FFD point-splitting encodings over `F_p`, `src/cryptanalysis/pdp_split_fp.rs`) is structurally blocked: over `F_p` the field equation `x^p − x` has degree `p`, so the last-fall machinery does not port; `LEAD-ICP-digit-presentation-solving-degree` forecloses a bounded fall degree for digit-presented systems. (These constraints are restated in the pinned goal in `docs/ACTIVE.md`.)

The only measured prime-field invariant so far is #7622's rank growth (`D_sol` 5/10/>12), measured on the wrong object (`f_elim` envelope, not reduced S₃). `[pcc:unverified]`

Earlier Dec-4 campaign branches: `research/lead-streaming-harvest` (m=4 slope 0.6208 vs pred 0.625 PASS), `lead-thue-chain` (signed Thue gadget 1.25b lower slope), `lead-exact-biclique` (rho 1.00–1.05 flat), `lead-rank-singlesolve-ext` (single-solve turn-on at a≈0.19–0.20). `[pcc:unverified]`

### B.3 Arithmetic-geometry cluster

(elliptic quotients, 2-isogeny descent, rational-point classification)

The lab's **BEST measured ECDLP win** is the weak-elliptic-class cover route (Joux–Vitse/GHS genus-3 covers over `F_{p^6}`): S/rho 0.003× at `p=1823` (subgroup `2^63`), class: accounting/measurement — but confined to class membership (walk to a weak representative ~1% of the route at `p≥1009`; ~63% of sampled full-2-torsion curves in such classes admitted; square-class branch corrections; genus-25/161 compositum covers; degree-10/14 controls). `[pcc:unverified]`

Related recent work:

- LFD-ECC2K130-JACOBIAN program (`lfd-summation-systems` #497–#521, all closed Dec 8–10; #503: conditional optimal quotient `d ∣ −s₁₃₁ = 22283658519494248867`, prime divisors ≥523; general realization and both Prym configurations OPEN). `[pcc:unverified]`
- workspace #68 genus-2 elliptic-quotients notebook (15-pairing test, split-Jacobian identity 43/43 primes, a (3,3)-split family the pairing test cannot see). `[pcc:unverified]`
- crypto #7619 Richelot-walk negative (rational splitting is the obstruction). `[pcc:unverified]`
- cryptanalysis #2561 + crypto #7622 (rational-point availability ↔ certified relation yield, alpha threshold a≈0.19–0.20). `[pcc:unverified]`

**Open provenance question.** The owner-quoted lead ("PUBLICATION_BLOCKED — December 9, 2026… genus-10… Hasse failures in square-clas…") was NOT found in any accessible source (searched: all local checkouts, `origin/main`, org issues/PR bodies+comments, GitHub code search, research-kb, remote lead branches, the crypto-autoresearcher checkout which has VLT1-encrypted files). The only literal `publication_blocked` in the org is `research/p256_isogeny_multigraph_64k_20261006/MANIFEST.json` (Oct 6, S3 artifact-publication block). This session re-confirmed on the crypto side: no uppercase `PUBLICATION_BLOCKED` anywhere tracked on `origin/main`, and the single case-insensitive `publication_blocked` match in the tracked tree is that MANIFEST.json. The lead is listed as an open provenance question; its full org-wide search scope is the parent session's, not independently reproducible here.

---

## C. Cross-cutting gaps (the assessment's thesis)

**C.1 Three independent programs are converging on ONE missing primitive — a non-generic decomposition/smoothness oracle for prime fields** (the pinned "r^(1/5) faster than k-SUM" goal; rounds 1–2 found no mechanism) — and have never been put head-to-head: structural smoothness representations (UFD/GJ/lattices/T₂ Conjugation-NFS), descent/elliptic-quotient arithmetic geometry, and summation-polynomial structure live in different repos with different instruments and no charged comparison. Lead generation is outpacing the race to the same goalpost.

**C.2 The weak-class trap.** The best measured win is framed as class-membership certification, not as a relation generator on general ordinary curves; the generalization machinery is exactly the elliptic-quotient/descent cluster, and #7619 names the obstruction (`F_p`-rational splitting).

**C.3 Summation polynomials.** Pivot the measured invariant from fall-degree (structurally blocked on `F_p`) to rank-saturation (the one growing measured quantity), fix its instrument (#7622's broken S₃), and implement the KN-LIT-7604 morphism-as-relation-generator idea (nobody has).

**C.4 Process leaks.**

- Two open binding umbrellas (pkm-tower `m≥8` — the $150/256GB decisive cell funded-unspent in workspace #470; small-height-lift Theorem X) gate the whole pure-IC program.
- crypto PR #6978 (p+1 smoothness) merged EMPTY on 2026-12-06 (`changedFiles=0`; branch and main both lack `research/pplus1_smoothness_fp_ic_20261206/`) so workspace #477's gate is genuinely unmet — the study must be re-run or the line formally retired. (Verified this session: `changedFiles=0`, `additions=0`, `deletions=0`, path absent on `origin/main`.)
- **research-kb is stale, and the staleness is structural, not just a missed refresh.** The findings below were verified on this host on 2026-12-10 (OpenCode session) and replace the earlier one-line note:
  1. The served catalog is LOCAL on this host: `kbserve.py` (pid 8159) serves `/srv/research-kb/data/catalog.sqlite` (910 MB, deployed 2026-12-06, read-only, `--immutable`) at `http://localhost:8765/mcp`. Content revision `d47bbc4827ae4884b5df841f6110b2f2`, `last_refresh` `2026-11-20T01:04:31Z`, `hybrid_current=false` (lexical BM25 only).
  2. The refresh CANNOT run from this host: (a) the refresh CLI (`research-kb`) is not installed here — only `kbserve.py` is in `/opt/research-kb`; (b) the research-kb software and the `knowledge/` atlas in the local crypto-autoresearcher sparse checkout are VLT1-encrypted (AES-SIV + AWS KMS, lab vault per `tools/vault/README.md`), the vault smudge filter is not configured in that clone, there is no prebuilt vault binary, and KMS access is unverified (`aws sts get-caller-identity` returned empty); (c) all authoritative source roots in `/srv/research-kb/sources.toml` point at `/Volumes/SSD990-2/...` (the owner's Mac), which is not mounted here; (d) the Mac is not reachable from this host (no ssh config); (e) a local refresh would additionally be missing the Mac-only sources (`crypto-slides`, `research-pdfs`, `openai-math`, `anthropic-formal-math`, `cogentic-papers`, `algorithm-frontier`, `web-sources`), so swapping in a locally-built catalog would drop them.
  3. The launchd "daily" refresh job appears broken: last refresh 2026-11-20 — 19 days stale at assessment time, despite the daily job.
  4. Owner action needed: on the Mac, diagnose the launchd job (`scripts/launchd/` in `work/research-kb`), run `research-kb refresh` there, then redeploy the catalog to this host the way the 2026-12-06 deployment was done (or point local `kbserve` at the refreshed catalog). Until then, December records are absent from KB novelty checks and the KB receipt must keep saying "stale, committed files take precedence".
  5. Interim mitigation that works: the live MCP endpoint still answers queries (used for this assessment); queries are lexical-only and November-20-and-earlier.
- journal/ACTIVE collisions create a standing DIRTY-PR tax.
- #5091 needs a merge-hold decision.

---

## D. Recommended next moves (in order)

(a) **Freeze one shared toy-instance set and run the three-way charged comparison** (structural vs descent vs generic k-sum oracle) — converts fragmentation into one ratchet.

(b) **Fix the S₃ `b≠0` normalization and re-measure rank saturation on the reduced system** (unblocks the alpha program).

(c) **Resolve #6978:** re-run the p+1 consolidation study or formally retire it.

(d) **Refresh the KB** — per §C.4, this requires owner action on the Mac (diagnose the launchd job, run `research-kb refresh`, redeploy the catalog), because the refresh cannot be run from this host.

---

*All lab numbers in this report are `[pcc:unverified]` unless a signed PCC standing is named. This assessment adds no measurement, curve identity, factor base, candidate, transfer certificate, or validation-state transition; it therefore does not change the boundary ledger, IC leaderboard, progress timeline, scoreboard, lab browser, benchmark index, or ecdb source files.*