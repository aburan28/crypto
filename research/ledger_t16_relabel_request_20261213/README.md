# Ledger fix T16: Coordinator-ready relabel request

**Date.** 2026-12-13. **Branch** `claude/practical-shannon-4hsegr`, crypto PR #8058.
**Origin.** `RESEARCH_IC_LEADS_ASSESSMENT_20261018.md` task row T16, "autoresearcher ledger
corrections (artefact rejections, `s4_expr` propagation, corpus contradictions)", open since
2026-10-18 with the gate "needs `/coordinate`; not delegated here". Re-raised as an open thread by
the Dec-12 ECDLP index-calculus lead stack-rank (`isogeny-labs/workspace#736`, merged `6967f453`;
`ADVOCATE.md` row 20, `HISTORY.md` item 16).

**Standing.** Nothing here is a measurement. Every defect attribution below is quoted from
`RESEARCH_IC_LEADS_ASSESSMENT_20261018.md` §1 and carries that document's standing, which is
analysis over the committed record, not a verified claim: treat each as `[pcc:unverified]`. The
upstream ledger entries themselves **could not be read in this session** (see §3), so no row below
has been checked against the record it asks to change. The Coordinator must confirm each against
the ledger before applying it.

**This banks no gain.** The success criterion states in terms that "Relabelling and
accounting changes are not improvements". Applying T16 banks no gain; it removes five provisional
negatives from the program's kill set so they can be re-measured or left honestly open.

---

## 1. What the relabel is

Five rows were recorded as refuted or negative on grounds that were an instrument or process
defect rather than a measurement. The request is to move each from a refuted/negative standing to
**not measured**, keeping the original record and its run ids intact and adding the defect as the
reason, so that no later reader cites the row as evidence of a closed mechanism.

| # | row | defect recorded in the Oct-18 §1 kill table | current standing | requested standing |
|---|:--|:--|:--|:--|
| 1 | `H-TTN-001` (tensor-train / tensor-network contraction of the Semaev resultant tree) | "lossy truncation" | rejected | not measured — scope-limited; the asymptotic bond-rank growth law stays open |
| 2 | `H-EQJ-001` | "a dropped 152σ row collapse" | rejected | not measured |
| 3 | `H-STR-002` | "missing evidence (`run_ids: []`)" | rejected | not measured — no evidence attached |
| 4 | `H-GFPN-9a29be` (EcGFp5 symmetrisation) | killed by `RLIMIT_AS` | killed | not measured — no m = 5 degree was measured |
| 5 | `H-ICPERF` Macaulay2 column | killed by "a `.m2` parse bug" | negative | not measured — parse failure, not a timing |

Two further parts of T16 are named in the same row and are **not** specified here, because neither
could be inspected from this session:

- **`s4_expr` propagation.** `research/ic_leads_review_20261018/README.md` §2.3 records
  `KN-OPEN-5b3a08` (`harness/semaev.py` `s4_expr` bug, whole-curve sampling) as possibly
  contaminating **21 archived runs**, with "no audit found". The request is for that audit to be
  run and its result recorded per run, not for a blanket relabel.
- **Corpus contradictions.** Named in the T16 row with no enumeration in this repository.

## 2. Why each relabel is the conservative move

A refuted standing asserts that the mechanism was tested and failed. For these five rows the
instrument failed instead, so the assertion is stronger than the evidence in a direction that
closes work. The lab has one precedent decided the same way and it is the sharpest available: the
plain-XL refutation-degree ladders were themselves withdrawn as "measured with the wrong
instrument", after MutantXL closure refuted the same 92 draws at degree 3–4 where plain XL needed
5–7 on all 20 testable cells. A relabel costs nothing and is reversible on evidence; leaving a
provisional negative in the kill set is neither.

Relabelling is not reopening. Row 1 in particular stays closed in its tested scope:
`research/summation_polynomial_alternatives_20261130/notes/internal_prior_art.md` line 82 already
reads H-TTN-001 as a **scoped negative** whose "asymptotic bond-rank growth law remains open", and
records the committed bond ranks χ = 3, 6, 15, 45 at d = 2, 4, 8, 16 against the review's
"DRAMATICALLY low-rank" reading. That entry is the model for the wording asked for here.

## 3. Why this is a request and not a change

Two independent gates, both checked on 2026-12-13:

1. **Authority.** The T16 row's own gate is `/coordinate`. The crypto-autoresearcher Coordinator
   is the only approver of a ledger change; no agent session may write that ledger.
2. **Readability.** `ledger.json` in `isogeny-labs/crypto-autoresearcher` returns VLT1 vault
   ciphertext through the GitHub contents API — 4,855 bytes, base64-wrapped, magic `VLT1` — and no
   decryption key is present in an agent session. The lead atlas under `knowledge/leads/ecdlp/` is
   vault ciphertext in a cloud checkout for the same reason (201 files, 3 readable), as recorded in
   workspace#736 `METHOD.md`. So the rows cannot be read here, let alone edited.

Consequently this document specifies the change and stops. Nothing in the autoresearcher repository
was modified by the PR that adds it.

## 4. What was audited in this repository, and needed no change

T16's local half was checked and is already correct — there was no propagated mislabel in `crypto`
to fix:

- `RESEARCH_IC_LEADS_ASSESSMENT_20261018.md` §1 lines 59–60 already read these rows as "never
  measured as stated" and "infrastructure artefacts recorded as negatives", both tagged T16.
- `research/ic_leads_review_20261018/README.md` §2.3 already reads H-GFPN-9a29be as "Open, not
  dead", groups H-STR-002 with "Negatives whose ground was process or infrastructure, not
  measurement", and at line 221 already recommends listing them "so they stop being cited as
  results".
- `docs/ic/factor-base-encyclopedia/README.md` A3 already records that H-STR-002's early 0.011
  cost ratio "disappeared once the appended rows were removed".
- `research/summation_polynomial_alternatives_20261130/notes/internal_prior_art.md` line 82 reads
  H-TTN-001 as a scoped negative with the growth law open.
- `pcc/ledger.jsonl` contains none of the five rows, so no pcc claim depends on them.

The one local gap was the T16 row itself, which read a bare "pending" with no blocker: it now
records both gates and points here.

## 5. For the Coordinator

Apply §1 rows 1–5 as standing changes with the defect as the reason, preserving each original
record and its run ids; run the `s4_expr` audit over the 21 archived runs named in
`KN-OPEN-5b3a08` and record the outcome per run rather than relabelling them as a block; and
enumerate the corpus contradictions before deciding them. Report the result by its ledger ids; per
`isogeny-labs/knowledge` AGENTS.md "No write-back", a decision taken there does not edit any
contract, and nothing in this document should be read as approving one.

## 6. Sources checked

`research-kb` was not reachable from this session (the MCP server is not connected and
`scripts/research-kb` finds no executable), and the crypto Dec-10 cross-lane assessment records the
catalog as stale since 2026-11-20, so the skill's fallback was used: the repository paths below were
read directly. No novelty or "not tried" claim is made anywhere in this document.

| repo:path | what it supplied |
|:--|:--|
| `crypto:RESEARCH_IC_LEADS_ASSESSMENT_20261018.md` §1 l.59–60, §4 row T16 | the five rows, their recorded defects, and T16's scope and gate |
| `crypto:research/prime_s5_small_root_leads_20261028/README.md` §0 item 1, §3 table | `δ ≈ 1/313` at dim 4845, `δ ≈ 1/35.5` at dim 969, and that `1/80` is asymptotic and unmeasured |
| `crypto:research/ic_leads_review_20261018/README.md` §2.3 l.103–118, l.221 | H-GFPN-9a29be "Open, not dead"; the process/infrastructure grouping; `KN-OPEN-5b3a08` and the 21 archived runs |
| `crypto:docs/ic/factor-base-encyclopedia/README.md` A3 l.661 | H-STR-002's 0.011 ratio disappearing with the appended rows |
| `crypto:research/summation_polynomial_alternatives_20261130/notes/internal_prior_art.md` l.82 | the scoped-negative wording for H-TTN-001 and its committed bond ranks |
| `crypto:research/summation_polynomial_alternatives_20261130/SURVEY.md` l.162 | `1/80` already described as a derived limit with only `S₃` measured |
| `crypto:pcc/ledger.jsonl` | none of the five rows appears; no pcc claim depends on them |
| `workspace#736` `ADVOCATE.md` row 20, `HISTORY.md` item 16, `METHOD.md` | the re-raise, the MutantXL precedent, and the vault-ciphertext finding |
| `isogeny-labs/crypto-autoresearcher:ledger.json` (GitHub contents API) | VLT1 ciphertext, 4,855 bytes — the blocker in §3 |
