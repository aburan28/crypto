# Sources — tensor-framing ECDLP lead proposals

Proposals only. Nothing was measured and no `PCC-*` id was minted.

## Repository paths cited (`repo:path`)

| Path | What it supplied |
|---|---|
| `aburan28/crypto:research/transfer_audit_20261011/RESULTS_TABLE.md` | L1 closure evidence: `pairing:tate_mov_frey_ruck` priced at +253.4 bits vs matched rho on B-163, with boundary controls BN254 +3.2 and BLS12-638 -7.1, all "no weakness found in scope" `[pcc:unverified]` |
| `aburan28/crypto:research/class_group_bridge_lemma_20261202/THEORY.md` | L3 standing constraint: Lemma D(b) — under H7 (`r ∤ h(O)` for every `O`) every homomorphism `G -> Cl(O)` is trivial; and the GRH/JMV row classified "overhead only" |
| `aburan28/crypto:docs/ic/RESEARCH_ISOGENY_CONDUCTOR_GAP_20261007.md` | L3: JMV random self-reducibility within a fixed endomorphism ring, under GRH — the reason the horizontal direction is excluded |
| `aburan28/crypto:docs/ACTIVE.md` | L2 constraints: `LEAD-ICP-digit-presentation-solving-degree`, `MEAS-GB-CG-SUMMATION-DREG-UNDEFINED`, and the pinned goal's block-split panel `src/cryptanalysis/pdp_split_fp.rs` |

## Knowledge base

**KB unavailable: no `research-kb` MCP server in this runtime.** `kb_status`,
`search_knowledge` and `search_theorems` could not be run, so AGENTS.md
"Knowledge base first" is recorded as blocked, not satisfied — and that rule
names lead proposals explicitly. Direct search of the committed tree was
substituted; it covers this repository only, not crypto-autoresearcher,
cryptanalysis, crypto-lean, the archives or the paper collection. **A
novelty claim is therefore not available for any lead here**, and none is
made: L1 is stated as closed-with-evidence, and L2-L4 are stated as proposals
carrying named in-repo constraints rather than as untried ideas.

## Standing rules blocked in this runtime

| Rule | Status |
|---|---|
| AGENTS.md "Knowledge base first" | **blocked** — no `research-kb` MCP server in session |
| Lead atlas (`tools/lead_atlas.py --brief`, `knowledge/leads/ecdlp/`) | **blocked** — sibling crypto-autoresearcher checkout not present. AGENTS.md "Pointers" requires it *before* proposing a lead; recorded, not skipped silently |
| `conductor check` before edits | **blocked** — `conductor` not installed (`docs/CONDUCTOR.md`: hooks warn and let edits through) |
| `research-visuals` skill | **unavailable** — not loadable here; report + graph + PDF produced to the documented shape instead |
| Resume checkpoint, benchmark record, validation gate, leaderboard | **not applicable** — no experiment, no benchmark run, no row |
| `tools/lessons.py brief` | **run** — scope `research-assessment`; L-77b44d3fe205 applied (PR body linted before submission), L-1e09e78e395f applied (origin/main fetched before writing the session log) |

## Discrepancy found while opening PR #9

`docs/ACTIVE.md` cites PR numbers in the 7000s (#7586, #7674, #7665 and
others). This remote's pull requests run #1-#9: `gh api
repos/aburan28/crypto/pulls?state=all` returns #9 (this session's), #8, #7, #6,
#5 as the most recent. Those ACTIVE.md PR references therefore do not resolve
against `github.com/aburan28/crypto` and could not be resolved from this
session. Recorded rather than relied upon, per "sabotage is assumed": no claim
in this directory rests on any of them. Whether they belong to a different
remote or mirror is unresolved and is left for the owner.
