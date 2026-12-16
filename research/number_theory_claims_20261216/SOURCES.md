# Sources — December 2026 AI-claimed number theory results

Read-only assessment. No measurements were run and no `PCC-*` id was minted.

## External source

- **John Baez, "New Number Theory Results", Azimuth, 2026-12-13.**
  `https://johncarlosbaez.wordpress.com/2026/12/13/new-number-theory-results/`
  Retrieved 2026-12-16T00:24Z (stored copy). Reports claims published by
  OpenAI on 2026-12-11 with AI-generated preprints, some reported as
  Lean-verified `[pcc:unverified]`. The post is a report of claims, not a verification of them,
  and its author records doubt about the underlying framework. Secondary
  references named inside the post and not independently checked here:
  Terza, *Communications in Algebra*, 2008 (C3); Apéry 1978 and a 2026
  Fauzan claim (C5 background); Alpöge (C6 method context); Edo, an
  unrefereed AI-written introduction to "arithmetic tensor geometry", which
  the post explicitly does not recommend.

## Knowledge base

**KB unavailable: no `research-kb` MCP server in this runtime.** `kb_status`,
`search_knowledge` and `search_theorems` could not be run. Standing rule
AGENTS.md "Knowledge base first" is therefore recorded as blocked, not
satisfied. Substitution used instead, and its limits: direct search of the
committed tree, which covers this repository only and not
crypto-autoresearcher, cryptanalysis, crypto-lean, the archives or the paper
collection. A miss below is not evidence of absence anywhere outside
`aburan28/crypto`.

Searches run in place of the KB:

- `grep -rIl --include=*.md -E '\b(GRH|generalized Riemann|ERH)\b' docs research`
  — 20+ files, 164 `GRH` occurrences.
- Targeted context extraction on the four substantive hits below.

## Repository paths cited (`repo:path`)

| Path | What it supplied |
|---|---|
| `aburan28/crypto:research/class_group_bridge_lemma_20261202/THEORY.md` | The JMV GRH dependency (hypothesis table row `GRH`, classified "overhead only"; §"Under GRH" degree bound $B=(\log\|D\|)^{2+\delta}$; §"Known gaps" item 5 recording the unpriced smoothing step and the $\sqrt q$ unconditional variant, and that the lower bound does not use Cor. S2) |
| `aburan28/crypto:docs/ic/RESEARCH_ISOGENY_CONDUCTOR_GAP_20261007.md` | JMV ASIACRYPT 2005 random self-reducibility within a fixed endomorphism ring, under GRH |
| `aburan28/crypto:docs/guides/P256_PROPERTIES.md` | P-256 class number interval $123.74 \le \log_2 h \le 131.54$ under GRH (Lamzouri–Li–Soundararajan 2015) |
| `aburan28/crypto:research/split_prime_ecdlp_20261107/README.md` | JMV cited for expander walks over small split $\ell$ under GRH |
| `aburan28/crypto:docs/ACTIVE.md` | R3-L4 Block Wiedemann SpMV pass counts quoted in §4 `[pcc:unverified]` |

## Standing rules recorded as blocked in this runtime

| Rule | Status |
|---|---|
| AGENTS.md "Knowledge base first" | **blocked** — no `research-kb` MCP server in session |
| Curve database lookups (`ecdb` MCP) | **not required** — no curve facts asserted |
| `conductor check` before edits | **blocked** — `conductor` not installed in this runtime (`command -v conductor` empty); per `docs/CONDUCTOR.md` the hooks warn and let edits through |
| Lead atlas (`tools/lead_atlas.py --brief`) | **blocked** — sibling crypto-autoresearcher checkout not present in this session |
| `research-visuals` skill | **unavailable** — `isogeny-labs/workspace:.agents/skills/research-visuals/SKILL.md` not loadable here; report + graph + PDF produced to the documented shape instead |
| Resume checkpoint, benchmark record, validation gate | **not applicable** — no experiment, no benchmark run, no leaderboard or `benchmarks/` row |
| `tools/lessons.py brief` | **run** — scope `research-assessment`, 27 live lessons; L-1e09e78e395f (same-day session log: fetch `origin/main` and append) and L-c8247bd5ac36 (push work commits before `gh pr create`) applied |
