# AUDIT — identifying the "frized cube root algorithm"

Date: 2026-12-14T22:21Z (from `date -u`). Subagent run; all numbers `[pcc:unverified]`.
Scope: read-only. No repo edits, no commits, no pushes, no cloud.

## Bottom line

**"frized" is not an established term.** It appears in no PR, no branch text, no local
note, and no public literature (searches logged below). It is best read as a garbling
(typo/mis-transcription). The term is **ambiguous**; I do not claim certainty about the
intended referent. Ranked candidate interpretations with evidence follow. The single
most plausible reading in context is the isogeny-labs **prime-field cube-root ECDLP
campaign** (the "frozen" m=6 index-calculus / decomposition-oracle line, PRs #7708 /
#7867 / workspace #354); if a *published* algorithm was meant, the only real candidate
is **Bernstein–Lange, ePrint 2012/458** — the only published cube-root-exponent DLP
algorithm, explicitly called "the only known 'cube root on F_p'" by the repo's own
PR #7809.

## Searches performed (negative results first)

| Search | Scope | Result |
|---|---|---|
| `gh search prs` "frized" / "frizzed" / "frieze" | isogeny-labs/crypto, isogeny-labs/workspace | 0 hits |
| `git grep -i "friz"` | crypto `origin/main`, branch `origin/research/prime-field-cube-root-leads-20261211` | only coincidental base64 substrings inside `RAW_EVIDENCE.tar.xz.b64` blobs (checked: e.g. `GfRiz`, `ZriZ`); no readable text hit |
| `grep -ri "friz"` | `~/ic-work`, `~/isogeny-workspace` (`*.md`) | 0 hits |
| web: `"frized" cube root algorithm discrete logarithm` | public | no such algorithm; only unrelated cube-root-DLP hits |
| web: `Frieze algorithm cube root elliptic curve discrete logarithm` | public | no Frieze cube-root algorithm; Frieze appears only in random-matrix-rank literature |

Branch/PR inventory (crypto repo, `git fetch`ed 2026-12-14): cube-root lanes exist at
`origin/opencode/prime-field-cube-root-20261210` (#7708, head `483874d0`),
`origin/research/prime-field-cube-root-leads-20261211` (#7867, head `9b2a0ab6`),
`origin/opencode/prime-field-pkm-exponent-20261211` (#7809, head `0f8e1410`), plus the
merged `opencode/cuberoot-fp-*` family and workspace PR #354
(`codex/cuberoot-ecdlp-gate-20261203`, head `166fbc05`, OPEN).

## Candidate interpretations, ranked

### 1. "frozen" (typo/mishearing; edit distance 2: o→i, n→d) — most plausible in context

"frozen" is core project vocabulary: 218 matching lines in `docs/ACTIVE.md` alone;
"frozen protocol", "frozen composition protocol" (PRs #7090, #7199 "frozen composition
run record"), and workspace PR #354's opening line: "**Enforce the frozen completion
condition**: one explicit classical cold single-target algorithm for general ordinary
prime-field ECDLP with total `O(r^(1/3+o(1)))` cost". PR #7708's acceptance boundary
also says "Record KB/literature receipts, **the frozen protocol** and seed manifest
before outcomes". "The frozen cube root algorithm" therefore reads naturally as "the
cube-root ECDLP algorithm frozen as the campaign protocol" — i.e., the m=6 prime-field
index-calculus line. Evidence: PR bodies fetched via `gh pr view` 2026-12-14;
`git grep` counts on `origin/main`.

### 2. Bernstein–Lange, "Computing small discrete logarithms faster", ePrint 2012/458 — most plausible *published* referent [pcc:unverified]

Checked directly at https://eprint.iacr.org/2012/458 (received 2012-08-13, revised
2012-09-20): DLP in an interval of order l costs **1.93·l^{1/3}** multiplications on
average using a table of size **l^{1/3}** precomputed with **1.21·l^{2/3}**
multiplications; full group of order l: **1.77·l^{1/3}** with table l^{1/3} and
precompute 1.24·l^{2/3}. This is literally a cube-root-exponent DLP algorithm
(precomputation tradeoff). The repo itself designates it the canonical one: PR #7809
body — "The only known 'cube root on F_p' is the **Hellman/Bernstein–Lange
preprocessing tradeoff** (online `N^(1/3)` + advice + precompute; optimal in the generic
group model) — a tradeoff with advice, not a standalone index calculus." No phonetic
path from "Bernstein–Lange" to "frized", so this ranks second overall, but first among
*named published algorithms*.

### 3. Kaarelson, "A Fast Algorithm for Elliptic-Curve Discrete Logarithms" (kaarelkaarelson/fast-ecdlp, 2026) — the repo's live cube-root research object

Checked via web: GitHub repo `kaarelkaarelson/fast-ecdlp` (author Kaarel Kaarelson,
2026, Lean 4 formalization "engine included, with no hypotheses"; v2, 2026-11-01, adds
counting theorem + index-calculus reduction with named hypotheses; Theorem 1: for fixed
m, Las Vegas `p^{2/m+o(1)}` — at the cube-root arity m=6 this is `p^{1/3+o(1)}`; best
proven crossover log2 log2 p ≥ 6.292·10^7, "still far from any real key size"; README
states the work "were produced with Claude Opus 5.5 in a custom agent loop"). The repo
mirrors and audits it: `research/kaarelson_mirror_20261210/` (DP oracle + lexLeast
walk), Lean audit folded into PR #4745 ("the Thm 2(ii) oracle statement
`subexponentialRate` is faithful and non-vacuous"), coverage corrections in PR #7542,
and PR #7867 (the executable candidate run in RESULTS.md) is built directly on this
mirror. Related: `bochum-crypto/subexponential-ecdl` (Akshima et al.) per third-party
surveys. "Kaarelson" has no phonetic path to "frized", but if the user was tracking the
repo's own cube-root threads, this is the current object being "chased".

### 4. "Frieze" — ruled out as a source

Alan Frieze appears in the repo only in random-matrix-rank literature
(Cooper–Frieze–Pegden, "On the Rank of a Random Binary Matrix",
doi.org/10.37236/8092; Cooper–Frieze 2022, doi.org/10.1137/21M1467572;
Bohman–Cooper–Frieze, doi.org/10.37236/1504), cited in
`research/hourly/graph-index-calculus.md` etc. No "Frieze cube-root algorithm" exists
in the literature or the repos (both search sets above).

### 5. "Fried" (closest string: "frized" = "fried" + z, edit distance 1) — weak

Joshua Fried, Pierrick Gaudry, Nadia Heninger, Emmanuel Thomé, "A kilobit hidden SNFS
discrete logarithm computation", ePrint 2016/961 / EUROCRYPT 2017 / arXiv:1610.02874
(checked via web): trapdoored 1024-bit prime, SNFS DLP, 160-bit subgroup. Real DLP
research, **not** a cube-root algorithm. Kept only because "Fried"→"frized" is the
closest string match to a real author name in this space.

### 6. ePrint 2026/392, "Fast cube roots in Fp2 via the algebraic torus" (Youssef El Housni, CANS 2026) — weak unless "frized"="Fp2"

Checked directly at https://eprint.iacr.org/2026/392 (received 2026-02-25, 5 revisions,
last 2026-09-14): reduces F_{p²} cube roots to one F_p addition chain + one Lucas
sequence in the torus T₂(F_p); 1.6–2.3× speed gains [pcc:unverified]; applies to point decompression,
hash-to-curve, isogeny protocols. Literally "cube roots" in the title, but it is a root
*extraction* subroutine, **not** ECDLP. The "frized = Fp2" reading has no phonetic or
typographic support found.

### 7. The campaign itself (operational reading)

"Chase down the … cube root algorithm alongside running experiments" matches the
isogeny-labs workflow exactly: open lane #7708 ("Establish cube-root prime-field ECDLP
index calculus"), leads PR #7867, PKM-tower route #7809, and workspace gate #354
("Continue prime-field cube-root proof audit", strict verdict: "**not complete. No
cube-root ECDLP algorithm has been found or validated**"). Under this reading "frized"
adds nothing but noise; the target is the m=6 prime-field cube-root ECDLP program.

## Verdict

The term is **ambiguous and not established**. Most plausible: (a) in context, the
repo's frozen-protocol prime-field cube-root ECDLP campaign (interpretation 1/7, with
the Kaarelson-mirror lineage as its current front, interpretation 3); (b) if a published
algorithm was meant, Bernstein–Lange ePrint 2012/458 (interpretation 2) is the only real
candidate. Frieze is ruled out; Fried and 2026/392 are real papers but semantically off.
No certainty is claimed. Part B executed the repo's most relevant *executable* candidate
(PR #7867 native crate), which is interpretation-independent; see RESULTS.md.

## Citations

- https://eprint.iacr.org/2012/458 (Bernstein–Lange 2012, fetched 2026-12-14)
- https://eprint.iacr.org/2026/392 (El Housni 2026, fetched 2026-12-14)
- https://eprint.iacr.org/2016/961 ; arXiv:1610.02874 (Fried–Gaudry–Heninger–Thomé 2016/17)
- https://github.com/kaarelkaarelson/fast-ecdlp (Kaarelson 2026, v2 2026-11-01)
- isogeny-labs/crypto PRs #7708, #7867, #7809, #4745, #7542; isogeny-labs/workspace PR #354 (bodies fetched via `gh` 2026-12-14)
- Branch heads: #7708 `483874d04b7041d070b899148a1e96d352560a83` (2026-12-10), #7867 `9b2a0ab65437b92fa8f3a1de4efa776d02cdaa8c` (2026-12-11), #7809 `0f8e14100e0a06f9b73eb2001718437c0ae13271` (2026-12-14), crypto `origin/main` `f1b428f5a7f4080e0b3ab569beb098f4cf8b9944`
- doi.org/10.37236/8092, doi.org/10.1137/21M1467572, doi.org/10.37236/1504 (Frieze-adjacent, ruled out)
