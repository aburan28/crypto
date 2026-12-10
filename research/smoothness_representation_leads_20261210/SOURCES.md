# Sources checked

Two reviews were run before writing: the research KB, and the out-of-repo lead
atlas. Queries, top hits, and the local notes read are below. Nothing here is a
novelty claim; the note's status is `novelty-unverified` where it touches
published work.

## Research KB (`research-kb` MCP, 48,877 documents, revision `d758be66`)

Queries and the top sources returned (`id`, origin):

| query | top source | origin |
|:--|:--|:--|
| smoothness elliptic curve points decomposition factor base | `sha256:25da615e76ea3dcc...` — Riemann-Roch excess lemma gate, with a lead-atlas collision table | gate note, `crypto` |
| representation structure exploitable smoothness elliptic curve | `source:b00d4b87546efb824a17558a72f5f6d9` — `RESEARCH_REPRESENTATION_STRUCTURE` | `crypto:research/notes/ecdlp-general/RESEARCH_REPRESENTATION_STRUCTURE.md` |
| representation structure exploitable smoothness elliptic curve | `source:8b19dd159d1e8c06d47927ee4cb48b32` — ECDLP-IDEA-111, radical Montgomery-ladder branch ideal | `crypto-autoresearcher-notes-goals:ideas/deferred/...` |
| representation structure exploitable smoothness elliptic curve | `source:35ac90d6c4be48d9985667a814c3641f` — ECDLP-IDEA-089, Grothendieck/descent transform | `crypto-autoresearcher-notes-goals:ideas/deferred/...` |
| theta coordinates / level structure point representation | (no hit above the representation-structure note) | - |
| xedni lifting prescribed lifts smoothness | (no hit above the representation-structure note) | - |
| isogeny representation transported factor base decomposition | (no hit above the third lead batch) | - |
| no-go group homomorphism kernel discrete log compression | (no hit above `RESEARCH_REPRESENTATION_STRUCTURE`) | - |

The KB returned the position note first on every query about representation
structure. That is the right parent: the note's `R1-R5` admissibility test is
the general framework, and Theorem 3 here is its `G_m`-shaped instantiation for
smoothness specifically.

## Lead atlas (out of repo: `knowledge/leads/ecdlp/`, 163 leads)

`python3 tools/lead_atlas.py --match "representation smoothness point decomposition factor base sumset certificate"`
returned 16-14 score hits, top five:

- `LEAD-ICB-cofactor-projected-ladder-base` (open_next_step)
- `LEAD-ICB-cofactor-torsion-quotients` (open_next_step)
- `LEAD-ICB-kic-golden-base-exact-decomp` (open_next_step)
- `LEAD-ICP-coppersmith-smallroot-semaev` (open_next_step)
- `KR-IC-5a43e5` — Semaev summation polynomials (known_result)

The full 163-lead inventory was read by `id`/`disposition`/`title`. Leads the
atlas already closes that bear on this note's claims:
`LEAD-ICP-representation-subset-sum` (closed_obstructed),
`LEAD-EXO-augmented-oracle-ggm` (closed_obstructed),
`LEAD-TRF-padic-canonical-section` (closed_obstructed),
`LEAD-TRF-kernel-of-reduction-lemma` (open_next_step, not touched here),
`LEAD-EXO-invertible-hint-subset` (open_next_step, closed by Theorem 4).

The atlas's own `RESEARCH_REPRESENTATION_STRUCTURE` entry records that
`python3 tools/lead_atlas.py --brief` reports 163 leads, 142 pursued, 21
obstructed. That count was reproduced on 2026-12-10.

## Local notes and results read

- `research/cm_smoothness_20261204/README.md` (PR #6900): CM class index
  `nu`, the two-query recovery `25/25`, and the screening rule this note's
  Corollary 1.1 derives.
- `research/decomposition_envelope_20261209/README.md`,
  `THEORY.md`, `PROTOCOL.md` (PR #7594): the exact envelope, the resultant
  obstruction, and the translation-covariance lemma used in Theorem 1.
- `research/prime_field_smoothness_leads_20261209/` (PR #7585): 12 leads, two
  obstructions, the common contract. Positioned against in section 0.1.
- `research/notes/ecdlp-general/RESEARCH_REPRESENTATION_STRUCTURE.md`: the
  R1-R5 framework and the murmuration verdict.
- `research/prime_ic_lead_heatmap_20261114/TABLES.md`, entry
  `IDEA-20261109-b8d3b0`: the additive-energy measurement (`0.995-1.007`
  against random), which Theorem 2 explains and sharpens.
- `research/smoothness_fp_20261205/NOTE.md` (section criterion): the definition
  of smoothness as a smooth set plus a cheap section, which this note keeps.

## Fine-grained assumptions (cited from memory, unverified)

Theorem 5 uses the `k`-SUM conjecture (no `B^(ceil(k/2) - eps)` algorithm for
`k`-SUM on a set of size `B` in a universe of size `>= B^(2+delta)`). The
fine-grained hardness programme around 3SUM and `k`-SUM is where this
assumption lives; no specific paper was re-checked in this session, so the
citation is left as the named conjecture rather than a reference. The only
algebraic shortcut that could void it here is FFT convolution over `Z/N`,
which costs `O(N log N) = O(B^m log B)` — above `B^(ceil(m/2))` for every
`m >= 3`, so it is not a counterexample.

## What was not checked

- No exhaustive literature search was run. Theorems 1-4 are elementary and are
  stated with proofs rather than attributed; if any is a known folklore result,
  the citation is missing and should be added rather than defended.
- The `ic-binary` family (Weil descent, subfield factor bases) was read only at
  the level of the atlas titles; Theorem 3 does not apply there, as section 7.1
  says.
