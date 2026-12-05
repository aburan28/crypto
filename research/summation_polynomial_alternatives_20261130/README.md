# Summation-polynomial representations and alternatives: survey of 2026-11-30

**Date.** 2026-11-30. **Kind.** Literature-and-ledger survey. **No experiment was run,
no native tool was re-run, and nothing was promoted.** **Full report:** [`SURVEY.md`](SURVEY.md)
and [`REPORT.pdf`](REPORT.pdf). **Case record for** the `AGENTS.md` section on tooling
before scratch arithmetic and its trunk skill (see "The case for the rule").

## Question

The owner asked: "find unique representations of summation polynomials or identify an
alternative to summation polynomials altogether", then chose three externally empty
slots to pursue (theta/Kummer addition laws as an m-sum encoding; lattice/Coppersmith
methods on the bounded roots of `S_m`; a GLV-endomorphism decomposition mechanism), and
then asked what other leads remain and how far the numbers can be trusted.

## Scope and method

- **Regimes.** Prime fields (where no index calculus is recorded ahead of matched rho)
  and small-characteristic, extension-field and binary Koblitz curves (where it is
  subexponential). The object is the point decomposition problem: given a target `R`
  and a factor base of size `B`, find `P_1..P_m` in the base summing to `R`.
- **How.** Seven research sub-agents: three inventories (external representations,
  external alternatives, the lab's own ledger), three slot deep-dives, one pass over
  the recorded native results. The coordinator then read the study directories on
  `origin/main` at `0758d84bcb3` with `git show`.
- **Not read.** Several primary PDFs returned HTTP 403 to the agents; the survey tags
  every external claim `[FT]`, `[ABS]` or `[SNIP]` accordingly (`SURVEY.md` §8.1).
- **Not run.** The native tools that would certify the remaining numbers were not
  executed: both local volumes were about 99 % full (16 GiB and 33 GiB free) and a cold
  release build of the crate is about 8 GB. `SURVEY.md` §8.4 lists the command for each.
- **Conductor.** `conductor status` and `conductor check` returned `internal error (500
  internal)` throughout, and the MCP conflict check returned the same; no path was
  cleared or contested.

## Findings

Each statement names its evidence class: **recorded** (committed study output),
**source** (primary text), **ledger** (internal note or log), **derived** (argument made
in the survey, unchecked), **scratch** (one-off computation, uncertified).

1. **No representation found is both new and an advantage** (source, ledger). Every
   encoding of the m-sum condition is `S_{m+1}` in a Möbius frame of the Kummer line,
   an expansion that eliminates back to it, a torsion or automorphism quotient (FGHR,
   FHJRV), or a different solver or factor base for the same system.
2. **Items with no external counterpart found** (recorded): the exact support of the
   target-specialised polynomials, dense on their Newton boxes with 9, 125 and 6,561
   monomials at `m = 2, 3, 4` and 6, 35, 495 in the elementary-symmetric encoding
   (`research/lit2026_w10_s5_coppersmith_20261011/`); the lattice closure
   `δ* = 1/6, 1/24, 1/80` with ceilings `1/4, 1/12, 1/32` (same study); the best
   shared-target reach 0.01398, 1.12× the single polynomial, with verdict NEGATIVE
   (`research/ic_next10_20261014/05-multipoly-lattice/`).
3. **Slot 1, theta/Kummer:** not an opening on any of the four curve classes (source,
   ledger). Level 2 is `S_{m+1}` up to a Möbius map; its torsion quotient is FGHR and
   FHJRV, a constant factor; level 3 is the complete-addition family; level 4 has no
   rational structure on any class. See Figure 1.
4. **Slot 2, Coppersmith:** recorded verdict NEGATIVE (recorded). The single-polynomial
   family is closed in both encodings; shared targets gain at most 1.12× and leave the
   relation-collection window empty at `m = 4`; curve equations give exactly no gain.
   Open per the study's own scope: Gröbner-optimal shifts, non-top-corner leading
   monomials, unravelled linearisation. See Figure 2.
5. **Slot 3, GLV endomorphisms:** unpublished as a decomposition mechanism and closed by
   structure on prime fields (ledger, derived): on a prime-order subgroup every
   endomorphism acts as a scalar, so it relabels the base, adds coefficient relations,
   or folds columns by the eigenvalue order (12, 4, 3 on the useful families).
6. **Other leads.** All ten "unexecuted" items of the October leads report were run on
   2026-10-14 (`research/ic_next10_20261014/README.md`, recorded). What remains is that
   campaign's "what to build on" list (double large primes in genus-3 IC after cubic GHS
   transfer, exponent −0.35; F4 instead of XL for the `m = 4` Weil-descent oracle,
   decomposition price +21/+112 bits → +7.6 bits in the `n = 131` model with the
   conversion `K` unmeasured; the equivariant pass wired into `reduce_system`; D4 with
   double large primes; the trace-zero pre-filter and free relations integrated), the
   residuals inside the slots, and the ledger's own open items (`SURVEY.md` §6).
7. **Corrections to this repository's records** (`SURVEY.md` §7): the field of
   definition of `E[4]` for prime order is `k ∈ {3, 6, 12}`, not `F_{p²}` (derived,
   which strengthens that closure); the "Edwards y-only `S_3` never measured" claim is
   ledger-local; the symmetric-form reach `1/9` of one programme note is inconsistent
   with the recorded closure at `1/6`; several monomial counts count different objects
   (125 is the target-specialised `S_4`, 439 the four-variable one); the October
   "unexecuted" list is out of date; and the citation fixes listed there.

## Figures

- `figures/theta_levels.svg` — theta/Kummer level × curve class, with what each cell
  amounts to (Figure 1). Source `figures/make_figures.mjs`; cell status from
  `notes/slot_theta_kummer.md` Q7.
- `figures/coppersmith_reach.svg` — recorded reach values against the `m = 4` target on
  a log scale (Figure 2). Values and sources in `figures/coppersmith_reach.data.json`;
  nothing is computed by the script.

![Theta/Kummer level × curve class: what an m-sum encoding amounts to (Figure 1). Status per cell from `notes/slot_theta_kummer.md` Q7; evidence in the figure footnote.](figures/theta_levels.svg)

![Coppersmith reach on a log scale: recorded exact-optimiser values (W10; IC next-10 item 05) against the m = 4 target (Figure 2). Values and sources in `figures/coppersmith_reach.data.json`.](figures/coppersmith_reach.svg)

Both are drawn from recorded or cited values only. The canonical graphs were checked
and left unchanged, because the survey lands no measurement: `docs/index-calculus-scoreboard.html`,
`docs/ic/progress-timeline.json`, `docs/ic-leaderboard.html`, `figures/`,
`docs/performance-gains/`.

## Addenda

- [`ADDENDUM_lab_thesaurus_20261201.md`](ADDENDUM_lab_thesaurus_20261201.md): the workspace trunk's IC thesaurus
  (2026-11-18) and the records it cites. It confirms the survey's alternatives verdicts, shows the
  Coppersmith shortfall is 63× at feasible dimension (not 16×), closes the sublattice/Herrmann–May/
  cuso-out-of-`M`/multi-polynomial variants by magnitude, adds the machine-checked arity closures and
  Lemma T, and names the one open representation lead the survey missed (special-j solving degree,
  card `backlog/XP-20261130-special-j-solving-degree`).

## What this report does not say

- It does not certify any code. The Rust tools behind the recorded numbers were neither
  read nor re-run here (`SURVEY.md` §8.6).
- It does not claim absence from a failed search. Every "not found" names the queries
  and the reading level.
- It settles no algebraic identity: nothing here carries an `identity.certificate/v1`
  record, and the derived statements are marked as such.
- The scratch numbers in `notes/` and `scratch/` are uncertified and support no
  conclusion; they are kept as the case record.

## The case for the rule

| Where the rule lives | What it holds |
|:--|:--|
| `AGENTS.md`, section on tooling before scratch arithmetic | the rule, in this repository |
| `isogeny-labs/workspace:.agents/skills/verified-tooling/` | the skill: registry of native tools (`references/registry-crypto.md`), sub-agent brief, admission criteria, gaps |

Three agents wrote fresh sympy, Sage and node code for quantities this repository had
already recorded with tested Rust, and their results disagreed with each other and with
the record; an executed ten-item campaign was reported as unexecuted because an October
plan was trusted over the study directories; and the knowledge base did not correct
either: its `crypto` origin is pinned at `d390e84ab29` (2026-11-05), 12,752 commits
behind `main` on 2026-11-30 although `last_refresh` reads 2026-11-25, and natural
queries for the two most relevant studies did not return them among their top eight
results. Details in `SURVEY.md` §8.5 and §8.6.

## How to build

```sh
node figures/make_figures.mjs   # both SVGs, from recorded values only
figures/build_report.sh         # REPORT.pdf from README.md + SURVEY.md
```

`build_report.sh` renders with pandoc to standalone HTML (MathML), prints it with headless
Google Chrome and recompresses with Ghostscript (444 KB, 24 pages, text extractable).
The Typst and tectonic engines were tried first and rejected for this document: pandoc's
Typst writer emitted the long tables as unbreakable blocks (heading-only and blank pages),
and the LaTeX route gave the five-column tables equal widths with code overflowing the
cells. `figures/report.css` is the stylesheet. The build was inspected page by page as PNG.

## Sources checked (KB)

`kb_status`: revision `0ebe094eb6054cb8ae9da01c6a8f25c4`, `last_refresh`
2026-11-25T22:37:52Z, backend `sqlite-fts5`, `hybrid_current: false`; the `crypto`
origin of every hit read `d390e84ab29`. Sources relied on, by `repo:path` and chunk:
`crypto-autoresearcher:knowledge/literature/KN-LIT-001.md`
(`sha256:68b49d00eb3eaf68…`), `KN-LIT-004.md` (`sha256:dd0f819348bc7116…`),
`KN-LIT-bba0c6.md` (`sha256:254e46f22bc6e7b9…`),
`crypto-autoresearcher:knowledge/leads/ecdlp/exotic/LEAD-EXO-curve-model-representation.yaml`
(`sha256:c29c96ffc81506c2…`), `crypto-autoresearcher:knowledge/open-problems/KN-OPEN-003.md`
(`sha256:d7bebd32176826c7…`), `crypto:research/notes/index-calculus/RESEARCH_SYMMETRIZED_SEMAEV.md`
(`sha256:4e6022a444e902cf…`), and the full texts `research-pdfs:files/semaev-2004-031.pdf`
(`sha256:a3f64cf0d54a82b8…`), `research-pdfs:files/05-semaev-conservation.pdf`
(`sha256:b87cbd55d7181029…`), `crypto-autoresearcher:inputs/GORLA-MASSIERER-2014-1403/paper_fulltext.md`
(`sha256:bde22984c07d9cf5…`). What the KB changed in the plan: it identified the
lab's own representation lead and its evidence; what it missed: the October campaign and
the W10 study, both inside its snapshot but not returned for natural queries; those were
read from `origin/main` instead. Full query lists are in each `notes/*.md`.
