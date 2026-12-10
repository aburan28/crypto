# Mordell–Weil-lattice sections as an ECDLP smoothness factor base

**Date**: 2026-12-10
**Umbrella PR**: https://github.com/isogeny-labs/crypto/pull/7687
**Status**: 1 lead, `designed, not run`, novelty-unverified, `[pcc:unverified]`.
**Branch**: `aburan28/admiring-goldberg-nzns66`.
**Runtime**: Claude Code (model: resolve from the session), thinking `xhigh`,
run hash `rh1-8536ebcedccb3112`.

## Objective

Decide, by measurement rather than assertion, whether the *sections* of an
elliptic surface with an explicit **reduced Mordell–Weil lattice** give a
factor base whose point-decomposition is cheaper than the matched Semaev
system — the only surviving non-closed form of "smoothness via elliptic
surfaces" for prime-field ECDLP.

Following `research/smoothness_fp_20261205/NOTE.md`, *smoothness* here means a
smooth set `D ⊆ E(F_p)` together with a **cheap section** `s : D → M` into a
free relation module `M` with `π(s(Q)) = Q`. A new coordinate label without
such a cheap section is **not** a positive result.

## Why this lead, and why now

This batch was opened in response to two external pointers:

1. **Zhang, Peng, Xu, *Constructing Weak Curves ECDLP-Equivalent to Ordinary
   Curves via Elliptic Surfaces*** (LMAM, Peking Univ.; WCSE 2017, pp. 940–944,
   doi:10.18178/wcse.2017.06.163). An elliptic surface `π : ℰ → C` has a
   Mordell–Weil group of sections `E(ℚ(t)) ≅ tors × ℤ^r`; via Silverman's
   specialization theorem the authors reduce two points that lie on the *same
   section* and show their ECDLP value depends only on the point order, then
   *construct* a supersingular (embedding-degree-2) curve section-equivalent to
   a chosen ordinary curve. The method is **gated on a rank-one good lift over
   `ℚ(t)` that it never produces** (the xedni obstruction: Silverman 2000;
   Jacobson–Koblitz–Silverman–Stein–Teske 2000; George PhD thesis 2015), and it
   only works *constructively* (building a weak twin), not as an attack on a
   given curve. Its reusable idea for us is the Mordell–Weil **section lattice**
   as a relation module.

2. **Gvirtz-Chen & Mezzedimi** (pointer: the elliptic/K3-surface and
   hyperbolic-lattice school): *Non-thin rational points for elliptic K3
   surfaces* (arXiv:2404.06844) and *A Hilbert Irreducibility Theorem for
   Enriques surfaces* (arXiv:2109.03726). These are characteristic-0 results on
   the **Hilbert property / thin sets** (Serre) and on reduced hyperbolic
   (Néron–Severi / Mordell–Weil) **lattices** — the exact theory under the
   "is there a selector on lifts?" question. Their net effect is to **bound**
   the companion lift-selector lead (see `MATHEMATICS.md §6` and the L13 note):
   where the (weak) Hilbert property holds, the relation-bearing fibers are
   *non-thin*, hence not isolable by a cheap algebraic selector. That is why
   this protocol targets the **decomposition cost on the reduced lattice**, not
   a thin selector.

## Placement against the lab's existing closure

`research/smoothness_fp_20261205/NOTE.md` already triaged this family:

- **Lemma B** — a lift to a free abelian group with known generators (the
  Mordell–Weil group of a curve/number field/**function field = elliptic
  surface**) is "a factor base in disguise": section rigidity makes finding the
  section through a prescribed fibre point equivalent, up to polynomial-time
  linear algebra, to **bounded-coefficient decomposition of that point over the
  generators' images**. So the honest prior is *no exponent and probably no
  gain*.
- **Lemma C** — which fibres two sections collide on is decided by the **tangent
  cone at `O` of their Mordell–Weil difference**, a `p`-dependent datum the
  lattice alone does not carry. The NOTE's own E8 experiment saw real collision
  blocks (2,596–6,128 predicted pairs vs chance 6–330) and recorded **one
  preregistered prediction that did not hold as written** (lift smooth-set
  coverage outside the random-base spread at `p = 4093, 8191`). That residue is
  the live thread this lead measures.

The protocol therefore exists to **confirm or retire** the one open crack — does
reduced-lattice structure (and a second fibration) buy anything against matched
Semaev — not to claim smoothness. The expected outcome, stated in advance, is
Lemma-B collapse; a measured `C/R ≤ 0.90` would be the surprise.

## Inventory

| ID | Proposed mechanism | Matched reference |
|---|---|---|
| `LEAD-SURF-mw-lattice-factor-base` | Bounded-height sections of a reduced Mordell–Weil lattice (E8 rational elliptic surface; higher-rank K3 fibration) as the factor base; lattice decomposition as the section `s`; **arm A2** = a second elliptic fibration on the same surface; tangent-cone collision count as the structural diagnostic | Matched Semaev summation system on the same curve, base and targets (A/A noise control) |

## Common contract

1. **Public / toy / synthetic prime-field curves only** (authorized scope).
   Start at `p ∈ {1021, 2039, 4093, 8191}` to match the NOTE's E8 census, then
   grow only if a positive signal survives A/A.
2. **Reduced-lattice tooling**: lattice reduction, automorphisms, short-vector
   enumeration and the theta series follow the Brandhorst–Kirschmer hyperbolic-
   lattice style (OSCAR/Sage) or a native Rust port; the rank oracle that
   blocked L13 (PARI `ellrank` stack overflow) is replaced by a light 2-descent
   or a small-coefficient (Mestre/Nagao) lift family.
3. **Rust-first on execution**: when this lead is run, the decomposition and
   comparison are added as Rust in `suite/src/cryptanalysis/` and built via
   `cargo build --release --bin ca-icx`, with unit tests and the clippy gate
   (AGENTS.md "Rust first"). This document is the frozen preregistration only;
   no code is added here.
4. **Seeds and A/B**: `docs/experiment-seeds.md` (policy
   `isogeny-labs/experiment-seeds/v1`) — frozen seed/PRNG manifest, matched
   hashed public inputs, stable logical streams, independent replicate trials,
   replay one case per arm before any reproducibility claim.
5. **Evidence gates on any future row**: the validation gate
   (`docs/VALIDATION_GATE.md`), a `bench.record/v1` benchmark record, a replay
   certificate and a matched-rho band apply before any leaderboard or
   `benchmarks/README.md` entry. None of that is claimed by this PR.

## Relationship to prior leads (do not re-open the closed parts)

- `research/smoothness_fp_20261205/NOTE.md` — the section criterion, Lemmas A/B/C
  (this lead is the measured follow-up to Lemma C's residue).
- `ic-thesaurus/leads/L13-lift-selector/` (workspace trunk) — the companion
  "small-height lift selector" (xedni/rank-one lift); INCONCLUSIVE, 0 nontrivial
  successes in 1.3M lifts, heights near-orthogonal. Mezzedimi's non-thinness
  bounds it; its next action (relation-bearing lift family + a real rank oracle)
  is recorded there, not here.
- `RESEARCH_ISOGENY_FIBERS_ECDLP.md` — isogeny/fibre relation transport is a
  **torsor**, closed to a constant ≤ `|E(F_q)_tors|` (Thm 4.2, Prop 4.1). Not
  re-opened.
- `research/gj_section_smoothness_20261209/` — generalized-Jacobian sections:
  density `(1/2)^d/d!`, representative-dependent, and kernel dithering cannot
  enlarge the projected relation set (`PREFLIGHT.md`). Not re-opened.

## Deferred (standing rules acknowledged, not skipped)

- **research-visuals** (report + graph + PDF) is produced *with the run*; a
  preregistration carries no measured result to plot. The literature search's
  findings are recorded in `SOURCES.md` and this README.
- **Conductor** is not attached in this session; the hooks warn and let docs
  edits through. No code paths are reserved.
