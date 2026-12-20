# Elliptic-net \(L[1/2]\) ECDLP import

Imported on 2026-12-16 from the public release of

- Kaiyi Zhang, *Elliptic Curve Discrete Logarithms in \(L[1/2]\) Time*,
  Hexagon `2612.02490v1`, 15 December 2026;
- upstream GitHub tags `ec-dlog-sqrt12-v1` and `ec-dlog-lean-v1`
  (`https://github.com/kzoacn/math`).

The upstream paper, LaTeX source archive, manifest and citation metadata are
under `upstream/`.  Provenance: the manuscript is explicitly labelled primarily
AI-generated; no part has been checked and understood by a human in the
upstream release.  The Lean theorem `ECSolve.elliptic_discrete_logarithm`
(machine-checked, existential constant \(c>0\)) is a separate upstream
development and is cited, not vendored here.

## What is imported or extended here

- `src/cryptanalysis/elliptic_net_lhalf.rs`: Rust port of the exact toy
  Sections 3--4 pipeline and extension tests:
  - generalized Weierstrass arithmetic over small prime fields (characteristics
    2 and 3 included);
  - confluent-determinant elliptic-net base cases plus Ward halving;
  - regularized quotient `X_v`, `C_{b,v}` and the support gate `Omega(v)`;
  - base-`B` odd-difference chain, sphere sums, witness extraction and
    balanced-digit isolation;
  - tests for Example 3.3, rank-1 support in \(\mathbb F_2,\mathbb F_3\),
    rank-2 support over \(\mathbb F_7,\mathbb F_{11},\mathbb F_{13}\), the
    non-member \(\mathbb F_{17}\) case, and sphere log search over \(\mathbb F_{47}\).
- `notes/TOY_README.md` and `notes/TOY_TRANSCRIPT.txt`: the exact toy
  extension record from the extension workspace.
- `notes/check_gate.py.reference`: reference gate-support script (not a new
  repository entry point; the Rust tests replace it).

## Sources checked (KB)

Earlier queries in this session (`elliptic nets ECDLP`,
`elliptic divisibility sequences discrete logarithm`, `EV-NET-001`) returned
`source:8660fc1adcaaded9fa1206a072f861b8` (`crypto-autoresearcher:knowledge/techniques/KN-TECH-009.md`),
`source:f0f0be76db5752b110cdd1bb0c01d477`
(`crypto-autoresearcher:knowledge/leads/ecdlp/exotic/LEAD-EXO-elliptic-net-eds.yaml`),
and `source:58e62846b4ad9dcd763f129aca383f00`
(`crypto:research/notes/cm-isogeny/RESEARCH_EDS_RESIDUE.md`).  The KB catalog
was last refreshed 2026-11-20 and does not yet index the 2026-12-15/16
preprints; the imported paper itself is the primary source for this change.
[pcc:unverified]
