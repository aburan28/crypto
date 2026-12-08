# Rational Richelot graph reference counts

Status: proposed documentation-only correctness study. No experiment, measured result, PCC claim or compute allocation. Consolidates the November 27 watch proposal for ePrint 2026/3018 with the December 3 assessment of arXiv:2612.01492. Tracking predecessor [#6809](https://github.com/isogeny-labs/crypto/pull/6809) became non-draft before the proposal could be published; the successor carries the actual proposal.

## Sources and evidence

- Hung Dang, *Connected components of the rational Richelot isogeny graph of superspecial abelian surfaces over a prime field*, [arXiv:2612.01492v1](https://arxiv.org/html/2612.01492v1), December 1, 2026. Graph definitions, Theorem 1, proof outline and Section 7 / Table 2 inspected. Author theorem and author-reported checks; no independent proof or computation replay.
- Bin Wang, Wei Yu, Tingyu Xing, Song Tian and Kunpeng Wang, *Principally Polarized Superspecial Surfaces over Prime Fields: Counts and Isogeny Graphs*, [ePrint 2026/3018](https://eprint.iacr.org/2026/3018), November 24 submission / November 27 approval per earlier watch receipt; [November 28 manuscript mirror](https://opencryptology.org/2026/3018/versions/20261128T183201Z.pdf), [author implementation](https://github.com/ECCTF/ppas-over-fp). Earlier watch inspected introduction and graph conventions and confirmed the code repository exists; direct ePrint inaccessible in this run. Mirror availability is not a new revision.

Dang treats principally polarized superspecial abelian surfaces over F_p, p >= 7, with Frobenius square +p or -p. Vertices are polarized F_p-isomorphism classes, and edges come from rational maximal isotropic subgroups of order four with induced polarization. Write Y_p for the class group of Q(sqrt(-p)) modulo classes of primes above 2. Theorem 1 gives one connected component for positive Frobenius and |Y_p| isotropic components for negative Frobenius. Unless p is 7 modulo 8, the latter has another |Y_p| T(2,p) anisotropic components, each of size at most six, with T(2,p) the type number of the level-p Eichler order in the quaternion algebra ramified at 2 and infinity. Proof ingredients include Hermitian lattices, strong approximation and a local quaternionic graph. The exact anisotropic classification is the material new premise beyond the overlapping connectivity findings of Wang et al.

| p | Graph | Published reference (author computations) |
|---|---|---|
| 13 | negative | component sizes 4, 3, 1; latter two anisotropic |
| 131 | negative anisotropic subset | 120 vertices, 25 components |
| 431 | negative | 4,368 vertices, three components of 1,456 |
| 431 | positive | 167 vertices, one component |

The author reports shape checks on 90,437 anisotropic components; scripts and logs available on request. No runtime comparison, ordinary-curve descent or cryptographic attack follows from these statements.

## Prior work and scope

Existing [geometric graph implementation](../../isogeny_algos/src/genus2.rs) (previously inspected blob c4e28972cf587e0e8f9d3927927054ef9379a6f1) uses geometric F_(p^2) graph and L-polynomial checks. It is a contrast, not a rational polarized census. [Two-hop descent source audit](../chained_twohop_descent_20261123/SOURCES_AND_SCOPE.md), PR #4992, treats ordinary-curve kernel obstructions and older Dang preprints. Do not reopen those negative results. Exact paper-ID searches in crypto files and all-state PRs returned no matches before opening #6809; broader Richelot PR results included #4990 and #4992. KB unavailable: no MCP tools/local wrapper checkout; live atlas README failed decoding. Used the prior [atlas survey](../prime_field_lead_assessment_20261107/atlas_survey.md) and existing source audit; no exhaustive novelty guarantee.

## Proposed discriminating test

Hypothesis: an independent complete rational polarized census with verified kernel and quotient data reproduces the published component partition and detects incorrect geometric identification or incomplete rational enumeration. This is a correctness fixture, not a speed claim.

1. Freeze deterministic public toy primes p = 7, 11, 13, 17, 23, 31, 47, covering all odd residue classes modulo 8; extend to 131 and 431 only after initial controls pass. Both Frobenius types where applicable.
2. Obtain the authors' reference scripts/data or independently enumerate rational polarized classes using curve/product/Weil-restriction or lattice/ideal models. Freeze inputs, source commits and expected counts before examining candidate outcomes. Establish completeness by independent census or mass check, not traversal from one vertex.
3. In a separately scoped Rust fixture, enumerate maximal isotropic subgroups of A[2]; check Frobenius stability, pairing isotropy, quotient polarization and rational polarized equivalence. Preserve rational forms, twists, products, restrictions, Jacobians, loops, kernel multiplicities, reverse edges and unresolved vertices. Check Weil polynomials and Frobenius type. Contrast with the existing geometric graph without conflating vertex definitions.
4. Compare component counts, sorted sizes, per-class and component masses (sum of reciprocal rational polarized automorphism orders), and anisotropic shape constraints against Theorem 1 and the independent census. Require exact partition agreement, not just matching aggregate size. First discriminating fixture: p=13 negative graph.
5. Pass only if complete independent inventories and verified partitions match. A certified mismatch warrants diagnosis; incomplete census, uncertain rational equivalence or unavailable baseline is inconclusive, not a refutation. Preserve failures and omissions.

Resources: proposed single CPU worker for smallest deterministic panel, time/memory unknown until bounded pilot. Freeze resource cap and obtain applicable admission before executing. No compute allocated. No runnable command claimed until harness and reference inputs exist. If randomized extensions later justified, freeze seed manifest and paired controls before results.

## Validation and next step

Documentation only, no locked files or code changed. Base 4904e331860520b135a1d3c167bd274aac30e86d had successful hosted parity. Conductor pre-edit attempt exit 127, missing binary; docs/CONDUCTOR.md describes warn-and-allow behavior and current session journal explicitly records documentation-only fallback. No claim or experiment admission inferred. Native Git DNS failed; connected GitHub used. Independent proposal review and hosted checks remain pending. Obtain author reference data and separate admission before implementation/execution.
