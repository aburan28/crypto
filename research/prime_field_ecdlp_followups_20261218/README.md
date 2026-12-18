# Prime-field ECDLP lead investigations

This first pass investigates all 100 leads. The matching IDs preserve the original questions. Each report gives the hypotheses and inputs for its derivations, counterexamples, and synthetic experiments. An end-to-end ECDLP speedup and novelty against the literature remain open. [Original backlog](../prime-field-ecdlp-ideas.md)

| IDs | Topics | Replay |
| --- | --- | --- |
| [001–014](001-014.md) | Relation geometry and arithmetic statistics | [Python](001-014.py) |
| [015–028](015-028.md) | Curve families, degree bounds, and specialization | [Python](015-028.py) |
| [029–042](029-042.md) | Model transport, isogenies, and coordinate distributions | [Python](029-042.py) |
| [043–056](043-056.md) | Coordinate statistics and lower-bound models | [Python](043-056.py) |
| [057–070](057-070.md) | Error amplification, pairing certificates, and embedding degree | [Python](057-070.py) |
| [071–085](071-085.md) | Relation matrices, identifiability, and benchmark controls | [Python](071-085.py) |
| [086–100](086-100.md) | Measurement bias and parameter assurance | [Python](086-100.py) |

**Proved** means a derivation with the stated hypotheses. **Counterexample** refutes a stated expectation on a specific input. **Measured** gives a computed observation and the domain it covers. **Known** connects the lead to an established result. **Open** records what the attempted check leaves unresolved.

The first pass produced 47 scoped derivations, 34 measurements, 16 counterexamples, and three replays or worked applications of known results. Each status describes the evidence in its report. Broader questions, such as extrapolation to larger fields or families, remain subject to the limits stated there.

- Of 143 finite target/value pairs for a degree-four relation projection, 82 had no rational preimage. The fiber-count distribution gives a concrete check on models that use geometric degree to estimate witness yield. [Lead 003](001-014.md#003-rational-fibers-versus-geometric-degree)
- Two geometrically distinct morphisms agreed at all 16 rational points of a toy curve. Their differentials distinguished them, exposing a limitation of certification by point evaluations. [Lead 032](029-042.md#032-dual-isogeny-consistency-certificates)
- Matching exactly on both field size and subgroup order leaves no variation in embedding degree, which is determined by those two quantities. [Lead 070](057-070.md#070-family-prevalence-conditioned-on-embedding-degree)
- A determinant-one rational row transformation preserved the determinant and changed the rank modulo 19 from one to zero. Integer unimodularity supplies the stronger hypothesis needed to preserve the reduction. [Lead 071](071-085.md#071-smith-invariants-under-determinant-preserving-row-transformations)
- With a true slope of 0.5 in a timing simulation, a censored likelihood fit gave 0.4942 and a fit that discarded timeouts gave 0.4492. [Lead 086](086-100.md#086-censored-runtime-data-in-toy-scaling-fits)

A follow-up benchmarks an inversion-free test for supplied addition witnesses and measures how much of the gain survives point membership checks. [Relation verification](relation-verification.md)

Run each replay from the repository root. The scripts use Python's standard library and, where noted, arithmetic already in the repository.

```sh
for replay in research/prime-field-ecdlp-followups/[0-9]*.py; do
  python3 "$replay" || exit
done
```
