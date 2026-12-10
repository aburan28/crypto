# Sources checked

Knowledge-base discipline (AGENTS.md "Knowledge base first"). The shared
`research-kb` MCP server is **not configured in this cloud session** (the
2026-12-05 note `research/smoothness_fp_20261205/NOTE.md §2` records the same),
and the lead atlas in the sibling `crypto-autoresearcher` checkout is
**vault-locked** this session (ciphertext, no key — the 2026-12-10 session log
records this under Errors). The fallback is a direct corpus review of the three
attached repositories, recorded below. Novelty is `novelty-unverified` pending a
`research-kb`/atlas pass on a session that has them.

## External pointers (the prompt)

- **Zhang, Y., Peng, B., Xu, M.** *Constructing Weak Curves ECDLP-Equivalent to
  Ordinary Curves via Elliptic Surfaces.* WCSE 2017, pp. 940–944,
  doi:10.18178/wcse.2017.06.163. Transfer/equivalence via sections; gated on a
  rank-one good lift over `ℚ(t)` (xedni lineage); constructive only.
  - Builds on: Silverman, *Arithmetic* / *Advanced Topics*; Silverman 2000
    (xedni); Silverman–Suzuki ASIACRYPT 1998; Jacobson–Koblitz–Silverman–Stein–
    Teske 2000; Cheng–Huang 2004; George PhD thesis (Toronto 2015); Shioda 1990
    (Mordell–Weil lattices); Freeman–Scott–Teske 2010 (pairing-friendly taxonomy).
- **Gvirtz-Chen, D., Mezzedimi, G.** *Non-thin rational points for elliptic K3
  surfaces.* arXiv:2404.06844 (2024; math.AG/math.NT; MSC 14J28, 14G05, 14J27,
  11R45, 06B05). Elliptic K3 with a second fibration ⇒ potential Hilbert
  property (rational points non-thin after finite base extension); classifies
  families lacking a second fibration. Characteristic 0 / number fields; no
  reduction mod p.
- **Gvirtz-Chen, D., Mezzedimi, G.** *A Hilbert Irreducibility Theorem for
  Enriques surfaces.* Trans. Amer. Math. Soc. 376 (2023), no. 6, 3867–3890;
  arXiv:2109.03726. Over-exceptional lattice rank bound ⇒ weak Hilbert property
  (Campana / Corvaja–Zannier) for Enriques and most Picard-rank > 6 K3s, uniform
  extension degree. Characteristic 0, finitely generated fields.
  - Related Mezzedimi work on reduced hyperbolic / Néron–Severi lattices and
    their automorphisms (with Brandhorst, Kirschmer): arXiv:2211.09600,
    arXiv:2507.20743, and the "symmetries of hyperbolic lattices of large rank"
    paper — the computational-lattice tooling this lead's run would use.

## Repository corpus reviewed

- `research/smoothness_fp_20261205/NOTE.md` — the **section criterion**; Lemma A
  (homomorphic readout trivial or the DLP), **Lemma B** (surface lift = factor
  base in disguise; closes the global-lift residue for every decider and every
  surface with known generators), **Lemma C** (collisions located by the tangent
  cone of the Mordell–Weil difference); the E8 census and the one failed
  coverage prediction.
- `RESEARCH_ISOGENY_FIBERS_ECDLP.md` — isogeny/fibre transport is a torsor;
  relation generation isogeny-equivariant at zero lifting cost (Thm 4.2, Prop
  4.1); only lever is a torsion-symmetrised factor base, gain ≤ `|E(F_q)_tors|`,
  absent on prime-order prime-field curves.
- `research/gj_section_smoothness_20261209/{REPORT,PREFLIGHT}.md` — generalized-
  Jacobian sections: smoothness density `(1/2)^d/d!`, representative-dependent,
  not uniform in tower level; kernel dithering cannot enlarge the projected
  relation set (ECDLP-IDEA-037 "likely fatal obstruction").
- `research/elliptic_surface_tangent_20261209/README.md` — first-order
  (dual-number) readout on **anomalous** fibres `y² = x³ ± x + t`: the
  Smart/SSSA attack as a derivative along the surface; homomorphic, hence bound
  by Lemma A to the already-broken `#E = p` case.
- `research/prime_field_smoothness_leads_20261209/{README,MATHEMATICS}.md` — the
  third smoothness-representation batch (dual-tangent, split-cubic, jets, …) and
  the section-criterion framing reused here.
- `workspace/docs/ic-thesaurus/transfers-covers.md` and
  `ic-thesaurus/leads/L13-lift-selector/{PROTOCOL,REPORT}.md` — the xedni /
  cross-characteristic lift status (bounded negatives; prime-field targets
  untouchable by covers/descents save anomalous/MOV or a still-hypothetical
  scalar-blind lift) and the INCONCLUSIVE lift-selector run (0/1,317,690
  nontrivial successes).

## Closest prior mechanism

Lemma B of the section-criterion NOTE is the nearest and governing prior: it
already reduces the Mordell–Weil-lattice factor base to bounded-coefficient
decomposition and declares the generic case closed. This lead is the **measured
follow-up** to the single residue the NOTE left open (Lemma C collision
statistics; the reduced-lattice decomposition cost), plus the new second-
fibration arm from the Mezzedimi pointer. It is not claimed as a new smoothness.
