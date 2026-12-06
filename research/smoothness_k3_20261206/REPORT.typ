#set document(title: "An elliptic K3 control for bounded-height preimages")
#set page(paper: "a4", margin: (x: 1.7cm, y: 1.55cm), numbering: "1")
#set text(font: "Libertinus Serif", size: 11pt, fill: rgb("263847"))
#set par(justify: false, leading: 0.62em)
#set heading(numbering: none)
#show heading.where(level: 1): set text(size: 15pt, fill: rgb("236c85"))
#show link: set text(fill: rgb("236c85"))

#text(size: 25pt, weight: "bold")[An elliptic K3 control for bounded-height preimages]

#text(size: 10pt)[6 December 2026 · Follow-up to #link("https://github.com/isogeny-labs/crypto/pull/6960")[crypto \#6960] · Producer-replayed, #raw("[pcc:unverified]")]

= Results

A line bisection of the original rational elliptic pencil plants a rank-nine subgroup after a quadratic base change. The orthogonal sum of the inherited subgroup and the section difference sits inside the planted subgroup at index two. This extra coset supplied almost all of the new coverage on the frozen fibres.

#table(
  columns: (1fr, auto, auto, auto),
  align: (left, right, right, right),
  inset: 5pt,
  stroke: (x: none, y: 0.35pt + rgb("dce5e8")),
  [*Subgroup*], [*Height ≤ 4*], [*Height ≤ 6*], [*Height ≤ 8*],
  [Inherited], [241], [241], [2,401],
  [Orthogonal sum], [241], [241], [2,403],
  [Full planted subgroup], [273], [529], [3,587],
)

All 92,058 coordinate target and height-cap pairs gave identical complete witness sets with the two preimage controls. At height eight, the planted subgroup covered 14 to 766 additional points across the eight fixtures. The orthogonal sum added at most two. The bars show exact coverage of each fixed fibre. #raw("[pcc:unverified]")

#include "coverage-content.typ"

= Search cost

The materialized reference stores forward witnesses indexed by their fibre point. The translated approach shares inherited buckets and subtracts a shift from the coordinate target before lookup. At height eight, these approaches store 3,587 and 2,994 witness entries. Materialization uses 1,186 shift additions in setup and one lookup per target. Translation uses four additions and five lookups per target. Both share the cost of geometry checks, inherited class enumeration and inherited specialization. These are operation counts at the table boundary. #raw("[pcc:unverified]")

#pagebreak()

= The bisection and the planted subgroup

The pencil has nine simple base points. A line through just the first one becomes a degree-two multisection after blow-up. Restricting the pencil to the line and dividing out the first base point leaves two binary quadratics. The checks require a nonzero resultant, two distinct smooth branch fibres, and two distinct rational residual points at the target fibre. No three base points are collinear. A reducible member would contain a line through three of them, so the original pencil and the unramified pullbacks of its singular fibres are geometrically irreducible.

The cover has base the projective line. The fundamental bundle degree doubles from one to two, giving the elliptic K3 case. The diagonal section $N$ and its deck conjugate $N'$ avoid the zero section and meet each other simply at both ramification points. The height pairing gives $h(N)=h(N')=4$ and $⟨ N,N' ⟩=0$. Their difference $A=N-N'$ is perpendicular to the inherited lattice and has height eight. Its trace $T=N+N'$ descends to the rational surface. In the fibre group it is the hyperplane class after subtracting the first base point and two copies of the origin.

Every planted section has the unique form $V + k A + e N$, with $V$ inherited, $k$ integral and $e$ equal to zero or one. The two cosets arise because $2N=T+A$. Under the height pairing on the original surface $S$, the height on the K3 is

$ 2 h_S(V) + 2 e ⟨ V,T ⟩_S + 4 e + 8 k(k+e). $

= Evidence and remaining question

Two Rust 1.100.1 runs on the Cloud development host agreed byte for byte. The public toy input panel reuses the original four primes and two source seeds. Each fixture checks every coordinate on the prime-order target fibre. The slope selection rule depends only on admissibility and was frozen before coverage was computed. The evidence records group identities, branch fibres, coverage, collisions and table costs. #raw("[pcc:unverified]")

The controls search a specified subgroup with a known height form. An intrinsic solver for the bounded section equations, the full Mordell–Weil rank, and an end-to-end index-calculus measurement remain open.

= Sources

- #link("https://github.com/isogeny-labs/crypto/tree/codex/smoothness-k3-controls-20261206/research/smoothness_k3_20261206")[Protocol, fixtures, raw record, checksums and replay instructions]
- #link("https://aif.centre-mersenne.org/articles/10.5802/aif.3457/")[Loughran and Salgado, Rank jumps on elliptic surfaces and the Hilbert property], §6.1
- #link("https://arxiv.org/abs/0907.0298")[Schütt and Shioda, Elliptic Surfaces], §§7.12, 8, 11.4–11.8 and 12.1
