#set page(paper: "a4", margin: (x: 18mm, y: 16mm))
#set text(font: "DejaVu Sans", size: 9.5pt)
#set heading(numbering: none)
#set par(justify: true, leading: 0.7em)

#align(center)[
  #text(size: 19pt, weight: "bold")[The q=19 cubic Smith plane-quartic carrier]
  #v(2pt)
  #text(size: 10pt, fill: rgb("4c5661"))[Exact toy fixture and native certificate · 2026-12-12]
]

#block(fill: rgb("fff4d6"), inset: 8pt, radius: 4pt, width: 100%)[
  *Standing.* Every computational result in this report is `[pcc:unverified]`:
  one Codex session, no independent replay, and no PCC claim filed. This is not a
  cryptographic-size instance or evidence for an infinite family or practical speedup.
]

= Result

The cubic-extension carrier over $F_19$ and its Smith kernel 2 give the descended
canonical plane quartic

#align(center)[
$ X^4 + 14 X^3 Y + 13 X^3 Z + 7 X^2 Y^2 + 4 X^2 Y Z + 9 X^2 Z^2 $

$ + 7 X Y^3 + 16 X Y^2 Z + 17 X Y Z^2 + 16 X Z^3 $

$ + 13 Y^4 + 4 Y^3 Z + 6 Y^2 Z^2 + 16 Y Z^3 + 12 Z^4 = 0. $
]

The native Rust checker proves geometric smoothness, counts points over the first three
extensions, derives the genus-three L-polynomial, and checks odd-subgroup transport:

#table(
  columns: (1.35fr, 2.65fr),
  inset: 5pt,
  stroke: rgb("c9d3de"),
  [*Check*], [*Exact output*],
  [Projective smoothness], [Partial-derivative ideals are the unit ideal on $X=1$, $Y=1$, and $Z=1$.],
  [Point counts], [$N_1=20$, $N_2=362$, $N_3=6848$.],
  [L-polynomial], [$L_Q(T)=1-4T^3+19^3 T^6$.],
  [Jacobian order], [$|J(Q)(F_19)|=L_Q(1)=6856=8 dot 857$.],
  [Transport], [$gcd(857,4)=gcd(857,8)=1$; the order-857 subgroup survives both 2-power maps.],
)

#figure(
  image("carrier-flow.svg", width: 100%),
  caption: [The algebraic transport and the independent certificate from the final base-field equation. Dashed reconstruction steps use the established affine-isogeny pipeline; solid certificate steps are replayed by the native checker.],
)

= What the checker establishes

On each standard affine chart the checker computes a Groebner basis of the three partial
derivatives over $F_19$ and reaches 1. Since Euler's identity is valid in characteristic
19, no geometric projective singularity exists. For each $x$ over $F_(19^d)$, it counts
the roots of the resulting quartic in $Y$ by a gcd with $Y^(19^d)-Y$, then adds the
points at infinity. Newton identities determine the first three elementary symmetric
functions, and the genus-three functional equation determines the rest.

The carrier pull-push composition is multiplication by 4; the Smith `(2,2,2)` isogeny
has degree 8. The prime 857 is coprime to both. Its image is therefore injective through
the two transfers. The inequality $857 > 19^2$ clears Smith's plane-quartic subgroup-size
gate only for this tiny finite witness.

= Provenance and boundary

The source is the known odd-characteristic cubic GHS specialization. Its genus-three
hyperelliptic Jacobian is isogenous to the Weil restriction of an elliptic curve over
$F_(19^3)$. The `(3,3,1,1)` branch pattern gives three rational tractable Smith kernels;
kernel 2 passed both square-class gates and its codomain theta null was nonhyperelliptic.

The displayed equation came from the established pipeline in this study: theta-null
duplication, a Frobenius-stable Aronhold system, Riemann's quartic, and matrix Hilbert 90
descent. The general reconstruction and descent already live in `fpquartic.py`; this
fixture makes no priority claim for them. The native checker begins with the displayed
$F_19$ coefficients and independently certifies that final model.

No canonical scoreboard or performance graph changes: this report adds a toy structural
fixture, not a verified ECDLP result or timing comparison. Checked and left unchanged:
`docs/index-calculus-scoreboard.html`, `docs/ic/progress-timeline.json`, and `benchmarks/`.

= Reproduction

#raw(block: true, lang: "bash", "cd research/g3_affine_isogeny_20261123/q19_carrier_native\ncargo test --release\ncargo run --release | diff -u expected.txt -")

The Rust crate has no external dependencies. Its transcript is frozen in `expected.txt`.

= Sources

- Gaudry, Hess, and Smart, “Constructive and Destructive Facets of Weil Descent on
  Elliptic Curves,” DOI `10.1007/s00145-001-0011-x`.
- Benjamin Smith, “Isogenies and the Discrete Logarithm Problem in Jacobians of Genus 3
  Hyperelliptic Curves,” arXiv `0806.2995`.
- Ohashi, Onuki, Kudo, Yoshizumi, and Nuida, theta-null `(2,2,2)`-isogeny algorithm and
  genus-three theta-null classification, DOI `10.1007/s40993-025-00657-3`.
- In-repo frozen sources: `PROTOCOL.md`, `RESULTS.md`, `LITERATURE.md`, and `fpquartic.py`.

= Open work

The next technical step is to make the square, twist, and theta gates systematic in a
parameterized cubic-carrier search, then seek a larger independently replayed witness or
a rigorous obstruction. Independent replay and PCC verification remain open here.
