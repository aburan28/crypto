// Some definitions presupposed by pandoc's typst output.
#let blockquote(body) = [
  #set text( size: 0.92em )
  #block(inset: (left: 1.5em, top: 0.2em, bottom: 0.2em))[#body]
]

#let horizontalrule = [
  #line(start: (25%,0%), end: (75%,0%))
]

#let endnote(num, contents) = [
  #stack(dir: ltr, spacing: 3pt, super[#num], contents)
]
#show terms: it => {
  it.children
    .map(child => [
      #strong[#child.term]
      #block(inset: (left: 1.5em, top: -0.4em))[#child.description]
      ])
    .join()
}

#let conf(
  title: none,
  authors: none,
  date: none,
  abstract: none,
  cols: 1,
  margin: (x: 0.8in, y: 0.8in),
  paper: "us-letter",
  lang: "en",
  region: "US",
  font: ("Libertinus Serif", "New Computer Modern", "DejaVu Sans"),
  fontsize: 10pt,
  sectionnumbering: none,
  doc,
) = {
  set page(
    paper: paper,
    margin: margin,
    numbering: "1",
  )
  set par(justify: true)
  set text(lang: lang,
           region: region,
           font: font,
           size: fontsize)
  set heading(numbering: sectionnumbering)

  if title != none {
    align(center)[#block(inset: 2em)[
      #text(weight: "bold", size: 1.5em)[#title]
    ]]
  }

  if authors != none {
    let count = authors.len()
    let ncols = calc.min(count, 3)
    grid(
      columns: (1fr,) * ncols,
      row-gutter: 1.5em,
      ..authors.map(author =>
          align(center)[
            #author.name \
            #author.affiliation \
            #author.email
          ]
      )
    )
  }

  if date != none {
    align(center)[#block(inset: 1em)[
      #date
    ]]
  }

  if abstract != none {
    block(inset: 2em)[
    #text(weight: "semibold")[Abstract] #h(1em) #abstract
    ]
  }

  if cols == 1 {
    doc
  } else {
    columns(cols, doc)
  }
}
#show: doc => conf(
  cols: 1,
  doc,
)


= `p + 1` leftovers: P-384 factorisation and the twist-closure check
<p--1-leftovers-p-384-factorisation-and-the-twist-closure-check>
Follow-up to
#link("../p_plus_1_pattern_20261209/README.md")[`research/p_plus_1_pattern_20261209/`].
Both items are #strong[exact computations]; neither is an index-calculus
measurement.

== P-384: `p + 1` is fully factored
<p-384-p--1-is-fully-factored>
`p = 2^384 − 2^128 − 2^96 + 2^32 − 1`, and with `x = 2^32`

`p + 1 = 2^32 · (x − 1)(x + 1)(x² + x + 1)(x⁷ − x⁶ + x⁵ + x − 1)`,

from the integer polynomial identity
`t^11 − t^3 − t^2 + 1 = (t − 1)(t + 1)(t² + t + 1)(t⁷ − t⁶ + t⁵ + t − 1)`.
Trial division of the four factors to `2^26` leaves one prime:

`p + 1 = 2^32 · 3² · 5 · 7 · 13 · 17 · 97 · 101 · 193 · 241 · 257 · 641 · 673 · 1163 · 65537 · 1,075,237 · 6,700,417 · 22,253,377 · P188`

with `P188 = 213458640757090462592068633975230757544124954331352889061`.
Verified by #link("verify_p384_pplus1.py")[`verify_p384_pplus1.py`]
(output #link("p384_pplus1.json")[`p384_pplus1.json`]): the product
equals `p + 1`, `p` is prime, and every factor passes BPSW and 50
Miller–Rabin rounds. Every factor below `2^26` is certain;
#strong[`P188` is a probable prime, not proven].

The largest prime factor has 188 bits and the smooth part has 197 bits,
so the P-384 torus `T₂(F_p)` has a 197-bit smooth-order subgroup. This
closes the `p + 1` part of the Solinas note\'s open item 5 for P-384;
its `p − 1`, `n ± 1`, twist and CM-discriminant factorisations are not
done here. This changes no verdict on index calculus: the earlier
evidence map (`p_plus_1_pattern_20261209`) already treats the torus as
null.

#image("p384_factors.png")

== Twist closure: no mixed relations
<twist-closure-no-mixed-relations>
#link("../../examples/twist_closure_check.rs")[`examples/twist_closure_check.rs`]
enumerates every point of 168 curves over primes 101 to 331 (34,812
curve points and 35,540 twist points) and embeds the twist in
`E(F_{p²})`. Output
#link("twist_closure_output.txt")[`twist_closure_output.txt`]:

- points shared by `E(F_p)` and the embedded twist with `y ≠ 0`:
  #strong[0];
- zero-sum triples of type (E, E, T) or (E, T, T) with `y ≠ 0`:
  #strong[0];
- zero-sum 4-tuples (E, E, T, T) whose E-part has `y ≠ 0`: #strong[0].
  There are 6,274,412 whose E-part is a nonzero 2-torsion point; those
  are a pure E relation and a pure twist relation that each sum to the
  same 2-torsion point.

So a relation that mixes points of `E` and of its twist splits into a
relation among `E`-points and one among twist points, up to 2-torsion. A
base closed under the twist adds relations only in the twist group.

== What this does not show
<what-this-does-not-show>
- `P188` is a probable prime only.
- The twist check is exhaustive only at the small primes listed; the
  statement for large `p` is the group-theory argument (the two
  subgroups of `E(F_{p²})` meet only in the points with `y = 0`), which
  the enumeration confirms and does not replace.
- Neither item measures index-calculus cost.
