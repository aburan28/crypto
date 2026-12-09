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


= A pattern for `p + 1` in index calculus: what the repository already
measured, and what is left
<a-pattern-for-p--1-in-index-calculus-what-the-repository-already-measured-and-what-is-left>
Goal pinned 2026-12-09 (`docs/ACTIVE.md`). Class of this document: a
#strong[research search] of the committed evidence. It runs no new
experiment and claims no improvement. Every figure is copied from the
cited file; nothing is recomputed except one unit conversion (394.5× rho
to 8.62 bits).

== Answer
<answer>
#strong[No new `p + 1` pattern.] Every channel through which `p + 1` can
reach a prime-field index calculus has already been built or measured in
this repository, and every one is null or refuted. The three that need a
decision are listed under \"What is left\" below.

== Where `p + 1` acts, and what was measured
<where-p--1-acts-and-what-was-measured>
`p + 1` is the order of the norm-one torus `T₂(F_p) ⊂ F_{p²}*`, and it
is the group order of every supersingular prime-field curve (`p > 3`).
It enters index calculus in four ways.

#align(center)[#table(
  columns: 3,
  align: (col, row) => (left,left,left,).at(col),
  inset: 6pt,
  [channel], [evidence in the repository], [verdict],
  [Dickson-torus #emph[set] as an x-base, `2^t ∣ p + 1` (A5a, toy)],
  [κ `1.0172`, upper limit `1.0886`: \"indistinguishable from random\"
  (`AR:EV-PFDR-ad6274`); `docs/ic/factor-base-encyclopedia/README.md`
  A5a],
  [null],
  [P-256 Dickson-torus campaign, `v₂(p+1) = 96` (A5b, 24 rounds,
  2026-10-04..06)],
  [depth-18 trace coset, 131,239 negation-folded columns; charged cost
  144.4 bits above rho (round 18), 32.69 (19), 19.419 (20); 0 FB1
  relations in 8,413,312 small multiples and 5,986,344 Dickson-block
  sums (round 21); selected base 394.5× rho (round 24); \"refuted at
  16–144 bits above rho\"],
  [refuted, never at or below rho],
  [Dickson-torus #emph[tower] as a PKM tower (A5c, PR \#1893)],
  [torus `D` \= split Dickson `D` in all 16 cells at 24 and 31 bits;
  same width and steps; at P-192/P-256 in the 82-cell generic-field grid
  (PR \#1942)],
  [`H_same`: same F4 computation on different numbers],
  [Coincidence-multiplier census over Dickson, geometric and quadratic
  bases (`EXP-PFDR-2d36f9-R2-FAM`, 19,887 jobs, 16–32 bits)],
  [Dickson slope of `log₂ κ` on `log₂ N`: −0.0047 \[−0.0130, 0.0041\]
  and −0.0014 \[−0.0088, 0.0070\] against the break-even `1/3`],
  [`O-SUB-BE`: far below break-even],
  [Supersingular auxiliary curve with group order `p + 1` (PR \#1947)],
  [`D` equals the ordinary tower\'s in all 14 cells; not
  Möbius-equivalent to the torus (0 of 12,969 `y² = x³ − x` sets, one
  partial match)],
  [`H_same` fails, no gain],
)
]

#image("figures/a5b_bits_above_rho.png")

The one place `p + 1` gives a #strong[different kind] of object, not a
better base, is the supersingular case: `#E = p + 1` and the embedding
degree is `k = 2`, so the MOV/Frey–Rück map sends the ECDLP into
`F_{p²}*`. That is the known transfer shape (the `k` is small), not an
index-calculus pattern on `E(F_p)`, and it needs a priced model before
any security statement. The earlier survey
(`research/elliptic_snfs_survey_20261016`) and idea
`IDEA-20261022-e5b3a4` cover it; this document does not.

== Structure in `p + 1` for the NIST primes (from committed notes)
<structure-in-p--1-for-the-nist-primes-from-committed-notes>
For P-192 (`2^n − 2^k − 1`), P-256 and P-521 the Solinas form forces a
cyclotomic factorisation of `p + 1`
(`research/notes/cm-isogeny/RESEARCH_NIST_SOLINAS_STRUCTURE.md` §2, §6;
`.../RESEARCH_NIST_CYCLOTOMIC_POINT_HEIGHTS.md`): P-256 has
`p + 1 = 2^96·(2^64 + 1)·(2^96 − 2^64 + 1)`. The note states that ECDLP
is unaffected and that the smoothness is benign for the elliptic curve
group. The controlled re-test of that note\'s comparative claims
withdrew the \"outlier\" reading of the `n − 1` smooth part. My Solinas
order census of 16–22-bit primes
(`research/solinas_distribution_20261023/`) found the `#E` distribution
within the Frobenius matrix model for the prime\'s residue class.

== What is left, and why none is started here
<what-is-left-and-why-none-is-started-here>
+ #strong[Odd torus subgroups as bases.] A5b used only the `2^96` part
  of `p + 1`. The odd cyclotomic factors (for P-256:
  `2^64 + 1 = 274177 · 67280421310721` and `2^96 − 2^64 + 1`) give other
  cyclic subgroups of `T₂`, hence other Dickson-type x-sets. This is a
  different set but the same #emph[kind] of set as the one the census
  measured (slope ≈ 0), so the prior is a null. It is cheap only at
  small sizes (the census already ran 16–32 bits). #emph[Heuristic
  estimate, unmeasured.]
+ #strong[Twist-closed relations.] `#E + #E' = 2(p + 1)` for the
  quadratic twist `E'`. A relation among points of `E(F_{p²})` with
  `x ∈ F_p` that mixes `E` and `E'` points projects, on the `r`-part, to
  a relation among the `E` points alone (the `E'` points are killed by
  multiplying by `#E'` when `r ∤ #E'`), so mixing buys nothing.
  #emph[Derived, not measured.]
+ #strong[P-384 `p + 1` and `n ± 1`.] The Solinas note lists P-384 and
  P-521 as open. P-521\'s `p + 1 = 2^521` is trivial. P-384\'s
  `p + 1 = 2^32·(352-bit cofactor)` is a factoring task, not an
  index-calculus pattern, and would change no verdict above.

== What this does not show
<what-this-does-not-show>
- It is a read of committed evidence, with no new measurement. The cited
  results carry their own limits: A5b is one 256-bit prime; the census
  runs at 16–32 bits; the tower measurements are at 24 and 31 bits.
- A null on every tested set is not a proof that no `p + 1` structure
  helps. It is evidence about Dickson, geometric and quadratic x-sets
  and the torus towers.
- Sources checked: no `research-kb` server was available in this session
  (\"KB unavailable\"), so the sources are
  `repo:docs/ic/factor-base-encyclopedia/README.md`,
  `repo:docs/ic/LEADERBOARD.md`, `repo:research/notes/cm-isogeny/*`,
  `repo:research/pkm_dickson_torus_20261015/`,
  `repo:research/pkm_supersingular_aux_20261015/` and
  `repo:research/pfdr_other_families_20261101/`, found by search. The
  lead atlas in `crypto-autoresearcher` (`knowledge/leads/ecdlp/`,
  `tools/lead_atlas.py`) is unreadable in this container (the files are
  encrypted), so it was not consulted. This is a gap in the novelty
  check.
- Every number is `[pcc:unverified]`: no pcc claim id was looked up.
