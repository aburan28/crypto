#set page(paper: "a4", margin: 18mm)
#set text(font: "Liberation Sans", size: 10pt)
#set par(justify: false, leading: 0.6em)
#set heading(numbering: none)
#let data = json("sources.json")
#let source(id) = {
  let row = data.sources.find(s => s.id == id)
  link(row.url)[#id]
}
= P-192 carrier and CM evidence audit
2026-12-08 · Source review · No new scientific run

The earlier statement of practically free canonicalization and a “true sqrt(10)
acceleration” is not established by the retained evidence. The published
carrier report explicitly leaves the same-curve return and quotient walk open.
This is an evidence correction, not a proof that such a construction is
impossible. #source("S1") [pcc:unverified]

#image("evidence.svg", width: 100%)
_Dashed edges identify missing implications. Published components are shown
at their stated scope; the diagram is not an isogeny graph or a timing plot._

== What changes in the interpretation
- A cheap matrix action does not by itself establish canonical representative
  computation, an equivariant transition, or collision behavior. #source("S2")
- The transported carrier is in E-prime to the fourth power. Order five on
  the degree-311 kernel does not establish a five-step ideal-class cycle or
  cheap same-curve return. #source("S1")
- Smaller class number or L-value supplies neither the required invariant
  constructor nor its cost. The circuit-level extraction statement is
  conditional, and its positive fixtures contain the public scalar.
  #source("S3") #source("S4")
- Round60's zero-order norm loses information required by the marked response;
  its argument is interface-specific, not a general complexity lower bound.
  #source("S5")

These are source assessments, not newly verified theorems. [pcc:unverified]

#pagebreak()
== Existing results and their limits
The Fp5 pole study reports agreement on supplied-kernel poles and selected
signed finite inputs, with a retained pole-path regression. Arbitrary Fp5
coverage remains outside that study. Its counters are API calls, not equal-cost
machine operations or measured physical speed ratios. The signed study
distinguishes base-x and extension-jet paths and charges setup separately;
extension-field kernel coordinates alone do not measure every query's cost.
#source("S1") #source("S7") [pcc:unverified]

The public-coverage study reports no hits on its three retained targets through
the tested prefix ending at index 4095. The prefixes overlap and the four arms
repeat computations on those same targets. It explicitly discloses historical
scalar-based fixture names. This is a bounded negative observation, not a
full-order result. #source("S8") [pcc:unverified]

== Local reconstruction review
The unpublished prototype remains local and is excluded from this PR.
The source and log hashes are in local-review.json; those hashes do not amount
to remote source custody or a reproducible published implementation.
[pcc:unverified]

1. The retained compile log fails at packed.cpp:164. No executable or scientific
   result was produced. The reviewer read the log; it did not recompile.
2. qualify.sh:49-52 accepts exit 1 without checking the native failure artifact
   and intended error. A launcher failure can satisfy that shell condition.
3. Failure reporting can omit completed reference and qualification ledgers;
   algebra-control work is only published after the entire function returns.

These are static findings and one retained builder observation. No repair,
scientific execution or target search occurred in this audit. The prototype
is unqualified. Its constant two-channel surface scope does not qualify the
full marked response. #source("S6") [pcc:unverified]

== Requested work and outstanding obligations
The bounded source and CM review is complete. The requested packed-product
run and qualification are not completed; this audit does not replace that
workload. The advertised orbit speedup is not established, and full-order
scalar extraction remains unresolved. No scalar recovery is reported.
[pcc:unverified]

Mathematical assessment and correctness review remain within scope.
Development or execution of tooling aimed at private-scalar recovery from
real-world targets is outside this continuation's assistance boundary.
This is distinct from implementation defects and open mathematics.
[pcc:unverified]

== Custody and source limitations
Published inputs are pinned to commit #text(size: 8pt)[#data.commit].
The KB wrapper was unavailable, so this is a bounded direct-source review,
without a global absence or novelty claim. Published source is not independent
verification of every mathematical statement. No PCC claim, benchmark record,
timing ratio, optimal trigger schedule or security-level estimate is added.
[pcc:unverified]

No new measurements change the canonical performance charts. The named
studies already state the limitations corrected in the supplied narrative.
README.md and sources.json retain the detailed scope and full source links.
[pcc:unverified]

#pagebreak()
== Pinned source index
#for row in data.sources {
  block(breakable: false)[
    *#row.id* — #row.title \
    #link(row.url)[#text(size: 8pt)[#row.path]] \
    Section: #row.section
  ]
}

The source manifest binds exact Git blob IDs and SHA-256 digests. Local draft
hashes have a different custody status and are recorded separately.
