#set page(paper: "a4", margin: (x: 17mm, y: 16mm))
#set text(font: "Libertinus Serif", size: 11pt, fill: rgb("#17334a"))
#set par(leading: 0.62em)
#let run = sys.inputs.at("mode", default: "results") == "run"
#let label = if run { "Run record" } else { "Results" }
#let root = "https://github.com/isogeny-labs/crypto/blob/codex/pencil-geometry-controls/research/pencil_geometry_controls_20261211/"
#let cite(path, body) = link(root+path, text(fill: rgb("#176e65"), underline(body)))
#let section(body) = block(above: 13pt, below: 5pt, text(size: 14pt, weight: "bold", body))
#text(size: 10pt, fill: rgb("#176e65"), weight:"bold")[PENCIL GEOMETRY  /  #upper(label)   ·   11 DEC 2026   ·   PR 7801]
#v(5pt)
#text(size: 23pt, weight: "bold")[#if run [Two finite-field surveys] else [How coordinates change the cost of rebasing]]
#v(5pt)
#if run [
  Both local survey modes completed, with 80 conics and 40 cubics, each presented four ways.
  Every member passed its prescribed geometric and lexicographic checks.
  The raw files contain 48 base rows, 480 member rows and 240 phase counts.
] else [
  On the diagonal cubic pencil over $bb(F)_(13)$, changing generators added *1,754 field multiplications* in the original coordinates. After the shear, the same change added *48*. The two costs refer to the full pencil, including base computations and verification.
]
#v(6pt)
#image("reports/run-20261211T2032Z/multiplications.svg",width:100%)
#text(size:9pt)[Run 20261211T2032Z. Each bar sums five phase rows for one degree, field and presentation. The fields and pencils are fixed. Counts are exact, with no sampling interval. #cite("totals.csv","Totals") · #cite("conic.csv","Conic phases") · #cite("cubic.csv","Cubic phases")]
#if run [
  #section[Inputs and controls]
  Mixed and diagonal conic pencils used primes 5, 7, 11 and 13. The diagonal cubic used 11 and 13. The Hesse cubic used 5 and 7. Each sweep includes every rational parameter and projective point. All fixtures were deterministic. Each original presentation was paired with a shear, a change of generator basis, and their composition. The conics reproduce previous fixtures.

  #section[Execution and evidence]
  On local x86-64 Linux, build #cite("verify.rs","verify.rs") at commit
  `ce40d70f9f` using Rust 1.100.1, edition 2021, `-O -Dwarnings`.
  One process for each of `conic` and `cubic` had a 30-second cap.
  Both exited zero. No timeout, failed check or exclusion occurred. The approved local exception covered these two modes after the checkpoint upload failed. Host isolation and timing were outside the study.

  #section[Review]
  The separate #cite("review.rs","record checker") recovered all rational witnesses by formula, matched the
  #cite("conic.tsv","conic") and #cite("cubic.tsv","cubic") audit streams and checked the 12 predicted cost differences. Each total charges conversion, construction, incidence, ranks and verification. Integer bookkeeping, enumeration and file I/O are outside the field-operation counts. #cite("PROTOCOL.md","Frozen protocol") · #cite("README.md","Commands and derivation")
] else [
  #section[Why the operation count changes]
  Replacing generators $(F,G)$ by $(F,F+G)$ preserves the base ideal. For the original diagonal cubic, the second generator gains an $X^3$ term. This costs seven extra multiplications at each of 183 projective points. Other additions to the multiplication count are 398 for Hilbert elimination, 27 for the nine base checks and 48 for setup. After the shear the term was present already. Only the extra setup remains.

  #section[What survives transport]
  Singular point sets and base points matched after transport. The graded quotient dimensions agreed through degree six. A graded change of variables gives equality in every degree. The shear changed the lexicographic leading monomial for 22 of 120 members, including eight smooth conics. Changing the generator basis alone preserved all matched leading monomials.

  #section[Scope]
  These are four structured families. Costs depend on this evaluator, term order and row reduction. The study reports finite-field counts for a geometric verification task. The single-target complexity question remains open.
  #cite("README.md","Proof and cost derivation") · #cite("reports/run-20261211T2032Z/run.pdf","Run report") · #cite("PROTOCOL.md","Frozen fixtures")
]
