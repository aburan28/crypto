#set page(paper: "a4", margin: 20mm)
#set text(font: "DejaVu Sans", size: 10pt)
#set heading(numbering: none)
= Rust S4 tensor loop-order instruction screen

The predeclared tensor loop-order candidate returned matching complete bases and recorded fewer function-inclusive instructions on 20 fixed S4 systems. The baseline repeat matched. This is an unreviewed local observation. [pcc:unverified]

#image("chart.svg", width: 100%)

The baseline, candidate and baseline repeat recorded 76207508, 69416834 and 76207508 Callgrind `Ir` over 220 basis calls per arm. The candidate count was 8.910768% lower. Each case contributed one precheck and ten calls per arm; repeated calls on the same case are not independent inputs. This is not a wall-time result. [pcc:unverified]

== Workload and checks

The panel contains 20 domain-separated seeds across five prime fields and four widths, frozen in draft PR 7222 before solver replay. The fixture SHA-256 is `f524523846a82d694c4f9b743924353fc869b8fc48f9531eb4a198f4e13c48ff`; the Rust binary SHA-256 is `97b3fdd5817b69db9e7022f5ff887c48cddf76cc03fc626fb8545b93e1b39387`. Each process compared complete bases. A producer-written Rust verifier checked seeds, basis digests, 400 sample rows per process, function and event labels, and baseline A/A equality. A separate producer-written Rust algebraic checker matched the digests and checked reduced bases, S-pairs, input reductions and the finite grid; one deliberately changed basis was rejected. Independent review and a signed replay remain pending. [pcc:unverified]

== Boundaries

The two source copies were compiled as sibling modules with shared production-library helpers. The helpers came from a hash-pinned prebuilt library whose complete source revision was not independently pinned. Sibling modules can still differ in code generation and placement. The AMD Ryzen Threadripper PRO 9975WX host was contended; retained clock fields and command wall times are unsuitable for timing comparisons. A clean source build, independent review, and isolated timing remain outstanding. [pcc:unverified]

Raw profiles, per-call CSVs, logs, inputs, Rust source, verifiers and benchmark record accompany this report. The experimental candidate is not yet integrated. Canonical ECDLP scoreboards and curve diagrams remain unchanged because this is a polynomial-kernel measurement without a full-query or matched-reference result.
