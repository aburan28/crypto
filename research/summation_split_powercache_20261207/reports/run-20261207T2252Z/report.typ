#set page(paper: "a4", margin: 20mm)
#set text(font: "DejaVu Sans", size: 10pt)
#set heading(numbering: none)
= Rust S4 interpolation power-cache instruction screen

The predeclared power-cache candidate returned the same full bases on the 20 fixed S4 systems, but recorded more function-inclusive instructions than the current baseline on this panel. This is an unreviewed local observation. [pcc:unverified]

#image("chart.svg", width: 100%)

The baseline, candidate and baseline repeat recorded 74884376, 75636314 and 74884376 Callgrind `Ir`, respectively, over 220 basis calls per arm. The candidate count was 1.004132% higher than the baseline. Each case contributed one precheck and ten calls per arm; repeated calls on one case are not independent inputs. The result is a negative screen, not a wall-time result. [pcc:unverified]

== Workload and checks

The panel contains 20 domain-separated seeds across five prime fields and four widths. It was frozen in draft PR 7220 before its first solver replay. The fixture SHA-256 is `5a2794b97a56036d8935fd3d5f845168d076a6e618b9c718ccdf7e6f01cbdc7d`; the optimized Rust binary SHA-256 is `36392eefc922128663f4b1dfd91ddcb65755d858b48aa0e37855cf8103e3dca0`. Every arm returned full bases matching the paired baseline. A producer-written Rust verifier checked seed coverage, complete digest equality, the 400 sample rows per run, function and event labels, and baseline A/A equality. A signed independent replay remains pending. [pcc:unverified]

== Boundaries

Callgrind 3.26.0 collected instructions in each basis function and its callees. The baseline was linked from a prebuilt production library; the candidate was compiled in the example. That library is hash-pinned but its complete source revision was not independently pinned, and the compilation boundaries may affect code generation. A clean source build and review are required before a production decision. The AMD Ryzen Threadripper PRO 9975WX host was contended; CSV clock fields and recorded command wall times are unsuitable for timing comparisons. [pcc:unverified]

The input manifest, Rust sources, verifier, raw profiles, CSVs, logs and benchmark record accompany this report. The candidate is not integrated. Canonical ECDLP scoreboards and curve diagrams remain unchanged because this is a narrow polynomial-kernel diagnostic, with no full-query or matched-reference result.
