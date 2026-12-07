#set page(paper: "a4", margin: 20mm)
#set text(font: "DejaVu Sans", size: 10pt)
#set heading(numbering: none)
= Native split-domain S4 instruction-count confirmation

The fixed confirmation panel records a lower aggregate Callgrind instruction count for the bounded modular-arithmetic candidate across 20 finite-field S4 systems. The baseline A/A count repeated exactly. This is an unreviewed local observation. [pcc:unverified]

#image("chart.svg", width: 100%)

The baseline recorded 100754454 instructions and the candidate recorded 73631571 instructions over 220 basis calls per arm. The baseline A/A run recorded 100754454 instructions. The candidate count is 26.919786% lower, derived as 100 times the difference divided by the baseline. These counts cover the basis functions and their callees. The 220 calls comprise one verification and ten sample calls per each of 20 fixed systems. Repeated calls to a system are not independent inputs. [pcc:unverified]

== Workload and controls

The Rust release binary was built with rustc 1.100.1 and had SHA-256 `0823a1e66bd84e16c94551f713c16ed53d81b244028fae3fec9dd16ff073e305`. The fixture TSV had SHA-256 `b2a3266f5fd866ae0a6e1452f7810c5944e882c24940ea120b0d44ddfbbb4012`. Inputs cover five prime fields and four domain widths, with one SHA-256-derived seed per cell. Each fixture carries a nondegenerate planted S4 relation. [pcc:unverified]

Each process verified all 20 full basis results and recorded 400 sample rows covering both arms. A Rust verifier checked seed sets, trial and arm coverage, matching per-case basis digests across all runs, Callgrind event labels and function names, and A/A equality. The producer wrote that verifier and the raw measurements. Independent review and a signed replay remain pending. [pcc:unverified]

== Measurement boundaries

Callgrind 3.26.0 collected `Ir` only while the respective basis function and its callees executed. Fixture generation and other phases lie outside the count. The baseline was compiled into the example crate and the candidate into the library crate, so compilation boundaries can affect the comparison. The run used an AMD Ryzen Threadripper PRO 9975WX host with other work active. Runner clock fields and command wall times are unsuitable for a wall-time comparison. The result describes this fixed panel and compilation profile. [pcc:unverified]

The raw `.callgrind`, `.csv`, `.log`, host record, frozen seed and input files, Rust verifier, and machine-readable summary accompany this report. Canonical ECDLP scoreboards and curve diagrams were left unchanged because this is a bounded polynomial-kernel measurement. No claim is made about an end-to-end solve.
