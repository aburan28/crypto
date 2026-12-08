#set page(paper: "a4", margin: 20mm)
#set text(font: "DejaVu Sans", size: 10pt)
#set heading(numbering: none)
= Rust power-cache same-crate instruction control

The post-hoc same-crate control again recorded more function-inclusive instructions for the power-cache candidate on the 20 previously inspected S4 systems. Full basis results matched. This is an unreviewed local observation. [pcc:unverified]

#image("chart.svg", width: 100%)

The baseline, candidate and baseline repeat recorded 74656775, 75533673 and 74656775 Callgrind `Ir`, respectively, over 220 calls per arm. The candidate count was 1.174573% higher than the baseline. Each case contributed one precheck and ten calls per arm; repeated calls are not independent inputs. This is not a wall-time result. [pcc:unverified]

== Control and checks

Both versions were compiled as sibling modules in one Rust example, with shared production-library helpers. The baseline source was byte-identical to the split-domain source at commit `4031a420f8b550ff6f977ff1efb91c85d40ebaa8`. The protocol and binary hash were committed in draft PR 7221 before profiling. The binary SHA-256 is `80b7d6fba6df075123e9ade8cba3bda35e4c125e123af2f15c4d94de48689e07`; the fixture SHA-256 is `5a2794b97a56036d8935fd3d5f845168d076a6e618b9c718ccdf7e6f01cbdc7d`. These fixtures had already been inspected in the earlier screen. [pcc:unverified]

Each process checked complete basis equality. A producer-written Rust verifier checked seed coverage, digests, all 400 sample rows per process, Callgrind function and event labels, and the repeated baseline count. Independent review and a signed replay remain pending. [pcc:unverified]

== Boundaries

Callgrind 3.26.0 counted the basis functions and their callees. Shared helpers came from a hash-pinned prebuilt library whose complete source revision was not independently pinned. Even sibling modules may compile or lay out differently. The AMD Ryzen Threadripper PRO 9975WX host was contended, so the retained clock fields and command wall times are unsuitable for a timing comparison. The result describes only this panel and binary. [pcc:unverified]

The raw profiles, per-call CSVs, logs, inputs, Rust source, verifier and benchmark record accompany this report. The candidate remains unintegrated. Canonical ECDLP scoreboards and curve diagrams remain unchanged because this is a polynomial-kernel control without a full-query or matched-reference result.
