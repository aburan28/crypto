#set page(paper: "a4", margin: 18mm)
#set text(font: "DejaVu Sans", size: 9.5pt)
#set heading(numbering: none)
= Rust tensor loop-order instruction counts by case

The post-hoc per-case Callgrind replay recorded fewer candidate instructions in all 20 previously inspected S4 systems. The reduction ranged from 0.532684% to 17.957690%; the repeated baseline matched exactly for every case. This is unreviewed local evidence. [pcc:unverified]

#image("chart.svg", width: 95%)

Each cell contains one fixed input for the named field and domain width. The chart shows `100 × (baseline − candidate) / baseline` for each input. Each count covers one precheck and ten calls per arm; repeated calls on a case are not independent inputs. The observed variation is specific to this small panel. [pcc:unverified]

== Checks and provenance

The Rust orchestrator split the original frozen fixture into single-case files and ran baseline, candidate and repeated baseline in separate processes. Every process compared complete bases. It checked the saved reference digest and point count, all 20 sample rows per process, the `Ir` event and target function, fixture hashes and exact A/A counts. A separately written producer verifier re-read all 200 case inputs and raw files; changing a recorded count in a copied result caused rejection. No independent signed replay has been completed. [pcc:unverified]

The fixture SHA-256 is `f524523846a82d694c4f9b743924353fc869b8fc48f9531eb4a198f4e13c48ff`; the benchmark binary SHA-256 is `97b3fdd5817b69db9e7022f5ff887c48cddf76cc03fc626fb8545b93e1b39387`. The per-case plan was committed in draft PR 7229 before this replay, after the original aggregate and inputs had been inspected. The source copies were compiled as sibling modules with shared, hash-pinned prebuilt helpers whose complete source revision was not independently pinned. [pcc:unverified]

== Boundaries

Callgrind 3.26.0 collected function-inclusive instructions. Separate processes change allocation history: summed per-case counts need not match the earlier single-process aggregate. The AMD Ryzen Threadripper PRO 9975WX host was contended; CSV clock fields and recorded command wall time are unsuitable for timing comparisons. No conclusion about wall time, other grid sizes, or an end-to-end solve follows. [pcc:unverified]

Raw case inputs, profiles, CSVs, logs, the verifier and benchmark record accompany this report. Canonical ECDLP scoreboards and curve diagrams remain unchanged because this is a bounded polynomial-kernel diagnostic without a full-query or matched-reference result.
