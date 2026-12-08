#set page(paper: "a4", margin: 15mm)
#set text(font: "DejaVu Sans", size: 9pt)
#set heading(numbering: none)
= Rust reciprocal reduction: instruction tradeoff

A Barrett reciprocal replaced tensor-contraction remainder operations. On 20 previously inspected small S4 cases, it used 12,434,875 instructions versus 12,795,815 for the reordered loop across the 12 smaller-field cases (2.82% fewer), but 8,717,618 versus 6,126,496 across eight larger-field cases (42.29% more). Instruction count does not measure division or multiplication latency and does not establish wall speed. [pcc:unverified]

#image("chart.svg", width: 100%)

All 28 complete basis outputs matched saved references; original baseline instruction and modeled cache repeats matched on every case. The producer Rust verifier reconciled 420 case files and rejected a mutated result. Twelve overflow-checked tests included 700,000 deterministic reciprocal checks across seven moduli and extreme inputs. The candidate is not integrated on this evidence. [pcc:unverified]

== Scope and limitations

Callgrind 3.26.0 recorded instructions and simulated L1/L2 misses on a contended host. The model omits physical L3 and timing effects. The 28 cases and candidate were informed by prior observations; larger cases within each field share a polynomial and original roots. The Rust binary used prebuilt helpers whose complete source revision was not independently pinned. Hardware counters were unavailable under current kernel permissions. A fresh holdout, clean source build, independent replay and isolated wall-time comparison remain necessary. [pcc:unverified]
