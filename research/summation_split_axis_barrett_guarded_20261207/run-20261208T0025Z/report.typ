#set page(paper: "a4", margin: 15mm)
#set text(font: "DejaVu Sans", size: 9pt)
#set heading(numbering: none)
= Guarded Rust reciprocal: instruction tradeoff

This variant uses a Barrett reciprocal only for the existing overflow-safe batched path. On 20 previously inspected small S4 cases it used 13,113,105 instructions versus 12,795,880 for the reordered loop across 12 smaller-field cases (2.48% more), and 6,051,088 versus 6,126,529 across eight larger-field cases (1.23% fewer). Instruction count does not measure division or multiplication latency and does not establish wall speed. [pcc:unverified]

#image("chart.svg", width: 100%)

All 28 full bases matched saved references; repeated original baseline instruction and modeled L1 counts matched in every case. Modeled unified-cache counts matched on 27 cases and differed by one miss in the remaining case. The producer Rust verifier reconciled 420 case files and rejected a mutated result. Twelve overflow-checked tests included 700,000 deterministic reciprocal checks across seven moduli and extreme inputs. The candidate is not integrated on this evidence. [pcc:unverified]

== Scope and limitations

Callgrind 3.26.0 recorded instructions and simulated L1/L2 misses on a contended host. The model omits physical L3 and timing effects. The conditional rule and 28 cases were informed by prior results; larger cases within each field share a polynomial and original roots. The Rust binary used prebuilt helpers whose complete source revision was not independently pinned. Hardware counters were unavailable under current kernel permissions. A fresh holdout, clean source build, independent replay and isolated wall-time comparison remain necessary. [pcc:unverified]
