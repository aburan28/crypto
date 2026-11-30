# Degree-311 benchmark completion inventory

User objective: keep going until the benchmarks here are exhausted. Continue
the authorized local/Git-custody execution scope. The concrete implemented
map has degree 311 on standard P-192; Round-72 is a separate open extractor.

| Requirement | Evidence to produce | Current status |
|---|---|---|
| Same-map external timing | Matched Rust/PARI CPU and wall, full outputs | Implementing |
| All existing evaluator paths | Rust direct/paired/trace/polynomial; GMP direct/rational; PARI | Seven-family matrix planned |
| Input reuse variation | One repeated point, original six-point panel, forty signed points | Three workloads planned |
| Same-run addition units | Rust/GMP/PARI/OpenSSL affine addition with fixed addend [17]G and the same full-output contract | Four reference families planned; includes doubling and infinity cases |
| Equivalent call boundary | Canonical native input, source validation, map, target validation, canonical 49-byte full-point output | Implementing |
| Setup charged separately | Source/field/kernel, D, rational construction, representation import, qualification and memory snapshots | Implementing; no cold-latency claim from single setup sample |
| Noise and repeatability | Two identical arms per family/workload, nine paired rounds, both clocks | Freeze before run; retain failures |
| Cost/correctness ledger | Full output equality, Rust operation counts, opaque native-library accounting, stage times and memory | Implementing |
| Publication | Native raw receipts, benchmark record, report/plots/PDF, dashboard/progress and PR | Pending execution |
| Other external engines | Sage standard/square-root Vélu and Magma IsogenyFromKernel inventory | Not installed; assess after available matrix |
| Walk/cadence/carrier implications | Existing conditional overhead model only; no implemented carrier/return/walk benchmark located here | Remains separate; no optimal m inference |

The GMP direct evaluator used during replay is also executable and will be
included, making seven families rather than the initial six-family summary.
No old run or failed A/A control is replaced. There is no new algorithmic
speed claim before measurements and controls pass. [pcc:unverified]

The complete first matrix is seven map families plus four addition references:
33 family/workload cells, 22 arms, 594 measured batches and 66 warm-up batches.
The addition references allow conditional overhead thresholds from this run's
own ratios. They do not supply carrier/return/walk costs or optimize cadence.

Sources checked (KB unavailable): the wrapper reports no executable. Reviewed
this study's frozen basefield/pari/replay protocols and source, official PARI
API and released ellisog.c, Sage's standard and square-root Vélu references,
and the Magma IsogenyFromKernel handbook entry. Sage square-root Vélu accepts
finite fields and odd-order kernel points; changing to the extension-field
model would require checking the exact codomain/model and charged descent.
No matched published degree-311/P-192 timing was located in these sources.

- https://pari.math.u-bordeaux.fr/dochtml/html-stable/Elliptic_curves.html#ellisogeny
- https://doc.sagemath.org/html/en/reference/arithmetic_curves/sage/schemes/elliptic_curves/hom_velusqrt.html
- https://magma.maths.usyd.edu.au/magma/handbook/text/1551

PARI 2.19.1 and GMP 6.3.0 are already built. Rust 1.100.1 uses the existing
workspace toolchain with RUSTUP_HOME/CARGO_HOME explicitly set. Python is
used only for repository records/reporting and the existing isolation tool;
all crypto, benchmark loops, timers, ratios and A/A decisions are native.
