---
title: "P-192 degree-311: external PARI qualification"
date: "2026-11-29"
geometry: margin=20mm
fontsize: 10pt
papersize: a4
---

**PARI 2.19.1 passed all 16 frozen checks.** Given the source curve and the
kernel polynomial D, its native constructor reproduced the complete
normalized map and codomain. Its application routine matched all **28 stored
and 12 additional signed full-point outputs**. The single local call exited
0, with matching pre/post manifests and no retry. [pcc:unverified]

## What the external implementation checked

The source is standard P-192, `EC1P192Cp192h20829656e5e9`. The imported D is
monic of degree 155. The prior separate GMP replay reconstructed it from all
310 nonzero points of the order-311 kernel over the specified degree-five
extension. This stage imports D and checks the resulting map; it does not
repeat that extension-field kernel reconstruction.

The adapter calls upstream `ellisogeny(E,D,0,0,1)`. Expected N, M and target
coefficients are withheld from that constructor and compared afterward.
The full result agrees with

$$ (x,y)\longmapsto\left(\frac{N(x)}{D(x)^2},
                         \frac{yM(x)}{D(x)^3}\right). $$

PARI returns exactly D, N and yM, including every coefficient and sign, and
all five target Weierstrass coefficients. It then applies its own returned
map using `ellisogenyapply`. Input points are also reconstructed by PARI
scalar multiplication from the standard generator. Both output coordinates
and membership in the target curve are checked. [pcc:unverified]

![External construction and comparison. Expected numerators and outputs are comparison inputs only. Source: qualify.cpp and the retained result.](qualification-flow.png){width=95%}

| Frozen check group | Observed result |
|---|---|
| Construction | D/N/M degrees 155/311/465, all coefficients and target match |
| Stored fixtures | All 28 signed full points match |
| Additional fixtures | All 12 signed full points match the GMP replay |
| Group controls | Eight additive pairs, infinity and both subgroup-order checks pass |
| Negative controls | Negated y-map, changed output, noncanonical residue and off-curve input rejected |

The additional scalars are 512, 1024, 4093, 65537, 104729 and 1000003, each
with both signs. They were fixed before the GMP run and were not selected
after seeing PARI outputs. They are reproducibility controls, not random
holdouts. The source and all acceptance criteria were frozen in PR #5755
before this execution. [pcc:unverified]

## Execution, provenance and limits

The official PARI source archive checksum was checked before building
version 2.19.1 (released 2026-11-15). Native configuration used GMP 6.3.0,
GCC14.2, a single-thread engine, no readline and no graphics. The C++17 adapter
compiled at -O2. Source, dependency, library, input and copied executable
hashes are retained in `INPUTS.sha256`; the full upstream and adapter build
logs are in `BUILD.txt`.

Toy controls passed before source publication and again inside the qualifier:
the explicit degree-three map on $y^2=x^3+1$ over F7, all 12 rational points,
all 144 ordered additive pairs and the kernel pole. No native build or
P-192 execution failed. [pcc:unverified]

One native process ran on CPU0 with a 120-second timeout, 2-GiB virtual-memory
ceiling and 256-MiB PARI stack. The recorded whole-process duration is
56,270,922 ns and peak RSS is 34,248 KiB. **These are resource receipts, not
query measurements.** The process includes input parsing, toy controls,
construction, polynomial comparisons, scalar multiplication, output checks
and serialization; no matched timing arm or repeated timing rounds exist.
Do not divide this duration by the number of fixtures or compare it with
previous per-query medians.

| Retained artifact | Role |
|---|---|
| `PROTOCOL.md` | Frozen question, all 16 acceptance checks and resource cap |
| `qualify.cpp`, `build.sh`, `run-local.sh` | Native adapter and reproducible commands |
| `INPUTS.sha256`, `BUILD.txt` | Frozen hashes, exact upstream version and build logs |
| `runs/local-20261129-a/result.json` | All checks, constructed coefficients and 40 outputs |
| `runs/local-20261129-a/output-sha256.txt` | Hashes of every retained raw record |

Raw result SHA256 begins `f0d9db5e4aa5dc9d`; the complete digest is in the
output manifest. Execution source is commit `8410d78823e`; the full commit
is retained in `source-commit.txt`. All raw records stay loose because the
manifest and dashboard/exporter require their individual repository paths.
No S3 upload or benchmark admission is asserted.

This is agreement with an external library's implementation, operated by
the same author and on the same host. PARI and the separate GMP replay share
the GMP integer backend, while their isogeny and polynomial code paths are
distinct. It is not an independent reviewer signature or formal proof.
The adapter validates arbitrary-input membership itself before invoking the
upstream map application; this is variable-time public-fixture research code.

Primary sources are the official PARI release/checksum page, the
`ellisogeny`/`ellisogenyapply` API and released `src/basemath/ellisog.c`.
Exact links, relevant source lines and build settings are in `PROTOCOL.md`.
The research KB executable was unavailable; repository records and those
primary sources supplied the review. These are standard isogeny formulas.

The next performance experiment must compare the existing polynomial
evaluator and PARI on the same signed inputs and host, with equivalent
validation/normalization, separate setup and query accounting, paired rounds
and identical-arm controls. Current correctness agreement permits that
comparison but supplies no external speed ratio. Carrier/return/walk costs
and the Round-72 extractor remain separately open.
