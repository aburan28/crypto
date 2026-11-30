# Degree-311 benchmark completion inventory

User objective: keep going until the benchmarks here are exhausted. Continue
the authorized local/Git-custody execution scope. The concrete implemented
map has degree 311 on standard P-192; Round-72 is a separate open extractor.

| Requirement | Evidence to produce | Current status |
|---|---|---|
| Same-map external timing | Matched Rust/PARI CPU and wall, full outputs | Complete: native run and AUDIT.json |
| All existing evaluator paths | Rust direct/paired/trace/polynomial; GMP direct/rational; PARI | Complete: all seven measured |
| Input reuse variation | One repeated point, original six-point panel, forty signed points | Complete: single / legacy6 / signed40 |
| Same-run addition units | Rust/GMP/PARI/OpenSSL affine addition with fixed addend [17]G and the same full-output contract | Complete: all four measured, doubling and infinity checked |
| Equivalent call boundary | Canonical native input, source validation, map, target validation, canonical 49-byte full-point output | Complete: native run and AUDIT.json |
| Setup charged separately | Source/field/kernel, D, rational construction, representation import, qualification and memory snapshots | Complete single-stage receipt; repeated cold-start distribution not measured |
| Noise and repeatability | Two identical arms per family/workload, nine paired rounds, both clocks | Complete: 55/66 pass, all 11 failures retained |
| Cost/correctness ledger | Full output equality, Rust operation counts, opaque native-library accounting, stage times and memory | Complete: native run and AUDIT.json |
| Publication | Native raw receipts, benchmark record, report/plots/PDF, dashboard/progress and PR | Complete: result PR #5785, report, closed benchrec and four dashboard views |
| Other external engines | Sage standard/square-root Vélu and Magma IsogenyFromKernel inventory | Assessed below; not measured locally |
| Walk/cadence/carrier implications | Existing conditional overhead model only; no implemented carrier/return/walk benchmark located here | Remains separate; no optimal m inference |

The GMP direct evaluator used during replay is also executable and is
included, making seven families rather than the initial six-family summary.
No old run or failed A/A control is replaced. The measured values and failed controls are preserved in REPORT.md; no attack-level claim follows. [pcc:unverified]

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

## External coverage assessment — 2026-11-30

The available eleven-family matrix has completed, with native timing-arithmetic
replay and immutable raw custody. This does not establish coverage of every
possible implementation. Remaining engine-specific gaps stay explicit:

| Engine or route | Evidence and exact gap | Status |
|---|---|---|
| PARI 2.19.1 | Exact D/N/M, target and signed outputs; matched local queries and separate setup measured | Complete |
| Magma IsogenyFromKernel | Official API accepts E and a kernel polynomial; executable absent on PATH. Online calculator executes on a remote host and cannot provide the requested matched local interval. No local license or binary available | Unavailable locally, not measured |
| Sage standard and square-root Vélu | Official implementation supports finite fields and short-Weierstrass models; absent on PATH. AGENTS.md expressly excludes Python-backed research drivers and algorithms | Not executed under current repository language constraint |
| Upstream C+FLINT square-root Vélu | Software page describes CSIDH/CSURF implementations. Direct HTTPS source archive retrieval returned HTTP502; no archive or local build obtained. Generic exact P-192/Fp5 full-point adaptation is not implemented here | Source retrieval failed; native adaptation open |
| Julia/Nemo square-root Vélu | Upstream page names CSIDH/CSURF/B-SIDH implementations; Julia absent. Exact field/model/output adaptation not established | Not measured; adaptation open |

These are availability and implementation gaps, not proofs that another
backend cannot improve the timings. No external engine was omitted because
of an expected loss. The Sage API notes that extracting full rational maps
has output size linear in degree even for its square-root evaluator; a
future comparison must match whether it constructs those polynomials or
evaluates points directly. A remote calculator timing must remain separate.

Additional primary references:

- https://velusqrt.isogeny.org/software.html
- https://velusqrt.isogeny.org/velusqrt-flint-20200320.tar.gz (HTTP502, local curl)
- https://docs.magma-maths.org/v2.30-1/ArithmeticGeometry/EllipticCurves/morphism.html
- https://magma-maths.org/calc/ (read for capability only; no job submitted)

The generic native square-root route and any repeated-cold-setup study remain
possible follow-ups. The full E4/return/walk and Round-72 requirements are
separate open work, not discharged by this matrix or its conditional models.

Fallback source assessment: the archived SQISign implementation at commit
`103333d817573ae6e1f0d25e4a96bdc2a2416895` is retrievable from GitHub.
Its `src/mont.c` defines `xISOG_many`, with a `sqrtvelu` branch and polynomial
multipoint evaluation (lines480–737), on `fp2` projective x-coordinates.
This is a source lead, not a matched P-192 evaluator or measurement. It needs
a field/model/full-signed-output adaptation; no runtime result is attributed.
Source: https://github.com/SQISign/sqisign-ac20-obsolete/blob/103333d817573ae6e1f0d25e4a96bdc2a2416895/src/mont.c
Observed source SHA256:
`2c7b81c1bfb799b8942725c14346bcc6f13f4ef43b03ae327a848286d52b1f6c`.
