# Round72 coordinate-input extractor and CM control

Prospective protocol, 2026-11-30. Implements the still-open extractor specified
in `../cm-isogeny-attack-20261107/round72-p192/scope.json`; that original scope
remains intact. Tracking #5799 merged; implementation starts in draft #5805.
The authorized targets are the public repository fixtures and complete tiny
curves. No claim of a new asymptotic algorithm or matched-rho improvement.

## Construction and executable boundary

The candidate receives only the field/curve, G, Q, shift P, U, prime subgroup
order r, public labels alpha,beta with U=alpha G+beta Q, coverage and width.
`--solve INPUT OUTPUT` exposes that boundary without a fixture scalar, point
table or reference routine. Canonical coordinates, subgroup membership,
labels, curve membership and nonrational 2P are checked. The command additionally
checks probable primality and quadratic irreducibility; source fixture setup
checks irreducibility once. GMP probable-prime checks are not primality proofs.

For width b, full blocks have centres c=b+i(2b+1). Paired signed babies use
T=x(jG), V=x(jQ), W=y(jG)y(jQ). The two-channel surface A+WB, W²=f(T)f(V),
uses Round71's exact paired numerator
F_G D_Q+D_G F_Q-2N_G N_Q+8 y_c w_c W. Balanced classical sparse products have
at most 2k individual degree for k factors. Chunk size is ceil(sqrt(b)).
Retain zero baby/chunk evaluations, scan only those leaf factors, and check
both signed point pairs. Centres and the clipped tail are checked directly.
No epsilon channel, derivative, denominator norm, full-coverage bitmap or
full point table is constructed by the candidate. Q=O and Q=G are explicit
coordinate shortcuts with final scalar verification.

A witness j gives j(G-Q)=U and k=(j-alpha)/(j+beta) modulo r. A zero
denominator produces no scalar. Every returned scalar must satisfy [k]G=Q.
The shift guard prevents opposite-sign x collisions and paired-formula poles.
The candidate reports no-hit only for the supplied coverage, never for all r
when that coverage is a prefix. Classical sparse evaluation is implemented;
the Kedlaya–Umans multivariate backend is not.

## Fixed tests and controls

All scalars k=0..r-1 for F11/r7, F17/r19 and F211/r199; two layouts:
max(1,floor(sqrt(r))/2) and min(ceil(cuberoot(r²)),(r-1)/2). Standard U=G.
For every nontrivial k and both layouts, U=O and U=2(G-Q) must localize the
witness and reject scalar recovery with zero denominator. A direct sequential
full-index reference lives outside `solve`; it receives the same coordinates,
not the generating scalar. The harness alone generates/compares known scalars.
Every standard row rejects a changed recovered scalar and rational shift;
every nontrivial row rejects the wrong sign for j.

P192: exactly the original 27-index prefix, b=4 and three full blocks. All
24 Round63 planted-U rows must localize their recorded j and reject a zero
denominator; each row rejects a changed witness index. Nine synthetic targets
k=1-1/s, s in {2,3,4,5,8,13,17,22,26}, U=G must recover and verify.
The three actual public_Q, mu_G and relation_lambda_G inputs retain every
prefix outcome without assuming hits. Exact JSON import quotes integer tokens
before parsing; no historical 192-bit numeric literal passes through a float.

CM control: F211 has j=0. Select the first nontrivial cubic root zeta in F211,
calibrate lambda on public G among roots of X²+X+1 modulo 199, and apply
psi(x,y)=(zeta*x,y) to G,Q,P,U for all 199 scalars and both layouts. Compare
complete witness sets and recovered scalars, retaining separate transport
counts and all solver counts. Applying psi only to Q is a separate control:
the recovered logarithm must be lambda*k relative to unchanged G; for nonzero
k, accepting the original k is an error. This is an executable control, not
evidence that P192 has the same cheap endomorphism.

## Native accounting and qualification

C++20/GMP; shared unchanged GMP field/point primitives from the degree311
independent replay file, with the old main renamed and never invoked. Candidate
counts are split into guards, labels, layout, centres, surface formation,
evaluation, leaf scan, signed witness checks, tail, recovery and verification.
Group additions and curve-membership calls are opaque units. Field additions
and multiplications counted outside group operations are separate units;
they must not be called complete expanded field costs. Point-slot and maximum
product-coefficient counts are logical sizes, not peak RSS or hardware costs.
Parsing, primality/irreducibility, fixture generation, reference work, GMP
internals and allocations are included in whole-command resource receipts but
not expanded into the candidate operation ledger. No timing advantage is tested.

Native summaries add recorded counters; presentation code only plots those
values. Incremental JSONL retains every completed control/row, including if a
later assertion or deadline fails. No randomized inputs or sampling: every
logical stream is deterministic, exhaustive or the fixed historical prefix;
there are no PRNG seeds. No seeds are fabricated for historical fixtures.

Development: build and F11 k=0..3 only before freeze. Then copy the optimized
binary and dependencies, hash protocol/source/fixtures and publish the source
before scientific execution. Run small and P192 once each, one native process,
120-second command deadlines, 2 GiB virtual memory, CPU0 isolation wrapper,
no cloud jobs, no unchanged retries. Keep every failure; any repair is a new
version/prospective run. Maximum user coverage 4096 and width 64.

After execution, fresh-source diagnostic build replays both complete JSON
results byte-equivalently (deterministic counters; no timers in result JSON).
Native check compares all fields, not just a stored success bit. Mutating a
small scalar and P192 witness in separate saved copies must make replay fail.
The direct reference is a different algorithm sharing field/group primitives;
this is not an independent arithmetic implementation or independent replication.

## Prior sources and CM context

Read Round71 `surface-product-proof.md`, `native/src/surface.rs`, Round72
`scope.json`, the retained degree311 carrier assessment/follow-up and CM
class-group source commit b8f0890d6547587cf842d224892a6cfdc36109da. These determine
the formulas, complete-control obligations and absence of an extractor so far.
The former F211 CM relation study used known scalar actions; this study adds
actual coordinate extraction and complete transport controls rather than
repeating that parameter identity. No novelty claim for the surface formula.

[Jao–Miller–Venkatesan](https://web.williams.edu/Mathematics/sjmiller/public_html/crypto/handouts/JaoMillerVenkatesan_DoAllEllCurvesSameDiscreteLog.pdf)
theorem 1.1, corollary 1.2 and Figure 1 were read: P192 has c_pi=1; same-level
random reducibility does not supply an easier solver. The degree311 Frobenius
order five is not a five-edge CM class cycle (retained class order h/24).

The direct KU2011 and Bisson/Sutherland PDF endpoints returned 502 and 403;
the existing Round71 KU proof review supplies the inherited interface, not a
newly reviewed implementation. Research KB and Conductor executables absent;
documented missing-binary hook fallback used, with no live reservation claimed.
Existing user-authorized local execution/Git custody applies; S3 credentials
remain unavailable. Full source, raw outputs and failed attempts stay in Git.
