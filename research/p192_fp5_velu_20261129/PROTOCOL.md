# P-192 degree-311 full-point evaluator

Frozen before execution, 2026-11-29. Request: implement the explicit
short-Weierstrass Fp5 evaluator surviving PR #5648. Round-72 remains open.

Inputs: standard P-192 p,a,b,r,G; ell=311, Frobenius eigenvalue 6.
Deterministically try f(Z)=Z^5-Z-c for c=1..32; certify irreducibility using
Z^(p^5)=Z and gcd(Z^p-Z,f)=1. Try x=Z+i for i=0..31, lift using q=3 mod4,
project by #E(Fp5)/311, require a nonzero order-311 point and Frob(K)=[6]K.
All unsuccessful construction candidates are retained in the output.

Direct reference: original affine Velu sum over all 310 nonzero kernel points.
Candidates: paired rational formula over 155 x-coordinates and Frobenius trace
over 31 sign/Frobenius representatives. Full y uses the derivative of the
normalized x-map. Compare full outputs at O and [1,2,3,5,8,13]G, verify descent,
codomain membership, inverse-sign and additivity on G,2G,3G. All kernel points
map to O in the direct and paired maps. The trace implementation accepts only
base-field inputs; reject an extension-field input explicitly.

Field controls compare matrix Frobenius with powering, inverse identities and
Frob^5=id. Wrong eigenvalue and modified output coordinates must fail checks.
Toy unit tests use p=7 and small odd kernels. They are implementation checks;
they do not discharge the P-192 executable qualification.

Counters: extension add/multiply/inverse/Frobenius and base-field multiply and
inverse, separately for field setup, kernel construction, kernel enumeration,
map preparation, each evaluator, and verification. No wall-time advantage
claim. Reusable preparation is reported explicitly. This trace adaptation is
not the paper's Montgomery Algorithm 6, so its table counts do not apply.

Limits: one native process, one build job, 120 seconds per command, <=32 field
candidates, <=32 point candidates, no automatic unchanged retries, no cloud
spend. No unknown logarithm is an input or output. Scientific execution requires
the repository checkpoint gate and supported execution route; local builds
and unit tests are development checks under AGENTS.md section 9a.

Sources: PR #5648; Banegas--Gilchrist--Le Devehat--Smith, ePrint 2023/995,
sections 2 and 5 (normalized maps, Frobenius traces/norms); standard Velu paired
formulas derived by summing Q and -Q. KB wrapper and Conductor are unavailable;
use the scoped PR and existing source records as coordination fallback.
