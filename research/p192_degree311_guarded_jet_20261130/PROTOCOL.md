# Guarded signed-extension polynomial-jet evaluator

This is a separate native candidate after the signed base-x and CM-carrier
qualification in PR6086. The full-order scalar extractor remains open. The
experiment tests exact coordinate behavior and arithmetic-call counts; it does
not assign a timing ratio, GAE total, matched-rho gain or PCC claim.

## Mechanism and falsification

Retain the normalized degree-311 map from the supplied Fp5 cyclic kernel,
with descended D,N,M in Fp[X] and M=N′D−2ND′. The generic quadratic evaluator
remains the reference and the unchanged nonrational-x fallback. For rational
x, compute the four coefficients of D(x+h) through h³ in one monic Horner pass:
j0=D, j1=D′, j2=D″/2, j3=D‴/6. These are divided derivatives, without factorial
inversions. With L=j1/j0, U=j2/j0 and V=j3/j0, define

    S2 = L² − 2U,  S3 = L³ − 3LU + 3V,
    R  = ell*x − 2s − 2f′(x)L + 4f(x)S2,
    R′ = ell − 2f″(x)L + 6f′(x)S2 − 8f(x)S3,

where f=x³+ax+b, ell=degree(phi), and s is the sum of the half-kernel x roots.
Cache x² between f and f′. Return (R, scale(y,R′)), retaining the supplied full
signed extension ordinate. Do not reconstruct y by square root. Retain exact
map normalization and codomain construction from the predecessor.

Representation size selects the branch before arithmetic. Each branch performs
canonical and full source-curve guards before map arithmetic; full canonical
and target-curve guards remain. Infinity is explicit; j0=0 maps to infinity.
Errors never fall back to a different algorithm. Only nonrational x selects the
frozen generic evaluator. A changed signed output, pole, guard, fallback, exact
roster or counter formula falsifies this candidate at the executed scope.

The existing Rust rational-only jets recorded648M/632A/1I inside a different
boundary. Removing its source y² check and final rational-y multiplication,
then caching x², suggests645M/632A/1I for this base core, plus full-y scaling and
both current guards. That estimate is prospective and must be replaced by
native counts. The prior dispatched D/N/M core measured938M/934A/1I on actual
R6; neither comparison admits equal physical cost or a CPU speedup.

## Fixed main coordinate scopes

- Toy: degree-three map on y²=x³+1 over F7[W]/(W²+1), kernel (0,1). Enumerate
  all2401 affine pairs and all48 curve points including infinity. Evaluate each
  point and its negative against generic evaluation and direct Vélu:96 main
  candidate calls,24 base-x and72 generic. Retain both finite poles, both signed
  outputs and all repeated references.
- P192:28 signed rational fixtures, actual R6 ±, six signed translations
  R6+[j]G for j in {-3,-1,0,1,2,5}, infinity, and explicit generator/translation
  reference calls. Exactly45 main candidate/generic pairs:35 base-x including
  infinity and10 generic, plus28 retained frozen-base evaluations. Nonzero
  translated indices must select generic; actual R6 and j=0 use base-x.
  Malformed mixed-y, off-curve, noncanonical, negative-M normalization and target
  coefficient controls remain mandatory.
- CM carrier: P_i=[mu^i]G for i=0..4, using saved
  mu=4072180873419819102403428347769737935154921989474241554654. Five base-x
  images must equal separately constructed [mu^i]phi(G); both source/codomain
  companion actions (v1,v2,v3,−v0−v1−v2−v3) must match the next orbit points.
  Ten signed points remain distinct on each curve. Retain subgroup, on-curve-y
  sign, matrix-row and computed nonzero [r]R6 controls.

In addition to these unchanged main scopes, evaluate a test-only negation of
computed R′ on the actual finite non-2-torsion R6 point. The altered ordinate stays on the
codomain, so full membership alone is insufficient: exact signed generic
comparison must reject. Retain the changed output and separately charge the
extra candidate/reference/control work. Do not count it among main arm totals.
This control retains one extra candidate (one additional base subtraction),
one generic reference, one extra curve-membership check and one negation.
Toy rational-x images are 2-torsion, so a sign-flip control there would be
vacuous. Setup records the monic degree, half-kernel root sum, one base
negate/reduce and one integer degree derivation.

## Accounting and acceptance

Retain source setup independently per P192 mode: supplied Fp5 kernel/map
reconstruction, coefficient descent, field checks and normalization. Kernel
discovery is unperformed and unpriced. Count base multiplications/additions/
inversions, jet work, full-y scaling/coefficient products, source/target guards
and generic reference operations separately. Retain scalar construction,
subgroup and matrix call ledgers, repeated points and all added control work.
GMP reductions/inversion internals, allocation, uninstrumented field/group
internals, serialization and equality checks are explicitly opaque. No setup
amortization or zero-cost inference is allowed.

Use the authorized local native route: CPU0,120-second deadline and2-GiB
virtual-memory limit per command. Native wait4 records argv, exits, wall/user/
system CPU and peak RSS, including launcher overhead. Durations describe
workflows only; no occupancy monitor, A/A, L2 or external timing admission.
Preserve every failed attempt and compiler diagnostic; use new output paths.

Review source, compile without scientific execution, freeze executable/source/
input/runtime identities, publish to GitHub and verify remote blobs before any
mode runs. Execute toy, P192 and carrier once each. Fresh O2 build uses distinct
outputs and retains diagnostics. Strict native comparison requires exact root,
mandatory check/hash rosters, unique identities, both signed ledgers, input and
counter formulas before semantic equality. Exclude only setup_duration, jet_setup_duration, evaluation_duration,
qualification_duration, total_duration and max_rss_kib observations. Shared arithmetic is not independent arithmetic replication.

Retain all eight original record corruptions: y,cost,false-check,removed-point
(one-sided comparison); omitted-check,omitted-hash,duplicate-row,missing-ledger
(self-comparison). All must reject with exit1 and recorded error classes. The
additional derivative control must also pass its stated rejection condition.
All positive modes, strict comparisons and all required controls must pass for
component qualification. A failure stays a failure; source repair requires a
new freeze and distinct record/output set. Never overwrite predecessor evidence.

## Sources, custody and limits

- Prior dispatcher, PROTOCOL, results and exact raw outputs:
  ../p192_degree311_basex_carrier_20261130/, source PR6084/results PR6086.
- Rust jets/evaluate: ../p192_fp5_velu_20261129/native/src/base_polynomial.rs:111;
  count-boundary comparison was checked against its rhs, source guard and y
  multiplication. The historical native recorded result remains unchanged.
- C++ jet counterpart ../p192_fp5_velu_20261129/resultant/flint_jet.hpp:81 uses
  different initialization/repeated intermediates; not the counted template.
- Unchanged generic rational map: ../p192_degree311_quadratic_bridge_20261130/;
  direct toy Vélu and field primitives: ../p192_fp5_velu_20261129/replay/replay.cpp.
- Bostan, Morain, Salvy and Schost, section4.1 Proposition4.1,
  https://cs.uwaterloo.ca/~eschost/publications/BoMoSaSc06.pdf: normalized map
  ordinate is y times the x-map derivative; full denominator there is our D².
- Banegas, Gilchrist, Le Dévéhat and Smith, sections2/5,
  https://arxiv.org/pdf/2306.16072: extension-kernel rational evaluation context.
  This candidate reuses descended coefficients, not a new kernel-norm method.
- Retained typed CM scope:
  ../p192_degree311_carrier_assessment_20261128/DEGREE311-FOLLOWUP.md.

Literature and repository fallback retain the preceding source-review receipt:
KB tools and scripts/research-kb unavailable, Conductor executable absent. No
novelty or reservation is asserted. Existing local/Git custody applies; artifact
migration failed with InvalidAccessKeyId. Source publication and byte custody
remain required, without claiming S3 or L2 admission. Full kernel discovery,
cheap mu action, same-curve return, quotient walks and full-order scalar
extraction remain separate open obligations. Frobenius order5 on the kernel
does not establish ideal-class order5. Coordinate transport lands in E′⁴.
