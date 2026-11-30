# Guarded finite signed extension-point jets

This separate native candidate fills the coordinate/accounting gap identified
in result PR6098. Existing extension jets in resultant/flint_jet.hpp are reused;
this is not a new jet mechanism. The earlier32 nonrational Fp5 abscissas checked
jets without ordinates,310 kernel points checked poles, and full signed fixtures
used a base-only API. This study executes complete finite nonpole signed Fp2
points with canonical/source/target guards and explicit costs. Full-order
Round72 extraction and cheap same-curve CM action remain open.

## Fixed mechanism and failure conditions

Retain the prior guarded rational-x jet arm without changing its arithmetic.
For nonrational x, replace the D/N/M evaluator arm with four monic Taylor jets
over the existing native Field API. The unchanged frozen D/N/M evaluator remains
an independent map-formula reference on every candidate input, using shared field
primitives. It is not a fallback after a candidate error.

For D(x+h)=j0+j1*h+j2*h²+j3*h³+..., set L=j1/j0,U=j2/j0,V=j3/j0,
S2=L²−2U and S3=L³−3LU+3V. With f=x³+ax+b and half-kernel root sum s,

    R  = ell*x − 2s − 2f′L + 4fS2,
    R′ = ell − 2f″L + 6f′S2 − 8fS3,
    phi(x,y) = (R, y*R′).

Cache x² and L² within evaluation. All products in the extension core,
including12 constant products, use Field::mul; the12 are a subset of total
multiplications, not an additional total. Four coefficient embeddings
(a,b,ell,s) are shared within each evaluation, not across queries. Literal and
Horner coefficient embeddings are counted at their actual Field::scalar calls.
The complete supplied signed y is multiplied by the extension derivative.
Never recover its sign by square root or reduce coordinates before validation.

Representation size selects base_x or extension_jet before arithmetic. Both
arms require canonical coordinates and full source membership before map work,
and canonical/full target membership afterwards. Infinity is explicit. D=0
returns infinity with the output guard. Any changed signed output, pole,
canonical rejection, exact roster, count formula or reference equality rejects
this component at the executed scope. Preserve every failure.

## Complete main scopes, unchanged from the predecessor

- F49: degree-three normalized map on y²=x³+1, kernel(0,1), over
  F7[W]/(W²+1). Enumerate all2401 affine pairs, retain all48 curve points including
  infinity, and evaluate every point and its negative:96 candidate calls,
  24 base_x and72 extension_jet. Retain96 generic and96 direct Vélu references,
  both signed outputs and both finite kernel poles.
- P192:28 signed rational fixtures, actual R6 ±, signed translations R6+[j]G
  for j in {-3,-1,0,1,2,5}, infinity and two explicit generator/shift reference
  inputs. Exactly45 main candidate/generic pairs:35 base_x including infinity
  and10 extension_jet;28 rational rows also retain their frozen-base outputs.
  Nonzero translated indices must use extension_jet; actual R6 and j=0 stay
  base_x. Repeated points and references are charged, not deduplicated.
- CM carrier: the same five P_i=[mu^i]G and full coordinate comparison
  phi(P_i)=[mu^i]phi(G), saved
  mu=4072180873419819102403428347769737935154921989474241554654. Five base_x map
  calls, both source/codomain companion actions, ten distinct signed points on
  each curve, subgroup/sign/matrix controls and the computed nonzero [r]R6
  remain required. Transport lands in E′⁴; no cheap same-curve action follows.

The two finite toy poles have rational x. The fixed F49/P192 panels have no
nonrational-x kernel pole, so the extension-pole branch is implemented but not
claimed as executed by this schedule. Base-arm poles and infinity remain tested.
Do not silently add a different field or kernel to enlarge this frozen scope.

## Nonvacuous controls and complete records

Preserve every predecessor malformed/canonical/off-curve/map-normalization/
target-coefficient and CM-carrier control. Add an off-curve and a noncanonical
nonrational-x input based on the saved positive j=1 translated point, rejecting
before map arithmetic. The canonical control changes the second x coefficient by adding p. Retain
helper field/membership work and the one saved-point parse as named opaque
qualification calls.

Keep the actual-R6 base-arm wrong-derivative control. Add a separate extension
control using the stored positive j=1 point: replace R′ by −R′ before multiplying
y. It must remain a nontrivial signed negative on the target, preserve the
denominator and fail exact signed-reference equality. Each control retains its
extra candidate, extra generic reference, membership, negation and rejected
comparison outside the fixed main arm totals. The strict comparator must bind
each control to its main input/reference and allow only the ordinate sign and
one extra subtraction to differ. Do not use the toy rational-x images, which
are2-torsion, as a nonvacuous sign control.

Fresh O2 replay repeats all three modes. Native comparison requires exact root,
mandatory-check, source/input-hash and nested ledger rosters; unique point/fixture
identities; both signed references; control bindings and exact counter formulas
before semantic equality. Only setup_duration,jet_setup_duration,
evaluation_duration,qualification_duration,total_duration,max_rss_kib are
observational exclusions. All other semantic fields must match.

Retain the eight existing artifact mutations: y,cost,false-check,removed-point;
omitted-check,omitted-hash,duplicate-row,missing-signed-ledger. The last four
compare a corrupted copy with itself. Add extension-cost on a P192 extension
row against fresh output, and missing-extension-ledger on a P192 extension row
against itself. All10 comparisons must reject with exit1 and an explicit error.
The fresh schedule therefore has27 commands: build,three modes,three comparisons,
10 mutation creations and10 required rejections. No incomplete equal-copy pair
qualifies merely because its JSONs agree.

## Separate cost boundaries and execution

The finite nonpole extension core is prospectively4 deg(D)+26 multiplication
calls,4 deg(D)+12 addition/subtraction calls,one inverse,4 deg(D) jet updates,
one polynomial evaluation,12 constant-multiply calls included in M, and
 deg(D)+16 base-to-extension conversion calls. For degree(D)=155 this predicts
646M/632A/1I,620 updates,171 conversions. These are source-derived predictions
until execution, not timing gains. The final full-y multiplication is included.
Wrong-derivative controls add one subtraction without a new conversion.

Each finite source/target guard separately records its four multiplications,
two additions,two coefficient conversions,canonical check and curve check.
The unchanged base arm retains645M/632A/1I on actual R6, a separate full-y scale
and its stored coefficient products, plus two finite-nonpole boxing conversions
(one at a pole,zero at infinity). Its arithmetic boundary is unchanged despite
more explicit conversion accounting. Field::base extraction internals remain
opaque, as do allocation and reduction/inversion internals.

Generic-reference Field::scalar conversions are labelled source-derived,
not instrumented: Horner updates plus two for each finite source/target guard.
The frozen bridge code is unchanged. Thus a P192 finite nonpole reference has
938 such invocations. Its947M/938A/1I include both guards and use extension-capable
call units, distinct from base arithmetic. Do not combine unlike units into GAE
or infer CPU advantage. Conversion/group/field internals and rejected work before
exceptions remain explicit opaque obligations, not zero cost.

Each P192 mode independently reconstructs the supplied Fp5 kernel/map and
certifies coefficient descent, normalization and target identity. Kernel discovery
is unperformed and unpriced. Preserve jet-constant setup, all scalar/subgroup/
matrix work, references and duplicate calls. Toy jet-setup clock overlaps its
complete setup; do not add overlapping intervals or amortize setup across modes.

Use the authorized native local route: CPU0,120-second deadline and2-GiB virtual
memory per command, native wait4 argv/exit/wall/user/system CPU/RSS receipts.
No dedicated occupancy monitor,A/A,L2,S3 or external performance admission.
Review/compile source without scientific modes, freeze immutable binaries and
source/input/runtime identities, publish and verify remote blobs before running.
Use new output directories; preserve compiler diagnostics and all failed commands.
A source repair after failure requires a new freeze and record, never rewriting
this checkpoint or a predecessor. Fresh compilation shares field primitives;
it is not independent arithmetic replication.

## Sources and custody

- Prior qualified guarded jets, PR6093/results PR6098:
  ../p192_degree311_guarded_jet_20261130/.
- Earlier signed D/N/M dispatch, PR6084/results PR6086:
  ../p192_degree311_basex_carrier_20261130/.
- Existing extension formula: ../p192_fp5_velu_20261129/resultant/flint_jet.hpp:81;
  previous qualification/base-only boundary: resultant/runner.cpp:58–90.
  These files are source lineage, not FLINT runtime dependencies of this candidate.
- Rust monic jets: ../p192_fp5_velu_20261129/native/src/base_polynomial.rs:111.
- Frozen generic reference and direct Vélu/native field arithmetic:
  ../p192_degree311_quadratic_bridge_20261130/bridge.cpp and
  ../p192_fp5_velu_20261129/replay/replay.cpp.
- Bostan–Morain–Salvy–Schost, section4.1 Proposition4.1,
  https://cs.uwaterloo.ca/~eschost/publications/BoMoSaSc06.pdf: normalized ordinate
  derivative identity (their full denominator is our D²).
- Banegas–Gilchrist–Le Dévéhat–Smith, sections2/5,
  https://arxiv.org/pdf/2306.16072: extension-kernel rational-evaluation context.
- Retained CM scope:
  ../p192_degree311_carrier_assessment_20261128/DEGREE311-FOLLOWUP.md.

The retained primary-source/repository review supplies literature context.
KB wrapper and Conductor are unavailable; no novelty or reservation claim is
made. The existing local/Git custody authorization applies. Recent artifact-store
migration failed with InvalidAccessKeyId; do not claim S3 or L2 admission.
Full-order extraction, cheap mu action and quotient-walk behavior remain open.
Kernel Frobenius order5 is distinct from ideal-class order; coordinate transport
and arithmetic-call reductions do not establish a sqrt(10) collision-walk gain.
