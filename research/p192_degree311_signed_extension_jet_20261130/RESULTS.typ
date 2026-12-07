#set page(paper: "a4", margin: 18mm)
#set text(font: "DejaVu Sans", size: 10pt)
= Signed extension-point jets qualified
Native local component results · 2026-11-30 · record 1856Z

All three original modes and fresh O2 semantic comparisons passed. Ten
corrupted-result controls rejected. Both the actual-R6 and nonrational-x
wrong-derivative controls stayed on the codomain while exact signed comparison
rejected. This is fixed-coordinate qualification, not a full-order extractor.

#image("extension-counts.svg", width: 100%)

#table(columns: (2fr,1fr,1fr), inset: 5pt,
 [Finite nonpole boundary], [P192], [F49],
 [Extension core M / A / inverse], [646 / 632 / 1], [30 / 16 / 1],
 [Core plus both guards M / A / inverse], [654 / 636 / 1], [38 / 20 / 1],
 [Generic reference including guards], [947 / 938 / 1], [23 / 14 / 1],
 [Core conversion calls, instrumented], [171], [17],
 [Conversions including guards, instrumented], [175], [21],
 [Generic conversions, source-derived], [938], [14],
)

The extension core includes the final full-y multiplication and12 constant
products; those12 are a subset of M. Each finite guard separately costs4M/2A
and2 coefficient conversions. All products use the same Field multiplication
API, but internal costs depend on operands. No CPU ratio follows. Generic
conversions are counted from unchanged reference source, not instrumented.

Rational-x arithmetic is unchanged: actualR6 has645 base M,632 A and one inverse,
one signed-y scale with two coefficient products, two output-boxing calls and
both finite guards. Different base/extension units are kept separate. Inversion,
reductions, allocation and rejected-call internals remain opaque.

== Executed signed scopes
F49 enumerates2401 affine coordinate pairs and retains all48 curve points
including infinity, each with its negative:96 candidate calls,24 base-x and72
extension jets,96 generic references and96 direct Vélu references. Both finite
kernel poles have base-field x. The extension-pole branch is not exercised.

P192 retains45 main candidate/reference pairs,35 base-x and10 extension jets:
28 signed rational fixtures, actualR6 ±, translations j in {-3,-1,0,1,2,5} with
both signs, infinity and two reference inputs. The28 rational fixtures also
retain frozen-base reference calls. Five carrier images retain both matrix
actions and ten distinct signed points on each curve.

#pagebreak()
== Exact signs and complete ledgers
The two extra derivative controls replace R′ by −R′ before the full-y operation.
Both denominators remain unchanged and both output points are nontrivial
negatives of their generic references. Curve membership alone would accept
them; the signed equality check rejects. Base control:645M/633A/1I plus scaling
and guards. Extension control:646M/633A/1I,171 core conversions, plus guards.
Each has an extra generic reference and separately charged membership,
negation and rejected-comparison calls. There are148 candidate-output and148
generic-reference ledgers across the original main modes and these controls.

Noncanonical second-x-coefficient and off-curve extension inputs reject. Their
point parse, field addition/conversion, integer addition and membership calls
are named opaque work. Prior constructor, normalization, target, sign/matrix
and subgroup controls remain. No error triggers a fallback to the reference.

The fresh27-command roster contains one build,three modes,three strict
comparisons,10 mutation creations and10 required rejection exits. The mutations
alter y,cost,check,scope,check roster,hash roster,unique input,signed ledger,
extension cost and extension ledger. Five common-mode tests compare corrupted
copies with themselves. All mandatory schemas, checks, hashes, counter formulas
and signed references are validated before equality. Only six named duration
or RSS observations are excluded. Fresh compilation shares arithmetic.

== Setup and CM obligations
Every P192 mode reconstructs and certifies the supplied Fp5 kernel/map.
Kernel discovery is unperformed and unpriced. Jet constants, setup clocks,
reference work, repeated calls and opaque operations are separate; no setup
amortization is inferred. Toy setup clocks overlap.

The carrier retains1148 group additions for scalar construction on each curve,
1670 for subgroup checks on each curve, and three additions/one negation per
companion action. The actual [r]R6 is nonzero after334 group additions. Transport
lands in E′⁴; this does not construct a cheap same-curve CM action. Kernel
Frobenius order5 is not a certificate of ideal-class order5 or a quotient-walk gain.

Round72 recovery already verifies the scalar from a useful signed zero with a
nonzero denominator. Locating that zero across the full subgroup remains open;
larger bounded no-hit panels would measure cost growth, not discharge this gap.

== Custody and evidence
Source #link("https://github.com/isogeny-labs/crypto/pull/6109")[PR6109],
commit d4c17ac0a92fd51c3f5eaf9209b575440521b2e7:30 remote study blobs verified
before calls;37 source/runtime/executable hashes passed before and after.
Original modes:18:56:38–18:56:39Z; fresh qualification:18:57:02–18:57:32Z.
Outer workflow clocks1.157s and30.334s include different work, not a comparison.
Native wait4 receipts preserve argv, CPU/wall, RSS and exit under CPU0,
120 seconds and2GiB per command. Local/Git custody applies; no S3/L2 admission.

See RESULTS.md, RUN.md, PROTOCOL.md and publication/RESULT_INPUTS.sha256 for the
full cost scope, retained raw archives, CI limitations and reproduction. The source
CI retains artifact-size/migration, inherited lesson and registry-hash failures;
no all-green claim follows. Existing extension
jets are reused; no new mechanism or full-order scalar extraction is claimed.
