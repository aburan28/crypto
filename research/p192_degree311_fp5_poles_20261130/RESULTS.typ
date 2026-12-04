#set page(paper: "a4", margin: 17mm)
#set text(font: "DejaVu Sans", size: 9.5pt)
= Fp5 kernel poles and signed cosets qualified
Native local result · 2026-11-30 · record 20261130T2007Z-p192-degree311-fp5-poles

All 323 original inputs matched the unchanged signed jet evaluator, generic
D/N/M evaluator and counted direct Vélu formula. All 310 nonzero kernel points
used nonrational-x dispatch and mapped to infinity without inversion. Fresh O2
replay and a complete additional checker suite matched. All nine corrupted
artifacts rejected. No frozen predecessor arithmetic was changed.

#image("fp5-counts.svg", width: 100%)

One original observation per fixed input; no statistical timing interval. The
plotted candidate boundary is the derived sum of recorded core, source guard
and target guard. Generic counters already include guards. These are API calls,
with operand-dependent internals, not machine-independent total-work units.

#table(columns: (2fr,1fr,1fr), inset: 4pt,
 [Recorded boundary], [Kernel pole], [Finite nonrational coset],
 [Jet core M / A / inverse], [620 / 620 / 0], [646 / 632 / 1],
 [Jet with both guards M / A / inverse], [624 / 622 / 0], [654 / 636 / 1],
 [Generic with guards M / A / inverse], [160 / 158 / 0], [947 / 938 / 1],
 [Candidate core coefficient conversions], [156], [171],
 [Candidate conversions with guards], [158], [175],
 [Generic conversions, source-derived], [158], [938],
)

The pole path forms unused higher jets before detecting D=0, so its overhead
remains a measured cost increase. This suite does not change that policy. The
12 constant products in each finite extension core are a subset of M. Every
finite guard costs 4M/2A and two coefficient conversions. The infinity output
guard performs membership/canonical checks without field arithmetic.

== Exact domain and controls
The working field is P192 Fp5 with T^5−T−8. Inputs are K1 through K310, infinity,
±G, and ±(G+Kj) for j=1,2,17,155,310: 320 extension_jet calls and three base_x
calls. All ten coset images equal the corresponding signed image of G. These
selected nonkernel points do not establish arbitrary Fp5-input/output coverage;
their images are rational. The supplied kernel is reconstructed, not discovered.

Four throwing calls reject a noncanonical fifth coefficient, malformed infinity,
off-curve ordinate and derivative-sign control at a pole. Their pre-exception
work is opaque and retained in durations/resources. A fifth control evaluates
the wrong derivative sign at G+K1: it remains on the codomain but is the
nontrivial negative of the correct output, so signed comparison rejects it.
Its extra candidate costs 646M/633A/1I before guards; its generic reference is
explicitly reused from the main row, with zero new generic/direct calls.

#pagebreak()
== Complete boundaries and repeated work
Each main suite retains 323 candidate calls, 323 generic references and 323
direct references. Direct evaluation records 51,925 kernel equality checks,
3,720 group additions, 7,440 coordinate additions and 7,440 subtractions,
323 source memberships, 12 target memberships and 335 canonical checks.
Pole Kj stops after j lookup comparisons; it does not perform a target guard.
These different boundaries are retained rather than treated as equal-cost calls.

Native extension-jet main totals are 198,660M, 198,520A, 10 inverses, 50,070 core
conversions and 120 constant products (the last are a subset). These exclude
the separate guards, base_x branch and controls. The ±G base cores total
1,290 base M, 1,264 base A and two inverses; scaling and guards remain separate.
Generic main totals are 60,964 extension-capable M, 60,236 A and 12 inverses.
Do not combine the base, extension and group units or infer a CPU ratio.

Setup reconstructs all kernel points, D/N/M, normalization/codomain certificates
and the inherited Fp2 bridge, then attaches the map to Fp5. All of that setup
stays charged. Construction, subgroup checks, signed/coset qualification,
controls and their comparisons have separate native ledgers. Parsing saved
point encodings, allocation, group/GMP internals, fixed setup invocations and
exception-lost work remain explicitly opaque, with resource observations.

The fresh checker regenerates one complete suite and compares both records
against it. Thus original, fresh and checker are three complete suites, each
with its own setup, 323 triples and controls. All nine mutations reject in
preflight before another suite: pole output, pole flag, pole cost, missing ledger,
omitted check, omitted hash, omitted row, duplicate row and signed output.
Seven compare corrupted copies with themselves. Shared field/group arithmetic
limits independence; direct Vélu and jets are separate evaluation formulas.

== Scalar-selection obligation remains open
Round49 already supplies conditional rational-circuit differentiation over Fr;
its positive fixture inserts the known scalar into A+kB. The missing item is a
coordinate-constructed nonconstant descending circuit with the required actual
degree bound, not necessarily dense coefficient expansion. Round60's compressed
base agrees for Q and −Q while marked responses differ, so ordinary derivatives
of that base alone cannot recover the lost graph-dependent information. These
are retained source findings, not new experiments or general lower bounds.

The present evaluator qualification supplies no full-order Round72 index
selector or scalar extraction. Sources and exact native tables: RESULTS.md.

== Custody and reproduction
Source #link("https://github.com/isogeny-labs/crypto/pull/6144")[PR 6144], head
bcf8687ce0ddfbaefc53fff334a9a3393ed23462: all 32 study blobs checked before
scientific calls; all 29 frozen bindings passed before/after each schedule.
The record starts with commit_dirty:false. Original ran 20:08:01–20:08:03Z;
fresh ran 20:08:39–20:09:15Z. Outer clocks 2.258s and 36.15s cover different
workloads. CPU 0, 180 seconds/2 GiB per command, Xeon 8573C host b7106ef79ae4.
Fresh has 21 commands: 12 exits 0 and nine required exits 1; wrappers exit 0.

Extract publication/original.tar.xz and publication/qualification.tar.xz at the
repository root, then check their output manifests and RESULT_INPUTS.sha256.
The small summary JSON files are labelled presentation projections; complete
native records remain in the archives. Local/Git custody applies; no S3/L2,
physical speedup or all-green repository admission. Prior CI/record issues remain
disclosed. Preserve source, raw outputs and closed record; reruns need new paths
and a new record. Frozen prospective documents retain their pre-run wording.
