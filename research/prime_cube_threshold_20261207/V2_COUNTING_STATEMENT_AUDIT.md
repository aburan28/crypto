# Version-2 counting statement: source-level check

The pinned upstream `v2/lean/ECDLPv2/L109_CountChallenge.lean` defines a
count of the set of encoded generic decomposition strings. Its `enc` and
`strings` definitions are byte-identical to those in the version-1
`lean/Challenge.lean`; the containing namespaces differ. This check concerns
those source definitions, not all imported semantics or the proof.

The stated time bound quantifies over the **total encoded input length**,
including the supplied prefix, and has the form `∀ k≥1, ∃ C, ∀ L,
time(L)≤C·2^(L/k)`. It is an asymptotic existence statement; the displayed
type does not give concrete finite constants. The target theorem in the
challenge file deliberately uses `sorry`. The separate source file
`L132_Final.lean` contains a proposed proof `countingRate_all` of its type,
and `v2/lean/Verify.lean` requests an axiom report for that proof. Referring
to a challenge theorem's type is not, by itself, evidence that its admitted
proof is used or avoided: that question requires checking the actual proof's
axioms.

The quantifier order is also material: `∀ m, ∃ M, ... ∀ k ≥ 1, ∃ C, ∀ L, ...` allows the machine to depend on `m` and the constant to depend on `m` and `k`. It is a fixed-`m` statement; it does not supply a uniform bound when `m` grows with input length, or explicit finite constants. For an abstract illustration, the family `T_m(L)=2^m(L+1)` satisfies a bound of the stated form for each fixed `m` and `k`, taking `C=2^m k`: writing `L=qk+r`, with `0≤r<k`, gives `L+1≤k(q+1)≤k2^q`. Yet choosing `m=L` makes the family exponential in `L`. This is a countermodel to a uniform inference, not a lower bound on the paper's machine or a claim that it behaves like this family.

The pinned `v2/README.md` says its matching `example` means the proof does not
use the admitted target. That implication is not justified by type matching
alone. Schematically, if an admitted theorem has type `P`, a second theorem
could simply use that admitted theorem as its proof, and an `example` could
then use the second theorem at type `P`; the example would type-match while
the admission remained a dependency. The adjacent `#print axioms` command is
the relevant separate check. This observation does **not** show that the
actual `countingRate_all` proof uses the admission.

A later textual scan of the pinned `v2/lean/ECDLPv2/*.lean` sources found one
`sorry` token: the intentional target in `L109_CountChallenge.lean`. The
other textual occurrences of `countingRate` are comments or uses within
`type_of%`; the scan found no literal `admit`, `sorryAx`, or `axiom` token in
that directory. This makes a direct source-level use of the admitted theorem
less apparent, but it is not an axiom check: it does not verify imported
dependencies, macro expansion, elaboration, compiled artifacts, or the
proof. It can be repeated from the pinned repository with:

```sh
rg -n '\b(sorry|admit|sorryAx|axiom|countingRate)\b' v2/lean/ECDLPv2 -g '*.lean'
```

Initially the local workspace had not built `ECDLPv2.L132_Final` or produced
its axiom report. A separate 2026-12-03 [Isogeny Labs rebuild receipt](https://github.com/isogeny-labs/workspace/blob/59f228e2ccc3c504c9a12c15c948a5684c00a420/docs/notes/ordinary-one-third-gate-20261203/fixed-m6-source-audit-20261203/LEAN_REBUILD_RECEIPT.md)
reports rebuilding both projects at the same pinned commit with the Mathlib
cache and reports only `propext`, `Classical.choice`, and `Quot.sound` for
`countingRate_all`. This is independent-clone lab evidence, although the
present review has not located its complete raw build log.
The upstream CI previously inspected runs the version-1 `lean/` project, not
this version-2 project. At this review the shared host's
available memory was about 2 GiB, below the existing 5 GiB host-availability
floor for a Lean run, so no new build was started at that time.
A subsequent tiny standalone Lean control was inconclusive: under a 2 GiB
virtual-address limit it aborted while creating a thread, before producing
an axiom report. It was not a build of the version-2 theorem, and it is not
evidence for or against that theorem. The host remained below the memory floor.

Later, with host available memory above 14 GiB, a [guarded local build](v2_counting_guard_receipt.json) targeted `ECDLPv2.L132_Final`. It built several prerequisites, including `L109_CountChallenge`, but the guard stopped the process tree after its summed RSS exceeded the 9 GiB cap (recorded peak 9,484,240 KiB). The build process was terminated, and the subsequent [axiom check](v2_counting_axiom_check.lean) did not run. The wrapper's own exit status does not mean the Lean build succeeded: the receipt's run exit code is `-15` and its stop reason is `summed_rss_limit`. This is an inconclusive resource stop, not a theorem rejection. The [build log](v2_counting_guard_0.log) and [guard wrapper](run_v2_counting_guard.py) preserve the attempt. Further local replay requires a materially different resource plan; do not simply remove the shared-host guard.

A changed plan built one missing dependency at a time. The first, `ECDLPv2.L109_Residue`, [completed under the guard](v2_counting_leaf_guard_receipt.json), with a 7,699,764 KiB peak summed RSS. Its [log](v2_counting_leaf_guard_0.log) reports the standard three axioms for the four declarations it prints. The imported challenge intentionally contains a `sorry` and produces a warning; this leaf's reported axiom lists do not establish the axiom dependencies of `countingRate_all`. The final theorem and its axiom check were not built by this leaf run.

The subsequent [sequential guarded replay](v2_counting_serial_guard_receipt.json) completed all 21 remaining module builds and the separate type and axiom check: all 22 recorded commands exited zero without a guard stop, with maximum summed RSS 8,756,512 KiB. The [final output](v2_counting_serial_guard_21.log) reports exactly `propext`, `Classical.choice`, and `Quot.sound` for `ECDLP.L132.countingRate_all`, and the [check source](v2_counting_axiom_check.lean) also asks Lean to match the theorem to the challenge type for every m. The upstream checkout was at `d1deb5abe008e981206ed58cbd83012b6afc3740`, with no tracked changes in the relevant v1/v2 source and package files. This locally reproduces the targeted v2 type and axiom check with cached dependencies; it is not an independent fresh-kernel replay of all imported dependencies or a proof of the paper's full ECDLP coverage and cost claims.

An additional guarded `leanchecker -v ECDLPv2.L132_Final` run [exited zero](v2_counting_module_checker_receipt.json) and its [log](v2_counting_module_checker_0.log) identifies the target module. The installed LeanChecker source describes this ordinary mode as replaying the target module's new declarations against the imported environment; it explicitly says the tool uses Lean's kernel and is not an external verifier. This is not the `--fresh` mode and does not recheck all imported dependencies.

An independent-kernel check of the **counting statement** also completed. Local [challenge](upstream_fast_ecdlp/v2/lean/ECDLPv2/CountCmpChallenge.lean) and [solution](upstream_fast_ecdlp/v2/lean/ECDLPv2/CountCmpSolution.lean) wrappers expose the same quantified challenge type under one comparator name; the challenge intentionally admits that statement, while the solution uses `ECDLP.L132.countingRate_all`. The [comparator configuration](v2_counting_comparator.json) permits only `propext`, `Classical.choice`, and `Quot.sound` and enables Nanoda. An initial sandboxed build attempt could not resolve the v2 project's relative v1 dependency; it returned no proof verdict. We then generated the two exports locally under the resource guard and supplied them through Lake's documented `--challenge-from-export` and `--solution-from-export` mode, keeping the comparator's kernel sandbox enabled. This local export step was outside the comparator's build sandbox, so the verdict is specifically about the preserved exported inputs.

The [guard receipt](v2_counting_export_guard_receipt.json) records zero exits for both exports and the comparator. The [comparator output](v2_counting_export_guard_2.log) explicitly says Nanoda and Lean's default kernel accepted the solution, followed by `Your solution is okay!`. The log does not explicitly state that the statements matched: that conclusion follows from the [comparator source](lean-4.35.0-linux/src/lean/lake/Lake/CLI/Check.lean), whose success path runs the comparison and axiom checks before printing that message. The preserved challenge export is 44,470,144 bytes with SHA-256 `72b34f244abb445b3f0222c0dbb7bca7926cf81fe92e133a30f5a86ce25201e4`; the solution export is 712,194,620 bytes with SHA-256 `f995c504283eb9029f846e6e757912484a12bb6dea025f31335118a907138a62`. Both digests were rechecked after completion. This provides independent-kernel evidence for the exported counting proof and statement match; it does not check the paper's separate coverage, sparse-solver, or end-to-end cost claims.

Checker provenance limits that conclusion: the bundled Nanoda binary recorded in the later snapshot has SHA-256 `cbf13950fc4a48f635a0beceeb5ed32dd82568b870cfd081b6391c1f2cf02ba5`, but its exact source revision and inclusion of a later checker fix remain unverified; see the [coverage audit's version caveat](FIXED_COVERAGE_AUDIT.md). The post-run snapshot does not cryptographically bind the binary bytes at execution time. This is evidence from the identified binary, not a claim that this proof export triggers an issue. The Lean-kernel acceptance and statement comparison are separate observations. The upstream version-1 search CI has a separately documented source pin, discussed in the [CI audit](UPSTREAM_CI_AUDIT.md).

A separate guarded `con-leche --verified` attempt on the preserved **solution** export was inconclusive. The [child receipt](a0_isolated_replay_20261209/v2_counting_conleche_receipt.json) records exit 3, no external guard stop and sampled peak RSS 2,124,996 KiB. Its [log](a0_isolated_replay_20261209/v2_counting_conleche_0.log) reports internal reduction-fuel exhaustion while checking a dependency; it reports neither acceptance nor an invalid or declined proof. The checker also reports a two-declaration preprocessing reorder, which its embedded documentation describes as part of preparing the stream. The logged zero synthesized records does not imply that the checker uses no pinned prelude. The current solution export and checker binary hashes match their pre-run values, but the receipt does not bind those hashes at execution time. Increasing the external time or memory limit alone is not a demonstrated remedy for this internal limit, and switching to the checker's unverified mode would not be equivalent evidence. The earlier Lean and Nanoda observations remain separately scoped as above.

An isolated build of official `con-leche` source commit `e43b32ccf03c6528d4cb4802bbd9f340377692e4` was prepared as a distinct verified-mode experiment: the source documents a different reduction-budget implementation and intended support for Lean 4.35 exports. The first [build attempt](a0_isolated_replay_20261209/official_conleche_build_receipt.json) stopped at its 30-minute deadline; the separately guarded [incremental continuation](a0_isolated_replay_20261209/official_conleche_resume_receipt.json) exited zero without a stop and its log reports the executable built. The current executable SHA-256 is `3b857a16d2cc3167fff195953e1187feb28a9655ebb7b956023ad7272db85f97`; the checkout currently reports the pinned commit and clean source status. These observations do not attest every build input or mean the checker's separately stated soundness theorem was freshly rebuilt.

The first direct check with that executable was also inconclusive: its [child receipt](a0_isolated_replay_20261209/v2_counting_official_conleche_receipt.json) records signal `-6`, no external guard stop and sampled peak RSS 1,777,072 KiB; the [log](a0_isolated_replay_20261209/v2_counting_official_conleche_0.log) reports a stack overflow after the 40,000-declaration progress line. The guard requested a 128 MiB Lean thread stack. The official source documents a larger default and native-stack exhaustion as a possible resource failure; this abort is not an invalidity or acceptance verdict. Source, binary and export hashes observed around a run are not execution-time attestations.

A separately guarded retry requested the source-documented 1 GiB Lean thread stack, retaining verified mode, one checker worker, the sampled 9 GiB process-tree RSS ceiling, 8 GiB host-availability floor and 30-minute deadline. Its [child receipt](a0_isolated_replay_20261209/v2_counting_official_stack_receipt.json) records exit 0, no guard stop and sampled peak RSS 5,900,312 KiB; its [log](a0_isolated_replay_20261209/v2_counting_official_stack_0.log) reports all 46,838 declarations checked and accepted in verified mode. Two independent read-only reviews confirmed the receipt, intended theorem records and current artifact hashes. The saved export's SHA-256 `f995c504283eb9029f846e6e757912484a12bb6dea025f31335118a907138a62` and newly built checker binary's SHA-256 `3b857a16d2cc3167fff195953e1187feb28a9655ebb7b956023ad7272db85f97` matched observations immediately before and after the run; the path-based receipt does not itself bind those hashes at execution time. The checker reports a two-declaration preprocessing reorder and uses its own pinned-prelude and axiom handling, not the earlier Nanoda JSON policy. This provides additional independent-kernel evidence for the preserved solution export under that checker's semantics and assumptions. It does not itself repeat the earlier challenge comparison, validate an independently authored mathematical specification, establish the separate search or coverage claims, or supply an end-to-end cost or finite threshold.

The same newly built checker subsequently compared the saved challenge and solution in `--verified` mode. The separately guarded [comparison receipt](a0_isolated_replay_20261209/v2_counting_official_compare_receipt.json) records child exit 0, no guard stop and sampled peak RSS 5,928,348 KiB. Its [log](a0_isolated_replay_20261209/v2_counting_official_compare_0.log) reports 46,838 solution declarations and 9,866 challenge declarations accepted, with exactly one justified challenge hole, explicitly named `CountComparator.counting`. Three read-only reviews confirmed the receipt, hole identification and current input/checker hashes; both export hashes and the checker hash matched their pre-run values. The receipt does not cryptographically bind those bytes during execution. This is a separate comparison of the saved formal artifacts under the checker's own prelude and axiom handling, not a repetition of Nanoda's JSON policy or an independently authored mathematical specification.

The resource-safe invocation explicitly supplied `--verified --jobs=1 --progress=10000`. The checker's published top-level [JSON comparison theorem](a0_isolated_replay_20261209/conleche_official_e43/ConLeche/MainTheorem.lean) is stated for the exact argument vector `--compare -- CHALLENGE SOLUTION`, without those extra flags, so the run's connection to the published theorem was initially only empirical. A [guarded local Lean artifact](a0_isolated_replay_20261209/flagged_compare_dispatch.lean) now kernel-checks the exact flagged dispatch. It first proves the literal parser facts `jobsCount "1" = .ok 1` and `progressPace "10000" = .ok (.every 10000)`; because `String.toNat?` and `String.endsWith` are opaque to the kernel's default reduction, the proof rewrites the underlying slice iterators and suffixes through the `Init.Data.String.Lemmas` specifications before deciding the concrete literals. It then proves the exact `parseArgs` result, `helpWanted = false`, and the `runArgs` implication: if that invocation returns exit code 0, the run has reached `compareJsonG ⟨c, s⟩ .verified Cached.maxNatSizeDefault (.every 10000) 1`. The [guarded build receipt](a0_isolated_replay_20261209/flagged_compare_dispatch_final_receipt.json) records exit 0, no guard stop and sampled peak RSS 1,768,144 KiB; a second [guarded axiom inspection](a0_isolated_replay_20261209/flagged_compare_dispatch_axioms_0.log) reports only `propext`, `Classical.choice` and `Quot.sound` for all five declarations. The bridge is conditional on the observed exit-0 run, which the comparison receipt supplies as external evidence; it does not re-verify the checker's internal semantics of `compareJsonG`, and it does not establish search, coverage, end-to-end cost, or a cube-root threshold.

A [post-run SHA-256 snapshot](v2_counting_evidence_snapshot.sha256) now covers the relevant upstream theorem sources, local comparator wrappers, configuration, export and guard scripts, checker binaries, exports, receipt, and output logs. From this directory, `sha256sum -c v2_counting_evidence_snapshot.sha256` verified all 18 listed files when the snapshot was created. The wrappers are local untracked additions, while the upstream target sources were checked against the pinned checkout. This snapshot supports future byte-integrity checks; because it was created after the run, it does not independently authenticate the historical execution or every imported dependency.

The byte comparison can be repeated without compiling Lean by extracting from
each file the paragraphs beginning `def enc ` and `def strings ` and checking
that corresponding paragraphs match. No conclusion about the full ECDLP
algorithm, its costs, or a finite cube-root crossover follows from that
comparison.
