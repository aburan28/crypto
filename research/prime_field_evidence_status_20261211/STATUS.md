# Prime-field evidence status

Status as of 2026-12-11. Three parallel source reviews covered witness-equivalence claims, archived cost comparisons and the formal bound. The findings below describe the existing records. This review did not rerun solvers or proof checkers.

## Decision

Prioritize Sym_RR_HornerQuad for validation and retain Sym_RR_QuotDiv as the cost comparator. The existing evidence supports a validation priority. A ranking by complete cost remains unresolved.

The single missing evidence item most likely to change the ranking is an independently checked paired report on the same preserved inputs and conditions, with equal projected base-field outputs and an explicit exceptional-case scope. The available records do not establish that combination. [Main records](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/overlooked-prime-ic-campaign-20261202/uncollapsed_rr_norm_20261205/data/uncollapsed_rr_norm_msolve_20261205.json) · [Follow-up records](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/overlooked-prime-ic-campaign-20261202/uncollapsed_rr_norm_20261205/data/uncollapsed_rr_norm_followup_20261205.json)

## Witness-equivalence review

The older retained-chart theorem concludes separability and coprimality under its stated hypotheses. Its statement does not establish base-field splitting or equality of the projected witnesses for the exact HornerQuad/QuotDiv pair. The older study's proof map explicitly leaves full coefficient-graph equivalence and bounded lifting outside its checked declarations. Those exclusions also limit what can be inferred about exceptional inputs. [Retained-chart theorem](https://github.com/aburan28/crypto-lean/blob/52bc3fbe8b5f8c92a9f8958319e0762e4414a8ba/CryptoLean/Polynomial/RetainedRemainder.lean#L40-L53) · [Proof map](https://github.com/isogeny-labs/crypto/blob/3f91cd142d555325d2ae1d922169f14388c401f3/research/norm_core_elimination_20261115/PROOF-MAP.md#L56-L59)

The campaign sources intend common targets and apply guards to selected fixtures. A guard on a supplied planted tuple does not certify the domain of every solver output. A saved single-witness membership check has the same limitation. No source reviewed supplies both directions of projected base-field witness equivalence for this exact pair, including repeated-root and chart exceptions. [Fixture selector](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/overlooked-prime-ic-campaign-20261202/uncollapsed_rr_norm_20261205/run_uncollapsed_rr_norm_msolve.py#L1285-L1317) · [Follow-up calls](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/overlooked-prime-ic-campaign-20261202/uncollapsed_rr_norm_20261205/run_uncollapsed_rr_followup.py#L310-L318)

At workspace revision `b32ec3c66e9f94220917d89d7aeae848c8d15cb1`, both exact-pair runners and both December 5 JSON files have the same Git blob identities as the earlier audited revision. The latest bounded source and PR searches found no newer exact-pair witness certificate among their returned results. The Semaev atlas's cross-backend comparisons concern a separate comparison and do not identify QuotDiv. These observations describe the checked revisions and search results. [Latest checked study tree](https://github.com/isogeny-labs/workspace/tree/b32ec3c66e9f94220917d89d7aeae848c8d15cb1/docs/notes/overlooked-prime-ic-campaign-20261202/uncollapsed_rr_norm_20261205) · [Atlas scope](https://github.com/isogeny-labs/workspace/blob/b32ec3c66e9f94220917d89d7aeae848c8d15cb1/docs/notes/semaev-dreg-optimization-20261203/README.md#L6-L9)

## Cost-comparability review

An independent regrouping of the static records found the following comparisons.

| Recorded comparison | What the records establish | Remaining limitation |
|---|---|---|
| Four completed HornerQuad/QuotDiv overlaps at depth 3 | Matching parameter and verdict labels, with shorter recorded subprocess times for QuotDiv | The sources request two versus four workers. Input hashes, executed-command receipts and complete projected outputs are absent. |
| Four HornerQuad/QuotDiv overlaps at depth 4 | Both arms report timeouts | Approximately 75-second and 150-second limits prevent a comparison of completion costs. |
| Eight completed HornerQuad rows in the main file and 30 attempted alternatives | All 30 alternative rows report timeouts | Eleven alternatives use basis-only mode and 19 use full mode. These rows are not a matched completed comparator set. |

Both runners time the solver subprocess after input preparation and before parent-side output parsing. These timings do not measure the entire pipeline. The pinned study subtree contains five files, comprising two JSON files, their manifest and two runners. It contains no raw per-case inputs or logs. That tree inspection does not establish whether copies exist elsewhere. [Main runner](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/overlooked-prime-ic-campaign-20261202/uncollapsed_rr_norm_20261205/run_uncollapsed_rr_norm_msolve.py#L1219-L1262) · [Follow-up runner](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/overlooked-prime-ic-campaign-20261202/uncollapsed_rr_norm_20261205/run_uncollapsed_rr_followup.py#L208-L239) · [Pinned study tree](https://github.com/isogeny-labs/workspace/tree/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/overlooked-prime-ic-campaign-20261202/uncollapsed_rr_norm_20261205)

### Where to find the eight overlaps

The two files use different `cell_id` conventions. Select `B4_Sym_RR_HornerQuad` in the main file and `B4q_Sym_RR_QuotDiv` in the follow-up. The common labels are `(p, m, t, kind)` with `p = 65537`. Each label occurs once per arm. The links give zero-based positions in each file's original `records` array, in planted then generic order.

| m | t | HornerQuad indices | QuotDiv indices | Reported outcomes in both files |
|---|---|---|---|---|
| 5 | 3 | [10, 11](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/overlooked-prime-ic-campaign-20261202/uncollapsed_rr_norm_20261205/data/uncollapsed_rr_norm_msolve_20261205.json#L331-L388) | [16, 17](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/overlooked-prime-ic-campaign-20261202/uncollapsed_rr_norm_20261205/data/uncollapsed_rr_norm_followup_20261205.json#L387-L434) | SAT, UNSAT |
| 5 | 4 | [12, 13](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/overlooked-prime-ic-campaign-20261202/uncollapsed_rr_norm_20261205/data/uncollapsed_rr_norm_msolve_20261205.json#L389-L446) | [18, 19](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/overlooked-prime-ic-campaign-20261202/uncollapsed_rr_norm_20261205/data/uncollapsed_rr_norm_followup_20261205.json#L435-L482) | Timeout, timeout |
| 6 | 3 | [28, 29](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/overlooked-prime-ic-campaign-20261202/uncollapsed_rr_norm_20261205/data/uncollapsed_rr_norm_msolve_20261205.json#L853-L910) | [20, 21](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/overlooked-prime-ic-campaign-20261202/uncollapsed_rr_norm_20261205/data/uncollapsed_rr_norm_followup_20261205.json#L483-L530) | SAT, UNSAT |
| 6 | 4 | [32, 33](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/overlooked-prime-ic-campaign-20261202/uncollapsed_rr_norm_20261205/data/uncollapsed_rr_norm_msolve_20261205.json#L969-L1026) | [22, 23](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/overlooked-prime-ic-campaign-20261202/uncollapsed_rr_norm_20261205/data/uncollapsed_rr_norm_followup_20261205.json#L531-L578) | Timeout, timeout |

All listed depth-3 records have `returncode = 0`. Every listed depth-4 record has `timed_out = true`, so its `empty` verdict leaves satisfiability unresolved. The main records include `alpha` and `gb_only`. The follow-up omits both fields. The [main command](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/overlooked-prime-ic-campaign-20261202/uncollapsed_rr_norm_20261205/run_uncollapsed_rr_norm_msolve.py#L1235-L1238) and [time limit](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/overlooked-prime-ic-campaign-20261202/uncollapsed_rr_norm_20261205/run_uncollapsed_rr_norm_msolve.py#L1412-L1415) specify two workers and 75 seconds. The [follow-up invocation](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/overlooked-prime-ic-campaign-20261202/uncollapsed_rr_norm_20261205/run_uncollapsed_rr_followup.py#L310-L319) specifies four workers and 150 seconds. These settings describe the source. The labels alone cannot establish identical targets, complete output sets or equal execution conditions.

### Reproduce the label map

Run this in a Bash subshell from an `isogeny-labs/workspace` clone containing the pinned commit. Git reads the two JSON blobs directly. The checkout stays unchanged. The check requires jq and uses the original array offsets before filtering.

```bash
(
  set -eo pipefail
  base=adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519:docs/notes/overlooked-prime-ic-campaign-20261202/uncollapsed_rr_norm_20261205/data
  {
    git show "$base/uncollapsed_rr_norm_msolve_20261205.json" || exit 1
    printf '\n'
    git show "$base/uncollapsed_rr_norm_followup_20261205.json" || exit 1
  } | jq -ser '
    def arm($name):
      .records | to_entries | map(select(.value.arm == $name)
        | {idx:.key, label:(.value | [.p,.m,.t,.kind]),
           result:(.value | [.verdict,.timed_out,.returncode])})
      | if length == (map(.label) | unique | length) then .
        else error("duplicate label") end;
    (.[0] | arm("B4_Sym_RR_HornerQuad")) as $h
    | (.[1] | arm("B4q_Sym_RR_QuotDiv")) as $q
    | [$h[] as $a | $q[] as $b | select($a.label == $b.label)
       | if $a.result == $b.result then [$a.idx,$b.idx] + $a.label + $a.result
         else error("different outcomes") end]
    | if length == 8 then .[] | @tsv else error("expected eight pairs") end'
)
```

Each line gives the two indices, `p`, `m`, `t`, `kind`, verdict, timeout flag and return code. Compare the lines with the table above. The four timeout pairs have return code `-9` and verdict `empty`.

The [selector](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/overlooked-prime-ic-campaign-20261202/uncollapsed_rr_norm_20261205/run_uncollapsed_rr_norm_msolve.py#L1285-L1319) chooses both fixtures deterministically for fixed curve, `m` and `t`. The [main call](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/overlooked-prime-ic-campaign-20261202/uncollapsed_rr_norm_20261205/run_uncollapsed_rr_norm_msolve.py#L1345-L1353) and [follow-up call](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/overlooked-prime-ic-campaign-20261202/uncollapsed_rr_norm_20261205/run_uncollapsed_rr_followup.py#L310-L319) use that selector. Here `generic` names a fixture. Counting those rows cannot establish a success rate for independent uniform draws.

## Formal-bound review

There is stronger formal-check evidence than the later axiom printout alone. Upstream CI run 41396680438 is tied to source commit `d1deb5abe008e981206ed58cbd83012b6afc3740`. Its retrieved job log records a successful build, the standard axiom list, and acceptance by Nanoda and Lean in the comparator check. The exported v1 theorem directly invokes the fixed-arity proposition reviewed here. The configured comparator covers that one exported theorem. [CI run](https://github.com/kaarelkaarelson/fast-ecdlp/actions/runs/41396680438) · [Exported theorem](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/Solution.lean#L19-L22) · [Comparator configuration](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/comparator.json)

The proposition quantifies over fixed arity and full encoded input length. It does not by itself supply uniform constants for growing arity, a native implementation or complete discrete-log cost. Translating its input-length bound into a field-size bound requires a corresponding size relation. The separate conditional composition retains explicit oracle-cost and draw-count hypotheses. [Formal statement and encoding](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L35_Challenge.lean) · [Conditional composition](https://github.com/isogeny-labs/crypto/blob/81782b7101bd5e79f97138726c0363d397487310/research/kaarelson_mirror_20261210/T3_Conditional.lean#L65)

This is retrieved upstream CI evidence. The workflow uses cached dependencies and checker tools, and the review does not attest the executed checker binary. The configured Nanoda source revision precedes a later checker-fix merge. That ancestry alone does not show this proof is affected. The later lab axiom printout does not itself identify the imported-source revision. [Pinned workflow](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/.github/workflows/lean.yml) · [Checker source comparison](https://github.com/robsimmons/nanoda_lib/compare/68d5ca9db226849b41a6fff59d796ff19d0a8840...d0a02cc5defadd683f62f9d078f41688314fa31f) · [Later printout](https://github.com/isogeny-labs/crypto/blob/81782b7101bd5e79f97138726c0363d397487310/research/kaarelson_mirror_20261210/t3_axiom_check_out.txt)

## Other reviewed evidence

The merged collection-layout result retains query-semantics, transcript, physical-matrix and certificate premises. A prior graph study reports a finite negative comparison with degree-preserving controls, with incomplete cost and plaintext-artifact access. These results do not resolve the missing paired evidence above. [Collection-layout source](https://github.com/isogeny-labs/crypto/blob/3a624fd593a4d4ea5b841e2480f857dc5fb13040/research/tensor_boolean_breakthrough_20261031/lean/MachineAcceptedCollectionLayout.lean#L112-L226) · [Prior graph study](https://github.com/isogeny-labs/crypto-autoresearcher/pull/3328)

The newer main revision `601e4ea61cb0f2fa6489a4092e47904fe0632adf` adds a historical SAT/SMT representation study. Its report records mixed solver outcomes despite smaller clause counts and explicitly distinguishes full-point from x-only output conditions. All 16 committed packaging hashes matched in a separate read-only check. Two reviewers also recovered the 11 evidence files reproduced in the PR comment and matched their contents, lengths and hashes to the pinned evidence manifest. The four saved multi-scalar pairs have equal recorded target fields. One smaller encoding reports a timeout while its control reports completion. These checks establish correspondence between the accessible producer records and their manifest. Solver correctness, timings, later-transcribed evidence and complete-cost conclusions retain the report's stated limitations. This evidence adds no direct HornerQuad/QuotDiv comparison. [Historical report](https://github.com/isogeny-labs/crypto/blob/601e4ea61cb0f2fa6489a4092e47904fe0632adf/research/ecdlp_sat_smt_wave3_20261210/REPORT.md#L25-L72) · [Readable evidence copies](https://github.com/isogeny-labs/crypto/pull/7792#issuecomment-7611602591) · [Pinned evidence manifest](https://github.com/isogeny-labs/crypto/blob/601e4ea61cb0f2fa6489a4092e47904fe0632adf/research/ecdlp_sat_smt_wave3_20261210/evidence/.artifacts.json) · [Evidence limits](https://github.com/isogeny-labs/crypto/blob/601e4ea61cb0f2fa6489a4092e47904fe0632adf/research/ecdlp_sat_smt_wave3_20261210/EVIDENCE.md#L15-L34)

The cube-root threshold remains unverified. This PR contains the status report. The detailed local audit and local solver artifacts remain unpublished here.
